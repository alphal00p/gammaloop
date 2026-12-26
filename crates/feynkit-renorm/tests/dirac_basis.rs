//! The exact reducer onto the antisymmetrised basis (`dirac_basis`): its
//! coordinates against explicit Minkowski Dirac matrices in `D = 6, 8, 10`
//! (one and two fermion lines, every kind of factor), the C12 cases with both
//! verdicts, the planted terms that defeat a decision by dimensions (each
//! non-zero with its exact coefficient), coordinate VALUES in the crate's
//! Minkowski convention, and a corrupted coordinate that the comparison sees.
//!
//! The explicit side is the port's own evaluator: the Dirac matrices of
//! `fingerprint::Representation` over the standard prime (`D_F = D`; `Gamma^mu =
//! gamma^mu x 1` for `mu < 4`, `Gamma^(4+j) = gamma5 x i E_j`), metric
//! `diag(+1, -1, ..., -1)`, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3` (the
//! engine's `i` is read off its `gamma5`); a second, independent construction
//! of the matrices in this file is checked against the engine's Clifford
//! relations and `gamma5`. An object is compared through random bilinear
//! forms `u^T M w` per line (a product over two lines), on random momenta and
//! random values of its open indices.

use std::collections::BTreeMap;

use feynkit_renorm::dirac_basis::{
    BarFactor, Bosonic, C, Coordinates, Dirac, HatFactor, Key, Poly, Slot, Space, Term, Whole,
    c12_flagged, c12_split, reduce,
};

const P: u64 = 2_146_435_201;

fn mul(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn add(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn neg(a: u64) -> u64 {
    (P - a) % P
}
fn pow(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 {
            r = mul(r, a);
        }
        a = mul(a, a);
        e >>= 1;
    }
    r
}
fn inv(a: u64) -> u64 {
    pow(a, P - 2)
}
fn sqrt_m1() -> u64 {
    // a square root of -1: g^((p-1)/4) for a non-residue g
    (2..)
        .map(|g| pow(g, (P - 1) / 4))
        .find(|x| mul(*x, *x) == P - 1)
        .unwrap()
}
fn int(n: i64) -> u64 {
    if n >= 0 {
        n as u64 % P
    } else {
        neg((-n) as u64 % P)
    }
}
fn rat(r: &symbolica::domains::rational::Rational) -> u64 {
    let (n, d) = (r.numerator(), r.denominator());
    let n: i64 = n.to_string().parse().unwrap();
    let d: i64 = d.to_string().parse().unwrap();
    mul(int(n), inv(int(d)))
}
fn cval(c: &C, i: u64) -> u64 {
    add(rat(&c.re), mul(rat(&c.im), i))
}

type M = Vec<Vec<u64>>;

fn eye(n: usize) -> M {
    (0..n)
        .map(|a| (0..n).map(|b| u64::from(a == b)).collect())
        .collect()
}
fn mm(a: &M, b: &M) -> M {
    let n = a.len();
    let mut c = vec![vec![0; n]; n];
    for i in 0..n {
        for k in 0..n {
            if a[i][k] == 0 {
                continue;
            }
            for j in 0..n {
                c[i][j] = add(c[i][j], mul(a[i][k], b[k][j]));
            }
        }
    }
    c
}
fn kron(a: &M, b: &M) -> M {
    let (n, m) = (a.len(), b.len());
    let mut c = vec![vec![0; n * m]; n * m];
    for i in 0..n {
        for j in 0..n {
            for k in 0..m {
                for l in 0..m {
                    c[i * m + k][j * m + l] = mul(a[i][j], b[k][l]);
                }
            }
        }
    }
    c
}
fn scal(a: &M, s: u64) -> M {
    a.iter()
        .map(|r| r.iter().map(|x| mul(*x, s)).collect())
        .collect()
}
fn madd(a: &M, b: &M) -> M {
    a.iter()
        .zip(b)
        .map(|(r, s)| r.iter().zip(s).map(|(x, y)| add(*x, *y)).collect())
        .collect()
}

/// Euclidean Clifford generators of an even dimension `n` (Hermitian, square 1).
fn euclid(n: usize, i: u64) -> Vec<M> {
    if n == 0 {
        return vec![];
    }
    let s1: M = vec![vec![0, 1], vec![1, 0]];
    let s2: M = vec![vec![0, neg(i)], vec![i, 0]];
    let s3: M = vec![vec![1, 0], vec![0, P - 1]];
    if n == 2 {
        return vec![s1, s2];
    }
    let inner = euclid(n - 2, i);
    let k = inner[0].len();
    let mut out: Vec<M> = inner.iter().map(|e| kron(&s3, e)).collect();
    out.push(kron(&s1, &eye(k)));
    out.push(kron(&s2, &eye(k)));
    out
}

struct Rep {
    d: usize,
    i: u64,
    g: Vec<M>,
    g5: M,
    n: usize,
}

impl Rep {
    /// The engine's matrices (the port's explicit evaluator).
    fn new(d: usize) -> Self {
        use feynkit_renorm::{exact::PrimeField, fingerprint::Representation};
        let f = PrimeField::standard();
        assert_eq!(f.p(), P);
        let r = Representation::new(f, d).unwrap();
        let n = r.spinor_dim();
        let g: Vec<M> = (0..d)
            .map(|mu| {
                (0..n)
                    .map(|a| (0..n).map(|b| r.gamma().get(&[mu, a, b])).collect())
                    .collect()
            })
            .collect();
        let g5: M = (0..n)
            .map(|a| (0..n).map(|b| r.gamma5().get(&[a, b])).collect())
            .collect();
        // the engine's i: gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3
        let prod = mm(&mm(&g[0], &g[1]), &mm(&g[2], &g[3]));
        let (a, b) = (0..n)
            .flat_map(|a| (0..n).map(move |b| (a, b)))
            .find(|(a, b)| prod[*a][*b] != 0)
            .unwrap();
        let i = mul(g5[a][b], inv(prod[a][b]));
        assert_eq!(mul(i, i), P - 1);
        assert_eq!(scal(&prod, i), g5);
        Rep { d, i, g, g5, n }
    }

    /// An independent construction (Dirac representation, Euclidean hatted generators).
    fn own(d: usize) -> Self {
        let i = sqrt_m1();
        // Dirac representation of the four-dimensional gammas
        let e = euclid(4, i);
        // Minkowski: gamma^0 = E_0, gamma^k = i E_k
        let g4: Vec<M> = (0..4)
            .map(|k| if k == 0 { e[0].clone() } else { scal(&e[k], i) })
            .collect();
        let g5_4 = scal(&mm(&mm(&g4[0], &g4[1]), &mm(&g4[2], &g4[3])), i);
        let eh = euclid(d - 4, i);
        let k = if d == 4 { 1 } else { eh[0].len() };
        let mut g: Vec<M> = g4.iter().map(|x| kron(x, &eye(k))).collect();
        for ej in &eh {
            g.push(kron(&g5_4, &scal(ej, i)));
        }
        let g5 = kron(&g5_4, &eye(k));
        let n = g5.len();
        Rep { d, i, g, g5, n }
    }
    fn eta(&self, v: usize) -> u64 {
        if v == 0 { 1 } else { P - 1 }
    }
    fn range(&self, s: Space) -> Vec<usize> {
        match s {
            Space::Bar => (0..4).collect(),
            Space::Hat => (4..self.d).collect(),
            Space::Full => (0..self.d).collect(),
        }
    }
}

/// Random values of everything an object can depend on.
struct World {
    mom: BTreeMap<String, Vec<u64>>,
    opaque: BTreeMap<String, u64>,
    vecs: Vec<(Vec<u64>, Vec<u64>)>,
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn world(rep: &Rep, rng: &mut Rng, lines: usize) -> World {
    let mut mom = BTreeMap::new();
    for m in ["p1", "p2", "p3", "k", "q0", "q1", "q2", "q3", "q4", "p"] {
        mom.insert(
            m.to_owned(),
            (0..rep.d).map(|_| rng.next() % 97 + 1).collect(),
        );
    }
    let vecs = (0..lines)
        .map(|_| {
            (
                (0..rep.n).map(|_| rng.next() % P).collect(),
                (0..rep.n).map(|_| rng.next() % P).collect(),
            )
        })
        .collect();
    World {
        mom,
        opaque: BTreeMap::new(),
        vecs,
    }
}

fn form(m: &M, u: &[u64], w: &[u64]) -> u64 {
    let mut s = 0;
    for (a, row) in m.iter().enumerate() {
        if u[a] == 0 {
            continue;
        }
        let mut t = 0;
        for (b, x) in row.iter().enumerate() {
            t = add(t, mul(*x, w[b]));
        }
        s = add(s, mul(u[a], t));
    }
    s
}

fn slash(rep: &Rep, p: &[u64], sp: Space) -> M {
    let mut m = vec![vec![0; rep.n]; rep.n];
    for v in rep.range(sp) {
        m = madd(&m, &scal(&rep.g[v], mul(rep.eta(v), p[v])));
    }
    m
}

/// The labels of a term: label -> (count, spaces).
fn term_labels(t: &Term) -> BTreeMap<String, (usize, Vec<Space>)> {
    let mut occ: BTreeMap<String, (usize, Vec<Space>)> = BTreeMap::new();
    let mut put = |l: &String, s: Space| {
        let e = occ.entry(l.clone()).or_default();
        e.0 += 1;
        e.1.push(s);
    };
    for line in &t.lines {
        for f in line {
            if let Dirac::Gamma(s, Slot::Index(l)) = f {
                put(l, *s);
            }
        }
    }
    for f in &t.bosonic {
        match f {
            Bosonic::Metric(s, a, b) => {
                put(a, *s);
                put(b, *s);
            }
            Bosonic::Mom(s, _, l) => put(l, *s),
            Bosonic::Eps(ls) => {
                for l in ls {
                    put(l, Space::Bar);
                }
            }
            _ => {}
        }
    }
    occ
}

fn in_space(rep: &Rep, s: Space, v: usize) -> bool {
    rep.range(s).contains(&v)
}

/// The direct value of a sum of terms at the open values `open`.
fn direct(rep: &Rep, w: &World, terms: &[Term], open: &BTreeMap<String, usize>) -> u64 {
    let mut total = 0;
    for t in terms {
        let occ = term_labels(t);
        let summed: Vec<(String, Vec<usize>)> = occ
            .iter()
            .filter(|(_, (n, _))| *n == 2)
            .map(|(l, (_, sps))| {
                let r: Vec<usize> = (0..rep.d)
                    .filter(|v| sps.iter().all(|s| in_space(rep, *s, *v)))
                    .collect();
                (l.clone(), r)
            })
            .collect();
        let mut asg: Vec<usize> = vec![0; summed.len()];
        let ranges: Vec<&Vec<usize>> = summed.iter().map(|(_, r)| r).collect();
        if ranges.iter().any(|r| r.is_empty()) {
            continue;
        }
        let mut idx = vec![0usize; summed.len()];
        loop {
            for (k, r) in ranges.iter().enumerate() {
                asg[k] = r[idx[k]];
            }
            let mut val: BTreeMap<&String, usize> = open.iter().map(|(l, v)| (l, *v)).collect();
            let mut weight = cval(&t.coef, rep.i);
            for (k, (l, _)) in summed.iter().enumerate() {
                val.insert(l, asg[k]);
                weight = mul(weight, rep.eta(asg[k]));
            }
            // open labels must lie in their spaces
            let ok = occ
                .iter()
                .all(|(l, (_, sps))| sps.iter().all(|s| in_space(rep, *s, val[l])));
            if ok {
                for f in &t.bosonic {
                    let x = match f {
                        Bosonic::Metric(_, a, b) => {
                            if val[a] == val[b] {
                                rep.eta(val[a])
                            } else {
                                0
                            }
                        }
                        Bosonic::Mom(_, m, l) => w.mom[m][val[l]],
                        Bosonic::Dot(s, a, b) => rep.range(*s).iter().fold(0, |acc, v| {
                            add(acc, mul(rep.eta(*v), mul(w.mom[a][*v], w.mom[b][*v])))
                        }),
                        Bosonic::Dh => int(rep.d as i64 - 4),
                        Bosonic::Eps(ls) => {
                            let vals: Vec<usize> = ls.iter().map(|l| val[l]).collect();
                            let mut s = vec![vals[0], vals[1], vals[2], vals[3]];
                            let mut sg = 1i64;
                            for i in 0..4 {
                                for j in 0..3 - i {
                                    if s[j] > s[j + 1] {
                                        s.swap(j, j + 1);
                                        sg = -sg;
                                    }
                                }
                            }
                            if s == vec![0, 1, 2, 3] { int(sg) } else { 0 }
                        }
                        Bosonic::Opaque(n) => w.opaque[n],
                    };
                    weight = mul(weight, x);
                }
                for (li, line) in t.lines.iter().enumerate() {
                    let mut m = eye(rep.n);
                    for f in line {
                        let g = match f {
                            Dirac::Gamma(_, Slot::Index(l)) => rep.g[val[l]].clone(),
                            Dirac::Gamma(s, Slot::Mom(p)) => slash(rep, &w.mom[p], *s),
                            Dirac::Gamma5 => rep.g5.clone(),
                            Dirac::PL => scal(&madd(&eye(rep.n), &scal(&rep.g5, P - 1)), inv(2)),
                            Dirac::PR => scal(&madd(&eye(rep.n), &rep.g5), inv(2)),
                        };
                        m = mm(&m, &g);
                    }
                    let (u, v) = &w.vecs[li];
                    weight = mul(weight, form(&m, u, v));
                }
                total = add(total, weight);
            }
            // next assignment
            let mut k = 0;
            loop {
                if k == idx.len() {
                    break;
                }
                idx[k] += 1;
                if idx[k] < ranges[k].len() {
                    break;
                }
                idx[k] = 0;
                k += 1;
            }
            if k == idx.len() {
                break;
            }
        }
    }
    total
}

/// The value of the coordinates at the open values `open`.
fn from_coordinates(rep: &Rep, w: &World, c: &Coordinates, open: &BTreeMap<String, usize>) -> u64 {
    let mut total = 0;
    for (k, poly) in &c.0 {
        let mut x = cval(&poly.eval(rep.d as i64 - 4), rep.i);
        if x == 0 {
            continue;
        }
        x = mul(x, key_value(rep, w, k, open));
        total = add(total, x);
    }
    total
}

fn key_value(rep: &Rep, w: &World, k: &Key, open: &BTreeMap<String, usize>) -> u64 {
    let mut x = 1;
    for b in &k.barred {
        x = mul(
            x,
            match b {
                BarFactor::Index(l, c) => u64::from(open[l] == usize::from(*c)),
                BarFactor::Mom(m, c) => w.mom[m][usize::from(*c)],
            },
        );
    }
    let hat: Vec<usize> = rep.range(Space::Hat);
    for h in &k.hatted {
        x = mul(
            x,
            match h {
                HatFactor::Metric(a, b) => {
                    if hat.contains(&open[a]) && open[a] == open[b] {
                        rep.eta(open[a])
                    } else {
                        0
                    }
                }
                HatFactor::Mom(m, l) => {
                    if hat.contains(&open[l]) {
                        w.mom[m][open[l]]
                    } else {
                        0
                    }
                }
                HatFactor::Dot(a, b) => hat.iter().fold(0, |acc, v| {
                    add(acc, mul(rep.eta(*v), mul(w.mom[a][*v], w.mom[b][*v])))
                }),
            },
        );
    }
    for o in &k.whole {
        x = mul(
            x,
            match o {
                Whole::Metric(a, b) => {
                    if open[a] == open[b] {
                        rep.eta(open[a])
                    } else {
                        0
                    }
                }
                Whole::Mom(m, l) => w.mom[m][open[l]],
                Whole::Dot(a, b) => (0..rep.d).fold(0, |acc, v| {
                    add(acc, mul(rep.eta(v), mul(w.mom[a][v], w.mom[b][v])))
                }),
                Whole::Opaque(n) => w.opaque[n],
            },
        );
    }
    if x == 0 {
        return 0;
    }
    // cross-line hatted dummies: summed over the hatted directions with the metric
    let mut dummies: Vec<String> = Vec::new();
    for (_, t) in &k.lines {
        for s in t {
            if let Slot::Index(l) = s
                && l.starts_with('~')
                && !dummies.contains(l)
            {
                dummies.push(l.clone());
            }
        }
    }
    let mut acc = 0;
    let n = hat.len();
    let combos = n.pow(dummies.len() as u32);
    for c in 0..combos.max(1) {
        let mut val = open.clone();
        let mut weight = x;
        let mut cc = c;
        for d in &dummies {
            let v = hat[cc % n];
            cc /= n;
            val.insert(d.clone(), v);
            weight = mul(weight, rep.eta(v));
        }
        for (li, (s, t)) in k.lines.iter().enumerate() {
            let mut m = eye(rep.n);
            for d in s {
                m = mm(&m, &rep.g[usize::from(*d)]);
            }
            m = mm(&m, &antisym(rep, w, t, &val));
            let (u, v) = &w.vecs[li];
            weight = mul(weight, form(&m, u, v));
        }
        acc = add(acc, weight);
    }
    acc
}

/// `gammahat^[t_1 .. t_b]` (weight `1/b!`).
fn antisym(rep: &Rep, w: &World, t: &[Slot], val: &BTreeMap<String, usize>) -> M {
    let hat = rep.range(Space::Hat);
    let mats: Vec<M> = t
        .iter()
        .map(|s| match s {
            Slot::Index(l) => {
                if hat.contains(&val[l]) {
                    rep.g[val[l]].clone()
                } else {
                    vec![vec![0; rep.n]; rep.n]
                }
            }
            Slot::Mom(m) => slash(rep, &w.mom[m], Space::Hat),
        })
        .collect();
    let b = mats.len();
    if b == 0 {
        return eye(rep.n);
    }
    let mut out = vec![vec![0; rep.n]; rep.n];
    let mut fact = 1u64;
    for k in 1..=b as u64 {
        fact *= k;
    }
    for perm in perms(b) {
        let mut sg = 1i64;
        for i in 0..b {
            for j in i + 1..b {
                if perm[i] > perm[j] {
                    sg = -sg;
                }
            }
        }
        let mut m = eye(rep.n);
        for p in &perm {
            m = mm(&m, &mats[*p]);
        }
        out = madd(&out, &scal(&m, int(sg)));
    }
    scal(&out, inv(fact % P))
}

fn perms(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = Vec::new();
    for p in perms(n - 1) {
        for i in 0..=p.len() {
            let mut q = p.clone();
            q.insert(i, n - 1);
            out.push(q);
        }
    }
    out
}

/// Random open values within the spaces of the open labels.
fn open_values(rep: &Rep, terms: &[Term], rng: &mut Rng) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for t in terms {
        for (l, (n, sps)) in term_labels(t) {
            if n == 1 && !out.contains_key(&l) {
                let r: Vec<usize> = (0..rep.d)
                    .filter(|v| sps.iter().all(|s| in_space(rep, *s, *v)))
                    .collect();
                out.insert(l, r[rng.below(r.len())]);
            }
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ chains

fn g(sp: Space, l: &str) -> Dirac {
    Dirac::Gamma(sp, Slot::Index(l.into()))
}
fn sl(sp: Space, m: &str) -> Dirac {
    Dirac::Gamma(sp, Slot::Mom(m.into()))
}
fn term(c: C, lines: Vec<Vec<Dirac>>, bosonic: Vec<Bosonic>) -> Term {
    Term {
        coef: c,
        lines,
        bosonic,
    }
}

/// A random chain: one or two lines, gammas of every space with indices or
/// slashes, gamma5 and projectors, 0-3 contracted pairs (some across lines),
/// 0-2 open indices, sometimes a bosonic factor carrying an index, a dot
/// product or an explicit dh.
fn random_chain(rng: &mut Rng, two: bool) -> Term {
    let spaces = [Space::Bar, Space::Hat, Space::Full];
    let moms = ["p1", "p2", "p3"];
    let nl = if two { 2 } else { 1 };
    let maxlen = if two { 5 } else { 8 };
    let mut lines: Vec<Vec<Dirac>> = (0..nl)
        .map(|_| {
            let n = 1 + rng.below(maxlen);
            (0..n)
                .map(|_| match rng.below(10) {
                    0 => Dirac::Gamma5,
                    1 => Dirac::PL,
                    2 => Dirac::PR,
                    3 | 4 => sl(spaces[rng.below(3)], moms[rng.below(3)]),
                    _ => Dirac::Gamma(spaces[rng.below(3)], Slot::Index(String::new())),
                })
                .collect()
        })
        .collect();
    // index slots get labels: contracted pairs first, then open ones
    let mut slots: Vec<(usize, usize)> = Vec::new();
    for (li, line) in lines.iter().enumerate() {
        for (fi, f) in line.iter().enumerate() {
            if matches!(f, Dirac::Gamma(_, Slot::Index(_))) {
                slots.push((li, fi));
            }
        }
    }
    // shuffle
    for i in (1..slots.len()).rev() {
        let j = rng.below(i + 1);
        slots.swap(i, j);
    }
    let mut bosonic = Vec::new();
    let pairs = (rng.below(4)).min(slots.len() / 2);
    let mut k = 0;
    for p in 0..pairs {
        let lab = format!("c{p}");
        for _ in 0..2 {
            let (li, fi) = slots[k];
            if let Dirac::Gamma(_, Slot::Index(l)) = &mut lines[li][fi] {
                *l = lab.clone();
            }
            k += 1;
        }
    }
    let mut opens = 0;
    while k < slots.len() {
        let (li, fi) = slots[k];
        let lab = format!("o{opens}");
        opens += 1;
        // sometimes the index is carried to a bosonic factor (a contraction with it)
        if rng.below(4) == 0 && opens <= 4 {
            let sp = spaces[rng.below(3)];
            if rng.below(2) == 0 {
                bosonic.push(Bosonic::Mom(sp, moms[rng.below(3)].into(), lab.clone()));
            } else {
                let other = format!("m{opens}");
                bosonic.push(Bosonic::Metric(sp, lab.clone(), other));
            }
        }
        if let Dirac::Gamma(_, Slot::Index(l)) = &mut lines[li][fi] {
            *l = lab;
        }
        k += 1;
    }
    if rng.below(5) == 0 {
        bosonic.push(Bosonic::Dot(spaces[rng.below(3)], "p1".into(), "p2".into()));
    }
    if rng.below(8) == 0 {
        bosonic.push(Bosonic::Dh);
    }
    term(
        C::frac(1 + rng.below(5) as i64, 1 + rng.below(3) as i64),
        lines,
        bosonic,
    )
}

fn check(rep: &Rep, terms: &[Term], rng: &mut Rng, coords: &Coordinates) -> bool {
    check_at(rep, terms, rng, coords, None)
}

/// As `check`; with `at`, the open barred indices take the values of that key
/// and its open hatted indices hatted values (where the key is non-zero).
fn check_at(
    rep: &Rep,
    terms: &[Term],
    rng: &mut Rng,
    coords: &Coordinates,
    at: Option<&Key>,
) -> bool {
    let lines = terms[0].lines.len();
    let w = world(rep, rng, lines);
    let mut open = open_values(rep, terms, rng);
    if let Some(k) = at {
        for b in &k.barred {
            if let BarFactor::Index(l, c) = b {
                open.insert(l.clone(), usize::from(*c));
            }
        }
        let hat = rep.range(Space::Hat);
        let mut labels: Vec<&String> = Vec::new();
        for (_, t) in &k.lines {
            for s in t {
                if let Slot::Index(l) = s {
                    labels.push(l);
                }
            }
        }
        for h in &k.hatted {
            match h {
                HatFactor::Metric(a, b) => labels.extend([a, b]),
                HatFactor::Mom(_, l) => labels.push(l),
                HatFactor::Dot(..) => {}
            }
        }
        for l in labels {
            if open.contains_key(l) {
                open.insert(l.clone(), hat[rng.below(hat.len())]);
            }
        }
    }
    direct(rep, &w, terms, &open) == from_coordinates(rep, &w, coords, &open)
}

/// Random chains of one and two lines: the coordinates reproduce the
/// explicit matrices in D = 6, 8, 10 at random momenta, open values and
/// bilinear forms (two draws per dimension); a corrupted coordinate (one
/// coefficient changed, or a dh added) is seen on most chains.
#[test]
fn coordinates_equal_explicit_matrices_in_six_eight_and_ten_dimensions() {
    verify(60, 0x9e37_79b9_7f4a_7c15);
}

/// The same on 800 chains (another seed).
#[test]
#[ignore = "slow: 800 chains"]
fn coordinates_equal_explicit_matrices_on_eight_hundred_chains() {
    verify(800, 0x2545_f491_4f6c_dd1d);
}

fn verify(count: usize, seed: u64) {
    let reps: Vec<Rep> = [6, 8, 10].iter().map(|d| Rep::new(*d)).collect();
    let mut rng = Rng(seed);
    let (mut chains, mut nonzero, mut comparisons, mut two_line, mut max_b) = (0, 0, 0, 0, 0);
    let (mut mutated, mut caught) = (0, 0);
    for n in 0..count {
        let two = n % 3 == 0;
        let t = random_chain(&mut rng, two);
        let terms = vec![t];
        let c = reduce(&terms, false).unwrap_or_else(|e| panic!("chain {n}: {e}"));
        // the first implementation (every space assignment enumerated) as an independent reference
        let r = feynkit_renorm::dirac_basis::reduce_reference(&terms, false).unwrap();
        assert_eq!(
            c, r,
            "chain {n}: the reducer and its reference differ: {:?}",
            terms[0]
        );
        chains += 1;
        two_line += usize::from(two);
        nonzero += usize::from(!c.is_zero());
        max_b = max_b.max(c.max_b());
        for rep in &reps {
            if two && rep.d > 8 {
                continue;
            }
            for _ in 0..2 {
                assert!(
                    check(rep, &terms, &mut rng, &c),
                    "chain {n} in D = {}: {:?}\n{:?}",
                    rep.d,
                    terms[0],
                    c
                );
                comparisons += 1;
            }
        }
        // the corrupted-coordinate control
        if let Some((k, v)) = c.0.iter().next() {
            let mut bad = c.clone();
            let mut v2 = v.clone();
            v2.add_assign(&Poly::constant(C::int(1)));
            if n % 2 == 0 {
                v2 = v2.mul(&Poly::dh());
            }
            bad.0.insert(k.clone(), v2);
            mutated += 1;
            let seen = reps
                .iter()
                .filter(|r| !(two && r.d > 8))
                .any(|rep| (0..3).any(|_| !check_at(rep, &terms, &mut rng, &bad, Some(k))));
            caught += usize::from(seen);
        }
    }
    println!(
        "VERIFY chains={chains} two_line={two_line} nonzero={nonzero} comparisons={comparisons} max_b={max_b} mutated={mutated} caught={caught}"
    );
    assert!(nonzero > chains / 2, "too few non-zero chains: {nonzero}");
    assert!(max_b >= 3, "the chains reach no hatted rank 3: {max_b}");
    assert_eq!(caught, mutated, "the control saw {caught} of {mutated}");
}

/// Coordinate VALUES in the crate's Minkowski convention.
#[test]
fn coordinates_in_the_minkowski_convention() {
    let one = |lines: Vec<Vec<Dirac>>, bos: Vec<Bosonic>| {
        reduce(&[term(C::int(1), lines, bos)], false).unwrap()
    };
    let only = |c: &Coordinates| -> (Key, String) {
        assert_eq!(c.0.len(), 1, "{c:?}");
        let (k, v) = c.0.iter().next().unwrap();
        (k.clone(), v.to_string())
    };
    // gamma5 = i gammabar^0 gammabar^1 gammabar^2 gammabar^3
    let (k, v) = only(&one(vec![vec![Dirac::Gamma5]], vec![]));
    assert_eq!(
        (k.lines[0].0.clone(), v.as_str()),
        (vec![0, 1, 2, 3], "1*i")
    );
    // gamma5 gamma5 = 1
    let (k, v) = only(&one(vec![vec![Dirac::Gamma5, Dirac::Gamma5]], vec![]));
    assert!(k.lines[0].0.is_empty() && v == "1");
    // PL = 1/2 - (i/2) gammabar^{0123}
    let c = one(vec![vec![Dirac::PL]], vec![]);
    let vals: Vec<String> = c.0.values().map(ToString::to_string).collect();
    assert_eq!(vals, vec!["1/2".to_owned(), "-1/2*i".to_owned()]);
    // gamma^mu gamma_mu (full pair) = 4 + dh
    let (_, v) = only(&one(
        vec![vec![g(Space::Full, "m"), g(Space::Full, "m")]],
        vec![],
    ));
    assert_eq!(v, "1*dh + 4");
    // pbarslash pbarslash = pbar^2 = p0^2 - p1^2 - p2^2 - p3^2 (four keys, signs of the metric)
    let c = one(vec![vec![sl(Space::Bar, "p"), sl(Space::Bar, "p")]], vec![]);
    let signs: Vec<(u8, String)> =
        c.0.iter()
            .map(|(k, v)| match &k.barred[..] {
                [BarFactor::Mom(_, a), BarFactor::Mom(_, b)] if a == b => (*a, v.to_string()),
                other => panic!("{other:?}"),
            })
            .collect();
    assert_eq!(
        signs,
        vec![
            (0, "1".into()),
            (1, "-1".into()),
            (2, "-1".into()),
            (3, "-1".into())
        ]
    );
    // phatslash phatslash = phat^2 (one hatted dot, coefficient 1)
    let (k, v) = only(&one(
        vec![vec![sl(Space::Hat, "p"), sl(Space::Hat, "p")]],
        vec![],
    ));
    assert!(matches!(&k.hatted[..], [HatFactor::Dot(a, b)] if a == "p" && b == "p") && v == "1");
    // eps^{0123} = +1: eps^{mu nu rho sigma} with open barred indices at (0,1,2,3)
    let c = one(
        vec![],
        vec![Bosonic::Eps([
            "a".into(),
            "b".into(),
            "c".into(),
            "d".into(),
        ])],
    );
    let k0 =
        c.0.iter()
            .find(|(k, _)| {
                k.barred
                    == vec![
                        BarFactor::Index("a".into(), 0),
                        BarFactor::Index("b".into(), 1),
                        BarFactor::Index("c".into(), 2),
                        BarFactor::Index("d".into(), 3),
                    ]
            })
            .unwrap();
    assert_eq!(k0.1.to_string(), "1");
    assert_eq!(c.0.len(), 24);
}

// ------------------------------------------------------------------------------------------ C12

/// The C12 detector on its cases, both verdicts: a full bosonic object is never split, a full Dirac
/// object is split and its hatted part tested by value.
#[test]
fn the_c12_cases_have_their_verdicts() {
    let dot = |s: Space, a: &str| Bosonic::Dot(s, a.into(), a.into());
    let gbar = || Bosonic::Metric(Space::Bar, "mu".into(), "nu".into());
    let o = |x: &str| Bosonic::Opaque(x.into());
    let f = |l: &str| g(Space::Full, l);
    let cases: Vec<(&str, Vec<Term>, bool)> = vec![
        (
            "(k^2 - kbar^2) gbar: full bosonic, not split",
            vec![
                term(C::int(1), vec![], vec![dot(Space::Full, "k"), gbar()]),
                term(C::int(-1), vec![], vec![dot(Space::Bar, "k"), gbar()]),
            ],
            false,
        ),
        (
            "khat^2 gbar",
            vec![term(C::int(1), vec![], vec![dot(Space::Hat, "k"), gbar()])],
            true,
        ),
        (
            "the Yukawa child (1/3) pbar^2 + (2/3) p^2",
            vec![
                term(C::int(1), vec![], vec![dot(Space::Bar, "p"), o("1/3")]),
                term(C::int(1), vec![], vec![dot(Space::Full, "p"), o("2/3")]),
            ],
            false,
        ),
        (
            "an open full gamma",
            vec![term(C::int(1), vec![vec![f("mu")]], vec![])],
            true,
        ),
        (
            "an open full slash",
            vec![term(C::int(1), vec![vec![sl(Space::Full, "p")]], vec![])],
            true,
        ),
        (
            "PR gamma^mu PL",
            vec![term(
                C::int(1),
                vec![vec![Dirac::PR, f("mu"), Dirac::PL]],
                vec![],
            )],
            false,
        ),
        (
            "PR pslash PL pslash PR",
            vec![term(
                C::int(1),
                vec![vec![
                    Dirac::PR,
                    sl(Space::Full, "p"),
                    Dirac::PL,
                    sl(Space::Full, "p"),
                    Dirac::PR,
                ]],
                vec![],
            )],
            false,
        ),
        (
            "PR pslash pslash PR = p^2 PR (a hatted part)",
            vec![term(
                C::int(1),
                vec![vec![
                    Dirac::PR,
                    sl(Space::Full, "p"),
                    sl(Space::Full, "p"),
                    Dirac::PR,
                ]],
                vec![],
            )],
            true,
        ),
        (
            "PL gamma^mu gamma_mu PR = 0",
            vec![term(
                C::int(1),
                vec![vec![Dirac::PL, f("mu"), f("mu"), Dirac::PR]],
                vec![],
            )],
            false,
        ),
        (
            "gamma^mu gamma_mu = 4 + dh",
            vec![term(C::int(1), vec![vec![f("mu"), f("mu")]], vec![])],
            true,
        ),
        (
            "PR gamma^mu PL gammabar^nu PR gamma_mu PL",
            vec![term(
                C::int(1),
                vec![vec![
                    Dirac::PR,
                    f("mu"),
                    Dirac::PL,
                    g(Space::Bar, "nu"),
                    Dirac::PR,
                    f("mu"),
                    Dirac::PL,
                ]],
                vec![],
            )],
            false,
        ),
        (
            "an explicit dh times a barred gamma",
            vec![term(
                C::int(1),
                vec![vec![g(Space::Bar, "mu")]],
                vec![Bosonic::Dh],
            )],
            true,
        ),
        (
            "gammahat.gammahat - dh = 0",
            vec![
                term(
                    C::int(1),
                    vec![vec![g(Space::Hat, "mu"), g(Space::Hat, "mu")]],
                    vec![],
                ),
                term(C::int(-1), vec![vec![]], vec![Bosonic::Dh]),
            ],
            false,
        ),
    ];
    assert_eq!(cases.len(), 13);
    for (name, terms, want) in &cases {
        assert_eq!(c12_flagged(terms).unwrap(), *want, "{name}");
    }
    // the split is a partition of the coordinates: four + hatted = all
    let c = reduce(&cases[9].1, false).unwrap();
    let (four, hat) = c12_split(&c);
    assert_eq!(four.0.values().next().unwrap().to_string(), "4");
    assert_eq!(hat.0.values().next().unwrap().to_string(), "1*dh");
}

// ------------------------------------------------------------------------------------------ planted

fn hat(l: &str) -> Dirac {
    g(Space::Hat, l)
}

/// `k` nested hatted contractions around `inner`.
fn nested(k: usize, inner: Vec<Dirac>) -> Vec<Dirac> {
    let mut w = inner;
    for j in 0..k {
        let a = format!("a{j}");
        let mut x = vec![hat(&a)];
        x.extend(w);
        x.push(hat(&a));
        w = x;
    }
    w
}

/// `prod (d - r)` with `d = 4 + dh`, as terms with explicit `dh` factors.
fn times_dpoly(terms: Vec<Term>, roots: &[i64]) -> Vec<Term> {
    // expand prod (dh + 4 - r)
    let mut poly: BTreeMap<usize, i64> = BTreeMap::from([(0, 1)]);
    for r in roots {
        let mut next: BTreeMap<usize, i64> = BTreeMap::new();
        for (k, c) in &poly {
            *next.entry(k + 1).or_default() += c;
            *next.entry(*k).or_default() += c * (4 - r);
        }
        poly = next;
    }
    let mut out = Vec::new();
    for t in terms {
        for (k, c) in &poly {
            let mut b = t.bosonic.clone();
            b.extend(std::iter::repeat_n(Bosonic::Dh, *k));
            out.push(term(t.coef.scale(*c), t.lines.clone(), b));
        }
    }
    out
}

/// The terms that a decision by dimensions misses are decided exactly: each is non-zero with its
/// coefficient (an identity, two cubics in dh (around a hatted slash and times two hatted metrics),
/// the antisymmetrised hatted metrics W4 and W6, a Gram determinant), and the certificates are
/// exactly zero.
#[test]
fn the_planted_terms_are_decided_exactly() {
    let p = |t: Vec<Term>| reduce(&t, false).unwrap();
    // Gammahat^nu gammahat^mu gammahat_nu = (2 - dh) gammahat^mu
    let c = p(vec![term(
        C::int(1),
        vec![nested(1, vec![hat("mu")])],
        vec![],
    )]);
    assert_eq!(c.0.values().next().unwrap().to_string(), "-1*dh + 2");
    // the cubic around a hatted slash: -A3 - 6 A2 - 8 A1 around phatslash = (dh - 2)(dh - 4)(dh - 6) phatslash
    let hp = || sl(Space::Hat, "p");
    let p1: Vec<Term> = [(-1, 3), (-6, 2), (-8, 1)]
        .iter()
        .map(|(c, k)| term(C::int(*c), vec![nested(*k, vec![hp()])], vec![]))
        .collect();
    let c = p(p1.clone());
    assert_eq!(c.0.len(), 1);
    assert_eq!(
        c.0.values().next().unwrap().to_string(),
        "1*dh^3 + -12*dh^2 + 44*dh + -48"
    );
    // the same between opposite projectors: exactly zero
    let p1p: Vec<Term> = p1
        .iter()
        .map(|t| {
            let mut l = vec![Dirac::PR];
            l.extend(t.lines[0].clone());
            l.push(Dirac::PL);
            term(t.coef.clone(), vec![l], vec![])
        })
        .collect();
    assert!(p(p1p).is_zero());
    // the cubic times two hatted metrics: (d-6)(d-8)(d-10) ghat^{m1 n1} ghat^{m2 n2}
    let gg = vec![term(
        C::int(1),
        vec![],
        vec![
            Bosonic::Metric(Space::Hat, "m1".into(), "n1".into()),
            Bosonic::Metric(Space::Hat, "m2".into(), "n2".into()),
        ],
    )];
    let c = p(times_dpoly(gg, &[6, 8, 10]));
    assert_eq!(c.0.len(), 1);
    assert_eq!(
        c.0.values().next().unwrap().to_string(),
        "1*dh^3 + -12*dh^2 + 44*dh + -48"
    );
    // W4 = (d-8)(d-10) delta_hat^[4], W6 = (d-10) delta_hat^[6]
    for (j, roots, monos, coef) in [
        (4usize, vec![8, 10], 24usize, "1/24*dh^2 + -5/12*dh + 1"),
        (6, vec![10], 720, "1/720*dh + -1/120"),
    ] {
        let mut terms = Vec::new();
        let nperm = (1..=j).product::<usize>() as i64;
        for perm in perms(j) {
            let mut sg = 1;
            for x in 0..j {
                for y in x + 1..j {
                    if perm[x] > perm[y] {
                        sg = -sg;
                    }
                }
            }
            let bos = (0..j)
                .map(|i| Bosonic::Metric(Space::Hat, format!("m{i}"), format!("n{}", perm[i])))
                .collect();
            terms.push(term(C::frac(sg, nperm), vec![], bos));
        }
        let c = p(times_dpoly(terms, &roots));
        assert_eq!(c.0.len(), monos, "W{j}");
        assert!(
            c.0.values().all(|v| {
                let s = v.to_string();
                s == coef || v.scale(&C::int(-1)).to_string() == coef
            }),
            "W{j}: {:?}",
            c.0.values().next()
        );
    }
    // a Gram determinant of three hatted momenta: non-zero, five monomials
    let mut terms = Vec::new();
    for perm in perms(3) {
        let mut sg = 1;
        for x in 0..3 {
            for y in x + 1..3 {
                if perm[x] > perm[y] {
                    sg = -sg;
                }
            }
        }
        let bos = (0..3)
            .map(|i| Bosonic::Dot(Space::Hat, format!("q{i}"), format!("q{}", perm[i])))
            .collect();
        terms.push(term(C::int(sg), vec![], bos));
    }
    assert_eq!(p(terms).0.len(), 5);
    // certificates: {gammahat^mu, gammahat^nu} - 2 ghat^{mu nu} = 0; PR gammahat gammabar = gammahat gammabar PL
    assert!(
        p(vec![
            term(C::int(1), vec![vec![hat("mu"), hat("nu")]], vec![]),
            term(C::int(1), vec![vec![hat("nu"), hat("mu")]], vec![]),
            term(
                C::int(-2),
                vec![vec![]],
                vec![Bosonic::Metric(Space::Hat, "mu".into(), "nu".into())]
            ),
        ])
        .is_zero()
    );
    assert!(
        p(vec![
            term(
                C::int(1),
                vec![vec![Dirac::PR, hat("mu"), g(Space::Bar, "nu")]],
                vec![]
            ),
            term(
                C::int(-1),
                vec![vec![hat("mu"), g(Space::Bar, "nu"), Dirac::PL]],
                vec![]
            ),
        ])
        .is_zero()
    );
    // a label three times is refused by name
    let err = reduce(
        &[term(
            C::int(1),
            vec![vec![hat("a"), hat("a"), hat("a")]],
            vec![],
        )],
        false,
    )
    .unwrap_err();
    assert!(err.to_string().contains("\"a\" occurs 3 times"), "{err}");
}

/// The planted cubic `(dh - 2)(dh - 4)(dh - 6) phatslash` checked against explicit matrices too (its coefficient
/// vanishes in D = 6, 8, 10; the explicit value is zero there, and the exact
/// coordinate is not).
#[test]
fn the_planted_p1_vanishes_in_the_dimensions_that_miss_it() {
    let hp = || sl(Space::Hat, "p");
    let p1: Vec<Term> = [(-1, 3), (-6, 2), (-8, 1)]
        .iter()
        .map(|(c, k)| term(C::int(*c), vec![nested(*k, vec![hp()])], vec![]))
        .collect();
    let c = reduce(&p1, false).unwrap();
    assert!(!c.is_zero());
    let mut rng = Rng(7);
    for d in [6, 8, 10] {
        let rep = Rep::new(d);
        let w = world(&rep, &mut rng, 1);
        let open = BTreeMap::new();
        assert_eq!(direct(&rep, &w, &p1, &open), 0, "D = {d}");
        assert_eq!(from_coordinates(&rep, &w, &c, &open), 0, "D = {d}");
    }
}

/// The engine's matrices obey the Clifford relations of the metric
/// `diag(+1, -1, ..., -1)` and `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`
/// anticommutes with the barred and commutes with the hatted gammas, as the
/// independent construction of this file does.
#[test]
fn the_engines_matrices_obey_the_conventions() {
    for d in [6, 8, 10] {
        for rep in [Rep::new(d), Rep::own(d)] {
            let n = rep.n;
            for a in 0..d {
                for b in 0..d {
                    let ac = madd(&mm(&rep.g[a], &rep.g[b]), &mm(&rep.g[b], &rep.g[a]));
                    let want = if a == b {
                        scal(&eye(n), mul(2, rep.eta(a)))
                    } else {
                        vec![vec![0; n]; n]
                    };
                    assert_eq!(ac, want, "D = {d}: {{gamma^{a}, gamma^{b}}}");
                }
                let c5 = mm(&rep.g[a], &rep.g5);
                let c5r = mm(&rep.g5, &rep.g[a]);
                let want = if a < 4 { scal(&c5r, P - 1) } else { c5r };
                assert_eq!(c5, want, "D = {d}: gamma5 and gamma^{a}");
            }
            assert_eq!(mm(&rep.g5, &rep.g5), eye(n));
        }
    }
}

// ------------------------------------------------------------------------------------------ text

mod engine_support;

fn vocab(text: &str) -> symbolica::atom::Atom {
    feynkit_renorm::functional::heads();
    // every head written with its namespace (a bare `gamma` is not read as the crate's head)
    let re = |t: &str, h: &str| {
        let mut out = String::new();
        let mut rest = t;
        while let Some(i) = rest.find(&format!("{h}(")) {
            let prev = rest[..i].chars().last();
            out.push_str(&rest[..i]);
            if prev.is_some_and(|c| c.is_alphanumeric() || c == ':' || c == '_') {
                out.push_str(h);
            } else {
                out.push_str(&format!("feynkit_renorm::{h}"));
            }
            rest = &rest[i + h.len()..];
        }
        out.push_str(rest);
        out
    };
    let mut t = text.to_owned();
    for h in [
        "gammabar", "gammahat", "gamma5", "gamma", "eps", "delta", "lor", "spin", "g",
    ] {
        t = re(&t, h);
    }
    symbolica::atom::Atom::parse(&t, "feynkit_renorm", Default::default()).unwrap()
}

/// The crate's vocabulary read as chains: a vocabulary chain gives the
/// coordinates of the same chain given directly; traces in the crate's
/// conventions (`Tr gamma^mu gamma^nu = 4 g^{mu nu}`, `Tr gamma5 gamma^a gamma^b
/// gamma^c gamma^d = -4 i eps^{abcd}`, `Tr 1 = 4`, `d = 4 + dh`); sums with
/// different open spinor ends refused.
#[test]
fn the_vocabulary_is_read_as_chains_and_traces() {
    use feynkit_renorm::dirac_basis::reduce_text;
    let h = feynkit_renorm::functional::heads();
    let _ = h;
    // an open chain: gammabar(lor(1), spin(1), spin(9)) gammahat(lor(2), spin(9), spin(8)) PL(spin(8), spin(2))
    let a = vocab(
        "gammabar(lor(1),spin(1),spin(9))*gammahat(lor(2),spin(9),spin(8))*PL(spin(8),spin(2))*gammahat(lor(2),spin(3),spin(4))",
    );
    let c = reduce_text(&a, false).unwrap();
    let direct = reduce(
        &[term(
            C::int(1),
            vec![
                vec![
                    g(Space::Bar, "llor(1)"),
                    g(Space::Hat, "llor(2)"),
                    Dirac::PL,
                ],
                vec![g(Space::Hat, "llor(2)")],
            ],
            vec![],
        )],
        false,
    )
    .unwrap();
    assert_eq!(c, direct);
    // Tr gamma^mu gamma^nu = 4 g^{mu nu} (the full metric split to compare)
    let tr = reduce_text(
        &vocab("gamma(lor(1),spin(1),spin(2))*gamma(lor(2),spin(2),spin(1))"),
        true,
    )
    .unwrap();
    let want = reduce_text(&vocab("4*g(lor(1),lor(2))"), true).unwrap();
    assert_eq!(tr, want);
    // Tr gamma5 gamma^a gamma^b gamma^c gamma^d = -4 i eps^{abcd}
    let tr5 = reduce_text(
        &vocab(
            "gamma5(spin(1),spin(2))*gamma(lor(1),spin(2),spin(3))*gamma(lor(2),spin(3),spin(4))*gamma(lor(3),spin(4),spin(5))*gamma(lor(4),spin(5),spin(1))",
        ),
        false,
    )
    .unwrap();
    let want5 = reduce_text(&vocab("-4*𝑖*eps(lor(1),lor(2),lor(3),lor(4))"), false).unwrap();
    assert_eq!(tr5, want5);
    // a spinor delta closed on itself: Tr 1 = 4; d = 4 + dh
    let c = reduce_text(&vocab("delta(spin(1),spin(1))*d"), false).unwrap();
    assert_eq!(c.0.values().next().unwrap().to_string(), "4*dh + 16");
    // couplings and group tensors are kept whole
    let c = reduce_text(
        &vocab("gs*T(adj(G,1),fund(G,1),fund(G,2))*gammabar(lor(1),spin(1),spin(2))"),
        false,
    )
    .unwrap();
    assert_eq!(c.0.keys().next().unwrap().whole.len(), 2);
    // different open ends in one sum: refused
    let err = reduce_text(
        &vocab("gammabar(lor(1),spin(1),spin(2)) + gammabar(lor(1),spin(3),spin(4))"),
        false,
    )
    .unwrap_err();
    assert!(
        err.to_string().contains("different open spinor ends"),
        "{err}"
    );
}

/// The one-family all-order basis (both ghost numbers): every element's vertex
/// functions on its classes are reduced exactly; a barred (`b`) element has
/// every coordinate four-dimensional (no hatted Dirac rank, no hatted bosonic
/// factor, no `dh`), an evanescent (`e`) element none; the sterile elements
/// carry the hatted rank 1. Times per element are printed (the speed record).
#[test]
#[ignore = "slow: every element of the one-family all-order basis"]
fn the_all_order_basis_splits_exactly() {
    use feynkit_renorm::{
        dirac_basis::{c12_split, reduce_text},
        functional::{LocalFunctional, standard_legs},
        spec::Model,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let fields = model.fields();
    for g in [0, 1] {
        let doc = engine_support::json(&format!("bases/sm_one_family_all_order_g{g}.json.gz"));
        let t0 = std::time::Instant::now();
        let (mut n, mut objects, mut b1, mut max_b) = (0usize, 0usize, 0usize, 0usize);
        let mut worst = (0.0f64, String::new());
        let (mut t_red, mut worst_red) = (0.0f64, 0.0f64);
        for e in doc["elements"].as_array().unwrap() {
            let name = e["name"].as_str().unwrap();
            let f = LocalFunctional::from_oracle(fields, e["density"].as_str().unwrap()).unwrap();
            let te = std::time::Instant::now();
            let (mut four_any, mut hat_any) = (false, false);
            for class in f.leg_classes(fields).unwrap() {
                let legs = standard_legs(fields, &class).unwrap();
                let v = f.vertex_function(fields, &legs, true).unwrap();
                // split_bosonic: a full metric or momentum is its barred plus hatted parts here
                // (a statement about the element's form, not a C12 decision)
                let tr = std::time::Instant::now();
                let c =
                    reduce_text(&v, true).unwrap_or_else(|err| panic!("{name} {class:?}: {err}"));
                let dr = tr.elapsed().as_secs_f64();
                t_red += dr;
                worst_red = worst_red.max(dr);
                let (four, hat) = c12_split(&c);
                four_any |= !four.is_zero();
                hat_any |= !hat.is_zero();
                max_b = max_b.max(c.max_b());
                b1 += usize::from(c.max_b() == 1);
                objects += 1;
            }
            let dt = te.elapsed().as_secs_f64();
            if dt > worst.0 {
                worst = (dt, name.to_owned());
            }
            let barred = name.contains("_b");
            if barred {
                assert!(
                    four_any && !hat_any,
                    "{name}: a b element with a hatted coordinate"
                );
            } else {
                assert!(
                    hat_any && !four_any,
                    "{name}: an e element with a four-dimensional coordinate"
                );
            }
            n += 1;
        }
        println!(
            "BASIS g={g} elements={n} vertex_functions={objects} with_b1={b1} max_b={max_b} seconds={:.2} reduction_seconds={t_red:.3} worst_reduction={:.4}s worst_element={:.3}s ({})",
            t0.elapsed().as_secs_f64(),
            worst_red,
            worst.0,
            worst.1
        );
    }
}

/// Worst-case chains: `o` open non-barred slots (full gammas with open indices
/// and a full slash) inside `k` nested full contracted pairs, between
/// projectors; on one line and split over two lines with crossed
/// contractions. Every Standard-Model class has `o <= 4` (the Lorentz indices
/// of its legs plus its superficial degree); the table goes to twice that and
/// beyond. Times printed (the speed record).
#[test]
#[ignore = "slow: timing table"]
fn worst_case_chains_are_reduced_fast() {
    let f = |l: &str| g(Space::Full, l);
    // ascending sizes; the table stops after the first case above 60 s (reported, not hidden)
    for (o, k) in [
        (1, 0),
        (2, 0),
        (2, 1),
        (3, 1),
        (4, 0),
        (4, 1),
        (4, 2),
        (5, 2),
        (6, 2),
        (4, 3),
        (6, 3),
        (8, 0),
        (8, 2),
        (8, 4),
    ] {
        // optional: one case only (`FEYNKIT_RENORM_WORST_CASE=o,k`)
        if let Ok(only) = std::env::var("FEYNKIT_RENORM_WORST_CASE")
            && only != format!("{o},{k}")
        {
            continue;
        }
        // one line: PL [k nested full pairs around (o - 1 open full gammas, a full slash)] PR
        let mut inner: Vec<Dirac> = (0..o - 1).map(|j| f(&format!("o{j}"))).collect();
        inner.push(sl(Space::Full, "p"));
        let mut w = inner;
        for j in 0..k {
            let a = format!("a{j}");
            let mut x = vec![f(&a)];
            x.extend(w);
            x.push(f(&a));
            w = x;
        }
        let mut line = vec![Dirac::PL];
        line.extend(w);
        line.push(Dirac::PR);
        let h = o + 2 * k;
        let t0 = std::time::Instant::now();
        let c = reduce(&[term(C::int(1), vec![line], vec![])], false).unwrap();
        let one = t0.elapsed().as_secs_f64();
        // two lines: the open slots split, the k pairs crossed between the lines
        let mut l1 = vec![Dirac::PL];
        let mut l2 = vec![Dirac::PR];
        for j in 0..k {
            let a = format!("a{j}");
            l1.push(f(&a));
            l2.push(f(&a));
        }
        for j in 0..o {
            let s = f(&format!("o{j}"));
            if j % 2 == 0 { l1.push(s) } else { l2.push(s) }
        }
        // two lines with crossed full pairs: the output alone (explicit barred components on both
        // lines) passes 10^6 coordinates above h = 10; reported, not run
        if h > 10 {
            eprintln!(
                "WORST o={o} k={k} h={h}: one line {one:.4} s ({} coordinates, max b {}), two lines not run (h > 10)",
                c.0.len(),
                c.max_b()
            );
            if one > 60.0 {
                break;
            }
            continue;
        }
        let t1 = std::time::Instant::now();
        let c2 = reduce(&[term(C::int(1), vec![l1, l2], vec![])], false).unwrap();
        let two = t1.elapsed().as_secs_f64();
        eprintln!(
            "WORST o={o} k={k} h={h}: one line {:.4} s ({} coordinates, max b {}), two lines {:.4} s ({} coordinates, max b {})",
            one,
            c.0.len(),
            c.max_b(),
            two,
            c2.0.len(),
            c2.max_b()
        );
        if one + two > 60.0 {
            eprintln!("WORST stop: o={o} k={k} took {:.1} s", one + two);
            break;
        }
    }
}

/// The one decision: a functional (text) is decided exactly and the decision
/// by dimensions is a cross-check (a disagreement refused, naming both);
/// numbers without text keep the decision by dimensions.
#[test]
fn the_decision_on_text_is_exact_and_cross_checked() {
    use feynkit_renorm::{
        dirac_basis::{DecisionRule, ReduceError, ZeroDecision, decide_zero, functional_is_zero},
        functional::LocalFunctional,
        spec::Model,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let fields = model.fields();
    let doc = engine_support::json("bases/sm_one_family_all_order_g0.json.gz");
    let e = &doc["elements"][0];
    let f = LocalFunctional::from_oracle(fields, e["density"].as_str().unwrap()).unwrap();
    assert!(!functional_is_zero(&f, &model).unwrap());
    let exact1 = DecisionRule::exact_at_orders([1]).unwrap();
    assert_eq!(
        decide_zero(Some(&f), &model, false, "D = [6, 8]", &exact1, Some(1), &feynkit_renorm::exact::ZeroFields::standard()).unwrap(),
        ZeroDecision::Exact {
            zero: false,
            dimensions: "D = [6, 8]".into(),
            fields: Default::default()
        }
    );
    let err = decide_zero(
        Some(&f),
        &model,
        true,
        "D = [6, 8]",
        &DecisionRule::interim(),
        Some(1),
        &feynkit_renorm::exact::ZeroFields::standard(),
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            ReduceError::Disagree {
                exact: false,
                by_dimensions: true,
                ..
            }
        ) && err.to_string().contains("D = [6, 8]"),
        "{err}"
    );
    // numbers (no text): the decision by dimensions, named as such
    assert_eq!(
        decide_zero(
            None,
            &model,
            true,
            "D = [6, 8, 10]",
            &DecisionRule::interim(),
            None,
            &feynkit_renorm::exact::ZeroFields::standard()
        )
        .unwrap(),
        ZeroDecision::Numbers {
            zero: true,
            dimensions: "D = [6, 8, 10]".into(),
            fields: Default::default()
        }
    );
}

/// By default the dimension rule decides and the exact reduction
/// cross-checks, and the record names the dimension rule; the exact rule
/// decides only at orders the caller named (no order, or order 0, refused); the
/// selection is written into the run record with the counts, and a record
/// without it is refused.
#[test]
fn the_interim_rule_decides_by_dimensions_unless_exact_orders_are_named() {
    use feynkit_renorm::{
        dirac_basis::{
            DIMENSIONS_AGREED, DecisionRule, ZeroDecision, ZeroDecisionCounts,
            decide_key_difference, decide_zero,
        },
        functional::LocalFunctional,
        spec::Model,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let doc = engine_support::json("bases/sm_one_family_all_order_g0.json.gz");
    let f = LocalFunctional::from_oracle(
        model.fields(),
        doc["elements"][0]["density"].as_str().unwrap(),
    )
    .unwrap();
    assert!(DecisionRule::exact_at_orders([]).is_err());
    assert!(DecisionRule::exact_at_orders([0, 1]).is_err());
    assert_eq!(DecisionRule::default(), DecisionRule::interim());
    let interim = DecisionRule::interim();
    let exact1 = DecisionRule::exact_at_orders([1]).unwrap();
    let dims = "D = [6, 8]";
    // the default: the dimension rule decided, the exact cross-check agreed
    let d = decide_zero(Some(&f), &model, false, dims, &interim, Some(1), &feynkit_renorm::exact::ZeroFields::standard()).unwrap();
    assert_eq!(
        d,
        ZeroDecision::Dimensions {
            zero: false,
            dimensions: dims.into(),
            fields: Default::default()
        }
    );
    assert_eq!(d.rule(), DIMENSIONS_AGREED);
    assert!(
        d.record().contains("dimensions; exact cross-check agreed"),
        "{}",
        d.record()
    );
    assert_eq!(
        (d.exact(), d.agreed(), d.zero()),
        (None, Some(false), false)
    );
    // the exact rule only at the named order
    for (order, exact) in [(Some(1), true), (Some(2), false), (None, false)] {
        let d = decide_zero(Some(&f), &model, false, dims, &exact1, order, &feynkit_renorm::exact::ZeroFields::standard()).unwrap();
        assert_eq!(d.exact().is_some(), exact, "{order:?}: {}", d.record());
        assert_eq!(d.agreed(), Some(false));
    }
    let a = symbolica::atom::Atom::var(symbolica::symbol!("feynkit_renorm::n1_x"));
    let d = decide_key_difference(&a, &a, &model, true, dims, &interim, Some(2)).unwrap();
    assert_eq!(d.rule(), DIMENSIONS_AGREED);
    let d = decide_key_difference(&a, &a, &model, true, dims, &exact1, Some(1)).unwrap();
    assert_eq!(d.rule(), "exact");
    // the selection in the run record
    let counts = ZeroDecisionCounts::of(&exact1, [("f", &d)]);
    let json = counts.to_json();
    assert_eq!(json["decision_rule"], exact1.record());
    assert!(exact1.record().starts_with("exact at orders [1]"));
    assert!(interim.record().starts_with("interim"));
    assert_eq!(ZeroDecisionCounts::from_json(&json).unwrap(), counts);
    let mut bare = json.clone();
    bare.as_object_mut().unwrap().remove("decision_rule");
    assert!(ZeroDecisionCounts::from_json(&bare).is_err());
}

/// A refusal of the exact reduction by size is an outcome the caller must
/// match, with the reason by name, never the dimensions' answer passed off as
/// the exact one (nor a zero): the BRST breaking of the one-family model
/// (non-zero), decided once freely and once with a state limit of 1, through
/// both certified zero tests; the count by rule.
#[test]
fn a_refusal_by_size_is_a_named_outcome_never_a_silent_decision() {
    use feynkit_renorm::{
        brst::Brst,
        dirac_basis::{ExactRefusal, ZeroDecision, count_by_rule, with_state_limit},
        spec::Model,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let brst = Brst::new(&model);
    let x = brst.breaking().unwrap();
    let mut all = Vec::new();
    for (f, value) in [(x, false)] {
        let free = feynkit_renorm::orders::certified_zero(&model, f).unwrap();
        assert_eq!(free.agreed(), Some(value), "{}", free.record());
        for limited in [
            with_state_limit(1, || feynkit_renorm::orders::certified_zero(&model, f)).unwrap(),
            with_state_limit(1, || feynkit_renorm::baction::certified_zero(&model, f)).unwrap(),
        ] {
            match &limited {
                ZeroDecision::DimensionsAfterRefusal {
                    zero,
                    dimensions,
                    refusal:
                        ExactRefusal::Size {
                            step: "reduction",
                            what: "products of one step",
                            size,
                            limit: 1,
                        },
                    ..
                } => {
                    assert_eq!(*zero, value);
                    assert!(*size > 1 && dimensions.starts_with("D = ["));
                }
                other => panic!("not a named refusal: {other:?}"),
            }
            assert_eq!(limited.agreed(), None);
            assert!(
                limited.record().contains("refused") && limited.to_json()["refusal"].is_string(),
                "{}",
                limited.record()
            );
            all.push(limited);
        }
        all.push(free);
    }
    let counts = count_by_rule(&all);
    assert_eq!(
        counts.get(feynkit_renorm::dirac_basis::DIMENSIONS_AGREED),
        Some(&1),
        "{counts:?}"
    );
    assert_eq!(
        counts.get("dimensions (exact refused: reduction: too large: products of one step)"),
        Some(&2),
        "{counts:?}"
    );
}

/// The library writer of the zero decisions: a refusal of the exact decision planted in a match
/// result (a real one, under a state limit of one) appears in the store's run record and in the run
/// report's lines that the writer returns; a second result of the same order adds to the record; a
/// result under another selection of the rule is refused.
#[test]
fn the_library_writer_records_a_planted_refusal_in_the_store_and_the_run_report() {
    use feynkit_renorm::{
        brst::Brst,
        dirac_basis::{DecisionRule, with_state_limit},
        matching::SingularResult,
        orders::certified_zero,
        spec::Model,
        store::OrderStore,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let x = Brst::new(&model).breaking().unwrap().clone();
    let refused = with_state_limit(1, || certified_zero(&model, &x)).unwrap();
    let agreed = certified_zero(&model, &x).unwrap();
    let result =
        |rule: DecisionRule, decisions: Vec<(&str, feynkit_renorm::dirac_basis::ZeroDecision)>| {
            SingularResult {
                decision_rule: rule,
                elements: Vec::new(),
                coefficients: BTreeMap::new(),
                four_dimensional: BTreeMap::new(),
                constants: BTreeMap::new(),
                evanescent: decisions
                    .into_iter()
                    .map(|(n, d)| (n.to_owned(), (BTreeMap::new(), d)))
                    .collect(),
                directions: Vec::new(),
                closure_rank: 0,
                fit_rows: 0,
                unmatched_directions: Vec::new(),
            }
        };
    let res = result(
        DecisionRule::interim(),
        vec![("E_planted", refused.clone()), ("E_ok", agreed.clone())],
    );
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    let report = store.record_match_decisions(&res).unwrap();
    assert!(
        report
            .iter()
            .any(|l| l.contains("REFUSED BY THE EXACT DECISION: E_planted")
                && l.contains("products of one step")),
        "{report:?}"
    );
    let text = store.to_json().unwrap();
    assert!(
        text.contains("E_planted") && text.contains("decision_rule"),
        "{text}"
    );
    let back = OrderStore::from_json(&model, &text).unwrap();
    let rec = back.zero_decisions(1).unwrap().unwrap();
    assert_eq!(rec.refused(), 1);
    assert_eq!(rec.by_rule.values().sum::<usize>(), 2);
    // a second result of the order adds to the record
    let report = store
        .record_match_decisions(&result(DecisionRule::interim(), vec![("E_second", agreed)]))
        .unwrap();
    assert_eq!(
        store
            .zero_decisions(1)
            .unwrap()
            .unwrap()
            .by_rule
            .values()
            .sum::<usize>(),
        3
    );
    assert!(report.iter().any(|l| l.contains("E_planted")), "{report:?}");
    // another selection in the same record: refused
    let other = result(
        DecisionRule::exact_at_orders([1]).unwrap(),
        vec![("E", refused)],
    );
    assert!(store.record_match_decisions(&other).is_err());
}

/// The rule-1 bound from key text (the object as delivered): hatted Dirac rank
/// and hatted bosonic factors with an open index in `h`, hatted scalar products
/// and hatted traces in `t`; a full object counts by its hatted part; a purely
/// barred object has no bound and is not hatted.
#[test]
fn the_bound_is_counted_on_the_exact_coordinates() {
    use feynkit_renorm::dirac_basis::{declaration_from_keys, reduce_text, rule1_bound};
    let b = |s: &str| rule1_bound(&reduce_text(&vocab(s), true).unwrap());
    // gammahat^mu gammahat^nu between spinors: rank 2 (and the metric part ghat^{mu nu}: one open object)
    let x = b("gammahat(lor(1),spin(1),spin(2))*gammahat(lor(2),spin(2),spin(3))");
    assert_eq!((x.h, x.t, x.hatted), (2, 0, true));
    // a full metric with open indices: its hatted part counts once in h
    let x = b("g(lor(1),lor(2))");
    assert_eq!((x.h, x.t, x.hatted), (1, 0, true));
    // a hatted scalar product: t
    let x = b("sphat(1,2)");
    assert_eq!((x.h, x.t, x.hatted), (0, 1, true));
    // a hatted trace ghat^mu_mu = dh: t
    let x = b("ghat(lor(1),lor(1))");
    assert_eq!((x.h, x.t, x.hatted), (0, 1, true));
    // purely barred
    let x = b("gbar(lor(1),lor(2))*spbar(1,2)*gammabar(lor(3),spin(1),spin(2))");
    assert_eq!((x.h, x.t, x.hatted), (0, 0, false));
    // d - 4 = dh is hatted, 4 is not; their sum keeps the dh part
    let x = b("d");
    assert_eq!((x.h, x.t, x.hatted), (0, 1, true));
    let d = declaration_from_keys(
        &[vocab("gbar(lor(1),lor(2))"), vocab("sphat(1,2)")],
        "a provider",
    )
    .unwrap();
    assert_eq!((d.bound.h, d.bound.t, d.bound.hatted), (0, 1, true));
    assert!(d.from.contains("the keys of this class") && d.by == "a provider");
}

/// Why a zero decision splits full bosonic objects: kept whole (the C12
/// form), a full `p^a` and `pbar^a + phat^a` are different keys of one value,
/// so `p^a - pbar^a - phat^a` is non-zero there and zero only when split
/// (the decision on a functional, `functional_coordinates`, splits; the slow
/// tests of the B action found the disagreement with the dimension rule when
/// it did not).
#[test]
fn a_zero_decision_needs_full_bosonic_objects_split() {
    let mom = |s: Space| Bosonic::Mom(s, "p".into(), "a".into());
    let terms = [
        term(C::int(1), vec![], vec![mom(Space::Full)]),
        term(C::int(-1), vec![], vec![mom(Space::Bar)]),
        term(C::int(-1), vec![], vec![mom(Space::Hat)]),
    ];
    assert!(reduce(&terms, true).unwrap().is_zero());
    assert!(!reduce(&terms, false).unwrap().is_zero());
}

/// The group decision on coordinates (`vanishes_modulo_group`): opaque group
/// factors kept whole by the reduction are evaluated on the explicit tables,
/// so a sum zero by `[T^a, T^b] = i f^{abc} T^c` or by a renamed summed label
/// is zero, a non-zero group structure stays non-zero (the B-action slow
/// tests found the exact decision saying non-zero on `T^a eps` sums before).
#[test]
fn opaque_group_factors_are_decided_on_their_tables() {
    use feynkit_renorm::{
        dirac_basis::vanishes_modulo_group,
        fields::Space as L,
        functional::{heads, label},
        spec::Model,
    };
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let adj = |n| {
        label(
            &L::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let fund = |n| {
        label(
            &L::Fundamental {
                factor: "G".into(),
                dim: 3,
            },
            n,
        )
    };
    let (a, b, c, i, j, k, m) = (adj(0), adj(1), adj(2), fund(0), fund(1), fund(2), fund(3));
    let key = |fs: Vec<Atom>| Key {
        lines: vec![],
        barred: vec![],
        hatted: vec![],
        whole: fs
            .iter()
            .map(|f| Whole::Opaque(f.to_canonical_string()))
            .collect(),
    };
    let coords = |ts: Vec<(C, Vec<Atom>)>| {
        let mut out = Coordinates::default();
        for (x, fs) in ts {
            let k = key(fs);
            let mut p = out.0.remove(&k).unwrap_or_default();
            p.add_assign(&Poly::constant(x));
            out.0.insert(k, p);
        }
        out
    };
    let t = |x: &Atom, y: &Atom, z: &Atom| h.t.call((x, y, z));
    // [T^a, T^b] - i f^{abc} T^c
    let comm = coords(vec![
        (C::int(1), vec![t(&a, &i, &k), t(&b, &k, &j)]),
        (C::int(-1), vec![t(&b, &i, &k), t(&a, &k, &j)]),
        (C::i().neg(), vec![h.f.call((&a, &b, &c)), t(&c, &i, &j)]),
    ]);
    assert!(!comm.is_zero());
    assert!(vanishes_modulo_group(&comm, &model).unwrap());
    // a renamed summed label
    let renamed = coords(vec![
        (C::int(1), vec![t(&a, &i, &k), t(&b, &k, &j)]),
        (C::int(-1), vec![t(&a, &i, &m), t(&b, &m, &j)]),
    ]);
    assert!(vanishes_modulo_group(&renamed, &model).unwrap());
    // not zero: T^a T^b alone; a label summed in one term and open in another
    assert!(
        !vanishes_modulo_group(
            &coords(vec![(C::int(1), vec![t(&a, &i, &k), t(&b, &k, &j)])]),
            &model
        )
        .unwrap()
    );
    let mixed = coords(vec![
        (C::int(1), vec![t(&a, &i, &k), t(&b, &k, &j)]),
        (C::int(1), vec![t(&a, &k, &j)]),
    ]);
    // (summed labels are renamed canonically first, so a name shared by an open
    // and a summed label is no collision; the sum is not zero)
    assert!(!matches!(vanishes_modulo_group(&mixed, &model), Ok(true)));
}

/// Planted objects of the group decision: a sum that vanishes
/// only by an SU(2) identity (`T^a eps` is symmetric: `(T^a eps)_{ij} -
/// (T^a eps)_{ji} = 0`) is zero; the same with the wrong sign is not; a sum
/// zero only by renaming summed FLAVOUR labels of opaque matrices (no table:
/// decided by the canonical renaming) is zero, and with a transposed matrix
/// is not; the decision does not depend on the order of tied factors.
#[test]
fn planted_group_and_flavour_zeros_and_non_zeros_are_decided_right() {
    use feynkit_renorm::{
        dirac_basis::vanishes_modulo_group,
        fields::Space as L,
        functional::{heads, label},
        spec::Model,
    };
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let adj = |n| {
        label(
            &L::Adjoint {
                factor: "W".into(),
                dim: 3,
            },
            n,
        )
    };
    let fund = |n| {
        label(
            &L::Fundamental {
                factor: "W".into(),
                dim: 2,
            },
            n,
        )
    };
    let flav = |n| label(&L::Flavour { dim: 3 }, n);
    let coords = |ts: Vec<(C, Vec<Atom>)>| {
        let mut out = Coordinates::default();
        for (x, fs) in ts {
            let k = Key {
                lines: vec![],
                barred: vec![],
                hatted: vec![],
                whole: fs
                    .iter()
                    .map(|f| Whole::Opaque(f.to_canonical_string()))
                    .collect(),
            };
            let mut p = out.0.remove(&k).unwrap_or_default();
            p.add_assign(&Poly::constant(x));
            if !p.is_zero() {
                out.0.insert(k, p);
            }
        }
        out
    };
    let (a, i, j, k, m) = (
        adj(10),
        fund(11),
        fund(12),
        fund(1_000_001),
        fund(1_000_002),
    );
    let te = |x: &Atom, y: &Atom, s: &Atom| vec![h.t.call((&a, x, s)), h.epsf.call((s, y))];
    let sym = coords(vec![
        (C::int(1), te(&i, &j, &k)),
        (C::int(-1), te(&j, &i, &m)),
    ]);
    assert!(!sym.is_zero());
    assert!(vanishes_modulo_group(&sym, &model).unwrap());
    let anti = coords(vec![
        (C::int(1), te(&i, &j, &k)),
        (C::int(1), te(&j, &i, &m)),
    ]);
    assert!(!vanishes_modulo_group(&anti, &model).unwrap());
    // Jacobi: f^{abe} f^{ecd} + f^{bce} f^{ead} + f^{cae} f^{ebd} = 0 (SU(3), the
    // summed label named differently in each term); one sign flipped: not zero
    let g8 = |n| {
        label(
            &L::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let (ga, gb, gc, gd) = (g8(1), g8(2), g8(3), g8(4));
    let (e1, e2, e3) = (g8(3_000_001), g8(3_000_002), g8(3_000_003));
    let ff = |x: &Atom, y: &Atom, z: &Atom, w: &Atom, e: &Atom| {
        vec![h.f.call((x, y, e)), h.f.call((e, z, w))]
    };
    let jac = |s: i64| {
        coords(vec![
            (C::int(1), ff(&ga, &gb, &gc, &gd, &e1)),
            (C::int(1), ff(&gb, &gc, &ga, &gd, &e2)),
            (C::int(s), ff(&gc, &ga, &gb, &gd, &e3)),
        ])
    };
    assert!(!jac(1).is_zero());
    assert!(vanishes_modulo_group(&jac(1), &model).unwrap());
    assert!(!vanishes_modulo_group(&jac(-1), &model).unwrap());
    // flavour: y(f1, s) z(s, f2) - y(f1, s') z(s', f2) = 0; with z transposed in
    // the second term it is not
    let (y, z) = (
        symbolica::symbol!("planted_y"),
        symbolica::symbol!("planted_z"),
    );
    let (f1, f2, s1, s2) = (flav(21), flav(22), flav(2_000_001), flav(2_000_002));
    let yz = |s: &Atom, tr: bool| {
        vec![
            y.call((&f1, s)),
            if tr {
                z.call((&f2, s))
            } else {
                z.call((s, &f2))
            },
        ]
    };
    let ren = coords(vec![
        (C::int(1), yz(&s1, false)),
        (C::int(-1), yz(&s2, false)),
    ]);
    assert!(vanishes_modulo_group(&ren, &model).unwrap());
    let tr = coords(vec![
        (C::int(1), yz(&s1, false)),
        (C::int(-1), yz(&s2, true)),
    ]);
    assert!(!vanishes_modulo_group(&tr, &model).unwrap());
    // tied factors: y(s, t) y(t, s) - y(t', s') y(s', t') = 0 (a trace, two
    // factors with the same masked text)
    let (t1, t2) = (flav(2_000_003), flav(2_000_004));
    let tie = coords(vec![
        (C::int(1), vec![y.call((&s1, &t1)), y.call((&t1, &s1))]),
        (C::int(-1), vec![y.call((&t2, &s2)), y.call((&s2, &t2))]),
    ]);
    assert!(vanishes_modulo_group(&tie, &model).unwrap());
}

/// Named scalars are keyed by their full namespaced name, so two symbols of one
/// name in two namespaces never cancel. The three objects, and every pair of
/// namespaces of the port's vocabulary for the names of the model's factors and
/// a set of parameter names; both modes; and the zero decision on coordinates.
#[test]
fn same_named_symbols_of_different_namespaces_never_cancel() {
    use feynkit_renorm::{
        dirac_basis::{reduce_text, vanishes_modulo_group},
        spec::Model,
    };
    use symbolica::atom::Atom;
    // the heads first: a parse must not define them without their attributes
    let _ = feynkit_renorm::functional::heads();
    let model = Model::builtin("sm_one_family").unwrap();
    let x = "gammabar(lor(1),spin(1),spin(90))";
    let check = |a: &str, b: &str| {
        let text = format!("{a}*{x} - {b}*{x}");
        let e = Atom::parse(&text, "feynkit_renorm", Default::default()).unwrap();
        for split in [false, true] {
            let c = reduce_text(&e, split).unwrap();
            assert!(!c.is_zero(), "decided zero: {text} (split {split})");
            assert!(
                !vanishes_modulo_group(&c, &model).unwrap(),
                "group step zero: {text}"
            );
        }
    };
    check("feynkit_renorm_param::y", "feynkit_renorm_cparam::y");
    check("feynkit_renorm_factor::G", "feynkit_renorm_param::G");
    check("x9", "feynkit_renorm_param::x9");
    let namespaces = [
        "feynkit_renorm",
        "feynkit_renorm_param",
        "feynkit_renorm_cparam",
        "feynkit_renorm_factor",
        "feynkit_renorm_field",
        "feynkit_renorm_forest",
        "feynkit_renorm_ufo",
        "feynkit_renorm_oracle",
        "feynkit_renorm_writer",
        "feynkit_renorm_rules",
    ];
    let mut names: Vec<String> = model
        .group()
        .factors()
        .iter()
        .map(|f| f.name().to_owned())
        .collect();
    names.extend(
        [
            "g", "gs", "gp", "y", "yu", "yd", "ye", "lam", "v", "mu2", "x9",
        ]
        .map(String::from),
    );
    for n in &names {
        for (i, a) in namespaces.iter().enumerate() {
            for b in &namespaces[i + 1..] {
                check(&format!("{a}::{n}"), &format!("{b}::{n}"));
            }
        }
    }
    // the same symbol in the same namespace does cancel
    let e = Atom::parse(
        format!("feynkit_renorm_param::y*{x} - feynkit_renorm_param::y*{x}"),
        "feynkit_renorm",
        Default::default(),
    )
    .unwrap();
    assert!(reduce_text(&e, true).unwrap().is_zero());
}

/// The reduction refuses by size, by name (`TooLarge`), on the number of terms and of coordinates.
#[test]
fn the_reduction_refuses_by_size() {
    use feynkit_renorm::dirac_basis::{ReduceError, reduce_text_limited};
    use symbolica::atom::Atom;
    let _ = feynkit_renorm::functional::heads();
    let e = Atom::parse(
        "x1*gammabar(lor(1),spin(1),spin(2)) + x2*gammabar(lor(1),spin(1),spin(2)) + x3*gammahat(lor(1),spin(1),spin(2))",
        "feynkit_renorm",
        Default::default(),
    )
    .unwrap();
    assert!(reduce_text_limited(&e, true, 3, 10).is_ok());
    assert!(matches!(
        reduce_text_limited(&e, true, 2, 10),
        Err(ReduceError::TooLarge { what: "terms", .. })
    ));
    assert!(matches!(
        reduce_text_limited(&e, true, 3, 2),
        Err(ReduceError::TooLarge {
            what: "coordinates",
            ..
        })
    ));
}

/// The two objects that catch the mutants the default tests miss. m15 (the sign
/// of the canonical renaming of a cross-line hatted dummy): `gammahat^5
/// gammahat^9 (x) gammahat_5` and a three-slot variant, against explicit
/// matrices in D = 6 and 8, both modes; m17 (the full metric trace `g^mu_mu =
/// 4 + dh`): `g^mu_mu - 4 - ghat^mu_mu` is zero and `gbar^mu_mu - 4` is zero.
#[test]
fn objects_that_catch_a_wrong_reduction() {
    use feynkit_renorm::dirac_basis::reduce_text;
    use symbolica::atom::Atom;
    let _ = feynkit_renorm::functional::heads();
    let objects = [
        vec![vec![hat("5"), hat("9")], vec![hat("5")]],
        vec![
            vec![hat("5"), hat("3"), g(Space::Bar, "2")],
            vec![hat("3"), hat("5"), hat("1")],
        ],
    ];
    let mut rng = Rng(0x005e_ed15);
    for lines in objects {
        let terms = vec![term(C::int(1), lines, vec![])];
        for split in [false, true] {
            let c = reduce(&terms, split).unwrap();
            for d in [6, 8] {
                let rep = Rep::new(d);
                for _ in 0..4 {
                    assert!(
                        check(&rep, &terms, &mut rng, &c),
                        "m15 object in D = {d}: {terms:?}"
                    );
                }
            }
        }
    }
    let x = "gammabar(lor(2),spin(1),spin(2))";
    for (text, what) in [
        (
            format!("g(lor(1),lor(1))*{x} - 4*{x} - ghat(lor(1),lor(1))*{x}"),
            "g - 4 - ghat",
        ),
        (format!("gbar(lor(1),lor(1))*{x} - 4*{x}"), "gbar - 4"),
    ] {
        let e = Atom::parse(&text, "feynkit_renorm", Default::default()).unwrap();
        for split in [false, true] {
            assert!(
                reduce_text(&e, split).unwrap().is_zero(),
                "m17: {what} (split {split})"
            );
        }
    }
}

/// A label summed between a barred and a hatted place is a zero decided before
/// any enumeration, across a line and a trace; the same term with that label
/// full in the trace outgrows the state limit inside its one term and is
/// refused by size (never run to the memory ceiling); a small object under a
/// tiny limit is refused, under the default limit reduced.
#[test]
fn a_bar_hat_summed_label_is_zero_at_once_and_a_large_term_is_refused_by_size() {
    use feynkit_renorm::dirac_basis::{ReduceError, peak_states, reduce_text, with_state_limit};
    let zero = "((3/2))*gammabar(lor(8),spin(1),spin(100))*gamma5(spin(100),spin(101))*PL(spin(101),spin(102))*gammabar(lor(15),spin(102),spin(103))*gammabar(lor(13),spin(103),spin(104))*gamma(lor(14),spin(104),spin(90))*gamma(lor(1),spin(2),spin(200))*gammabar(lor(7),spin(200),spin(201))*gamma(lor(12),spin(201),spin(202))*gammabar(lor(7),spin(202),spin(203))*gamma(lor(2),spin(203),spin(204))*PL(spin(204),spin(91))*gamma(lor(3),spin(1000),spin(1001))*gamma(lor(9),spin(1001),spin(1002))*gamma(lor(10),spin(1002),spin(1003))*gammahat(lor(13),spin(1003),spin(1004))*gamma5(spin(1004),spin(1005))*gamma(lor(1),spin(1005),spin(1000))*p(q1,lor(5))*p(q3,lor(6))*eps(lor(6),lor(4),lor(3),lor(5))*p(q3,lor(8))*p(q2,lor(9))*g(lor(10),lor(11))*p(q1,lor(11))*p(q2,lor(12))*p(q3,lor(14))*gbar(lor(15),lor(16))*p(q2,lor(16))";
    let t0 = std::time::Instant::now();
    let c = reduce_text(&vocab(zero), false).unwrap();
    assert!(c.0.is_empty(), "{} coordinates", c.0.len());
    assert!(t0.elapsed().as_secs() < 10, "{:?}", t0.elapsed());
    let large = zero.replace("gammahat(lor(13)", "gamma(lor(13)");
    assert_ne!(large, zero);
    let t0 = std::time::Instant::now();
    match with_state_limit(20_000, || reduce_text(&vocab(&large), false)) {
        Err(ReduceError::TooLarge { what, size, limit }) => {
            assert_eq!((what, limit), ("products of one step", 20_000));
            assert!(size > limit);
        }
        other => panic!("not refused by size: {:?}", other.map(|c| c.0.len())),
    }
    assert!(t0.elapsed().as_secs() < 60, "{:?}", t0.elapsed());
    let small =
        "gamma(lor(1),spin(1),spin(2))*gamma(lor(2),spin(2),spin(3))*gamma(lor(1),spin(3),spin(4))";
    assert!(matches!(
        with_state_limit(1, || reduce_text(&vocab(small), false)),
        Err(ReduceError::TooLarge { .. })
    ));
    assert!(!reduce_text(&vocab(small), false).unwrap().0.is_empty());
    assert!(peak_states() > 1);
}

/// The group step refuses by size before it takes memory: an object with
/// twelve open group labels (a dense array of 3^4 8^8 entries) is refused by
/// name at once, never evaluated; an intermediate tensor above its limit is
/// refused while it grows; a refusal of the group step reaches the zero
/// decision as a named outcome (the dimensions decide alone, recorded).
#[test]
fn the_group_step_refuses_by_size_before_it_takes_memory() {
    use feynkit_renorm::{
        brst::Brst,
        dirac_basis::{
            ExactRefusal, ReduceError, ZeroDecision, group_entries_bound, vanishes_modulo_group,
            with_group_limit,
        },
        exact::PrimeField,
        fields::Space as L,
        fingerprint::{FingerprintError, ISign},
        functional::{heads, label},
        groups::explicit::GroupEvaluator,
        spec::Model,
    };
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm_one_family").unwrap();
    let h = heads();
    let adj = |n| {
        label(
            &L::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let fund = |n| {
        label(
            &L::Fundamental {
                factor: "G".into(),
                dim: 3,
            },
            n,
        )
    };
    let coords = |ts: Vec<(C, Vec<Atom>)>| {
        let mut out = Coordinates::default();
        for (x, fs) in ts {
            let k = Key {
                lines: vec![],
                barred: vec![],
                hatted: vec![],
                whole: fs
                    .iter()
                    .map(|f| Whole::Opaque(f.to_canonical_string()))
                    .collect(),
            };
            let mut p = out.0.remove(&k).unwrap_or_default();
            p.add_assign(&Poly::constant(x));
            out.0.insert(k, p);
        }
        out
    };
    let t = |x: &Atom, y: &Atom, z: &Atom| h.t.call((x, y, z));
    let f = |x: &Atom, y: &Atom, z: &Atom| h.f.call((x, y, z));
    // T^a1_{i1 i2} T^a2_{i3 i4} f^{a3 a5 a6} f^{a4 a7 a8} minus the same with a1, a2
    // exchanged: twelve open labels (four fundamental, eight adjoint)
    let (i1, i2, i3, i4) = (fund(1), fund(2), fund(3), fund(4));
    let a: Vec<Atom> = (1..=8).map(|n| adj(10 + n)).collect();
    let big = coords(vec![
        (
            C::int(1),
            vec![
                t(&a[0], &i1, &i2),
                t(&a[1], &i3, &i4),
                f(&a[2], &a[4], &a[5]),
                f(&a[3], &a[6], &a[7]),
            ],
        ),
        (
            C::int(-1),
            vec![
                t(&a[1], &i1, &i2),
                t(&a[0], &i3, &i4),
                f(&a[2], &a[4], &a[5]),
                f(&a[3], &a[6], &a[7]),
            ],
        ),
    ]);
    let t0 = std::time::Instant::now();
    match vanishes_modulo_group(&big, &model) {
        Err(ReduceError::TooLarge {
            what: "entries of one group array",
            size,
            limit,
        }) => assert!(size == 81 * 8usize.pow(8) && limit == group_entries_bound(&model).unwrap()),
        other => panic!("not refused by size: {other:?}"),
    }
    assert!(t0.elapsed().as_secs() < 5, "{:?}", t0.elapsed());
    // a small object under a limit of 1: refused; under the default: decided
    let (b, c, j, k) = (adj(1), adj(2), fund(5), fund(6));
    let comm = coords(vec![
        (C::int(1), vec![t(&b, &i1, &k), t(&c, &k, &j)]),
        (C::int(-1), vec![t(&c, &i1, &k), t(&b, &k, &j)]),
        (C::i().neg(), vec![f(&b, &c, &a[0]), t(&a[0], &i1, &j)]),
    ]);
    assert!(vanishes_modulo_group(&comm, &model).unwrap());
    assert!(matches!(
        with_group_limit(1, || vanishes_modulo_group(&comm, &model)),
        Err(ReduceError::TooLarge { limit: 1, .. })
    ));
    // the intermediate tensor of one product: refused while it grows
    let ev = GroupEvaluator::new(
        model.group(),
        model.generations(),
        PrimeField::standard(),
        ISign::Plus,
    )
    .unwrap();
    let chain = f(&a[0], &a[1], &a[2]) * f(&a[2], &a[3], &a[4]) * f(&a[4], &a[5], &a[6]);
    let open = [
        a[0].clone(),
        a[1].clone(),
        a[3].clone(),
        a[5].clone(),
        a[6].clone(),
    ];
    let full = ev.evaluate_sparse(&chain, &open).unwrap();
    assert_eq!(
        ev.evaluate_sparse_limited(&chain, &open, usize::MAX)
            .unwrap(),
        full
    );
    assert!(matches!(
        ev.evaluate_sparse_limited(&chain, &open, 100),
        Err(FingerprintError::TooLarge { limit: 100, .. })
    ));
    // through the zero decision: the group step's refusal is a named outcome
    let x = Brst::new(&model).breaking().unwrap().clone();
    let d = with_group_limit(0, || feynkit_renorm::orders::certified_zero(&model, &x)).unwrap();
    match &d {
        ZeroDecision::DimensionsAfterRefusal {
            zero: false,
            refusal: ExactRefusal::Size {
                step: "group step", ..
            },
            ..
        } => {}
        other => panic!("{other:?}"),
    }
}

/// The size guard of the Dirac step is tested BEFORE a step, on the products
/// the step would form (counted exactly): a chain refused under a limit of
/// 1,000 names the products of the step it did not take; with exactly that
/// limit the step is taken (the count is the step's need, not a guess), and the
/// reduction goes on to a later, larger step or to its end.
#[test]
fn the_step_guard_refuses_before_the_step_on_its_exact_products() {
    use feynkit_renorm::dirac_basis::{ReduceError, reduce_text, with_state_limit};
    feynkit_renorm::functional::heads();
    // a long chain of full gammas with contracted pairs (many states per step)
    let mut s = String::new();
    let n = 12;
    for k in 0..n {
        s += &format!(
            "feynkit_renorm::gamma(feynkit_renorm::lor({}),feynkit_renorm::spin({}),feynkit_renorm::spin({}))*",
            k % (n / 2) + 1,
            if k == 0 { 1 } else { 1000 + k },
            if k == n - 1 { 2 } else { 1001 + k }
        );
    }
    s.pop();
    let atom = symbolica::atom::Atom::parse(&s, "feynkit_renorm", Default::default()).unwrap();
    let refused = |limit: usize| match with_state_limit(limit, || reduce_text(&atom, true)) {
        Err(ReduceError::TooLarge {
            what: "products of one step",
            size,
            limit: l,
        }) => {
            assert_eq!(l, limit);
            Some(size)
        }
        Ok(_) => None,
        Err(e) => panic!("{e}"),
    };
    let first = refused(1_000).expect("refused under 1,000");
    assert!(first > 1_000);
    // the exact count as the limit: that step is taken
    if let Some(next) = refused(first) {
        assert!(next > first, "{next} after {first}");
    }
    assert!(reduce_text(&atom, true).is_ok());
}

/// Kronecker deltas of flavour and group labels are contracted before the
/// group step decides: `delta(i, j) Y(j, k) - Y(i, k)` is zero (either slot,
/// a chain of deltas, a trace `delta(s, s) = N_f`, a group delta next to `T`),
/// and contracting never makes a zero of a non-zero (a transposed `Y`, a
/// wrong trace, a delta with two open labels). Three-family model.
#[test]
fn kronecker_deltas_of_flavour_and_group_labels_are_contracted() {
    use feynkit_renorm::{
        dirac_basis::{reduce_text, vanishes_modulo_group},
        fields::Space as L,
        functional::{heads, label},
        spec::Model,
    };
    use symbolica::atom::{Atom, AtomCore};
    let model = Model::builtin("sm").unwrap();
    assert_eq!(model.generations(), 3);
    let h = heads();
    let flav = |n| label(&L::Flavour { dim: 3 }, n);
    let fund = |n| {
        label(
            &L::Fundamental {
                factor: "G".into(),
                dim: 3,
            },
            n,
        )
    };
    let adj = |n| {
        label(
            &L::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let coords = |ts: Vec<(C, Vec<Atom>)>| {
        let mut out = Coordinates::default();
        for (x, fs) in ts {
            let k = Key {
                lines: vec![],
                barred: vec![],
                hatted: vec![],
                whole: fs
                    .iter()
                    .map(|f| Whole::Opaque(f.to_canonical_string()))
                    .collect(),
            };
            let mut p = out.0.remove(&k).unwrap_or_default();
            p.add_assign(&Poly::constant(x));
            if !p.is_zero() {
                out.0.insert(k, p);
            }
        }
        out
    };
    let y = symbolica::symbol!("planted_yd");
    let yy = |a: &Atom, b: &Atom| y.call((a, b));
    let d = |a: &Atom, b: &Atom| h.delta.call((a, b));
    let (f1, f2, f3, f4) = (flav(1), flav(2), flav(3), flav(4));
    let decide = |ts: Vec<(C, Vec<Atom>)>| {
        let c = coords(ts);
        assert!(!c.is_zero());
        vanishes_modulo_group(&c, &model).unwrap()
    };
    let one = C::int(1);
    let m1 = C::int(-1);
    // zero
    for (name, ts) in [
        (
            "delta(1,2) Y(2,3) - Y(1,3)",
            vec![
                (one.clone(), vec![d(&f1, &f2), yy(&f2, &f3)]),
                (m1.clone(), vec![yy(&f1, &f3)]),
            ],
        ),
        (
            "delta(2,1) Y(2,3) - Y(1,3)",
            vec![
                (one.clone(), vec![d(&f2, &f1), yy(&f2, &f3)]),
                (m1.clone(), vec![yy(&f1, &f3)]),
            ],
        ),
        (
            "delta(1,2) Y(3,2) - Y(3,1)",
            vec![
                (one.clone(), vec![d(&f1, &f2), yy(&f3, &f2)]),
                (m1.clone(), vec![yy(&f3, &f1)]),
            ],
        ),
        (
            "delta(1,2) delta(2,3) Y(3,4) - Y(1,4)",
            vec![
                (one.clone(), vec![d(&f1, &f2), d(&f2, &f3), yy(&f3, &f4)]),
                (m1.clone(), vec![yy(&f1, &f4)]),
            ],
        ),
        (
            "delta(3,3) Y(1,2) - 3 Y(1,2)",
            vec![
                (one.clone(), vec![d(&f3, &f3), yy(&f1, &f2)]),
                (C::int(-3), vec![yy(&f1, &f2)]),
            ],
        ),
        (
            "delta(i,j) T(a,j,k) - T(a,i,k)",
            vec![
                (
                    one.clone(),
                    vec![
                        d(&fund(1), &fund(2)),
                        h.t.call((&adj(1), &fund(2), &fund(3))),
                    ],
                ),
                (m1.clone(), vec![h.t.call((&adj(1), &fund(1), &fund(3)))]),
            ],
        ),
    ] {
        assert!(decide(ts), "{name} is zero");
    }
    // not zero
    for (name, ts) in [
        (
            "delta(1,2) Y(2,3) - Y(3,1)",
            vec![
                (one.clone(), vec![d(&f1, &f2), yy(&f2, &f3)]),
                (m1.clone(), vec![yy(&f3, &f1)]),
            ],
        ),
        (
            "delta(3,3) Y(1,2) - 2 Y(1,2)",
            vec![
                (one.clone(), vec![d(&f3, &f3), yy(&f1, &f2)]),
                (C::int(-2), vec![yy(&f1, &f2)]),
            ],
        ),
        (
            "delta(1,2) Y(3,4) - delta(1,2) Y(4,3)",
            vec![
                (one.clone(), vec![d(&f1, &f2), yy(&f3, &f4)]),
                (m1.clone(), vec![d(&f1, &f2), yy(&f4, &f3)]),
            ],
        ),
        (
            "delta(1,2) Y(2,3) - Y(2,3)",
            vec![
                (one.clone(), vec![d(&f1, &f2), yy(&f2, &f3)]),
                (m1.clone(), vec![yy(&f2, &f3)]),
            ],
        ),
    ] {
        assert!(!decide(ts), "{name} is not zero");
    }
    // the same as text through the reduction, with a Dirac factor (the form)
    let text = "feynkit_renorm::gammabar(feynkit_renorm::lor(1),feynkit_renorm::spin(1),feynkit_renorm::spin(2))*(feynkit_renorm::delta(feynkit_renorm::flav(1),feynkit_renorm::flav(2))*planted_yd(feynkit_renorm::flav(2),feynkit_renorm::flav(3))-planted_yd(feynkit_renorm::flav(1),feynkit_renorm::flav(3)))";
    let c = reduce_text(
        &Atom::parse(text, "feynkit_renorm", Default::default()).unwrap(),
        true,
    )
    .unwrap();
    assert!(!c.is_zero());
    assert!(vanishes_modulo_group(&c, &model).unwrap());
}

/// The objects that tell the group step's mutants apart (each a wrong zero or
/// a false non-zero when its part of the step is broken), three-family model:
/// two group terms that differ only in a barred factor are not zero (the
/// barred part of a key is kept through the renaming); `(d - 5) T` =
/// `(dh - 1) T` is not zero and `(d - 4 - ghat^mu_mu) T` is (the powers of `dh`
/// are collected apart); `Tr(Yu Yu Yd Yd)` written with labels whose text
/// order differs is zero (every order of tied factors is tried); named
/// factors with one name in two namespaces never cancel.
#[test]
fn objects_that_catch_a_wrong_group_step() {
    use feynkit_renorm::{
        dirac_basis::{reduce_text, vanishes_modulo_group},
        spec::Model,
    };
    use symbolica::atom::Atom;
    feynkit_renorm::functional::heads();
    let model = Model::builtin("sm").unwrap();
    let k = "feynkit_renorm";
    let g = "feynkit_renorm_factor::G";
    let gb = format!("{k}::gammabar({k}::lor(1),{k}::spin(1),{k}::spin(2))");
    let t = format!("{k}::T({k}::adj({g},1),{k}::fund({g},1),{k}::fund({g},2))");
    let flav = |n: u32| format!("{k}::flav({n})");
    let decide = |text: &str| -> bool {
        let a = Atom::parse(text, k, Default::default()).unwrap();
        let c = reduce_text(&a, true).unwrap();
        c.is_zero() || vanishes_modulo_group(&c, &model).unwrap()
    };
    // the barred part of a key
    assert!(
        !decide(&format!("({k}::spbar(1,1) - {k}::spbar(2,2))*{gb}*{t}")),
        "two group terms that differ only in a barred factor"
    );
    // the powers of dh
    assert!(!decide(&format!("({k}::d - 5)*{gb}*{t}")), "(dh - 1) T");
    assert!(
        decide(&format!(
            "({k}::d - 4 - {k}::ghat({k}::lor(3),{k}::lor(3)))*{gb}*{t}"
        )),
        "(d - 4 - ghat^mu_mu) T"
    );
    // a trace of flavour matrices relabelled so that the tied factors come
    // in another text order
    let yu = |a: u32, b: u32| format!("rj::Yu({},{})", flav(a), flav(b));
    let yd = |a: u32, b: u32| format!("rj::Yd({},{})", flav(a), flav(b));
    let one = format!("{}*{}*{}*{}", yu(1, 2), yu(2, 3), yd(3, 4), yd(4, 1));
    let two = format!("{}*{}*{}*{}", yu(7, 5), yu(5, 6), yd(6, 8), yd(8, 7));
    assert!(
        decide(&format!("({one} - {two})*{gb}")),
        "Tr(Yu Yu Yd Yd) relabelled"
    );
    let three = format!("{}*{}*{}*{}", yu(7, 5), yu(5, 6), yd(8, 6), yd(8, 7));
    assert!(
        !decide(&format!("({one} - {three})*{gb}")),
        "one Yd transposed"
    );
    // the same trace with the tied factors of both kinds in other text orders
    for (a, b, c, d) in [
        (7, 5, 8, 6),
        (20, 21, 22, 23),
        (30, 25, 40, 35),
        (13, 12, 11, 10),
    ] {
        let other = format!("{}*{}*{}*{}", yd(d, a), yu(b, c), yd(c, d), yu(a, b));
        assert!(
            decide(&format!("({one} - {other})*{gb}")),
            "Tr(Yu Yu Yd Yd) relabelled ({a}, {b}, {c}, {d})"
        );
    }
    // Tr(Yu Yd Yu Yd) is another trace
    let alternating = format!(
        "{}*{}*{}*{}",
        yu(21, 22),
        yd(22, 23),
        yu(23, 20),
        yd(20, 21)
    );
    assert!(
        !decide(&format!("({one} - {alternating})*{gb}")),
        "Tr(Yu Yd Yu Yd)"
    );
    // one name in two namespaces
    assert!(
        !decide(&format!("(rja::F({}) - rjb::F({}))*{gb}", flav(1), flav(1))),
        "F of two namespaces"
    );
    assert!(decide(&format!(
        "(rja::F({}) - rja::F({}))*{gb}",
        flav(1),
        flav(1)
    )));
}

/// The group step's bound is counted over the leg classes the model admits
/// (ghost numbers -1 to 2): 262,144 for both Standard-Model builtins (the
/// ghost-number-2 class `G G G G gh_G gh_G`, six SU(3) adjoint legs). An object
/// of that size (a Jacobi identity times an adjoint delta: six open adjoint
/// labels) is decided, zero and, with one sign flipped, non-zero; an object
/// with twelve open group labels is still refused by name, at once.
#[test]
fn the_group_bound_is_counted_over_the_admitted_classes() {
    use feynkit_renorm::{
        dirac_basis::{ReduceError, group_entries_bound, vanishes_modulo_group},
        fields::Space as L,
        functional::{heads, label},
        spec::Model,
    };
    use symbolica::atom::{Atom, AtomCore};
    for name in ["sm", "sm_one_family"] {
        let model = Model::builtin(name).unwrap();
        assert_eq!(
            group_entries_bound(&model).unwrap(),
            8usize.pow(6),
            "{name}"
        );
    }
    let model = Model::builtin("sm").unwrap();
    let h = heads();
    let g8 = |n| {
        label(
            &L::Adjoint {
                factor: "G".into(),
                dim: 8,
            },
            n,
        )
    };
    let coords = |ts: Vec<(C, Vec<Atom>)>| {
        let mut out = Coordinates::default();
        for (x, fs) in ts {
            let k = Key {
                lines: vec![],
                barred: vec![],
                hatted: vec![],
                whole: fs
                    .iter()
                    .map(|f| Whole::Opaque(f.to_canonical_string()))
                    .collect(),
            };
            let mut p = out.0.remove(&k).unwrap_or_default();
            p.add_assign(&Poly::constant(x));
            if !p.is_zero() {
                out.0.insert(k, p);
            }
        }
        out
    };
    let (a, b, c, d, e, f) = (g8(1), g8(2), g8(3), g8(4), g8(5), g8(6));
    let (s1, s2, s3) = (g8(3_000_001), g8(3_000_002), g8(3_000_003));
    let ff = |x: &Atom, y: &Atom, z: &Atom, w: &Atom, s: &Atom| {
        vec![
            h.f.call((x, y, s)),
            h.f.call((s, z, w)),
            h.delta.call((&e, &f)),
        ]
    };
    let jac = |sign: i64| {
        coords(vec![
            (C::int(1), ff(&a, &b, &c, &d, &s1)),
            (C::int(1), ff(&b, &c, &a, &d, &s2)),
            (C::int(sign), ff(&c, &a, &b, &d, &s3)),
        ])
    };
    let t0 = std::time::Instant::now();
    assert!(vanishes_modulo_group(&jac(1), &model).unwrap());
    assert!(!vanishes_modulo_group(&jac(-1), &model).unwrap());
    assert!(t0.elapsed().as_secs() < 30, "{:?}", t0.elapsed());
    // seven open adjoint labels: one more than any admitted class
    let seven = coords(vec![(
        C::int(1),
        vec![
            h.f.call((&a, &b, &c)),
            h.f.call((&d, &e, &f)),
            h.t.call((
                &g8(7),
                &label(
                    &L::Fundamental {
                        factor: "G".into(),
                        dim: 3,
                    },
                    1,
                ),
                &label(
                    &L::Fundamental {
                        factor: "G".into(),
                        dim: 3,
                    },
                    2,
                ),
            )),
        ],
    )]);
    assert!(matches!(
        vanishes_modulo_group(&seven, &model),
        Err(ReduceError::TooLarge { .. })
    ));
}

/// A refusal of the exact decision reaches the run record: the BRST breaking
/// decided under a state limit of 1 (a planted refusal) and freely, counted by
/// rule and by reason with the refusal named, written into the store's run
/// record, serialised and read back unchanged.
#[test]
fn a_planted_refusal_appears_in_the_run_record() {
    use feynkit_renorm::{
        brst::Brst,
        dirac_basis::{DIMENSIONS_AGREED, DecisionRule, ZeroDecisionCounts, with_state_limit},
        orders::certified_zero,
        spec::Model,
        store::OrderStore,
    };
    let model = Model::builtin("sm_one_family").unwrap();
    let x = Brst::new(&model).breaking().unwrap().clone();
    let refused = with_state_limit(1, || certified_zero(&model, &x)).unwrap();
    let exact = certified_zero(&model, &x).unwrap();
    let counts = ZeroDecisionCounts::of(
        &DecisionRule::interim(),
        [("breaking (planted limit)", &refused), ("breaking", &exact)],
    );
    assert_eq!(counts.refused(), 1);
    assert_eq!(counts.by_rule.get(DIMENSIONS_AGREED), Some(&1));
    assert_eq!(
        counts
            .by_reason
            .get("reduction: too large: products of one step"),
        Some(&1),
        "{counts:?}"
    );
    let mut store = OrderStore::new("sm_one_family", 3).unwrap();
    store.set_zero_decisions(1, &counts).unwrap();
    let text = store.to_json().unwrap();
    assert!(text.contains("zero_decisions") && text.contains("breaking (planted limit)"));
    let back = OrderStore::from_json(&model, &text).unwrap();
    assert_eq!(back.zero_decisions(1).unwrap(), Some(counts));
    assert_eq!(back.zero_decisions(2).unwrap(), None);
    let rec = &back.zero_decisions(1).unwrap().unwrap().refusals[0];
    assert!(
        rec.0 == "breaking (planted limit)" && rec.1.contains("refused"),
        "{rec:?}"
    );
}

/// The size of a reduction's result is tested as it grows: under a limit of
/// ten coordinates a text whose result is larger is refused when the result
/// holds eleven, never after a whole term has been merged into it.
#[test]
fn the_result_is_refused_when_it_passes_its_limit_not_after() {
    use feynkit_renorm::dirac_basis::{ReduceError, reduce_text, reduce_text_limited};
    feynkit_renorm::functional::heads();
    let text = "feynkit_renorm::gamma(feynkit_renorm::lor(1),feynkit_renorm::spin(1),feynkit_renorm::spin(1001))*feynkit_renorm::gamma(feynkit_renorm::lor(2),feynkit_renorm::spin(1001),feynkit_renorm::spin(1002))*feynkit_renorm::gamma(feynkit_renorm::lor(3),feynkit_renorm::spin(1002),feynkit_renorm::spin(2))";
    let atom = symbolica::atom::Atom::parse(text, "feynkit_renorm", Default::default()).unwrap();
    let full = reduce_text(&atom, true).unwrap().0.len();
    assert!(full > 11, "{full}");
    match reduce_text_limited(&atom, true, 1_000, 10) {
        Err(ReduceError::TooLarge {
            what: "coordinates",
            size,
            limit: 10,
        }) => assert_eq!(size, 11),
        other => panic!("{:?}", other.map(|c| c.0.len())),
    }
}

/// Rule 1 (ii): a key's text is counted as delivered, and the bound of a class is the larger of that count and the
/// count of its exact coordinates. `gammahat^mu gammahat_mu` reduces to `dh` (`(0, 1)`), but its text counts two
/// hatted gammas (`h = 2`). The term `(d - 8)(d - 10) det_4(p_i.p_j - pbar_i.pbar_j)` (zero in `D = 6, 8, 10`, not
/// in 12), written with scalar products or with contracted momenta, counts `(0, 6)` both ways: `(6, 8, 10)` does
/// not decide it, so its class is refused by name, never fitted to zero.
#[test]
fn a_key_is_counted_on_its_text_as_delivered() {
    use feynkit_renorm::{
        dirac_basis::{declaration_from_keys, literal_key_bound, reduce_text, rule1_bound},
        functional::heads,
        orders::{TermBound, decides},
    };
    use symbolica::atom::{Atom, AtomCore};
    let h = heads();
    let (lor, spin) = (|n: i64| h.lor.call((n,)), |n: i64| h.spin.call((n,)));
    let pair =
        h.gammahat.call((lor(1), spin(1), spin(2))) * h.gammahat.call((lor(1), spin(2), spin(3)));
    let reduced = rule1_bound(&reduce_text(&pair, true).unwrap());
    assert_eq!((reduced.h, reduced.t), (0, 1));
    let literal = literal_key_bound(&pair).unwrap();
    assert_eq!((literal.h, literal.t), (2, 0));
    let declared = declaration_from_keys(std::slice::from_ref(&pair), "test")
        .unwrap()
        .bound;
    assert_eq!(declared, literal.max(reduced));
    // the term above in two writings
    let sp = |i: i64, j: i64| {
        h.sp.call((Atom::num(i), Atom::num(j))) - h.spbar.call((Atom::num(i), Atom::num(j)))
    };
    let mut label = 100;
    let mut pp = |i: i64, j: i64| {
        label += 2;
        let (m, n) = (lor(label), lor(label + 1));
        h.p.call((Atom::num(i), m.clone())) * h.p.call((Atom::num(j), m.clone()))
            - h.p.call((Atom::num(i), m.clone()))
                * h.p.call((Atom::num(j), n.clone()))
                * h.gbar.call((m, n))
    };
    let d = Atom::var(h.d);
    for (what, t6) in [("scalar products", det4(&sp)), ("momenta", det4(&mut pp))] {
        let t6 = ((&d - Atom::num(8)) * (&d - Atom::num(10)) * t6).expand();
        let b = declaration_from_keys(std::slice::from_ref(&t6), "test")
            .unwrap()
            .bound;
        assert_eq!((b.h, b.t), (0, 6), "T6 ({what})");
        assert!(
            b.hatted && !decides(&[6, 8, 10], b),
            "T6 ({what}) decided by (6, 8, 10)"
        );
        assert!(
            literal_key_bound(&t6).unwrap()
                >= TermBound {
                    h: 0,
                    t: 6,
                    hatted: true
                }
        );
    }
}

/// The determinant of the 4 x 4 matrix `e(i, j)`, `i, j = 1..4`.
fn det4(mut e: impl FnMut(i64, i64) -> symbolica::atom::Atom) -> symbolica::atom::Atom {
    use symbolica::atom::Atom;
    let mut out = Atom::num(0);
    for a in 0..4usize {
        for b in 0..4usize {
            for c in 0..4usize {
                for d in 0..4usize {
                    let p = [a, b, c, d];
                    if (0..4).any(|i| (i + 1..4).any(|j| p[i] == p[j])) {
                        continue;
                    }
                    let inv = (0..4)
                        .map(|i| (i + 1..4).filter(|&j| p[i] > p[j]).count())
                        .sum::<usize>();
                    let mut t = Atom::num(if inv % 2 == 0 { 1 } else { -1 });
                    for (i, pi) in p.iter().enumerate() {
                        t *= e(i as i64 + 1, *pi as i64 + 1);
                    }
                    out += t;
                }
            }
        }
    }
    out
}
