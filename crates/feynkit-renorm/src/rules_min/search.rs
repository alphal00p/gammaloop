//! The fewest-terms writing of one structure: per tensor shape, every product
//! basis is tried (per Lorentz object {barred, hatted}, {full, hatted},
//! {full, barred}; per Dirac line {1, gamma5}, {ProjM, ProjP}, {1, ProjM},
//! {1, ProjP}, {gamma5, ProjM}, {gamma5, ProjP}) and the writing with the
//! fewest terms is kept; ties: for an evanescent shape the fewest terms
//! without a hatted object, then the fewest barred or hatted objects (full
//! preferred), then the fewest projectors, then the fewest `gamma5`, then the
//! text order (deterministic).

use std::collections::BTreeMap;

use super::lorentz::{ShapeKey, Sp, Split, WL, WS, WTerm, shape_of};
use super::num::Q;

#[derive(Clone, Copy, Debug)]
enum LBasis {
    BH,
    FH,
    FB,
}
const LB: [LBasis; 3] = [LBasis::BH, LBasis::FH, LBasis::FB];

#[derive(Clone, Copy, Debug)]
enum SBasis {
    IG,
    LR,
    IL,
    IR,
    GL,
    GR,
}
const SB: [SBasis; 6] = [
    SBasis::IG,
    SBasis::LR,
    SBasis::IL,
    SBasis::IR,
    SBasis::GL,
    SBasis::GR,
];

fn l_transform(b: LBasis, x: &Q, y: &Q) -> Vec<(WL, Q)> {
    match b {
        LBasis::BH => vec![(WL::B, x.clone()), (WL::H, y.clone())],
        LBasis::FH => vec![(WL::F, x.clone()), (WL::H, y.sub(x))],
        LBasis::FB => vec![(WL::F, y.clone()), (WL::B, x.sub(y))],
    }
}

fn s_transform(b: SBasis, u: &Q, v: &Q) -> Vec<(WS, Q)> {
    let two = Q::int(2);
    match b {
        SBasis::IG => vec![(WS::One, u.clone()), (WS::G5, v.clone())],
        SBasis::LR => vec![(WS::L, u.sub(v)), (WS::R, u.add(v))],
        SBasis::IL => vec![(WS::One, u.add(v)), (WS::L, v.mul(&two).neg())],
        SBasis::IR => vec![(WS::One, u.sub(v)), (WS::R, v.mul(&two))],
        SBasis::GL => vec![(WS::G5, u.add(v)), (WS::L, u.mul(&two))],
        SBasis::GR => vec![(WS::G5, v.sub(u)), (WS::R, u.mul(&two))],
    }
}

type Tensor = BTreeMap<(Vec<WL>, Option<WS>), Q>;

fn transform_l(t: &Tensor, ax: usize, b: LBasis) -> Tensor {
    let mut groups: BTreeMap<(Vec<WL>, Option<WS>), (Q, Q)> = BTreeMap::new();
    for ((lab, s), c) in t {
        let mut k = lab.clone();
        k[ax] = WL::F; // placeholder
        let e = groups.entry((k, *s)).or_insert((Q::zero(), Q::zero()));
        match lab[ax] {
            WL::B => e.0 = e.0.add(c),
            WL::H => e.1 = e.1.add(c),
            WL::F => unreachable!("input labels are barred or hatted"),
        }
    }
    let mut out = Tensor::new();
    for ((k, s), (x, y)) in groups {
        for (l, c) in l_transform(b, &x, &y) {
            if !c.is_zero() {
                let mut k2 = k.clone();
                k2[ax] = l;
                out.insert((k2, s), c);
            }
        }
    }
    out
}

fn transform_s(t: &Tensor, b: SBasis) -> Tensor {
    let mut groups: BTreeMap<Vec<WL>, (Q, Q)> = BTreeMap::new();
    for ((lab, s), c) in t {
        let e = groups.entry(lab.clone()).or_insert((Q::zero(), Q::zero()));
        match s {
            Some(WS::One) => e.0 = e.0.add(c),
            Some(WS::G5) => e.1 = e.1.add(c),
            _ => unreachable!("input line ends are 1 or gamma5"),
        }
    }
    let mut out = Tensor::new();
    for (lab, (u, v)) in groups {
        for (w, c) in s_transform(b, &u, &v) {
            if !c.is_zero() {
                out.insert((lab.clone(), Some(w)), c);
            }
        }
    }
    out
}

/// The minimal writing of a structure: written terms with their exact
/// coefficients, and flags (named reasons where the search was restricted).
pub fn minimal_writing(v: &Split) -> (Vec<(Q, WTerm)>, Vec<String>) {
    let mut shapes: BTreeMap<ShapeKey, Tensor> = BTreeMap::new();
    for (m, c) in v {
        let (key, labs, g5) = shape_of(m);
        let labs: Vec<WL> = labs
            .iter()
            .map(|s| if *s == Sp::B { WL::B } else { WL::H })
            .collect();
        let spin = key
            .chain
            .as_ref()
            .map(|_| if g5 { WS::G5 } else { WS::One });
        let e = shapes
            .entry(key)
            .or_default()
            .entry((labs, spin))
            .or_insert_with(Q::zero);
        *e = e.add(c);
    }
    let mut out = Vec::new();
    let mut flags = Vec::new();
    for (key, tens) in shapes {
        let tens: Tensor = tens.into_iter().filter(|(_, c)| !c.is_zero()).collect();
        if tens.is_empty() {
            continue;
        }
        let nslots = tens.keys().next().unwrap().0.len();
        let has_line = key.chain.is_some();
        let mut sorted = key.atoms.clone();
        sorted.dedup();
        let unique = sorted.len() == key.atoms.len();
        if !unique {
            flags.push("duplicate atoms in one shape: written split".to_owned());
        }
        let evanescent = tens
            .iter()
            .all(|((lab, _), c)| c.is_zero() || lab.contains(&WL::H));
        let lchoices: Vec<Vec<LBasis>> = if unique && nslots <= 8 {
            let mut all = vec![Vec::new()];
            for _ in 0..nslots {
                all = all
                    .into_iter()
                    .flat_map(|v| LB.iter().map(move |b| [v.clone(), vec![*b]].concat()))
                    .collect();
            }
            all
        } else {
            vec![vec![LBasis::BH; nslots]]
        };
        let schoices: Vec<Option<SBasis>> = if has_line {
            SB.iter().map(|b| Some(*b)).collect()
        } else {
            vec![None]
        };
        type Score = (usize, usize, usize, usize, usize, String);
        let mut best: Option<(Score, Tensor)> = None;
        for lc in &lchoices {
            for sc in &schoices {
                let mut t = tens.clone();
                for (ax, b) in lc.iter().enumerate() {
                    t = transform_l(&t, ax, *b);
                }
                if let Some(b) = sc {
                    t = transform_s(&t, *b);
                }
                let nohat = if evanescent {
                    t.keys().filter(|(lab, _)| !lab.contains(&WL::H)).count()
                } else {
                    0
                };
                let nonfull = t
                    .keys()
                    .map(|(lab, _)| lab.iter().filter(|l| **l != WL::F).count())
                    .sum();
                let nproj = t
                    .keys()
                    .filter(|(_, s)| matches!(s, Some(WS::L) | Some(WS::R)))
                    .count();
                let n5 = t.keys().filter(|(_, s)| matches!(s, Some(WS::G5))).count();
                let score = (
                    t.len(),
                    nohat,
                    nonfull,
                    nproj,
                    n5,
                    format!("{:?}", t.keys().collect::<Vec<_>>()),
                );
                if best.as_ref().is_none_or(|(b, _)| score < *b) {
                    best = Some((score, t));
                }
            }
        }
        for ((labs, spin), c) in best.unwrap().1 {
            out.push((
                c,
                WTerm {
                    key: key.clone(),
                    labs,
                    spin,
                },
            ));
        }
    }
    (out, flags)
}
