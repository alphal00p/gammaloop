//! An evaluator of MJ's UFO colour strings with the second contraction's own SU(3) table.
//!
//! Grammar: `1`, or a product (`*`) of `T(a,i,jb)`, `f(a,b,c)`, `d(a,b,c)`, `Identity(x,y)`; a positive argument `k` is
//! leg `k` (1-based, the rule's leg order), a negative one a label summed inside the product (exactly twice, on dual
//! slots). `T(a,i,jb)`: `a` adjoint, `i` on a colour-3 leg, `jb` on a colour-(-3) leg.
//!
//! THE READING. In the conventions (`T_F = lambda/2` on F, row on the barred leg, `f = -2i Tr([T^a,T^b]T^c)`), MJ's
//! colour strings are read as `T(a,i,jb) = (T^a)_{jb, i}` and `f(a,b,c) = -f^abc` (`d` unchanged). Reason: the engine
//! (Idenso) reads `t(a, cof(i), dind(cof(jb)))` with its ROW on the colour-3 leg and the standard `f`; that is the same
//! physics as the tables in the adjoint basis reflected on `a = 2, 5, 7` (`(T^a)^* = s_a T^a`, `s_a f^abc s_b s_c =
//! -f^abc`, `d` even). Checks: rigid invariance of every MJ colour structure fixes the T orientation (the transposed
//! reading, [`TReading::Transposed`], breaks the quark-gluon rules); the SU(2)/SU(3) analogy of the cubic gauge
//! vertices fixes the sign of `f` (the literal reading, [`FReading::Literal`], gives SU(3) the opposite sign to SU(2)
//! against the quark coupling).

use super::num::K;
use super::tables::{GroupTable, Rep};
use super::{Result, SecondError};

/// How `T(a,i,jb)` is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum TReading {
    /// `(T^a)_{jb, i}`: the row on the antifundamental slot (the invariant reading).
    #[default]
    RowOnBarred,
    /// `(T^a)_{i, jb}` (the control: must break the invariance of the quark-gluon rules).
    Transposed,
}

/// How `f(a,b,c)` of MJ is read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FReading {
    /// `-f^abc` with this module's `f` (the engine's colour.2's conventions).
    #[default]
    EngineEquivalent,
    /// `+f^abc` (the control: breaks the SU(2)/SU(3) analogy of the cubic gauge vertices).
    Literal,
}

/// The reading of MJ's colour strings.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct MjReading {
    pub t: TReading,
    pub f: FReading,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CHead {
    T,
    F,
    D,
    Identity,
}

impl CHead {
    fn name(self) -> &'static str {
        match self {
            CHead::T => "T",
            CHead::F => "f",
            CHead::D => "d",
            CHead::Identity => "Identity",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CFactor {
    pub head: CHead,
    pub args: Vec<i64>,
}

/// A colour structure: a product of factors (empty: `1`).
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct CProduct {
    pub factors: Vec<CFactor>,
}

/// Reads one UFO colour structure.
///
/// # Errors
///
/// Anything outside the grammar, by name.
pub fn parse_colour(text: &str) -> Result<CProduct> {
    let t: String = text.chars().filter(|c| !c.is_whitespace()).collect();
    let bad = |why: &str| SecondError::Model(format!("colour structure {text:?}: {why}"));
    if t == "1" {
        return Ok(CProduct::default());
    }
    let mut factors = Vec::new();
    for f in t.split('*') {
        let open = f
            .find('(')
            .ok_or_else(|| bad("a factor without arguments"))?;
        if !f.ends_with(')') {
            return Err(bad("a factor not closed"));
        }
        let head = match &f[..open] {
            "T" => CHead::T,
            "f" => CHead::F,
            "d" => CHead::D,
            "Identity" => CHead::Identity,
            other => return Err(bad(&format!("unknown head {other:?}"))),
        };
        let args: Vec<i64> = f[open + 1..f.len() - 1]
            .split(',')
            .map(|a| {
                a.parse::<i64>()
                    .map_err(|_| bad(&format!("argument {a:?}")))
            })
            .collect::<Result<_>>()?;
        let want = if head == CHead::Identity { 2 } else { 3 };
        if args.len() != want || args.contains(&0) {
            return Err(bad(&format!("{} with arguments {args:?}", head.name())));
        }
        factors.push(CFactor { head, args });
    }
    Ok(CProduct { factors })
}

impl CProduct {
    /// The product with its legs relabelled: leg `k` becomes leg `map[k-1]` (1-based); summed labels unchanged.
    ///
    /// # Errors
    ///
    /// A leg label outside the map.
    pub fn relabelled(&self, map: &[usize]) -> Result<CProduct> {
        let mut out = self.clone();
        for f in &mut out.factors {
            for a in &mut f.args {
                if *a > 0 {
                    let to = map.get(*a as usize - 1).ok_or_else(|| {
                        SecondError::Model(format!(
                            "colour leg label {a} of a rule with {} legs",
                            map.len()
                        ))
                    })?;
                    *a = *to as i64;
                }
            }
        }
        Ok(out)
    }

    pub fn text(&self) -> String {
        if self.factors.is_empty() {
            return "1".into();
        }
        self.factors
            .iter()
            .map(|f| {
                format!(
                    "{}({})",
                    f.head.name(),
                    f.args
                        .iter()
                        .map(ToString::to_string)
                        .collect::<Vec<_>>()
                        .join(",")
                )
            })
            .collect::<Vec<_>>()
            .join("*")
    }
}

/// The slot representations of a head (`None` for `Identity`: taken from its partner).
fn slot_reps(h: CHead) -> Option<[Rep; 3]> {
    match h {
        CHead::T => Some([Rep::Adjoint, Rep::Fundamental, Rep::Antifundamental]),
        CHead::F | CHead::D => Some([Rep::Adjoint; 3]),
        CHead::Identity => None,
    }
}

/// A colour structure prepared for evaluation on the legs' colour representations.
#[derive(Clone, Debug)]
pub struct ColourEval {
    pub product: CProduct,
    /// The summed labels and their dimensions.
    summed: Vec<(i64, usize)>,
    reading: MjReading,
}

impl ColourEval {
    /// Checks a product against the legs' colour representations (`legs[k]` for leg `k+1`; `None`: colourless).
    ///
    /// # Errors
    ///
    /// A slot on a leg of another representation, a summed label not used exactly twice on dual slots, a coloured leg
    /// that the product does not bind exactly once, by name.
    pub fn new(product: CProduct, legs: &[Option<Rep>], reading: MjReading) -> Result<ColourEval> {
        let what = product.text();
        let bad = |why: String| SecondError::Model(format!("colour structure {what}: {why}"));
        let mut uses: std::collections::BTreeMap<i64, Vec<Rep>> = Default::default();
        let mut leg_uses = vec![0usize; legs.len()];
        for f in &product.factors {
            let reps: Vec<Option<Rep>> = match slot_reps(f.head) {
                Some(r) => r.iter().map(|x| Some(*x)).collect(),
                None => vec![None, None],
            };
            for (slot, &a) in f.args.iter().enumerate() {
                if a > 0 {
                    let k = a as usize - 1;
                    let lr = legs
                        .get(k)
                        .copied()
                        .ok_or_else(|| bad(format!("leg {a} of a rule with {} legs", legs.len())))?
                        .ok_or_else(|| bad(format!("leg {a} has no colour")))?;
                    if let Some(want) = reps[slot]
                        && want != lr
                    {
                        return Err(bad(format!(
                            "slot {} of {} wants {} but leg {a} is {}",
                            slot + 1,
                            f.head.name(),
                            want.as_str(),
                            lr.as_str()
                        )));
                    }
                    leg_uses[k] += 1;
                    uses.entry(a).or_default().push(lr);
                } else {
                    let r = reps[slot].ok_or_else(|| bad("a summed label in Identity".into()))?;
                    uses.entry(a).or_default().push(r);
                }
            }
            if f.head == CHead::Identity {
                // Identity(x, y): x and y dual (F with Fbar) or both adjoint
                let rx = legs[f.args[0] as usize - 1].expect("checked");
                let ry = legs[f.args[1] as usize - 1].expect("checked");
                if rx.conjugate() != ry {
                    return Err(bad(format!(
                        "Identity on legs of {} and {}",
                        rx.as_str(),
                        ry.as_str()
                    )));
                }
            }
        }
        let mut summed = Vec::new();
        for (label, reps) in &uses {
            if *label > 0 {
                if reps.len() != 1 {
                    return Err(bad(format!("leg {label} bound {} times", reps.len())));
                }
                continue;
            }
            match reps.as_slice() {
                [a, b] if a.conjugate() == *b => {
                    summed.push((*label, a.dim(super::tables::Group::Su3)))
                }
                _ => return Err(bad(format!("summed label {label} on slots {reps:?}"))),
            }
        }
        for (k, r) in legs.iter().enumerate() {
            if r.is_some() && leg_uses[k] != 1 {
                return Err(bad(format!(
                    "coloured leg {} bound {} times",
                    k + 1,
                    leg_uses[k]
                )));
            }
        }
        Ok(ColourEval {
            product,
            summed,
            reading,
        })
    }

    /// The value at the legs' colour components (`comp[k]` for leg `k+1`; ignored for colourless legs).
    ///
    /// # Errors
    ///
    /// An overflow.
    pub fn value(&self, t: &GroupTable, comp: &[usize]) -> Result<K> {
        let m = self.summed.len();
        let mut idx = vec![0usize; m];
        let mut total = K::ZERO;
        loop {
            let lookup = |a: i64| -> usize {
                if a > 0 {
                    comp[a as usize - 1]
                } else {
                    let p = self
                        .summed
                        .iter()
                        .position(|(l, _)| *l == a)
                        .expect("summed");
                    idx[p]
                }
            };
            let mut v = K::ONE;
            for f in &self.product.factors {
                let x = match f.head {
                    CHead::T => {
                        let (a, i, jb) = (lookup(f.args[0]), lookup(f.args[1]), lookup(f.args[2]));
                        match self.reading.t {
                            TReading::RowOnBarred => t.fund[a][jb][i],
                            TReading::Transposed => t.fund[a][i][jb],
                        }
                    }
                    CHead::F => {
                        let x = t.f[lookup(f.args[0])][lookup(f.args[1])][lookup(f.args[2])];
                        match self.reading.f {
                            FReading::EngineEquivalent => x.neg()?,
                            FReading::Literal => x,
                        }
                    }
                    CHead::D => t.d[lookup(f.args[0])][lookup(f.args[1])][lookup(f.args[2])],
                    CHead::Identity => {
                        if lookup(f.args[0]) == lookup(f.args[1]) {
                            K::ONE
                        } else {
                            K::ZERO
                        }
                    }
                };
                if x.is_zero() {
                    v = K::ZERO;
                    break;
                }
                v = v.mul(&x)?;
            }
            if !v.is_zero() {
                total = total.add(&v)?;
            }
            // next assignment of the summed labels
            let mut p = 0;
            loop {
                if p == m {
                    return Ok(total);
                }
                idx[p] += 1;
                if idx[p] < self.summed[p].1 {
                    break;
                }
                idx[p] = 0;
                p += 1;
            }
        }
    }
}
