//! Rigid invariance of a dense tensor over legs (items 2, 3, 4).
//!
//! A tensor `X[c_1, .., c_n]` over legs in representations `R_k` is invariant under a group when, for every generator
//! `b` and every tuple `c'`, `sum_k sum_c X[c' with c at leg k] (T^b_{R_k})_{c, c'_k} = 0` (the vertex
//! `X phi_1 .. phi_n` is unchanged by `delta phi = i theta T phi`; the same relation as `rigid_su2::relations`). A leg
//! whose component is a joint (SU(2), colour) index gets the group's generator on its own factor and the unit on the
//! other.

use super::num::{K, Mat};
use super::tables::{Group, Rep, Tables};
use super::{Result, SecondError};

/// The component space of one leg: its SU(2) and colour representations (`None`: none).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct LegSpace {
    pub su2: Option<Rep>,
    pub colour: Option<Rep>,
}

impl LegSpace {
    pub fn su2_dim(&self) -> usize {
        self.su2.map_or(1, |r| r.dim(Group::Su2))
    }

    pub fn colour_dim(&self) -> usize {
        self.colour.map_or(1, |r| r.dim(Group::Su3))
    }

    /// The number of components: SU(2) components times colour components (index `s * colour_dim + c`).
    pub fn dim(&self) -> usize {
        self.su2_dim() * self.colour_dim()
    }

    pub fn split(&self, comp: usize) -> (usize, usize) {
        (comp / self.colour_dim(), comp % self.colour_dim())
    }

    pub fn join(&self, s: usize, c: usize) -> usize {
        s * self.colour_dim() + c
    }

    /// The conjugate space (the antiparticle's).
    pub fn conjugate(&self) -> LegSpace {
        LegSpace {
            su2: self.su2.map(Rep::conjugate),
            colour: self.colour.map(Rep::conjugate),
        }
    }

    pub fn text(&self) -> String {
        format!(
            "(SU2 {}, colour {})",
            self.su2.map_or("-", Rep::as_str),
            self.colour.map_or("-", Rep::as_str)
        )
    }
}

/// The generator `b` of `group` acting on a leg's joint component space (`None`: the leg is a singlet of the group).
fn leg_generator(t: &Tables, group: Group, b: usize, leg: &LegSpace) -> Option<Mat> {
    let (rep, other) = match group {
        Group::Su2 => (leg.su2?, leg.colour_dim()),
        Group::Su3 => (leg.colour?, leg.su2_dim()),
    };
    let g = &t.group(group).generators(rep)[b];
    let n = leg.dim();
    let mut m = vec![vec![K::ZERO; n]; n];
    for r in 0..rep.dim(group) {
        for c in 0..rep.dim(group) {
            if g[r][c].is_zero() {
                continue;
            }
            for o in 0..other {
                let (i, j) = match group {
                    Group::Su2 => (leg.join(r, o), leg.join(c, o)),
                    Group::Su3 => (leg.join(o, r), leg.join(o, c)),
                };
                m[i][j] = g[r][c];
            }
        }
    }
    Some(m)
}

/// The strides of a dense tensor over legs of dimensions `dims` (last leg fastest).
pub fn strides(dims: &[usize]) -> Vec<usize> {
    let mut s = vec![1; dims.len()];
    for k in (0..dims.len().saturating_sub(1)).rev() {
        s[k] = s[k + 1] * dims[k + 1];
    }
    s
}

pub fn decode(mut flat: usize, dims: &[usize]) -> Vec<usize> {
    let mut out = vec![0; dims.len()];
    for k in (0..dims.len()).rev() {
        out[k] = flat % dims[k];
        flat /= dims[k];
    }
    out
}

/// A failure of invariance: the group, generator (1-based), tuple and the non-zero value.
#[derive(Clone, Debug)]
pub struct NotInvariant {
    pub group: Group,
    pub generator: usize,
    pub tuple: Vec<usize>,
    pub value: K,
}

impl NotInvariant {
    pub fn text(&self) -> String {
        format!(
            "{} generator {} at tuple {:?}: {}",
            self.group.as_str(),
            self.generator,
            self.tuple,
            self.value
        )
    }
}

/// Checks the rigid invariance of `x` (dense, over `legs`) under `groups`; the number of relations checked, or the
/// first failure.
///
/// # Errors
///
/// A tensor of the wrong length, an overflow.
pub fn check_invariance(
    t: &Tables,
    legs: &[LegSpace],
    x: &[K],
    groups: &[Group],
) -> Result<std::result::Result<usize, NotInvariant>> {
    let dims: Vec<usize> = legs.iter().map(LegSpace::dim).collect();
    let total: usize = dims.iter().product();
    if x.len() != total {
        return Err(SecondError::Input(format!(
            "a dense tensor of {} entries over legs of dimensions {dims:?}",
            x.len()
        )));
    }
    let st = strides(&dims);
    let mut checked = 0;
    for &g in groups {
        for b in 0..g.adjoint_dim() {
            let gens: Vec<Option<Mat>> = legs.iter().map(|l| leg_generator(t, g, b, l)).collect();
            if gens.iter().all(Option::is_none) {
                continue;
            }
            for flat in 0..total {
                let tuple = decode(flat, &dims);
                let mut acc = K::ZERO;
                for (k, gm) in gens.iter().enumerate() {
                    let Some(m) = gm else { continue };
                    let base = flat - tuple[k] * st[k];
                    for c in 0..dims[k] {
                        let coef = m[c][tuple[k]];
                        if coef.is_zero() {
                            continue;
                        }
                        let v = x[base + c * st[k]];
                        if !v.is_zero() {
                            acc = acc.add(&v.mul(&coef)?)?;
                        }
                    }
                }
                checked += 1;
                if !acc.is_zero() {
                    return Ok(Err(NotInvariant {
                        group: g,
                        generator: b + 1,
                        tuple,
                        value: acc,
                    }));
                }
            }
        }
    }
    Ok(Ok(checked))
}
