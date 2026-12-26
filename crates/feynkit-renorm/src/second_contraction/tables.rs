//! The second contraction's OWN group tables.
//!
//! - SU(2): the generators of [`crate::rigid_su2::generator`] (`A: -i eps`, `F: sigma/2`, `Fbar: -(sigma/2)^*`),
//!   the component basis of the model file; `f = eps`.
//! - SU(3): `T^a = lambda^a / 2`, the eight Gell-Mann matrices TYPED IN here; `f^abc = -2 i Tr([T^a, T^b] T^c)` and
//!   `d^abc = 2 Tr({T^a, T^b} T^c)` COMPUTED; `Fbar: -(T^a)^*`, `A: (T^b)_ac = -i f^bac`.
//!
//! Nothing here comes from the port's groups, bases or index model (independence).

use super::num::{K, Mat, mat_mul, mat_trace};
use super::{Result, SecondError};
use crate::rigid_su2::{self, Su2Rep};

/// The two non-abelian groups of the model.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Group {
    /// SU(2) (`W`), written in components in MJ.
    Su2,
    /// SU(3) (`G`, colour), native in MJ.
    Su3,
}

impl Group {
    pub fn n(self) -> usize {
        match self {
            Group::Su2 => 2,
            Group::Su3 => 3,
        }
    }

    pub fn adjoint_dim(self) -> usize {
        self.n() * self.n() - 1
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Group::Su2 => "SU2",
            Group::Su3 => "SU3",
        }
    }
}

/// A representation of one group.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Rep {
    Adjoint,
    Fundamental,
    Antifundamental,
}

impl Rep {
    pub fn dim(self, g: Group) -> usize {
        match self {
            Rep::Adjoint => g.adjoint_dim(),
            Rep::Fundamental | Rep::Antifundamental => g.n(),
        }
    }

    pub fn conjugate(self) -> Rep {
        match self {
            Rep::Adjoint => Rep::Adjoint,
            Rep::Fundamental => Rep::Antifundamental,
            Rep::Antifundamental => Rep::Fundamental,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Rep::Adjoint => "A",
            Rep::Fundamental => "F",
            Rep::Antifundamental => "Fbar",
        }
    }

    pub fn of_su2(r: Su2Rep) -> Rep {
        match r {
            Su2Rep::Adjoint => Rep::Adjoint,
            Su2Rep::Fundamental => Rep::Fundamental,
            Su2Rep::Antifundamental => Rep::Antifundamental,
        }
    }

    /// The colour of a format-2 particle (`color`: 1, 3, -3, 8).
    pub fn of_colour(c: i64) -> Result<Option<Rep>> {
        match c {
            1 => Ok(None),
            3 => Ok(Some(Rep::Fundamental)),
            -3 => Ok(Some(Rep::Antifundamental)),
            8 => Ok(Some(Rep::Adjoint)),
            other => Err(SecondError::Model(format!(
                "colour {other} is not 1, 3, -3 or 8"
            ))),
        }
    }
}

/// A deliberate defect of a table, for the controls (never in a production run).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum TablePlant {
    #[default]
    None,
    /// `lambda^a` in place of `lambda^a / 2` (SU(3)).
    LambdaForHalfLambda,
    /// `sigma^a` in place of `sigma^a / 2` (SU(2)).
    SigmaForHalfSigma,
    /// The structure constants of SU(3) with the opposite sign.
    FlipF,
}

/// The tables of one group: the generators of `F`, `Fbar`, `A`, and `f`, `d`.
#[derive(Clone, Debug)]
pub struct GroupTable {
    pub group: Group,
    /// `t[a]` = `T^a` of the fundamental, `[row][column]`.
    pub fund: Vec<Mat>,
    pub antifund: Vec<Mat>,
    pub adj: Vec<Mat>,
    /// `f[a][b][c]`.
    pub f: Vec<Vec<Vec<K>>>,
    /// `d[a][b][c]` (zero for SU(2)).
    pub d: Vec<Vec<Vec<K>>>,
}

impl GroupTable {
    pub fn generators(&self, rep: Rep) -> &[Mat] {
        match rep {
            Rep::Fundamental => &self.fund,
            Rep::Antifundamental => &self.antifund,
            Rep::Adjoint => &self.adj,
        }
    }
}

fn k(p: i128, q: i128) -> K {
    K::frac(p, q).expect("a small fraction")
}

fn ki(p: i128, q: i128) -> K {
    K::gauss(0, 1, p, q).expect("a small fraction")
}

/// `lambda^a / 2`, `a` 0-based, typed in.
fn gell_mann_half(a: usize) -> Mat {
    let z = K::ZERO;
    let h = k(1, 2);
    let mh = k(-1, 2);
    let ih = ki(1, 2);
    let mih = ki(-1, 2);
    match a {
        0 => vec![vec![z, h, z], vec![h, z, z], vec![z, z, z]],
        1 => vec![vec![z, mih, z], vec![ih, z, z], vec![z, z, z]],
        2 => vec![vec![h, z, z], vec![z, mh, z], vec![z, z, z]],
        3 => vec![vec![z, z, h], vec![z, z, z], vec![h, z, z]],
        4 => vec![vec![z, z, mih], vec![z, z, z], vec![ih, z, z]],
        5 => vec![vec![z, z, z], vec![z, z, h], vec![z, h, z]],
        6 => vec![vec![z, z, z], vec![z, z, mih], vec![z, ih, z]],
        7 => {
            // diag(1, 1, -2) / (2 sqrt 3) = diag(1, 1, -2) sqrt3 / 6
            let s6 = K::sqrt3().mul(&k(1, 6)).expect("small");
            let m = s6.mul(&K::int(-2)).expect("small");
            vec![vec![s6, z, z], vec![z, s6, z], vec![z, z, m]]
        }
        _ => panic!("SU(3) has eight generators"),
    }
}

fn of_cq(c: rigid_su2::Cq) -> K {
    K::gauss(
        i128::from(c.re.num),
        i128::from(c.re.den),
        i128::from(c.im.num),
        i128::from(c.im.den),
    )
    .expect("small")
}

fn scale(m: &Mat, x: &K) -> Result<Mat> {
    m.iter()
        .map(|row| row.iter().map(|e| e.mul(x)).collect())
        .collect()
}

fn conj_neg(m: &Mat) -> Result<Mat> {
    m.iter()
        .map(|row| row.iter().map(|e| e.conj().neg()).collect())
        .collect()
}

fn commutator(x: &Mat, y: &Mat, anti: bool) -> Result<Mat> {
    let xy = mat_mul(x, y)?;
    let yx = mat_mul(y, x)?;
    xy.iter()
        .zip(&yx)
        .map(|(a, b)| {
            a.iter()
                .zip(b)
                .map(|(p, q)| if anti { p.add(q) } else { p.sub(q) })
                .collect()
        })
        .collect()
}

/// The tables of `group` (with an optional plant, controls only).
///
/// # Errors
///
/// An overflow (not expected).
pub fn group_table(group: Group, plant: TablePlant) -> Result<GroupTable> {
    let na = group.adjoint_dim();
    let mut fund: Vec<Mat> = match group {
        Group::Su2 => (0..3)
            .map(|a| {
                rigid_su2::generator(Su2Rep::Fundamental, a)
                    .into_iter()
                    .map(|row| row.into_iter().map(of_cq).collect())
                    .collect()
            })
            .collect(),
        Group::Su3 => (0..8).map(gell_mann_half).collect(),
    };
    match (group, plant) {
        (Group::Su3, TablePlant::LambdaForHalfLambda)
        | (Group::Su2, TablePlant::SigmaForHalfSigma) => {
            fund = fund
                .iter()
                .map(|m| scale(m, &K::int(2)))
                .collect::<Result<_>>()?;
        }
        _ => {}
    }
    let antifund: Vec<Mat> = fund.iter().map(conj_neg).collect::<Result<_>>()?;
    // f^abc = -2 i Tr([T^a, T^b] T^c); d^abc = 2 Tr({T^a, T^b} T^c)
    let m2i = ki(-2, 1);
    let mut f = vec![vec![vec![K::ZERO; na]; na]; na];
    let mut d = vec![vec![vec![K::ZERO; na]; na]; na];
    for a in 0..na {
        for b in 0..na {
            let c_ab = commutator(&fund[a], &fund[b], false)?;
            let a_ab = commutator(&fund[a], &fund[b], true)?;
            for c in 0..na {
                f[a][b][c] = mat_trace(&mat_mul(&c_ab, &fund[c])?)?.mul(&m2i)?;
                d[a][b][c] = mat_trace(&mat_mul(&a_ab, &fund[c])?)?.mul(&K::int(2))?;
            }
        }
    }
    if group == Group::Su2 {
        // the SU(2) structure constants are eps (checked here against rigid_su2's table)
        for a in 0..3 {
            for b in 0..3 {
                for c in 0..3 {
                    let e = K::int(i128::from(rigid_su2::epsilon(a, b, c)));
                    if plant == TablePlant::None && f[a][b][c] != e {
                        return Err(SecondError::Check(format!(
                            "SU(2): -2i Tr([T^{a},T^{b}]T^{c}) = {} is not eps = {}",
                            f[a][b][c], e
                        )));
                    }
                }
            }
        }
    }
    if plant == TablePlant::FlipF && group == Group::Su3 {
        for x in f.iter_mut().flatten().flatten() {
            *x = x.neg()?;
        }
    }
    // A: (T^b)_ac = -i f^bac (SU(2): rigid_su2's -i eps, the same)
    let mi = ki(-1, 1);
    let adj: Vec<Mat> = (0..na)
        .map(|b| {
            (0..na)
                .map(|a| (0..na).map(|c| f[b][a][c].mul(&mi)).collect())
                .collect()
        })
        .collect::<Result<_>>()?;
    if group == Group::Su2 && plant == TablePlant::None {
        for (b, m) in adj.iter().enumerate() {
            let r: Mat = rigid_su2::generator(Su2Rep::Adjoint, b)
                .into_iter()
                .map(|row| row.into_iter().map(of_cq).collect())
                .collect();
            if *m != r {
                return Err(SecondError::Check(format!(
                    "SU(2): the adjoint generator {b} differs from rigid_su2's"
                )));
            }
        }
    }
    Ok(GroupTable {
        group,
        fund,
        antifund,
        adj,
        f,
        d,
    })
}

/// The outcome of the exact algebra checks of the tables for one group.
#[derive(Clone, Debug, Default)]
pub struct AlgebraReport {
    pub commutator_entries: usize,
    pub trace_entries: usize,
    pub casimir_f: Option<K>,
    pub casimir_a: Option<K>,
    /// `d^acd d^bcd = x delta^ab` (SU(3)): `x`, and the full contraction `sum d^acd d^acd`.
    pub dd: Option<(K, K)>,
    /// The first failure, by name.
    pub failure: Option<String>,
}

/// `[T^a, T^b] = i f^abc T^c` in F, Fbar, A; `Tr T^a T^b = delta^ab / 2`; `C_F`; `C_A`; `d d` (SU(3)).
///
/// # Errors
///
/// An overflow.
pub fn check_algebra(t: &GroupTable) -> Result<AlgebraReport> {
    let mut out = AlgebraReport::default();
    let na = t.group.adjoint_dim();
    let i = K::i();
    let fail = |out: &mut AlgebraReport, s: String| {
        if out.failure.is_none() {
            out.failure = Some(s);
        }
    };
    for rep in [Rep::Fundamental, Rep::Antifundamental, Rep::Adjoint] {
        let g = t.generators(rep);
        let dim = rep.dim(t.group);
        for a in 0..na {
            for b in 0..na {
                let lhs = commutator(&g[a], &g[b], false)?;
                for r in 0..dim {
                    for c2 in 0..dim {
                        let mut rhs = K::ZERO;
                        for c in 0..na {
                            if !t.f[a][b][c].is_zero() {
                                rhs = rhs.add(&i.mul(&t.f[a][b][c])?.mul(&g[c][r][c2])?)?;
                            }
                        }
                        if lhs[r][c2] != rhs {
                            fail(
                                &mut out,
                                format!(
                                    "{} {}: [T^{}, T^{}] = i f T fails at ({r},{c2}): {} against {}",
                                    t.group.as_str(),
                                    rep.as_str(),
                                    a + 1,
                                    b + 1,
                                    lhs[r][c2],
                                    rhs
                                ),
                            );
                        }
                        out.commutator_entries += 1;
                    }
                }
            }
        }
    }
    let half = k(1, 2);
    for a in 0..na {
        for b in 0..na {
            let tr = mat_trace(&mat_mul(&t.fund[a], &t.fund[b])?)?;
            let want = if a == b { half } else { K::ZERO };
            if tr != want {
                fail(
                    &mut out,
                    format!(
                        "{}: Tr T^{} T^{} = {} (want {})",
                        t.group.as_str(),
                        a + 1,
                        b + 1,
                        tr,
                        want
                    ),
                );
            }
            out.trace_entries += 1;
        }
    }
    // C_F: sum_a T^a T^a = C_F 1
    let n = t.group.n();
    let mut cf = vec![vec![K::ZERO; n]; n];
    for g in &t.fund {
        let sq = mat_mul(g, g)?;
        for r in 0..n {
            for c in 0..n {
                cf[r][c] = cf[r][c].add(&sq[r][c])?;
            }
        }
    }
    let c_f = cf[0][0];
    for r in 0..n {
        for c in 0..n {
            let want = if r == c { c_f } else { K::ZERO };
            if cf[r][c] != want {
                fail(
                    &mut out,
                    format!("{}: sum T^a T^a is not a multiple of 1", t.group.as_str()),
                );
            }
        }
    }
    out.casimir_f = Some(c_f);
    // C_A: sum_cd f^acd f^bcd = C_A delta^ab
    let mut c_a = None;
    let mut dd = None;
    let mut dd_total = K::ZERO;
    for a in 0..na {
        for b in 0..na {
            let mut s = K::ZERO;
            let mut sd = K::ZERO;
            for c in 0..na {
                for e in 0..na {
                    if !t.f[a][c][e].is_zero() && !t.f[b][c][e].is_zero() {
                        s = s.add(&t.f[a][c][e].mul(&t.f[b][c][e])?)?;
                    }
                    if !t.d[a][c][e].is_zero() && !t.d[b][c][e].is_zero() {
                        sd = sd.add(&t.d[a][c][e].mul(&t.d[b][c][e])?)?;
                    }
                }
            }
            if a == b {
                dd_total = dd_total.add(&sd)?;
                match c_a {
                    None => c_a = Some(s),
                    Some(x) if x != s => fail(
                        &mut out,
                        format!("{}: f f not proportional to delta", t.group.as_str()),
                    ),
                    _ => {}
                }
                match dd {
                    None => dd = Some(sd),
                    Some(x) if x != sd => fail(
                        &mut out,
                        format!("{}: d d not proportional to delta", t.group.as_str()),
                    ),
                    _ => {}
                }
            } else if !s.is_zero() || !sd.is_zero() {
                fail(
                    &mut out,
                    format!("{}: f f or d d off the diagonal", t.group.as_str()),
                );
            }
        }
    }
    out.casimir_a = c_a;
    if t.group == Group::Su3 {
        out.dd = dd.map(|x| (x, dd_total));
    }
    let (want_cf, want_ca) = match t.group {
        Group::Su2 => (k(3, 4), K::int(2)),
        Group::Su3 => (k(4, 3), K::int(3)),
    };
    if out.casimir_f != Some(want_cf) {
        let s = format!(
            "{}: C_F = {:?}, want {want_cf}",
            t.group.as_str(),
            out.casimir_f.map(|x| x.text())
        );
        fail(&mut out, s);
    }
    if out.casimir_a != Some(want_ca) {
        let s = format!(
            "{}: C_A = {:?}, want {want_ca}",
            t.group.as_str(),
            out.casimir_a.map(|x| x.text())
        );
        fail(&mut out, s);
    }
    if t.group == Group::Su3 && out.dd.map(|x| x.0) != Some(k(5, 3)) {
        let s = format!(
            "SU3: d^acd d^bcd = {:?} delta^ab, want 5/3",
            out.dd.map(|x| x.0.text())
        );
        fail(&mut out, s);
    }
    Ok(out)
}

/// The tables the tool uses: both groups, possibly with a plant (controls).
#[derive(Clone, Debug)]
pub struct Tables {
    pub su2: GroupTable,
    pub su3: GroupTable,
}

impl Tables {
    /// # Errors
    ///
    /// An overflow, or SU(2) disagreeing with `rigid_su2`.
    pub fn new(plant: TablePlant) -> Result<Tables> {
        Ok(Tables {
            su2: group_table(Group::Su2, plant)?,
            su3: group_table(Group::Su3, plant)?,
        })
    }

    pub fn group(&self, g: Group) -> &GroupTable {
        match g {
            Group::Su2 => &self.su2,
            Group::Su3 => &self.su3,
        }
    }
}
