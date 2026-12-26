//! Projections of vertex functions onto the channels, the projected solve
//! `M y = s` with its exact residual, the inverse-Gram reconstruction, the
//! permuted projectors of leg orbits and the channel list.

use std::collections::{BTreeMap, HashMap};

use serde_json::{Value as Json, json};

use super::{
    ClassShape, MONOMIAL_BASE, ProjectorError, SlotKind,
    counting::invariants,
    structures::{Lab, StructureSet, Term, dot, parse, rebuild},
};
use crate::{
    exact::{FieldArray, PrimeField, SampleStream},
    fingerprint::{Fingerprinter, Samples},
    functional::LocalFunctional,
    matching::{ClassData, linalg},
    readout::Readout,
};

const TAG_DRAW: u64 = 0x5052_4f4a_4452;

/// The number of independent rows per channel: random group and flavour
/// polarisations (and per-draw flavour matrices) of the legs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Draws(pub usize);

/// The projections of vertex functions of one class onto its channels.
///
/// The vertex function is evaluated on explicit samples: every leg's
/// polarisation is a unit vector of its Lorentz-Dirac slot times a random
/// group (and flavour) vector of the draw, the momenta are random points of
/// the `4 m` independent components; the coefficients of every momentum
/// monomial of degree `<= D` are interpolated exactly (three extra points:
/// a vertex function of higher degree is refused), and paired with the
/// channels ([`super`], "Pairing").
pub struct Projector<'a, 'm> {
    /// The structure set.
    pub set: &'a StructureSet,
    fp: &'a Fingerprinter<'m>,
    all: Vec<Vec<usize>>,
    all_index: HashMap<Vec<usize>, usize>,
    points: Vec<Vec<u64>>,
    vander: Vec<Vec<u64>>,
}

fn class_hash(names: &[String]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for n in names {
        for b in n.bytes().chain([0x1f]) {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

impl<'a, 'm> Projector<'a, 'm> {
    /// A projector of `set` with the fingerprinter `fp` (same prime, `D = 4`).
    ///
    /// # Errors
    ///
    /// A fingerprinter of another prime or dimension.
    pub fn new(set: &'a StructureSet, fp: &'a Fingerprinter<'m>) -> Result<Self, ProjectorError> {
        if let Some(reason) = set.control() {
            return Err(ProjectorError::Class {
                class: set.shape.class.clone(),
                what: format!("a control set is not projected on ({reason})"),
            });
        }
        let f = fp.field();
        if f.p() != set.field.p() || fp.dimension() != 4 {
            return Err(ProjectorError::Class {
                class: set.shape.class.clone(),
                what: "the fingerprinter must be four-dimensional over the prime of the set".into(),
            });
        }
        let shape = &set.shape;
        let mut all = Vec::new();
        for k in 0..=shape.degree {
            all.extend(shape.monomials(k));
        }
        let all_index = all
            .iter()
            .enumerate()
            .map(|(i, m)| (m.clone(), i))
            .collect();
        let nvars = 4 * shape.m();
        let mut stream = SampleStream::new(&[TAG_DRAW, f.p(), class_hash(&shape.class), 1]);
        let npoints = all.len() + 3;
        let points: Vec<Vec<u64>> = (0..npoints)
            .map(|_| (0..nvars).map(|_| stream.nonzero(f)).collect())
            .collect();
        let vander = points
            .iter()
            .map(|pt| {
                all.iter()
                    .map(|m| m.iter().fold(1, |acc, x| f.mul(acc, pt[*x])))
                    .collect()
            })
            .collect();
        Ok(Projector {
            set,
            fp,
            all,
            all_index,
            points,
            vander,
        })
    }

    /// The samples of draw `r`: sample `c * n_points + t` has the unit
    /// polarisations `c` and the momentum point `t`; with `perm`, leg `i`
    /// carries the Lorentz-Dirac component and the momentum of leg `perm[i]`
    /// (its group and flavour vector stay: the permuted projectors act on the
    /// Lorentz-Dirac and momentum slots, group factors are labels outside).
    ///
    /// # Errors
    ///
    /// The fingerprinter.
    pub fn samples(&self, r: usize, perm: Option<&[usize]>) -> Result<Samples, ProjectorError> {
        let shape = &self.set.shape;
        let fp = self.fp;
        let f = fp.field();
        let n_legs = shape.legs.len();
        let ld = shape.ld_size();
        let np = self.points.len();
        let n = ld * np;
        let mut stream = SampleStream::new(&[
            TAG_DRAW,
            fp.seed(),
            class_hash(&shape.class),
            r as u64,
            f.p(),
        ]);
        // group vectors per leg (over the non-Lorentz-Dirac slots)
        let mut dims = Vec::new();
        let mut group: Vec<Vec<u64>> = Vec::new();
        for (j, leg) in shape.legs.iter().enumerate() {
            let d = fp.slot_dims(&leg.field)?;
            let gsize: usize = d
                .iter()
                .enumerate()
                .filter(|(s, _)| Some(*s) != shape.ld_slot[j])
                .map(|(_, x)| *x)
                .product();
            group.push((0..gsize).map(|_| stream.nonzero(f)).collect());
            dims.push(d);
        }
        let src = |i: usize| perm.map_or(i, |p| p[i]);
        if let Some(p) = perm {
            check_perm(shape, p)?;
        }
        let mut pols = Vec::new();
        for i in 0..n_legs {
            let j = src(i);
            let d = &dims[i];
            let size: usize = d.iter().product();
            let mut data = Vec::with_capacity(n * size);
            for c in 0..ld {
                let comps = shape.ld_components(c);
                for _ in 0..np {
                    for flat in 0..size {
                        // slot indices of `flat`
                        let mut rem = flat;
                        let mut idx = vec![0; d.len()];
                        for (s, dd) in d.iter().enumerate().rev() {
                            idx[s] = rem % dd;
                            rem /= dd;
                        }
                        let mut g = 0usize;
                        let mut ok = true;
                        for (s, dd) in d.iter().enumerate() {
                            if Some(s) == shape.ld_slot[i] {
                                ok = idx[s] == comps[j];
                            } else {
                                g = g * dd + idx[s];
                            }
                            if !ok {
                                break;
                            }
                        }
                        data.push(if ok { group[i][g] } else { 0 });
                    }
                }
            }
            let mut shape_n = vec![n];
            shape_n.extend(d);
            pols.push(FieldArray::from_data(&shape_n, data)?);
        }
        let m = shape.m();
        let mut momenta = Vec::with_capacity(n);
        for _ in 0..ld {
            for pt in &self.points {
                let mut legs: Vec<Vec<u64>> =
                    (0..m).map(|l| pt[4 * l..4 * l + 4].to_vec()).collect();
                let mut last = vec![0u64; 4];
                for l in &legs {
                    for (a, b) in last.iter_mut().zip(l) {
                        *a = f.sub(*a, *b);
                    }
                }
                legs.push(last);
                momenta.push(
                    (0..n_legs)
                        .map(|i| legs[src(i)].clone())
                        .collect::<Vec<_>>(),
                );
            }
        }
        // per-draw flavour matrices, the same on every sample of the draw
        let base = fp.samples(&shape.class, 1, 7919 + r as u64)?;
        let params = base
            .parameters()
            .iter()
            .map(|(k, a)| {
                let one = a.data().to_vec();
                let mut shape_n = a.shape().to_vec();
                shape_n[0] = n;
                let data: Vec<u64> = (0..n).flat_map(|_| one.iter().copied()).collect();
                (*k, FieldArray::from_data(&shape_n, data).expect("shape"))
            })
            .collect();
        Ok(fp.explicit_samples(&shape.class, &momenta, pols, Some(params))?)
    }

    /// The fermion sign of a permutation of the legs (inversions among the
    /// odd legs).
    pub fn fermi_sign(&self, perm: &[usize]) -> i64 {
        let odd: Vec<usize> = perm
            .iter()
            .copied()
            .filter(|j| self.set.shape.odd[*j])
            .collect();
        let mut inv = 0;
        for a in 0..odd.len() {
            for b in a + 1..odd.len() {
                if odd[a] > odd[b] {
                    inv += 1;
                }
            }
        }
        if inv % 2 == 0 { 1 } else { -1 }
    }

    /// The coefficients `v[c][m]` (all monomials of degree `<= D`) from the
    /// values on [`Projector::samples`].
    ///
    /// # Errors
    ///
    /// [`ProjectorError::Polynomial`] for data of higher degree.
    pub fn coefficients(&self, values: &[u64]) -> Result<Vec<Vec<u64>>, ProjectorError> {
        let f = self.set.field.clone();
        let np = self.points.len();
        let ld = self.set.shape.ld_size();
        let bs: Vec<Vec<u64>> = (0..ld)
            .map(|c| values[c * np..(c + 1) * np].to_vec())
            .collect();
        linalg::solve(&f, &self.vander, &bs, self.all.len(), true).map_err(|_| {
            ProjectorError::Polynomial {
                class: self.set.shape.class.clone(),
                degree: self.set.shape.degree,
            }
        })
    }

    /// The vertex-function vector of degree `k` (coordinates of the set).
    pub fn block_vector(&self, coeffs: &[Vec<u64>], k: usize) -> Vec<u64> {
        let monos = self.set.monomials(k);
        let mut out = Vec::with_capacity(coeffs.len() * monos.len());
        for row in coeffs {
            for m in monos {
                out.push(row[self.all_index[m]]);
            }
        }
        out
    }

    /// The projections onto every channel; non-zero data at a degree without
    /// channels are refused.
    ///
    /// # Errors
    ///
    /// [`ProjectorError::Degree`].
    pub fn project(&self, coeffs: &[Vec<u64>]) -> Result<Vec<u64>, ProjectorError> {
        let shape = &self.set.shape;
        let ks = shape.ks();
        for (mi, m) in self.all.iter().enumerate() {
            if !ks.contains(&m.len()) && coeffs.iter().any(|row| row[mi] != 0) {
                return Err(ProjectorError::Degree {
                    class: shape.class.clone(),
                    k: m.len(),
                    degree: shape.degree,
                });
            }
        }
        let f = &self.set.field;
        let mut blocks: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
        for k in &ks {
            blocks.insert(*k, self.block_vector(coeffs, *k));
        }
        Ok((0..self.set.channels.len())
            .map(|i| dot(f, self.set.projector(i), &blocks[&self.set.channels[i].k]))
            .collect())
    }

    /// Rows `(draw r, channel i)` (draw-major) of the projections of an
    /// evaluator, with leg permutation `perm` (Fermi sign included).
    ///
    /// # Errors
    ///
    /// The evaluator, [`Projector::coefficients`], [`Projector::project`].
    pub fn rows_with(
        &self,
        draws: Draws,
        perm: Option<&[usize]>,
        mut evaluate: impl FnMut(&Samples) -> Result<Vec<u64>, ProjectorError>,
    ) -> Result<Vec<u64>, ProjectorError> {
        let f = &self.set.field;
        let sign = perm.map_or(1, |p| self.fermi_sign(p));
        let mut out = Vec::new();
        for r in 0..draws.0 {
            let s = self.samples(r, perm)?;
            let mut vals = evaluate(&s)?;
            if sign < 0 {
                vals = vals.into_iter().map(|v| f.neg(v)).collect();
            }
            out.extend(self.project(&self.coefficients(&vals)?)?);
        }
        Ok(out)
    }

    /// The projected tree rules `M` of functionals: rows `(draw, channel)`,
    /// one column per functional.
    ///
    /// # Errors
    ///
    /// The fingerprints.
    pub fn functional_rows(
        &self,
        functionals: &[LocalFunctional],
        draws: Draws,
    ) -> Result<Vec<Vec<u64>>, ProjectorError> {
        let nch = self.set.channels.len();
        let mut cols: Vec<Vec<u64>> = vec![Vec::with_capacity(draws.0 * nch); functionals.len()];
        for r in 0..draws.0 {
            let s = self.samples(r, None)?;
            for (col, func) in cols.iter_mut().zip(functionals) {
                let vals = self.fp.functional(func, &s)?;
                col.extend(self.project(&self.coefficients(&vals)?)?);
            }
        }
        Ok(linalg::transpose(&cols, draws.0 * nch))
    }

    /// The projected tree rules with enough draws: draws are added (from
    /// `start`, at most `max`) until two more draws leave the rank unchanged;
    /// the rows and their rank.
    ///
    /// # Errors
    ///
    /// The fingerprints.
    pub fn stable_rows(
        &self,
        functionals: &[LocalFunctional],
        start: usize,
        max: usize,
    ) -> Result<(Draws, Vec<Vec<u64>>, usize), ProjectorError> {
        let f = &self.set.field;
        let nch = self.set.channels.len();
        let mut rows: Vec<Vec<u64>> = Vec::new();
        let mut ranks: Vec<usize> = Vec::new();
        for r in 0..max.max(start) {
            let s = self.samples(r, None)?;
            let mut cols = Vec::with_capacity(functionals.len());
            for func in functionals {
                let vals = self.fp.functional(func, &s)?;
                cols.push(self.project(&self.coefficients(&vals)?)?);
            }
            rows.extend(linalg::transpose(&cols, nch));
            ranks.push(if functionals.is_empty() {
                0
            } else {
                linalg::rank(f, &rows)
            });
            let d = ranks.len();
            if d >= start.max(3) && ranks[d - 1] == ranks[d - 3] {
                return Ok((Draws(d), rows, ranks[d - 1]));
            }
        }
        let d = ranks.len();
        Ok((Draws(d), rows, ranks.last().copied().unwrap_or(0)))
    }

    /// The projected class data `s` of a readout (rows `(draw, channel)`).
    ///
    /// # Errors
    ///
    /// The provider ([`ProjectorError::Data`]).
    pub fn data_rows(
        &self,
        data: &dyn ClassData,
        readout: &Readout,
        draws: Draws,
    ) -> Result<Vec<u64>, ProjectorError> {
        let class = self.set.shape.class.clone();
        self.rows_with(draws, None, |s| {
            data.values(readout, &class, self.fp, s)
                .map_err(|e| ProjectorError::Data(e.to_string()))
        })
    }

    /// The coefficients of a functional on draw `r` (for the reconstruction
    /// and the permutation checks).
    ///
    /// # Errors
    ///
    /// The fingerprints.
    pub fn functional_coefficients(
        &self,
        func: &LocalFunctional,
        r: usize,
    ) -> Result<Vec<Vec<u64>>, ProjectorError> {
        let s = self.samples(r, None)?;
        self.coefficients(&self.fp.functional(func, &s)?)
    }
}

// ------------------------------------------------------------------------------------- the solve

/// The rows of one class: `(class, M rows (one entry per element), s)`.
pub type ClassRows = (Vec<String>, Vec<Vec<u64>>, Vec<u64>);

/// How a projected solve treats elements it cannot determine.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolveMode<'a> {
    /// Every element must be determined: an element without a row in any
    /// class ([`ProjectorError::Unfixed`]) and a kernel
    /// ([`ProjectorError::Kernel`]) are refused by name.
    Unique,
    /// A partial answer, asked for with the reason (recorded in
    /// [`ProjectedSolve::partial`]): elements without rows and kernels are
    /// reported, only the determined coordinates are meaningful.
    Partial {
        /// Why a partial answer is wanted.
        reason: &'a str,
    },
}

/// The over-determined projected solve: the solution, the residual of every
/// row and the elements no class of the solve fixes.
#[derive(Clone, Debug)]
pub struct ProjectedSolve {
    /// `y` (zero for unfixed elements).
    pub y: Vec<u64>,
    /// `s - M y` per class.
    pub residual: Vec<(Vec<String>, Vec<u64>)>,
    /// `Some(reason)` for a partial solve ([`SolveMode::Partial`]): `y` is
    /// meaningful only outside `unfixed` and `undetermined`.
    pub partial: Option<String>,
    /// Elements without a row in the classes of the solve (partial solves only).
    pub unfixed: Vec<String>,
    /// Elements whose coordinate the rows do not determine (a kernel; only
    /// when the solve was not required unique; their `y` is that of the
    /// solution with the free unknowns zero).
    pub undetermined: Vec<String>,
    /// Per component with a kernel: its classes, the kernel dimension and the
    /// elements the kernel moves.
    pub kernels: Vec<(Vec<Vec<String>>, usize, Vec<String>)>,
    /// Rows and unknowns per component.
    pub components: Vec<(Vec<Vec<String>>, usize, usize)>,
}

impl ProjectedSolve {
    /// Whether every residual is exactly zero.
    pub fn exact(&self) -> bool {
        self.residual.iter().all(|(_, r)| r.iter().all(|x| *x == 0))
    }

    /// The classes with a non-zero residual.
    pub fn failing(&self) -> Vec<Vec<String>> {
        self.residual
            .iter()
            .filter(|(_, r)| r.iter().any(|x| *x != 0))
            .map(|(c, _)| c.clone())
            .collect()
    }
}

/// `M y = s` over the classes `rows` (`(class, M rows with one entry per
/// element, s)`), per connected component of the elements' supports
/// (`support[a]`: the classes of element `a`): `y` from a maximal set of
/// independent rows, then the residual `s - M y` of EVERY row (the same for
/// every solution). With [`SolveMode::Unique`] an element without a row in any
/// of the classes and a component without full column rank are refused by
/// name; with [`SolveMode::Partial`] they are reported and only the determined
/// coordinates are meaningful ([`ProjectedSolve::undetermined`]). A non-zero
/// column of an element on a class outside its declared support is refused by
/// name in both modes ([`ProjectorError::Support`]). In
/// [`SolveMode::Unique`] a non-zero residual on any row is refused
/// ([`ProjectorError::Residual`], the classes named); a partial solve returns
/// it. Inputs that do not fit together (a support per element, rows of the
/// length of `names`, `s` of the length of `M`, each class once, a partial
/// solve with its reason, at least one class) are refused
/// ([`ProjectorError::Solve`]).
///
/// # Errors
///
/// [`ProjectorError::Solve`], [`ProjectorError::Unfixed`],
/// [`ProjectorError::Kernel`], [`ProjectorError::Support`],
/// [`ProjectorError::Residual`].
pub fn projected_solve(
    f: &PrimeField,
    rows: &[ClassRows],
    names: &[String],
    support: &[Vec<Vec<String>>],
    what: &str,
    mode: SolveMode,
) -> Result<ProjectedSolve, ProjectorError> {
    let unique = mode == SolveMode::Unique;
    // every input is checked before it is read (a check that lacks an input refuses)
    let shape_err = |w: String| ProjectorError::Solve {
        what: what.into(),
        problem: w,
    };
    if let SolveMode::Partial { reason } = mode
        && reason.trim().is_empty()
    {
        return Err(shape_err(
            "a partial solve needs the reason it is asked for".into(),
        ));
    }
    // no class is no check (elements without rows are then all unfixed, or nothing is solved);
    // no element with classes is a residual check of the data alone
    if rows.is_empty() {
        return Err(shape_err(format!(
            "{} elements and no class: a solve of nothing is no result",
            names.len()
        )));
    }
    if support.len() != names.len() {
        return Err(shape_err(format!(
            "{} supports for {} elements (every element needs its support, an empty list for none)",
            support.len(),
            names.len()
        )));
    }
    let mut seen = std::collections::BTreeSet::new();
    for (class, m, s) in rows {
        if !seen.insert(class) {
            return Err(shape_err(format!("class {class:?} is given twice")));
        }
        if m.len() != s.len() {
            return Err(shape_err(format!(
                "class {class:?}: {} rows of M and {} entries of s",
                m.len(),
                s.len()
            )));
        }
        if let Some(r) = m.iter().position(|row| row.len() != names.len()) {
            return Err(shape_err(format!(
                "class {class:?}: row {r} of M has {} entries for {} elements",
                m[r].len(),
                names.len()
            )));
        }
    }
    for (class, m, _) in rows {
        for (a, sup) in support.iter().enumerate() {
            if !sup.contains(class) && m.iter().any(|row| row[a] != 0) {
                return Err(ProjectorError::Support {
                    element: names[a].clone(),
                    class: class.clone(),
                });
            }
        }
    }
    let nc = rows.len();
    let index: HashMap<&Vec<String>, usize> =
        rows.iter().enumerate().map(|(i, r)| (&r.0, i)).collect();
    let mut parent: Vec<usize> = (0..nc).collect();
    fn find(p: &mut [usize], mut x: usize) -> usize {
        while p[x] != x {
            p[x] = p[p[x]];
            x = p[x];
        }
        x
    }
    let mut touch: Vec<Vec<usize>> = Vec::new();
    for s in support {
        let cs: Vec<usize> = s.iter().filter_map(|c| index.get(c).copied()).collect();
        for w in cs.windows(2) {
            let (a, b) = (find(&mut parent, w[0]), find(&mut parent, w[1]));
            parent[a] = b;
        }
        touch.push(cs);
    }
    let mut comps: BTreeMap<usize, (Vec<usize>, Vec<usize>)> = BTreeMap::new();
    for c in 0..nc {
        let r = find(&mut parent, c);
        comps.entry(r).or_default().0.push(c);
    }
    let mut unfixed = Vec::new();
    for (a, cs) in touch.iter().enumerate() {
        match cs.first() {
            Some(c) => {
                let r = find(&mut parent, *c);
                comps.get_mut(&r).expect("a component").1.push(a);
            }
            None => unfixed.push(names[a].clone()),
        }
    }
    if unique && !unfixed.is_empty() {
        return Err(ProjectorError::Unfixed {
            what: what.into(),
            elements: unfixed,
        });
    }
    let mut y = vec![0; names.len()];
    let mut components = Vec::new();
    let mut undetermined = Vec::new();
    let mut kernels = Vec::new();
    for (classes, cols) in comps.values() {
        let mut m: Vec<Vec<u64>> = Vec::new();
        let mut s: Vec<u64> = Vec::new();
        for c in classes {
            for (row, rhs) in rows[*c].1.iter().zip(&rows[*c].2) {
                m.push(cols.iter().map(|a| row[*a]).collect());
                s.push(*rhs);
            }
        }
        let cnames: Vec<Vec<String>> = classes.iter().map(|c| rows[*c].0.clone()).collect();
        components.push((cnames.clone(), m.len(), cols.len()));
        if cols.is_empty() {
            continue;
        }
        let (_, piv) = linalg::rref(f, m.clone(), cols.len());
        if piv.len() < cols.len() {
            let free: Vec<String> = (0..cols.len())
                .filter(|c| !piv.contains(c))
                .map(|c| names[cols[c]].clone())
                .collect();
            if unique {
                return Err(ProjectorError::Kernel {
                    what: what.into(),
                    dimension: free.len(),
                    free,
                    classes: cnames,
                });
            }
            // the coordinates that every solution shares are determined
            let null = linalg::nullspace(f, &m, cols.len());
            let open: Vec<String> = (0..cols.len())
                .filter(|c| null.iter().any(|v| v[*c] != 0))
                .map(|c| names[cols[c]].clone())
                .collect();
            undetermined.extend(open.iter().cloned());
            kernels.push((cnames.clone(), null.len(), open));
        }
        let ind = linalg::independent_columns(f, &linalg::transpose(&m, cols.len()));
        let sub: Vec<Vec<u64>> = ind.iter().map(|r| m[*r].clone()).collect();
        let rhs: Vec<u64> = ind.iter().map(|r| s[*r]).collect();
        let sol = linalg::solve(f, &sub, &[rhs], cols.len(), false).map_err(|_| {
            ProjectorError::Kernel {
                what: what.into(),
                dimension: 0,
                free: Vec::new(),
                classes: cnames.clone(),
            }
        })?;
        for (a, v) in cols.iter().zip(&sol[0]) {
            y[*a] = *v;
        }
    }
    let residual = rows
        .iter()
        .map(|(c, m, s)| {
            let my = linalg::mat_vec(f, m, &y);
            (
                c.clone(),
                s.iter().zip(&my).map(|(a, b)| f.sub(*a, *b)).collect(),
            )
        })
        .collect::<Vec<(Vec<String>, Vec<u64>)>>();
    if unique {
        // the residual is the check at T (C5): a unique solve with a non-zero residual is refused
        // by name, never returned for the caller to inspect
        let failing: Vec<Vec<String>> = residual
            .iter()
            .filter(|(_, r)| r.iter().any(|x| *x != 0))
            .map(|(c, _)| c.clone())
            .collect();
        if !failing.is_empty() {
            return Err(ProjectorError::Residual {
                what: what.into(),
                classes: failing,
            });
        }
    }
    Ok(ProjectedSolve {
        y,
        residual,
        partial: match mode {
            SolveMode::Unique => None,
            SolveMode::Partial { reason } => Some(reason.to_owned()),
        },
        unfixed,
        undetermined,
        kernels,
        components,
    })
}

/// The inverse-Gram reconstruction of a vertex-function vector `v` of degree
/// `k`: its projections onto a basis of ALL invariants (the kernel of the
/// generators, [`super::counting::invariants`]) predicted from its
/// projections onto the set, `<K_l, v> = sum_j <K_l, X_j> (G^-1 s)_j`; the
/// number of kernel directions where the prediction fails (0 when the set is
/// complete and `v` is invariant).
///
/// # Errors
///
/// A singular Gram matrix ([`ProjectorError::Class`]); the kernel.
pub fn reconstruction_defect(
    set: &StructureSet,
    k: usize,
    v: &[u64],
) -> Result<usize, ProjectorError> {
    let f = &set.field;
    let idx = set.of_degree(k);
    let g = set.gram(k);
    let s: Vec<u64> = idx.iter().map(|i| dot(f, set.projector(*i), v)).collect();
    let a = if idx.is_empty() {
        Vec::new()
    } else {
        linalg::solve(f, &g, &[s], idx.len(), true)
            .map_err(|_| ProjectorError::Class {
                class: set.shape.class.clone(),
                what: format!("singular Gram matrix at k = {k}"),
            })?
            .remove(0)
    };
    let mut bad = 0;
    for kv in invariants(&set.shape, f, k, false)? {
        let direct = dot(f, &kv, v);
        let recon = idx.iter().zip(&a).fold(0, |acc, (j, aj)| {
            f.add(acc, f.mul(dot(f, &kv, set.mirror(*j)), *aj))
        });
        if direct != recon {
            bad += 1;
        }
    }
    Ok(bad)
}

// ------------------------------------------------------------------------------------- permutations

/// The monomial substitution of `p_l -> p_{perm(l)}` (`p_n = -sum`), as
/// variable images: `x -> [(sign, x')]` (1-based momentum labels).
fn substitute(shape: &ClassShape, target: impl Fn(usize) -> usize, x: usize) -> Vec<(bool, usize)> {
    let n = shape.legs.len();
    let m = shape.m();
    let (l, mu) = (x / 4 + 1, x % 4);
    let t = target(l);
    if t == 0 {
        return Vec::new();
    }
    if t < n {
        vec![(false, 4 * (t - 1) + mu)]
    } else {
        (1..=m).map(|i| (true, 4 * (i - 1) + mu)).collect()
    }
}

/// `sigma v` of a vertex-function vector of degree `k`:
/// `(sigma V)(e, p) = sign V(e_sigma, p_sigma)`, by coordinates.
///
/// # Errors
///
/// [`ProjectorError::Permutation`].
pub fn permute_vertex_vector(
    set: &StructureSet,
    k: usize,
    v: &[u64],
    perm: &[usize],
    sign: i64,
) -> Result<Vec<u64>, ProjectorError> {
    let shape = &set.shape;
    check_perm(shape, perm)?;
    let f = &set.field;
    let monos = set.monomials(k);
    let nm = monos.len();
    let index: HashMap<&Vec<usize>, usize> =
        monos.iter().enumerate().map(|(i, m)| (m, i)).collect();
    let mut out = vec![0; v.len()];
    for c in 0..shape.ld_size() {
        let comps = shape.ld_components(c);
        // c' with c'_{perm(i)} = c_i
        let mut cp = vec![0; comps.len()];
        for (i, ci) in comps.iter().enumerate() {
            cp[perm[i]] = *ci;
        }
        let cpi = shape.ld_index(&cp);
        for (mi, mono) in monos.iter().enumerate() {
            let x = v[c * nm + mi];
            if x == 0 {
                continue;
            }
            // expand m(L p)
            let mut terms: Vec<(bool, Vec<usize>)> = vec![(false, Vec::new())];
            for var in mono {
                let imgs = substitute(shape, |l| perm[l - 1] + 1, *var);
                let mut next = Vec::new();
                for (s, t) in &terms {
                    for (s2, y) in &imgs {
                        let mut t2 = t.clone();
                        t2.push(*y);
                        next.push((s ^ s2, t2));
                    }
                }
                terms = next;
            }
            for (neg, mut t) in terms {
                t.sort_unstable();
                let at = cpi * nm + index[&t];
                let val = if neg ^ (sign < 0) { f.neg(x) } else { x };
                out[at] = f.add(out[at], val);
            }
        }
    }
    Ok(out)
}

fn check_perm(shape: &ClassShape, perm: &[usize]) -> Result<(), ProjectorError> {
    let n = shape.legs.len();
    let mut seen = vec![false; n];
    let ok = perm.len() == n
        && perm
            .iter()
            .all(|p| *p < n && !std::mem::replace(&mut seen[*p], true))
        && perm
            .iter()
            .enumerate()
            .all(|(i, p)| shape.class[i] == shape.class[*p]);
    if ok {
        Ok(())
    } else {
        Err(ProjectorError::Permutation {
            class: shape.class.clone(),
            perm: perm.to_vec(),
        })
    }
}

impl StructureSet {
    /// The permuted projectors of a leg permutation `perm` (`perm[i]`: the
    /// leg whose data leg `i` receives; identical fields only), with the Fermi
    /// sign of the odd legs: `<P^sigma, V> = <P, sigma V>`,
    /// `(sigma V)(e, p) = sign V(e_sigma, p_sigma)`. A slot of leg `i` becomes
    /// the slot of leg `sigma^-1(i)`; a monomial slot on `p_l` becomes
    /// `p_{sigma^-1(l)} - p_{sigma^-1(n)}` (each term present only for an
    /// independent momentum). The mirrors are relabelled alike (the Gram
    /// matrix of the unpermuted set is the one to use).
    ///
    /// # Errors
    ///
    /// [`ProjectorError::Permutation`]; the evaluator.
    pub fn permuted(&self, perm: &[usize]) -> Result<StructureSet, ProjectorError> {
        let shape = &self.shape;
        check_perm(shape, perm)?;
        let n = shape.legs.len();
        let mut inv = vec![0; n];
        for (i, p) in perm.iter().enumerate() {
            inv[*p] = i;
        }
        let odd: Vec<usize> = perm.iter().copied().filter(|j| shape.odd[*j]).collect();
        let inversions = (0..odd.len())
            .flat_map(|a| (a + 1..odd.len()).map(move |b| (a, b)))
            .filter(|(a, b)| odd[*a] > odd[*b])
            .count();
        let sign_neg = inversions % 2 == 1;
        let leg_labs: Vec<Option<Lab>> = (0..n)
            .map(|j| {
                shape
                    .ld_label(j)
                    .and_then(|a| super::structures::lab_of(a.as_view()))
            })
            .collect();
        let relabel = |expr: &symbolica::atom::Atom,
                       name: &str|
         -> Result<symbolica::atom::Atom, ProjectorError> {
            let mut out: Vec<Term> = Vec::new();
            for t in parse(expr, name)? {
                // options per label occurrence: a list of (negate, new label)
                let mut variants: Vec<(bool, Term)> = vec![(
                    sign_neg,
                    Term {
                        coef: t.coef.clone(),
                        factors: Vec::new(),
                    },
                )];
                for (head, labs) in &t.factors {
                    let mut opts: Vec<(bool, Vec<Lab>)> = vec![(false, Vec::new())];
                    for l in labs {
                        let choices: Vec<(bool, Lab)> =
                            if let Some(j) = leg_labs.iter().position(|x| x.as_ref() == Some(l)) {
                                vec![(false, leg_labs[inv[j]].expect("a slot"))]
                            } else if let Lab::Lor(x) = l
                                && *x >= MONOMIAL_BASE
                                && *x < MONOMIAL_BASE + 64 * 64
                            {
                                let slot = (x - MONOMIAL_BASE) / 64;
                                let lab = ((x - MONOMIAL_BASE) % 64) as usize;
                                let mut c = Vec::new();
                                let a = inv[lab - 1] + 1;
                                if a < n {
                                    c.push((false, Lab::Lor(MONOMIAL_BASE + 64 * slot + a as u64)));
                                }
                                let b = inv[n - 1] + 1;
                                if b < n {
                                    c.push((true, Lab::Lor(MONOMIAL_BASE + 64 * slot + b as u64)));
                                }
                                c
                            } else {
                                vec![(false, *l)]
                            };
                        let mut next = Vec::new();
                        for (s, cur) in &opts {
                            for (s2, nl) in &choices {
                                let mut c2 = cur.clone();
                                c2.push(*nl);
                                next.push((s ^ s2, c2));
                            }
                        }
                        opts = next;
                    }
                    let mut nv = Vec::new();
                    for (s, term) in &variants {
                        for (s2, labs2) in &opts {
                            let mut t2 = term.clone();
                            t2.factors.push((*head, labs2.clone()));
                            nv.push((s ^ s2, t2));
                        }
                    }
                    variants = nv;
                }
                for (neg, mut term) in variants {
                    if neg {
                        term.coef = -term.coef;
                    }
                    out.push(term);
                }
            }
            Ok(rebuild(&out))
        };
        let mut channels = Vec::new();
        for ch in &self.channels {
            let mut c = ch.clone();
            c.expression = relabel(&ch.expression, &ch.name)?;
            c.mirror = relabel(&ch.mirror, &ch.name)?;
            c.name = format!("{}^{perm:?}", ch.name);
            channels.push(c);
        }
        StructureSet::from_channels(shape.clone(), &self.field, channels)
    }

    /// The channel list (format `feynkit-renorm.projectors/1`): the legs with
    /// their labels, the momentum convention, the monomial labels, every
    /// channel (expression, mirror, degree, parity, chirality) and the Gram
    /// blocks over the set's prime.
    pub fn channel_list(&self) -> Json {
        let shape = &self.shape;
        let legs: Vec<Json> = shape
            .legs
            .iter()
            .enumerate()
            .map(|(j, leg)| {
                let (slot, row, chir) = match shape.kinds[j] {
                    SlotKind::Scalar => ("none", Json::Null, Json::Null),
                    SlotKind::Vector => ("lorentz", Json::Null, Json::Null),
                    SlotKind::Spinor { row, chirality } => {
                        ("spinor", json!(row), json!(format!("{chirality:?}")))
                    }
                };
                json!({
                    "field": leg.field,
                    "momentum": leg.momentum,
                    "slot": slot,
                    "label": shape.ld_label(j).map(|a| a.to_string()),
                    "psibar_type": row,
                    "chirality": chir,
                })
            })
            .collect();
        let channels: Vec<Json> = self
            .channels
            .iter()
            .map(|c| {
                json!({
                    "name": c.name,
                    "k": c.k,
                    "parity_odd": c.parity_odd,
                    "chiral": c.chiral,
                    "expression": c.expression.to_string(),
                    "mirror": c.mirror.to_string(),
                })
            })
            .collect();
        let gram: serde_json::Map<String, Json> = shape
            .ks()
            .into_iter()
            .map(|k| (k.to_string(), json!(self.gram(k))))
            .collect();
        json!({
            "format": "feynkit-renorm.projectors/1",
            "class": shape.class,
            "weighted_degree": shape.degree,
            "degrees": shape.ks(),
            "legs": legs,
            "momenta": {
                "independent": (1..=shape.m()).collect::<Vec<_>>(),
                "rule": "p_n = -(p_1 + ... + p_m), incoming",
            },
            "monomial_label": format!("lor({MONOMIAL_BASE} + 64 * slot + l): slot of the monomial, momentum p_l"),
            "pairing": "sum over components of P^{c,m} (contravariant, symmetrised over the monomial slots) times the coefficient of m(p) in the vertex function with unit polarisations e_c; Dirac: tr(Pi M), Pi row index = Psi-type leg",
            "prime": self.field.p(),
            "channels": channels,
            "gram": gram,
        })
    }
}
