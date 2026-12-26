//! Matching of summed loop data of the classes onto operator bases at order 1
//! (port of the oracle's `matching` module, the order-1 part: report
//! 02_method sec:m-algorithm steps 5, 6 and 8; 04z sec:st-dS, sec:st-X).
//!
//! # Input data
//!
//! The per-class results of the diagrams at order `l` are amplitudes
//! `T Gamma = (i/(16 pi^2))^l sum c[r, k] eta^r / eps^k`; a quantity is a
//! [`Readout`] of these sums. Two are read at one loop: the pole
//! (`c[0, 1] = N0`, `D = 6` with full spinors; at ghost number 0 it equals
//! `-V_C` with `deltaS^(1) = C / (16 pi^2 eps)`) and the breaking (`P N1 =
//! c[1, 1]` in `D = 4` on physical samples; `X_1 = sum P N1`).
//! [`FunctionalData`] serves the data of given local functionals (the frozen
//! order data of the oracle, `C` and `X_1`) through the same interface
//! ([`ClassData`]) as loop data.
//!
//! # Fits (binding rules of the port)
//!
//! * The rows of a fit are the oracle's layout ([`counts`]): per class the
//!   number of basis elements touching it plus a margin of four, in every fit
//!   dimension.
//! * The fit is solved per connected component of classes linked by shared
//!   elements ([`components`]) and must be **unique**: a component with a
//!   kernel is refused by name ([`MatchingError::Kernel`]), never solved by
//!   dropping directions; data outside the span are refused naming the
//!   classes ([`MatchingError::NotInSpan`]).
//! * Every fit is **verified** on independent samples (another salt) over a
//!   prime that no reconstruction uses ([`verification_field`]), in its fit
//!   dimensions and in further dimensions that are not among them (`D = 8,
//!   10` for the singular fit made in `D = 6`): an operator that the fit rows
//!   do not see is refused ([`MatchingError::Verification`]).
//! * Coefficients are exact polynomials in the free parameters, rationals
//!   certified over several primes ([`crate::params::reconstruct`]).
//! * Zeros (the `b_d`-closedness of an evanescent operator) are decided in
//!   `D = 4, 6, 8` (`10` with four hatted gammas) and confirmed on a second
//!   prime with other samples ([`crate::baction::certified_zero`]).
//!
//! # Outputs
//!
//! * [`match_singular`]: the coefficients of `C` on the d-dimensional
//!   singular basis (continued `Q` plus the evanescent operators), its
//!   four-dimensional limit (required `b`-closed), the closure rank, its
//!   decomposition on the derived field and parameter directions (the
//!   renormalisation constants), and the `b_d`-closedness of the evanescent
//!   operators; [`constant_matrices`], [`beta_functions`],
//!   [`anomalous_dimensions`].
//! * [`match_breaking`]: `X_1` on the basis `N`, `b X = 0` on the
//!   ghost-number-2 classes, and the anomaly analysis (components of `X`
//!   outside `b(span Q)`).
//!
//! Orders `>= 2` (the all-order basis, pole orders `j >= 2`, the channel
//! loop) are [`crate::orders`]; [`OrderContext::new`] accepts every order
//! `>= 1`, [`match_singular`] is the order-1 fit only, and the single-channel
//! fits of this module ([`data_rows`]) read one channel: data that carry
//! another channel the order admits (a declared constant, `zeta3` from three
//! loops) are refused by name, never dropped.

use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet, HashMap},
    rc::Rc,
};

use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    domains::rational::Rational,
};
use thiserror::Error;

use crate::{
    brst::Brst,
    classes::{leg_classes, spinor_chirality},
    exact::{FieldArray, PrimeField, PrimeSequence},
    fields::{Chirality, FieldKind, Space},
    fingerprint::{Fingerprinter, ISign, OnMiss, Samples, Value},
    flavour::{FlavourStructures, Role, Structure, flavour_role},
    functional::{Density, Derivation, FieldImage, LocalFunctional, Occurrence, fresh, heads},
    params::{GaussianRational, ParameterSpace, ParametricMatrix, Polynomial, parametric_rows},
    readout::{Kind, RATIONAL, Readout},
    spec::{GaugeParameter, Model},
};

// ============================================================================================ errors

/// Errors of the matching and of the solve.
#[derive(Debug, Error)]
pub enum MatchingError {
    /// The data are not in the span of the basis (the classes whose own rows
    /// have no solution).
    #[error("{what}: the data are not in the span of the basis: {classes:?}")]
    NotInSpan {
        /// The step.
        what: String,
        /// The failing classes.
        classes: Vec<Vec<String>>,
    },
    /// A fit with a kernel: the rows do not separate the elements (refused by
    /// name, never solved by dropping directions).
    #[error(
        "{what}: the fit rows do not separate the basis elements (kernel of dimension {dimension}, free elements {free:?}) in the classes {classes:?}"
    )]
    Kernel {
        /// The step.
        what: String,
        /// The dimension of the kernel.
        dimension: usize,
        /// The free (non-pivot) elements.
        free: Vec<String>,
        /// The classes of the component.
        classes: Vec<Vec<String>>,
    },
    /// Data in classes that no basis element touches.
    #[error("{what}: data in classes without basis elements: {classes:?}")]
    Orphan {
        /// The step.
        what: String,
        /// The classes.
        classes: Vec<Vec<String>>,
    },
    /// Elements in none of the fitted classes (their coefficients are not fixed).
    #[error("{what}: elements in none of the fitted classes: {elements:?}")]
    Unfixed {
        /// The step.
        what: String,
        /// The elements.
        elements: Vec<String>,
    },
    /// The fit differs from the data on independent samples.
    #[error(
        "{what}: the fit differs from the data on independent samples in D = {dimensions:?} (an operator the fit rows do not see, or a wrong reconstruction): {classes:?}"
    )]
    Verification {
        /// The step.
        what: String,
        /// The dimensions where it differs.
        dimensions: Vec<usize>,
        /// The classes.
        classes: Vec<Vec<String>>,
    },
    /// The four-dimensional limit of the singular counterterm is not `b`-closed.
    #[error("the four-dimensional limit of the singular counterterm is not b-closed")]
    NotClosed,
    /// The four-dimensional limit is not spanned by the field and parameter directions.
    #[error("the four-dimensional limit is not spanned by the field and parameter directions")]
    NotSpanned,
    /// Class data in the units of another order.
    #[error("class data in the units of order {data} for a step of order {step}")]
    Units {
        /// The order of the data.
        data: u32,
        /// The order of the step.
        step: u32,
    },
    /// Not ported (orders `>= 2`, a readout the data do not define, ...).
    #[error("not ported: {0}")]
    NotPorted(String),
    /// A readout refused (non-local data, missing exact data).
    #[error("{what}: {source}: {classes:?}")]
    Readout {
        /// The step.
        what: String,
        /// The refusal.
        source: crate::readout::ReadoutError,
        /// The classes.
        classes: Vec<Vec<String>>,
    },
    /// An error of the layers below (fingerprints, parameters, functionals, BRST).
    #[error("{0}")]
    Layer(String),
    /// Fitted coefficients that are not polynomials on their supports (data
    /// off the loop grading): the outputs of the reconstruction, named by the
    /// step ([`MatchingError::naming_outputs`]).
    #[error(
        "{what}: the coefficients of {elements:?} are not polynomials on their supports (data off the loop grading) in the classes {classes:?}"
    )]
    Grading {
        /// The step.
        what: String,
        /// The outputs of the reconstruction (indices).
        outputs: Vec<usize>,
        /// The elements (or directions) of these outputs.
        elements: Vec<String>,
        /// The classes of these elements.
        classes: Vec<Vec<String>>,
    },
}

impl MatchingError {
    /// Names the outputs of a [`MatchingError::Grading`] of a reconstruction
    /// whose outputs are `outputs` (name and classes) in order; other errors
    /// are returned unchanged.
    pub fn naming_outputs(self, what: &str, outputs: &[(String, Vec<Vec<String>>)]) -> Self {
        match self {
            MatchingError::Grading {
                outputs: idx,
                elements,
                classes,
                ..
            } => {
                let mut names = Vec::new();
                let mut cls: Vec<Vec<String>> = classes;
                for (k, o) in idx.iter().enumerate() {
                    match outputs.get(*o) {
                        Some((name, c)) => {
                            names.push(name.clone());
                            for x in c {
                                if !cls.contains(x) {
                                    cls.push(x.clone());
                                }
                            }
                        }
                        None => names.push(
                            elements
                                .get(k)
                                .cloned()
                                .unwrap_or_else(|| format!("output {o}")),
                        ),
                    }
                }
                MatchingError::Grading {
                    what: what.to_owned(),
                    outputs: idx,
                    elements: names,
                    classes: cls,
                }
            }
            other => other,
        }
    }
}

macro_rules! layer {
    ($e:expr) => {
        $e.map_err(|e| MatchingError::Layer(e.to_string()))
    };
}

// ============================================================================================ linalg

/// Dense exact linear algebra over `GF(p)` (rows are equations, columns
/// unknowns); pivots are the first non-zero entries from the left, so every
/// result is deterministic.
pub mod linalg {
    use crate::exact::PrimeField;

    /// The reduced row-echelon form of `rows` (pivots searched in columns
    /// `0..ncols`, row operations applied across the full width of every row)
    /// and its pivot columns. Uses 64-bit Montgomery arithmetic with
    /// sparse-pivot forward elimination followed by sparse backward
    /// substitution (exact, canonical RREF identical to Gauss-Jordan).
    pub fn rref(
        f: &PrimeField,
        mut rows: Vec<Vec<u64>>,
        ncols: usize,
    ) -> (Vec<Vec<u64>>, Vec<usize>) {
        let m = rows.len();
        if m == 0 || ncols == 0 {
            rows.truncate(0);
            return (rows, Vec::new());
        }
        let width = rows[0].len();
        assert!(
            width >= ncols,
            "rref: row width {width} smaller than ncols {ncols}"
        );
        for (idx, row) in rows.iter().enumerate() {
            assert_eq!(
                row.len(),
                width,
                "rref: ragged row {idx} length {} != width {width}",
                row.len()
            );
        }
        // Convert all columns of every row to Montgomery form in place once.
        for row in &mut rows {
            for x in row.iter_mut() {
                if *x != 0 {
                    *x = f.to_mont(*x);
                }
            }
        }
        let one_mont = f.to_mont(1);
        let mut pivots = Vec::new();
        let mut r0 = 0usize;
        let mut nz: Vec<(usize, u64)> = Vec::with_capacity(width);
        // Forward elimination (strictly below `r0`).
        for col in 0..ncols {
            if r0 == m {
                break;
            }
            let Some(piv) = (r0..m).find(|&r| rows[r][col] != 0) else {
                continue;
            };
            rows.swap(r0, piv);
            let piv_val = rows[r0][col];
            if piv_val != one_mont {
                let inv = f.mont_inv(piv_val).expect("a non-zero pivot");
                rows[r0][col] = one_mont;
                for x in &mut rows[r0][col + 1..width] {
                    if *x != 0 {
                        *x = f.mont_mul(*x, inv);
                    }
                }
            }
            nz.clear();
            for (j, &v) in rows[r0][col + 1..width].iter().enumerate() {
                if v != 0 {
                    nz.push((col + 1 + j, v));
                }
            }
            let (_, below) = rows.split_at_mut(r0 + 1);
            for row in below {
                let c = row[col];
                if c != 0 {
                    row[col] = 0;
                    for &(j, y) in &nz {
                        row[j] = f.sub(row[j], f.mont_mul(c, y));
                    }
                }
            }
            pivots.push(col);
            r0 += 1;
        }
        rows.truncate(r0);
        // Sparse backward substitution (from bottom pivot row upward).
        for k in (0..r0).rev() {
            let pc = pivots[k];
            nz.clear();
            for (j, &v) in rows[k][pc + 1..width].iter().enumerate() {
                if v != 0 {
                    nz.push((pc + 1 + j, v));
                }
            }
            let (above, _) = rows.split_at_mut(k);
            for row in above {
                let c = row[pc];
                if c != 0 {
                    row[pc] = 0;
                    for &(j, y) in &nz {
                        row[j] = f.sub(row[j], f.mont_mul(c, y));
                    }
                }
            }
        }
        // Convert back from Montgomery form once.
        for row in &mut rows {
            for x in row.iter_mut() {
                if *x != 0 {
                    *x = f.from_mont(*x);
                }
            }
        }
        (rows, pivots)
    }

    /// Pre-factored linear system `A x = b` (`m x ncols` over `GF(p)`) for fast
    /// repeated unique solves with many right-hand sides `b`.
    ///
    /// Bound to the exact field modulus `p` and matrix dimensions `(nrows,
    /// ncols)` used at construction: calling [`Self::solve_unique`] with a
    /// different prime or RHS length panics before any arithmetic.
    /// When `A` has full column rank `n = ncols`, selects `n` linearly
    /// independent pivot rows `P`, stores a sparse Montgomery `P_lu A_P = L U`
    /// factorization of the `n x n` invertible submatrix `A_P`, and stores the
    /// remaining `m - n` rows of `A` in sparse Montgomery CSR form. When `A` is
    /// rank-deficient, retains `A` and delegates to [`solve`] so inconsistent
    /// systems still return `Err(None)` rather than losing inconsistency.
    #[derive(Clone, Debug)]
    pub struct FactoredFullRank {
        modulus: u64,
        nrows: usize,
        ncols: usize,
        inner: FactoredInner,
    }

    #[derive(Clone, Debug)]
    enum FactoredInner {
        Deficient {
            a: Vec<Vec<u64>>,
        },
        FullRank {
            /// Original row indices `pivot_rows[lu_perm[i]]` for `i in 0..ncols`.
            rhs_rows: Vec<usize>,
            /// Sparse strictly lower-triangular `L` (unit diagonal) in Montgomery form.
            l_rows: Vec<Vec<(usize, u64)>>,
            /// Sparse strictly upper-triangular `U` in Montgomery form.
            u_rows: Vec<Vec<(usize, u64)>>,
            /// Inverse diagonal `U[k, k]^{-1}` in Montgomery form.
            inv_diag: Vec<u64>,
            /// Remaining `m - ncols` rows `(orig_row_idx, [(col, mont_val)])`.
            check_rows: Vec<(usize, Vec<(usize, u64)>)>,
        },
    }

    impl FactoredFullRank {
        /// Factor `a` (`m x ncols`) over `f` once.
        pub fn new(f: &PrimeField, a: &[Vec<u64>], ncols: usize) -> Self {
            let modulus = f.p();
            let nrows = a.len();
            for (idx, row) in a.iter().enumerate() {
                assert_eq!(
                    row.len(),
                    ncols,
                    "FactoredFullRank::new: row {idx} length {} != ncols {ncols}",
                    row.len()
                );
            }
            if ncols == 0 {
                let check_rows = (0..nrows).map(|r| (r, Vec::new())).collect();
                return Self {
                    modulus,
                    nrows,
                    ncols: 0,
                    inner: FactoredInner::FullRank {
                        rhs_rows: Vec::new(),
                        l_rows: Vec::new(),
                        u_rows: Vec::new(),
                        inv_diag: Vec::new(),
                        check_rows,
                    },
                };
            }
            let m = nrows;
            // Step 1: Sparse-pivot Montgomery forward elimination on `a` to
            // determine rank, pivot columns, and `n` independent row indices.
            let mut work: Vec<Vec<u64>> = a
                .iter()
                .map(|row| {
                    row.iter()
                        .take(ncols)
                        .map(|&x| if x == 0 { 0 } else { f.to_mont(x) })
                        .collect()
                })
                .collect();
            let mut perm: Vec<usize> = (0..m).collect();
            let one_mont = f.to_mont(1);
            let mut pivots: Vec<usize> = Vec::with_capacity(ncols);
            let mut r0 = 0usize;
            let mut nz: Vec<(usize, u64)> = Vec::with_capacity(ncols);
            for col in 0..ncols {
                if r0 == m {
                    break;
                }
                let Some(piv) = (r0..m).find(|&r| work[r][col] != 0) else {
                    continue;
                };
                work.swap(r0, piv);
                perm.swap(r0, piv);
                let piv_val = work[r0][col];
                if piv_val != one_mont {
                    let inv = f.mont_inv(piv_val).expect("a non-zero pivot");
                    work[r0][col] = one_mont;
                    for x in &mut work[r0][col + 1..ncols] {
                        if *x != 0 {
                            *x = f.mont_mul(*x, inv);
                        }
                    }
                }
                nz.clear();
                for (j, &v) in work[r0][col + 1..ncols].iter().enumerate() {
                    if v != 0 {
                        nz.push((col + 1 + j, v));
                    }
                }
                let (_, below) = work.split_at_mut(r0 + 1);
                for row in below {
                    let c = row[col];
                    if c != 0 {
                        row[col] = 0;
                        for &(j, y) in &nz {
                            row[j] = f.sub(row[j], f.mont_mul(c, y));
                        }
                    }
                }
                pivots.push(col);
                r0 += 1;
            }
            if r0 < ncols {
                let retained: Vec<Vec<u64>> = a
                    .iter()
                    .map(|row| row.iter().take(ncols).copied().collect())
                    .collect();
                return Self {
                    modulus,
                    nrows,
                    ncols,
                    inner: FactoredInner::Deficient { a: retained },
                };
            }
            // Step 2: Factor the `ncols x ncols` invertible submatrix `A_P`
            // (rows `perm[..ncols]`) into sparse `P_lu A_P = L U` in Montgomery form.
            let pivot_rows = &perm[..ncols];
            let mut ap: Vec<Vec<u64>> = pivot_rows
                .iter()
                .map(|&orig_r| {
                    a[orig_r]
                        .iter()
                        .take(ncols)
                        .map(|&x| if x == 0 { 0 } else { f.to_mont(x) })
                        .collect()
                })
                .collect();
            let mut lu_perm: Vec<usize> = (0..ncols).collect();
            let mut l_rows: Vec<Vec<(usize, u64)>> = vec![Vec::new(); ncols];
            let mut u_rows: Vec<Vec<(usize, u64)>> = vec![Vec::new(); ncols];
            let mut inv_diag: Vec<u64> = vec![0; ncols];
            for k in 0..ncols {
                let piv = (k..ncols)
                    .find(|&r| ap[r][k] != 0)
                    .expect("A_P is invertible");
                ap.swap(k, piv);
                lu_perm.swap(k, piv);
                l_rows.swap(k, piv);
                let inv = f.mont_inv(ap[k][k]).expect("non-zero diagonal");
                inv_diag[k] = inv;
                let mut u_k = Vec::new();
                for (j, &v) in ap[k][k + 1..ncols].iter().enumerate() {
                    if v != 0 {
                        u_k.push((k + 1 + j, v));
                    }
                }
                let (_, below) = ap.split_at_mut(k + 1);
                for (offset, row) in below.iter_mut().enumerate() {
                    let c = row[k];
                    if c != 0 {
                        let factor = f.mont_mul(c, inv);
                        l_rows[k + 1 + offset].push((k, factor));
                        row[k] = 0;
                        for &(j, u_kj) in &u_k {
                            row[j] = f.sub(row[j], f.mont_mul(factor, u_kj));
                        }
                    }
                }
                u_rows[k] = u_k;
            }
            let rhs_rows: Vec<usize> = lu_perm.into_iter().map(|i| pivot_rows[i]).collect();
            // Step 3: Store remaining `m - ncols` rows in sparse Montgomery form.
            let check_rows: Vec<(usize, Vec<(usize, u64)>)> = perm[ncols..]
                .iter()
                .map(|&orig_r| {
                    let entries: Vec<(usize, u64)> = a[orig_r]
                        .iter()
                        .take(ncols)
                        .enumerate()
                        .filter_map(|(c, &v)| (v != 0).then(|| (c, f.to_mont(v))))
                        .collect();
                    (orig_r, entries)
                })
                .collect();
            Self {
                modulus,
                nrows,
                ncols,
                inner: FactoredInner::FullRank {
                    rhs_rows,
                    l_rows,
                    u_rows,
                    inv_diag,
                    check_rows,
                },
            }
        }

        /// Solve `A x = b` requiring a unique solution: `Ok(x)`, `Err(None)`
        /// when inconsistent, `Err(Some(free_columns))` when consistent and
        /// rank-deficient. Panics before any arithmetic if `f.p()` does not
        /// match the factored modulus or `b.len() != nrows`.
        pub fn solve_unique(
            &self,
            f: &PrimeField,
            b: &[u64],
        ) -> Result<Vec<u64>, Option<Vec<usize>>> {
            let p = f.p();
            assert_eq!(
                p, self.modulus,
                "FactoredFullRank::solve_unique modulus mismatch: factored over p={}, solved over p={p}",
                self.modulus
            );
            assert_eq!(
                b.len(),
                self.nrows,
                "FactoredFullRank::solve_unique RHS length mismatch: expected {}, got {}",
                self.nrows,
                b.len()
            );
            match &self.inner {
                FactoredInner::Deficient { a } => {
                    solve(f, a, &[b.to_vec()], self.ncols, true).map(|mut sols| sols.remove(0))
                }
                FactoredInner::FullRank {
                    rhs_rows,
                    l_rows,
                    u_rows,
                    inv_diag,
                    check_rows,
                } => {
                    let n = self.ncols;
                    let mut y = vec![0u64; n];
                    for (i, &orig_r) in rhs_rows.iter().enumerate() {
                        let v = b[orig_r];
                        let mut s = if v == 0 { 0 } else { f.to_mont(v) };
                        for &(k, factor) in &l_rows[i] {
                            let yk = y[k];
                            if yk != 0 {
                                s = f.sub(s, f.mont_mul(factor, yk));
                            }
                        }
                        y[i] = s;
                    }
                    let mut x = vec![0u64; n];
                    for k in (0..n).rev() {
                        let mut s = y[k];
                        for &(j, u_kj) in &u_rows[k] {
                            let xj = x[j];
                            if xj != 0 {
                                s = f.sub(s, f.mont_mul(u_kj, xj));
                            }
                        }
                        x[k] = if s == 0 { 0 } else { f.mont_mul(s, inv_diag[k]) };
                    }
                    // Verify all non-pivot rows: `sum_j A[orig_r, j] * x[j] == b[orig_r]`.
                    for (orig_r, entries) in check_rows {
                        let mut acc = 0u64;
                        for &(col, a_val) in entries {
                            let xc = x[col];
                            if xc != 0 {
                                acc = f.add(acc, f.mont_mul(a_val, xc));
                            }
                        }
                        let bv = b[*orig_r];
                        let target = if bv == 0 {
                            0
                        } else if bv < p {
                            f.to_mont(bv)
                        } else {
                            f.to_mont(bv % p)
                        };
                        if acc != target {
                            return Err(None);
                        }
                    }
                    for v in &mut x {
                        if *v != 0 {
                            *v = f.from_mont(*v);
                        }
                    }
                    Ok(x)
                }
            }
        }

        /// Whether the factored matrix has full column rank (`rank == ncols`).
        pub fn is_full_rank(&self) -> bool {
            matches!(self.inner, FactoredInner::FullRank { .. })
        }
    }

    /// The rank of a matrix given by rows.
    pub fn rank(f: &PrimeField, a: &[Vec<u64>]) -> usize {
        let ncols = a.first().map_or(0, Vec::len);
        rref(f, a.to_vec(), ncols).1.len()
    }

    /// The lexicographically first maximal set of independent columns.
    pub fn independent_columns(f: &PrimeField, a: &[Vec<u64>]) -> Vec<usize> {
        let ncols = a.first().map_or(0, Vec::len);
        rref(f, a.to_vec(), ncols).1
    }

    /// A basis of `{v : a v = 0}` (`ncols` columns), as rows: vector `j` has a
    /// `1` at the `j`-th free column and zeros at the other free columns.
    pub fn nullspace(f: &PrimeField, a: &[Vec<u64>], ncols: usize) -> Vec<Vec<u64>> {
        let (r, piv) = rref(f, a.to_vec(), ncols);
        let free: Vec<usize> = (0..ncols).filter(|c| !piv.contains(c)).collect();
        free.iter()
            .map(|&fc| {
                let mut v = vec![0; ncols];
                v[fc] = 1;
                for (row, &pc) in r.iter().zip(&piv) {
                    v[pc] = f.neg(row[fc]);
                }
                v
            })
            .collect()
    }

    /// The solution of `a x = b` (columns `b`): `Err(None)` when inconsistent,
    /// `Err(Some(free columns))` when `unique` and the kernel is not zero;
    /// otherwise the solution with the free unknowns zero (`x[k]` = solution
    /// for column `k` of `b`).
    pub fn solve(
        f: &PrimeField,
        a: &[Vec<u64>],
        b: &[Vec<u64>],
        ncols: usize,
        unique: bool,
    ) -> Result<Vec<Vec<u64>>, Option<Vec<usize>>> {
        let nb = b.len();
        for (idx, row) in a.iter().enumerate() {
            assert_eq!(
                row.len(),
                ncols,
                "solve: row {idx} length {} != ncols {ncols}",
                row.len()
            );
        }
        let rows: Vec<Vec<u64>> = a
            .iter()
            .enumerate()
            .map(|(r, row)| {
                let mut v = row.clone();
                v.extend(b.iter().map(|col| col[r]));
                v
            })
            .collect();
        let (red, piv) = rref(f, rows, ncols + nb);
        if piv.iter().any(|c| *c >= ncols) {
            return Err(None);
        }
        if unique && piv.len() != ncols {
            return Err(Some((0..ncols).filter(|c| !piv.contains(c)).collect()));
        }
        Ok((0..nb)
            .map(|k| {
                let mut x = vec![0; ncols];
                for (row, &pc) in red.iter().zip(&piv) {
                    x[pc] = row[ncols + k];
                }
                x
            })
            .collect())
    }

    /// True if `b` lies in the column space of `a` (`ncols` columns).
    pub fn column_space_contains(f: &PrimeField, a: &[Vec<u64>], b: &[u64], ncols: usize) -> bool {
        solve(f, a, &[b.to_vec()], ncols, false).is_ok()
    }

    /// `a x` (rows of `a`).
    pub fn mat_vec(f: &PrimeField, a: &[Vec<u64>], x: &[u64]) -> Vec<u64> {
        let xm: Vec<u64> = x
            .iter()
            .map(|&v| if v == 0 { 0 } else { f.to_mont(v) })
            .collect();
        let p = f.p();
        a.iter()
            .map(|row| {
                let mut acc = 0u64;
                for (&u, &v) in row.iter().zip(&xm) {
                    if u != 0 && v != 0 {
                        let u = if u < p { u } else { u % p };
                        acc = f.add(acc, f.mont_mul(u, v));
                    }
                }
                acc
            })
            .collect()
    }

    /// The columns `cols` of `a`.
    pub fn columns(a: &[Vec<u64>], cols: &[usize]) -> Vec<Vec<u64>> {
        a.iter()
            .map(|r| cols.iter().map(|c| r[*c]).collect())
            .collect()
    }

    /// The transpose (`ncols` columns).
    pub fn transpose(a: &[Vec<u64>], ncols: usize) -> Vec<Vec<u64>> {
        (0..ncols)
            .map(|c| a.iter().map(|r| r[c]).collect())
            .collect()
    }
}

// ============================================================================================ units

/// The image of `(sign i)^n` with the embedding `i_value`.
fn i_power(f: &PrimeField, i_value: u64, minus: bool, n: u32) -> u64 {
    let base = if minus { f.neg(i_value) } else { i_value };
    f.pow(base, u64::from(n))
}

/// The image of `i^(order - 1)`: a readout `R` of class data of order `l` (an
/// amplitude in `(i/(16 pi^2))^l`) is the vertex function `i^(l-1) R` in
/// `(1/(16 pi^2))^l`. `1` at order 1.
pub fn vertex_phase(f: &PrimeField, i_value: u64, order: u32) -> u64 {
    i_power(f, i_value, false, order.saturating_sub(1))
}

/// The image of `(-i)^(order - 1)`, the inverse of [`vertex_phase`].
pub fn amplitude_phase(f: &PrimeField, i_value: u64, order: u32) -> u64 {
    i_power(f, i_value, true, order.saturating_sub(1))
}

/// The prime of the verification of a fit: the first prime of
/// [`PrimeSequence::standard`] after the `max_primes` primes a reconstruction
/// may use.
pub fn verification_field(max_primes: usize) -> PrimeField {
    PrimeSequence::standard()
        .nth(max_primes)
        .expect("an infinite sequence")
}

// ============================================================================================ elements

/// A basis element as the matching uses it.
#[derive(Clone, Debug)]
pub struct Element {
    /// The name (the oracle's, when the basis is the oracle's).
    pub name: String,
    /// The local functional.
    pub functional: LocalFunctional,
    /// The classes it lives in.
    pub classes: Vec<Vec<String>>,
    /// The number of derivatives (`None`: parts of several degrees).
    pub degree: Option<usize>,
    /// An evanescent (hatted) element.
    pub evanescent: bool,
    /// The flavour structure (`None` without flavour).
    pub flavour: Option<Structure>,
}

impl Element {
    /// From a basis element of [`crate::bases`].
    pub fn from_basis(e: &crate::bases::BasisElement, evanescent: bool) -> Self {
        Element {
            name: e.name.clone(),
            functional: e.functional.clone(),
            classes: e.classes.clone(),
            degree: (e.degree != usize::MAX).then_some(e.degree),
            evanescent,
            flavour: e.flavour.clone(),
        }
    }
}

/// An ordered list of elements with lookup by name.
#[derive(Clone, Debug, Default)]
pub struct Basis {
    /// The elements.
    pub elements: Vec<Element>,
}

impl Basis {
    /// A basis of the given elements; refuses repeated names.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] for a repeated name.
    pub fn new(elements: Vec<Element>) -> Result<Self, MatchingError> {
        let mut seen = BTreeSet::new();
        for e in &elements {
            if !seen.insert(e.name.clone()) {
                return Err(MatchingError::Layer(format!(
                    "repeated basis name {}",
                    e.name
                )));
            }
        }
        Ok(Basis { elements })
    }

    /// From a four-dimensional basis of [`crate::bases`].
    pub fn from_operator_basis(b: &crate::bases::OperatorBasis) -> Self {
        Basis {
            elements: b
                .elements
                .iter()
                .map(|e| Element::from_basis(e, false))
                .collect(),
        }
    }

    /// From a singular basis of [`crate::bases`]: continued, then evanescent.
    pub fn from_singular_basis(b: &crate::bases::SingularBasis) -> Self {
        Basis {
            elements: b
                .continued
                .iter()
                .map(|e| Element::from_basis(e, false))
                .chain(b.evanescent.iter().map(|e| Element::from_basis(e, true)))
                .collect(),
        }
    }

    /// Number of elements.
    pub fn len(&self) -> usize {
        self.elements.len()
    }

    /// True if empty.
    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// The names.
    pub fn names(&self) -> Vec<String> {
        self.elements.iter().map(|e| e.name.clone()).collect()
    }

    /// The functionals.
    pub fn functionals(&self) -> Vec<LocalFunctional> {
        self.elements.iter().map(|e| e.functional.clone()).collect()
    }

    /// The index of a name.
    pub fn index(&self, name: &str) -> Option<usize> {
        self.elements.iter().position(|e| e.name == name)
    }
}

// ============================================================================================ class data

/// Summed loop data of the classes (module documentation): amplitudes in the
/// units `(i/(16 pi^2))^order` of [`ClassData::order`].
pub trait ClassData {
    /// The order of the units the provider serves (`None`: undeclared).
    fn order(&self) -> Option<u32>;

    /// The data of `readout` on the samples of one class as polynomials in the
    /// free parameters of `space` (one column).
    ///
    /// # Errors
    ///
    /// A readout the provider does not define; the layers below.
    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError>;

    /// The values of `readout` on `samples` at the parameter point of `fp`.
    ///
    /// # Errors
    ///
    /// As [`ClassData::parametric`].
    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError>;

    /// The bound `(h, t)` of the terms of the data on `classes` and where it comes from: derived
    /// from the data's own functionals, or declared by the provider of numbers (who and from what).
    /// `None` (the default): no bound; every order-`l` fit refuses such data unless its caller
    /// declares one ([`crate::orders::resolve_bound`]).
    ///
    /// # Errors
    ///
    /// From the functionals.
    fn term_bound(
        &self,
        classes: &[Vec<String>],
    ) -> Result<Option<crate::orders::DataBound>, MatchingError> {
        let _ = classes;
        Ok(None)
    }

    /// True if the run that produced these data also produced their key text (a
    /// forest run: [`crate::forest_keys::RecordSource`]). Such data must be
    /// delivered WITH it ([`crate::orders::KeyTextData`], bound
    /// [`crate::orders::DataBound::KeyText`]); [`crate::orders::resolve_bound`]
    /// refuses them by name otherwise (the object is counted as delivered). No
    /// default (m2): every source states it; a wrapper forwards the answer of
    /// the data it wraps.
    fn has_key_text(&self) -> bool;

    /// The one form of the data ([`crate::direct`]): which readout a fit key is read by
    /// ([`crate::readout::Readout::of_key`]). Default: tagged; a wrapper forwards the form of the data it wraps.
    ///
    /// # Errors
    ///
    /// Data of mixed forms, by name.
    fn form(&self) -> Result<crate::direct::DataForm, MatchingError> {
        Ok(crate::direct::DataForm::Tagged)
    }
}

/// Class data generated by local functionals (vertex functions), served as a
/// back-end serves loop data (amplitudes in the units of `order`, i.e.
/// `(-i)^(order-1)` times the vertex functions; at order 1 the vertex
/// functions themselves).
///
/// `counterterms[j] = C_j` (`deltaS^(l) = (1/(16 pi^2))^l sum_j C_j eps^-j`)
/// gives the poles `pole(j)`: `-V_{C_j}` at ghost number 0 and
/// `-V_{b_d C_j} - V_{S_j}` at ghost number `>= 1` (`b_d C_j` computed unless given in
/// `variations`; `quadratic[j] = S_j`). `breaking = X_l` gives the breaking data
/// `V_X` ([`crate::readout::BREAKING`]). The data are rational: every
/// transcendental channel is zero. Other readouts are refused.
pub struct FunctionalData<'b, 'm> {
    brst: &'b Brst<'m>,
    order: u32,
    counterterms: BTreeMap<u32, LocalFunctional>,
    breaking: Option<LocalFunctional>,
    variations: RefCell<BTreeMap<u32, LocalFunctional>>,
    quadratic: BTreeMap<u32, LocalFunctional>,
}

impl<'b, 'm> FunctionalData<'b, 'm> {
    /// Data of order `order` from the counterterms by pole order, the
    /// breaking, given variations `b_d C_j` and quadratic pieces `S_j`.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] for a pole order outside `1..=order` or order 0.
    pub fn new(
        brst: &'b Brst<'m>,
        order: u32,
        counterterms: BTreeMap<u32, LocalFunctional>,
        breaking: Option<LocalFunctional>,
        variations: BTreeMap<u32, LocalFunctional>,
        quadratic: BTreeMap<u32, LocalFunctional>,
    ) -> Result<Self, MatchingError> {
        if order < 1 {
            return Err(MatchingError::Layer("order >= 1".into()));
        }
        let poles: Vec<u32> = counterterms
            .keys()
            .chain(variations.keys())
            .chain(quadratic.keys())
            .copied()
            .collect();
        if poles.iter().any(|j| *j < 1 || *j > order) {
            return Err(MatchingError::Layer(format!(
                "pole orders of order {order} are 1..{order}, not {poles:?}"
            )));
        }
        Ok(FunctionalData {
            brst,
            order,
            counterterms,
            breaking,
            variations: RefCell::new(variations),
            quadratic,
        })
    }

    /// Order-1 data: `C` (simple pole) and `X_1`.
    ///
    /// # Errors
    ///
    /// As [`FunctionalData::new`].
    pub fn one_loop(
        brst: &'b Brst<'m>,
        counterterm: Option<LocalFunctional>,
        breaking: Option<LocalFunctional>,
    ) -> Result<Self, MatchingError> {
        Self::new(
            brst,
            1,
            counterterm.map(|c| (1, c)).into_iter().collect(),
            breaking,
            BTreeMap::new(),
            BTreeMap::new(),
        )
    }

    /// `b_d C_j` (given or computed; `None` without `C_j`).
    ///
    /// # Errors
    ///
    /// From the BRST operator.
    pub fn variation_of(&self, j: u32) -> Result<Option<LocalFunctional>, MatchingError> {
        if let Some(v) = self.variations.borrow().get(&j) {
            return Ok(Some(v.clone()));
        }
        let Some(c) = self.counterterms.get(&j) else {
            return Ok(None);
        };
        let model = self.brst.model();
        let bd = layer!(self.brst.b_d())?;
        let v = layer!(LocalFunctional::integrate(layer!(
            bd.apply(model.fields(), c.density())
        )?))?;
        self.variations.borrow_mut().insert(j, v.clone());
        Ok(Some(v))
    }

    /// `(functional, sign)` of a readout on a class (`None`: zero data).
    fn functional(
        &self,
        readout: &Readout,
        class: &[String],
    ) -> Result<Option<(LocalFunctional, i64)>, MatchingError> {
        let model = self.brst.model();
        let mut g = 0;
        for n in class {
            g += layer!(model.fields().field(n))?.ghost_number;
        }
        if readout.monomial != RATIONAL {
            return Ok(None);
        }
        match readout.kind {
            Kind::Pole(j) => {
                let j = u32::try_from(j).map_err(|_| MatchingError::Layer("pole order".into()))?;
                if g == 0 {
                    return Ok(self.counterterms.get(&j).map(|c| (c.clone(), -1)));
                }
                let parts: Vec<LocalFunctional> = self
                    .variation_of(j)?
                    .into_iter()
                    .chain(self.quadratic.get(&j).cloned())
                    .collect();
                match parts.len() {
                    0 => Ok(None),
                    1 => Ok(Some((parts[0].clone(), -1))),
                    _ => {
                        let d = parts[0].density() + parts[1].density();
                        Ok(Some((layer!(LocalFunctional::integrate(d))?, -1)))
                    }
                }
            }
            Kind::Finite => Ok(self.breaking.clone().map(|x| (x, 1))),
            _ => Err(MatchingError::NotPorted(format!(
                "the functional data define the readouts pole(j) and finite() only, not {readout}"
            ))),
        }
    }

    fn factor(&self, f: &PrimeField, i_value: u64, sign: i64) -> u64 {
        let s = if sign < 0 { f.neg(1) } else { 1 };
        f.mul(s, amplitude_phase(f, i_value, self.order))
    }
}

impl ClassData for FunctionalData<'_, '_> {
    /// Data of the port's own functionals: no key text of a forest run (m2: stated).
    fn has_key_text(&self) -> bool {
        false
    }

    fn order(&self) -> Option<u32> {
        Some(self.order)
    }

    fn term_bound(
        &self,
        classes: &[Vec<String>],
    ) -> Result<Option<crate::orders::DataBound>, MatchingError> {
        let mut all: Vec<LocalFunctional> = self.counterterms.values().cloned().collect();
        for j in self.counterterms.keys().copied().collect::<Vec<_>>() {
            all.extend(self.variation_of(j)?);
        }
        all.extend(self.variations.borrow().values().cloned());
        all.extend(self.quadratic.values().cloned());
        all.extend(self.breaking.iter().cloned());
        crate::orders::TermBound::on_classes(&all, classes)
            .map(|b| Some(crate::orders::DataBound::Derived(b)))
            .map_err(|e| MatchingError::Layer(e.to_string()))
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        let f = fp.field();
        match self.functional(readout, class)? {
            None => Ok(ParametricMatrix::new(
                f.clone(),
                (samples.n(), 1),
                BTreeMap::new(),
            )),
            Some((func, sign)) => {
                let m = layer!(parametric_rows(
                    fp,
                    space,
                    &[func],
                    std::slice::from_ref(samples)
                ))?;
                Ok(m.scale(self.factor(f, fp.representation().i(), sign)))
            }
        }
    }

    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        let f = fp.field();
        match self.functional(readout, class)? {
            None => Ok(vec![0; samples.n()]),
            Some((func, sign)) => {
                let k = self.factor(f, fp.representation().i(), sign);
                Ok(layer!(fp.functional(&func, samples))?
                    .into_iter()
                    .map(|x| f.mul(x, k))
                    .collect())
            }
        }
    }
}

fn check_units(ctx: &OrderContext, data: &dyn ClassData) -> Result<(), MatchingError> {
    match data.order() {
        Some(o) if o != ctx.order => Err(MatchingError::Units {
            data: o,
            step: ctx.order,
        }),
        _ => Ok(()),
    }
}

// ============================================================================================ context

/// Sample blocks `(class, samples)`.
pub type Blocks = Vec<(Vec<String>, Samples)>;

/// Everything an order step shares: the model, `BRST`, the parameter space
/// (Feynman gauge by default: the gauge-fixing parameter set to 1, as in the
/// diagrams), the bases and fingerprinters per prime (deterministic:
/// `seed`).
pub struct OrderContext<'m> {
    /// The model.
    pub model: &'m Model,
    /// The order.
    pub order: u32,
    /// The BRST operator.
    pub brst: Brst<'m>,
    /// The free parameters.
    pub space: ParameterSpace<'m>,
    /// The seed of every fingerprinter and reconstruction.
    pub seed: u64,
    /// The primes of the reconstructions, their verifications and the analysis points: the standard sequence
    /// ([`PrimeSequence::standard`]) from its `prime_offset`-th prime on ([`OrderContext::prime`]); 0 (the default) is
    /// the sequence every earlier output was computed with (the independent repeat). 0 is the only admitted offset
    /// ([`crate::certificate::ADMITTED_PRIME_OFFSETS`]); [`OrderContext::prime`] and the reconstruction
    /// ([`crate::params::reconstruct`]) refuse any other before they build a window.
    pub prime_offset: usize,
    /// The margin of the row layouts.
    pub margin: usize,
    /// Which rule decides an identity held as text at this order (default:
    /// the interim rule, [`crate::dirac_basis::DecisionRule`]); written into
    /// the run record with the decisions.
    pub decision_rule: crate::dirac_basis::DecisionRule,
    fixed: Vec<(String, Rational)>,
    q: Basis,
    n: Option<Basis>,
    singular: Option<Basis>,
    fps: RefCell<HashMap<(u64, usize, bool), Rc<Fingerprinter<'m>>>>,
    /// the verification points of a symbolic model: one fingerprinter per (prime, dimension, sample) with its own
    /// seed, hence its own `N_g` and parameter values
    verification_fps: RefCell<HashMap<(u64, usize, usize), Rc<Fingerprinter<'m>>>>,
    images: RefCell<HashMap<(String, String), LocalFunctional>>,
    directions: RefCell<Option<Rc<Vec<Direction>>>>,
    /// the symbolic preparation of class pieces, shared by every fingerprinter of the context
    symbolic: crate::fingerprint::SymbolicCache,
    /// the flavoured all-order bases of a symbolic model, per ghost number AND forms built (built once per context)
    all_order: RefCell<HashMap<(i32, crate::bases::BasisForms), crate::bases::AllOrderBasis>>,
    /// The ghost-number-one classes (fields sorted) the restoring solve's rows and its verification LEAVE OUT under a
    /// restricted stage scope (the classes it drops), with the scope's label
    /// ([`OrderContext::scope_ghost_one_rows`]); `None` (the default): every leg class, today's behaviour
    ghost_one_rows: Option<(String, BTreeSet<Vec<String>>)>,
}

impl<'m> OrderContext<'m> {
    /// The context of order `order >= 1` on given bases: `q` (ghost number 0,
    /// four-dimensional), `n` (ghost number 1) and the singular basis
    /// (continued `q` in the same order, then the evanescent operators). The
    /// fits of order `>= 2` are [`crate::orders`] (all-order basis).
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] for order 0; [`MatchingError::NotPorted`] for a
    /// complex scalar parameter ([`crate::laurent_data::unported_parameters`]);
    /// the layers below.
    pub fn new(
        model: &'m Model,
        order: u32,
        q: Basis,
        n: Option<Basis>,
        singular: Option<Basis>,
    ) -> Result<Self, MatchingError> {
        if order < 1 {
            return Err(MatchingError::Layer("the order of a step is l >= 1".into()));
        }
        // a complex scalar parameter is refused by name before the grading is derived
        crate::laurent_data::unported_parameters(model)?;
        let brst = Brst::new(model);
        let fixed: Vec<(String, Rational)> = match &model.spec().gauge_fixing {
            GaugeParameter::Parameter(name) => vec![(name.clone(), Rational::from(1))],
            _ => Vec::new(),
        };
        let fixed_ref: Vec<(&str, Rational)> =
            fixed.iter().map(|(n, v)| (n.as_str(), v.clone())).collect();
        let mut space = layer!(ParameterSpace::new(
            model,
            layer!(brst.action())?,
            &fixed_ref
        ))?;
        if model.is_symbolic() {
            // the exponent of the symbolic multiplicity is bounded by the order of the step
            space = space.with_loop_order(order);
        }
        if let Some(s) = &singular {
            let cont: Vec<&String> = s
                .elements
                .iter()
                .filter(|e| !e.evanescent)
                .map(|e| &e.name)
                .collect();
            let qn: Vec<&String> = q.elements.iter().map(|e| &e.name).collect();
            if cont != qn {
                return Err(MatchingError::Layer(
                    "the continued elements of the singular basis must be Q in its order".into(),
                ));
            }
            if s.elements.iter().take(q.len()).any(|e| e.evanescent) {
                return Err(MatchingError::Layer(
                    "the singular basis lists the continued elements first".into(),
                ));
            }
        }
        Ok(OrderContext {
            model,
            order,
            brst,
            space,
            seed: 0,
            prime_offset: 0,
            margin: crate::bases::MARGIN,
            decision_rule: crate::dirac_basis::DecisionRule::interim(),
            fixed,
            q,
            n,
            singular,
            fps: RefCell::new(HashMap::new()),
            verification_fps: RefCell::new(HashMap::new()),
            images: RefCell::new(HashMap::new()),
            directions: RefCell::new(None),
            symbolic: crate::fingerprint::SymbolicCache::default(),
            all_order: RefCell::new(HashMap::new()),
            ghost_one_rows: None,
        })
    }

    /// Removes the classes `dropped` (any leg order) from the ghost-number-one leg classes of this context
    /// ([`OrderContext::classes`] and [`OrderContext::structure_counts`] at ghost number 1: the rows of the restoring
    /// solve, numeric and graded, and its verification), under the stage scope `label`. Set once, by the direct step
    /// under a restricted scope; never under `full`.
    ///
    /// # Errors
    ///
    /// A second restriction of the same context.
    pub fn scope_ghost_one_rows(&mut self, label: &str, dropped: &BTreeSet<Vec<String>>) -> Result<(), MatchingError> {
        if self.ghost_one_rows.is_some() {
            return Err(MatchingError::Layer(format!(
                "the ghost-one rows of this context are already scoped; a second scope ({label}) is refused"
            )));
        }
        let sorted = dropped
            .iter()
            .map(|c| {
                let mut c = c.clone();
                c.sort();
                c
            })
            .collect();
        self.ghost_one_rows = Some((label.to_owned(), sorted));
        Ok(())
    }

    /// The stage scope the ghost-one rows are restricted to ([`OrderContext::scope_ghost_one_rows`]), `None`: all.
    #[must_use]
    pub fn ghost_one_row_scope(&self) -> Option<&str> {
        self.ghost_one_rows.as_ref().map(|(l, _)| l.as_str())
    }

    /// Whether a leg class of ghost number `ghost_number` is a row of this context.
    fn row_in_scope(&self, ghost_number: i32, fields: &[String]) -> bool {
        match (&self.ghost_one_rows, ghost_number) {
            (Some((_, dropped)), 1) => {
                let mut c = fields.to_vec();
                c.sort();
                !dropped.contains(&c)
            }
            _ => true,
        }
    }

    /// The all-order basis of ghost number `ghost` of a model with a symbolic
    /// multiplicity with the forms `forms`, built by `build` once per context
    /// (the flavoured basis is costly; [`crate::orders::all_order_forms`]). A
    /// basis with the hatted form left out is never handed to a request for all
    /// forms.
    ///
    /// # Errors
    ///
    /// The errors of `build`.
    pub fn all_order_cached<E>(
        &self,
        ghost: i32,
        forms: crate::bases::BasisForms,
        build: impl FnOnce() -> Result<crate::bases::AllOrderBasis, E>,
    ) -> Result<crate::bases::AllOrderBasis, E> {
        if let Some(b) = self.all_order.borrow().get(&(ghost, forms)) {
            return Ok(b.clone());
        }
        let b = build()?;
        self.all_order.borrow_mut().insert((ghost, forms), b.clone());
        Ok(b)
    }

    /// The two prime fields of the zero decisions of this context's step:
    /// [`crate::orders::step_zero_fields`] of the model (the standard pair of a
    /// numeric model; after the reconstructions' window for a symbolic one,
    /// whose reconstructions [`Self::reconstruct_with`] keeps inside the
    /// window).
    pub fn zero_fields(&self) -> crate::exact::ZeroFields {
        crate::orders::step_zero_fields(self.model)
    }

    /// The support of the coefficient of a basis element ([`Self::support`]);
    /// for a model with a symbolic multiplicity the exponent `k` of `N_g` is
    /// further bounded by `l - #traces` of the element's DENSITY (its flavour
    /// factors recomputed, [`density_traces`]; never its `flavour` label) (a
    /// closed generation cycle and a trace each cost a loop). A density without
    /// a trace keeps `0..=l`.
    ///
    /// # Errors
    ///
    /// From the parametric layer and the flavour split of the density.
    pub fn element_support(&self, element: &Element) -> Result<Vec<Vec<i64>>, MatchingError> {
        let support = self.support(&element.functional)?;
        let Some((m, _)) = self.space.multiplicity_axis() else {
            return Ok(support);
        };
        let traces = density_traces(self.model, &element.functional)
            .map_err(|e| MatchingError::Layer(format!("{}: {e}", element.name)))?;
        let bound = i64::from(self.order) - traces as i64;
        Ok(support.into_iter().filter(|e| e[m] <= bound).collect())
    }

    /// The `k`-th prime of the context: the `(prime_offset + k)`-th of [`PrimeSequence::standard`] (at offset 0 the
    /// 0-th is [`PrimeField::standard`], the 1st [`PrimeField::second`], as every earlier output used them).
    ///
    /// # Errors
    ///
    /// `UnsupportedPrimeOffset`: the context's offset outside [`crate::certificate::ADMITTED_PRIME_OFFSETS`], or an
    /// index that overflows; refused before the sequence is read.
    pub fn prime(&self, k: usize) -> Result<PrimeField, MatchingError> {
        let offset =
            crate::certificate::admit_prime_offset(self.prime_offset, "the context's prime offset")
                .map_err(MatchingError::Layer)?;
        let index = offset.checked_add(k).ok_or_else(|| {
            MatchingError::Layer(format!(
                "UnsupportedPrimeOffset: the context's prime {offset} + {k} overflows (refused)"
            ))
        })?;
        Ok(PrimeSequence::standard()
            .nth(index)
            .expect("an infinite sequence"))
    }

    /// The ghost-number-0 four-dimensional basis.
    pub fn q(&self) -> &Basis {
        &self.q
    }

    /// The ghost-number-1 basis.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] if the context has none.
    pub fn n(&self) -> Result<&Basis, MatchingError> {
        self.n
            .as_ref()
            .ok_or_else(|| MatchingError::Layer("the context has no basis N".into()))
    }

    /// The singular basis.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] if the context has none.
    pub fn singular(&self) -> Result<&Basis, MatchingError> {
        self.singular
            .as_ref()
            .ok_or_else(|| MatchingError::Layer("the context has no singular basis".into()))
    }

    /// The fingerprinter of a prime, dimension and embedding of `i` (cached),
    /// with the context's seed and fixed parameters.
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn fingerprinter(
        &self,
        field: &PrimeField,
        dimension: usize,
        sign: ISign,
    ) -> Result<Rc<Fingerprinter<'m>>, MatchingError> {
        let key = (field.p(), dimension, sign == ISign::Minus);
        if let Some(fp) = self.fps.borrow().get(&key) {
            return Ok(fp.clone());
        }
        // the symbolic preparation is shared by every fingerprinter of the context (fields, embeddings,
        // dimensions); each compiles the numbers of its own field
        let mut fp = layer!(Fingerprinter::new(self.model, field.clone(), dimension))?
            .with_symbolic_cache(self.symbolic.clone());
        if self.seed != 0 {
            fp = layer!(fp.with_seed(self.seed))?;
        }
        if !self.fixed.is_empty() {
            fp = layer!(
                fp.with_values(
                    self.fixed
                        .iter()
                        .map(|(n, v)| (n.as_str(), Value::Scalar(v.clone())))
                )
            )?;
        }
        if sign == ISign::Minus {
            fp = layer!(fp.with_i_sign(ISign::Minus))?;
        }
        let fp = Rc::new(fp);
        self.fps.borrow_mut().insert(key, fp.clone());
        Ok(fp)
    }

    /// The verification points of a model with a symbolic multiplicity in `field` and `dimension`: `samples`
    /// fingerprinters (at least two), each with its own seed (a fresh `N_g` and fresh parameter values; the
    /// sample index and the dimension enter the seed), so that no verification sample shares the multiplicity
    /// of another (a coefficient `(N_g - n) p0 p1` vanishes at one value `n`, never at all). Refuses by name
    /// two points with the same `N_g`.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Layer`] for a model without a symbolic multiplicity or a repeated `N_g`; the
    /// fingerprint engine.
    pub fn verification_points(
        &self,
        field: &PrimeField,
        dimension: usize,
        samples: usize,
    ) -> Result<Vec<Rc<Fingerprinter<'m>>>, MatchingError> {
        let Some(name) = self.model.multiplicity().symbol() else {
            return Err(MatchingError::Layer(
                "verification points: the model has no symbolic multiplicity".into(),
            ));
        };
        let base = self.fingerprinter(field, dimension, ISign::Plus)?;
        let mut out: Vec<Rc<Fingerprinter<'m>>> = Vec::new();
        let mut values: Vec<u64> = Vec::new();
        for s in 0..samples.max(2) {
            let key = (field.p(), dimension, s);
            let hit = self.verification_fps.borrow().get(&key).cloned();
            let fp = match hit {
                Some(fp) => fp,
                None => {
                    let seed = self
                        .seed
                        .wrapping_add(VERIFICATION_SEED)
                        .wrapping_add(((dimension as u64) << 32) | s as u64);
                    let fp = Rc::new(layer!(base.with_seed(seed))?);
                    self.verification_fps.borrow_mut().insert(key, fp.clone());
                    fp
                }
            };
            let v = layer!(fp.scalar_value(name))?;
            if values.contains(&v) {
                return Err(MatchingError::Layer(format!(
                    "verification points: two samples with {name} = {v} (D = {dimension}, prime {})",
                    field.p()
                )));
            }
            values.push(v);
            out.push(fp);
        }
        Ok(out)
    }

    /// Samples per class at `salt`; `physical`: every fermion leg projected on
    /// its physical chirality ([`physical_samples`]).
    ///
    /// # Errors
    ///
    /// From the fingerprint engine.
    pub fn blocks(
        &self,
        fp: &Fingerprinter,
        counts: &[(Vec<String>, usize)],
        salt: u64,
        physical: bool,
    ) -> Result<Blocks, MatchingError> {
        counts
            .iter()
            .map(|(c, n)| {
                let s = layer!(fp.samples(c, *n, salt))?;
                let s = if physical {
                    physical_samples(fp, &s)?
                } else {
                    s
                };
                Ok((c.clone(), s))
            })
            .collect()
    }

    /// Parametric fingerprint rows of `functionals` (columns) on `blocks`.
    ///
    /// # Errors
    ///
    /// From the parametric layer.
    pub fn rows(
        &self,
        fp: &Fingerprinter,
        functionals: &[LocalFunctional],
        blocks: &Blocks,
    ) -> Result<ParametricMatrix, MatchingError> {
        let samples: Vec<Samples> = blocks.iter().map(|(_, s)| s.clone()).collect();
        Ok(
            layer!(parametric_rows(fp, &self.space, functionals, &samples))?
                .padded(self.space.len()),
        )
    }

    /// The leg classes of a ghost number (canonical order, physical legs).
    ///
    /// # Errors
    ///
    /// From the classes.
    pub fn classes(&self, ghost_number: i32) -> Result<Vec<Vec<String>>, MatchingError> {
        Ok(
            layer!(leg_classes(self.model, ghost_number, None, true, None))?
                .into_iter()
                .map(|c| c.fields)
                .filter(|f| self.row_in_scope(ghost_number, f))
                .collect(),
        )
    }

    /// `(class, structures x flavour structures + margin)` for every leg class
    /// of a ghost number: enough rows for any functional of the class.
    ///
    /// # Errors
    ///
    /// From the classes and the flavour structures.
    pub fn structure_counts(
        &self,
        ghost_number: i32,
    ) -> Result<Vec<(Vec<String>, usize)>, MatchingError> {
        let flavour = layer!(FlavourStructures::new(self.model, self.order))?;
        layer!(leg_classes(self.model, ghost_number, None, true, None))?
            .into_iter()
            .filter(|c| self.row_in_scope(ghost_number, &c.fields))
            .map(|c| {
                let grade = crate::classes::Q::int(2 - c.fields.len() as i128);
                let m = layer!(flavour.count(&c.fields, grade))?;
                Ok((
                    c.fields.clone(),
                    (c.n_structures() * m) as usize + self.margin,
                ))
            })
            .collect()
    }

    /// True if the model has a complex or matrix-valued parameter.
    pub fn complex_parameters(&self) -> bool {
        self.model.spec().parameters.iter().any(|p| !p.real)
    }

    /// The support of the coefficient of `element` in an order-`l` functional
    /// (grade `2 l`, excess 0).
    ///
    /// # Errors
    ///
    /// From the parametric layer.
    pub fn support(&self, element: &LocalFunctional) -> Result<Vec<Vec<i64>>, MatchingError> {
        if self.space.is_empty() {
            return Ok(vec![Vec::new()]);
        }
        let (grade, excess) = layer!(self.space.grade(element))?;
        let target = Rational::from(2 * i64::from(self.order)) - grade;
        layer!(self.space.support(&target, &excess))
    }

    /// `b` (`kind = "b"`) or `b_d` (`"b_d"`) of a functional, cached by `name`.
    ///
    /// # Errors
    ///
    /// From the BRST operator.
    pub fn image(
        &self,
        kind: &str,
        name: &str,
        f: &LocalFunctional,
    ) -> Result<LocalFunctional, MatchingError> {
        let key = (kind.to_owned(), name.to_owned());
        if let Some(v) = self.images.borrow().get(&key) {
            return Ok(v.clone());
        }
        let d = match kind {
            "b" => layer!(self.brst.b())?,
            _ => layer!(self.brst.b_d())?.clone(),
        };
        let v = layer!(LocalFunctional::integrate(layer!(
            d.apply(self.model.fields(), f.density())
        )?))?;
        self.images.borrow_mut().insert(key, v.clone());
        Ok(v)
    }

    /// `b Q_alpha` of every element of a basis (cached by name).
    ///
    /// # Errors
    ///
    /// From the BRST operator.
    pub fn b_images(&self, basis: &Basis) -> Result<Vec<LocalFunctional>, MatchingError> {
        basis
            .elements
            .iter()
            .map(|e| self.image("b", &e.name, &e.functional))
            .collect()
    }

    /// The derived field and parameter directions ([`field_directions`],
    /// [`parameter_directions`]), built once.
    ///
    /// # Errors
    ///
    /// From the layers below.
    pub fn directions(&self) -> Result<Rc<Vec<Direction>>, MatchingError> {
        if let Some(d) = self.directions.borrow().as_ref() {
            return Ok(d.clone());
        }
        let action = layer!(self.brst.action())?;
        let mut d = field_directions(self, action)?;
        d.extend(parameter_directions(self, action)?);
        let d = Rc::new(d);
        *self.directions.borrow_mut() = Some(d.clone());
        Ok(d)
    }

    /// Polynomials from exact evaluations (complex where the model has complex
    /// parameters): `prepare(field, sign)` builds the computation over a prime
    /// and returns the evaluator of a parameter point. The first error of
    /// `prepare` or of an evaluation is returned as it is.
    ///
    /// # Errors
    ///
    /// The errors of `prepare` and the evaluations; [`MatchingError::Layer`]
    /// for a failed reconstruction.
    pub fn reconstruct(
        &self,
        prepare: impl FnMut(&PrimeField, ISign) -> Result<Evaluator<'m>, MatchingError>,
        supports: &[Vec<Vec<i64>>],
        max_primes: usize,
    ) -> Result<Vec<Polynomial>, MatchingError> {
        self.reconstruct_with(prepare, supports, max_primes, self.complex_parameters())
    }

    /// [`OrderContext::reconstruct`] with complex values forced on or off (the
    /// breaking is always reconstructed complex: its coordinates on a
    /// hermitian-free basis carry `i`).
    ///
    /// # Errors
    ///
    /// As [`OrderContext::reconstruct`].
    pub fn reconstruct_with(
        &self,
        mut prepare: impl FnMut(&PrimeField, ISign) -> Result<Evaluator<'m>, MatchingError>,
        supports: &[Vec<Vec<i64>>],
        max_primes: usize,
        complex: bool,
    ) -> Result<Vec<Polynomial>, MatchingError> {
        // a symbolic model: the reconstruction and its verification prime stay inside the step's
        // window, before the zero decisions' fields (orders::SYMBOLIC_STEP_PRIMES)
        if self.model.is_symbolic()
            && self.prime_offset + max_primes >= crate::orders::SYMBOLIC_STEP_PRIMES
        {
            return Err(MatchingError::Layer(format!(
                "ReconstructionWindow: a reconstruction of {} from the prime {} with {max_primes} primes and its verification prime reaches the zero decisions' fields (the step's window is the first {} primes; refused)",
                self.model.name(),
                self.prime_offset,
                crate::orders::SYMBOLIC_STEP_PRIMES
            )));
        }
        let stash: RefCell<Option<MatchingError>> = RefCell::new(None);
        let mut cache: HashMap<(u64, bool), Evaluator<'m>> = HashMap::new();
        let out = crate::params::reconstruct(
            |field, sign, point| {
                let key = (field.p(), sign == ISign::Minus);
                if let std::collections::hash_map::Entry::Vacant(slot) = cache.entry(key) {
                    match prepare(field, sign) {
                        Ok(e) => {
                            slot.insert(e);
                        }
                        Err(e) => {
                            *stash.borrow_mut() = Some(e);
                            return Err(crate::params::ParamsError::Grading("matching".into()));
                        }
                    }
                }
                match (cache.get_mut(&key).expect("prepared"))(point) {
                    Ok(v) => Ok(v),
                    Err(e) => {
                        *stash.borrow_mut() = Some(e);
                        Err(crate::params::ParamsError::Grading("matching".into()))
                    }
                }
            },
            supports,
            &self.space,
            complex,
            max_primes,
            self.seed,
            self.prime_offset,
            3,
        );
        if let Some(e) = stash.into_inner() {
            return Err(e);
        }
        match out {
            Err(crate::params::ParamsError::Inconsistent(outputs)) => Err(MatchingError::Grading {
                what: "reconstruction".into(),
                elements: outputs.iter().map(|o| format!("output {o}")).collect(),
                outputs,
                classes: Vec::new(),
            }),
            other => layer!(other),
        }
    }
}

/// The evaluator of a prepared computation at a parameter point.
pub type Evaluator<'a> = Box<dyn FnMut(&[u64]) -> Result<Vec<u64>, MatchingError> + 'a>;

/// The samples with the spinor polarisation of every fermion leg projected on
/// its physical chirality (the flavour data are kept).
///
/// # Errors
///
/// From the fingerprint engine and the classes.
pub fn physical_samples(fp: &Fingerprinter, samples: &Samples) -> Result<Samples, MatchingError> {
    let model = fp.model();
    let (pl, pr) = fp.representation().projectors();
    let f = fp.field();
    let mut pols = Vec::new();
    let mut changed = false;
    for (leg, pol) in samples.legs().iter().zip(samples.polarisations()) {
        let fi = layer!(model.fields().field(&leg.field))?;
        let mut out = pol.clone();
        for (axis, slot) in fi.slots.iter().enumerate() {
            if matches!(slot.space, Space::Spinor) {
                let chir = layer!(spinor_chirality(model, fi))?;
                let m = if chir == Chirality::Left { pl } else { pr };
                out = contract_axis(f, &out, axis + 1, m);
                changed = true;
            }
        }
        pols.push(out);
    }
    if !changed {
        return Ok(samples.clone());
    }
    let momenta = sample_momenta(samples);
    let names: Vec<&str> = samples.legs().iter().map(|l| l.field.as_str()).collect();
    layer!(fp.explicit_samples(&names, &momenta, pols, Some(samples.parameters().clone())))
}

/// The momenta of samples as `momenta[j][leg][mu]` (the form of
/// [`Fingerprinter::explicit_samples`]).
pub fn sample_momenta(samples: &Samples) -> Vec<Vec<Vec<u64>>> {
    (0..samples.n())
        .map(|j| {
            samples
                .legs()
                .iter()
                .map(|leg| {
                    let m = &samples.momenta()[&leg.momentum];
                    (0..m.shape()[1]).map(|mu| m.get(&[j, mu])).collect()
                })
                .collect()
        })
        .collect()
}

/// `out[..., i, ...] = sum_j m[i, j] a[..., j, ...]` on `axis`.
fn contract_axis(f: &PrimeField, a: &FieldArray, axis: usize, m: &FieldArray) -> FieldArray {
    let shape = a.shape().to_vec();
    FieldArray::from_fn(&shape, |idx| {
        let mut idx2 = idx.to_vec();
        let mut acc = 0;
        for j in 0..shape[axis] {
            idx2[axis] = j;
            let c = m.get(&[idx[axis], j]);
            if c != 0 {
                acc = f.add(acc, f.mul(c, a.get(&idx2)));
            }
        }
        acc
    })
}

// ============================================================================================ layouts and solves

/// The oracle's fit layout (`matching._counts`): per class the number of
/// elements touching it plus `margin`, in the order of `classes`.
pub fn counts(
    elements: &[Element],
    classes: &[Vec<String>],
    margin: usize,
) -> Vec<(Vec<String>, usize)> {
    let mut per: BTreeMap<&Vec<String>, usize> = classes.iter().map(|c| (c, margin)).collect();
    for e in elements {
        for c in &e.classes {
            if let Some(v) = per.get_mut(c) {
                *v += 1;
            }
        }
    }
    classes.iter().map(|c| (c.clone(), per[c])).collect()
}

/// A block of a fit: its classes and the indices of its elements.
pub type Component = (Vec<Vec<String>>, Vec<usize>);

/// The independent blocks of a fit: classes joined by elements that live in
/// several of them; per block its classes and element indices.
pub fn components(elements: &[Element], classes: &[Vec<String>]) -> Vec<Component> {
    let index: HashMap<&Vec<String>, usize> =
        classes.iter().enumerate().map(|(k, c)| (c, k)).collect();
    let mut parent: Vec<usize> = (0..classes.len()).collect();
    fn find(parent: &mut [usize], mut c: usize) -> usize {
        while parent[c] != c {
            parent[c] = parent[parent[c]];
            c = parent[c];
        }
        c
    }
    let mut touching = Vec::new();
    for e in elements {
        let cs: Vec<usize> = e
            .classes
            .iter()
            .filter_map(|c| index.get(c).copied())
            .collect();
        for w in cs.windows(2) {
            let (a, b) = (find(&mut parent, w[0]), find(&mut parent, w[1]));
            parent[a] = b;
        }
        touching.push(cs);
    }
    let mut order: Vec<usize> = Vec::new();
    let mut blocks: HashMap<usize, (Vec<Vec<String>>, Vec<usize>)> = HashMap::new();
    for (k, c) in classes.iter().enumerate() {
        let r = find(&mut parent, k);
        if !blocks.contains_key(&r) {
            order.push(r);
        }
        blocks.entry(r).or_default().0.push(c.clone());
    }
    for (j, cs) in touching.iter().enumerate() {
        if let Some(c) = cs.first() {
            let r = find(&mut parent, *c);
            blocks.get_mut(&r).expect("a block").1.push(j);
        }
    }
    order
        .into_iter()
        .map(|r| blocks.remove(&r).expect("a block"))
        .collect()
}

/// The classes whose own rows of `a x = b` have no solution.
pub fn failing_classes(
    f: &PrimeField,
    a: &[Vec<u64>],
    b: &[u64],
    layout: &[(Vec<String>, Vec<usize>)],
    ncols: usize,
) -> Vec<Vec<String>> {
    layout
        .iter()
        .filter(|(_, rows)| {
            let sub: Vec<Vec<u64>> = rows.iter().map(|r| a[*r].clone()).collect();
            let rhs: Vec<u64> = rows.iter().map(|r| b[*r]).collect();
            !linalg::column_space_contains(f, &sub, &rhs, ncols)
        })
        .map(|(c, _)| c.clone())
        .collect()
}

/// `a x = r` block by block ([`components`]), every block required to have a
/// unique solution: a kernel is refused naming the free elements and the
/// classes ([`MatchingError::Kernel`]), inconsistent data naming the classes.
///
/// # Errors
///
/// [`MatchingError::Kernel`], [`MatchingError::NotInSpan`], [`MatchingError::Orphan`].
pub fn solve_components(
    f: &PrimeField,
    a: &[Vec<u64>],
    r: &[u64],
    comps: &[Component],
    rows_of: &HashMap<Vec<String>, Vec<usize>>,
    names: &[String],
    what: &str,
) -> Result<Vec<u64>, MatchingError> {
    let ncols = a.first().map_or(names.len(), Vec::len);
    let mut x = vec![0; ncols];
    for (cls, cols) in comps {
        let idx: Vec<usize> = cls
            .iter()
            .flat_map(|c| rows_of[c].iter().copied())
            .collect();
        if cols.is_empty() {
            let bad: Vec<Vec<String>> = cls
                .iter()
                .filter(|c| rows_of[*c].iter().any(|k| r[*k] != 0))
                .cloned()
                .collect();
            if !bad.is_empty() {
                return Err(MatchingError::Orphan {
                    what: what.into(),
                    classes: bad,
                });
            }
            continue;
        }
        let sub: Vec<Vec<u64>> = idx
            .iter()
            .map(|k| cols.iter().map(|c| a[*k][*c]).collect())
            .collect();
        let rhs: Vec<u64> = idx.iter().map(|k| r[*k]).collect();
        match linalg::solve(f, &sub, std::slice::from_ref(&rhs), cols.len(), true) {
            Ok(sol) => {
                for (c, v) in cols.iter().zip(&sol[0]) {
                    x[*c] = *v;
                }
            }
            Err(None) => {
                let mut layout = Vec::new();
                let mut start = 0;
                for c in cls {
                    let n = rows_of[c].len();
                    layout.push((c.clone(), (start..start + n).collect()));
                    start += n;
                }
                return Err(MatchingError::NotInSpan {
                    what: what.into(),
                    classes: failing_classes(f, &sub, &rhs, &layout, cols.len()),
                });
            }
            Err(Some(free)) => {
                return Err(MatchingError::Kernel {
                    what: what.into(),
                    dimension: free.len(),
                    free: free.iter().map(|k| names[cols[*k]].clone()).collect(),
                    classes: cls.clone(),
                });
            }
        }
    }
    Ok(x)
}

/// The rows of class data of a readout on blocks (one column), as vertex
/// functions of the order (`i^(l-1)` times the readout).
///
/// # Errors
///
/// From the provider.
pub fn data_rows(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readout: &Readout,
    fp: &Fingerprinter,
    blocks: &Blocks,
) -> Result<ParametricMatrix, MatchingError> {
    check_units(ctx, data)?;
    // the channels of the order (crate::orders::channels: the declared constants admitted at it); whether a
    // constant is admitted at a key of a class is the class rule's, checked by every readout
    let admitted: Vec<String> = crate::orders::channels(ctx.order)
        .map_err(|e| MatchingError::Layer(e.to_string()))?
        .into_iter()
        .filter(|t| t != crate::readout::RATIONAL)
        .collect();
    // a fit of this module reads ONE channel (the readout's): every other channel the order admits must vanish on
    // the blocks, else it would be dropped (refused by name; the channel loop is crate::orders, the restoring solve
    // of the order loop solves one channel at a time). Orders without an admitted constant read nothing more.
    if !admitted.is_empty() {
        let others = admitted
            .iter()
            .map(String::as_str)
            .chain([crate::readout::RATIONAL])
            .filter(|t| *t != readout.monomial);
        for t in others {
            let other = readout.on(t);
            for (c, s) in blocks {
                let m = data.parametric(&other, c, fp, &ctx.space, s)?;
                if m.terms().values().any(|v| v.iter().any(|x| *x != 0)) {
                    return Err(MatchingError::NotPorted(format!(
                        "order {}: the data carry the channel {t:?} on the class {c:?}, which this single-channel fit (channel {:?}) does not read and would drop; use crate::orders (the channel loop)",
                        ctx.order, readout.monomial
                    )));
                }
            }
        }
    }
    let mut parts = Vec::new();
    for (c, s) in blocks {
        parts.push(
            data.parametric(readout, c, fp, &ctx.space, s)?
                .padded(ctx.space.len()),
        );
    }
    if parts.is_empty() {
        return Ok(ParametricMatrix::new(
            fp.field().clone(),
            (0, 1),
            BTreeMap::new(),
        ));
    }
    let m = ParametricMatrix::vstack(&parts);
    Ok(if ctx.order == 1 {
        m
    } else {
        m.scale(vertex_phase(fp.field(), fp.representation().i(), ctx.order))
    })
}

/// Rows per class of a stacked block layout.
fn rows_of(blocks_per_dimension: &[&Blocks]) -> HashMap<Vec<String>, Vec<usize>> {
    let mut out: HashMap<Vec<String>, Vec<usize>> = HashMap::new();
    let mut row = 0;
    for blocks in blocks_per_dimension {
        for (c, s) in blocks.iter() {
            out.entry(c.clone()).or_default().extend(row..row + s.n());
            row += s.n();
        }
    }
    out
}

/// The image of a polynomial (rational or Gaussian rational coefficients) at
/// a point, `i_value` the image of `i`.
///
/// # Errors
///
/// A denominator that vanishes modulo the prime.
pub fn poly_at(
    poly: &Polynomial,
    point: &[u64],
    f: &PrimeField,
    i_value: u64,
) -> Result<u64, MatchingError> {
    let mut total = 0;
    for (e, c) in poly {
        let mut v = f.add(
            layer!(f.rational(&c.re))?,
            f.mul(layer!(f.rational(&c.im))?, i_value),
        );
        for (x, k) in point.iter().zip(e) {
            let pw = f.pow(*x, k.unsigned_abs());
            v = f.mul(v, if *k < 0 { layer!(f.inv(pw))? } else { pw });
        }
        total = f.add(total, v);
    }
    Ok(total)
}

/// `sum_alpha c_alpha E_alpha` over `elements` with the coefficients
/// `coefficients[name]` (absent or empty ones are zero), integrated.
///
/// # Errors
///
/// From the functionals.
pub fn combine(
    ctx: &OrderContext,
    elements: &[Element],
    coefficients: &BTreeMap<String, Polynomial>,
) -> Result<LocalFunctional, MatchingError> {
    let fields = ctx.model.fields();
    let mut total = Density::zero();
    for e in elements {
        if let Some(poly) = coefficients.get(&e.name)
            && !poly.is_empty()
        {
            let part = layer!(
                e.functional
                    .density()
                    .scale(fields, &ctx.space.expression(poly))
            )?;
            total = &total + &part;
        }
    }
    layer!(LocalFunctional::integrate(total))
}

/// The canonical flavour factors of a functional of a model with a symbolic multiplicity,
/// recomputed from its density ([`crate::flavour_split::flavour_split`] of every class piece): what
/// a basis row's `flavour` label must agree with and what its `N_g` bound is derived from.
///
/// # Errors
///
/// The refusals of the flavour split, by name.
pub fn density_flavour(
    model: &Model,
    f: &LocalFunctional,
) -> Result<BTreeSet<crate::flavour_words::FlavourFactor>, crate::flavour_split::SplitError> {
    let split = crate::flavour_split::flavour_split(model, f.density())?;
    Ok(split.pieces().keys().cloned().collect())
}

/// The largest number of traces among the flavour factors of a functional's
/// density ([`density_flavour`]; `0` without flavour): the `N_g` bound
/// `l - #traces` of its coefficient ([`OrderContext::element_support`]).
///
/// # Errors
///
/// The refusals of the flavour split, by name.
pub fn density_traces(
    model: &Model,
    f: &LocalFunctional,
) -> Result<usize, crate::flavour_split::SplitError> {
    Ok(density_flavour(model, f)?
        .iter()
        .map(|x| x.structure.traces.len())
        .max()
        .unwrap_or(0))
}

/// The seed offset of the verification points of a symbolic model ([`OrderContext::verification_points`]).
const VERIFICATION_SEED: u64 = 0x7665_7269_6679_0000;

/// The fitted functionals against the data (as vertex functions) on
/// independent samples (salt `salt + 500`) over [`verification_field`], in
/// every dimension of `dimensions`, at the parameter point of the
/// fingerprinters, on every class of `classes` (`samples` per class). A model
/// with a symbolic multiplicity draws every sample at its own point
/// ([`OrderContext::verification_points`]: at least two per class and
/// dimension, each with a fresh `N_g`).
///
/// # Errors
///
/// [`MatchingError::Verification`] naming the classes and dimensions.
#[allow(clippy::too_many_arguments)]
pub fn verify(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readouts: &[Readout],
    sign: i64,
    fitted: &LocalFunctional,
    classes: &[Vec<String>],
    dimensions: &[usize],
    samples: usize,
    salt: u64,
    max_primes: usize,
    what: &str,
) -> Result<(), MatchingError> {
    if ctx.model.is_symbolic() {
        return verify_in_fields(
            ctx, data, readouts, sign, fitted, classes, dimensions, samples, salt, max_primes, what,
        );
    }
    let (bad, seen) = compare_in(
        ctx,
        data,
        readouts,
        sign,
        fitted,
        classes,
        dimensions,
        samples,
        salt,
        what,
        &ctx.prime(max_primes)?,
    )?;
    if bad.is_empty() {
        Ok(())
    } else {
        Err(MatchingError::Verification {
            what: what.into(),
            dimensions: seen.into_iter().collect(),
            classes: bad,
        })
    }
}

/// [`verify`] for a model with a SYMBOLIC multiplicity (in the decision fields; the boundary
/// `sm_ng.fit_verification` of [`crate::ng_cert`]: it admits the fit, the zero coefficients dropped with it, its
/// reality and its support): the same comparison in every field of [`crate::exact::decision_fields`], the standard
/// pair AND the independent pair (equal needs equal in every field; not equal in the first field is final; a
/// disagreement is refused by its name, `FieldsDisagree` for a wrong reconstruction), after the check that no
/// independent field is one of the fit's context primes (its `max_primes` and its verification prime,
/// [`OrderContext::prime`]; `FieldsOverlap`).
///
/// # Errors
///
/// [`MatchingError::Verification`] with the classes and dimensions of the first field; a refusal of
/// [`crate::ng_cert::decide`] as [`MatchingError::Layer`] naming it.
#[allow(clippy::too_many_arguments)]
fn verify_in_fields(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readouts: &[Readout],
    sign: i64,
    fitted: &LocalFunctional,
    classes: &[Vec<String>],
    dimensions: &[usize],
    samples: usize,
    salt: u64,
    max_primes: usize,
    what: &str,
) -> Result<(), MatchingError> {
    let producer = crate::ng_cert::Producer::Fields(
        (0..=max_primes).map(|k| ctx.prime(k).map(|f| f.p())).collect::<Result<_, _>>()?,
    );
    let mut first: Option<(Vec<Vec<String>>, BTreeSet<usize>)> = None;
    let equal = crate::ng_cert::decide(
        crate::ng_cert::Boundary::FitVerification,
        &producer,
        |i, field| -> Result<bool, MatchingError> {
            let (bad, seen) = compare_in(
                ctx, data, readouts, sign, fitted, classes, dimensions, samples, salt, what, field,
            )?;
            let equal = bad.is_empty();
            if i == 0 {
                first = Some((bad, seen));
            }
            Ok(equal)
        },
        |e| MatchingError::Layer(format!("{what}: the verification of the fit: {e}")),
    )?;
    if equal {
        return Ok(());
    }
    let (bad, seen) = first.unwrap_or_default();
    Err(MatchingError::Verification {
        what: what.into(),
        dimensions: seen.into_iter().collect(),
        classes: bad,
    })
}

/// The comparison of [`verify`] in ONE field: the classes where the fitted functional differs from the data and
/// the dimensions where it does.
#[allow(clippy::too_many_arguments)]
fn compare_in(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readouts: &[Readout],
    sign: i64,
    fitted: &LocalFunctional,
    classes: &[Vec<String>],
    dimensions: &[usize],
    samples: usize,
    salt: u64,
    what: &str,
    field: &PrimeField,
) -> Result<(Vec<Vec<String>>, BTreeSet<usize>), MatchingError> {
    // A symbolic check visits a distinct point for every field, dimension and
    // sample. Retaining each class network there keeps all their dense tensors
    // alive together until the order context drops. Reuse any prior compilation
    // but release new networks after the comparison of this class at this point.
    let on_miss = if ctx.model.is_symbolic() {
        OnMiss::Discard
    } else {
        OnMiss::Store
    };
    let field = field.clone();
    let mut bad: Vec<Vec<String>> = Vec::new();
    let mut seen: BTreeSet<usize> = BTreeSet::new();
    for &d in dimensions {
        // a symbolic multiplicity: every sample at its own point (a fresh N_g each), never one fixed scalar
        let points: Vec<(Rc<Fingerprinter>, usize, u64)> = if ctx.model.is_symbolic() {
            ctx.verification_points(&field, d, samples)?
                .into_iter()
                .enumerate()
                .map(|(s, fp)| (fp, 1, salt + 500 + s as u64))
                .collect()
        } else {
            vec![(
                ctx.fingerprinter(&field, d, ISign::Plus)?,
                samples,
                salt + 500,
            )]
        };
        for c in classes {
            for (fp, n, at) in &points {
                let phase = vertex_phase(&field, fp.representation().i(), ctx.order);
                let smp = layer!(fp.samples(c, *n, *at))?;
                let mut want = vec![0u64; smp.n()];
                for ro in readouts {
                    let v = data.values(ro, c, fp, &smp).map_err(|e| match e {
                        MatchingError::Readout { source, .. } => MatchingError::Readout {
                            what: what.into(),
                            source,
                            classes: vec![c.clone()],
                        },
                        other => other,
                    })?;
                    for (w, x) in want.iter_mut().zip(v) {
                        *w = field.add(*w, field.mul(x, phase));
                    }
                }
                let got = if fitted.is_zero() {
                    vec![0; smp.n()]
                } else {
                    layer!(fp.functional_with_cache(fitted, &smp, on_miss))?
                };
                let s = if sign < 0 { field.neg(1) } else { 1 };
                if got.iter().zip(&want).any(|(g, w)| *g != field.mul(s, *w)) {
                    if !bad.contains(c) {
                        bad.push(c.clone());
                    }
                    seen.insert(d);
                }
            }
        }
    }
    Ok((bad, seen))
}

// ============================================================================================ directions

/// A derived generator of closed directions: `kind` `"field"` (`O_Phi[M]`,
/// coefficient `delta Z / 2` along the hermitian matrix `M`) or `"parameter"`
/// (`dS_0/dp` along `T`, coefficient the component of `delta p`).
///
/// `constant` is the renormalisation constant the direction belongs to
/// (`"Z[Q]"`, `"d[y_u]"`), `structure` the flavour structure `W` (`None`
/// without flavour), `part` `+1` or `-1` (field: `M = (W + W^dagger)/2` or `i
/// (W - W^dagger)/2`; parameter: `delta p = c W` or `i c W`). Without flavour
/// `constant == name`, `structure` is `None`, `part == 1`.
#[derive(Clone, Debug)]
pub struct Direction {
    /// The name (`Z[Q]`, `d[g_s]`, `Z[Q]{[y_u y_u^dag]_(0,0)}`).
    pub name: String,
    /// `field` or `parameter`.
    pub kind: String,
    /// The functional.
    pub functional: LocalFunctional,
    /// The constant.
    pub constant: String,
    /// The flavour structure.
    pub structure: Option<Structure>,
    /// `+1` or `-1`.
    pub part: i32,
}

/// `factor P_c Psi` (`factor Psi Pbar_c` for `Psibar`) on the spinor slot,
/// `factor` times the field otherwise; the occurrence carries `slots`.
fn chiral_image(
    model: &Model,
    name: &str,
    labels: &[Atom],
    factor: &Atom,
    slots: &[Atom],
) -> Result<Density, MatchingError> {
    let fields = model.fields();
    let fi = layer!(fields.field(name))?;
    let spin: Vec<usize> = fi
        .slots
        .iter()
        .enumerate()
        .filter(|(_, s)| matches!(s.space, Space::Spinor))
        .map(|(k, _)| k)
        .collect();
    if !matches!(fi.kind, FieldKind::Fermion | FieldKind::FermionBar) || spin.is_empty() {
        return layer!(Density::monomial(
            fields,
            factor.clone(),
            vec![Occurrence::new(name, slots.to_vec())]
        ));
    }
    let k = spin[0];
    let inner = fresh(&Space::Spinor);
    let h = heads();
    let proj = if layer!(spinor_chirality(model, fi))? == Chirality::Left {
        h.pl
    } else {
        h.pr
    };
    let mut slots = slots.to_vec();
    slots[k] = inner.clone();
    let coeff = if fi.kind == FieldKind::Fermion {
        proj.call((&labels[k], &inner))
    } else {
        proj.call((&inner, &labels[k]))
    };
    layer!(Density::monomial(
        fields,
        coeff * factor,
        vec![Occurrence::new(name, slots)]
    ))
}

/// `O[M] = int (M Phi dS_0/dPhi + ...)` with `M = 1` (no flavour): every
/// member `Phi -> P_c Phi`, the `inverse` fields `-Phi`.
fn field_image(
    model: &Model,
    action: &LocalFunctional,
    members: &[String],
    inverse: &[String],
    flavour: Option<(&Structure, i32)>,
) -> Result<LocalFunctional, MatchingError> {
    let fields = model.fields();
    let mut images = BTreeMap::new();
    for (sign, names) in [(1i64, members), (-1, inverse)] {
        for name in names {
            let labels = layer!(crate::groups::builders::slot_labels(fields, name))?;
            let role = if flavour.is_some() {
                flavour_role(model, name)
            } else {
                None
            };
            let (factor, slots) = match (role, flavour) {
                (Some(role), Some((st, part))) => {
                    let a = labels.last().expect("a flavour slot").clone();
                    let b = fresh(&Space::Flavour {
                        dim: model.generations(),
                    });
                    let (start, end) = if role == Role::End {
                        (a, b.clone())
                    } else {
                        (b.clone(), a)
                    };
                    let mut slots = labels[..labels.len() - 1].to_vec();
                    slots.push(b);
                    (
                        Atom::num(sign) * matrix_factor(model, st, part, &start, &end)?,
                        slots,
                    )
                }
                _ => (Atom::num(sign), labels.clone()),
            };
            let density = if sign == 1 {
                chiral_image(model, name, &labels, &factor, &slots)?
            } else {
                layer!(Density::monomial(
                    fields,
                    factor,
                    vec![Occurrence::new(name, slots)]
                ))?
            };
            images.insert(name.clone(), FieldImage { labels, density });
        }
    }
    let d = Derivation {
        parity: false,
        images,
    };
    layer!(LocalFunctional::integrate(layer!(
        d.apply(fields, action.density())
    )?))
}

/// The tensor `M_{start end}` of `(W + W^dagger)/2` (`part = 1`; `W` if
/// self-conjugate) or `i (W - W^dagger)/2` (`part = -1`).
fn matrix_factor(
    model: &Model,
    st: &Structure,
    part: i32,
    start: &Atom,
    end: &Atom,
) -> Result<Atom, MatchingError> {
    let w = layer!(crate::bases::flavour_expression(
        model,
        st,
        std::slice::from_ref(start),
        std::slice::from_ref(end)
    ))?;
    let conj = st.conjugate();
    if &conj == st {
        return Ok(w);
    }
    let wd = layer!(crate::bases::flavour_expression(
        model,
        &conj,
        std::slice::from_ref(start),
        std::slice::from_ref(end)
    ))?;
    let half = Atom::num(1) / Atom::num(2);
    Ok(if part == 1 {
        ((w + wd) * half).expand()
    } else {
        (Atom::i() * (w - wd) * half).expand()
    })
}

/// `(W, +1)` for `(W + W^dagger)/2` and `(W, -1)` for `i (W - W^dagger)/2`
/// over the pairs `{W, W^dagger}` of a conjugation-closed list (a
/// self-conjugate `W` once), in list order.
fn hermitian_combinations(structures: &[Structure]) -> Vec<(Structure, i32)> {
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for w in structures {
        if seen.contains(w) {
            continue;
        }
        let conj = w.conjugate();
        seen.insert(w.clone());
        seen.insert(conj.clone());
        out.push((w.clone(), 1));
        if &conj != w {
            out.push((w.clone(), -1));
        }
    }
    out
}

/// The name suffix of a direction along a structure (none for the trivial one).
fn suffix(structure: Option<&Structure>, part: i32) -> String {
    match structure {
        Some(st) if st.degree() > 0 => format!("{{{}{}}}", if part == -1 { "i " } else { "" }, st),
        _ => String::new(),
    }
}

fn flat(by_degree: Vec<(usize, Vec<Structure>)>) -> Vec<Structure> {
    by_degree.into_iter().flat_map(|(_, v)| v).collect()
}

/// `O_Phi = int (Phi dS_0/dPhi - Phi^* dS_0/dPhi^*)` for every renormalised
/// field multiplet (gauge field and ghost of each factor, every fermion
/// multiplet with its physical chirality, every scalar multiplet), each with
/// its BRST source scaled inversely; the antighost and auxiliary field of a
/// factor scale like its source. With flavour: one direction per hermitian
/// matrix `M` over the independent structures of the multiplet, every other
/// multiplet times each trace structure its grade allows.
///
/// # Errors
///
/// From the layers below.
pub fn field_directions(
    ctx: &OrderContext,
    action: &LocalFunctional,
) -> Result<Vec<Direction>, MatchingError> {
    let model = ctx.model;
    let fields = model.fields();
    let flavour = layer!(FlavourStructures::new(model, ctx.order))?;
    let mut keys: Vec<String> = Vec::new();
    let mut groups: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut partners: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for fi in fields.iter() {
        let key = match fi.kind {
            FieldKind::Gauge | FieldKind::Ghost => Some(fi.name.clone()),
            FieldKind::Fermion
            | FieldKind::FermionBar
            | FieldKind::Scalar
            | FieldKind::ScalarConj => fi.multiplet.clone(),
            FieldKind::Antighost | FieldKind::Auxiliary => {
                if let Some(f) = &fi.factor {
                    partners.entry(f.clone()).or_default().push(fi.name.clone());
                }
                None
            }
            _ => None,
        };
        if let Some(k) = key {
            if !groups.contains_key(&k) {
                keys.push(k.clone());
            }
            groups.entry(k).or_default().push(fi.name.clone());
        }
    }
    let mut out = Vec::new();
    for key in keys {
        let members = &groups[&key];
        let mut inverse: Vec<String> = Vec::new();
        for n in members {
            if let Some(s) = &layer!(fields.field(n))?.source {
                inverse.push(s.clone());
            }
        }
        let first = layer!(fields.field(&members[0]))?;
        if first.kind == FieldKind::Gauge
            && let Some(fac) = &first.factor
        {
            inverse.extend(partners.get(fac).cloned().unwrap_or_default());
        }
        let name = format!("Z[{key}]");
        let image = field_image(model, action, members, &inverse, None)?;
        if image.is_zero() {
            continue;
        }
        if !flavour.active() {
            out.push(Direction {
                name: name.clone(),
                kind: "field".into(),
                functional: image,
                constant: name,
                structure: None,
                part: 1,
            });
            continue;
        }
        let grade = crate::classes::Q::from_rational(&layer!(ctx.space.grade(&image))?.0);
        if members.iter().any(|n| flavour_role(model, n).is_some()) {
            let mut pair = members.clone();
            pair.sort_by_key(|n| fields.order(n));
            let ws = flat(layer!(flavour.by_degree(&pair, grade))?);
            for (w, part) in hermitian_combinations(&ws) {
                let f = field_image(model, action, members, &inverse, Some((&w, part)))?;
                out.push(Direction {
                    name: format!("{name}{}", suffix(Some(&w), part)),
                    kind: "field".into(),
                    functional: f,
                    constant: name.clone(),
                    structure: Some(w),
                    part,
                });
            }
        } else {
            for (k, ws) in layer!(flavour.by_degree(&[], grade))? {
                for w in ws {
                    let f = if k == 0 {
                        image.clone()
                    } else {
                        let t = layer!(crate::bases::flavour_expression(model, &w, &[], &[]))?;
                        layer!(LocalFunctional::integrate(layer!(
                            image.density().scale(fields, &t)
                        )?))?
                    };
                    out.push(Direction {
                        name: format!("{name}{}", suffix(Some(&w), 1)),
                        kind: "field".into(),
                        functional: f,
                        constant: name.clone(),
                        structure: Some(w),
                        part: 1,
                    });
                }
            }
        }
    }
    Ok(out)
}

/// `dS_0/dp` for every coupling and real parameter except the gauge-fixing
/// parameter (coefficient `delta p`); with flavour, each trace structure its
/// grade allows; for a flavour matrix the directions of
/// [`yukawa_direction`] (not ported for complex scalar parameters).
///
/// # Errors
///
/// From the layers below.
pub fn parameter_directions(
    ctx: &OrderContext,
    action: &LocalFunctional,
) -> Result<Vec<Direction>, MatchingError> {
    let model = ctx.model;
    let fields = model.fields();
    let flavour = layer!(FlavourStructures::new(model, ctx.order))?;
    let xi = match &model.spec().gauge_fixing {
        GaugeParameter::Parameter(n) => Some(n.clone()),
        _ => None,
    };
    let mut names: Vec<(String, symbolica::atom::Symbol)> = Vec::new();
    for fac in model.group().factors() {
        names.push((
            fac.coupling().to_owned(),
            layer!(crate::functional::coupling(model, fac.name()))?,
        ));
    }
    for p in &model.spec().parameters {
        if p.real && !model.is_matrix(&p.name) {
            names.push((
                p.name.clone(),
                layer!(crate::functional::parameter(model, &p.name))?,
            ));
        }
    }
    let mut out = Vec::new();
    for (name, sym) in names {
        if xi.as_deref() == Some(name.as_str()) {
            continue;
        }
        let d = layer!(
            action
                .density()
                .map_coefficients(fields, |c| c.derivative(sym).expand())
        )?;
        let deriv = layer!(LocalFunctional::integrate(d))?;
        if deriv.is_zero() {
            continue;
        }
        let dname = format!("d[{name}]");
        if !flavour.active() {
            out.push(Direction {
                name: dname.clone(),
                kind: "parameter".into(),
                functional: deriv,
                constant: dname,
                structure: None,
                part: 1,
            });
            continue;
        }
        let grade = crate::classes::Q::from_rational(&layer!(ctx.space.grade(&deriv))?.0);
        for (k, ws) in layer!(flavour.by_degree(&[], grade))? {
            for w in ws {
                let f = if k == 0 {
                    deriv.clone()
                } else {
                    let t = layer!(crate::bases::flavour_expression(model, &w, &[], &[]))?;
                    layer!(LocalFunctional::integrate(layer!(
                        deriv.density().scale(fields, &t)
                    )?))?
                };
                out.push(Direction {
                    name: format!("{dname}{}", suffix(Some(&w), 1)),
                    kind: "parameter".into(),
                    functional: f,
                    constant: dname.clone(),
                    structure: Some(w),
                    part: 1,
                });
            }
        }
    }
    for p in &model.spec().parameters {
        if model.is_matrix(&p.name) {
            out.extend(yukawa_directions(ctx, action, &p.name)?);
        } else if !p.real {
            return Err(MatchingError::NotPorted(format!(
                "directions of the complex scalar parameter {}",
                p.name
            )));
        }
    }
    Ok(out)
}

/// The legs `(fbar_row, f_column, phi)` of the Yukawa term of the matrix
/// `name`, in canonical order.
///
/// # Errors
///
/// [`MatchingError::Layer`] if the model has no such Yukawa term.
pub fn yukawa_class(model: &Model, name: &str) -> Result<Vec<String>, MatchingError> {
    let y = model
        .spec()
        .yukawas
        .iter()
        .find(|t| t.coupling == name)
        .ok_or_else(|| MatchingError::Layer(format!("no Yukawa term with the coupling {name}")))?;
    let find = |multiplet: &str, kind: FieldKind| {
        model
            .fields()
            .iter()
            .find(|fi| {
                fi.multiplet.as_deref() == Some(multiplet) && fi.kind == kind && !fi.is_source()
            })
            .map(|fi| fi.name.clone())
            .ok_or_else(|| MatchingError::Layer(format!("no {kind:?} of {multiplet}")))
    };
    let mut cls = vec![
        find(&y.fermion_bar, FieldKind::FermionBar)?,
        find(&y.fermion, FieldKind::Fermion)?,
        y.scalar.clone(),
    ];
    cls.sort_by_key(|n| model.fields().order(n));
    Ok(cls)
}

/// The parameter direction of a flavour matrix `y` along the structure `T`
/// (one chain, from the row to the column multiplet of `y`): `d/d eps` of the
/// action at `eps = 0` under `y -> y + eps T`, `conj(y) -> conj(y) + conj(eps)
/// conj(T)`, along `eps` real (`phase = false`: `T . dS/dy + h.c.`) or
/// imaginary (`phase = true`: `i T . dS/dy + h.c.`). The action must be linear
/// in `y` and `conj(y)` (true for `S_0`).
///
/// # Errors
///
/// [`MatchingError::Layer`] for a structure with other than one chain; the
/// layers below.
pub fn yukawa_direction(
    model: &Model,
    action: &LocalFunctional,
    name: &str,
    structure: &Structure,
    phase: bool,
) -> Result<LocalFunctional, MatchingError> {
    use symbolica::atom::AtomView;
    if structure.chains.len() != 1 {
        return Err(MatchingError::Layer(
            "a direction of a flavour matrix needs a structure with one chain".into(),
        ));
    }
    let y = layer!(crate::functional::parameter(model, name))?;
    let eps = symbolica::symbol!("feynkit_renorm_p6::eps");
    let epsbar = symbolica::symbol!("feynkit_renorm_p6::epsbar");
    let slot = symbolica::symbol!("feynkit_renorm_p6::slot");
    let slotbar = symbolica::symbol!("feynkit_renorm_p6::slotbar");
    let conj = structure.conjugate();
    let fields = model.fields();
    let is_y =
        |v: AtomView| matches!(v, AtomView::Fun(f) if f.get_symbol() == y && f.get_nargs() == 2);
    let err: RefCell<Option<MatchingError>> = RefCell::new(None);
    let deform = |c: &Atom| -> Atom {
        // conj(y(a, b)) -> epsbar slotbar(a, b), then y(a, b) -> eps slot(a, b)
        let c = c.replace_map(|view, _, out| {
            if let AtomView::Fun(f) = view
                && f.get_symbol() == Symbol::CONJ
                && f.get_nargs() == 1
                && let Some(arg) = f.iter().next()
                && is_y(arg)
                && let AtomView::Fun(inner) = arg
            {
                let args: Vec<Atom> = inner.iter().map(|a| a.to_owned()).collect();
                **out = Atom::var(epsbar) * slotbar_call(slotbar, &args);
            }
        });
        let c = c.replace_map(|view, _, out| {
            if is_y(view)
                && let AtomView::Fun(inner) = view
            {
                let args: Vec<Atom> = inner.iter().map(|a| a.to_owned()).collect();
                **out = Atom::var(eps) * slotbar_call(slot, &args);
            }
        });
        let unit = if phase { Atom::i() } else { Atom::num(1) };
        let d = (&unit * c.derivative(eps))
            + (if phase { -&unit } else { unit.clone() }) * c.derivative(epsbar);
        // slot(a, b) -> T_{a b}, slotbar(a, b) -> (T^dag)_{b a}
        let mut out = d.expand();
        for _ in 0..2 {
            out = out.replace_map(|view, _, o| {
                if let AtomView::Fun(f) = view
                    && (f.get_symbol() == slot || f.get_symbol() == slotbar)
                    && f.get_nargs() == 2
                {
                    let args: Vec<Atom> = f.iter().map(|a| a.to_owned()).collect();
                    let value = if f.get_symbol() == slot {
                        crate::bases::flavour_expression(model, structure, &args[..1], &args[1..])
                    } else {
                        crate::bases::flavour_expression(model, &conj, &args[1..], &args[..1])
                    };
                    match value {
                        Ok(v) => **o = v,
                        Err(e) => *err.borrow_mut() = Some(MatchingError::Layer(e.to_string())),
                    }
                }
            });
        }
        out.expand()
    };
    let d = layer!(action.density().map_coefficients(fields, deform))?;
    if let Some(e) = err.into_inner() {
        return Err(e);
    }
    layer!(LocalFunctional::integrate(d))
}

fn slotbar_call(head: Symbol, args: &[Atom]) -> Atom {
    head.call((&args[0], &args[1]))
}

/// The directions of a flavour matrix `y`: for each independent structure `T`
/// from its row to its column multiplet, `T . dS_0/dy + h.c.` (`part = 1`)
/// and `i T . dS_0/dy + h.c.` (`part = -1`), `delta y = sum_T (a_T + i b_T) T`.
fn yukawa_directions(
    ctx: &OrderContext,
    action: &LocalFunctional,
    name: &str,
) -> Result<Vec<Direction>, MatchingError> {
    let model = ctx.model;
    let flavour = layer!(FlavourStructures::new(model, ctx.order))?;
    let cls = yukawa_class(model, name)?;
    let grade = crate::classes::Q::int(2 - cls.len() as i128);
    let ws = flat(layer!(flavour.by_degree(&cls, grade))?);
    let mut out = Vec::new();
    for w in ws {
        for part in [1, -1] {
            let f = yukawa_direction(model, action, name, &w, part == -1)?;
            out.push(Direction {
                name: format!("d[{name}]{{{}{w}}}", if part == -1 { "i " } else { "" }),
                kind: "parameter".into(),
                functional: f,
                constant: format!("d[{name}]"),
                structure: Some(w.clone()),
                part,
            });
        }
    }
    Ok(out)
}

// ============================================================================================ singular counterterm

/// `deltaS^(1) = (1/(16 pi^2)) C / eps`, `C = sum_alpha c_alpha S_alpha` on the
/// singular basis.
#[derive(Clone, Debug)]
pub struct SingularResult {
    /// The rule under which the zero decisions were taken
    /// ([`OrderContext::decision_rule`]).
    pub decision_rule: crate::dirac_basis::DecisionRule,
    /// The elements of the singular basis.
    pub elements: Vec<Element>,
    /// `c_alpha` (polynomials in the free parameters).
    pub coefficients: BTreeMap<String, Polynomial>,
    /// The coefficients of the four-dimensional (continued) elements.
    pub four_dimensional: BTreeMap<String, Polynomial>,
    /// The coefficients on the derived directions (`Z[...]`: `delta Z`, twice
    /// the coefficient of `O_Phi`; `d[p]`: `delta p`), without
    /// `1/(16 pi^2 eps)`.
    pub constants: BTreeMap<String, Polynomial>,
    /// `{name: (coefficient, b_d-closed)}` of the non-zero evanescent
    /// coefficients; `b_d-closed` is the zero decision with the rule that took
    /// it ([`crate::baction::certified_zero`]).
    pub evanescent: BTreeMap<String, (Polynomial, crate::dirac_basis::ZeroDecision)>,
    /// The directions.
    pub directions: Vec<Direction>,
    /// The number of independent linear conditions that `b` imposes on the
    /// four-dimensional coefficients (all hold).
    pub closure_rank: usize,
    /// The number of fit rows (all fit dimensions).
    pub fit_rows: usize,
    /// Directions dependent on earlier ones (not used as coordinates).
    pub unmatched_directions: Vec<String>,
}

/// Match the ghost-number-0 simple pole onto the singular basis at order 1:
/// `C` = the fit of `-pole(1)` in `dimensions` (the oracle's default `D = 6`)
/// on the oracle's layout, per component, unique; verified on independent
/// samples over the verification prime in the fit dimensions and in
/// `check_dimensions` (default `8, 10`); the four-dimensional limit required
/// `b`-closed and decomposed on the field and parameter directions.
///
/// # Errors
///
/// [`MatchingError`] naming the classes for data outside the span, a kernel,
/// a failed verification, a limit that is not closed or not spanned.
pub fn match_singular(
    ctx: &OrderContext,
    data: &dyn ClassData,
    dimensions: &[usize],
    check_dimensions: &[usize],
    max_primes: usize,
) -> Result<SingularResult, MatchingError> {
    check_units(ctx, data)?;
    if ctx.order != 1 {
        return Err(MatchingError::NotPorted(format!(
            "order {}: match_singular is the order-1 fit on the singular basis; the poles of order l >= 2 are crate::orders::match_poles",
            ctx.order
        )));
    }
    let sing = ctx.singular()?;
    let elements = &sing.elements;
    let q = ctx.q();
    let nq = q.len();
    let directions = ctx.directions()?;
    let classes0 = ctx.classes(0)?;
    let orphans: Vec<String> = elements
        .iter()
        .filter(|e| !e.classes.iter().any(|c| classes0.contains(c)))
        .map(|e| e.name.clone())
        .collect();
    if !orphans.is_empty() {
        return Err(MatchingError::Unfixed {
            what: "singular counterterm".into(),
            elements: orphans,
        });
    }
    let layout = counts(elements, &classes0, ctx.margin);
    let comps = components(elements, &classes0);
    let counts1 = ctx.structure_counts(1)?;
    let qlayout = counts(&q.elements, &classes0, ctx.margin);
    let names: Vec<String> = elements.iter().map(|e| e.name.clone()).collect();
    let efuncs: Vec<LocalFunctional> = elements.iter().map(|e| e.functional.clone()).collect();
    let qimages = ctx.b_images(q)?;
    let dfuncs: Vec<LocalFunctional> = directions.iter().map(|d| d.functional.clone()).collect();
    let pole = Readout::pole(1).map_err(|e| MatchingError::Layer(e.to_string()))?;
    // (closure rank, independent directions), set at the first evaluation
    type Info = Rc<RefCell<Option<(usize, Vec<usize>)>>>;
    let info: Info = Rc::new(RefCell::new(None));
    let fit_rows: usize = layout.iter().map(|(_, n)| n).sum::<usize>() * dimensions.len();
    let ndir = directions.len();
    let kinds: Vec<bool> = directions.iter().map(|d| d.kind == "field").collect();

    let prepare = |field: &PrimeField, sign: ISign| -> Result<Evaluator, MatchingError> {
        let mut mats = Vec::new();
        let mut rhs = Vec::new();
        let mut all_blocks = Vec::new();
        for &d in dimensions {
            let fp = ctx.fingerprinter(field, d, sign)?;
            let blocks = ctx.blocks(&fp, &layout, 11, false)?;
            mats.push(ctx.rows(&fp, &efuncs, &blocks)?);
            rhs.push(data_rows(ctx, data, &pole, &fp, &blocks)?);
            all_blocks.push(blocks);
        }
        let a_m = ParametricMatrix::vstack(&mats);
        let r_m = ParametricMatrix::vstack(&rhs);
        let where_ = rows_of(&all_blocks.iter().collect::<Vec<_>>());
        let fp4 = ctx.fingerprinter(field, 4, sign)?;
        let bq = ctx.rows(&fp4, &qimages, &ctx.blocks(&fp4, &counts1, 13, false)?)?;
        let qblocks = ctx.blocks(&fp4, &qlayout, 17, false)?;
        let qm = ctx.rows(&fp4, &q.functionals(), &qblocks)?;
        let dm = ctx.rows(&fp4, &dfuncs, &qblocks)?;
        let field = field.clone();
        let comps = comps.clone();
        let names = names.clone();
        let info = info.clone();
        let kinds = kinds.clone();
        Ok(Box::new(move |point: &[u64]| {
            let f = &field;
            let a = a_m.at(point);
            let r: Vec<u64> = r_m.at(point).iter().map(|row| f.neg(row[0])).collect();
            let c = solve_components(f, &a, &r, &comps, &where_, &names, "singular counterterm")?;
            let cq = &c[..nq];
            let b = bq.at(point);
            if linalg::mat_vec(f, &b, cq).iter().any(|x| *x != 0) {
                return Err(MatchingError::NotClosed);
            }
            let qa = qm.at(point);
            let dmat = dm.at(point);
            let dcols = linalg::transpose(&dmat, ndir);
            let dirs = linalg::solve(f, &qa, &dcols, nq, false).map_err(|_| {
                MatchingError::Layer("the directions are not in the span of Q in D = 4".into())
            })?;
            // dirs[k] = Q coordinates of direction k; as a matrix with columns = directions
            let dirs_rows = linalg::transpose(&dirs, nq);
            if info.borrow().is_none() {
                let rank = linalg::rank(f, &b);
                let ind = linalg::independent_columns(f, &dirs_rows);
                *info.borrow_mut() = Some((rank, ind));
            }
            let ind = info.borrow().as_ref().expect("set").1.clone();
            let sub = linalg::columns(&dirs_rows, &ind);
            let z = linalg::solve(f, &sub, &[cq.to_vec()], ind.len(), false)
                .map_err(|_| MatchingError::NotSpanned)?;
            let mut zz = vec![0; ndir];
            for (k, v) in ind.iter().zip(&z[0]) {
                zz[*k] = if kinds[*k] { f.add(*v, *v) } else { *v };
            }
            let mut out = c;
            out.extend(zz);
            Ok(out)
        }))
    };
    let mut supports = Vec::new();
    for e in elements {
        supports.push(ctx.support(&e.functional)?);
    }
    for d in directions.iter() {
        supports.push(ctx.support(&d.functional)?);
    }
    let named: Vec<(String, Vec<Vec<String>>)> = elements
        .iter()
        .map(|e| (e.name.clone(), e.classes.clone()))
        .chain(directions.iter().map(|d| (d.name.clone(), Vec::new())))
        .collect();
    let polys = ctx
        .reconstruct(prepare, &supports, max_primes)
        .map_err(|e| e.naming_outputs("singular counterterm", &named))?;
    let coefficients: BTreeMap<String, Polynomial> = elements
        .iter()
        .zip(&polys)
        .map(|(e, p)| (e.name.clone(), p.clone()))
        .collect();
    let constants: BTreeMap<String, Polynomial> = directions
        .iter()
        .zip(&polys[elements.len()..])
        .map(|(d, p)| (d.name.clone(), p.clone()))
        .collect();
    let four = q
        .elements
        .iter()
        .map(|e| (e.name.clone(), coefficients[&e.name].clone()))
        .collect();
    let (closure_rank, ind) = info.borrow().clone().expect("evaluated");
    let unmatched = directions
        .iter()
        .enumerate()
        .filter(|(k, _)| !ind.contains(k))
        .map(|(_, d)| d.name.clone())
        .collect();
    let fitted = combine(ctx, elements, &coefficients)?;
    let mut dims: Vec<usize> = dimensions.to_vec();
    dims.extend(check_dimensions.iter().filter(|d| !dimensions.contains(d)));
    verify(
        ctx,
        data,
        &[pole],
        -1,
        &fitted,
        &classes0,
        &dims,
        2,
        11,
        max_primes,
        "singular counterterm",
    )?;
    let mut evanescent = BTreeMap::new();
    for e in elements.iter().filter(|e| e.evanescent) {
        let c = &coefficients[&e.name];
        if !c.is_empty() {
            let image = ctx.image("b_d", &e.name, &e.functional)?;
            let closed = crate::orders::certified_zero_in(
                ctx.model,
                &image,
                &ctx.decision_rule,
                Some(ctx.order),
                &ctx.zero_fields(),
            )
            .map_err(|e| MatchingError::Layer(e.to_string()))?;
            evanescent.insert(e.name.clone(), (c.clone(), closed));
        }
    }
    Ok(SingularResult {
        decision_rule: ctx.decision_rule.clone(),
        elements: elements.clone(),
        coefficients,
        four_dimensional: four,
        constants,
        evanescent,
        directions: directions.as_ref().clone(),
        closure_rank,
        fit_rows,
        unmatched_directions: unmatched,
    })
}

impl crate::dirac_basis::MatchDecisions for SingularResult {
    /// [`match_singular`] is the order-1 fit.
    fn decision_order(&self) -> u32 {
        1
    }
    fn zero_decision_counts(&self) -> crate::dirac_basis::ZeroDecisionCounts {
        SingularResult::zero_decision_counts(self)
    }
}

impl SingularResult {
    /// The zero decisions of this result counted by the rule that took them
    /// ([`crate::dirac_basis::count_by_rule`]; the run report's count).
    #[must_use]
    pub fn zero_decisions(&self) -> BTreeMap<String, usize> {
        crate::dirac_basis::count_by_rule(self.evanescent.values().map(|(_, d)| d))
    }

    /// The zero decisions of this result as the run record writes them
    /// ([`crate::store::OrderStore::set_zero_decisions`]).
    #[must_use]
    pub fn zero_decision_counts(&self) -> crate::dirac_basis::ZeroDecisionCounts {
        crate::dirac_basis::ZeroDecisionCounts::of(
            &self.decision_rule,
            self.evanescent.iter().map(|(n, (_, d))| (n.as_str(), d)),
        )
    }

    /// `C` as a local functional (d-dimensional, symbolic in the free parameters).
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn functional(&self, ctx: &OrderContext) -> Result<LocalFunctional, MatchingError> {
        combine(ctx, &self.elements, &self.coefficients)
    }

    /// The four-dimensional limit `sum c_alpha Q_alpha`.
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn four_dimensional_functional(
        &self,
        ctx: &OrderContext,
    ) -> Result<LocalFunctional, MatchingError> {
        combine(ctx, &ctx.q().elements, &self.four_dimensional)
    }

    /// The renormalisation constants as flavour tensors ([`constant_matrices`]).
    pub fn matrices(&self) -> BTreeMap<String, BTreeMap<String, Polynomial>> {
        constant_matrices(&self.directions, &self.constants)
    }
}

fn structure_key(st: Option<&Structure>) -> String {
    match st {
        Some(s) if s.degree() > 0 => s.to_string(),
        _ => "1".into(),
    }
}

/// The renormalisation constants as flavour tensors: `{constant: {structure:
/// coefficient}}` with `constant = sum_W coefficient_W W` (`Z[f]` the
/// hermitian `delta Z_f`, `d[y]` the complex `delta y` of a matrix, `d[p]` a
/// scalar parameter with its trace copies); keys `str(W)` (`"1"` for the
/// trivial structure).
pub fn constant_matrices(
    directions: &[Direction],
    constants: &BTreeMap<String, Polynomial>,
) -> BTreeMap<String, BTreeMap<String, Polynomial>> {
    let half = Rational::new(1, 2);
    let zero = Rational::from(0);
    let one = Rational::from(1);
    let mut acc: BTreeMap<String, BTreeMap<String, Polynomial>> = BTreeMap::new();
    let add = |acc: &mut BTreeMap<String, BTreeMap<String, Polynomial>>,
               constant: &str,
               key: String,
               poly: &Polynomial,
               fre: &Rational,
               fim: &Rational| {
        let target = acc
            .entry(constant.to_owned())
            .or_default()
            .entry(key)
            .or_default();
        for (e, c) in poly {
            let re = &c.re * fre - &c.im * fim;
            let im = &c.re * fim + &c.im * fre;
            let old = target.entry(e.clone()).or_insert(GaussianRational {
                re: Rational::from(0),
                im: Rational::from(0),
            });
            old.re = &old.re + &re;
            old.im = &old.im + &im;
        }
    };
    let empty = Polynomial::new();
    for d in directions {
        acc.entry(d.constant.clone()).or_default();
        let poly = constants.get(&d.name).unwrap_or(&empty);
        let w = d.structure.as_ref();
        let (re, im) = if d.part == 1 {
            (&one, &zero)
        } else {
            (&zero, &one)
        };
        let split = match w {
            Some(w) if d.kind != "parameter" && &w.conjugate() != w => Some(w),
            _ => None,
        };
        if let Some(w) = split {
            let wd = w.conjugate();
            if d.part == 1 {
                add(
                    &mut acc,
                    &d.constant,
                    structure_key(Some(w)),
                    poly,
                    &half,
                    &zero,
                );
                add(
                    &mut acc,
                    &d.constant,
                    structure_key(Some(&wd)),
                    poly,
                    &half,
                    &zero,
                );
            } else {
                let mhalf = -half.clone();
                add(
                    &mut acc,
                    &d.constant,
                    structure_key(Some(w)),
                    poly,
                    &zero,
                    &half,
                );
                add(
                    &mut acc,
                    &d.constant,
                    structure_key(Some(&wd)),
                    poly,
                    &zero,
                    &mhalf,
                );
            }
        } else {
            add(&mut acc, &d.constant, structure_key(w), poly, re, im);
        }
    }
    acc.into_iter()
        .map(|(k, per)| {
            let per = per
                .into_iter()
                .filter_map(|(key, poly)| {
                    let clean: Polynomial =
                        poly.into_iter().filter(|(_, c)| !c.is_zero()).collect();
                    (!clean.is_empty()).then_some((key, clean))
                })
                .collect();
            (k, per)
        })
        .collect()
}

fn scaled(
    singular: &SingularResult,
    prefix: &str,
    factor: i64,
) -> BTreeMap<String, BTreeMap<String, Polynomial>> {
    let f = Rational::from(factor);
    singular
        .matrices()
        .into_iter()
        .filter(|(name, _)| name.starts_with(prefix))
        .map(|(name, per)| {
            let short = name[2..name.len() - 1].to_owned();
            let per = per
                .into_iter()
                .map(|(k, poly)| {
                    (
                        k,
                        poly.into_iter()
                            .map(|(e, c)| {
                                (
                                    e,
                                    GaussianRational {
                                        re: &c.re * &f,
                                        im: &c.im * &f,
                                    },
                                )
                            })
                            .collect(),
                    )
                })
                .collect();
            (short, per)
        })
        .collect()
}

/// `beta_p = mu dp/dmu` at order `l` in units of `(1/(16 pi^2))^l`: `2 l delta
/// p`, per parameter as a flavour tensor.
pub fn beta_functions(
    singular: &SingularResult,
    order: u32,
) -> BTreeMap<String, BTreeMap<String, Polynomial>> {
    scaled(singular, "d[", 2 * i64::from(order))
}

/// `gamma_Phi = (1/2) mu d ln Z_Phi / d mu` at order `l`: `-l delta Z_Phi`.
pub fn anomalous_dimensions(
    singular: &SingularResult,
    order: u32,
) -> BTreeMap<String, BTreeMap<String, Polynomial>> {
    scaled(singular, "Z[", -i64::from(order))
}

// ============================================================================================ breaking

/// The part of `X` outside `b(span Q)` at the analysis point.
#[derive(Clone, Debug)]
pub struct AnomalyReport {
    /// The `N` monomials that complete `b(span Q)` to `span N`.
    pub complement: Vec<String>,
    /// The components of `X` along them (all zero iff `X` is `b`-exact).
    pub coefficients: Vec<u64>,
    /// `rank b(span Q)`.
    pub image_rank: usize,
}

impl AnomalyReport {
    /// True if a component is non-zero.
    pub fn anomalous(&self) -> bool {
        self.coefficients.iter().any(|c| *c != 0)
    }

    /// The non-zero components.
    pub fn components(&self) -> BTreeMap<String, u64> {
        self.complement
            .iter()
            .zip(&self.coefficients)
            .filter(|(_, c)| **c != 0)
            .map(|(n, c)| (n.clone(), *c))
            .collect()
    }
}

/// `X_l = sum_beta x_beta N_beta` at the analysis point (`coordinates`),
/// optionally reconstructed (`polynomials`); `closed`: `b X = 0` on every
/// ghost-number-2 class that `b N` reaches.
#[derive(Clone, Debug)]
pub struct BreakingResult {
    /// The coordinates over the default prime at the analysis point.
    pub coordinates: Vec<u64>,
    /// `b X = 0`.
    pub closed: bool,
    /// The rows of the closure test.
    pub closure_rows: usize,
    /// The anomaly analysis.
    pub anomaly: AnomalyReport,
    /// The reconstructed coordinates (complex polynomials).
    pub polynomials: Option<BTreeMap<String, Polynomial>>,
}

fn breaking_rows(
    ctx: &OrderContext,
    data: &dyn ClassData,
    fp: &Fingerprinter,
) -> Result<(Blocks, ParametricMatrix, ParametricMatrix), MatchingError> {
    let n = ctx.n()?;
    let classes1 = ctx.classes(1)?;
    let layout = counts(&n.elements, &classes1, ctx.margin);
    let blocks = ctx.blocks(fp, &layout, 23, true)?;
    let nm = ctx.rows(fp, &n.functionals(), &blocks)?;
    let xr = data_rows(ctx, data, &Readout::finite(), fp, &blocks)?;
    Ok((blocks, nm, xr))
}

/// `X_l` in the basis `N` (`D = 4`, physical samples; the oracle's layout,
/// per component, unique), the consistency condition `b X = 0` on two samples
/// of every ghost-number-2 class that `b N` reaches, and the anomaly
/// analysis; `reconstruct_coordinates`: the coordinates as complex
/// polynomials (and verified on independent samples in `D = 4`).
///
/// # Errors
///
/// [`MatchingError`] for data outside the span or a kernel; the layers below.
pub fn match_breaking(
    ctx: &OrderContext,
    data: &dyn ClassData,
    reconstruct_coordinates: bool,
    max_primes: usize,
) -> Result<BreakingResult, MatchingError> {
    check_units(ctx, data)?;
    let nb = ctx.n()?;
    let classes1 = ctx.classes(1)?;
    let comps = components(&nb.elements, &classes1);
    let names = nb.names();
    let (x, closed, closure_rows, anomaly) = if ctx.model.is_symbolic() {
        // In the decision fields on the sm_ng path: the closure `b X = 0` and the anomaly decided in every field
        // of the one function, agreeing (closed, the closure rows, the complement, which components are not
        // zero, the image rank; boundary sm_ng.restoring_certificate), the producer the analysis' primes
        let per = crate::exact::in_decision(|| {
            crate::exact::decision_fields()
                .iter()
                .map(|df| breaking_in(ctx, data, &df.field))
                .collect::<Result<Vec<_>, _>>()
        })?;
        let outcomes: Vec<BreakingOutcome<'_>> = per
            .iter()
            .map(|(_, closed, rows, a)| {
                (
                    *closed,
                    *rows,
                    &a.complement,
                    a.coefficients.iter().map(|c| *c != 0).collect(),
                    a.image_rank,
                )
            })
            .collect();
        crate::ng_cert::agreed(
            crate::ng_cert::Boundary::RestoringCertificate,
            &crate::ng_cert::producer_in(ctx, max_primes)?,
            &outcomes,
        )
        .map_err(|e| MatchingError::Layer(format!("the breaking's closure and anomaly: {e}")))?;
        per.into_iter().next().expect("the fields of the one function")
    } else {
        breaking_in(ctx, data, &ctx.prime(0)?)?
    };
    let polynomials = if reconstruct_coordinates {
        let prepare = |f: &PrimeField, sign: ISign| -> Result<Evaluator, MatchingError> {
            let fpp = ctx.fingerprinter(f, 4, sign)?;
            let (bl, nmm, xrr) = breaking_rows(ctx, data, &fpp)?;
            let w = rows_of(&[&bl]);
            let f = f.clone();
            let comps = comps.clone();
            let names = names.clone();
            Ok(Box::new(move |pt: &[u64]| {
                let a = nmm.at(pt);
                let x: Vec<u64> = xrr.at(pt).iter().map(|r| r[0]).collect();
                solve_components(&f, &a, &x, &comps, &w, &names, "breaking")
            }))
        };
        let mut supports = Vec::new();
        for e in &nb.elements {
            supports.push(ctx.support(&e.functional)?);
        }
        let named: Vec<(String, Vec<Vec<String>>)> = nb
            .elements
            .iter()
            .map(|e| (e.name.clone(), e.classes.clone()))
            .collect();
        let polys = ctx
            .reconstruct_with(prepare, &supports, max_primes, true)
            .map_err(|e| e.naming_outputs("breaking", &named))?;
        let out: BTreeMap<String, Polynomial> = names.iter().cloned().zip(polys).collect();
        let fitted = combine(ctx, &nb.elements, &out)?;
        verify_physical(ctx, data, &fitted, &classes1, max_primes, "breaking")?;
        Some(out)
    } else {
        None
    };
    Ok(BreakingResult {
        coordinates: x,
        closed,
        closure_rows,
        anomaly,
        polynomials,
    })
}

/// What the fields of the one function must agree on in [`match_breaking`] on a model with a symbolic multiplicity:
/// whether `b X = 0`, the number of closure rows, the complement, which anomaly components are not zero, the image
/// rank.
type BreakingOutcome<'a> = (bool, usize, &'a Vec<String>, Vec<bool>, usize);

/// The analysis of [`match_breaking`] in one field: the coordinates of `X` on `N`, whether `b X = 0` on the
/// closure rows, their number, and the anomaly.
fn breaking_in(
    ctx: &OrderContext,
    data: &dyn ClassData,
    field: &PrimeField,
) -> Result<(Vec<u64>, bool, usize, AnomalyReport), MatchingError> {
    let field = field.clone();
    let fp = ctx.fingerprinter(&field, 4, ISign::Plus)?;
    let nb = ctx.n()?;
    let q = ctx.q();
    let classes1 = ctx.classes(1)?;
    let comps = components(&nb.elements, &classes1);
    let names = nb.names();
    let (blocks, nm, xr) = breaking_rows(ctx, data, &fp)?;
    let point = if ctx.space.is_empty() {
        Vec::new()
    } else {
        ctx.space.random_points(&field, 1, ctx.seed + 202).remove(0)
    };
    let where_ = rows_of(&[&blocks]);
    let a = nm.at(&point);
    let xcol: Vec<u64> = xr.at(&point).iter().map(|r| r[0]).collect();
    let x = solve_components(&field, &a, &xcol, &comps, &where_, &names, "breaking")?;
    // closure rows: b N on 2 samples of every ghost-number-2 class it reaches
    let mut bn_images = Vec::new();
    for e in &nb.elements {
        bn_images.push(ctx.image("b", &e.name, &e.functional)?);
    }
    let mut touching: BTreeSet<Vec<String>> = BTreeSet::new();
    for img in &bn_images {
        for c in layer!(img.leg_classes(ctx.model.fields()))? {
            touching.insert(c);
        }
    }
    let ccounts: Vec<(Vec<String>, usize)> = ctx
        .classes(2)?
        .into_iter()
        .filter(|c| touching.contains(c))
        .map(|c| (c, 2))
        .collect();
    let bn = ctx
        .rows(&fp, &bn_images, &ctx.blocks(&fp, &ccounts, 29, false)?)?
        .at(&point);
    let closed = linalg::mat_vec(&field, &bn, &x).iter().all(|v| *v == 0);
    // anomaly: components of x outside b(span Q), in N coordinates
    let qimages = ctx.b_images(q)?;
    let bqm = ctx.rows(&fp, &qimages, &blocks)?.at(&point);
    let bq_cols = linalg::transpose(&bqm, q.len());
    let bq = linalg::solve(&field, &a, &bq_cols, nb.len(), false)
        .map_err(|_| MatchingError::Layer("b Q is not in the span of N".into()))?; // rows: b Q_alpha in N coords
    let rank_q = linalg::rank(&field, &bq);
    let mut stacked = bq.clone();
    for k in 0..nb.len() {
        let mut v = vec![0; nb.len()];
        v[k] = 1;
        stacked.push(v);
    }
    let piv = linalg::independent_columns(&field, &linalg::transpose(&stacked, nb.len()));
    let comp: Vec<usize> = piv
        .iter()
        .filter(|k| **k >= bq.len())
        .map(|k| k - bq.len())
        .collect();
    let mut basis_rows: Vec<Vec<u64>> = bq.clone();
    for k in &comp {
        let mut v = vec![0; nb.len()];
        v[*k] = 1;
        basis_rows.push(v);
    }
    let bt = linalg::transpose(&basis_rows, nb.len());
    let ya = linalg::solve(
        &field,
        &bt,
        std::slice::from_ref(&x),
        basis_rows.len(),
        false,
    )
    .map_err(|_| MatchingError::Layer("X is not in span N".into()))?;
    let acoef = ya[0][bq.len()..].to_vec();
    let anomaly = AnomalyReport {
        complement: comp.iter().map(|k| names[*k].clone()).collect(),
        coefficients: acoef,
        image_rank: rank_q,
    };
    Ok((x, closed, bn.len(), anomaly))
}

/// The breaking fit against the data on independent physical samples in
/// `D = 4` over the verification prime (the breaking is a four-dimensional
/// statement).
/// The values of a readout as vertex functions of the order: `i^(l-1)` times
/// the class data (the factor every fit row carries, [`data_rows`]); every
/// verification compares these with a fitted functional.
///
/// # Errors
///
/// From the provider.
pub fn vertex_values(
    ctx: &OrderContext,
    data: &dyn ClassData,
    readout: &Readout,
    class: &[String],
    fp: &Fingerprinter,
    samples: &Samples,
) -> Result<Vec<u64>, MatchingError> {
    let f = fp.field();
    let phase = vertex_phase(f, fp.representation().i(), ctx.order);
    Ok(data
        .values(readout, class, fp, samples)?
        .into_iter()
        .map(|x| f.mul(x, phase))
        .collect())
}

fn verify_physical(
    ctx: &OrderContext,
    data: &dyn ClassData,
    fitted: &LocalFunctional,
    classes: &[Vec<String>],
    max_primes: usize,
    what: &str,
) -> Result<(), MatchingError> {
    let mut bad = Vec::new();
    if ctx.model.is_symbolic() {
        // In the decision fields on the sm_ng path: the comparison in every field of the one
        // function (boundary sm_ng.fit_verification), the producer the reconstruction's primes
        let producer = crate::ng_cert::producer_in(ctx, max_primes)?;
        for c in classes {
            let equal = crate::ng_cert::decide(
                crate::ng_cert::Boundary::FitVerification,
                &producer,
                |_, field| {
                    let fp = ctx.fingerprinter(field, 4, ISign::Plus)?;
                    let smp = physical_samples(&fp, &layer!(fp.samples(c, 2, 523))?)?;
                    let want = vertex_values(ctx, data, &Readout::finite(), c, &fp, &smp)?;
                    let got = if fitted.is_zero() {
                        vec![0; smp.n()]
                    } else {
                        layer!(fp.functional(fitted, &smp))?
                    };
                    Ok(got == want)
                },
                |e| MatchingError::Layer(format!("the {what} verification on {c:?}: {e}")),
            )?;
            if !equal {
                bad.push(c.clone());
            }
        }
    } else {
        let field = ctx.prime(max_primes)?;
        let fp = ctx.fingerprinter(&field, 4, ISign::Plus)?;
        for c in classes {
            let smp = physical_samples(&fp, &layer!(fp.samples(c, 2, 523))?)?;
            let want = vertex_values(ctx, data, &Readout::finite(), c, &fp, &smp)?;
            let got = if fitted.is_zero() {
                vec![0; smp.n()]
            } else {
                layer!(fp.functional(fitted, &smp))?
            };
            if got != want {
                bad.push(c.clone());
            }
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(MatchingError::Verification {
            what: what.into(),
            dimensions: vec![4],
            classes: bad,
        })
    }
}

/// The ghost number of a class.
///
/// # Errors
///
/// An unknown field.
pub fn ghost_number(model: &Model, class: &[String]) -> Result<i32, MatchingError> {
    let mut g = 0;
    for n in class {
        g += layer!(model.fields().field(n))?.ghost_number;
    }
    Ok(g)
}

#[cfg(test)]
mod linalg_fast_tests {
    use super::linalg::{self, FactoredFullRank};
    use crate::exact::PrimeField;

    fn lcg(state: &mut u64) -> u64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *state
    }

    fn naive_rref(f: &PrimeField, mut rows: Vec<Vec<u64>>, ncols: usize) -> (Vec<Vec<u64>>, Vec<usize>) {
        let p = f.p();
        let mut pivots = Vec::new();
        let mut r0 = 0;
        let m = rows.len();
        for col in 0..ncols {
            if r0 == m {
                break;
            }
            let Some(piv) = (r0..m).find(|r| !rows[*r][col].is_multiple_of(p)) else {
                continue;
            };
            rows.swap(r0, piv);
            let inv = f.inv(rows[r0][col]).unwrap();
            for x in rows[r0].iter_mut() {
                *x = ((*x as u128 * inv as u128) % p as u128) as u64;
            }
            let pivot_row = rows[r0].clone();
            for (r, row) in rows.iter_mut().enumerate() {
                if r == r0 {
                    continue;
                }
                let c = row[col];
                if c != 0 {
                    for (x, y) in row.iter_mut().zip(&pivot_row).skip(col) {
                        if *y != 0 {
                            let prod = ((c as u128 * *y as u128) % p as u128) as u64;
                            *x = if *x >= prod { *x - prod } else { *x + p - prod };
                        }
                    }
                }
            }
            pivots.push(col);
            r0 += 1;
        }
        rows.truncate(r0);
        (rows, pivots)
    }

    #[test]
    fn montgomery_mul_matches_u128_across_primes() {
        // Small primes, production prime, and primes just below 2^63.
        let primes = [
            3u64,
            5,
            7,
            11,
            101,
            65537,
            PrimeField::standard().p(),
            (1u64 << 61) - 1,
            (1u64 << 62) - 57,
            (1u64 << 63) - 25,
            (1u64 << 63) - 165,
        ];
        let mut s = 0x1234_5678_9abc_def0u64;
        for p in primes {
            let f = PrimeField::new(p).unwrap();
            let edge = [0u64, 1, 2, p - 1, p - 2, p / 2];
            for &a in &edge {
                for &b in &edge {
                    let want = ((a as u128 * b as u128) % p as u128) as u64;
                    assert_eq!(f.mul(a, b), want, "p={p} a={a} b={b}");
                    assert_eq!(f.from_mont(f.mont_mul(f.to_mont(a), f.to_mont(b))), want);
                }
            }
            for _ in 0..200 {
                let a = lcg(&mut s) % p;
                let b = lcg(&mut s) % p;
                let want = ((a as u128 * b as u128) % p as u128) as u64;
                assert_eq!(f.mul(a, b), want);
                assert_eq!(f.from_mont(f.mont_mul(f.to_mont(a), f.to_mont(b))), want);
            }
        }
    }

    #[test]
    fn factored_deficient_inconsistent_and_tall_rows_match_solve() {
        // A witness: A = [[0]], b = [1] must report Err(None) (inconsistent), while b = [0] reports
        // Err(Some([0])) (rank-deficient consistent).
        let f = PrimeField::new(7).unwrap();
        let a = vec![vec![0u64]];
        let fac = FactoredFullRank::new(&f, &a, 1);
        assert!(!fac.is_full_rank());
        assert_eq!(fac.solve_unique(&f, &[1]), Err(None));
        assert_eq!(fac.solve_unique(&f, &[0]), Err(Some(vec![0])));

        // Tall rank-deficient matrix with an inconsistent spare row.
        let a_tall = vec![vec![1, 2], vec![2, 4], vec![0, 0]];
        let fac_tall = FactoredFullRank::new(&f, &a_tall, 2);
        assert!(!fac_tall.is_full_rank());
        assert_eq!(fac_tall.solve_unique(&f, &[3, 6, 1]), Err(None));
        assert_eq!(fac_tall.solve_unique(&f, &[3, 5, 0]), Err(None));
        assert_eq!(fac_tall.solve_unique(&f, &[3, 6, 0]), Err(Some(vec![1])));

        // Tall full-rank matrix with an inconsistent unused row.
        let a_full = vec![vec![1, 0], vec![0, 1], vec![1, 1]];
        let fac_full = FactoredFullRank::new(&f, &a_full, 2);
        assert!(fac_full.is_full_rank());
        assert_eq!(fac_full.solve_unique(&f, &[2, 3, 5]), Ok(vec![2, 3]));
        assert_eq!(fac_full.solve_unique(&f, &[2, 3, 4]), Err(None));

        // rref transforms columns at and beyond ncols.
        let aug = vec![vec![2, 1, 5], vec![1, 3, 4]];
        assert_eq!(linalg::rref(&f, aug.clone(), 2), naive_rref(&f, aug, 2));
    }

    #[test]
    #[should_panic(expected = "modulus mismatch")]
    fn factored_rejects_wrong_prime_p3_to_p7() {
        let f3 = PrimeField::new(3).unwrap();
        let f7 = PrimeField::new(7).unwrap();
        let fac = FactoredFullRank::new(&f3, &[vec![1]], 1);
        let _ = fac.solve_unique(&f7, &[1]);
    }

    #[test]
    #[should_panic(expected = "RHS length mismatch")]
    fn factored_rejects_short_rhs() {
        let f = PrimeField::new(7).unwrap();
        let fac = FactoredFullRank::new(&f, &[vec![1], vec![2]], 1);
        let _ = fac.solve_unique(&f, &[1]);
    }

    #[test]
    #[should_panic(expected = "RHS length mismatch")]
    fn factored_rejects_surplus_rhs() {
        let f = PrimeField::new(7).unwrap();
        let fac = FactoredFullRank::new(&f, &[vec![1]], 1);
        let _ = fac.solve_unique(&f, &[1, 2]);
    }

    #[test]
    fn rref_and_factored_full_rank_match_naive() {
        let primes = [101u64, PrimeField::standard().p(), (1u64 << 61) - 1];
        let mut s = 0xfeed_face_cafe_beefu64;
        for p in primes {
            let f = PrimeField::new(p).unwrap();
            for (m, n, density) in [(0, 0, 1), (5, 0, 1), (12, 6, 3), (30, 15, 5), (25, 25, 4), (10, 15, 3)] {
                let mut a = vec![vec![0u64; n]; m];
                for r in 0..m {
                    for c in 0..n {
                        if lcg(&mut s) % 10 < density {
                            a[r][c] = lcg(&mut s) % p;
                        }
                    }
                }
                // Check RREF bit-for-bit identical to naive Gauss-Jordan.
                assert_eq!(linalg::rref(&f, a.clone(), n), naive_rref(&f, a.clone(), n));

                let fac = FactoredFullRank::new(&f, &a, n);
                // Consistent RHS from a known x
                let x_true: Vec<u64> = (0..n).map(|_| lcg(&mut s) % p).collect();
                let b_ok = linalg::mat_vec(&f, &a, &x_true);
                let ref_ok = linalg::solve(&f, &a, std::slice::from_ref(&b_ok), n, true);
                if fac.is_full_rank() {
                    assert_eq!(fac.solve_unique(&f, &b_ok), ref_ok.map(|mut v| v.remove(0)));
                    // Inconsistent RHS (perturb one row if overdetermined)
                    if m > n {
                        let mut b_bad = b_ok.clone();
                        b_bad[0] = f.add(b_bad[0], 1);
                        let ref_bad = linalg::solve(&f, &a, std::slice::from_ref(&b_bad), n, true);
                        assert_eq!(fac.solve_unique(&f, &b_bad), ref_bad.map(|mut v| v.remove(0)));
                    }
                } else {
                    assert!(matches!(ref_ok, Err(Some(_))));
                    assert_eq!(fac.solve_unique(&f, &b_ok), ref_ok.map(|mut v| v.remove(0)));
                }
            }
        }
    }

    #[test]
    fn factored_full_rank_speedup_smoke() {
        let f = PrimeField::standard();
        let p = f.p();
        let (m, n, nrhs) = (400usize, 120usize, 80usize);
        let mut s = 0x9988_7766_5544_3322u64;
        let mut a = vec![vec![0u64; n]; m];
        for i in 0..n {
            a[i][i] = (lcg(&mut s) % (p - 1)) + 1;
        }
        for r in 0..m {
            for _ in 0..6 {
                let c = (lcg(&mut s) as usize) % n;
                a[r][c] = (lcg(&mut s) % (p - 1)) + 1;
            }
        }
        let rhss: Vec<(Vec<u64>, Vec<u64>)> = (0..nrhs)
            .map(|_| {
                let x: Vec<u64> = (0..n).map(|_| lcg(&mut s) % p).collect();
                let b = linalg::mat_vec(&f, &a, &x);
                (x, b)
            })
            .collect();
        let t0 = std::time::Instant::now();
        let fac = FactoredFullRank::new(&f, &a, n);
        assert!(fac.is_full_rank());
        for (x_want, b) in &rhss {
            let x_got = fac.solve_unique(&f, b).unwrap();
            assert_eq!(&x_got, x_want);
        }
        let dt_fac = t0.elapsed();
        let t1 = std::time::Instant::now();
        for (x_want, b) in rhss.iter().take(4) {
            let x_got = linalg::solve(&f, &a, std::slice::from_ref(b), n, true).unwrap();
            assert_eq!(&x_got[0], x_want);
        }
        let dt_rref_est = t1.elapsed() * (nrhs as u32 / 4);
        eprintln!(
            "closing_linalg microbench ({m}x{n}, {nrhs} RHS): factored={dt_fac:?} vs rref_est={dt_rref_est:?}"
        );
    }

    /// Ragged rows wider than `ncols` must be refused uniformly by both `FactoredFullRank::new` and
    /// `linalg::solve`.
    #[test]
    #[should_panic(expected = "FactoredFullRank::new: row 0 length 2 != ncols 1")]
    fn factored_full_rank_rejects_ragged_wide_row() {
        let f = PrimeField::standard();
        let a = vec![vec![1u64, 2u64]];
        let _ = FactoredFullRank::new(&f, &a, 1);
    }

    #[test]
    #[should_panic(expected = "solve: row 0 length 2 != ncols 1")]
    fn solve_rejects_ragged_wide_row() {
        let f = PrimeField::standard();
        let a = vec![vec![1u64, 2u64]];
        let b = vec![vec![3u64]];
        let _ = linalg::solve(&f, &a, &b, 1, true);
    }
}
