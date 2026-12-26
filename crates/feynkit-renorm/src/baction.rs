//! The action of the linearised Slavnov-Taylor operator `b` on the operator
//! bases (port of the oracle's `baction.py`: the table, its rank and kernel,
//! its rational form; and the recognition of null directions before a fit).
//!
//! * [`b_table`]: `b Q_alpha = sum_beta B[alpha, beta] N_beta` over `GF(p)` at
//!   the fingerprinter's parameter values, the rank of the image and the
//!   kernel (the closed directions). The rank is **confirmed on a second prime
//!   and an independent salt**; a disagreement is refused by name.
//! * [`rational_table`]: the table at rational parameter values (for example
//!   unit couplings), real and imaginary parts from the two embeddings of `i`,
//!   certified over several primes (the crate's rule: a rational is certified or
//!   refused).
//! * [`NullDirections`] and [`fit_unique`]: the guard of a fit: the kernel of a
//!   set of rows, and a solve that refuses any fit with a kernel. The four
//!   "null directions" of three families in a layout by the four-dimensional
//!   count (16 rows for the 20 singular elements of `[B B]`) are a shortage of
//!   rows, not relations: with the oracle's fit layout (elements touching
//!   a class + 4) the 603 elements have full rank.
//!
//! `b` is [`Brst::b`] (four-dimensional; statements are fingerprinted in `D =
//! 4`). Images are compared on the rows of the target's layout; a component of
//! an image in a class the target does not cover must vanish (checked on two
//! sample sets) or the table is refused ([`BError::OutsideTarget`]).

use thiserror::Error;

use symbolica::domains::rational::Rational;

use crate::bases::{BasisError, external_classes, fingerprint_columns};
use crate::brst::Brst;
use crate::exact::{ExactError, PrimeField, PrimeSequence, reconstruct_rationals_over};
use crate::fingerprint::{FingerprintError, Fingerprinter, ISign, Value};
use crate::flavour::independent_columns;
use crate::functional::LocalFunctional;
use crate::spec::Model;

/// Columns of residues.
type Columns = Vec<Vec<u64>>;
/// Rows of rationals.
type RationalRows = Vec<Vec<Rational>>;

/// Errors of the `b` table.
#[derive(Debug, Error)]
pub enum BError {
    /// An image is not in the span of the target.
    #[error("b of source {0} is not in the span of the target")]
    NotInSpan(usize),
    /// An image has a component in a class the target does not cover.
    #[error("b of source {0} has a component in the class {1:?}, which the target does not cover")]
    OutsideTarget(usize, Vec<String>),
    /// The rank differs between the two sample sets.
    #[error("rank {first} on the first sample set, {second} on the second")]
    Unconfirmed {
        /// First.
        first: usize,
        /// Second.
        second: usize,
    },
    /// The target is not independent on its rows.
    #[error("the target has rank {rank} of {len} on its rows")]
    DependentTarget {
        /// Rank.
        rank: usize,
        /// Size.
        len: usize,
    },
    /// A fit whose rows leave a kernel: refused (never solved by removing directions).
    #[error("the fit is not unique: {dimension} free direction(s), free columns {free:?}")]
    NotUnique {
        /// Dimension of the kernel.
        dimension: usize,
        /// The free columns of the reduced echelon form (row-dependent, not physical directions).
        free: Vec<String>,
    },
    /// The ghost numbers do not fit.
    #[error("the target must have ghost number one more than the source")]
    GhostNumber,
    /// From the action.
    #[error("action: {0}")]
    Action(String),
    /// From the bases.
    #[error(transparent)]
    Basis(#[from] BasisError),
    /// From the fingerprints.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
    /// From the exact arithmetic.
    #[error(transparent)]
    Exact(#[from] ExactError),
}

/// A named set of functionals with the rows that certify their independence.
#[derive(Clone, Debug)]
pub struct Named {
    /// Names.
    pub names: Vec<String>,
    /// Functionals.
    pub functionals: Vec<LocalFunctional>,
    /// `(class, rows)`.
    pub layout: Vec<(Vec<String>, usize)>,
}

/// `b` of every functional.
///
/// # Errors
///
/// From the BRST operator.
pub fn b_images(
    model: &Model,
    brst: &Brst,
    sources: &[LocalFunctional],
) -> Result<Vec<LocalFunctional>, BError> {
    let b = brst.b().map_err(|e| BError::Action(e.to_string()))?;
    sources
        .iter()
        .map(|f| {
            let d = b
                .apply(model.fields(), f.density())
                .map_err(|e| BError::Action(e.to_string()))?;
            LocalFunctional::integrate(d).map_err(|e| BError::Action(e.to_string()))
        })
        .collect()
}

/// Solves `A X = B` over `GF(p)` (columns of `A` and `B` given); `None` if
/// inconsistent. `A` must have independent columns.
fn solve(f: &PrimeField, a: &[Vec<u64>], b: &[Vec<u64>]) -> Option<Vec<Vec<u64>>> {
    let m = a.first().map_or(0, Vec::len);
    let (na, nb) = (a.len(), b.len());
    // rows of the augmented matrix
    let mut rows: Vec<Vec<u64>> = (0..m)
        .map(|r| {
            a.iter()
                .map(|c| c[r])
                .chain(b.iter().map(|c| c[r]))
                .collect()
        })
        .collect();
    let mut pivots = Vec::new();
    let mut r0 = 0;
    for col in 0..na {
        let Some(p) = (r0..m).find(|r| rows[*r][col] != 0) else {
            continue;
        };
        rows.swap(r0, p);
        let inv = f.inv(rows[r0][col]).ok()?;
        for x in &mut rows[r0] {
            *x = f.mul(*x, inv);
        }
        for r in 0..m {
            if r != r0 && rows[r][col] != 0 {
                let c = rows[r][col];
                let pivot_row = rows[r0].clone();
                for (x, y) in rows[r].iter_mut().zip(&pivot_row) {
                    *x = f.sub(*x, f.mul(c, *y));
                }
            }
        }
        pivots.push(col);
        r0 += 1;
    }
    if pivots.len() != na {
        return None;
    }
    if rows[r0..]
        .iter()
        .any(|row| row[na..].iter().any(|x| *x != 0))
    {
        return None;
    }
    // X[k][beta]: coordinate beta of column k of B
    Some(
        (0..nb)
            .map(|k| (0..na).map(|beta| rows[beta][na + k]).collect())
            .collect(),
    )
}

/// `b` on a ghost-number-`g` basis expressed in a ghost-number-`g + 1` basis.
#[derive(Clone, Debug)]
pub struct BTable {
    /// Source names.
    pub source: Vec<String>,
    /// Target names.
    pub target: Vec<String>,
    /// `matrix[alpha][beta] = B_{alpha beta}` over the prime of the fingerprinter.
    pub matrix: Vec<Vec<u64>>,
    /// The prime.
    pub prime: u64,
    /// Rank of the image (confirmed on the second set).
    pub rank: usize,
    /// The kernel: rows of source coordinates.
    pub kernel: Vec<Vec<u64>>,
}

impl BTable {
    /// The dimension of the kernel.
    pub fn kernel_dimension(&self) -> usize {
        self.kernel.len()
    }
}

/// The null space of the rows `vectors` (each a vector of length `n`):
/// coordinates `c` with `sum_alpha c_alpha vectors[alpha] = 0`.
pub fn nullspace(f: &PrimeField, vectors: &[Vec<u64>]) -> Vec<Vec<u64>> {
    nullspace_free(f, vectors).0
}

/// [`nullspace`] with the free coordinate of every vector (where it is 1 and
/// every other vector is 0).
pub fn nullspace_free(f: &PrimeField, vectors: &[Vec<u64>]) -> (Vec<Vec<u64>>, Vec<usize>) {
    let n = vectors.len();
    let m = vectors.first().map_or(0, Vec::len);
    // row reduce the m x n matrix whose columns are the vectors
    let mut rows: Vec<Vec<u64>> = (0..m)
        .map(|r| vectors.iter().map(|v| v[r]).collect())
        .collect();
    let mut pivots: Vec<usize> = Vec::new();
    let mut r0 = 0;
    for col in 0..n {
        let Some(p) = (r0..m).find(|r| rows[*r][col] != 0) else {
            continue;
        };
        rows.swap(r0, p);
        let inv = f.inv(rows[r0][col]).expect("non-zero");
        for x in &mut rows[r0] {
            *x = f.mul(*x, inv);
        }
        for r in 0..m {
            if r != r0 && rows[r][col] != 0 {
                let c = rows[r][col];
                let pr = rows[r0].clone();
                for (x, y) in rows[r].iter_mut().zip(&pr) {
                    *x = f.sub(*x, f.mul(c, *y));
                }
            }
        }
        pivots.push(col);
        r0 += 1;
    }
    let free: Vec<usize> = (0..n).filter(|c| !pivots.contains(c)).collect();
    let vectors = free
        .iter()
        .map(|&fc| {
            let mut v = vec![0u64; n];
            v[fc] = 1;
            for (k, &pc) in pivots.iter().enumerate() {
                v[pc] = f.neg(rows[k][fc]);
            }
            v
        })
        .collect();
    (vectors, free)
}

fn table_on(
    model: &Model,
    fp: &Fingerprinter,
    target: &Named,
    images: &[LocalFunctional],
    salt: u64,
) -> Result<(Columns, Columns), BError> {
    let base = fingerprint_columns(fp, &target.functionals, &target.layout, salt)?;
    let rank = independent_columns(fp.field(), &base).len();
    if rank != base.len() {
        return Err(BError::DependentTarget {
            rank,
            len: base.len(),
        });
    }
    let rhs = fingerprint_columns(fp, images, &target.layout, salt)?;
    let known: Vec<&Vec<String>> = target.layout.iter().map(|(c, _)| c).collect();
    for (k, f) in images.iter().enumerate() {
        for cls in external_classes(model, f)? {
            let canon = crate::classes::canonical(model, &cls);
            if known.contains(&&canon) {
                continue;
            }
            let samples = fp.samples(&canon, 8, salt ^ 0x0ff5)?;
            if fp.functional(f, &samples)?.iter().any(|x| *x != 0) {
                return Err(BError::OutsideTarget(k, canon));
            }
        }
    }
    let x = solve(fp.field(), &base, &rhs).ok_or_else(|| {
        // name the first image outside the span
        let k = (0..rhs.len())
            .find(|k| solve(fp.field(), &base, &rhs[*k..*k + 1]).is_none())
            .unwrap_or(0);
        BError::NotInSpan(k)
    })?;
    Ok((x, rhs))
}

/// `B` with `b S_alpha = sum_beta B[alpha, beta] T_beta` at the fingerprinter's
/// parameter values, its rank and kernel, the rank confirmed on the second
/// prime with an independent salt.
///
/// # Errors
///
/// [`BError::NotInSpan`], [`BError::OutsideTarget`], [`BError::Unconfirmed`],
/// [`BError::DependentTarget`] and errors of the layers below.
pub fn b_table(
    model: &Model,
    brst: &Brst,
    source: &Named,
    target: &Named,
    fp: &Fingerprinter,
) -> Result<BTable, BError> {
    let images = b_images(model, brst, &source.functionals)?;
    let (matrix, _) = table_on(model, fp, target, &images, 0)?;
    let rank = independent_columns(fp.field(), &matrix).len();
    let fp2 = fp.with_field(PrimeField::second())?;
    let (matrix2, _) = table_on(model, &fp2, target, &images, 0x5a17)?;
    let rank2 = independent_columns(fp2.field(), &matrix2).len();
    if rank != rank2 {
        return Err(BError::Unconfirmed {
            first: rank,
            second: rank2,
        });
    }
    let kernel = nullspace(fp.field(), &matrix);
    Ok(BTable {
        source: source.names.clone(),
        target: target.names.clone(),
        matrix,
        prime: fp.field().p(),
        rank,
        kernel,
    })
}

/// The table at rational parameter values: `(real, imaginary)` parts of every
/// entry `[alpha][beta]`, reconstructed from the two embeddings of `i` over
/// several primes (each value certified on a further prime).
///
/// # Errors
///
/// [`ExactError::Unstable`] when the values do not settle within `max_primes`,
/// and errors of the table.
pub fn rational_table(
    model: &Model,
    brst: &Brst,
    source: &Named,
    target: &Named,
    values: &[(&str, Rational)],
    max_primes: usize,
) -> Result<(RationalRows, RationalRows), BError> {
    let images = b_images(model, brst, &source.functionals)?;
    let (ns, nt) = (source.functionals.len(), target.functionals.len());
    let compute = |field: &PrimeField| -> Result<Vec<u64>, BError> {
        let mut parts = Vec::new();
        for sign in [ISign::Plus, ISign::Minus] {
            let fp = Fingerprinter::new(model, field.clone(), 4)?
                .with_values(values.iter().map(|(k, v)| (*k, Value::Scalar(v.clone()))))?
                .with_i_sign(sign)?;
            parts.push(table_on(model, &fp, target, &images, 0)?.0);
        }
        let mut out = Vec::with_capacity(2 * ns * nt);
        let mut im = Vec::with_capacity(ns * nt);
        for (plus_row, minus_row) in parts[0].iter().zip(&parts[1]) {
            for (plus, minus) in plus_row.iter().zip(minus_row) {
                let (re, i) = field.split_gaussian(*plus, *minus)?;
                out.push(re);
                im.push(i);
            }
        }
        out.extend(im);
        Ok(out)
    };
    let flat = reconstruct_rationals_over(PrimeSequence::standard(), max_primes, compute)?;
    let re = (0..ns)
        .map(|a| flat[a * nt..(a + 1) * nt].to_vec())
        .collect();
    let im = (0..ns)
        .map(|a| flat[ns * nt + a * nt..ns * nt + (a + 1) * nt].to_vec())
        .collect();
    Ok((re, im))
}

// ------------------------------------------------------------------------------------------ null directions

/// The kernel of a set of rows (each a linear form on the coefficients, over
/// `GF(p)`): a basis of the null space with the free column of each vector.
/// A GUARD: a non-empty kernel means the rows do not determine the fit, which
/// must then be refused ([`fit_unique`]). The vectors and their "names" (the
/// free columns of the reduced echelon form) depend on the rows and their
/// samples; they are not physical directions.
#[derive(Clone, Debug)]
pub struct NullDirections {
    /// Basis of the null space (vectors of length `n`).
    pub vectors: Vec<Vec<u64>>,
    /// One coordinate per direction (the pivot that the direction fixes).
    pub pivots: Vec<usize>,
    /// Names (from the coefficient names: `null[<pivot name>]`).
    pub names: Vec<String>,
}

impl NullDirections {
    /// The null directions of the rows (each of length `n = names.len()`).
    pub fn of(f: &PrimeField, rows: &[Vec<u64>], names: &[String]) -> Self {
        let n = names.len();
        // the null space of the row matrix: coordinates c with rows . c = 0
        let columns: Vec<Vec<u64>> = (0..n)
            .map(|j| rows.iter().map(|r| r[j]).collect())
            .collect();
        // pivot of a direction: its free coordinate (value 1, zero in the other directions)
        let (vectors, pivots) = nullspace_free(f, &columns);
        let dir_names = pivots
            .iter()
            .map(|p| format!("null[{}]", names[*p]))
            .collect();
        NullDirections {
            vectors,
            pivots,
            names: dir_names,
        }
    }

    /// Number of directions.
    pub fn len(&self) -> usize {
        self.vectors.len()
    }

    /// True if none.
    pub fn is_empty(&self) -> bool {
        self.vectors.is_empty()
    }
}

/// Solves `rows . x = data` for the coefficients `x` (length `n`) and
/// REFUSES a fit that is not unique: [`BError::NotUnique`] names the columns
/// the rows leave free (the free columns of the reduced echelon form: a
/// property of the rows, not of the physics; with the oracle's row layout,
/// elements touching a class + 4, the three-family singular fit is unique).
/// There is no way to make a non-unique fit succeed by removing directions:
/// that would silently set coefficients to zero.
///
/// # Errors
///
/// [`BError::NotUnique`], or [`BError::NotInSpan`] (index 0) for inconsistent data.
pub fn fit_unique(
    f: &PrimeField,
    rows: &[Vec<u64>],
    data: &[u64],
    names: &[String],
) -> Result<Vec<u64>, BError> {
    let n = rows.first().map_or(0, Vec::len);
    let null = NullDirections::of(f, rows, names);
    if !null.is_empty() {
        return Err(BError::NotUnique {
            dimension: null.len(),
            free: null.pivots.iter().map(|p| names[*p].clone()).collect(),
        });
    }
    let a: Vec<Vec<u64>> = (0..n)
        .map(|j| rows.iter().map(|r| r[j]).collect())
        .collect();
    let x = solve(f, &a, &[data.to_vec()]).ok_or(BError::NotInSpan(0))?;
    Ok(x[0].clone())
}

// ------------------------------------------------------------------------------------------ b_closure, rank without N

/// `b` of every functional and its fingerprints on every leg class of ghost
/// number `g + 1` (rows: the class's structure count times its flavour
/// multiplicity at `order`, plus four): `x` satisfies `b (sum x_k F_k) = 0` iff
/// the columns annihilate it (the consistency condition `b X = 0` stated
/// without a basis of ghost number `g + 1`).
///
/// # Errors
///
/// From the layers below.
pub fn b_closure(
    model: &Model,
    brst: &Brst,
    functionals: &[LocalFunctional],
    ghost_number: i32,
    order: u32,
    fp: &Fingerprinter,
    salt: u64,
) -> Result<(Vec<LocalFunctional>, Columns), BError> {
    let images = b_images(model, brst, functionals)?;
    let layout = ghost_layout(model, ghost_number + 1, order)?;
    let cols = fingerprint_columns(fp, &images, &layout, salt)?;
    Ok((images, cols))
}

/// `(class, structures x flavour multiplicity + 4)` for every leg class of a
/// ghost number at loop order `order` (the matching's row layout).
///
/// # Errors
///
/// From the classes and the flavour layer.
pub fn ghost_layout(
    model: &Model,
    ghost_number: i32,
    order: u32,
) -> Result<Vec<(Vec<String>, usize)>, BError> {
    let set = crate::classes::ClassSet::at_order(model, ghost_number, order)
        .map_err(|e| BError::Action(e.to_string()))?;
    Ok(set
        .classes
        .iter()
        .zip(&set.flavour_multiplicity)
        .map(|(c, m)| {
            (
                c.fields.clone(),
                c.n_structures() as usize * *m as usize + crate::bases::MARGIN,
            )
        })
        .collect())
}

/// The rank of `b` on the span of `functionals` (ghost number `g`), from
/// [`b_closure`] alone (no basis of ghost number `g + 1` needed), confirmed on
/// the second prime with an independent salt. The kernel dimension is
/// `functionals.len() - rank` for independent functionals.
///
/// # Errors
///
/// [`BError::Unconfirmed`] and the layers below.
pub fn b_rank(
    model: &Model,
    brst: &Brst,
    functionals: &[LocalFunctional],
    ghost_number: i32,
    order: u32,
) -> Result<usize, BError> {
    let fp = Fingerprinter::new(model, PrimeField::standard(), 4)?;
    let (images, cols) = b_closure(model, brst, functionals, ghost_number, order, &fp, 31)?;
    let first = independent_columns(fp.field(), &cols).len();
    let fp2 = fp.with_field(PrimeField::second())?;
    let layout = ghost_layout(model, ghost_number + 1, order)?;
    let cols2 = fingerprint_columns(&fp2, &images, &layout, 32)?;
    let second = independent_columns(fp2.field(), &cols2).len();
    if first != second {
        return Err(BError::Unconfirmed { first, second });
    }
    Ok(first)
}

// ------------------------------------------------------------------------------------------ the kernel analysis

/// A derived generator of closed directions.
#[derive(Clone, Debug)]
pub struct Direction {
    /// Its name (`b Y1[...]`, `g dS0/dg`, `phase lambda`, `charge B [...]`, `invariant k`).
    pub name: String,
    /// `exact` (b-exact: Slavnov-Taylor trivial), `coupling`, `phase`, `charge`, `invariant`.
    pub kind: String,
    /// Its `Q` coordinates over the table's prime.
    pub coordinates: Vec<u64>,
    /// Whether `b` annihilates it.
    pub closed: bool,
}

/// The kernel of `b` on `span Q` and its derived description.
#[derive(Clone, Debug)]
pub struct KernelAnalysis {
    /// `dim ker b`.
    pub dimension: usize,
    /// The derived generators.
    pub directions: Vec<Direction>,
    /// Rank of the closed generators accumulated in the order exact, coupling,
    /// phase, charge, invariant.
    pub rank_by_kind: Vec<(String, usize)>,
    /// Kernel directions not spanned by the generators.
    pub remainder: usize,
}

fn coordinates_in(
    model: &Model,
    q: &Named,
    base: &Columns,
    fp: &Fingerprinter,
    f: &LocalFunctional,
) -> Result<Option<Vec<u64>>, BError> {
    let known: Vec<Vec<String>> = q.layout.iter().map(|(c, _)| c.clone()).collect();
    for cls in external_classes(model, f)? {
        let canon = crate::classes::canonical(model, &cls);
        if known.contains(&canon) {
            continue;
        }
        let samples = fp.samples(&canon, 8, 0x0ff5)?;
        if fp.functional(f, &samples)?.iter().any(|x| *x != 0) {
            return Ok(None);
        }
    }
    let rhs = fingerprint_columns(fp, std::slice::from_ref(f), &q.layout, 0)?;
    Ok(solve(fp.field(), base, &rhs).map(|mut x| x.remove(0)))
}

fn map_density(
    model: &Model,
    f: &LocalFunctional,
    map: impl Fn(&symbolica::atom::Atom) -> symbolica::atom::Atom,
) -> Result<LocalFunctional, BError> {
    let d = f
        .density()
        .map_coefficients(model.fields(), map)
        .map_err(|e| BError::Action(e.to_string()))?;
    LocalFunctional::integrate(d).map_err(|e| BError::Action(e.to_string()))
}

/// `p dS0/dp` (a real parameter or coupling `p`).
fn parameter_derivative(
    model: &Model,
    action: &LocalFunctional,
    symbol: symbolica::atom::Symbol,
) -> Result<LocalFunctional, BError> {
    use symbolica::atom::{Atom, AtomCore};
    map_density(model, action, |c| {
        (c.derivative(symbol) * Atom::var(symbol)).expand()
    })
}

/// `y dS/dy + conj(y) dS/dconj(y)` (`phase`: `i (y dS/dy - conj(y) dS/dconj(y))`)
/// for a complex scalar parameter `y`: the direction `y -> y + eps y` along a
/// real or an imaginary `eps`.
fn complex_direction(
    model: &Model,
    action: &LocalFunctional,
    symbol: symbolica::atom::Symbol,
    phase: bool,
) -> Result<LocalFunctional, BError> {
    use symbolica::atom::{Atom, AtomCore, AtomView};
    let z = symbolica::symbol!("feynkit_renorm_p4::zbar");
    let y = Atom::var(symbol);
    let ybar = y.conj();
    map_density(model, action, |c| {
        // conj(y) -> z, differentiate in y and z, z -> conj(y)
        let c = c.replace_map(|view, _, out| {
            if view == ybar.as_view() {
                **out = Atom::var(z);
            }
        });
        let back = |a: Atom| {
            a.replace_map(|view, _, out| {
                if let AtomView::Var(v) = view
                    && v.get_symbol() == z
                {
                    **out = ybar.clone();
                }
            })
        };
        let dy = back(c.derivative(symbol) * &y);
        let dz = back(c.derivative(z) * Atom::var(z));
        if phase {
            (Atom::i() * (dy - dz)).expand()
        } else {
            (dy + dz).expand()
        }
    })
}

/// `i sum_{C < Cbar} (F_C - F_Cbar)` over the pairs of conjugate classes.
fn phase_part(model: &Model, f: &LocalFunctional) -> Result<LocalFunctional, BError> {
    use symbolica::atom::Atom;
    let fields = model.fields();
    let pos = |c: &[String]| {
        c.iter()
            .map(|n| fields.order(n).unwrap_or(usize::MAX))
            .collect::<Vec<_>>()
    };
    let mut total = crate::functional::Density::zero();
    let act = |e: crate::functional::FunctionalError| BError::Action(e.to_string());
    for (cls, part) in f.by_class().map_err(act)? {
        let canon = crate::classes::canonical(model, &cls);
        let cbar = crate::classes::conjugate_fields(model, &canon)
            .map_err(|e| BError::Action(e.to_string()))?;
        if cbar == canon {
            continue;
        }
        let sign = if pos(&canon) < pos(&cbar) { 1 } else { -1 };
        total = &total
            + &part
                .density()
                .scale(fields, &(Atom::i() * Atom::num(sign)))
                .map_err(act)?;
    }
    LocalFunctional::integrate(total).map_err(act)
}

/// The global U(1) symmetries acting by phases on whole matter multiplets:
/// charge vectors (fermions, then complex scalars, in specification order)
/// leaving every Yukawa and potential term invariant (an exact rational null
/// space, certified over several primes).
///
/// # Errors
///
/// From the exact arithmetic.
pub fn global_symmetries(model: &Model) -> Result<Vec<Vec<(String, Rational)>>, BError> {
    let spec = model.spec();
    let names: Vec<String> = spec
        .fermions
        .iter()
        .map(|f| f.name.clone())
        .chain(
            spec.scalars
                .iter()
                .filter(|s| s.complex)
                .map(|s| s.name.clone()),
        )
        .collect();
    let idx = |n: &str| names.iter().position(|x| x == n);
    let mut rows: Vec<Vec<i64>> = Vec::new();
    for y in &spec.yukawas {
        let mut r = vec![0i64; names.len()];
        let fi = model
            .fields()
            .get(&y.scalar)
            .ok_or_else(|| BError::Action(y.scalar.clone()))?;
        let sigma = if fi.kind == crate::fields::FieldKind::Scalar {
            1
        } else {
            -1
        };
        let multiplet = fi.multiplet.clone().unwrap_or_default();
        for (side, sign) in [
            (y.fermion_bar.as_str(), -1),
            (y.fermion.as_str(), 1),
            (multiplet.as_str(), sigma),
        ] {
            if let Some(k) = idx(side) {
                r[k] += sign;
            }
        }
        rows.push(r);
    }
    for t in &spec.potential {
        let mut r = vec![0i64; names.len()];
        for (a, b) in &t.bilinears {
            if let Some(k) = idx(a) {
                r[k] -= 1;
            }
            if let Some(k) = idx(b) {
                r[k] += 1;
            }
        }
        rows.push(r);
    }
    let n = names.len();
    let compute = |field: &PrimeField| -> Result<Vec<u64>, BError> {
        let columns: Vec<Vec<u64>> = (0..n)
            .map(|j| rows.iter().map(|r| field.int(r[j])).collect())
            .collect();
        let (vectors, _) = nullspace_free(field, &columns);
        Ok(vectors.into_iter().flatten().collect())
    };
    let flat = reconstruct_rationals_over(PrimeSequence::standard(), 6, compute)?;
    Ok(flat
        .chunks(n.max(1))
        .filter(|_| n > 0)
        .map(|v| names.iter().cloned().zip(v.iter().cloned()).collect())
        .collect())
}

/// `dS0/d eps` at `eps = 0` for the U(1) charges of the abelian `factor`
/// shifted by `eps q` (the deformation that gauges the global symmetry `q`):
/// the exact three-point difference `(-3 S(0) + 4 S(1) - S(2)) / 2`.
///
/// # Errors
///
/// From the specification and the action.
pub fn charge_deformation(
    model: &Model,
    factor: &str,
    q: &[(String, Rational)],
) -> Result<LocalFunctional, BError> {
    use symbolica::atom::Atom;
    let mut actions = Vec::new();
    for eps in [0i64, 1, 2] {
        let mut spec = model.spec().clone();
        let shift = |name: &str, reps: &mut Vec<(String, crate::groups::Rep)>| {
            let c = q
                .iter()
                .find(|(n, _)| n == name)
                .map(|(_, c)| c.clone())
                .unwrap_or_else(|| Rational::from(0));
            let add = &c * &Rational::from(eps);
            match reps.iter_mut().find(|(f, _)| f == factor) {
                Some((_, crate::groups::Rep::Charge(old))) => *old = &*old + &add,
                Some(_) => {}
                None => reps.push((factor.to_owned(), crate::groups::Rep::Charge(add))),
            }
        };
        for f in &mut spec.fermions {
            let name = f.name.clone();
            shift(&name, &mut f.reps);
        }
        for s in &mut spec.scalars {
            let name = s.name.clone();
            shift(&name, &mut s.reps);
        }
        let deformed = Model::new(spec).map_err(|e| BError::Action(e.to_string()))?;
        let brst = Brst::new(&deformed);
        let action = brst.action().map_err(|e| BError::Action(e.to_string()))?;
        actions.push(action.density().clone());
    }
    let fields = model.fields();
    let act = |e: crate::functional::FunctionalError| BError::Action(e.to_string());
    let sum = &(&actions[0].scale(fields, &Atom::num(-3)).map_err(act)?
        + &actions[1].scale(fields, &Atom::num(4)).map_err(act)?)
        - &actions[2];
    LocalFunctional::integrate(
        sum.scale(fields, &(Atom::num(1) / Atom::num(2)))
            .map_err(act)?,
    )
    .map_err(act)
}

/// The kernel of `b` on `span Q` (the table's source) and its derived
/// generators: `exact` (`b Y` for the ghost-number `-1` basis: the
/// Slavnov-Taylor trivial directions), `coupling` (`p dS0/dp`, and for a
/// complex parameter `y dS/dy + h.c.`), `phase` (their phase parts), `charge`
/// (deformations of the U(1) charges by the global symmetries), `invariant` (the
/// kernel restricted to the elements without ghosts and sources). One family
/// (no flavour matrices) only; the kernel is four-dimensional by construction
/// (`Q` has barred objects only): no direction is evanescent.
///
/// # Errors
///
/// [`BError::Action`] for a model with flavour matrices, and the layers below.
pub fn invariant_directions(
    model: &Model,
    brst: &Brst,
    q: &Named,
    table: &BTable,
    fp: &Fingerprinter,
) -> Result<KernelAnalysis, BError> {
    if !model.flavour_matrices().is_empty() {
        return Err(BError::Action(
            "the kernel analysis with flavour matrices is not ported".into(),
        ));
    }
    let f = fp.field().clone();
    let base = fingerprint_columns(fp, &q.functionals, &q.layout, 0)?;
    let closed = |c: &[u64]| -> bool {
        (0..table.target.len()).all(|beta| {
            (0..c.len()).fold(0, |acc, a| f.add(acc, f.mul(c[a], table.matrix[a][beta]))) == 0
        })
    };
    let mut pending: Vec<(String, String, LocalFunctional)> = Vec::new();
    // b-exact: the ghost-number -1 basis
    let y = crate::bases::operator_basis(model, -1, Some(false), None, fp, 1)?;
    let images = b_images(model, brst, &y.functionals())?;
    for (e, img) in y.elements.iter().zip(images) {
        pending.push((format!("b {}", e.name), "exact".into(), img));
    }
    let action = brst
        .action()
        .map_err(|e| BError::Action(e.to_string()))?
        .clone();
    let mut params: Vec<(String, symbolica::atom::Symbol)> = Vec::new();
    for fac in model.group().factors() {
        let s = crate::functional::coupling(model, fac.name())
            .map_err(|e| BError::Action(e.to_string()))?;
        params.push((fac.coupling().to_owned(), s));
    }
    for p in &model.spec().parameters {
        if p.real {
            params.push((
                p.name.clone(),
                crate::functional::parameter(model, &p.name)
                    .map_err(|e| BError::Action(e.to_string()))?,
            ));
        }
    }
    for (name, s) in &params {
        let d = parameter_derivative(model, &action, *s)?;
        let ph = phase_part(model, &d)?;
        pending.push((format!("{name} dS0/d{name}"), "coupling".into(), d));
        if !ph.is_zero() {
            pending.push((format!("phase {name}"), "phase".into(), ph));
        }
    }
    for p in &model.spec().parameters {
        if !p.real {
            let s = crate::functional::parameter(model, &p.name)
                .map_err(|e| BError::Action(e.to_string()))?;
            pending.push((
                format!("{n} dS0/d{n} + h.c.", n = p.name),
                "coupling".into(),
                complex_direction(model, &action, s, false)?,
            ));
            pending.push((
                format!("i {n} dS0/d{n} + h.c.", n = p.name),
                "phase".into(),
                complex_direction(model, &action, s, true)?,
            ));
        }
    }
    for fac in model.group().factors().iter().filter(|f| f.is_abelian()) {
        for qv in global_symmetries(model)? {
            let label = qv
                .iter()
                .filter(|(_, c)| !c.is_zero())
                .map(|(n, c)| format!("{n}: {c}"))
                .collect::<Vec<_>>()
                .join(", ");
            pending.push((
                format!("charge {} [{label}]", fac.name()),
                "charge".into(),
                charge_deformation(model, fac.name(), &qv)?,
            ));
        }
    }
    let mut directions = Vec::new();
    for (name, kind, func) in pending {
        if let Some(c) = coordinates_in(model, q, &base, fp, &func)?
            && c.iter().any(|x| *x != 0)
        {
            let is_closed = closed(&c);
            directions.push(Direction {
                name,
                kind,
                coordinates: c,
                closed: is_closed,
            });
        }
    }
    // invariant: the kernel restricted to the elements without ghosts and sources
    let plain: Vec<usize> = (0..q.functionals.len())
        .filter(|k| {
            q.functionals[*k]
                .leg_classes(model.fields())
                .is_ok_and(|cs| {
                    cs.iter().flatten().all(|n| {
                        model
                            .fields()
                            .get(n)
                            .is_some_and(|fi| fi.ghost_number == 0 && !fi.is_source())
                    })
                })
        })
        .collect();
    let sub: Vec<Vec<u64>> = plain.iter().map(|k| table.matrix[*k].clone()).collect();
    for (i, v) in nullspace(&f, &sub).into_iter().enumerate() {
        let mut c = vec![0u64; q.functionals.len()];
        for (j, k) in plain.iter().enumerate() {
            c[*k] = v[j];
        }
        directions.push(Direction {
            name: format!("invariant {}", i + 1),
            kind: "invariant".into(),
            coordinates: c,
            closed: true,
        });
    }
    let mut rank_by_kind = Vec::new();
    let mut rows: Vec<Vec<u64>> = Vec::new();
    for kind in ["exact", "coupling", "phase", "charge", "invariant"] {
        rows.extend(
            directions
                .iter()
                .filter(|d| d.kind == kind && d.closed)
                .map(|d| d.coordinates.clone()),
        );
        rank_by_kind.push((kind.to_owned(), independent_columns(&f, &rows).len()));
    }
    let spanned = rank_by_kind.last().map_or(0, |x| x.1);
    Ok(KernelAnalysis {
        dimension: table.kernel_dimension(),
        directions,
        rank_by_kind,
        remainder: table.kernel_dimension() - spanned,
    })
}

// ------------------------------------------------------------------------------------------ b_d in d dimensions

/// `b_d F` with its physical part and its evanescent part, in `d` dimensions.
#[derive(Clone, Debug)]
pub struct BdSplit {
    /// `b_d F`.
    pub image: LocalFunctional,
    /// `P b_d F`: the terms without a hatted object (every Lorentz label split).
    pub physical: LocalFunctional,
    /// `Evan b_d F` in HATTED form: every term with a hatted object.
    pub evanescent: LocalFunctional,
}

/// `(b_d F, P b_d F, Evan b_d F)` of a Grassmann-even local functional; `P +
/// Evan = b_d F` exactly (the dimension is kept); for a barred `F` the
/// four-dimensional limit of the physical part is `b F`. The evanescent part
/// is stored hatted. Refuses an odd functional and one with the loop factor.
///
/// # Errors
///
/// [`BError::Action`] for an odd functional or one carrying `pi`, and the layers below.
pub fn bd_split(model: &Model, brst: &Brst, f: &LocalFunctional) -> Result<BdSplit, BError> {
    let fields = model.fields();
    let act = |e: crate::functional::FunctionalError| BError::Action(e.to_string());
    if f.density().parity(fields).map_err(act)? {
        return Err(BError::Action(
            "b_d is split on Grassmann-even functionals".into(),
        ));
    }
    if carries_pi(f.density().expression().as_view()) {
        return Err(BError::Action("strip the loop factor before b_d".into()));
    }
    let raw = brst
        .b_d()
        .map_err(|e| BError::Action(e.to_string()))?
        .apply(fields, f.density())
        .map_err(act)?;
    Ok(BdSplit {
        physical: LocalFunctional::integrate(raw.physical(fields).map_err(act)?).map_err(act)?,
        evanescent: LocalFunctional::integrate(raw.evanescent(fields).map_err(act)?)
            .map_err(act)?,
        image: LocalFunctional::integrate(raw).map_err(act)?,
    })
}

/// A zero decided by the one recorded zero decision of the crate
/// ([`crate::orders::recorded_zero_decision`]): rule 1's dimensions for the
/// object as delivered (from `D = 4, 6, 8` up to `D = 14`), the standard prime
/// confirmed on the second (independent samples), and decided exactly
/// ([`crate::dirac_basis::decide_zero`]: under the interim rule the dimensions
/// decide and the exact reduction cross-checks; a disagreement is refused
/// naming both). The outcome names the rule that decided.
///
/// # Errors
///
/// [`BError::Action`] carrying the refusal of the decision.
pub fn certified_zero(
    model: &Model,
    f: &LocalFunctional,
) -> Result<crate::dirac_basis::ZeroDecision, BError> {
    certified_zero_under(model, f, &crate::dirac_basis::DecisionRule::interim(), None)
}

/// [`certified_zero`] under `rule` at `order` (which of the two decisions
/// decides: [`crate::dirac_basis::decide_zero`]).
///
/// # Errors
///
/// As [`certified_zero`].
pub fn certified_zero_under(
    model: &Model,
    f: &LocalFunctional,
    rule: &crate::dirac_basis::DecisionRule,
    order: Option<u32>,
) -> Result<crate::dirac_basis::ZeroDecision, BError> {
    // the one zero decision of the crate: no second evaluation here
    crate::orders::certified_zero_under(model, f, rule, order)
        .map_err(|e| BError::Action(e.to_string()))
}

/// `(name, b_d element, closed)` for every element of a singular basis;
/// `closed` is [`certified_zero`] (the decision with its rule).
///
/// # Errors
///
/// From [`bd_split`] and [`certified_zero`].
pub fn bd_singular(
    model: &Model,
    brst: &Brst,
    elements: &[(String, LocalFunctional)],
) -> Result<Vec<(String, LocalFunctional, crate::dirac_basis::ZeroDecision)>, BError> {
    let fields = model.fields();
    let act = |e: crate::functional::FunctionalError| BError::Action(e.to_string());
    let bd = brst.b_d().map_err(|e| BError::Action(e.to_string()))?;
    elements
        .iter()
        .map(|(name, f)| {
            let image = LocalFunctional::integrate(bd.apply(fields, f.density()).map_err(act)?)
                .map_err(act)?;
            // the step's fields (orders::step_zero_fields)
            let closed = crate::orders::certified_zero_in(
                model,
                &image,
                &crate::dirac_basis::DecisionRule::interim(),
                None,
                &crate::orders::step_zero_fields(model),
            )
            .map_err(|e| BError::Action(e.to_string()))?;
            Ok((name.clone(), image, closed))
        })
        .collect()
}

/// True if `pi` occurs (the loop factor of a stored counterterm).
fn carries_pi(view: symbolica::atom::AtomView) -> bool {
    use symbolica::atom::{AtomView, Symbol};
    match view {
        AtomView::Var(v) => v.get_symbol() == Symbol::PI,
        AtomView::Fun(f) => f.iter().any(carries_pi),
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            carries_pi(b) || carries_pi(e)
        }
        AtomView::Mul(m) => m.iter().any(carries_pi),
        AtomView::Add(a) => a.iter().any(carries_pi),
        AtomView::Num(_) => false,
    }
}
