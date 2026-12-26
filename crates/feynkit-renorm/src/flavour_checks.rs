//! Run checks of results with flavour matrices, computed on a run's own data
//! (port of the oracle's `flavour_checks.py`, of the flavour part of its
//! `driver.flavour_checks` and of its check "tree model in the mass basis").
//!
//! Nothing here knows the Standard Model: the flavoured multiplets, the
//! flavour matrices (row and column multiplets) and the roles of the legs are
//! read from the model's structure ([`crate::flavour::flavour_role`]).
//!
//! * [`covariance`]: **spurion covariance.** A functional built from the
//!   fields and the flavour matrices by matrix products and traces is
//!   invariant when every flavoured multiplet `f` is rotated by an independent
//!   invertible matrix `A_f` (`GL(N_f)`, the complexification of `U(N_f)`) and
//!   every flavour matrix `y` (rows on `R`, columns on `C`) transforms as a
//!   spurion, `y -> A_R y A_C^-1`, `conj(y) -> A_R^-T conj(y) A_C^T`. Checked as
//!   fingerprints: on every class, the values on samples whose `f`-like legs
//!   carry `A_f e`, `fbar`-like legs `A_f^-T e` and whose per-sample matrices
//!   are rotated ([`rotated_samples`]) equal the values on the original
//!   samples. A transposed Yukawa index, a product on the wrong side or a
//!   flavour pattern that is not a matrix product breaks it. Holds at every
//!   loop order.
//! * [`diagonal_reduction`]: **the family sum (one loop).** On diagonal
//!   flavour matrices `y = diag(y^(1), .., y^(N))` an `N`-family result `F_N`
//!   reduces to the one-generation result `F_1` of the same specification:
//!   on classes with flavoured legs, all on family `k`, `F_N = F_1(y^(k))`
//!   (an open fermion line stays in its family) and `F_N = 0` when the start
//!   legs are on family `k` and the end legs on `k + 1` (no mixing); on
//!   classes without flavoured legs (closed fermion loops sum over the
//!   families) `F_N = sum_k F_1(y^(k))` ([`Bosonic::Sum`], for results whose
//!   every graph of those classes is a closed fermion loop: `X_1`,
//!   `DeltaS^(1)`, its `b_d` image) or only the flavour-dependent part,
//!   `F_N(y) - F_N(0) = sum_k (F_1(y^(k)) - F_1(0))` ([`Bosonic::FlavourPart`],
//!   every one-loop or tree functional: the flavour-free part of a fermion
//!   loop scales with `N`, a bosonic loop does not). **Not an order-general
//!   statement**: from two loops on a graph can carry an open line of family
//!   `k` together with a closed loop of any family (a quark self-energy with
//!   a quark loop in its gluon propagator is `N`-dependent; a Higgs
//!   self-energy inside it gives `y_k^2 sum_j y_j^2`), so neither `F_N =
//!   F_1(y^(k))` nor the additivity holds. [`run_checks`] runs it for the
//!   tree entries at every order and for the loop entries at order 1 only;
//!   at a higher order it records the loop entries as skipped with that
//!   reason. (The part "no family mixing" is not separated out as an
//!   order-general check: on diagonal matrices every product of flavour
//!   matrices and flavour deltas is diagonal, so a functional of this
//!   vocabulary cannot mix families, and no violation can be planted; it can
//!   only fail through a broken reduction, which [`covariance`] already tests.)
//! * [`mass_basis_equivalence`]: **the model in the mass basis.** A model
//!   written in the mass-basis parametrisation (diagonal matrices
//!   `diag(y_1, .., y_N)`, a mixed matrix `V diag(y_1, .., y_N)` with `V` on the
//!   row index) equals the model written with general matrices at that point:
//!   every coupling of every vertex rule of the flavour-basis document, with
//!   `y(i, j) -> V(i, j) y_j` and `conj(y(i, j)) -> conj(V(i, j)) y_j` (`delta_ij`
//!   instead of `V` for a diagonal matrix), equals the coupling of the
//!   mass-basis document at the same colour and Lorentz structure, exactly
//!   (Symbolica), and a rule of the flavour-basis document that the mass-basis
//!   document lacks vanishes there. A rotation applied to one side of a
//!   Yukawa term only (to `y` but not to `conj(y)`, or on the column index)
//!   is caught.
//!
//! Exactness: covariance and reduction are exact fingerprints over `GF(p)`
//! ([`crate::fingerprint`]); the probability of a false pass is that of a
//! false zero of a non-zero polynomial, below `1e-8` per decision. Classes
//! that contain an auxiliary field or an antighost (gauge fixing, flavour
//! free) are not checked, as in the oracle.
//!
//! **Fail closed** (a check that lacks an input refuses): every missing input is
//! refused by name ([`FlavourCheckError`]): a model without flavour
//! matrices, a functional with no class to check, a fixed matrix that cannot
//! be rotated, a reference that is not the one-generation model, a parameter
//! without a value, a store without an entry of the order, a reference
//! store without an entry the run has. Skipping the comparison with the
//! one-generation reference is an explicit [`Reference::Skip`] whose reason
//! is recorded in the result.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::{
    atom::{Atom, AtomCore},
    domains::rational::Rational,
    parser::ParseSettings,
};
use thiserror::Error;

use crate::{
    brst::without_loop_factor,
    exact::{FieldArray, PrimeField, SampleStream},
    fields::FieldKind,
    fingerprint::{FingerprintError, Fingerprinter, Samples, Value, ValueKey},
    flavour::{Role, flavour_role},
    functional::LocalFunctional,
    spec::Model,
    store::OrderStore,
    writer::MassBasis,
};

/// Errors (refusals) of the flavour checks.
#[derive(Debug, Error)]
pub enum FlavourCheckError {
    /// The model has nothing these checks test.
    #[error("flavour checks of {model}: {reason}")]
    NotApplicable {
        /// The model.
        model: String,
        /// Why.
        reason: String,
    },
    /// An input the check needs is missing or unusable.
    #[error("flavour check refused: {0}")]
    Missing(String),
    /// The reference is not the one-generation model of the specification.
    #[error("{reference} is not the one-generation model of {model}: {reasons:?}")]
    Reference {
        /// The model.
        model: String,
        /// The reference.
        reference: String,
        /// The differences.
        reasons: Vec<String>,
    },
    /// A fingerprint error.
    #[error("fingerprint: {0}")]
    Fingerprint(#[from] FingerprintError),
    /// The family sum of a symbolic multiplicity (it would count `N` families).
    #[error(transparent)]
    NumericFlavourTrace(#[from] crate::spec::NumericFlavourTrace),
    /// Any other error of the layers below (functionals, arithmetic, parsing).
    #[error("{0}")]
    Other(String),
    /// A decision of a symbolic model's covariance refused at its boundary (`FieldsDisagree`,
    /// `FieldsOverlap`, ...).
    #[error(transparent)]
    Fields(crate::ng_cert::CertError),
}

fn other(e: impl std::fmt::Display) -> FlavourCheckError {
    FlavourCheckError::Other(e.to_string())
}

/// The outcome of one flavour check on one functional: `classes` tested,
/// `nonzero` of them with a non-zero value, the `failed` classes.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FlavourCheck {
    /// The classes tested.
    pub classes: usize,
    /// The classes with a non-zero value.
    pub nonzero: usize,
    /// The classes where the property fails.
    pub failed: Vec<Vec<String>>,
}

impl FlavourCheck {
    /// No class failed.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::flavour_checks::FlavourCheck;
    ///
    /// assert!(FlavourCheck { classes: 2, nonzero: 1, failed: vec![] }.passed());
    /// ```
    pub fn passed(&self) -> bool {
        self.failed.is_empty()
    }

    /// The oracle's detail: `"<classes> classes (<nonzero> non-zero) <what>"`,
    /// the first failed classes appended.
    fn detail(&self, what: &str) -> String {
        let mut s = format!(
            "{} classes ({} non-zero) {what}",
            self.classes, self.nonzero
        );
        if !self.failed.is_empty() {
            let names: Vec<String> = self.failed.iter().take(5).map(|c| c.join(" ")).collect();
            s.push_str(&format!(
                " [{} failed: {}]",
                self.failed.len(),
                names.join("; ")
            ));
        }
        s
    }
}

/// One check of a run: its name (the oracle's), whether it passed, its
/// detail; `skipped` names the caller's reason when the check was not run.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunCheck {
    /// The name.
    pub name: String,
    /// Passed (`false` when skipped).
    pub passed: bool,
    /// The detail.
    pub detail: String,
    /// The reason given by the caller for not running it.
    pub skipped: Option<String>,
}

/// The leg classes of the functionals, sorted, without the classes that
/// contain an auxiliary field or an antighost.
///
/// # Errors
///
/// From the functionals.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{brst::Brst, flavour_checks::checked_classes, spec::Model};
///
/// let model = Model::builtin("sm")?;
/// let brst = Brst::new(&model);
/// let classes = checked_classes(&model, &[brst.action()?])?;
/// assert!(classes.iter().any(|c| c.contains(&"Q".to_owned())));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn checked_classes(
    model: &Model,
    functionals: &[&LocalFunctional],
) -> Result<Vec<Vec<String>>, FlavourCheckError> {
    let mut out: BTreeSet<Vec<String>> = BTreeSet::new();
    for f in functionals {
        out.extend(f.leg_classes(model.fields()).map_err(other)?);
    }
    Ok(out
        .into_iter()
        .filter(|c| {
            !c.iter().any(|n| {
                model
                    .fields()
                    .get(n)
                    .is_some_and(|i| matches!(i.kind, FieldKind::Auxiliary | FieldKind::Antighost))
            })
        })
        .collect())
}

fn require_flavour(model: &Model) -> Result<(), FlavourCheckError> {
    if model.generations() < 2 || model.flavour_matrices().is_empty() {
        return Err(FlavourCheckError::NotApplicable {
            model: model.name().to_owned(),
            reason: format!(
                "{} generation(s), {} flavour matrices: nothing to rotate or to sum",
                model.generations(),
                model.flavour_matrices().len()
            ),
        });
    }
    Ok(())
}

/// The flavoured multiplet of a leg field (a source: that of its field).
fn multiplet_of(model: &Model, field: &str) -> Result<String, FlavourCheckError> {
    let info = model
        .fields()
        .get(field)
        .ok_or_else(|| FlavourCheckError::Missing(format!("unknown field {field}")))?;
    let m = match (&info.multiplet, &info.source_of) {
        (Some(m), _) => Some(m.clone()),
        (None, Some(of)) => model.fields().get(of).and_then(|i| i.multiplet.clone()),
        _ => None,
    };
    m.ok_or_else(|| FlavourCheckError::Missing(format!("field {field}: no multiplet")))
}

/// A square matrix over `GF(p)`.
type Mat = Vec<Vec<u64>>;

fn identity(n: usize) -> Mat {
    (0..n)
        .map(|i| (0..n).map(|j| u64::from(i == j)).collect())
        .collect()
}

fn transpose(a: &Mat) -> Mat {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| a[j][i]).collect()).collect()
}

fn matmul(f: &PrimeField, a: &Mat, b: &Mat) -> Mat {
    let n = a.len();
    (0..n)
        .map(|i| {
            (0..n)
                .map(|j| (0..n).fold(0, |acc, k| f.add(acc, f.mul(a[i][k], b[k][j]))))
                .collect()
        })
        .collect()
}

/// The inverse (Gauss-Jordan), `None` when singular.
fn inverse(f: &PrimeField, a: &Mat) -> Option<Mat> {
    let n = a.len();
    let mut m: Vec<Vec<u64>> = a
        .iter()
        .zip(identity(n))
        .map(|(r, e)| r.iter().copied().chain(e).collect())
        .collect();
    for col in 0..n {
        let piv = (col..n).find(|&r| m[r][col] != 0)?;
        m.swap(col, piv);
        let inv = f.inv(m[col][col]).ok()?;
        for x in m[col].iter_mut() {
            *x = f.mul(*x, inv);
        }
        for r in 0..n {
            if r != col && m[r][col] != 0 {
                let c = m[r][col];
                let row = m[col].clone();
                for (x, y) in m[r].iter_mut().zip(row) {
                    *x = f.sub(*x, f.mul(c, y));
                }
            }
        }
    }
    Some(m.into_iter().map(|r| r[n..].to_vec()).collect())
}

/// Deterministic random invertible `(N, N)` matrices over the field, one per
/// flavoured multiplet of the model (entries uniform in `1..p`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, flavour_checks::random_rotations, spec::Model};
///
/// let model = Model::builtin("sm")?;
/// let r = random_rotations(&model, &PrimeField::standard(), 3);
/// assert_eq!(r.len(), 5); // Q, U, D, L, E
/// assert_eq!(r["Q"].len(), 3);
/// assert_eq!(r, random_rotations(&model, &PrimeField::standard(), 3));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn random_rotations(model: &Model, field: &PrimeField, seed: u64) -> BTreeMap<String, Mat> {
    let n = model.generations();
    let p = field.p();
    let mut out = BTreeMap::new();
    for (k, m) in model.flavoured_multiplets().into_iter().enumerate() {
        let mut stream = SampleStream::new(&[seed, p, 0x524f_5441_5445, k as u64]);
        loop {
            let a: Mat = (0..n)
                .map(|_| (0..n).map(|_| 1 + stream.next_word() % (p - 1)).collect())
                .collect();
            if inverse(field, &a).is_some() {
                out.insert(m.to_owned(), a);
                break;
            }
        }
    }
    out
}

/// The momenta of samples as `[sample][leg][mu]`.
fn momenta_of(samples: &Samples) -> Vec<Vec<Vec<u64>>> {
    (0..samples.n())
        .map(|s| {
            samples
                .legs()
                .iter()
                .map(|leg| {
                    let m = &samples.momenta()[&leg.momentum];
                    let d = m.shape()[1];
                    (0..d).map(|mu| m.get(&[s, mu])).collect()
                })
                .collect()
        })
        .collect()
}

/// `pol` with its last (flavour) slot contracted with `a`: `new[.., i] = sum_j pol[.., j] a[i][j]`.
fn rotate_last(f: &PrimeField, pol: &FieldArray, a: &Mat) -> FieldArray {
    let shape = pol.shape().to_vec();
    let nf = *shape.last().expect("a flavour slot");
    let data = pol.data();
    let mut out = vec![0; data.len()];
    for (chunk, target) in data.chunks(nf).zip(out.chunks_mut(nf)) {
        for (i, t) in target.iter_mut().enumerate() {
            *t = (0..nf).fold(0, |acc, j| f.add(acc, f.mul(chunk[j], a[i][j])));
        }
    }
    FieldArray::from_data(&shape, out).expect("shape")
}

/// The flavour-matrix value keys of the model with their real flag.
fn matrix_keys(
    fp: &Fingerprinter,
    model: &Model,
) -> Result<Vec<(String, ValueKey, bool)>, FlavourCheckError> {
    let mut out = Vec::new();
    for m in model.flavour_matrices() {
        let real = model
            .spec()
            .parameters
            .iter()
            .any(|p| p.name == m.name && p.real);
        out.push((m.name.clone(), fp.value_key(&m.name)?, false));
        if !real {
            out.push((
                m.name.clone(),
                fp.value_key(&format!("conj:{}", m.name))?,
                true,
            ));
        }
    }
    Ok(out)
}

/// Samples transformed by the spurion rotations `rotations[f]` (identity for
/// an absent multiplet): `f`-like legs `A_f e`, `fbar`-like legs `A_f^-T e`
/// on the flavour slot, per-sample matrices `y -> A_R y A_C^-1`,
/// `conj(y) -> A_R^-T conj(y) A_C^T`. For a covariant functional the
/// fingerprint on the rotated samples equals the one on the original samples.
///
/// # Errors
///
/// A matrix fixed by the fingerprinter's values (it cannot be rotated), a
/// singular rotation, a leg without a multiplet, shapes.
///
/// # Examples
///
/// ```
/// use std::collections::BTreeMap;
/// use feynkit_renorm::{exact::PrimeField, fingerprint::Fingerprinter, flavour_checks::rotated_samples, spec::Model};
///
/// let model = Model::builtin("sm")?;
/// let fp = Fingerprinter::new(&model, PrimeField::standard(), 4)?;
/// let s = fp.samples(&["Ebar", "E", "B"], 2, 0)?;
/// // no rotation: the same data
/// let r = rotated_samples(&fp, &s, &BTreeMap::new())?;
/// assert_eq!(r.polarisations()[1], s.polarisations()[1]);
/// assert_eq!(r.parameters(), s.parameters());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn rotated_samples(
    fp: &Fingerprinter,
    samples: &Samples,
    rotations: &BTreeMap<String, Mat>,
) -> Result<Samples, FlavourCheckError> {
    let model = fp.model();
    let f = fp.field();
    let nf = model.generations();
    let eye = identity(nf);
    let mut inv: BTreeMap<&String, Mat> = BTreeMap::new();
    for (m, a) in rotations {
        if a.len() != nf || a.iter().any(|r| r.len() != nf) {
            return Err(FlavourCheckError::Missing(format!(
                "rotation of {m} is not {nf} x {nf}"
            )));
        }
        let i = inverse(f, a)
            .ok_or_else(|| FlavourCheckError::Missing(format!("rotation of {m} is singular")))?;
        inv.insert(m, i);
    }
    let rot = |m: &str| rotations.get(m).cloned().unwrap_or_else(|| eye.clone());
    let rot_inv = |m: &str| {
        inv.iter()
            .find(|(k, _)| k.as_str() == m)
            .map_or_else(|| eye.clone(), |(_, v)| v.clone())
    };
    let mut pols = Vec::with_capacity(samples.legs().len());
    for (leg, pol) in samples.legs().iter().zip(samples.polarisations()) {
        match flavour_role(model, &leg.field) {
            None => pols.push(pol.clone()),
            Some(role) => {
                let m = multiplet_of(model, &leg.field)?;
                let a = match role {
                    Role::End => rot(&m),
                    Role::Start => transpose(&rot_inv(&m)),
                };
                pols.push(rotate_last(f, pol, &a));
            }
        }
    }
    let mut params = BTreeMap::new();
    let sample_keys = fp.per_sample_matrices();
    for (name, key, conj) in matrix_keys(fp, model)? {
        if !sample_keys.contains(&key) {
            return Err(FlavourCheckError::Missing(format!(
                "the flavour matrix {} is fixed by values and cannot be rotated",
                key.name()
            )));
        }
        let spec = model
            .flavour_matrices()
            .iter()
            .find(|m| m.name == name)
            .expect("a flavour matrix");
        let v = samples.parameters().get(&key).ok_or_else(|| {
            FlavourCheckError::Missing(format!("the samples carry no {}", key.name()))
        })?;
        let (left, right) = if conj {
            (
                transpose(&rot_inv(&spec.row)),
                transpose(&rot(&spec.column)),
            )
        } else {
            (rot(&spec.row), rot_inv(&spec.column))
        };
        let n = samples.n();
        let mut data = Vec::with_capacity(n * nf * nf);
        for s in 0..n {
            let m: Mat = (0..nf)
                .map(|i| (0..nf).map(|j| v.get(&[s, i, j])).collect())
                .collect();
            let r = matmul(f, &matmul(f, &left, &m), &right);
            data.extend(r.into_iter().flatten());
        }
        params.insert(
            key,
            FieldArray::from_data(&[n, nf, nf], data).map_err(other)?,
        );
    }
    let class: Vec<&str> = samples.legs().iter().map(|l| l.field.as_str()).collect();
    let out = fp.explicit_samples(&class, &momenta_of(samples), pols, Some(params))?;
    same_legs(samples, &out)?;
    Ok(out)
}

fn same_legs(a: &Samples, b: &Samples) -> Result<(), FlavourCheckError> {
    let key = |s: &Samples| {
        s.legs()
            .iter()
            .map(|l| (l.field.clone(), l.momentum, l.labels.clone()))
            .collect::<Vec<_>>()
    };
    if key(a) != key(b) {
        return Err(FlavourCheckError::Other(
            "rebuilt samples have other legs than the originals".into(),
        ));
    }
    Ok(())
}

/// Spurion covariance of `functional` (module documentation): one random
/// invertible matrix per flavoured multiplet (seed `seed`), `samples` samples
/// per class (salt `salt`) in dimension `dimension`.
///
/// # Errors
///
/// [`FlavourCheckError::NotApplicable`] for a model without flavour
/// matrices; [`FlavourCheckError::Missing`] for a functional with no class to
/// check or no sample; fingerprint errors.
pub fn covariance(
    model: &Model,
    functional: &LocalFunctional,
    dimension: usize,
    samples: usize,
    seed: u64,
    salt: u64,
) -> Result<FlavourCheck, FlavourCheckError> {
    require_flavour(model)?;
    if samples == 0 {
        return Err(FlavourCheckError::Missing("zero samples per class".into()));
    }
    if model.is_symbolic() {
        return covariance_in_fields(model, functional, dimension, samples, seed, salt);
    }
    let fp = Fingerprinter::new(model, PrimeField::standard(), dimension)?.with_seed(seed)?;
    let rotations = random_rotations(model, fp.field(), seed);
    let classes = checked_classes(model, &[functional])?;
    if classes.is_empty() {
        return Err(FlavourCheckError::Missing(
            "the functional has no class to check".into(),
        ));
    }
    let mut out = FlavourCheck::default();
    for c in classes {
        let smp = fp.samples(&c, samples, salt)?;
        let a = fp.functional(functional, &smp)?;
        let b = fp.functional(functional, &rotated_samples(&fp, &smp, &rotations)?)?;
        out.classes += 1;
        if a.iter().any(|x| *x != 0) {
            out.nonzero += 1;
        }
        if a != b {
            out.failed.push(c);
        }
    }
    Ok(out)
}

/// [`covariance`] of a model with a SYMBOLIC multiplicity (in the decision fields; the boundary
/// `sm_ng.flavour_covariance` of [`crate::ng_cert`]): per class, the functional at the samples and at the rotated
/// samples are compared in every field of [`crate::exact::decision_fields`] (each field with its own samples and
/// rotations from the same seed and salt): equal needs equal in every field, not equal in the first field is final,
/// a disagreement is refused by its name ([`FlavourCheckError::Fields`]). The functional is a value of the step (a
/// store entry, the breaking): its producers stay inside the step's window
/// ([`crate::orders::SYMBOLIC_STEP_PRIMES`]). `nonzero` counts the classes with a non-zero value in the first field
/// (a non-zero modulo a prime is a non-zero).
fn covariance_in_fields(
    model: &Model,
    functional: &LocalFunctional,
    dimension: usize,
    samples: usize,
    seed: u64,
    salt: u64,
) -> Result<FlavourCheck, FlavourCheckError> {
    let mut per_field = Vec::new();
    for f in crate::exact::decision_fields() {
        let fp = Fingerprinter::new(model, f.field.clone(), dimension)?.with_seed(seed)?;
        let rotations = random_rotations(model, fp.field(), seed);
        per_field.push((fp, rotations));
    }
    let classes = checked_classes(model, &[functional])?;
    if classes.is_empty() {
        return Err(FlavourCheckError::Missing(
            "the functional has no class to check".into(),
        ));
    }
    let producer = crate::ng_cert::Producer::Window(crate::orders::SYMBOLIC_STEP_PRIMES);
    let mut out = FlavourCheck::default();
    for c in classes {
        let mut nonzero = false;
        let equal = crate::ng_cert::decide(
            crate::ng_cert::Boundary::FlavourCovariance,
            &producer,
            |i, _| -> Result<bool, FlavourCheckError> {
                let (fp, rotations) = &per_field[i];
                let smp = fp.samples(&c, samples, salt)?;
                let a = fp.functional(functional, &smp)?;
                let b = fp.functional(functional, &rotated_samples(fp, &smp, rotations)?)?;
                if i == 0 {
                    nonzero = a.iter().any(|x| *x != 0);
                }
                Ok(a == b)
            },
            FlavourCheckError::Fields,
        )?;
        out.classes += 1;
        if nonzero {
            out.nonzero += 1;
        }
        if !equal {
            out.failed.push(c);
        }
    }
    Ok(out)
}

/// Why `reference` is not the one-generation model of the specification of
/// `model` (empty if it is): one generation, the same fields, gauge factors
/// and parameters, every flavour matrix a scalar parameter.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{flavour_checks::reference_mismatch, spec::Model};
///
/// let sm = Model::builtin("sm")?;
/// assert!(reference_mismatch(&sm, &Model::builtin("sm_one_family")?).is_empty());
/// assert!(!reference_mismatch(&sm, &sm).is_empty());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn reference_mismatch(model: &Model, reference: &Model) -> Vec<String> {
    let mut out = Vec::new();
    if reference.generations() != 1 {
        out.push(format!(
            "the reference has {} generations",
            reference.generations()
        ));
    }
    let names =
        |m: &Model| -> BTreeSet<String> { m.fields().iter().map(|f| f.name.clone()).collect() };
    let (a, b) = (names(model), names(reference));
    if a != b {
        out.push(format!(
            "fields differ: {:?}",
            a.symmetric_difference(&b).collect::<Vec<_>>()
        ));
    }
    let factors = |m: &Model| -> BTreeSet<(String, String)> {
        m.group()
            .factors()
            .iter()
            .map(|f| (f.name().to_owned(), f.coupling().to_owned()))
            .collect()
    };
    if factors(model) != factors(reference) {
        out.push("gauge factors differ".into());
    }
    let params = |m: &Model| -> BTreeSet<String> {
        m.spec().parameters.iter().map(|p| p.name.clone()).collect()
    };
    let (a, b) = (params(model), params(reference));
    if a != b {
        out.push(format!(
            "parameters differ: {:?}",
            a.symmetric_difference(&b).collect::<Vec<_>>()
        ));
    }
    for y in model.flavour_matrices() {
        if reference.is_matrix(&y.name) {
            out.push(format!("{} is a matrix of the reference", y.name));
        }
    }
    out
}

/// The parameters that need a value in the family checks: every gauge
/// coupling and every parameter that is not a flavour matrix.
fn scalar_names(model: &Model) -> Vec<String> {
    let mut out: Vec<String> = model
        .group()
        .factors()
        .iter()
        .map(|f| f.coupling().to_owned())
        .collect();
    out.extend(
        model
            .spec()
            .parameters
            .iter()
            .filter(|p| !model.is_matrix(&p.name))
            .map(|p| p.name.clone()),
    );
    out.sort();
    out.dedup();
    out
}

fn is_real(model: &Model, name: &str) -> bool {
    model
        .spec()
        .parameters
        .iter()
        .any(|p| p.name == name && p.real)
}

/// The values of the `N`-family fingerprinter: `scalars` and every flavour
/// matrix (and its conjugate) diagonal with entries `families[k][name]`.
fn diagonal_values(
    model: &Model,
    scalars: &BTreeMap<String, i64>,
    families: &[BTreeMap<String, i64>],
) -> Result<Vec<(String, Value)>, FlavourCheckError> {
    let mut out = scalar_values(model, scalars, &[])?;
    let n = families.len();
    for y in model.flavour_matrices() {
        let mut m = vec![vec![Rational::from(0); n]; n];
        for (k, fam) in families.iter().enumerate() {
            let v = fam.get(&y.name).ok_or_else(|| {
                FlavourCheckError::Missing(format!("family {k} has no value of {}", y.name))
            })?;
            m[k][k] = Rational::from(*v);
        }
        if !is_real(model, &y.name) {
            out.push((format!("conj:{}", y.name), Value::Matrix(m.clone())));
        }
        out.push((y.name.clone(), Value::Matrix(m)));
    }
    Ok(out)
}

/// The values of the scalar parameters of `model` from `scalars`, without
/// the names in `exclude` (the flavour parameters of the one-generation
/// reference take the family's values instead).
fn scalar_values(
    model: &Model,
    scalars: &BTreeMap<String, i64>,
    exclude: &[String],
) -> Result<Vec<(String, Value)>, FlavourCheckError> {
    let mut out = Vec::new();
    for name in scalar_names(model)
        .into_iter()
        .filter(|n| !exclude.contains(n))
    {
        let v = scalars.get(&name).ok_or_else(|| {
            FlavourCheckError::Missing(format!("no value for the parameter {name}"))
        })?;
        if !is_real(model, &name) && model.spec().parameters.iter().any(|p| p.name == name) {
            out.push((format!("conj:{name}"), Value::Scalar(Rational::from(*v))));
        }
        out.push((name, Value::Scalar(Rational::from(*v))));
    }
    Ok(out)
}

/// The one-generation fingerprinter's values: `scalars` and the family's
/// values of the (scalar) flavour parameters and their conjugates.
fn family_values(
    model: &Model,
    reference: &Model,
    scalars: &BTreeMap<String, i64>,
    family: &BTreeMap<String, i64>,
) -> Result<Vec<(String, Value)>, FlavourCheckError> {
    let matrices: Vec<String> = model
        .flavour_matrices()
        .iter()
        .map(|m| m.name.clone())
        .collect();
    let mut out = scalar_values(reference, scalars, &matrices)?;
    for y in model.flavour_matrices() {
        let v = family
            .get(&y.name)
            .ok_or_else(|| FlavourCheckError::Missing(format!("no value of {}", y.name)))?;
        if !is_real(reference, &y.name) {
            out.push((
                format!("conj:{}", y.name),
                Value::Scalar(Rational::from(*v)),
            ));
        }
        out.push((y.name.clone(), Value::Scalar(Rational::from(*v))));
    }
    Ok(out)
}

fn with_values<'m>(
    fp: &Fingerprinter<'m>,
    values: &[(String, Value)],
) -> Result<Fingerprinter<'m>, FlavourCheckError> {
    Ok(fp.with_values(values.iter().map(|(k, v)| (k.as_str(), v.clone())))?)
}

/// `N`-family samples of the class from polarisations without the flavour
/// slot (`rest[j]`, shape `[n, other slots]` on flavoured legs): `e_start`
/// on the start legs, `e_end` on the end legs.
fn embedded(
    fpn: &Fingerprinter,
    class: &[String],
    momenta: &[Vec<Vec<u64>>],
    rest: &[FieldArray],
    start: usize,
    end: usize,
) -> Result<Samples, FlavourCheckError> {
    let model = fpn.model();
    let nf = model.generations();
    let mut pols = Vec::with_capacity(class.len());
    for (name, pol) in class.iter().zip(rest) {
        match flavour_role(model, name) {
            None => pols.push(pol.clone()),
            Some(role) => {
                let k = if role == Role::Start { start } else { end };
                let mut shape = pol.shape().to_vec();
                shape.push(nf);
                let data = pol
                    .data()
                    .iter()
                    .flat_map(|x| (0..nf).map(move |c| if c == k { *x } else { 0 }))
                    .collect();
                pols.push(FieldArray::from_data(&shape, data).map_err(other)?);
            }
        }
    }
    Ok(fpn.explicit_samples(class, momenta, pols, None)?)
}

/// How the classes without flavoured legs are compared in
/// [`diagonal_reduction`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bosonic {
    /// In full: `F_N = sum_k F_1(y^(k))`.
    Sum,
    /// In their flavour-dependent part:
    /// `F_N(y) - F_N(0) = sum_k (F_1(y^(k)) - F_1(0))`.
    FlavourPart,
}

/// The parameter point of a family check: a value for every gauge coupling
/// and non-matrix parameter (`scalars`) and, per family, a value of every
/// flavour matrix's diagonal entry (`families`, `N` maps).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FamilyPoint {
    /// Scalar values.
    pub scalars: BTreeMap<String, i64>,
    /// Per family: `{matrix: value}`.
    pub families: Vec<BTreeMap<String, i64>>,
}

/// `functional` of `model` on diagonal flavour matrices against
/// `reference_functional` of the one-generation `reference` (module
/// documentation), in dimension `dimension` with `samples` samples per class.
///
/// # Errors
///
/// A reference that is not the one-generation model, a number of families
/// other than the model's, a parameter without a value, no class to check,
/// fingerprint errors.
#[allow(clippy::too_many_arguments)]
pub fn diagonal_reduction(
    model: &Model,
    reference: &Model,
    functional: &LocalFunctional,
    reference_functional: &LocalFunctional,
    point: &FamilyPoint,
    bosonic: Bosonic,
    dimension: usize,
    samples: usize,
    seed: u64,
    salt: u64,
) -> Result<FlavourCheck, FlavourCheckError> {
    require_flavour(model)?;
    model.refuse_flavour_trace(
        "flavour_checks::diagonal_reduction",
        "the sum over the families of a closed fermion loop",
    )?;
    let reasons = reference_mismatch(model, reference);
    if !reasons.is_empty() {
        return Err(FlavourCheckError::Reference {
            model: model.name().to_owned(),
            reference: reference.name().to_owned(),
            reasons,
        });
    }
    let nf = model.generations();
    if point.families.len() != nf {
        return Err(FlavourCheckError::Missing(format!(
            "{} families given, {nf} needed",
            point.families.len()
        )));
    }
    if samples == 0 {
        return Err(FlavourCheckError::Missing("zero samples per class".into()));
    }
    let zero: Vec<BTreeMap<String, i64>> = point
        .families
        .iter()
        .map(|f| f.keys().map(|k| (k.clone(), 0)).collect())
        .collect();
    let field = PrimeField::standard();
    let base_n = Fingerprinter::new(model, field.clone(), dimension)?.with_seed(seed)?;
    let base_1 = Fingerprinter::new(reference, field.clone(), dimension)?.with_seed(seed)?;
    let fpn = with_values(
        &base_n,
        &diagonal_values(model, &point.scalars, &point.families)?,
    )?;
    let fpn0 = with_values(&base_n, &diagonal_values(model, &point.scalars, &zero)?)?;
    let fp1: Vec<Fingerprinter> = point
        .families
        .iter()
        .map(|fam| {
            with_values(
                &base_1,
                &family_values(model, reference, &point.scalars, fam)?,
            )
        })
        .collect::<Result<_, _>>()?;
    let fp10 = with_values(
        &base_1,
        &family_values(model, reference, &point.scalars, &zero[0])?,
    )?;
    let classes = checked_classes(model, &[functional, reference_functional])?;
    if classes.is_empty() {
        return Err(FlavourCheckError::Missing(
            "the functionals have no class to check".into(),
        ));
    }
    let p = field.p();
    let mut out = FlavourCheck::default();
    for c in classes {
        let flavoured = c.iter().any(|n| flavour_role(model, n).is_some());
        let smp = fp1[0].samples(&c, samples, salt)?;
        let moms = momenta_of(&smp);
        let rest = smp.polarisations().to_vec();
        let (ok, nonzero) = if flavoured {
            let mut ok = true;
            let mut nonzero = false;
            for (k, fp) in fp1.iter().enumerate() {
                let got = fpn.functional(functional, &embedded(&fpn, &c, &moms, &rest, k, k)?)?;
                let want = fp.functional(reference_functional, &smp)?;
                let mixed = fpn.functional(
                    functional,
                    &embedded(&fpn, &c, &moms, &rest, k, (k + 1) % nf)?,
                )?;
                ok &= got == want && mixed.iter().all(|x| *x == 0);
                nonzero |= got.iter().any(|x| *x != 0);
            }
            (ok, nonzero)
        } else {
            let emb = embedded(&fpn, &c, &moms, &rest, 0, 0)?;
            let mut got = fpn.functional(functional, &emb)?;
            let mut want = vec![0u64; smp.n()];
            for fp in &fp1 {
                let v = fp.functional(reference_functional, &smp)?;
                for (w, x) in want.iter_mut().zip(v) {
                    *w = field.add(*w, x);
                }
            }
            if bosonic == Bosonic::FlavourPart {
                let emb0 = embedded(&fpn0, &c, &moms, &rest, 0, 0)?;
                let g0 = fpn0.functional(functional, &emb0)?;
                let w0 = fp10.functional(reference_functional, &smp)?;
                let nfp = (nf as u64) % p;
                for (g, x) in got.iter_mut().zip(g0) {
                    *g = field.sub(*g, x);
                }
                for (w, x) in want.iter_mut().zip(w0) {
                    *w = field.sub(*w, field.mul(nfp, x));
                }
            }
            let nonzero = got.iter().any(|x| *x != 0);
            (got == want, nonzero)
        };
        out.classes += 1;
        out.nonzero += usize::from(nonzero);
        if !ok {
            out.failed.push(c);
        }
    }
    Ok(out)
}

/// The reference of the family checks.
#[derive(Clone, Copy, Debug)]
pub enum Reference<'a> {
    /// A finished one-generation run of the same specification: its model,
    /// its store (the entries of the order and the tree entries) and its
    /// breaking `X_l`.
    Run {
        /// The one-generation model.
        model: &'a Model,
        /// Its store.
        store: &'a OrderStore,
        /// Its `X_l`.
        breaking: &'a LocalFunctional,
    },
    /// No comparison with a reference, for the reason given (recorded in
    /// every check that it skips).
    Skip(&'a str),
}

/// Options of [`run_checks`] (the oracle's defaults).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RunOptions {
    /// The seed (covariance with `seed + 3`, the parameter point from
    /// `seed + 11`).
    pub seed: u64,
    /// The dimensions of every check.
    pub dimensions: Vec<usize>,
}

impl Default for RunOptions {
    fn default() -> Self {
        Self {
            seed: 0,
            dimensions: vec![4, 6],
        }
    }
}

/// The parameter points of the family checks of a run: Feynman gauge, every
/// other scalar random in `2..1000`; "one family" (family 0 random, the
/// others zero) and "N families" (every family random), from `seed`.
///
/// # Errors
///
/// [`FlavourCheckError::NumericFlavourTrace`] for a symbolic multiplicity (its
/// flavour dimension is the sampling size, not a number of families).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{flavour_checks::{FlavourCheckError, family_points}, spec::{Model, SamplingSize}};
///
/// let model = Model::builtin("sm")?;
/// let points = family_points(&model, 11)?;
/// assert_eq!(points.len(), 2);
/// assert_eq!(points[0].1.families[1]["y_u"], 0);
/// assert_eq!(points[0].1.scalars["xi"], 1);
/// let symbolic = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 5, margin: 0 })?;
/// assert!(matches!(family_points(&symbolic, 11), Err(FlavourCheckError::NumericFlavourTrace(_))));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn family_points(
    model: &Model,
    seed: u64,
) -> Result<Vec<(String, FamilyPoint)>, FlavourCheckError> {
    model.refuse_flavour_trace(
        "flavour_checks::family_points",
        "a test point of N families (N = the sampling size)",
    )?;
    let mut stream = SampleStream::new(&[seed, 0x4641_4d49_4c59]);
    let mut draw = move || 2 + (stream.next_word() % 998) as i64;
    let xi = match &model.spec().gauge_fixing {
        crate::spec::GaugeParameter::Parameter(name) => Some(name.clone()),
        _ => None,
    };
    let scalars: BTreeMap<String, i64> = scalar_names(model)
        .into_iter()
        .map(|n| {
            let v = if Some(&n) == xi.as_ref() { 1 } else { draw() };
            (n, v)
        })
        .collect();
    let nf = model.generations();
    let matrices: Vec<String> = model
        .flavour_matrices()
        .iter()
        .map(|m| m.name.clone())
        .collect();
    let one: Vec<BTreeMap<String, i64>> = (0..nf)
        .map(|k| {
            matrices
                .iter()
                .map(|y| (y.clone(), if k == 0 { draw() } else { 0 }))
                .collect()
        })
        .collect();
    let all: Vec<BTreeMap<String, i64>> = (0..nf)
        .map(|_| matrices.iter().map(|y| (y.clone(), draw())).collect())
        .collect();
    Ok(vec![
        (
            "one family".into(),
            FamilyPoint {
                scalars: scalars.clone(),
                families: one,
            },
        ),
        (
            format!("{nf} families"),
            FamilyPoint {
                scalars,
                families: all,
            },
        ),
    ])
}

/// The Laurent coefficient `key` of a store entry without its loop factor.
fn unit(
    model: &Model,
    store: &OrderStore,
    name: &str,
    key: crate::store::LaurentKey,
) -> Result<LocalFunctional, FlavourCheckError> {
    let e = store
        .entry(name)
        .ok_or_else(|| FlavourCheckError::Missing(format!("the store has no entry {name}")))?;
    if !e.laurent.contains_key(&key) {
        return Err(FlavourCheckError::Missing(format!(
            "the entry {name} has no key {}",
            crate::store::key_text(key)
        )));
    }
    without_loop_factor(model.fields(), &e.coefficient(key), e.loop_order).map_err(other)
}

/// The flavour checks of order `order` of a run (the oracle's
/// `driver.flavour_checks`, module documentation), on the run's own data:
///
/// * `spurion covariance of <entry>` for every entry of the order (each
///   Laurent coefficient) and of `X<order>`, in every dimension; passed when
///   no class fails and some class is non-zero;
/// * with [`Reference::Run`]: `<entry> on diagonal matrices = sum over the
///   families of the one-generation result` for the tree entries (`S0`,
///   `Delta1`; flavour part of the bosonic classes) and, at order 1, the
///   entries of the order and `X1` (`DeltaS1`, `bd_DeltaS1`, `X1` in full,
///   the others in their flavour part), at both [`family_points`] and in
///   every dimension;
/// * at order `>= 2`, the family sums of the entries of the order and of
///   `X<order>` are recorded as skipped (the family sum is a one-loop
///   property, module documentation); the tree entries are compared.
///
/// With [`Reference::Skip`] the family-sum checks are recorded as skipped
/// with the caller's reason (`passed = false`).
///
/// # Errors
///
/// A model without flavour matrices, a store without an entry of the order,
/// an empty `breaking`, a reference that is not the one-generation model or
/// whose store lacks an entry or key of the run's, and the errors of the
/// checks.
pub fn run_checks(
    model: &Model,
    store: &OrderStore,
    order: u32,
    breaking: &LocalFunctional,
    reference: Reference,
    options: &RunOptions,
) -> Result<Vec<RunCheck>, FlavourCheckError> {
    require_flavour(model)?;
    if order == 0 {
        return Err(FlavourCheckError::Missing(
            "order 0 has no loop entries".into(),
        ));
    }
    if options.dimensions.is_empty() {
        return Err(FlavourCheckError::Missing("no dimension".into()));
    }
    if breaking.is_zero() {
        return Err(FlavourCheckError::Missing(format!(
            "X{order} is empty (not given)"
        )));
    }
    let entries: Vec<(String, crate::store::LaurentKey)> = store
        .entries()
        .iter()
        .filter(|e| e.loop_order == order)
        .flat_map(|e| e.keys().into_iter().map(|k| (e.name.clone(), k)))
        .collect();
    if entries.is_empty() {
        return Err(FlavourCheckError::Missing(format!(
            "the store has no entry of order {order}"
        )));
    }
    match reference {
        Reference::Skip(reason) if reason.trim().is_empty() => {
            return Err(FlavourCheckError::Missing(
                "a skipped reference needs a reason".into(),
            ));
        }
        Reference::Run {
            model: reference_model,
            store: reference_store,
            breaking: reference_breaking,
        } => {
            for e in store
                .entries()
                .iter()
                .filter(|e| e.loop_order == 0 || (order == 1 && e.loop_order == order))
            {
                let r = reference_store.entry(&e.name).ok_or_else(|| {
                    FlavourCheckError::Missing(format!(
                        "the reference store has no entry {}",
                        e.name
                    ))
                })?;
                for k in e.keys() {
                    if !r.laurent.contains_key(&k) {
                        return Err(FlavourCheckError::Missing(format!(
                            "the reference entry {} has no key {}",
                            e.name,
                            crate::store::key_text(k)
                        )));
                    }
                }
            }
            let reasons = reference_mismatch(model, reference_model);
            if !reasons.is_empty() {
                return Err(FlavourCheckError::Reference {
                    model: model.name().to_owned(),
                    reference: reference_model.name().to_owned(),
                    reasons,
                });
            }
            if reference_breaking.is_zero() && order == 1 {
                return Err(FlavourCheckError::Missing(format!(
                    "the reference's X{order} is empty (not given)"
                )));
            }
        }
        Reference::Skip(_) => {}
    }
    let x_name = format!("X{order}");
    let mut checks = Vec::new();
    // spurion covariance
    let mut functionals: Vec<(String, LocalFunctional)> = Vec::new();
    for (name, key) in &entries {
        functionals.push((name.clone(), unit(model, store, name, *key)?));
    }
    functionals.push((x_name.clone(), breaking.clone()));
    for (name, f) in &functionals {
        let mut results = Vec::new();
        for &d in &options.dimensions {
            results.push((d, covariance(model, f, d, 3, options.seed + 3, 5)?));
        }
        let passed =
            results.iter().all(|(_, c)| c.passed()) && results.iter().any(|(_, c)| c.nonzero > 0);
        let mut detail: Vec<String> = results
            .iter()
            .map(|(d, c)| c.detail(&format!("in D = {d}")))
            .collect();
        detail.push(
            "random GL(N_f) rotation of every flavoured multiplet, matrices as spurions".into(),
        );
        checks.push(RunCheck {
            name: format!("spurion covariance of {name}"),
            passed,
            detail: detail.join("; "),
            skipped: None,
        });
    }
    // family sums and no mixing
    let points = family_points(model, options.seed + 11)?;
    let strict: BTreeSet<String> = [
        format!("DeltaS{order}"),
        format!("bd_DeltaS{order}"),
        x_name.clone(),
    ]
    .into_iter()
    .collect();
    let tree: Vec<(String, crate::store::LaurentKey)> = store
        .entries()
        .iter()
        .filter(|e| e.loop_order == 0)
        .flat_map(|e| e.keys().into_iter().map(|k| (e.name.clone(), k)))
        .collect();
    if tree.is_empty() {
        return Err(FlavourCheckError::Missing(
            "the store has no tree entry".into(),
        ));
    }
    let sum_name = |name: &str| {
        format!("{name} on diagonal matrices = sum over the families of the one-generation result")
    };
    // (name, key in the store (None: X), functional, bosonic classes in full)
    let mut summed: Vec<(
        String,
        Option<crate::store::LaurentKey>,
        LocalFunctional,
        bool,
    )> = Vec::new();
    for (name, key) in &tree {
        summed.push((
            name.clone(),
            Some(*key),
            unit(model, store, name, *key)?,
            false,
        ));
    }
    if order == 1 {
        for ((name, key), (_, f)) in entries.iter().zip(&functionals) {
            summed.push((name.clone(), Some(*key), f.clone(), strict.contains(name)));
        }
        summed.push((x_name.clone(), None, breaking.clone(), true));
    } else {
        for (name, _) in &functionals {
            checks.push(RunCheck {
                name: sum_name(name),
                passed: false,
                detail: String::new(),
                skipped: Some(format!(
                    "order {order}: the family sum is a one-loop property (an open line of one family carries closed loops of every family from two loops on)"
                )),
            });
        }
    }
    match reference {
        Reference::Skip(reason) => {
            for (name, _, _, _) in &summed {
                checks.push(RunCheck {
                    name: sum_name(name),
                    passed: false,
                    detail: String::new(),
                    skipped: Some(reason.to_owned()),
                });
            }
        }
        Reference::Run {
            model: reference_model,
            store: reference_store,
            breaking: reference_breaking,
        } => {
            for (name, key, f, full) in &summed {
                let f1 = match key {
                    None => reference_breaking.clone(),
                    Some(key) => unit(reference_model, reference_store, name, *key)?,
                };
                let mode = if *full {
                    Bosonic::Sum
                } else {
                    Bosonic::FlavourPart
                };
                let mut results = Vec::new();
                for &d in &options.dimensions {
                    for (what, point) in &points {
                        results.push((
                            d,
                            what.clone(),
                            diagonal_reduction(
                                model,
                                reference_model,
                                f,
                                &f1,
                                point,
                                mode,
                                d,
                                2,
                                options.seed,
                                9,
                            )?,
                        ));
                    }
                }
                let mut detail = vec![if mode == Bosonic::Sum {
                    "classes without flavoured legs in full".to_owned()
                } else {
                    "classes without flavoured legs in their flavour-dependent part".to_owned()
                }];
                detail.extend(
                    results
                        .iter()
                        .map(|(d, w, c)| c.detail(&format!("(D = {d}, {w})"))),
                );
                detail.push(format!("reference {}", reference_model.name()));
                checks.push(RunCheck {
                    name: sum_name(name),
                    passed: results.iter().all(|(_, _, c)| c.passed()),
                    detail: detail.join("; "),
                    skipped: None,
                });
            }
        }
    }
    Ok(checks)
}

// ------------------------------------------------------------------------------- the mass basis

/// The outcome of [`mass_basis_equivalence`]: rules compared (in both
/// documents), rules of the flavour-basis document absent from the mass
/// basis (each zero there), the rules that differ (named), the number of
/// non-zero couplings compared.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MassBasisCheck {
    /// Rules in both documents.
    pub compared: usize,
    /// Rules only in the flavour basis, each zero at the mass-basis point.
    pub vanishing: usize,
    /// Rules that differ, or rules of the mass basis without a counterpart.
    pub failed: Vec<String>,
    /// Couplings (rule, colour, Lorentz) that are non-zero in the mass basis.
    pub nonzero: usize,
}

impl MassBasisCheck {
    /// Nothing failed and something non-zero was compared.
    pub fn passed(&self) -> bool {
        self.failed.is_empty() && self.nonzero > 0
    }
}

fn is_ident(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// `text` with whole identifiers replaced by `map` and every
/// `complexconjugate(<identifier>)` replaced by `conj_map` first.
fn substitute(
    text: &str,
    map: &BTreeMap<String, String>,
    conj_map: &BTreeMap<String, String>,
) -> String {
    let mut out = String::with_capacity(text.len());
    let chars: Vec<char> = text.chars().collect();
    let mut i = 0;
    const CC: &str = "complexconjugate(";
    while i < chars.len() {
        if !is_ident(chars[i]) || (i > 0 && is_ident(chars[i - 1])) {
            out.push(chars[i]);
            i += 1;
            continue;
        }
        let start = i;
        while i < chars.len() && is_ident(chars[i]) {
            i += 1;
        }
        let word: String = chars[start..i].iter().collect();
        if word == "complexconjugate" && i < chars.len() && chars[i] == '(' {
            let mut j = i + 1;
            while j < chars.len() && is_ident(chars[j]) {
                j += 1;
            }
            let inner: String = chars[i + 1..j].iter().collect();
            if j < chars.len()
                && chars[j] == ')'
                && let Some(rep) = conj_map.get(&inner)
            {
                out.push('(');
                out.push_str(rep);
                out.push(')');
                i = j + 1;
                continue;
            }
            out.push_str(CC.trim_end_matches('('));
            continue;
        }
        match map.get(&word) {
            Some(rep) => {
                out.push('(');
                out.push_str(rep);
                out.push(')');
            }
            None => out.push_str(&word),
        }
    }
    out
}

fn parse_coupling(text: &str) -> Result<Atom, FlavourCheckError> {
    Atom::parse(
        text,
        "feynkit_renorm_model_file",
        ParseSettings::symbolica(),
    )
    .map_err(|e| FlavourCheckError::Other(format!("cannot parse {text:?}: {e}")))
}

/// Per rule name: particles and `{(colour, Lorentz structure): coupling text}`
/// (couplings sharing a key summed).
type RuleCouplings = BTreeMap<String, (Vec<String>, BTreeMap<(String, String), Vec<String>>)>;

fn rule_couplings(doc: &serde_json::Value) -> Result<RuleCouplings, FlavourCheckError> {
    let miss = |what: &str| FlavourCheckError::Missing(format!("the model document has no {what}"));
    let lorentz: BTreeMap<String, String> = doc["lorentz_structures"]
        .as_array()
        .ok_or_else(|| miss("lorentz_structures"))?
        .iter()
        .map(|l| {
            (
                l["name"].as_str().unwrap_or_default().to_owned(),
                l["structure"].as_str().unwrap_or_default().to_owned(),
            )
        })
        .collect();
    let couplings: BTreeMap<String, String> = doc["couplings"]
        .as_array()
        .ok_or_else(|| miss("couplings"))?
        .iter()
        .map(|c| {
            (
                c["name"].as_str().unwrap_or_default().to_owned(),
                c["expression"].as_str().unwrap_or_default().to_owned(),
            )
        })
        .collect();
    let mut out = RuleCouplings::new();
    for r in doc["vertex_rules"]
        .as_array()
        .ok_or_else(|| miss("vertex_rules"))?
    {
        let name = r["name"]
            .as_str()
            .ok_or_else(|| miss("rule name"))?
            .to_owned();
        let particles: Vec<String> = r["particles"]
            .as_array()
            .ok_or_else(|| miss("particles"))?
            .iter()
            .map(|p| p.as_str().unwrap_or_default().to_owned())
            .collect();
        let colours: Vec<String> = r["color_structures"]
            .as_array()
            .ok_or_else(|| miss("color_structures"))?
            .iter()
            .map(|c| c.as_str().unwrap_or_default().to_owned())
            .collect();
        let lorentzes: Vec<String> = r["lorentz_structures"]
            .as_array()
            .ok_or_else(|| miss("lorentz_structures of a rule"))?
            .iter()
            .map(|l| {
                let n = l.as_str().unwrap_or_default();
                lorentz
                    .get(n)
                    .cloned()
                    .ok_or_else(|| FlavourCheckError::Missing(format!("Lorentz structure {n}")))
            })
            .collect::<Result<_, _>>()?;
        let mut map: BTreeMap<(String, String), Vec<String>> = BTreeMap::new();
        let rows = r["couplings"]
            .as_array()
            .ok_or_else(|| miss("couplings of a rule"))?;
        for (i, row) in rows.iter().enumerate() {
            for (j, c) in row.as_array().into_iter().flatten().enumerate() {
                let Some(cname) = c.as_str() else { continue };
                let text = couplings.get(cname).cloned().ok_or_else(|| {
                    FlavourCheckError::Missing(format!("coupling {cname} of rule {name}"))
                })?;
                let key = (
                    colours.get(i).cloned().unwrap_or_default(),
                    lorentzes.get(j).cloned().ok_or_else(|| {
                        FlavourCheckError::Missing(format!("Lorentz index {j} of rule {name}"))
                    })?,
                );
                map.entry(key).or_default().push(text);
            }
        }
        if out.insert(name.clone(), (particles, map)).is_some() {
            return Err(FlavourCheckError::Missing(format!(
                "rule {name} listed twice"
            )));
        }
    }
    Ok(out)
}

/// Per matrix: its entries' UFO names by row and column (`None`: no entry).
type MatrixEntries = BTreeMap<String, Vec<Vec<Option<String>>>>;

/// The UFO names of the entries of the matrices in a document's `flavour`
/// block: `{matrix: [[entry or null]]}`.
fn flavour_entries(doc: &serde_json::Value) -> Result<MatrixEntries, FlavourCheckError> {
    let block = doc
        .get("flavour")
        .or_else(|| doc.pointer("/extensions/hepkit_renorm/flavour"))
        .ok_or_else(|| {
            FlavourCheckError::Missing("the model document has no flavour block".into())
        })?;
    let mut out = BTreeMap::new();
    for m in block["matrices"].as_array().into_iter().flatten() {
        let name = m["name"].as_str().unwrap_or_default().to_owned();
        let rows = m["entries"]
            .as_array()
            .ok_or_else(|| FlavourCheckError::Missing(format!("entries of {name}")))?
            .iter()
            .map(|r| {
                r.as_array()
                    .into_iter()
                    .flatten()
                    .map(|e| e.as_str().map(str::to_owned))
                    .collect()
            })
            .collect();
        out.insert(name, rows);
    }
    Ok(out)
}

/// The written model in the mass basis (`mass`, a format-2 document) against
/// the same model written with general flavour matrices (`flavour`): module
/// documentation. `basis` names the diagonal and mixed matrices; `unitary`
/// the UFO name prefix of the mixing matrix entries (`CKM` gives
/// `CKM_<i>_<j>`), read with the eigenvalue names (`y_d_<k>`) from the mass
/// document's flavour block and parameters.
///
/// # Errors
///
/// Documents without the sections read, a matrix missing from either
/// flavour block, an unparsable coupling.
pub fn mass_basis_equivalence(
    flavour: &serde_json::Value,
    mass: &serde_json::Value,
    basis: &MassBasis,
) -> Result<MassBasisCheck, FlavourCheckError> {
    let fe = flavour_entries(flavour)?;
    let me = flavour_entries(mass)?;
    // the eigenvalue of family k of a matrix: the diagonal entry of a diagonal matrix, the
    // external parameter of the mass document with that matrix's block and code (k, k) otherwise
    let eigen = |name: &str, k: usize| -> Result<String, FlavourCheckError> {
        let block = name.to_uppercase();
        mass["parameters"]
            .as_array()
            .into_iter()
            .flatten()
            .find(|p| {
                p["nature"] == "external"
                    && p["lhablock"].as_str() == Some(block.as_str())
                    && p["lhacode"] == serde_json::json!([k + 1, k + 1])
            })
            .and_then(|p| p["name"].as_str().map(str::to_owned))
            .ok_or_else(|| {
                FlavourCheckError::Missing(format!("no eigenvalue {k} of {name} in the mass basis"))
            })
    };
    let mut map = BTreeMap::new();
    let mut conj = BTreeMap::new();
    let mut mass_internal = BTreeMap::new();
    let names: BTreeSet<&String> = basis
        .diagonal
        .iter()
        .chain(basis.mixed.iter().map(|(y, _)| y))
        .collect();
    for name in names {
        let rows = fe.get(name.as_str()).ok_or_else(|| {
            FlavourCheckError::Missing(format!("{name} is not in the flavour-basis document"))
        })?;
        let mrows = me.get(name.as_str()).ok_or_else(|| {
            FlavourCheckError::Missing(format!("{name} is not in the mass-basis document"))
        })?;
        let unitary = basis.mixed.iter().find(|(y, _)| y == name).map(|(_, v)| v);
        for (i, row) in rows.iter().enumerate() {
            for (j, e) in row.iter().enumerate() {
                let Some(e) = e else {
                    return Err(FlavourCheckError::Missing(format!(
                        "the flavour-basis {name} has no entry ({i}, {j})"
                    )));
                };
                let y = eigen(name, j)?;
                let (v, vb) = match unitary {
                    Some(u) => (
                        format!("{u}_{}_{}*{y}", i + 1, j + 1),
                        format!("complexconjugate({u}_{}_{})*{y}", i + 1, j + 1),
                    ),
                    None if i == j => (y.clone(), y.clone()),
                    None => ("0".to_owned(), "0".to_owned()),
                };
                map.insert(e.clone(), v);
                conj.insert(e.clone(), vb);
                // an internal entry of the mass document is read through its definition
                if let Some(Some(m)) = mrows.get(i).and_then(|r| r.get(j))
                    && let Some(def) = mass["parameters"]
                        .as_array()
                        .into_iter()
                        .flatten()
                        .find(|p| p["name"] == m.as_str() && p["nature"] == "internal")
                        .and_then(|p| p["expression"].as_str())
                {
                    mass_internal.insert(m.clone(), def.to_owned());
                }
            }
        }
    }
    let f_rules = rule_couplings(flavour)?;
    let m_rules = rule_couplings(mass)?;
    let mut out = MassBasisCheck::default();
    let empty = BTreeMap::new();
    let total = |texts: &[String], m: &BTreeMap<String, String>, c: &BTreeMap<String, String>| {
        texts.iter().try_fold(Atom::Zero, |acc, t| {
            Ok::<Atom, FlavourCheckError>(acc + parse_coupling(&substitute(t, m, c))?)
        })
    };
    for (name, (particles, mc)) in &m_rules {
        let Some((fparticles, fc)) = f_rules.get(name) else {
            out.failed
                .push(format!("{name}: no rule of that name in the flavour basis"));
            continue;
        };
        if particles != fparticles {
            out.failed.push(format!("{name}: other particles"));
            continue;
        }
        out.compared += 1;
        let keys: BTreeSet<&(String, String)> = mc.keys().chain(fc.keys()).collect();
        let mut ok = true;
        for key in keys {
            let a = total(
                mc.get(key).map_or(&[][..], Vec::as_slice),
                &mass_internal,
                &empty,
            )?;
            let b = total(fc.get(key).map_or(&[][..], Vec::as_slice), &map, &conj)?;
            if !(&a - &b).expand().is_zero() {
                ok = false;
            }
            if !a.expand().is_zero() {
                out.nonzero += 1;
            }
        }
        if !ok {
            out.failed.push(name.clone());
        }
    }
    for (name, (_, fc)) in &f_rules {
        if m_rules.contains_key(name) {
            continue;
        }
        let mut zero = true;
        for texts in fc.values() {
            if !total(texts, &map, &conj)?.expand().is_zero() {
                zero = false;
            }
        }
        if zero {
            out.vanishing += 1;
        } else {
            out.failed.push(format!(
                "{name}: absent from the mass basis but not zero there"
            ));
        }
    }
    Ok(out)
}
