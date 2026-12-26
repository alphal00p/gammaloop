//! The restoring condition `b DeltaS^(1) = -X_1` with normalisation conditions
//! (port of the oracle's `st_solve` module: report 02_method sec:m-algorithm
//! step 9; 03b sec:normalisation; 04z sec:st-solve).
//!
//! `DeltaS^(1) = (1/(16 pi^2)) sum_alpha r_alpha Q_alpha` over a
//! ghost-number-0 basis. The equation is imposed on fingerprint rows of every
//! ghost-number-1 class (`D = 4`, physical external spinors):
//! `sum_alpha r_alpha V_{b Q_alpha} = -V_{X_1}`. The solution is fixed up to the
//! kernel of `b` (the closed directions); normalisation conditions remove it.
//!
//! # Normalisation conditions (model independent)
//!
//! A condition is a set of linear equations on the coefficients `r` stated for
//! any field content; [`standard_normalisation`] gives the report's
//! (N1)-(N4):
//!
//! * (N1) no pure-matter classes (fields, sources and ghosts vanish);
//! * (N2) per gauge factor the derivative part of the two-point function of
//!   `DeltaS` is longitudinal (no transverse kinetic term), and no transverse
//!   kinetic mixing between two abelian factors;
//! * (N3) per factor no ghost-source two-point term `rhotilde.d omega` and, for
//!   a non-abelian factor, no part of the `(rhotilde, A, omega)` vertex
//!   antisymmetric in the adjoint indices of `A` and `omega`;
//! * (N4) no monomial with the ghost of an abelian factor.
//!
//! Field names come from the field table and the gauge sectors of the BRST
//! operator, never from a naming convention. The conditions are applied in
//! priority order: mode `Full` imposes every equation of a condition when the
//! restoring condition stays solvable; otherwise (with `fallback`) the
//! condition is relaxed to its pivot equations (those that fix the remaining
//! closed directions) plus every further equation that keeps the system
//! solvable, in order, and the relaxation is reported. Mode `Minimal` imposes
//! the pivot equations only.
//!
//! Reported ([`RestoringResult`]): the coefficients (exact polynomials),
//! uniqueness as a rank statement, the existence conditions (`rank b(span Q) -
//! rank b(allowed)`, each located in the classes where its direction leaves
//! `b(allowed)` class by class), the conditions with their applied and relaxed
//! equations. The solution is verified: `b DeltaS + X = 0` on independent
//! physical samples in `D = 4` over a prime that no reconstruction uses.
//!
//! # Existence: what is tested ([`ExistenceOutcome`], [`ExistenceTest`])
//!
//! With `U` the span the conditions allow, a solution EXISTS iff `-X in b(U)`
//! (necessary and sufficient), decided by the rank test `rank b(U) = rank [b(U)
//! | -X]` at the analysis point; `-X in b(span Q)` is NECESSARY for every
//! normalisation. Each existence condition (the component of `-X` along one
//! direction outside `b(U)`) is necessary, all of them together with `-X in
//! b(span Q)` sufficient. Whether `X` vanishes in the classes listed for a
//! condition is an observation ([`ExistenceCondition::x_nonzero_in`]): it is
//! not necessary for the condition, not sufficient for it in general (another
//! direction's component can cancel there), and decides nothing. Outcomes,
//! by name: a solution under the conditions as imposed
//! ([`ExistenceOutcome::Exists`]); NO solution under the stated conditions and
//! one under relaxed ones (fallback on: [`ExistenceOutcome::OnlyRelaxed`], with
//! the measured component; the order loop refuses it); NO solution under the
//! conditions in full (fallback off: [`StError::NoSolution`], with the measured
//! component); `-X` outside `b(span Q)`: no solution under any normalisation
//! ([`StError::Anomaly`], with the anomaly analysis). A refusal names the
//! condition from which on the test fails ([`NoSolution::failing`]) and, for a
//! condition divided into parts (N2 and N3: one part per gauge factor and leg
//! class, [`ConditionPart`]), the part whose equations make it fail when the
//! parts are added in the solve's order, or the parts that make it fail only
//! together ([`NoSolution::failing_part`], [`FailingPart`]); located only on
//! a failure, by the same consistency test.
//!
//! A model with a SYMBOLIC multiplicity (`sm_ng`) takes the graded route
//! ([`graded`]): per power of `N_g` on the columns admissible there, real
//! domain first, the cumulative normalisation kernels, certificates on the
//! zero route's two fields, a classified refusal with its witness, never a
//! relaxed condition; the numeric route above is unchanged.

use std::collections::BTreeMap;

use thiserror::Error;

use crate::{
    exact::{FieldArray, PrimeField},
    fields::FieldKind,
    fingerprint::{Fingerprinter, ISign, Samples},
    functional::LocalFunctional,
    matching::{
        self, AnomalyReport, Basis, ClassData, Element, Evaluator, MatchingError, OrderContext,
        combine, data_rows, linalg, match_breaking, physical_samples,
    },
    params::{ParametricMatrix, Polynomial},
    readout::Readout,
    spec::Model,
};

/// Errors of the restoring solve.
#[derive(Debug, Error)]
pub enum StError {
    /// The breaking is not `b`-exact: `-X` is outside `b(span Q)` (the
    /// necessary condition of every normalisation fails; a gauge anomaly when
    /// `span Q` holds every candidate).
    #[error("the breaking is not b-exact: -X is outside b(span Q) (rank test at the analysis point), so no solution exists under any normalisation (gauge anomaly): non-zero components along {:?} (the basis N at its own analysis point), rank b(span Q) {}", .0.components(), .0.image_rank)]
    Anomaly(AnomalyReport),
    /// The conditions imposed in full admit no solution (the fallback is off):
    /// the necessary-and-sufficient test failed; with the measured component.
    #[error("{0}")]
    NoSolution(Box<NoSolution>),
    /// The solution fails its verification.
    #[error("b DeltaS + X != 0 on independent samples in the classes {0:?}")]
    Verification(Vec<Vec<String>>),
    /// The matching layer.
    #[error(transparent)]
    Matching(#[from] MatchingError),
    /// A symbolic multiplicity: `-X_(l,k)` is outside `b(Q_(l,k))` already over the complex numbers (an
    /// unrestricted anomaly at that power; [`graded`]).
    #[error("UnrestrictedAnomaly: {0}")]
    UnrestrictedAnomaly(Box<graded::Obstruction>),
    /// A symbolic multiplicity: the restoring counterterm needs an imaginary coefficient on a hermitian column
    /// (the real inclusion fails, or a reconstructed coefficient has an imaginary part; both embeddings of `i`).
    #[error("NonHermitianRestoring: {0}")]
    NonHermitianRestoring(Box<graded::Obstruction>),
    /// A symbolic multiplicity: the first failed cumulative inclusion is where a condition other than (N4) is
    /// added (an N1-N3 obstruction).
    #[error("NormalisationObstruction (N1-N3): {0}")]
    NormalisationObstruction(Box<graded::Obstruction>),
    /// A symbolic multiplicity: `-X_(l,k)` is in `b(U_123)` but not in `b(U_1234)` (reported, never
    /// relaxed).
    #[error("N4Obstruction: {0}")]
    N4Obstruction(Box<graded::Obstruction>),
    /// A symbolic multiplicity: `rank(b|U) < dim U` at a power.
    #[error("RestoringNotUnique: {0}")]
    RestoringNotUnique(String),
    /// A symbolic multiplicity: the two fields of a decision disagree.
    #[error("RestoringUndecided: {0}")]
    RestoringUndecided(String),
    /// A symbolic multiplicity: the certificates passed but the graded reconstruction failed (not an anomaly).
    #[error("RestoringReconstruction: {0}")]
    RestoringReconstruction(String),
    /// A symbolic multiplicity: the post-solve check fails (residual per class or per power, a normalisation row).
    #[error("RestoringVerification: {0}")]
    RestoringVerification(String),
    /// A symbolic multiplicity: `b Q` or a normalisation row holds `N_g`.
    #[error("MultiplicityInOperator: {0}")]
    MultiplicityInOperator(String),
    /// A symbolic multiplicity: the breaking has a power of `N_g` above the order.
    #[error("BreakingOutOfSupport: {0}")]
    BreakingOutOfSupport(String),
    /// A symbolic multiplicity: a normalisation that is not imposed in full.
    #[error("NotStrict: {0}")]
    NotStrict(String),
    /// A symbolic multiplicity: a column of the basis without its flavour structure (its admissible powers of
    /// `N_g` cannot be bounded).
    #[error("FlavourStructureMissing: {0}")]
    FlavourStructureMissing(String),
}

impl StError {
    /// The name of the refusal (the variant).
    pub fn refusal(&self) -> &'static str {
        match self {
            StError::Anomaly(_) => "Anomaly",
            // the N_g line's name of the numeric route's no-solution refusal, kept (merge into direct-run, whose
            // variant is NoSolution: unchanged per parent)
            StError::NoSolution(_) => "Existence",
            StError::Verification(_) => "Verification",
            StError::Matching(_) => "Matching",
            StError::UnrestrictedAnomaly(_) => "UnrestrictedAnomaly",
            StError::NonHermitianRestoring(_) => "NonHermitianRestoring",
            StError::NormalisationObstruction(_) => "NormalisationObstruction",
            StError::N4Obstruction(_) => "N4Obstruction",
            StError::RestoringNotUnique(_) => "RestoringNotUnique",
            StError::RestoringUndecided(_) => "RestoringUndecided",
            StError::RestoringReconstruction(_) => "RestoringReconstruction",
            StError::RestoringVerification(_) => "RestoringVerification",
            StError::MultiplicityInOperator(_) => "MultiplicityInOperator",
            StError::BreakingOutOfSupport(_) => "BreakingOutOfSupport",
            StError::NotStrict(_) => "NotStrict",
            StError::FlavourStructureMissing(_) => "FlavourStructureMissing",
        }
    }

    /// The obstruction of a refusal of the graded route that carries one.
    pub fn obstruction(&self) -> Option<&graded::Obstruction> {
        match self {
            StError::UnrestrictedAnomaly(o)
            | StError::NonHermitianRestoring(o)
            | StError::NormalisationObstruction(o)
            | StError::N4Obstruction(o) => Some(o),
            _ => None,
        }
    }
}

macro_rules! layer {
    ($e:expr) => {
        $e.map_err(|e| StError::Matching(MatchingError::Layer(e.to_string())))
    };
}

pub mod graded;

// ============================================================================================ conditions

/// A normalisation condition: constraint rows on the coefficients of a basis.
pub trait Condition {
    /// The name (`N1`, ...).
    fn name(&self) -> &str;
    /// What it states.
    fn description(&self) -> &str;
    /// The constraint rows (columns: the basis elements).
    ///
    /// # Errors
    ///
    /// From the fingerprint and parametric layers.
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError>;
    /// The rows ([`Condition::rows`], the same matrix) with the parts they
    /// belong to, in the order of the parts: empty for a condition that is not
    /// divided into parts (N1, N4). A [`Group`] gives its children's parts (a
    /// child without parts of its own is one part with no gauge factor named);
    /// a [`Labelled`] condition is one part; a [`FactorClassCondition`] one
    /// part per gauge factor. Every row belongs to at least one part when
    /// there are parts. Read only when the condition makes the existence test
    /// fail ([`FailingPart`]).
    ///
    /// # Errors
    ///
    /// As [`Condition::rows`].
    fn rows_by_part(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<(ParametricMatrix, Vec<PartRows>), StError> {
        Ok((self.rows(ctx, basis, fp)?, Vec::new()))
    }
}

/// One part of a divided normalisation condition (the parts of N2 and N3):
/// the gauge factor it belongs to and its leg class.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConditionPart {
    /// The gauge factor(s) of the part, by the names of the model's group
    /// factors: one; two for the kinetic mixing of two abelian factors; none
    /// for a child of a [`Group`] that names none.
    pub factors: Vec<String>,
    /// The leg class of the part (field names in the field table's order:
    /// gauge fields, then ghosts, then sources): e.g. `[A, A]` (N2), `[A, B]`
    /// (N2, mixing), `[gh_A, src_A]` (N3, two-point), `[A, gh_A, src_A]` (N3,
    /// antisymmetric vertex) for standard models; empty when not named.
    pub leg_class: Vec<String>,
    /// What the part states.
    pub description: String,
}

impl ConditionPart {
    /// The part as text: "gauge factor X (leg class X X: ...)".
    pub fn text(&self) -> String {
        let factors = match self.factors.len() {
            0 => "no gauge factor named".to_owned(),
            1 => format!("gauge factor {}", self.factors[0]),
            _ => format!("gauge factors {}", self.factors.join(" and ")),
        };
        if self.leg_class.is_empty() {
            format!("{factors} ({})", self.description)
        } else {
            format!(
                "{factors} (leg class {}: {})",
                self.leg_class.join(" "),
                self.description
            )
        }
    }
}

/// A part with the indices of its rows in its condition's rows.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PartRows {
    /// The part.
    pub part: ConditionPart,
    /// The indices of its rows (in [`Condition::rows`] of the condition).
    pub rows: Vec<usize>,
}

/// A condition stated as one part: the rows of `condition`, labelled by
/// `part` (the parts of N2 and N3's antisymmetric vertices).
pub struct Labelled {
    /// The label.
    pub part: ConditionPart,
    /// The condition.
    pub condition: Box<dyn Condition>,
}

impl Condition for Labelled {
    fn name(&self) -> &str {
        self.condition.name()
    }
    fn description(&self) -> &str {
        self.condition.description()
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        self.condition.rows(ctx, basis, fp)
    }
    fn rows_by_part(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<(ParametricMatrix, Vec<PartRows>), StError> {
        let m = self.condition.rows(ctx, basis, fp)?;
        let rows = (0..m.shape().0).collect();
        Ok((
            m,
            vec![PartRows {
                part: self.part.clone(),
                rows,
            }],
        ))
    }
}

fn unit_rows(ctx: &OrderContext, f: &PrimeField, sel: &[usize], n: usize) -> ParametricMatrix {
    let mut data = vec![0u64; sel.len() * n];
    for (row, k) in sel.iter().enumerate() {
        data[row * n + k] = 1;
    }
    let mut terms = BTreeMap::new();
    if !sel.is_empty() {
        terms.insert(vec![0i64; ctx.space.len()], data);
    }
    ParametricMatrix::new(f.clone(), (sel.len(), n), terms)
}

/// The classes a [`ClassCondition`] selects.
pub type ClassPredicate = Box<dyn Fn(&Model, &[String]) -> bool>;

/// `DeltaS` has no part in the classes selected by `predicate`: one unit row
/// per basis element living in such a class.
pub struct ClassCondition {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The selected classes.
    pub predicate: ClassPredicate,
}

impl Condition for ClassCondition {
    fn name(&self) -> &str {
        &self.name
    }
    fn description(&self) -> &str {
        &self.description
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        let sel: Vec<usize> = basis
            .elements
            .iter()
            .enumerate()
            .filter(|(_, e)| e.classes.iter().any(|c| (self.predicate)(ctx.model, c)))
            .map(|(k, _)| k)
            .collect();
        Ok(unit_rows(ctx, fp.field(), &sel, basis.len()))
    }
}

/// `DeltaS` has no part in the given classes, divided by gauge factor (N3's
/// ghost-source two-point terms): the rows of a [`ClassCondition`] on the
/// union of the parts' classes (one unit row per basis element living in one
/// of them, in basis order); each part owns the rows of the elements living
/// in one of its classes.
pub struct FactorClassCondition {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The parts with their classes (field names in the field table's order).
    pub parts: Vec<(ConditionPart, Vec<Vec<String>>)>,
}

impl FactorClassCondition {
    fn selected(&self, basis: &Basis) -> Vec<usize> {
        basis
            .elements
            .iter()
            .enumerate()
            .filter(|(_, e)| {
                e.classes
                    .iter()
                    .any(|c| self.parts.iter().any(|(_, cls)| cls.contains(c)))
            })
            .map(|(k, _)| k)
            .collect()
    }
}

impl Condition for FactorClassCondition {
    fn name(&self) -> &str {
        &self.name
    }
    fn description(&self) -> &str {
        &self.description
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        Ok(unit_rows(
            ctx,
            fp.field(),
            &self.selected(basis),
            basis.len(),
        ))
    }
    fn rows_by_part(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<(ParametricMatrix, Vec<PartRows>), StError> {
        let sel = self.selected(basis);
        let parts = self
            .parts
            .iter()
            .map(|(part, cls)| PartRows {
                part: part.clone(),
                rows: sel
                    .iter()
                    .enumerate()
                    .filter(|(_, k)| basis.elements[**k].classes.iter().any(|c| cls.contains(c)))
                    .map(|(r, _)| r)
                    .collect(),
            })
            .filter(|p| !p.rows.is_empty())
            .collect();
        Ok((unit_rows(ctx, fp.field(), &sel, basis.len()), parts))
    }
}

/// No component along the named basis elements (a removal set given by hand).
pub struct ElementCondition {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The removed elements.
    pub elements: Vec<String>,
}

impl Condition for ElementCondition {
    fn name(&self) -> &str {
        &self.name
    }
    fn description(&self) -> &str {
        &self.description
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        let mut sel = Vec::new();
        for n in &self.elements {
            sel.push(basis.index(n).ok_or_else(|| {
                StError::Matching(MatchingError::Layer(format!(
                    "{}: no basis element {n}",
                    self.name
                )))
            })?);
        }
        Ok(unit_rows(ctx, fp.field(), &sel, basis.len()))
    }
}

/// A transformation of the samples of one class: `[(sign, samples)]`.
pub type Transform = Box<dyn Fn(&Fingerprinter, &Samples) -> Result<Vec<(i64, Samples)>, StError>>;

/// `sum_j sign_j V_{DeltaS}(samples_j) = 0` on transformed samples of one
/// class, for the basis elements of the class with `degree >= min_degree`
/// (elements of mixed degree included).
pub struct ProjectedCondition {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The class.
    pub leg_class: Vec<String>,
    /// The transformation of the samples.
    pub transform: Transform,
    /// The smallest degree of the elements concerned.
    pub min_degree: usize,
}

impl Condition for ProjectedCondition {
    fn name(&self) -> &str {
        &self.name
    }
    fn description(&self) -> &str {
        &self.description
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        let sel: Vec<usize> = basis
            .elements
            .iter()
            .enumerate()
            .filter(|(_, e)| {
                e.classes.contains(&self.leg_class) && e.degree.is_none_or(|d| d >= self.min_degree)
            })
            .map(|(k, _)| k)
            .collect();
        let n = sel.len() + ctx.margin;
        let nb = basis.len();
        let base = layer!(fp.samples(&self.leg_class, n, 37))?;
        let funcs: Vec<LocalFunctional> = sel
            .iter()
            .map(|k| basis.elements[*k].functional.clone())
            .collect();
        let f = fp.field();
        let mut total: BTreeMap<Vec<i64>, Vec<u64>> = BTreeMap::new();
        for (sign, smp) in (self.transform)(fp, &base)? {
            let part = ctx.rows(fp, &funcs, &vec![(self.leg_class.clone(), smp)])?;
            let s = if sign < 0 { f.neg(1) } else { 1 };
            for (e, m) in part.terms() {
                let target = total.entry(e.clone()).or_insert_with(|| vec![0; n * nb]);
                for r in 0..n {
                    for (j, k) in sel.iter().enumerate() {
                        let v = m[r * sel.len() + j];
                        if v != 0 {
                            target[r * nb + k] = f.add(target[r * nb + k], f.mul(s, v));
                        }
                    }
                }
            }
        }
        Ok(ParametricMatrix::new(f.clone(), (n, nb), total))
    }
}

/// Several conditions reported under one name (the parts of N2, N3); a
/// refusal names the failing part ([`Condition::rows_by_part`],
/// [`FailingPart`]).
pub struct Group {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The parts.
    pub parts: Vec<Box<dyn Condition>>,
}

impl Condition for Group {
    fn name(&self) -> &str {
        &self.name
    }
    fn description(&self) -> &str {
        &self.description
    }
    fn rows(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<ParametricMatrix, StError> {
        Ok(self.rows_by_part(ctx, basis, fp)?.0)
    }
    /// The children's rows stacked in order (a child without rows is left
    /// out), each child's parts (or the child as one part with no gauge factor
    /// named) with their rows shifted to the stack. A child's part that names
    /// a row the child does not have is refused (an internal error, never
    /// shifted into a later child's rows).
    fn rows_by_part(
        &self,
        ctx: &OrderContext,
        basis: &Basis,
        fp: &Fingerprinter,
    ) -> Result<(ParametricMatrix, Vec<PartRows>), StError> {
        let mut mats = Vec::new();
        let mut parts = Vec::new();
        let mut offset = 0;
        for c in &self.parts {
            let (m, sub) = c.rows_by_part(ctx, basis, fp)?;
            let m = m.padded(ctx.space.len());
            let k = m.shape().0;
            if k == 0 {
                continue;
            }
            if sub.is_empty() {
                parts.push(PartRows {
                    part: ConditionPart {
                        factors: Vec::new(),
                        leg_class: Vec::new(),
                        description: c.description().to_owned(),
                    },
                    rows: (offset..offset + k).collect(),
                });
            } else {
                if sub.iter().flat_map(|p| &p.rows).any(|r| *r >= k) {
                    return Err(StError::Matching(MatchingError::Layer(format!(
                        "the parts of {}: a part of its child {} names a row the child does not have (an internal error; refused)",
                        self.name,
                        c.name()
                    ))));
                }
                parts.extend(sub.into_iter().map(|p| PartRows {
                    part: p.part,
                    rows: p.rows.iter().map(|r| r + offset).collect(),
                }));
            }
            mats.push(m);
            offset += k;
        }
        if mats.is_empty() {
            return Ok((
                ParametricMatrix::new(fp.field().clone(), (0, basis.len()), BTreeMap::new()),
                parts,
            ));
        }
        Ok((ParametricMatrix::vstack(&mats), parts))
    }
}

fn dot(f: &PrimeField, metric: &[u64], a: &[u64], b: &[u64]) -> u64 {
    a.iter()
        .zip(b)
        .zip(metric)
        .fold(0, |acc, ((x, y), g)| f.add(acc, f.mul(*g, f.mul(*x, *y))))
}

/// (N2) for one gauge factor: the derivative part of the `(A, A)` vertex of
/// `DeltaS` vanishes when the first leg is polarised transversely to its
/// momentum. With `other` (a second abelian factor): the same for the mixed
/// class (no transverse kinetic mixing).
///
/// # Errors
///
/// From the gauge sectors.
pub fn transverse_two_point(
    model: &Model,
    factor: &str,
    other: Option<&str>,
) -> Result<ProjectedCondition, StError> {
    let brst = crate::brst::Brst::new(model);
    let a = layer!(brst.gauge_sector(factor))?.gauge;
    let b = layer!(brst.gauge_sector(other.unwrap_or(factor)))?.gauge;
    let mut cls = vec![a, b];
    cls.sort_by_key(|n| model.fields().order(n));
    let transform: Transform = Box::new(move |fp: &Fingerprinter, smp: &Samples| {
        let f = fp.field().clone();
        let metric = fp.representation().metric().to_vec();
        let dim = metric.len();
        let leg = &smp.legs()[0];
        let k = &smp.momenta()[&leg.momentum];
        let e = &smp.polarisations()[0];
        let shape = e.shape().to_vec();
        let n = shape[0];
        let rest: usize = shape[2..].iter().product();
        let mut out = e.data().to_vec();
        for j in 0..n {
            let kj: Vec<u64> = (0..dim).map(|mu| k.get(&[j, mu])).collect();
            let k2 = dot(&f, &metric, &kj, &kj);
            let inv = layer!(f.inv(k2))?;
            for r in 0..rest {
                let ej: Vec<u64> = (0..dim)
                    .map(|mu| e.data()[(j * dim + mu) * rest + r])
                    .collect();
                let s = f.mul(dot(&f, &metric, &ej, &kj), inv);
                for (mu, kmu) in kj.iter().enumerate() {
                    let idx = (j * dim + mu) * rest + r;
                    out[idx] = f.sub(out[idx], f.mul(s, *kmu));
                }
            }
        }
        let et = layer!(FieldArray::from_data(&shape, out))?;
        let mut pols = smp.polarisations().to_vec();
        pols[0] = et;
        let names: Vec<&str> = smp.legs().iter().map(|l| l.field.as_str()).collect();
        let new = layer!(fp.explicit_samples(
            &names,
            &matching::sample_momenta(smp),
            pols,
            Some(smp.parameters().clone())
        ))?;
        Ok(vec![(1, new)])
    });
    let description = if cls[0] == cls[1] {
        format!(
            "two-point {} part of DeltaS longitudinal (no transverse kinetic term)",
            cls[0]
        )
    } else {
        format!(
            "two-point {} {} part of DeltaS longitudinal (no transverse kinetic mixing)",
            cls[0], cls[1]
        )
    };
    Ok(ProjectedCondition {
        name: "N2".into(),
        description,
        leg_class: cls,
        transform,
        min_degree: 1,
    })
}

/// (N3, non-abelian factor): no part of the `(rhotilde, A, omega)` vertex
/// antisymmetric in the adjoint indices of `A` and `omega`.
///
/// # Errors
///
/// From the gauge sectors and the field table.
pub fn antisymmetric_vertex(model: &Model, factor: &str) -> Result<ProjectedCondition, StError> {
    let sector = layer!(crate::brst::Brst::new(model).gauge_sector(factor))?;
    let (gauge, ghost) = (sector.gauge.clone(), sector.ghost.clone());
    let src = layer!(model.fields().field(&gauge))?
        .source
        .clone()
        .ok_or_else(|| StError::Matching(MatchingError::Layer(format!("{gauge} has no source"))))?;
    let mut cls = vec![src.clone(), gauge.clone(), ghost.clone()];
    cls.sort_by_key(|n| model.fields().order(n));
    let ia = cls
        .iter()
        .position(|n| *n == gauge)
        .expect("the gauge field");
    let ig = cls.iter().position(|n| *n == ghost).expect("the ghost");
    let transform: Transform = Box::new(move |fp: &Fingerprinter, smp: &Samples| {
        let f = fp.field().clone();
        let e = &smp.polarisations()[ia];
        let shape = e.shape().to_vec(); // [n, D, adj]
        let (n, dim, adj) = (shape[0], shape[1], shape[2]);
        let lor: Vec<u64> = (0..n * dim).map(|x| e.data()[x * adj]).collect();
        let c_a: Vec<u64> = (0..n)
            .flat_map(|j| (0..adj).map(move |a| (j, a)))
            .map(|(j, a)| e.get(&[j, 0, a]))
            .collect();
        let c_g = smp.polarisations()[ig].data().to_vec();
        let build = |ca: &[u64], cg: &[u64]| -> Result<Samples, StError> {
            let mut data = vec![0u64; n * dim * adj];
            for j in 0..n {
                for mu in 0..dim {
                    for a in 0..adj {
                        data[(j * dim + mu) * adj + a] = f.mul(lor[j * dim + mu], ca[j * adj + a]);
                    }
                }
            }
            let mut pols = smp.polarisations().to_vec();
            pols[ia] = layer!(FieldArray::from_data(&shape, data))?;
            pols[ig] = layer!(FieldArray::from_data(
                smp.polarisations()[ig].shape(),
                cg.to_vec()
            ))?;
            let names: Vec<&str> = smp.legs().iter().map(|l| l.field.as_str()).collect();
            layer!(fp.explicit_samples(
                &names,
                &matching::sample_momenta(smp),
                pols,
                Some(smp.parameters().clone())
            ))
        };
        Ok(vec![(1, build(&c_a, &c_g)?), (-1, build(&c_g, &c_a)?)])
    });
    Ok(ProjectedCondition {
        name: "N3".into(),
        description: format!(
            "no ({src}, {factor}, {ghost}) term antisymmetric in the adjoint indices"
        ),
        leg_class: cls,
        transform,
        min_degree: 0,
    })
}

/// The mode of a normalisation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    /// Every equation when the system stays solvable.
    Full,
    /// The pivot equations only.
    Minimal,
}

/// Normalisation conditions in priority order.
pub struct Normalisation {
    /// The conditions.
    pub conditions: Vec<Box<dyn Condition>>,
    /// The mode.
    pub mode: Mode,
    /// Relax a condition that admits no solution (reported).
    pub fallback: bool,
}

fn pure_matter(model: &Model, cls: &[String]) -> bool {
    cls.iter().all(|n| {
        model.fields().field(n).is_ok_and(|fi| {
            matches!(
                fi.kind,
                FieldKind::Fermion
                    | FieldKind::FermionBar
                    | FieldKind::Scalar
                    | FieldKind::ScalarConj
            )
        })
    })
}

/// The report's (N1)-(N4), stated for any model (module documentation).
///
/// # Errors
///
/// From the gauge sectors.
pub fn standard_normalisation(
    model: &Model,
    mode: Mode,
    fallback: bool,
) -> Result<Normalisation, StError> {
    let brst = crate::brst::Brst::new(model);
    let factors: Vec<(String, bool)> = model
        .group()
        .factors()
        .iter()
        .map(|f| (f.name().to_owned(), f.is_abelian()))
        .collect();
    let n1 = ClassCondition {
        name: "N1".into(),
        description: "no pure-matter monomial (fields, sources and ghosts vanish)".into(),
        predicate: Box::new(pure_matter),
    };
    let abelian: Vec<String> = factors
        .iter()
        .filter(|(_, a)| *a)
        .map(|(n, _)| n.clone())
        .collect();
    // each part labelled by its gauge factor and leg class (the failing part of a refusal names it)
    let labelled = |factors: Vec<String>, p: ProjectedCondition| -> Box<dyn Condition> {
        Box::new(Labelled {
            part: ConditionPart {
                factors,
                leg_class: p.leg_class.clone(),
                description: p.description.clone(),
            },
            condition: Box::new(p),
        })
    };
    let mut two: Vec<Box<dyn Condition>> = Vec::new();
    for (f, _) in &factors {
        two.push(labelled(
            vec![f.clone()],
            transverse_two_point(model, f, None)?,
        ));
    }
    for (k, a) in abelian.iter().enumerate() {
        for b in &abelian[k + 1..] {
            two.push(labelled(
                vec![a.clone(), b.clone()],
                transverse_two_point(model, a, Some(b))?,
            ));
        }
    }
    let mut pairs: Vec<(ConditionPart, Vec<Vec<String>>)> = Vec::new();
    let mut abelian_ghosts: Vec<String> = Vec::new();
    for (f, ab) in &factors {
        let sec = layer!(brst.gauge_sector(f))?;
        if let Some(src) = &layer!(model.fields().field(&sec.gauge))?.source {
            let mut p = vec![src.clone(), sec.ghost.clone()];
            p.sort_by_key(|n| model.fields().order(n));
            pairs.push((
                ConditionPart {
                    factors: vec![f.clone()],
                    leg_class: p.clone(),
                    description: format!(
                        "no gauge-source ghost two-point term rhotilde.d omega of {f}"
                    ),
                },
                vec![p],
            ));
        }
        if *ab {
            abelian_ghosts.push(sec.ghost.clone());
        }
    }
    let mut three: Vec<Box<dyn Condition>> = vec![Box::new(FactorClassCondition {
        name: "N3".into(),
        description: "no gauge-source ghost two-point term rhotilde.d omega".into(),
        parts: pairs,
    })];
    for (f, ab) in &factors {
        if !ab {
            three.push(labelled(vec![f.clone()], antisymmetric_vertex(model, f)?));
        }
    }
    let four = ClassCondition {
        name: "N4".into(),
        description: "no abelian ghost".into(),
        predicate: Box::new(move |_, c| c.iter().any(|n| abelian_ghosts.contains(n))),
    };
    Ok(Normalisation {
        conditions: vec![
            Box::new(n1),
            Box::new(Group {
                name: "N2".into(),
                description: "transverse two-point gauge terms removed".into(),
                parts: two,
            }),
            Box::new(Group {
                name: "N3".into(),
                description: "ghost-sector source terms removed".into(),
                parts: three,
            }),
            Box::new(four),
        ],
        mode,
        fallback,
    })
}

// ============================================================================================ solution

/// One condition as applied: `rows` equations, the `applied` ones imposed,
/// `relaxed` with `dropped`; `fixed`: the closed directions it removes after
/// the conditions before it (its pivot equations).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConditionReport {
    /// The name.
    pub name: String,
    /// The statement.
    pub description: String,
    /// The number of equations.
    pub rows: usize,
    /// The equations imposed.
    pub applied: Vec<usize>,
    /// Relaxed by the fallback.
    pub relaxed: bool,
    /// The equations not imposed.
    pub dropped: Vec<usize>,
    /// The closed directions removed.
    pub fixed: usize,
}

/// One existence condition on `X`: the component of `-X` along `b(direction)`
/// modulo `b(U)` (`U`: the span the conditions allow; the components along the
/// other directions apart) must vanish. Each is NECESSARY for a solution; all
/// of them together with `-X in b(span Q)` are necessary and sufficient.
/// Whether `X` vanishes in `classes` ("vanishes in the source classes") is NOT
/// necessary for the condition, and NOT sufficient for it in general: with two
/// directions whose images are `(1, 1)` and `(1, 0)` on two classes and `b(U) =
/// 0`, `X = c (1, 1) - c (1, 0)` vanishes in the only class listed for the
/// second direction while its component is `-c`. It is reported as an
/// observation ([`ExistenceCondition::x_nonzero_in`]) and decides nothing.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExistenceCondition {
    /// The direction: a basis element, or `a+b+c...` for a condition row on
    /// several elements (the NAMES of the row's support, not an unweighted sum:
    /// the row's own weights at the analysis point enter `b(direction)`).
    pub direction: String,
    /// The classes in which `b(direction)` leaves `b(U)` class by class.
    pub classes: Vec<Vec<String>>,
    /// The condition holds: the component of `-X` along `b(direction)`
    /// modulo `b(U)` (and the other directions) is zero at the analysis point.
    pub met: bool,
    /// An observation, deciding nothing: the classes of `classes` in which
    /// `X` is non-zero at the analysis point.
    pub x_nonzero_in: Vec<Vec<String>>,
    /// A basis element added because the condition rows' directions do not
    /// complete `b(U)` to `b(span Q)` (not one of [`RestoringResult::existence`]).
    pub completion: bool,
}

/// The NECESSARY AND SUFFICIENT test of existence under a set of conditions:
/// `-X in b(U)`, decided as `rank b(U) = rank [b(U) | -X]` at the analysis
/// point, with the existence conditions and their components.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExistenceTest {
    /// The conditions imposed, by name, in order (mode `Full`: in full unless
    /// relaxed; mode `Minimal`: their pivot equations).
    pub conditions: Vec<String>,
    /// `rank b(U)`.
    pub rank: usize,
    /// `rank [b(U) | -X]`: equal to [`ExistenceTest::rank`] iff a solution exists.
    pub rank_with_x: usize,
    /// The existence conditions on `X` with their outcomes.
    pub per_direction: Vec<ExistenceCondition>,
}

impl ExistenceTest {
    /// A solution exists under the conditions (the rank test).
    pub fn exists(&self) -> bool {
        self.rank == self.rank_with_x
    }

    /// The measured component: the conditions that fail (non-zero components).
    pub fn failed(&self) -> Vec<&ExistenceCondition> {
        self.per_direction.iter().filter(|c| !c.met).collect()
    }

    /// The conditions with a listed class in which `X` is non-zero (an
    /// observation; it decides nothing: [`ExistenceCondition`]).
    pub fn x_nonzero_in_listed(&self) -> Vec<&ExistenceCondition> {
        self.per_direction
            .iter()
            .filter(|c| !c.x_nonzero_in.is_empty())
            .collect()
    }

    /// The measured component as text: the directions along which `-X` has a
    /// non-zero component modulo `b(U)`, each with the classes where its image
    /// leaves `b(U)` class by class. The directions are coordinates in the
    /// solve's greedy complement basis of `b(span Q)/b(U)` (built from the
    /// condition rows and `Q` at the analysis point): which of them are
    /// non-zero depends on that basis; whether any is non-zero does not.
    pub fn component_text(&self) -> String {
        let failed = self.failed();
        if failed.is_empty() {
            return "none (every existence condition holds)".to_owned();
        }
        let parts: Vec<String> = failed
            .iter()
            .map(|c| {
                let where_ = if c.classes.is_empty() {
                    "none (leaves b(U) only across classes)".to_owned()
                } else {
                    c.classes
                        .iter()
                        .map(|k| k.join(" "))
                        .collect::<Vec<_>>()
                        .join("; ")
                };
                format!(
                    "b({}) [where it leaves b(U) class by class: {where_}]",
                    c.direction
                )
            })
            .collect();
        format!(
            "-X has a non-zero component modulo b(U) (in the solve's greedy complement basis of b(span Q)/b(U) from the condition rows and Q, at the analysis point) along {} direction(s): {}",
            parts.len(),
            parts.join(", ")
        )
    }
}

/// No solution under the conditions imposed in full: the
/// necessary-and-sufficient test failed (`test.exists()` is false).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NoSolution {
    /// The condition from which on (in priority order) the conditions imposed
    /// in full admit no solution.
    pub failing: String,
    /// Where inside `failing` the test fails: the part (the gauge factor and
    /// leg class of an N2 or N3 part) whose equations make it fail when the
    /// parts are added in the solve's order, or the parts that make it fail
    /// only together; [`FailingPart::Whole`] for a condition without parts
    /// (N1, N4).
    pub failing_part: FailingPart,
    /// The test on the conditions imposed in full (every condition up to
    /// `failing` without the fallback; every stated condition with it).
    pub test: ExistenceTest,
}

/// Where inside the failing condition the existence test fails, decided by
/// the same consistency test as the solve (`-X in b(U)` at the analysis
/// point), with every condition before the failing one imposed in full.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum FailingPart {
    /// The failing condition is not divided into parts (N1, N4).
    Whole,
    /// One part: with its parts added one after another in the solve's order,
    /// the test first fails at this part, and it fails with this part alone
    /// (after the conditions before).
    One(ConditionPart),
    /// Only together: the test first fails at the last of these parts when
    /// the parts are added in the solve's order, it fails with these parts
    /// together, and it passes with any proper subset of them (each part alone
    /// included); a minimal set found by deletion in the solve's order (another
    /// minimal set may exist).
    Jointly(Vec<ConditionPart>),
}

impl FailingPart {
    /// The gauge factors named, in the order of the parts, each once (without
    /// duplicates; empty for [`FailingPart::Whole`]).
    pub fn factors(&self) -> Vec<&str> {
        let mut out: Vec<&str> = Vec::new();
        let parts: &[ConditionPart] = match self {
            FailingPart::Whole => &[],
            FailingPart::One(p) => std::slice::from_ref(p),
            FailingPart::Jointly(ps) => ps,
        };
        for f in parts.iter().flat_map(|p| p.factors.iter()) {
            if !out.contains(&f.as_str()) {
                out.push(f.as_str());
            }
        }
        out
    }
}

impl std::fmt::Display for NoSolution {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let t = &self.test;
        let part = match &self.failing_part {
            FailingPart::Whole => String::new(),
            FailingPart::One(p) => format!(
                ", at its part of {} (the test fails with that part alone after the conditions before {})",
                p.text(),
                self.failing
            ),
            FailingPart::Jointly(ps) => format!(
                ", only when its parts of {} are taken together (the test passes with each of them alone and with any proper subset of them after the conditions before {}; a minimal set found by deletion in the solve's order: another minimal set may exist)",
                ps.iter()
                    .map(ConditionPart::text)
                    .collect::<Vec<_>>()
                    .join(" and of "),
                self.failing
            ),
        };
        write!(
            f,
            "NO SOLUTION under the normalisation conditions {} imposed in full: the necessary and sufficient test -X in b(U) fails from {} on{part} (rank b(U) = {}, rank [b(U) | -X] = {}, at the analysis point), so no set of conditions containing them has a solution; the measured component: {}",
            t.conditions.join(", "),
            self.failing,
            t.rank,
            t.rank_with_x,
            t.component_text()
        )
    }
}

/// What the restoring solve decided about existence, and by which test.
#[derive(Clone, Debug)]
pub enum ExistenceOutcome {
    /// A solution exists under the conditions as imposed (mode `Full`: every
    /// equation; mode `Minimal`: the pivot equations): the test passed.
    Exists(ExistenceTest),
    /// NO solution under the stated conditions in full (`stated`); the
    /// fallback relaxed some and a solution exists under the relaxed
    /// conditions (`relaxed`: the test passed there). A different scheme: the
    /// order loop refuses it.
    OnlyRelaxed {
        /// The failed test on every stated condition in full.
        stated: NoSolution,
        /// The passed test on the relaxed conditions.
        relaxed: ExistenceTest,
        /// The exact measured component: the relaxed solution's non-zero
        /// coefficients on the elements of the dropped equations.
        values: BTreeMap<String, Polynomial>,
        /// The same as text (the parameter space's expressions).
        values_text: BTreeMap<String, String>,
    },
    /// A model with a SYMBOLIC multiplicity (the graded route, [`graded`]): existence is decided per power of
    /// `N_g` by the graded route's own certificates, held in [`RestoringResult::graded`]; no rank test at an
    /// analysis point.
    Graded,
}

impl ExistenceOutcome {
    /// The test the returned solution rests on; `None` on the graded route, which takes no rank test.
    pub fn test(&self) -> Option<&ExistenceTest> {
        match self {
            ExistenceOutcome::Exists(t) => Some(t),
            ExistenceOutcome::OnlyRelaxed { relaxed, .. } => Some(relaxed),
            ExistenceOutcome::Graded => None,
        }
    }
}

/// `DeltaS^(1) = (1/(16 pi^2)) sum r_alpha Q_alpha`.
#[derive(Clone, Debug)]
pub struct RestoringResult {
    /// The basis.
    pub basis: Basis,
    /// `r_alpha` (exact polynomials).
    pub coefficients: BTreeMap<String, Polynomial>,
    /// The conditions as applied.
    pub conditions: Vec<ConditionReport>,
    /// The number of unknowns.
    pub unknowns: usize,
    /// The dimension of the space allowed by the conditions.
    pub allowed: usize,
    /// The rank of `b` on it.
    pub rank_allowed: usize,
    /// The rank of `b` on the basis.
    pub rank_all: usize,
    /// The existence conditions: the removed direction and the classes in which
    /// its image leaves `b(allowed)` class by class (each one linear condition
    /// on `X`, necessary; `X` vanishing in those classes is neither necessary
    /// nor in general sufficient for it: [`ExistenceCondition`]).
    pub existence: Vec<(String, Vec<Vec<String>>)>,
    /// `rank_all - rank_allowed`.
    pub existence_total: usize,
    /// The number of rows of the restoring condition.
    pub rows: usize,
    /// The normalisation conditions the fallback relaxed (empty: none). A
    /// relaxed normalisation is a different scheme: every result and report
    /// that carries this solution must state it ([`RestoringResult::flag`]).
    pub relaxed: Vec<String>,
    /// How existence was decided (the necessary-and-sufficient rank test),
    /// with the measured component when the stated conditions admit none.
    pub outcome: ExistenceOutcome,
    /// The certificates per power of `N_g` and the verification of the graded route (a model with a symbolic
    /// multiplicity, [`graded`]); `None` on the numeric route.
    pub graded: Option<graded::GradedReport>,
}

impl RestoringResult {
    /// The flag of a relaxed normalisation for results and reports (`None`:
    /// every condition applied in full): that NO solution exists under the
    /// stated conditions (the test, the measured component), that one exists
    /// under the relaxed conditions, which equations were dropped, and the
    /// relaxed solution's coefficients on their elements.
    pub fn flag(&self) -> Option<String> {
        if self.relaxed.is_empty() {
            return None;
        }
        let parts: Vec<String> = self
            .conditions
            .iter()
            .filter(|c| c.relaxed)
            .map(|c| {
                format!(
                    "{} ({} of {} equations dropped: {:?})",
                    c.name,
                    c.dropped.len(),
                    c.rows,
                    c.dropped
                )
            })
            .collect();
        let relaxed = format!("RELAXED NORMALISATION: {}", parts.join(", "));
        Some(match &self.outcome {
            ExistenceOutcome::OnlyRelaxed {
                stated,
                values_text,
                ..
            } => format!(
                "{stated}; a solution exists only under the relaxed conditions: {relaxed}; its coefficients on the elements of the dropped equations: {}",
                if values_text.is_empty() {
                    "none non-zero".to_owned()
                } else {
                    values_text
                        .iter()
                        .map(|(k, v)| format!("{k} = {v}"))
                        .collect::<Vec<_>>()
                        .join(", ")
                }
            ),
            // not reached: a relaxation always comes with OnlyRelaxed (the graded route relaxes nothing)
            ExistenceOutcome::Exists(_) | ExistenceOutcome::Graded => relaxed,
        })
    }

    /// Unique: `b` is injective on the allowed space.
    pub fn unique(&self) -> bool {
        self.rank_allowed == self.allowed
    }

    /// The closed directions before normalisation (`dim ker b` on the basis).
    pub fn closed(&self) -> usize {
        self.unknowns - self.rank_all
    }

    /// The non-zero coefficients.
    pub fn nonzero(&self) -> BTreeMap<String, Polynomial> {
        self.coefficients
            .iter()
            .filter(|(_, v)| !v.is_empty())
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect()
    }

    /// `sum r_alpha Q_alpha` (four-dimensional, symbolic).
    ///
    /// # Errors
    ///
    /// From the functionals.
    pub fn functional(&self, ctx: &OrderContext) -> Result<LocalFunctional, MatchingError> {
        combine(ctx, &self.basis.elements, &self.coefficients)
    }
}

/// An incremental row-echelon set of vectors (rank tests by reduction).
#[derive(Clone)]
struct Echelon {
    f: PrimeField,
    rows: Vec<(usize, Vec<u64>)>,
}

impl Echelon {
    fn new(f: &PrimeField) -> Self {
        Echelon {
            f: f.clone(),
            rows: Vec::new(),
        }
    }
    fn reduce(&self, v: &[u64]) -> Vec<u64> {
        let f = &self.f;
        let mut v = v.to_vec();
        for (p, row) in &self.rows {
            let c = v[*p];
            if c != 0 {
                for (x, y) in v.iter_mut().zip(row) {
                    if *y != 0 {
                        *x = f.sub(*x, f.mul(c, *y));
                    }
                }
            }
        }
        v
    }
    /// Inserts `v`; false if it is in the span already.
    fn insert(&mut self, v: &[u64]) -> bool {
        let r = self.reduce(v);
        let Some(p) = r.iter().position(|x| *x != 0) else {
            return false;
        };
        let inv = self.f.inv(r[p]).expect("non-zero");
        let r: Vec<u64> = r.iter().map(|x| self.f.mul(*x, inv)).collect();
        // keep the set reduced at the new pivot
        let f = self.f.clone();
        for (_, row) in self.rows.iter_mut() {
            let c = row[p];
            if c != 0 {
                for (x, y) in row.iter_mut().zip(&r) {
                    if *y != 0 {
                        *x = f.sub(*x, f.mul(c, *y));
                    }
                }
            }
        }
        self.rows.push((p, r));
        true
    }
    fn rank(&self) -> usize {
        self.rows.len()
    }
}

fn consistent(f: &PrimeField, a: &[Vec<u64>], c: &[Vec<u64>], x: &[u64], n: usize) -> bool {
    let mut lhs = a.to_vec();
    lhs.extend(c.iter().cloned());
    let mut rhs = x.to_vec();
    rhs.extend(std::iter::repeat_n(0, c.len()));
    linalg::column_space_contains(f, &lhs, &rhs, n)
}

fn pivot_rows(
    f: &PrimeField,
    a: &[Vec<u64>],
    current: &[Vec<u64>],
    rows: &[Vec<u64>],
    n: usize,
) -> Vec<usize> {
    let mut lhs = a.to_vec();
    lhs.extend(current.iter().cloned());
    let kernel = linalg::nullspace(f, &lhs, n);
    if kernel.is_empty() || rows.is_empty() {
        return Vec::new();
    }
    // m[r][k] = rows[r] . kernel[k]; independent rows of m
    let m: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| linalg::mat_vec(f, &kernel, r))
        .collect();
    linalg::independent_columns(f, &linalg::transpose(&m, kernel.len()))
}

struct Plan {
    selection: Vec<Vec<usize>>,
    dropped: Vec<Vec<usize>>,
    /// Per condition: the elements in the support of its dropped equations.
    dropped_support: Vec<Vec<usize>>,
    fixed: Vec<usize>,
    sizes: Vec<usize>,
    allowed: usize,
    rank_allowed: usize,
    rank_all: usize,
    existence: Vec<(String, Vec<Vec<String>>)>,
    unique: bool,
    rows: usize,
    /// The test on the conditions as imposed (relaxed ones included).
    test: ExistenceTest,
    /// The failed test on every stated condition in full (when the fallback relaxed one).
    stated: Option<NoSolution>,
}

fn internal(msg: &str) -> StError {
    StError::Matching(MatchingError::Layer(format!(
        "the restoring solve's existence test: {msg} (refused)"
    )))
}

/// [`FailingPart`] of a condition whose rows `rows` (at the analysis point)
/// make the consistency test fail after `current` (every condition before it,
/// in full): its parts added one after another in the solve's order; the
/// first part at which the test fails, if it fails with that part alone;
/// otherwise a minimal set of parts that fail together, by deletion in the
/// solve's order. Called only when the test on `current` and all of `rows`
/// failed.
#[allow(clippy::too_many_arguments)]
fn locate_part(
    field: &PrimeField,
    a: &[Vec<u64>],
    current: &[Vec<u64>],
    rows: &[Vec<u64>],
    parts: &[PartRows],
    x: &[u64],
    n: usize,
    name: &str,
) -> Result<FailingPart, StError> {
    if parts.is_empty() {
        return Ok(FailingPart::Whole);
    }
    if parts.iter().flat_map(|p| &p.rows).any(|r| *r >= rows.len()) {
        return Err(internal(&format!(
            "a part of {name} names a row the condition does not have"
        )));
    }
    // the test with `current` and the rows of the parts in `set`
    let passes = |set: &[usize]| -> bool {
        let idx: std::collections::BTreeSet<usize> = set
            .iter()
            .flat_map(|p| parts[*p].rows.iter().copied())
            .collect();
        let mut t = current.to_vec();
        t.extend(idx.iter().map(|r| rows[*r].clone()));
        consistent(field, a, &t, x, n)
    };
    let Some(j) = (0..parts.len()).find(|k| !passes(&(0..=*k).collect::<Vec<_>>())) else {
        return Err(internal(&format!(
            "{name} fails, but not with all of its parts taken together (rows outside every part)"
        )));
    };
    if !passes(&[j]) {
        return Ok(FailingPart::One(parts[j].part.clone()));
    }
    // only together: j stays (without it the parts before it pass); every single deletion
    // that keeps the failure is made, so each proper subset of the result passes (fewer rows
    // never make the test fail where more pass); checked: the set fails, each part alone passes
    let mut set: Vec<usize> = (0..=j).collect();
    for k in 0..j {
        let trial: Vec<usize> = set.iter().copied().filter(|p| *p != k).collect();
        if !passes(&trial) {
            set = trial;
        }
    }
    if set.len() < 2 || passes(&set) || set.iter().any(|k| !passes(&[*k])) {
        return Err(internal(&format!(
            "the parts of {name} that fail only together could not be located"
        )));
    }
    Ok(FailingPart::Jointly(
        set.iter().map(|k| parts[*k].part.clone()).collect(),
    ))
}

/// [`ExistenceTest`] of `-x` (the rows of `-X`) against `b(U)`, `U = ker rows`
/// (every element when `rows` is empty), at one point over `field`. The
/// directions are the rows (in order) whose images are independent modulo
/// `b(U)`, completed by basis elements if the rows do not reach `b(span Q)`;
/// the components of `-X` along them are unique. Requires `-X in b(span Q)`.
#[allow(clippy::too_many_arguments)]
fn existence_test(
    field: &PrimeField,
    a: &[Vec<u64>],
    x: &[u64],
    rows: &[Vec<u64>],
    conditions: Vec<String>,
    blocks: &[(Vec<String>, usize)],
    names: &[String],
) -> Result<(ExistenceTest, usize, usize), StError> {
    let n = names.len();
    let unit = |k: usize| -> Vec<u64> {
        let mut v = vec![0; n];
        v[k] = 1;
        v
    };
    let allowed_basis: Vec<Vec<u64>> = if rows.is_empty() {
        (0..n).map(unit).collect()
    } else {
        linalg::nullspace(field, rows, n)
    };
    // images of the allowed directions (columns) and of the removed ones
    let av_cols: Vec<Vec<u64>> = allowed_basis
        .iter()
        .map(|v| linalg::mat_vec(field, a, v))
        .collect();
    let mut span = Echelon::new(field);
    let mut independent: Vec<Vec<u64>> = Vec::new();
    for c in &av_cols {
        if span.insert(c) {
            independent.push(c.clone());
        }
    }
    let rank = span.rank();
    let rank_with_x = {
        let mut s = span.clone();
        s.insert(x);
        s.rank()
    };
    let av_rows = linalg::transpose(&av_cols, a.len());
    let classes_of = |img: &[u64]| -> Vec<Vec<String>> {
        let mut where_ = Vec::new();
        let mut start = 0;
        for (cls, cnt) in blocks {
            let bi = &img[start..start + cnt];
            if bi.iter().any(|v| *v != 0) {
                let blv: Vec<Vec<u64>> = av_rows[start..start + cnt].to_vec();
                if !linalg::column_space_contains(field, &blv, bi, av_cols.len()) {
                    where_.push(cls.clone());
                }
            }
            start += cnt;
        }
        where_
    };
    // an observation, deciding nothing: the listed classes in which X is non-zero
    let x_nonzero_in = |cls: &[Vec<String>]| -> Vec<Vec<String>> {
        let mut out = Vec::new();
        let mut start = 0;
        for (c, cnt) in blocks {
            if cls.contains(c) && x[start..start + cnt].iter().any(|v| *v != 0) {
                out.push(c.clone());
            }
            start += cnt;
        }
        out
    };
    let mut dirs: Vec<(String, Vec<u64>, bool)> = Vec::new();
    for row in rows {
        let img = linalg::mat_vec(field, a, row);
        if !span.insert(&img) {
            continue;
        }
        let nz: Vec<usize> = (0..n).filter(|k| row[*k] != 0).collect();
        let name = if nz.len() == 1 {
            names[nz[0]].clone()
        } else {
            let mut s = nz
                .iter()
                .take(3)
                .map(|k| names[*k].clone())
                .collect::<Vec<_>>()
                .join("+");
            if nz.len() > 3 {
                s.push_str("...");
            }
            s
        };
        dirs.push((name, img, false));
    }
    for k in 0..n {
        let img = linalg::mat_vec(field, a, &unit(k));
        if span.insert(&img) {
            dirs.push((names[k].clone(), img, true));
        }
    }
    // -X = sum_i y_i b(u_i) + sum_j c_j b(e_j): unique (independent columns)
    let mut cols = independent.clone();
    cols.extend(dirs.iter().map(|d| d.1.clone()));
    let m = linalg::transpose(&cols, a.len());
    let y = linalg::solve(field, &m, &[x.to_vec()], cols.len(), true).map_err(|_| {
        internal("-X is not in b(span Q) at the analysis point although the anomaly test passed")
    })?;
    let comp = &y[0][independent.len()..];
    let per_direction = dirs
        .into_iter()
        .zip(comp)
        .map(|((direction, img, completion), c)| {
            let classes = classes_of(&img);
            ExistenceCondition {
                direction,
                met: *c == 0,
                x_nonzero_in: x_nonzero_in(&classes),
                classes,
                completion,
            }
        })
        .collect();
    Ok((
        ExistenceTest {
            conditions,
            rank,
            rank_with_x,
            per_direction,
        },
        allowed_basis.len(),
        rank,
    ))
}

#[allow(clippy::too_many_arguments)]
fn analyse(
    ctx: &OrderContext,
    data: &dyn ClassData,
    norm: &Normalisation,
    a_m: &ParametricMatrix,
    x_m: &ParametricMatrix,
    crows: &[ParametricMatrix],
    cparts: &[Vec<PartRows>],
    blocks: &[(Vec<String>, usize)],
    names: &[String],
    field: &PrimeField,
) -> Result<Plan, StError> {
    let point = if ctx.space.is_empty() {
        Vec::new()
    } else {
        ctx.space.random_points(field, 1, ctx.seed + 303).remove(0)
    };
    let a = a_m.at(&point);
    let n = names.len();
    let x: Vec<u64> = x_m.at(&point).iter().map(|r| field.neg(r[0])).collect();
    // necessary for every normalisation: -X in b(span Q)
    if !linalg::column_space_contains(field, &a, &x, n) {
        let report = match_breaking(ctx, data, false, 6)?.anomaly;
        return Err(StError::Anomaly(report));
    }
    let mut current: Vec<Vec<u64>> = Vec::new();
    let mut all_rows: Vec<Vec<u64>> = Vec::new();
    let mut imposed: Vec<String> = Vec::new();
    let mut first_failing: Option<(String, FailingPart)> = None;
    let (mut selection, mut dropped_all, mut fixed) = (Vec::new(), Vec::new(), Vec::new());
    let mut dropped_support = Vec::new();
    for ((cond, rows_m), parts) in norm.conditions.iter().zip(crows).zip(cparts) {
        let rows = if rows_m.shape().0 > 0 {
            rows_m.at(&point)
        } else {
            Vec::new()
        };
        all_rows.extend(rows.iter().cloned());
        let pivots = pivot_rows(field, &a, &current, &rows, n);
        fixed.push(pivots.len());
        let (chosen, dropped) = match norm.mode {
            Mode::Minimal => (pivots, Vec::new()),
            Mode::Full => {
                let mut trial = current.clone();
                trial.extend(rows.iter().cloned());
                // the necessary-and-sufficient test on the conditions so far, in full
                if consistent(field, &a, &trial, &x, n) {
                    ((0..rows.len()).collect(), Vec::new())
                } else {
                    if first_failing.is_none() {
                        // the first failure: every condition before this one was imposed in full
                        let part =
                            locate_part(field, &a, &current, &rows, parts, &x, n, cond.name())?;
                        first_failing = Some((cond.name().to_owned(), part));
                    }
                    if !norm.fallback {
                        // every condition before this one was imposed in full
                        let mut in_full = imposed.clone();
                        in_full.push(cond.name().to_owned());
                        let (test, _, _) =
                            existence_test(field, &a, &x, &trial, in_full, blocks, names)?;
                        if test.exists() {
                            return Err(internal(
                                "the consistency test and the rank test disagree",
                            ));
                        }
                        let (failing, failing_part) =
                            first_failing.expect("set at the first failure");
                        return Err(StError::NoSolution(Box::new(NoSolution {
                            failing,
                            failing_part,
                            test,
                        })));
                    }
                    let mut chosen = pivots.clone();
                    for k in 0..rows.len() {
                        if chosen.contains(&k) {
                            continue;
                        }
                        let mut att = chosen.clone();
                        att.push(k);
                        att.sort_unstable();
                        let mut t = current.clone();
                        t.extend(att.iter().map(|i| rows[*i].clone()));
                        if consistent(field, &a, &t, &x, n) {
                            chosen.push(k);
                        }
                    }
                    chosen.sort_unstable();
                    let dropped = (0..rows.len()).filter(|k| !chosen.contains(k)).collect();
                    (chosen, dropped)
                }
            }
        };
        let support: Vec<usize> = (0..n)
            .filter(|k| dropped.iter().any(|d: &usize| rows[*d][*k] != 0))
            .collect();
        dropped_support.push(support);
        let mut chosen = chosen;
        chosen.sort_unstable();
        current.extend(chosen.iter().map(|i| rows[*i].clone()));
        selection.push(chosen);
        dropped_all.push(dropped);
        imposed.push(cond.name().to_owned());
    }
    let rank_all = linalg::rank(field, &a);
    let (test, allowed, rank_allowed) =
        existence_test(field, &a, &x, &current, imposed, blocks, names)?;
    // the rows imposed are consistent by construction (mode Full: tested; mode Minimal: pivot equations only)
    if !test.exists() {
        return Err(internal(
            "the conditions as imposed admit no solution although each was tested consistent",
        ));
    }
    let existence = test
        .per_direction
        .iter()
        .filter(|c| !c.completion)
        .map(|c| (c.direction.clone(), c.classes.clone()))
        .collect();
    let stated = match first_failing {
        Some((failing, failing_part)) => {
            let every = norm
                .conditions
                .iter()
                .map(|c| c.name().to_owned())
                .collect();
            let (t, _, _) = existence_test(field, &a, &x, &all_rows, every, blocks, names)?;
            if t.exists() {
                return Err(internal(
                    "a condition was relaxed although every stated condition in full admits a solution",
                ));
            }
            Some(NoSolution {
                failing,
                failing_part,
                test: t,
            })
        }
        None => None,
    };
    Ok(Plan {
        selection,
        dropped: dropped_all,
        dropped_support,
        fixed,
        sizes: crows.iter().map(|m| m.shape().0).collect(),
        allowed,
        rank_allowed,
        rank_all,
        existence,
        unique: rank_allowed == allowed,
        rows: a.len(),
        test,
        stated,
    })
}

/// Solve `b DeltaS^(1) = -X_1` (module documentation) on `basis` (default the
/// context's `Q`), with `normalisation` (default [`standard_normalisation`]),
/// then verify `b DeltaS + X = 0` on independent physical samples.
///
/// # Errors
///
/// [`StError::Anomaly`] (`-X` outside `b(span Q)`), [`StError::NoSolution`]
/// (the conditions in full admit none, fallback off), [`StError::Verification`],
/// the matching layer. With the fallback, a relaxed solve is returned with
/// [`ExistenceOutcome::OnlyRelaxed`] and its flag.
pub fn solve_restoring(
    ctx: &OrderContext,
    data: &dyn ClassData,
    normalisation: Option<&Normalisation>,
    basis: Option<&Basis>,
    max_primes: usize,
) -> Result<RestoringResult, StError> {
    let basis = basis.unwrap_or(ctx.q());
    let owned;
    let norm = match normalisation {
        Some(n) => n,
        None => {
            owned = standard_normalisation(ctx.model, Mode::Full, true)?;
            &owned
        }
    };
    if ctx.model.is_symbolic() {
        // per power of N_g, certificates on the zero route's fields, never relaxed ([`graded`])
        return graded::solve(ctx, data, norm, basis, max_primes);
    }
    let counts = ctx.structure_counts(1)?;
    let images = ctx.b_images(basis)?;
    let names = basis.names();
    let n = basis.len();
    let plan: std::cell::RefCell<Option<Plan>> = std::cell::RefCell::new(None);
    let err: std::cell::RefCell<Option<StError>> = std::cell::RefCell::new(None);
    let breaking = Readout::finite();
    let prepare = |field: &PrimeField, sign: ISign| -> Result<Evaluator, MatchingError> {
        let run = || -> Result<Evaluator, StError> {
            let fp = ctx.fingerprinter(field, 4, sign)?;
            let blocks = ctx.blocks(&fp, &counts, 31, true)?;
            let a_m = ctx.rows(&fp, &images, &blocks)?;
            let x_m = data_rows(ctx, data, &breaking, &fp, &blocks)?;
            let mut crows = Vec::new();
            let mut cparts = Vec::new();
            for c in &norm.conditions {
                let (m, parts) = c.rows_by_part(ctx, basis, &fp)?;
                crows.push(m.padded(ctx.space.len()));
                cparts.push(parts);
            }
            if plan.borrow().is_none() {
                let layout: Vec<(Vec<String>, usize)> =
                    blocks.iter().map(|(c, s)| (c.clone(), s.n())).collect();
                let p = analyse(
                    ctx, data, norm, &a_m, &x_m, &crows, &cparts, &layout, &names, field,
                )?;
                *plan.borrow_mut() = Some(p);
            }
            let pl = plan.borrow();
            let pl = pl.as_ref().expect("analysed");
            let csel: Vec<ParametricMatrix> = crows
                .iter()
                .zip(&pl.selection)
                .filter(|(_, idx)| !idx.is_empty())
                .map(|(r, idx)| r.rows(idx))
                .collect();
            let c_m = if csel.is_empty() {
                None
            } else {
                Some(ParametricMatrix::vstack(&csel))
            };
            let unique = pl.unique;
            let f = field.clone();
            let extra_zero_rows = c_m.as_ref().map_or(0, |c| c.shape().0);
            let const_fac: Option<linalg::FactoredFullRank> =
                if unique && a_m.is_constant() && c_m.as_ref().is_none_or(|c| c.is_constant()) {
                    let nvars = a_m.terms().keys().next().map_or(0, Vec::len);
                    let mut lhs = a_m.at(&vec![1u64; nvars]);
                    if let Some(c) = &c_m {
                        let cn = c.terms().keys().next().map_or(0, Vec::len);
                        lhs.extend(c.at(&vec![1u64; cn]));
                    }
                    let fac = linalg::FactoredFullRank::new(&f, &lhs, n);
                    fac.is_full_rank().then_some(fac)
                } else {
                    None
                };
            Ok(Box::new(move |point: &[u64]| {
                let x_col = x_m.at_col0(point);
                let mut rhs: Vec<u64> = Vec::with_capacity(x_col.len() + extra_zero_rows);
                rhs.extend(x_col.into_iter().map(|v| f.neg(v)));
                rhs.resize(rhs.len() + extra_zero_rows, 0);
                if let Some(ref fac) = const_fac {
                    return match fac.solve_unique(&f, &rhs) {
                        Ok(sol) => Ok(sol),
                        Err(None) => Err(MatchingError::NotInSpan {
                            what: "restoring counterterm at a reconstruction point (inconsistent at this point and prime although the existence test passed at the analysis point: a special point, not a decision of non-existence)".into(),
                            classes: Vec::new(),
                        }),
                        Err(Some(free)) => Err(MatchingError::Kernel {
                            what: "restoring counterterm".into(),
                            dimension: free.len(),
                            free: Vec::new(),
                            classes: Vec::new(),
                        }),
                    };
                }
                let mut lhs = a_m.at(point);
                if let Some(c) = &c_m {
                    lhs.extend(c.at(point));
                }
                match linalg::solve(&f, &lhs, &[rhs], n, unique) {
                    Ok(x) => Ok(x.into_iter().next().expect("one column")),
                    // existence was decided at the analysis point; an inconsistency here is a property of this point
                    Err(None) => Err(MatchingError::NotInSpan {
                        what: "restoring counterterm at a reconstruction point (inconsistent at this point and prime although the existence test passed at the analysis point: a special point, not a decision of non-existence)".into(),
                        classes: Vec::new(),
                    }),
                    Err(Some(free)) => Err(MatchingError::Kernel {
                        what: "restoring counterterm".into(),
                        dimension: free.len(),
                        free: Vec::new(),
                        classes: Vec::new(),
                    }),
                }
            }))
        };
        run().map_err(|e| {
            let msg = e.to_string();
            *err.borrow_mut() = Some(e);
            MatchingError::Layer(msg)
        })
    };
    let mut supports = Vec::new();
    for e in &basis.elements {
        supports.push(ctx.support(&e.functional)?);
    }
    let polys = match ctx.reconstruct(prepare, &supports, max_primes) {
        Ok(p) => p,
        Err(e) => {
            let named: Vec<(String, Vec<Vec<String>>)> = basis
                .elements
                .iter()
                .map(|e| (e.name.clone(), e.classes.clone()))
                .collect();
            return Err(err.into_inner().unwrap_or(StError::Matching(
                e.naming_outputs("restoring counterterm", &named),
            )));
        }
    };
    let pl = plan.into_inner().expect("analysed");
    let conditions: Vec<ConditionReport> = norm
        .conditions
        .iter()
        .zip(&pl.selection)
        .zip(&pl.sizes)
        .zip(&pl.dropped)
        .zip(&pl.fixed)
        .map(|((((c, idx), total), dropped), fixed)| ConditionReport {
            name: c.name().to_owned(),
            description: c.description().to_owned(),
            rows: *total,
            applied: idx.clone(),
            relaxed: !dropped.is_empty(),
            dropped: dropped.clone(),
            fixed: *fixed,
        })
        .collect();
    let coefficients: BTreeMap<String, Polynomial> = names.iter().cloned().zip(polys).collect();
    verify_restoring(ctx, data, &images, basis, &coefficients, max_primes)?;
    let relaxed: Vec<String> = conditions
        .iter()
        .filter(|c| c.relaxed)
        .map(|c| c.name.clone())
        .collect();
    let outcome = match pl.stated {
        None if relaxed.is_empty() => ExistenceOutcome::Exists(pl.test),
        Some(stated) if !relaxed.is_empty() => {
            // the exact measured component: the relaxed solution on the elements of the dropped equations
            let mut values = BTreeMap::new();
            let mut values_text = BTreeMap::new();
            for k in pl.dropped_support.iter().flatten() {
                let name = &names[*k];
                if let Some(p) = coefficients.get(name).filter(|p| !p.is_empty()) {
                    values_text.insert(name.clone(), ctx.space.expression(p).to_string());
                    values.insert(name.clone(), p.clone());
                }
            }
            ExistenceOutcome::OnlyRelaxed {
                stated,
                relaxed: pl.test,
                values,
                values_text,
            }
        }
        _ => {
            return Err(internal(
                "a relaxation without a failed test on the stated conditions, or the converse",
            ));
        }
    };
    Ok(RestoringResult {
        graded: None,
        relaxed,
        basis: basis.clone(),
        coefficients,
        conditions,
        unknowns: n,
        allowed: pl.allowed,
        rank_allowed: pl.rank_allowed,
        rank_all: pl.rank_all,
        existence_total: pl.rank_all - pl.rank_allowed,
        existence: pl.existence,
        rows: pl.rows,
        outcome,
    })
}

/// `b DeltaS + X = 0` on two independent physical samples of every
/// ghost-number-1 class (`D = 4`, verification prime; `b DeltaS = sum r_alpha
/// b Q_alpha`).
fn verify_restoring(
    ctx: &OrderContext,
    data: &dyn ClassData,
    images: &[LocalFunctional],
    basis: &Basis,
    coefficients: &BTreeMap<String, Polynomial>,
    max_primes: usize,
) -> Result<(), StError> {
    let elements: Vec<Element> = basis
        .elements
        .iter()
        .zip(images)
        .map(|(e, img)| Element {
            functional: img.clone(),
            ..e.clone()
        })
        .collect();
    let bds = combine(ctx, &elements, coefficients)?;
    let field = ctx.prime(max_primes)?;
    let fp = ctx.fingerprinter(&field, 4, ISign::Plus)?;
    let mut bad = Vec::new();
    for c in ctx.classes(1)? {
        let smp = physical_samples(&fp, &layer!(fp.samples(&c, 2, 531))?)?;
        let x = crate::matching::vertex_values(ctx, data, &Readout::finite(), &c, &fp, &smp)?;
        let b = if bds.is_zero() {
            vec![0; smp.n()]
        } else {
            layer!(fp.functional(&bds, &smp))?
        };
        if b.iter().zip(&x).any(|(u, v)| field.add(*u, *v) != 0) {
            bad.push(c);
        }
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(StError::Verification(bad))
    }
}

// ============================================================================================ rank on classes

/// One ghost-number-1 class in [`RestoringRank`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassRank {
    /// The class (canonical order of the model's leg classes).
    pub class: Vec<String>,
    /// Rows of `b(span Q)` on the class (`D = 4` samples, physical legs).
    pub rows: usize,
    /// The rank of those rows: `> 0` when `b Q` has a four-dimensional local
    /// structure on the class (the class can fix an unknown at all).
    pub rank: usize,
    /// Whether the class is among the admitted ones.
    pub admitted: bool,
    /// The rank its rows add to the admitted rows and the normalisation.
    pub gain: usize,
    /// Whether the full system loses rank without this class (every other
    /// class and the normalisation kept): no other class can stand in for it.
    pub indispensable: bool,
}

/// An unknown `r_alpha` the admitted rows and the normalisation leave free.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UnfixedUnknown {
    /// The element of `Q`.
    pub name: String,
    /// The classes each of which ALONE, added to the admitted rows, fixes it.
    pub fixed_by_one: Vec<Vec<String>>,
    /// The classes whose rows involve it (a non-zero column).
    pub involved: Vec<Vec<String>>,
    /// Whether every class together fixes it.
    pub fixed_with_all: bool,
}

/// The rank of the restoring solve `b DeltaS = -P X` (`D = 4`) restricted to
/// the rows of some ghost-number-1 classes, with the normalisation's rows
/// (mode full: every condition row, the fallback is not consulted): what the
/// admitted classes fix, and per unknown left free the classes that would fix
/// it ([`restoring_rank_on_classes`]). One prime, one point of the
/// parameters (a rank, not a solution).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RestoringRank {
    /// The elements of `Q` (the unknowns), in order.
    pub names: Vec<String>,
    /// The normalisation's rows and their rank.
    pub normalisation_rows: usize,
    /// The rank of the normalisation's rows alone.
    pub rank_normalisation: usize,
    /// The rank of the admitted classes' rows with the normalisation.
    pub rank_admitted: usize,
    /// The rank of every class's rows with the normalisation (`names.len()`:
    /// the full solve is unique).
    pub rank_all: usize,
    /// Every ghost-number-1 class.
    pub classes: Vec<ClassRank>,
    /// The unknowns the admitted rows leave free.
    pub unfixed: Vec<UnfixedUnknown>,
    /// A sufficient set of classes: the admitted ones, then (greedy, fewest
    /// legs first, then by name) each class that raises the rank, until the
    /// rank of every class is reached. Every indispensable class is in it.
    pub sufficient: Vec<Vec<String>>,
}

fn sorted_class(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

/// [`RestoringRank`] of the classes `admitted` (field lists, any order; each
/// must be a ghost-number-1 class of the model) under `normalisation`, on
/// `basis` (default `Q`).
///
/// # Errors
///
/// An admitted class that is not a ghost-number-1 class; the matching layer.
pub fn restoring_rank_on_classes(
    ctx: &OrderContext,
    admitted: &[Vec<String>],
    normalisation: &Normalisation,
    basis: Option<&Basis>,
) -> Result<RestoringRank, StError> {
    if !ctx.model.is_symbolic() {
        return rank_on_classes_in(ctx, admitted, normalisation, basis, &ctx.prime(0)?);
    }
    // In the decision fields on the sm_ng path: the ranks, the unknowns left free and the sufficient
    // classes in every field of the one function, equal (boundary sm_ng.restoring_certificate; the
    // operands, the b images of the basis and the normalisation's rows, are exact)
    let ranks = crate::exact::in_decision(|| {
        crate::exact::decision_fields()
            .iter()
            .map(|df| rank_on_classes_in(ctx, admitted, normalisation, basis, &df.field))
            .collect::<Result<Vec<_>, _>>()
    })?;
    crate::ng_cert::agreed(
        crate::ng_cert::Boundary::RestoringCertificate,
        &crate::ng_cert::Producer::Exact,
        &ranks,
    )
    .map_err(|e| StError::RestoringUndecided(format!("the rank on classes: {e}")))?;
    Ok(ranks.into_iter().next().expect("the fields of the one function"))
}

/// [`restoring_rank_on_classes`] in one field.
fn rank_on_classes_in(
    ctx: &OrderContext,
    admitted: &[Vec<String>],
    normalisation: &Normalisation,
    basis: Option<&Basis>,
    field: &PrimeField,
) -> Result<RestoringRank, StError> {
    let basis = basis.unwrap_or(ctx.q());
    let names = basis.names();
    let n = basis.len();
    let field = field.clone();
    let fp = ctx.fingerprinter(&field, 4, ISign::Plus)?;
    let counts = ctx.structure_counts(1)?;
    let images = ctx.b_images(basis)?;
    let blocks = ctx.blocks(&fp, &counts, 31, true)?;
    let a_m = ctx.rows(&fp, &images, &blocks)?;
    let point = if ctx.space.is_empty() {
        Vec::new()
    } else {
        ctx.space.random_points(&field, 1, ctx.seed + 303).remove(0)
    };
    let a = a_m.at(&point);
    let mut crows = Vec::new();
    for c in &normalisation.conditions {
        let r = c.rows(ctx, basis, &fp)?.padded(ctx.space.len());
        if r.shape().0 > 0 {
            crows.extend(r.at(&point));
        }
    }
    let want: Vec<Vec<String>> = admitted.iter().map(|c| sorted_class(c)).collect();
    let known: Vec<Vec<String>> = blocks.iter().map(|(c, _)| sorted_class(c)).collect();
    if let Some(c) = want.iter().find(|c| !known.contains(c)) {
        return Err(StError::Matching(MatchingError::Layer(format!(
            "the rank on classes: {} is not a ghost-number-1 class of the model",
            c.join(" ")
        ))));
    }
    // per class: its rows reduced to an echelon basis
    let mut per: Vec<(Vec<String>, usize, Echelon, bool)> = Vec::new();
    let mut start = 0;
    for (c, smp) in &blocks {
        let k = smp.n();
        let mut e = Echelon::new(&field);
        for r in &a[start..start + k] {
            e.insert(r);
        }
        start += k;
        let adm = want.contains(&sorted_class(c));
        per.push((c.clone(), k, e, adm));
    }
    let mut cond = Echelon::new(&field);
    for r in &crows {
        cond.insert(r);
    }
    let add = |base: &Echelon, e: &Echelon| -> Echelon {
        let mut out = base.clone();
        for (_, r) in &e.rows {
            if out.rank() == n {
                break;
            }
            out.insert(r);
        }
        out
    };
    let mut base = cond.clone();
    for (_, _, e, adm) in &per {
        if *adm {
            base = add(&base, e);
        }
    }
    let mut all = cond.clone();
    for (_, _, e, _) in &per {
        all = add(&all, e);
    }
    let unit = |k: usize| -> Vec<u64> {
        let mut v = vec![0; n];
        v[k] = 1;
        v
    };
    let fixed_in = |e: &Echelon, k: usize| e.reduce(&unit(k)).iter().all(|x| *x == 0);
    let free: Vec<usize> = (0..n).filter(|k| !fixed_in(&base, *k)).collect();
    // the rank of the full system without each class ("all but one" by halves)
    let mut without = vec![0usize; per.len()];
    {
        let echs: Vec<&Echelon> = per.iter().map(|p| &p.2).collect();
        fn all_but_one(
            echs: &[&Echelon],
            lo: usize,
            hi: usize,
            acc: &Echelon,
            add: &dyn Fn(&Echelon, &Echelon) -> Echelon,
            out: &mut [usize],
        ) {
            if hi - lo == 1 {
                out[lo] = acc.rank();
                return;
            }
            let mid = (lo + hi) / 2;
            let mut left = acc.clone();
            for e in &echs[mid..hi] {
                left = add(&left, e);
            }
            all_but_one(echs, lo, mid, &left, add, out);
            let mut right = acc.clone();
            for e in &echs[lo..mid] {
                right = add(&right, e);
            }
            all_but_one(echs, mid, hi, &right, add, out);
        }
        if !echs.is_empty() {
            all_but_one(&echs, 0, echs.len(), &cond, &add, &mut without);
        }
    }
    let mut classes = Vec::new();
    let mut by_one: BTreeMap<usize, Vec<Vec<String>>> = BTreeMap::new();
    for (i, (c, k, e, adm)) in per.iter().enumerate() {
        let with = add(&base, e);
        if !adm {
            for a in &free {
                if fixed_in(&with, *a) {
                    by_one.entry(*a).or_default().push(c.clone());
                }
            }
        }
        classes.push(ClassRank {
            class: c.clone(),
            rows: *k,
            rank: e.rank(),
            admitted: *adm,
            gain: with.rank() - base.rank(),
            indispensable: without[i] < all.rank(),
        });
    }
    let unfixed = free
        .iter()
        .map(|a| UnfixedUnknown {
            name: names[*a].clone(),
            fixed_by_one: by_one.get(a).cloned().unwrap_or_default(),
            involved: per
                .iter()
                .filter(|(_, _, e, _)| e.rows.iter().any(|(_, r)| r[*a] != 0))
                .map(|(c, _, _, _)| c.clone())
                .collect(),
            fixed_with_all: fixed_in(&all, *a),
        })
        .collect();
    let mut order: Vec<usize> = (0..per.len()).filter(|i| !per[*i].3).collect();
    order.sort_by(|x, y| (per[*x].0.len(), &per[*x].0).cmp(&(per[*y].0.len(), &per[*y].0)));
    let mut sufficient: Vec<Vec<String>> =
        per.iter().filter(|p| p.3).map(|p| p.0.clone()).collect();
    let mut grow = base.clone();
    for i in order {
        if grow.rank() == all.rank() {
            break;
        }
        let next = add(&grow, &per[i].2);
        if next.rank() > grow.rank() {
            grow = next;
            sufficient.push(per[i].0.clone());
        }
    }
    Ok(RestoringRank {
        names,
        normalisation_rows: crows.len(),
        rank_normalisation: cond.rank(),
        rank_admitted: base.rank(),
        rank_all: all.rank(),
        classes,
        unfixed,
        sufficient,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The class condition of an existence condition is not sufficient for it (the example of
    /// [`ExistenceCondition`]): two unknowns, both constrained (`b(U) = 0`), images `(1, 1)` and `(1, 0)` on two
    /// one-row classes, `-X = c (1, 1) - c (1, 0) = (0, c)`. The second direction is listed in the first class
    /// only, where `X` vanishes, and its component is `-c`, not zero; no solution under the conditions.
    #[test]
    fn the_class_condition_is_not_sufficient() {
        let f = PrimeField::standard();
        let c = 7;
        let a = vec![vec![1, 1], vec![1, 0]];
        let x = vec![0, c];
        let rows = vec![vec![1, 0], vec![0, 1]];
        let blocks = vec![(vec!["c1".to_owned()], 1), (vec!["c2".to_owned()], 1)];
        let names = vec!["e1".to_owned(), "e2".to_owned()];
        let (t, allowed, rank) =
            existence_test(&f, &a, &x, &rows, vec!["N".into()], &blocks, &names).unwrap();
        assert_eq!((allowed, rank, t.rank_with_x), (0, 0, 1));
        assert!(!t.exists());
        let e2 = t
            .per_direction
            .iter()
            .find(|d| d.direction == "e2")
            .unwrap();
        assert_eq!(e2.classes, vec![vec!["c1".to_owned()]]);
        assert!(
            e2.x_nonzero_in.is_empty(),
            "X vanishes in the class listed for e2"
        );
        assert!(
            !e2.met,
            "and yet the component of -X along b(e2) is not zero"
        );
        let e1 = t
            .per_direction
            .iter()
            .find(|d| d.direction == "e1")
            .unwrap();
        assert!(!e1.met && e1.x_nonzero_in == vec![vec!["c2".to_owned()]]);
    }

    fn part(factor: &str) -> ConditionPart {
        ConditionPart {
            factors: vec![factor.to_owned()],
            leg_class: vec![factor.to_owned(), factor.to_owned()],
            description: format!("part {factor}"),
        }
    }

    /// The failing part of a divided condition (package zero-existence, step 2): rows of `b Q` (`a`), `-X`,
    /// condition rows removing one unknown each, one part per row. (i) one part fails alone: named, not the
    /// part before it that passes; (ii) two parts fail only together (each unknown alone reproduces `-X`): both
    /// named, a harmless part before them left out (minimal by deletion); (iii) no parts: the whole condition.
    #[test]
    fn the_failing_part_is_located() {
        let f = PrimeField::standard();
        let rows = vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]];
        let parts = |names: &[&str]| -> Vec<PartRows> {
            names
                .iter()
                .enumerate()
                .map(|(k, n)| PartRows {
                    part: part(n),
                    rows: vec![k],
                })
                .collect()
        };
        // (i) b(e1) = (1, 0), b(e2) = (0, 1), b(e3) = 0; -X = (0, 1): removing e1 passes, removing e2 fails
        let a = vec![vec![1, 0, 0], vec![0, 1, 0]];
        let x = vec![0, 1];
        let got = locate_part(&f, &a, &[], &rows, &parts(&["A", "B", "C"]), &x, 3, "N2").unwrap();
        assert_eq!(got, FailingPart::One(part("B")));
        assert_eq!(got.factors(), ["B"]);
        // (ii) b(e1) = 0, b(e2) = b(e3) = 1 on one row; -X = 1: only removing e2 and e3 together fails
        let a = vec![vec![0, 1, 1]];
        let x = vec![1];
        let got = locate_part(&f, &a, &[], &rows, &parts(&["A", "B", "C"]), &x, 3, "N2").unwrap();
        assert_eq!(got, FailingPart::Jointly(vec![part("B"), part("C")]));
        assert_eq!(got.factors(), ["B", "C"]);
        // (ii') the same after a condition before that already removed e3: then removing e2 fails alone
        let got = locate_part(
            &f,
            &a,
            &[vec![0, 0, 1]],
            &rows[..2],
            &parts(&["A", "B"]),
            &x,
            3,
            "N2",
        )
        .unwrap();
        assert_eq!(got, FailingPart::One(part("B")));
        // (iii) a condition without parts
        let got = locate_part(&f, &a, &[], &rows, &[], &x, 3, "N4").unwrap();
        assert_eq!(got, FailingPart::Whole);
        assert!(got.factors().is_empty());
        // a part naming a row the condition does not have is refused
        let bad = vec![PartRows {
            part: part("A"),
            rows: vec![5],
        }];
        assert!(locate_part(&f, &a, &[], &rows, &bad, &x, 3, "N2").is_err());
    }

    /// The text of a refusal names the part (one, or several together) and stays as before for a condition
    /// without parts.
    #[test]
    fn the_refusal_names_the_failing_part() {
        let test = ExistenceTest {
            conditions: vec!["N1".into(), "N2".into()],
            rank: 3,
            rank_with_x: 4,
            per_direction: Vec::new(),
        };
        let ns = |failing_part| NoSolution {
            failing: "N2".into(),
            failing_part,
            test: test.clone(),
        };
        let one = ns(FailingPart::One(part("W"))).to_string();
        assert!(
            one.contains("fails from N2 on, at its part of gauge factor W (leg class W W: part W) (the test fails with that part alone after the conditions before N2) (rank b(U) = 3"),
            "{one}"
        );
        let both = ns(FailingPart::Jointly(vec![part("W"), part("B")])).to_string();
        assert!(
            both.contains("fails from N2 on, only when its parts of gauge factor W (leg class W W: part W) and of gauge factor B (leg class B B: part B) are taken together"),
            "{both}"
        );
        let whole = ns(FailingPart::Whole).to_string();
        assert!(whole.contains("fails from N2 on (rank b(U) = 3"), "{whole}");
        assert!(
            both.contains("; a minimal set found by deletion in the solve's order: another minimal set may exist) (rank b(U) = 3"),
            "{both}"
        );
    }

    fn labelled_part(factors: &[&str], leg_class: &[&str], description: &str) -> ConditionPart {
        ConditionPart {
            factors: factors.iter().map(|s| (*s).to_owned()).collect(),
            leg_class: leg_class.iter().map(|s| (*s).to_owned()).collect(),
            description: description.to_owned(),
        }
    }

    /// The text of a part (step 2b): no factor named, two factors (the kinetic mixing of two abelian factors), one
    /// factor without a leg class, and neither (a child of a group that names none).
    #[test]
    fn a_part_reads_as_its_factors_and_leg_class() {
        let cases = [
            (
                labelled_part(&[], &["X", "X"], "d"),
                "no gauge factor named (leg class X X: d)",
            ),
            (
                labelled_part(&["A", "B"], &["A", "B"], "mixing"),
                "gauge factors A and B (leg class A B: mixing)",
            ),
            (
                labelled_part(&["A"], &[], "no leg class"),
                "gauge factor A (no leg class)",
            ),
            (
                labelled_part(&[], &[], "an unlabelled child"),
                "no gauge factor named (an unlabelled child)",
            ),
            (
                labelled_part(&["W"], &["W", "gh_W", "src_W"], "vertex"),
                "gauge factor W (leg class W gh_W src_W: vertex)",
            ),
        ];
        for (p, want) in cases {
            assert_eq!(p.text(), want, "{p:?}");
        }
    }

    /// `FailingPart::factors` names each factor once, in the order of the parts.
    #[test]
    fn the_factors_are_named_once_in_order() {
        let w = labelled_part(&["W"], &["W", "W"], "w");
        let ab = labelled_part(&["A", "B"], &["A", "B"], "ab");
        let b = labelled_part(&["B"], &["B", "B"], "b");
        let w2 = labelled_part(&["W"], &["W", "gh_W", "src_W"], "w2");
        let none = labelled_part(&[], &[], "none");
        let got = FailingPart::Jointly(vec![w, ab.clone(), b, w2, none.clone()]);
        assert_eq!(got.factors(), ["W", "A", "B"]);
        assert_eq!(FailingPart::One(ab).factors(), ["A", "B"]);
        assert!(FailingPart::One(none).factors().is_empty());
    }

    /// `locate_part` fails closed when the condition fails but not with all of its parts together (a failing row
    /// that no part covers): an internal error, never a part (step 2b).
    #[test]
    fn uncovered_failing_rows_are_refused() {
        let f = PrimeField::standard();
        let rows = vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]];
        // b(e1) = (1, 0), b(e2) = (0, 1), b(e3) = 0; -X = (0, 1): only removing e2 fails
        let a = vec![vec![1, 0, 0], vec![0, 1, 0]];
        let x = vec![0, 1];
        let covered = vec![
            PartRows {
                part: part("A"),
                rows: vec![0],
            },
            PartRows {
                part: part("C"),
                rows: vec![2],
            },
        ];
        match locate_part(&f, &a, &[], &rows, &covered, &x, 3, "N2") {
            Err(StError::Matching(MatchingError::Layer(m))) => {
                assert!(m.contains("N2 fails, but not with all of its parts taken together (rows outside every part)"), "{m}");
                assert!(m.ends_with("(refused)"), "{m}");
            }
            other => panic!("an uncovered failing row must be refused: {other:?}"),
        }
        // the same rows with row 1 covered: located
        let mut full = covered.clone();
        full.insert(
            1,
            PartRows {
                part: part("B"),
                rows: vec![1],
            },
        );
        assert_eq!(
            locate_part(&f, &a, &[], &rows, &full, &x, 3, "N2").unwrap(),
            FailingPart::One(part("B"))
        );
    }
}
