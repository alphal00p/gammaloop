//! The projected solve of the singular part at the target order `T` (at `l =
//! T`, with the projectors of [`crate::projectors`]).
//!
//! At `T` the singular part is solved on the counterterm basis `Q` from the
//! projections of the class data on complete barred structure sets. The
//! ghost-number-0 classes alone do not fix it: elements of `Q` without a row
//! there (50 for one family, 289 for three, measured on the order-1 data) and
//! a kernel (`gh_W H src_H`) remain. With the rows of the physical pole
//! identity on the ghost-number-1 classes (the projected rules of `b Q_a`
//! against the projections of `-pole(1)` there) the solve is unique and equals
//! the fit. Therefore [`solve_at_target`] refuses, by name, a solve without
//! those rows ([`TargetError::NoPoleIdentity`]), a solve whose identity rows
//! miss a ghost-number-1 class it was asked to cover
//! ([`TargetError::MissingIdentityClass`]), and runs the projector's solve
//! only in [`SolveMode::Unique`] (an element without a row or a kernel is
//! refused by name, [`ProjectorError::Unfixed`] / [`ProjectorError::Kernel`]).
//!
//! The rows are built by [`TargetRows::build`] from the order context, the
//! basis, a four-dimensional fingerprinter at the parameter point of the solve
//! and the class data (any [`ClassData`] with its readout): per class the
//! projected rules of the basis elements supported on it (their rank must be
//! the class's structure count, else refused) and the projections of the data.

use thiserror::Error;

use crate::{
    classes,
    exact::PrimeField,
    fingerprint::{FingerprintError, Fingerprinter},
    matching::{Basis, ClassData, MatchingError, OrderContext},
    projectors::{
        ProjectedSolve, Projector, ProjectorError, SolveMode, StructureSet, projected_solve,
    },
    readout::Readout,
};

/// `(class, M with one column per basis element, s)`.
pub type ClassRows = (Vec<String>, Vec<Vec<u64>>, Vec<u64>);

/// Errors of the target solve (each names what is missing).
#[derive(Debug, Error)]
pub enum TargetError {
    /// The solve was asked without the rows of the pole identity of the
    /// ghost-number-1 classes.
    #[error(
        "{what}: the singular part at T is solved with the pole-identity rows of the ghost-number-1 classes; none given ({ghost0} ghost-number-0 classes only): refused (the ghost-number-0 classes alone leave basis elements without a row and a kernel)"
    )]
    NoPoleIdentity {
        /// What was solved.
        what: String,
        /// The number of ghost-number-0 classes given.
        ghost0: usize,
    },
    /// Ghost-number-1 classes asked for without identity rows.
    #[error("{what}: no pole-identity rows for the ghost-number-1 classes {classes:?}")]
    MissingIdentityClass {
        /// What was solved.
        what: String,
        /// The classes.
        classes: Vec<Vec<String>>,
    },
    /// A class of the wrong ghost number.
    #[error("{what}: the class {class:?} has ghost number {ghost}, expected {expected}")]
    Ghost {
        /// What was solved.
        what: String,
        /// The class.
        class: Vec<String>,
        /// Its ghost number.
        ghost: i32,
        /// The ghost number expected.
        expected: i32,
    },
    /// The projected rules of a class do not reach its structure count.
    #[error(
        "{what}: the projected rules on {class:?} have rank {rank}, its structure count is {count}"
    )]
    Rank {
        /// What was solved.
        what: String,
        /// The class.
        class: Vec<String>,
        /// The rank.
        rank: usize,
        /// The structure count (minus the margin).
        count: usize,
    },
    /// A ghost-number-0 class without a structure count.
    #[error("{what}: the class {class:?} has no structure count in the order context")]
    NoCount {
        /// What was solved.
        what: String,
        /// The class.
        class: Vec<String>,
    },
    /// The projectors.
    #[error(transparent)]
    Projector(#[from] ProjectorError),
    /// The matching layer.
    #[error(transparent)]
    Matching(#[from] MatchingError),
    /// The fingerprints.
    #[error(transparent)]
    Fingerprint(#[from] FingerprintError),
}

/// The rows of a target solve.
#[derive(Clone, Debug)]
pub struct TargetRows {
    /// The basis element names (columns).
    pub names: Vec<String>,
    /// Per element, the classes on which it (or, for identity rows, its `b`
    /// image) has a non-zero rule.
    pub support: Vec<Vec<Vec<String>>>,
    /// The rows of the ghost-number-0 classes.
    pub ghost0: Vec<ClassRows>,
    /// The rows of the pole identity on the ghost-number-1 classes.
    pub identity: Vec<ClassRows>,
    /// The ghost-number-1 classes the identity rows must cover.
    pub identity_classes: Vec<Vec<String>>,
}

fn ghost(ctx: &OrderContext<'_>, class: &[String]) -> Result<i32, TargetError> {
    let fields = ctx.model.fields();
    let mut g = 0;
    for x in class {
        g += fields
            .field(x)
            .map_err(|e| MatchingError::Layer(format!("{x}: {e}")))?
            .ghost_number;
    }
    Ok(g)
}

fn widen(cols: &[usize], n: usize, m: &[Vec<u64>]) -> Vec<Vec<u64>> {
    m.iter()
        .map(|row| {
            let mut full = vec![0; n];
            for (a, v) in cols.iter().zip(row) {
                full[*a] = *v;
            }
            full
        })
        .collect()
}

impl TargetRows {
    /// The rows of the ghost-number-0 classes `ghost0` (the fit of `readout`,
    /// negated when `negate`: `C` is the fit of `-pole(1)`) and of the pole
    /// identity on the ghost-number-1 classes `ghost1` (the projected rules
    /// of `b Q_a`, from [`OrderContext::b_images`], against the projections of
    /// `-readout` of the data there). `fp`: four-dimensional, over the prime
    /// of the structure sets, at the parameter point of the solve.
    ///
    /// # Errors
    ///
    /// A class of the wrong ghost number; a rank below the structure count;
    /// the layers below.
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        ctx: &OrderContext<'_>,
        q: &Basis,
        fp: &Fingerprinter,
        data: &dyn ClassData,
        readout: &Readout,
        negate: bool,
        ghost0: &[Vec<String>],
        ghost1: &[Vec<String>],
        what: &str,
    ) -> Result<Self, TargetError> {
        let model = ctx.model;
        let f = PrimeField::standard();
        let counts: std::collections::BTreeMap<Vec<String>, usize> = ctx
            .structure_counts(0)?
            .into_iter()
            .map(|(c, n)| (c, n.saturating_sub(ctx.margin)))
            .collect();
        let funcs = q.functionals();
        let n = funcs.len();
        let mut support: Vec<Vec<Vec<String>>> =
            q.elements.iter().map(|e| e.classes.clone()).collect();
        let mut rows0 = Vec::new();
        for cls in ghost0 {
            let class = classes::canonical(model, cls);
            let g = ghost(ctx, &class)?;
            if g != 0 {
                return Err(TargetError::Ghost {
                    what: what.into(),
                    class,
                    ghost: g,
                    expected: 0,
                });
            }
            let set = StructureSet::build(model, &class, &f)?;
            let proj = Projector::new(&set, fp)?;
            let cols: Vec<usize> = (0..n).filter(|a| support[*a].contains(&class)).collect();
            let sub: Vec<_> = cols.iter().map(|a| funcs[*a].clone()).collect();
            let (draws, m_sub, rank) = proj.stable_rows(&sub, 2, 24)?;
            let count = *counts.get(&class).ok_or_else(|| TargetError::NoCount {
                what: what.into(),
                class: class.clone(),
            })?;
            if rank != count {
                return Err(TargetError::Rank {
                    what: what.into(),
                    class,
                    rank,
                    count,
                });
            }
            let mut s = proj.data_rows(data, readout, draws)?;
            if negate {
                s = s.into_iter().map(|v| f.neg(v)).collect();
            }
            rows0.push((class, widen(&cols, n, &m_sub), s));
        }
        let mut rows1 = Vec::new();
        let mut identity_classes = Vec::new();
        if !ghost1.is_empty() {
            let bq = ctx.b_images(q)?;
            for cls in ghost1 {
                let class = classes::canonical(model, cls);
                let g = ghost(ctx, &class)?;
                if g != 1 {
                    return Err(TargetError::Ghost {
                        what: what.into(),
                        class,
                        ghost: g,
                        expected: 1,
                    });
                }
                let set = StructureSet::build(model, &class, &f)?;
                let proj = Projector::new(&set, fp)?;
                let probe = fp.samples(&class, 3, 99)?;
                let mut cols = Vec::new();
                for (a, b) in bq.iter().enumerate() {
                    if fp.functional(b, &probe)?.iter().any(|v| *v != 0) {
                        cols.push(a);
                    }
                }
                for a in &cols {
                    support[*a].push(class.clone());
                }
                let sub: Vec<_> = cols.iter().map(|a| bq[*a].clone()).collect();
                let (draws, m_sub, _) = proj.stable_rows(&sub, 2, 24)?;
                // the physical pole identity: P[b C] = -pole(1) on the ghost-number-1 class
                let s: Vec<u64> = proj
                    .data_rows(data, readout, draws)?
                    .into_iter()
                    .map(|v| f.neg(v))
                    .collect();
                identity_classes.push(class.clone());
                rows1.push((class, widen(&cols, n, &m_sub), s));
            }
        }
        Ok(TargetRows {
            names: q.names(),
            support,
            ghost0: rows0,
            identity: rows1,
            identity_classes,
        })
    }

    /// The same rows without the pole identity (for a control: the solve
    /// refuses them).
    pub fn without_identity(&self) -> Self {
        let mut out = self.clone();
        out.identity.clear();
        out.identity_classes.clear();
        out
    }
}

/// The unique projected solve at `T` with the pole-identity rows (module
/// documentation). The residual `s - M y` per class is the C5 check at `T`: a
/// non-zero residual is refused, naming its classes
/// ([`ProjectorError::Residual`]).
///
/// # Errors
///
/// [`TargetError::NoPoleIdentity`] without identity rows,
/// [`TargetError::MissingIdentityClass`] when a ghost-number-1 class the rows
/// must cover has none, and the projector's refusals of a non-unique solve
/// and of a non-zero residual.
pub fn solve_at_target(
    f: &PrimeField,
    rows: &TargetRows,
    what: &str,
) -> Result<ProjectedSolve, TargetError> {
    if rows.identity.is_empty() {
        return Err(TargetError::NoPoleIdentity {
            what: what.into(),
            ghost0: rows.ghost0.len(),
        });
    }
    let missing: Vec<Vec<String>> = rows
        .identity_classes
        .iter()
        .filter(|c| {
            !rows
                .identity
                .iter()
                .any(|(k, m, _)| k == *c && !m.is_empty())
        })
        .cloned()
        .collect();
    if !missing.is_empty() {
        return Err(TargetError::MissingIdentityClass {
            what: what.into(),
            classes: missing,
        });
    }
    let all: Vec<ClassRows> = rows
        .ghost0
        .iter()
        .chain(rows.identity.iter())
        .cloned()
        .collect();
    Ok(projected_solve(
        f,
        &all,
        &rows.names,
        &rows.support,
        what,
        SolveMode::Unique,
    )?)
}
