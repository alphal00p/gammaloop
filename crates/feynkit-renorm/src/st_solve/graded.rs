//! The restoring solve of a model with a SYMBOLIC multiplicity (`sm_ng`), per power of `N_g`. The numeric route
//! ([`super::solve_restoring`] on a model without a symbolic multiplicity) does not come here and is unchanged.
//!
//! `b` (the BRST operator of `S_0`) and the normalisation rows (N1)-(N4) hold no `N_g` (refused by name if they do:
//! [`StError::MultiplicityInOperator`]); the breaking does: `X_l = sum_k N_g^k X_(l,k)`, `k = 0..=l` (a higher power
//! is [`StError::BreakingOutOfSupport`]). A column `Q_alpha` whose flavour structure has `t` traces is ADMISSIBLE
//! at the power `k` iff its graded support has a monomial with `N_g^k`, i.e. `k <= l - t`
//! ([`OrderContext::element_support`]); a column without its flavour structure is refused
//! ([`StError::FlavourStructureMissing`]). Per power `k` the columns are restricted FIRST, then the kernels are taken
//! there:
//! 1. `-X_(l,k) in b(Q_(l,k) (x) C)` in each embedding of `i`; else [`StError::UnrestrictedAnomaly`];
//! 2. the REAL domain (both embeddings with ONE coefficient vector: a real coefficient has the same value under
//!    both): `-X_(l,k) in b(Q_(l,k))`; else [`StError::NonHermitianRestoring`];
//! 3. the normalisation conditions added one after the other on the real domain (the cumulative kernels `U_1`,
//!    `U_12`, `U_123`, `U_1234`): the FIRST failed inclusion `-X_(l,k) in b(U_..)` refuses, named by the cumulative
//!    stage; its kind is the condition added there: (N4) [`StError::N4Obstruction`], any other
//!    [`StError::NormalisationObstruction`] (an N1-N3 obstruction). The inclusion is cumulative: the obstruction is
//!    never attributed to the added condition alone;
//! 4. uniqueness `rank(b|U) = dim U`: the stacked matrix `[b; every normalisation row]` has full column rank on the
//!    admissible columns of the power on the real domain, and at `k = 0` (all admissible columns, the columns of the
//!    per-point solve) in each embedding; else [`StError::RestoringNotUnique`]. (`Q_(l,k)` is inside `Q_(l,0)`, so
//!    injectivity at `k = 0` carries over to every power.)
//!
//! Each test is a rank at one random point of each of the TWO fields of the zero route ([`OrderContext::zero_fields`]:
//! after the producer's primes; no prime literal on this path). A full rank is a certificate (a rank at a point is a
//! lower bound of the generic rank): uniqueness by the full column rank, a failed inclusion by the rank of the
//! augmented matrix. Both fields must give the same ranks and outcomes, else [`StError::RestoringUndecided`]. A
//! failure carries its witness ([`Obstruction`]): the power, the stage, and per entry the class, the word, the `N_g`
//! power and the residual on each field.
//!
//! Then the coefficients are reconstructed on their graded supports with EVERY condition imposed (never relaxed; the
//! normalisation's `fallback` is not used here, mode [`Mode::Minimal`] is refused [`StError::NotStrict`]); a
//! reconstruction that fails after the certificates passed is [`StError::RestoringReconstruction`], not an anomaly.
//! Every coefficient must be real (both embeddings of `i`, [`StError::NonHermitianRestoring`]). The solution is
//! verified on the two fields and both embeddings ([`StError::RestoringVerification`]): `b DeltaS + X = 0` on every
//! ghost-number-1 class (the combined functional against the class data, as many samples as the solve's rows, at least
//! three), the residual per power of `N_g` on fresh rows, and every normalisation row on the coefficient of each power
//! of `N_g`.

use std::collections::{BTreeMap, BTreeSet};

use super::{ConditionReport, Echelon, Mode, Normalisation, RestoringResult, StError};
use crate::{
    exact::PrimeField,
    fingerprint::ISign,
    functional::LocalFunctional,
    matching::{
        Basis, Blocks, ClassData, Element, Evaluator, MatchingError, OrderContext, combine,
        data_rows, linalg, physical_samples, poly_at, vertex_values,
    },
    params::{ParametricMatrix, Polynomial},
    readout::Readout,
};

/// The kind of a failed per-power test.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ObstructionKind {
    /// `-X_(l,k)` outside `b(Q_(l,k) (x) C)`.
    UnrestrictedAnomaly,
    /// In the complex image but not in the image of the real domain (or an imaginary part of a reconstructed
    /// coefficient on a hermitian column).
    NonHermitian,
    /// A cumulative inclusion fails where a condition other than (N4) is added.
    Normalisation,
    /// The inclusion fails where (N4) is added (after N1-N3).
    N4,
}

/// One entry of a witness.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WitnessEntry {
    /// The class (fields joined by blanks).
    pub class: String,
    /// The flavour word (`-` without one).
    pub word: String,
    /// The power of `N_g`.
    pub ng_power: u32,
    /// What the entry names (a column, a direction of `N`, a condition row, a class).
    pub item: String,
    /// The residual: a value on each field (`v (p = ..)`) or an exact one.
    pub residual: String,
}

impl std::fmt::Display for WitnessEntry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "[{}; class {}; word {}; N_g^{}; residual {}]",
            self.item, self.class, self.word, self.ng_power, self.residual
        )
    }
}

/// The entries of a witness (and the failed items of a verification) a message shows; all are kept in the value.
const SHOWN: usize = 12;

/// A failed test with its witness.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Obstruction {
    /// The kind.
    pub kind: ObstructionKind,
    /// The power of `N_g`.
    pub power: u32,
    /// The stage that failed (`b(Q) (x) C`, `b(Q) real`, `N1`, `N1+N2`, ..., or `reconstructed coefficients`).
    pub stage: String,
    /// The condition added at that stage (normalisation obstructions).
    pub condition: Option<String>,
    /// The witness.
    pub entries: Vec<WitnessEntry>,
    /// The fields of the decision.
    pub fields: Vec<u64>,
    /// A remark (a joint inconsistency, a witness that could not be refined).
    pub note: String,
}

impl std::fmt::Display for Obstruction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "at N_g^{} the inclusion fails at the stage {}{} (fields {:?}){}; witness: {}",
            self.power,
            self.stage,
            self.condition
                .as_ref()
                .map_or_else(String::new, |c| format!(" (where {c} is added)")),
            self.fields,
            if self.note.is_empty() {
                String::new()
            } else {
                format!("; {}", self.note)
            },
            {
                let mut shown: Vec<String> = self
                    .entries
                    .iter()
                    .take(SHOWN)
                    .map(ToString::to_string)
                    .collect();
                if self.entries.len() > SHOWN {
                    shown.push(format!("(and {} more entries)", self.entries.len() - SHOWN));
                }
                shown.join(" ")
            }
        )
    }
}

/// One stage of a per-power test: the rank of the left side and whether the inclusion holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StageOutcome {
    /// The stage.
    pub stage: String,
    /// The rank of the stacked left side (without the breaking column).
    pub rank: usize,
    /// `-X_(l,k)` is in the image.
    pub consistent: bool,
}

/// The certificate of one power of `N_g` (equal on both fields).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PowerCertificate {
    /// The power.
    pub power: u32,
    /// The number of admissible columns.
    pub columns: usize,
    /// The columns of the basis that are not admissible at this power.
    pub excluded: Vec<String>,
    /// The stages, in order.
    pub stages: Vec<StageOutcome>,
    /// `rank(b|U) = dim U` on the real domain of the power.
    pub unique: bool,
}

/// What the graded route certified and verified (recorded with the result).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GradedReport {
    /// The primes of the two fields of every decision.
    pub fields: Vec<u64>,
    /// Per power of `N_g`.
    pub powers: Vec<PowerCertificate>,
    /// The ranks of `[b; every condition]` at `k = 0` in the two embeddings.
    pub rank_complex: [usize; 2],
    /// Verification: the ghost-number-1 classes checked, the samples, the condition rows, per field and embedding.
    pub verified_classes: usize,
    /// The samples of the class check (all classes, one field and embedding).
    pub verified_samples: usize,
    /// The normalisation rows evaluated on the solution (one field and embedding).
    pub verified_condition_rows: usize,
}

impl GradedReport {
    /// The report as JSON (the step record).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "fields": self.fields,
            "rank_complex": self.rank_complex,
            "powers": self.powers.iter().map(|p| serde_json::json!({
                "power": p.power,
                "columns": p.columns,
                "excluded": p.excluded.len(),
                "unique": p.unique,
                "stages": p.stages.iter().map(|s| serde_json::json!({
                    "stage": s.stage, "rank": s.rank, "consistent": s.consistent
                })).collect::<Vec<_>>(),
            })).collect::<Vec<_>>(),
            "verified_classes": self.verified_classes,
            "verified_samples": self.verified_samples,
            "verified_condition_rows": self.verified_condition_rows,
        })
    }
}

// ============================================================================================ the rows

/// The rows of one embedding of `i` on one field.
struct Embedded {
    field: PrimeField,
    sign: ISign,
    i_value: u64,
    a: ParametricMatrix,
    x: ParametricMatrix,
    c: Vec<ParametricMatrix>,
    blocks: Blocks,
}

#[allow(clippy::too_many_arguments)]
fn embedded(
    ctx: &OrderContext,
    data: &dyn ClassData,
    norm: &Normalisation,
    basis: &Basis,
    images: &[LocalFunctional],
    counts: &[(Vec<String>, usize)],
    field: &PrimeField,
    sign: ISign,
    salt: u64,
) -> Result<Embedded, StError> {
    let fp = ctx.fingerprinter(field, 4, sign)?;
    let blocks = ctx.blocks(&fp, counts, salt, true)?;
    let a = ctx.rows(&fp, images, &blocks)?;
    let x = data_rows(ctx, data, &Readout::finite(), &fp, &blocks)?;
    let mut c = Vec::new();
    for cond in &norm.conditions {
        c.push(cond.rows(ctx, basis, &fp)?.padded(ctx.space.len()));
    }
    let (m, _) = axis(ctx)?;
    free_of_multiplicity(&a, m, "the b images of the basis")?;
    for (cond, rows) in norm.conditions.iter().zip(&c) {
        free_of_multiplicity(
            rows,
            m,
            &format!("the rows of the condition {}", cond.name()),
        )?;
    }
    for e in x.terms().keys() {
        if e[m] < 0 || e[m] > i64::from(ctx.order) {
            return Err(StError::BreakingOutOfSupport(format!(
                "the breaking of order {} has a term with N_g^{} (powers 0..={} only)",
                ctx.order, e[m], ctx.order
            )));
        }
    }
    Ok(Embedded {
        field: field.clone(),
        sign,
        i_value: fp.representation().i(),
        a,
        x,
        c,
        blocks,
    })
}

fn axis(ctx: &OrderContext) -> Result<(usize, Option<u32>), StError> {
    ctx.space.multiplicity_axis().ok_or_else(|| {
        StError::Matching(MatchingError::Layer(
            "the graded restoring solve needs the axis of the symbolic multiplicity".into(),
        ))
    })
}

fn free_of_multiplicity(m: &ParametricMatrix, axis: usize, what: &str) -> Result<(), StError> {
    if let Some(e) = m.terms().keys().find(|e| e[axis] != 0) {
        return Err(StError::MultiplicityInOperator(format!(
            "{what} hold N_g^{} (b and the normalisation rows are free of the multiplicity)",
            e[axis]
        )));
    }
    Ok(())
}

/// The coefficient of `N_g^k` of a parametric matrix (the exponent set to zero).
fn power_part(m: &ParametricMatrix, field: &PrimeField, axis: usize, k: u32) -> ParametricMatrix {
    let mut terms = BTreeMap::new();
    for (e, v) in m.terms() {
        if e[axis] == i64::from(k) {
            let mut e = e.clone();
            e[axis] = 0;
            terms.insert(e, v.clone());
        }
    }
    ParametricMatrix::new(field.clone(), m.shape(), terms)
}

/// The rows of one embedding at one point.
struct Dense {
    i_value: u64,
    a: Vec<Vec<u64>>,
    /// per power: the breaking column
    x: Vec<Vec<u64>>,
    c: Vec<Vec<Vec<u64>>>,
}

fn dense(e: &Embedded, axis: usize, order: u32, point: &[u64]) -> Dense {
    Dense {
        i_value: e.i_value,
        a: e.a.at(point),
        x: (0..=order)
            .map(|k| {
                power_part(&e.x, &e.field, axis, k)
                    .at(point)
                    .iter()
                    .map(|r| r[0])
                    .collect()
            })
            .collect(),
        c: e.c
            .iter()
            .map(|m| {
                if m.shape().0 > 0 {
                    m.at(point)
                } else {
                    Vec::new()
                }
            })
            .collect(),
    }
}

fn augmented(row: &[u64], dom: &[usize], rhs: u64) -> Vec<u64> {
    let mut v: Vec<u64> = dom.iter().map(|k| row[*k]).collect();
    v.push(rhs);
    v
}

fn inconsistent(e: &Echelon, nk: usize) -> bool {
    e.rows.iter().any(|(p, _)| *p == nk)
}

fn rank_lhs(e: &Echelon, nk: usize) -> usize {
    e.rows.iter().filter(|(p, _)| *p < nk).count()
}

/// The solution with the free columns at zero of a consistent echelon of augmented rows.
fn particular(e: &Echelon, nk: usize) -> Vec<u64> {
    let mut u = vec![0; nk];
    for (p, r) in &e.rows {
        if *p < nk {
            u[*p] = r[nk];
        }
    }
    u
}

// ============================================================================================ one power

/// One entry of a witness on one field: `(item, class, word, residual)`; the item names the entry on both fields.
type Entry = (String, String, String, String);

struct Failure {
    kind: ObstructionKind,
    stage: String,
    condition: Option<String>,
    /// `(item key, class, word, residual)`; the key identifies the entry across the two fields
    entries: Vec<Entry>,
    note: String,
}

/// What the fields of a certificate must agree on at one power (ng_cert::agreed): the stages, the uniqueness, the
/// ranks in both embeddings, the rank of the conditions, the fixed columns.
type PowerOutcome<'r> = (&'r Vec<StageOutcome>, bool, [usize; 2], usize, &'r Vec<usize>);

struct PowerRun {
    stages: Vec<StageOutcome>,
    failure: Option<Failure>,
    unique: bool,
    rank_complex: [usize; 2],
    rank_conditions: usize,
    fixed: Vec<usize>,
    rank_all: usize,
    rank_final: usize,
}

struct Columns<'b> {
    basis: &'b Basis,
    names: Vec<String>,
}

impl Columns<'_> {
    fn class(&self, k: usize) -> String {
        self.basis.elements[k]
            .classes
            .first()
            .map_or_else(String::new, |c| c.join(" "))
    }
    fn word(&self, k: usize) -> String {
        self.basis.elements[k]
            .flavour
            .as_ref()
            .map_or_else(|| "-".to_owned(), ToString::to_string)
    }
}

#[allow(clippy::too_many_arguments)]
fn run_power(
    f: &PrimeField,
    dense: &[Dense; 2],
    k: u32,
    dom: &[usize],
    cond_names: &[String],
    cols: &Columns,
    complex_uniqueness: bool,
) -> PowerRun {
    let nk = dom.len();
    let kk = k as usize;
    let mut stages = Vec::new();
    // 1. the complex domain, each embedding
    let mut per: Vec<Echelon> = Vec::new();
    let mut failure = None;
    for (s, d) in dense.iter().enumerate() {
        let mut e = Echelon::new(f);
        for (r, row) in d.a.iter().enumerate() {
            e.insert(&augmented(row, dom, f.neg(d.x[kk][r])));
        }
        let ok = !inconsistent(&e, nk);
        stages.push(StageOutcome {
            stage: format!("b(Q) (x) C, embedding {}", if s == 0 { "+i" } else { "-i" }),
            rank: rank_lhs(&e, nk),
            consistent: ok,
        });
        if !ok && failure.is_none() {
            failure = Some(Failure {
                kind: ObstructionKind::UnrestrictedAnomaly,
                stage: "b(Q) (x) C".into(),
                condition: None,
                entries: Vec::new(),
                note: String::new(),
            });
        }
        per.push(e);
    }
    let blank = |stages: Vec<StageOutcome>, failure| PowerRun {
        stages,
        failure,
        unique: false,
        rank_complex: [0, 0],
        rank_conditions: 0,
        fixed: Vec::new(),
        rank_all: 0,
        rank_final: 0,
    };
    if failure.is_some() {
        return blank(stages, failure);
    }
    // 2. the real domain: both embeddings, one coefficient vector
    let mut real = Echelon::new(f);
    for d in dense {
        for (r, row) in d.a.iter().enumerate() {
            real.insert(&augmented(row, dom, f.neg(d.x[kk][r])));
        }
    }
    let rank_all = rank_lhs(&real, nk);
    let ok = !inconsistent(&real, nk);
    stages.push(StageOutcome {
        stage: "b(Q) real".into(),
        rank: rank_all,
        consistent: ok,
    });
    if !ok {
        let (entries, note) = imaginary_witness(f, dense, &per, dom, cols);
        return blank(
            stages,
            Some(Failure {
                kind: ObstructionKind::NonHermitian,
                stage: "b(Q) real".into(),
                condition: None,
                entries,
                note,
            }),
        );
    }
    // 3. the normalisation conditions, cumulative, on the real domain
    let mut fixed = Vec::new();
    let mut names: Vec<String> = Vec::new();
    for (j, name) in cond_names.iter().enumerate() {
        names.push(name.clone());
        let snapshot = real.clone();
        let rows: Vec<Vec<u64>> = dense
            .iter()
            .flat_map(|d| d.c[j].iter().map(|row| augmented(row, dom, 0)))
            .collect();
        for r in &rows {
            real.insert(r);
        }
        fixed.push(rank_lhs(&real, nk) - rank_lhs(&snapshot, nk));
        let ok = !inconsistent(&real, nk);
        let stage = names.join("+");
        stages.push(StageOutcome {
            stage: stage.clone(),
            rank: rank_lhs(&real, nk),
            consistent: ok,
        });
        if !ok {
            let entries = normalisation_witness(f, &snapshot, nk, &rows, dom, cols, name);
            return blank(
                stages,
                Some(Failure {
                    kind: if name == "N4" {
                        ObstructionKind::N4
                    } else {
                        ObstructionKind::Normalisation
                    },
                    stage,
                    condition: Some(name.clone()),
                    entries,
                    note: "the first failed cumulative inclusion; not attributed to the added condition alone"
                        .into(),
                }),
            );
        }
    }
    let rank_final = rank_lhs(&real, nk);
    // the rank of the condition rows alone (dim U = columns - rank)
    let mut cond = Echelon::new(f);
    for d in dense {
        for rows in &d.c {
            for row in rows {
                cond.insert(&augmented(row, dom, 0));
            }
        }
    }
    let rank_conditions = rank_lhs(&cond, nk);
    // 4. uniqueness in each embedding (the per-point solve), at k = 0
    let mut rank_complex = [0, 0];
    if complex_uniqueness {
        for (s, d) in dense.iter().enumerate() {
            let mut e = per[s].clone();
            for rows in &d.c {
                for row in rows {
                    if rank_lhs(&e, nk) == nk {
                        break;
                    }
                    e.insert(&augmented(row, dom, 0));
                }
            }
            rank_complex[s] = rank_lhs(&e, nk);
        }
    }
    PowerRun {
        stages,
        failure: None,
        unique: rank_final == nk && (!complex_uniqueness || rank_complex == [nk, nk]),
        rank_complex,
        rank_conditions,
        fixed,
        rank_all,
        rank_final,
    }
}

/// The imaginary parts of the complex solutions (two embeddings), per column; a witness of a failed real inclusion.
/// The solution is taken under every condition; where the conditions leave no unique complex solution (a
/// non-hermitian breaking that is also obstructed by a condition), under `b` alone when `b` is injective on the
/// admissible columns (said in the note). Without a unique complex solution either way only the ranks are named.
fn imaginary_witness(
    f: &PrimeField,
    dense: &[Dense; 2],
    per: &[Echelon],
    dom: &[usize],
    cols: &Columns,
) -> (Vec<Entry>, String) {
    let nk = dom.len();
    let unique = |e: &Echelon| !inconsistent(e, nk) && rank_lhs(e, nk) == nk;
    let mut with_conditions = Vec::new();
    for (s, d) in dense.iter().enumerate() {
        let mut e = per[s].clone();
        for rows in &d.c {
            for row in rows {
                e.insert(&augmented(row, dom, 0));
            }
        }
        with_conditions.push(e);
    }
    let (sols, how): (Vec<Vec<u64>>, &str) = if with_conditions.iter().all(unique) {
        (
            with_conditions.iter().map(|e| particular(e, nk)).collect(),
            "the complex solution under every condition",
        )
    } else if per.iter().all(unique) {
        (
            per.iter().map(|e| particular(e, nk)).collect(),
            "the complex solution of b alone (the conditions leave none: the breaking is also obstructed by a condition)",
        )
    } else {
        let e = &with_conditions[0];
        return (
            Vec::new(),
            format!(
                "no unique complex solution, under the normalisation (embedding +i: rank {} of {}, consistent {}) nor under b alone (rank {})",
                rank_lhs(e, nk),
                nk,
                !inconsistent(e, nk),
                rank_lhs(&per[0], nk)
            ),
        );
    };
    // u = re + i im, u_+ - u_- = 2 i_+ im
    let Ok(inv) = f.inv(f.mul(2, dense[0].i_value)) else {
        return (Vec::new(), "2 i is not invertible".into());
    };
    let mut out = Vec::new();
    for (a, k) in dom.iter().enumerate() {
        let im = f.mul(f.sub(sols[0][a], sols[1][a]), inv);
        if im != 0 {
            out.push((
                format!("column {}", cols.names[*k]),
                cols.class(*k),
                cols.word(*k),
                format!("imaginary part {im} (p = {})", f.p()),
            ));
        }
    }
    (
        out,
        format!("{how} has an imaginary part on these hermitian columns"),
    )
}

/// The residual of the condition added at a failed stage: the rows of that condition on a particular solution of
/// the stage before, reduced modulo their values on the kernel of the stage before. A non-zero UNIT row (a class
/// condition) names its column. Rows over several columns (a projected condition: every column of its class in each
/// sample row, both embeddings) name the columns among theirs that the stage before FIXES to a non-zero value (the
/// same value for every solution of that stage: a pivot column whose reduced row has no free entry), with their
/// own words; if it fixes none of them, one entry names the condition, the class and the distinct words of the
/// columns. Each column is named once (over the rows and the two embeddings).
fn normalisation_witness(
    f: &PrimeField,
    snapshot: &Echelon,
    nk: usize,
    rows: &[Vec<u64>],
    dom: &[usize],
    cols: &Columns,
    name: &str,
) -> Vec<Entry> {
    let u = particular(snapshot, nk);
    let pivots: BTreeSet<usize> = snapshot.rows.iter().map(|(p, _)| *p).collect();
    let free: Vec<usize> = (0..nk).filter(|a| !pivots.contains(a)).collect();
    // a pivot column whose reduced row has no free entry takes the same value in every solution
    let fixed: BTreeSet<usize> = snapshot
        .rows
        .iter()
        .filter(|(p, r)| *p < nk && free.iter().all(|fc| r[*fc] == 0))
        .map(|(p, _)| *p)
        .collect();
    let apply = |v: &[u64]| -> Vec<u64> {
        rows.iter()
            .map(|r| {
                let mut s = 0;
                for (a, x) in v.iter().enumerate() {
                    if *x != 0 && r[a] != 0 {
                        s = f.add(s, f.mul(r[a], *x));
                    }
                }
                s
            })
            .collect()
    };
    let res = apply(&u);
    let mut image = Echelon::new(f);
    for fc in &free {
        let mut v = vec![0; nk];
        v[*fc] = 1;
        for (p, r) in &snapshot.rows {
            v[*p] = f.neg(r[*fc]);
        }
        image.insert(&apply(&v));
    }
    let red = image.reduce(&res);
    let live: Vec<usize> = (0..red.len()).filter(|i| red[*i] != 0).collect();
    let mut out: Vec<Entry> = Vec::new();
    let mut seen = BTreeSet::new();
    let mut unfixed: BTreeSet<usize> = BTreeSet::new();
    for i in &live {
        let nz: Vec<usize> = (0..nk).filter(|a| rows[*i][*a] != 0).collect();
        if let [a] = nz.as_slice() {
            let key = format!("{name} on the column {}", cols.names[dom[*a]]);
            if seen.insert(key.clone()) {
                out.push((
                    key,
                    cols.class(dom[*a]),
                    cols.word(dom[*a]),
                    format!("{} (p = {})", red[*i], f.p()),
                ));
            }
            continue;
        }
        for a in nz {
            if fixed.contains(&a) && u[a] != 0 {
                let key = format!(
                    "{name}: the stage before fixes the column {} to a non-zero value",
                    cols.names[dom[a]]
                );
                if seen.insert(key.clone()) {
                    out.push((
                        key,
                        cols.class(dom[a]),
                        cols.word(dom[a]),
                        format!("value {} (p = {})", u[a], f.p()),
                    ));
                }
            } else {
                unfixed.insert(a);
            }
        }
    }
    if out.is_empty() && !unfixed.is_empty() {
        let words: BTreeSet<String> = unfixed.iter().map(|a| cols.word(dom[*a])).collect();
        let class = cols.class(dom[*unfixed.iter().next().expect("non-empty")]);
        out.push((
            format!("{name} on the class {class}: no column fixed by the stage before"),
            class,
            words.into_iter().collect::<Vec<_>>().join(", "),
            format!(
                "{} rows non-zero after reduction (p = {})",
                live.len(),
                f.p()
            ),
        ));
    }
    out
}

/// The witness of an unrestricted anomaly at power `k` on one field (embedding `+i`): the classes in which the
/// block alone is inconsistent; in each, the components of `X_(l,k)` along the directions of `N` (of that class)
/// that complete `b(Q_(l,k))` there (the direction names the word). A failure of no single class is a joint one:
/// the classes where `X_(l,k)` is non-zero are named.
#[allow(clippy::too_many_arguments)]
fn anomaly_witness(
    ctx: &OrderContext,
    f: &PrimeField,
    emb: &Embedded,
    d: &Dense,
    point: &[u64],
    k: u32,
    dom: &[usize],
) -> Result<(Vec<Entry>, String), StError> {
    let nk = dom.len();
    let kk = k as usize;
    let fp = ctx.fingerprinter(f, 4, emb.sign)?;
    let mut out = Vec::new();
    let mut start = 0;
    let mut nonzero = Vec::new();
    for (c, smp) in &emb.blocks {
        let cnt = smp.n();
        let rng = start..start + cnt;
        start += cnt;
        let xb: Vec<u64> = d.x[kk][rng.clone()].to_vec();
        if xb.iter().all(|v| *v == 0) {
            continue;
        }
        nonzero.push(c.join(" "));
        let mut e = Echelon::new(f);
        for r in rng.clone() {
            e.insert(&augmented(&d.a[r], dom, f.neg(d.x[kk][r])));
        }
        if !inconsistent(&e, nk) {
            continue;
        }
        let class = c.join(" ");
        let Ok(nb) = ctx.n() else {
            out.push((
                format!("class {class}"),
                class.clone(),
                "-".into(),
                format!("the block alone is inconsistent (p = {})", f.p()),
            ));
            continue;
        };
        let local: Vec<&Element> = nb
            .elements
            .iter()
            .filter(|e| e.classes.contains(c))
            .collect();
        let funcs: Vec<LocalFunctional> = local.iter().map(|e| e.functional.clone()).collect();
        let nrows = ctx
            .rows(&fp, &funcs, &vec![(c.clone(), smp.clone())])?
            .at(point);
        let nl = local.len();
        let Ok(y) = linalg::solve(f, &nrows, std::slice::from_ref(&xb), nl, false) else {
            out.push((
                format!("class {class}"),
                class.clone(),
                "-".into(),
                format!(
                    "X_(l,{k}) is outside the span of N on the class (p = {})",
                    f.p()
                ),
            ));
            continue;
        };
        let bq_cols: Vec<Vec<u64>> = dom
            .iter()
            .map(|a| rng.clone().map(|r| d.a[r][*a]).collect())
            .collect();
        let Ok(bq) = linalg::solve(f, &nrows, &bq_cols, nl, false) else {
            out.push((
                format!("class {class}"),
                class.clone(),
                "-".into(),
                format!("b Q is outside the span of N on the class (p = {})", f.p()),
            ));
            continue;
        };
        let mut stacked = bq.clone();
        for j in 0..nl {
            let mut v = vec![0; nl];
            v[j] = 1;
            stacked.push(v);
        }
        let piv = linalg::independent_columns(f, &linalg::transpose(&stacked, nl));
        let comp: Vec<usize> = piv
            .iter()
            .filter(|j| **j >= bq.len())
            .map(|j| j - bq.len())
            .collect();
        let mut rows_b: Vec<Vec<u64>> = bq.clone();
        for j in &comp {
            let mut v = vec![0; nl];
            v[*j] = 1;
            rows_b.push(v);
        }
        let bt = linalg::transpose(&rows_b, nl);
        let Ok(ya) = linalg::solve(f, &bt, &y, rows_b.len(), false) else {
            continue;
        };
        for (t, j) in comp.iter().enumerate() {
            let v = ya[0][bq.len() + t];
            if v != 0 {
                let el = local[*j];
                out.push((
                    format!("direction {} of N", el.name),
                    class.clone(),
                    el.flavour
                        .as_ref()
                        .map_or_else(|| "-".to_owned(), ToString::to_string),
                    format!("{v} (p = {})", f.p()),
                ));
            }
        }
    }
    if out.is_empty() {
        let entries = nonzero
            .iter()
            .map(|c| {
                (
                    format!("class {c}"),
                    c.clone(),
                    "-".to_owned(),
                    "joint".to_owned(),
                )
            })
            .collect();
        return Ok((
            entries,
            "no class alone is inconsistent: a joint inconsistency of the classes where X_(l,k) is non-zero".into(),
        ));
    }
    Ok((out, String::new()))
}

// ============================================================================================ the solve

/// The graded restoring solve (module documentation).
///
/// # Errors
///
/// The refusals of the module documentation; the matching layer.
pub(super) fn solve(
    ctx: &OrderContext,
    data: &dyn ClassData,
    norm: &Normalisation,
    basis: &Basis,
    max_primes: usize,
) -> Result<RestoringResult, StError> {
    if norm.mode != Mode::Full {
        return Err(StError::NotStrict(
            "the restoring solve of a symbolic model imposes every normalisation equation (mode full); mode minimal is refused".into(),
        ));
    }
    let l = ctx.order;
    let (m, _) = axis(ctx)?;
    // the step's fields: after the step's window, which the graded reconstruction with `max_primes` stays
    // inside (OrderContext::reconstruct_with refuses beyond it)
    let zf = ctx.zero_fields();
    crate::ng_cert::admit_fields(ctx.model, &zf)
        .map_err(|e| StError::Matching(MatchingError::Layer(e.to_string())))?;
    // In the decision fields on the sm_ng path: the certificates and the verification in EVERY field of the one
    // function (the standard pair AND the independent pair, crate::exact::decision_fields); the producer is the
    // solve's ACTUAL primes (`max_primes` from the context's offset, its verification prime included), refused
    // `FieldsOverlap` before any evaluation when it reaches an independent field
    let producer = crate::ng_cert::producer_in(ctx, max_primes)?;
    let dfields: Vec<PrimeField> = crate::exact::decision_fields()
        .iter()
        .map(|f| f.field.clone())
        .collect();
    let primes: Vec<u64> = dfields.iter().map(PrimeField::p).collect();
    crate::ng_cert::admit_producer(crate::ng_cert::Boundary::RestoringCertificate, &producer)
        .map_err(|e| StError::RestoringUndecided(format!("the certificates on the fields {primes:?}: {e}")))?;
    let counts = ctx.structure_counts(1)?;
    let images = ctx.b_images(basis)?;
    let cols = Columns {
        basis,
        names: basis.names(),
    };
    let n = basis.len();
    let cond_names: Vec<String> = norm
        .conditions
        .iter()
        .map(|c| c.name().to_owned())
        .collect();
    // every column carries its flavour structure: the bound k <= l - #traces applies to every column
    let missing: Vec<&str> = basis
        .elements
        .iter()
        .filter(|e| e.flavour.is_none())
        .map(|e| e.name.as_str())
        .collect();
    if !missing.is_empty() {
        return Err(StError::FlavourStructureMissing(format!(
            "{} column(s) of the basis of the symbolic model {} carry no flavour structure (the bound k <= l - #traces of their N_g power cannot be applied): {}",
            missing.len(),
            ctx.model.name(),
            missing
                .iter()
                .take(5)
                .copied()
                .collect::<Vec<_>>()
                .join(", ")
        )));
    }
    // the admissible columns per power
    let mut supports = Vec::new();
    for e in &basis.elements {
        supports.push(ctx.element_support(e)?);
    }
    let domains: Vec<Vec<usize>> = (0..=l)
        .map(|k| {
            (0..n)
                .filter(|a| supports[*a].iter().any(|e| e[m] == i64::from(k)))
                .collect()
        })
        .collect();
    for (k, d) in domains.iter().enumerate().skip(1) {
        if let Some(a) = d.iter().find(|a| !domains[0].contains(a)) {
            return Err(StError::Matching(MatchingError::Layer(format!(
                "the column {} is admissible at N_g^{k} but not at N_g^0",
                cols.names[*a]
            ))));
        }
    }
    // the certificates in every field (inside a decision: the standard pair is evaluated with the independent pair)
    let mut runs: Vec<Vec<PowerRun>> = Vec::new();
    let mut emb_dense: Vec<(Embedded, Dense, Vec<u64>)> = Vec::new();
    crate::exact::in_decision(|| -> Result<(), StError> {
    for (fi, field) in dfields.iter().enumerate() {
        let point = if ctx.space.is_empty() {
            Vec::new()
        } else {
            ctx.space
                .random_points(field, 1, ctx.seed + 404 + 17 * fi as u64)
                .remove(0)
        };
        let plus = embedded(
            ctx,
            data,
            norm,
            basis,
            &images,
            &counts,
            field,
            ISign::Plus,
            31,
        )?;
        let minus = embedded(
            ctx,
            data,
            norm,
            basis,
            &images,
            &counts,
            field,
            ISign::Minus,
            31,
        )?;
        let dn = [dense(&plus, m, l, &point), dense(&minus, m, l, &point)];
        let mut per = Vec::new();
        for (k, dom) in domains.iter().enumerate() {
            let run = run_power(field, &dn, k as u32, dom, &cond_names, &cols, k == 0);
            let stop = run.failure.is_some();
            per.push(run);
            if stop {
                break;
            }
        }
        runs.push(per);
        let [dp, _] = dn;
        emb_dense.push((plus, dp, point));
    }
    Ok(())
    })?;
    // agreement of the fields (the boundary sm_ng.restoring_certificate): the powers reached, and per power the
    // stages, the uniqueness, the ranks in both embeddings, the rank of the conditions and the fixed columns (the
    // agreement complete)
    let outcomes: Vec<Vec<PowerOutcome>> = runs
        .iter()
        .map(|per| {
            per.iter()
                .map(|r| (&r.stages, r.unique, r.rank_complex, r.rank_conditions, &r.fixed))
                .collect()
        })
        .collect();
    crate::ng_cert::agreed(crate::ng_cert::Boundary::RestoringCertificate, &producer, &outcomes).map_err(|e| {
        StError::RestoringUndecided(format!(
            "the certificates on the fields {primes:?}: {e} (powers reached {:?}; per field and power: stages, uniqueness, ranks per embedding, rank of the conditions, fixed columns: {:?})",
            runs.iter().map(|r| r.len()).collect::<Vec<_>>(),
            outcomes
        ))
    })?;
    // a failure: its witness, on every field
    if let Some((k, _)) = runs[0]
        .iter()
        .enumerate()
        .find(|(_, r)| r.failure.is_some())
    {
        let mut entries_per_field = Vec::new();
        for fi in 0..dfields.len() {
            let fail = runs[fi][k].failure.as_ref().expect("a failure");
            let entries = if fail.kind == ObstructionKind::UnrestrictedAnomaly {
                let (e, d, point) = &emb_dense[fi];
                let (entries, note) = crate::exact::in_decision(|| {
                    anomaly_witness(ctx, &dfields[fi], e, d, point, k as u32, &domains[k])
                })?;
                (entries, note)
            } else {
                (fail.entries.clone(), fail.note.clone())
            };
            entries_per_field.push(entries);
        }
        let keys = |v: &[Entry]| -> Vec<String> { v.iter().map(|e| e.0.clone()).collect() };
        let named: Vec<Vec<String>> = entries_per_field.iter().map(|e| keys(&e.0)).collect();
        crate::ng_cert::agreed(crate::ng_cert::Boundary::RestoringCertificate, &producer, &named).map_err(|e| {
            StError::RestoringUndecided(format!(
                "at N_g^{k} the witnesses on the fields {primes:?} name different items: {e} ({named:?})"
            ))
        })?;
        let fail = runs[0][k].failure.as_ref().expect("a failure");
        let entries: Vec<WitnessEntry> = entries_per_field[0]
            .0
            .iter()
            .enumerate()
            .map(|(j, a)| {
                let mut residuals: Vec<String> = Vec::new();
                for e in &entries_per_field {
                    let r = &e.0[j].3;
                    if !residuals.contains(r) {
                        residuals.push(r.clone());
                    }
                }
                WitnessEntry {
                    class: a.1.clone(),
                    word: a.2.clone(),
                    ng_power: k as u32,
                    item: a.0.clone(),
                    residual: residuals.join("; "),
                }
            })
            .collect();
        let ob = Box::new(Obstruction {
            kind: fail.kind,
            power: k as u32,
            stage: fail.stage.clone(),
            condition: fail.condition.clone(),
            entries,
            fields: primes.clone(),
            note: entries_per_field[0].1.clone(),
        });
        return Err(match fail.kind {
            ObstructionKind::UnrestrictedAnomaly => StError::UnrestrictedAnomaly(ob),
            ObstructionKind::NonHermitian => StError::NonHermitianRestoring(ob),
            ObstructionKind::Normalisation => StError::NormalisationObstruction(ob),
            ObstructionKind::N4 => StError::N4Obstruction(ob),
        });
    }
    if let Some((k, r)) = runs[0].iter().enumerate().find(|(_, r)| !r.unique) {
        return Err(StError::RestoringNotUnique(format!(
            "at N_g^{k}: rank {} of [b; every condition] on {} admissible columns (real domain), ranks {:?} in the two embeddings at N_g^0 (fields {primes:?})",
            r.rank_final,
            domains[k].len(),
            runs[0][0].rank_complex
        )));
    }
    // the coefficients on their graded supports, every condition imposed
    let dom0 = domains[0].clone();
    let n0 = dom0.len();
    let err: std::cell::RefCell<Option<StError>> = std::cell::RefCell::new(None);
    let prepare = |field: &PrimeField, sign: ISign| -> Result<Evaluator, MatchingError> {
        let built = embedded(ctx, data, norm, basis, &images, &counts, field, sign, 31);
        let e = match built {
            Ok(e) => e,
            Err(e) => {
                let msg = e.to_string();
                *err.borrow_mut() = Some(e);
                return Err(MatchingError::Layer(msg));
            }
        };
        let f = field.clone();
        let dom = dom0.clone();
        let const_fac: Option<linalg::FactoredFullRank> =
            if e.a.is_constant() && e.c.iter().all(|c| c.is_constant()) {
                let nvars = e.a.terms().keys().next().map_or(0, Vec::len);
                let dummy = vec![1u64; nvars];
                let a = e.a.at(&dummy);
                let mut lhs: Vec<Vec<u64>> = a
                    .iter()
                    .map(|r| dom.iter().map(|k| r[*k]).collect())
                    .collect();
                for c in &e.c {
                    if c.shape().0 == 0 {
                        continue;
                    }
                    let cn = c.terms().keys().next().map_or(0, Vec::len);
                    for r in c.at(&vec![1u64; cn]) {
                        lhs.push(dom.iter().map(|k| r[*k]).collect());
                    }
                }
                let fac = linalg::FactoredFullRank::new(&f, &lhs, n0);
                fac.is_full_rank().then_some(fac)
            } else {
                None
            };
        let extra_zero_rows: usize = e.c.iter().map(|c| c.shape().0).sum();
        Ok(Box::new(move |point: &[u64]| {
            let x_col = e.x.at_col0(point);
            let mut rhs: Vec<u64> = Vec::with_capacity(x_col.len() + extra_zero_rows);
            rhs.extend(x_col.into_iter().map(|v| f.neg(v)));
            rhs.resize(rhs.len() + extra_zero_rows, 0);
            if let Some(ref fac) = const_fac {
                return match fac.solve_unique(&f, &rhs) {
                    Ok(sol) => Ok(sol),
                    Err(None) => Err(MatchingError::NotInSpan {
                        what: "restoring counterterm (graded)".into(),
                        classes: Vec::new(),
                    }),
                    Err(Some(free)) => Err(MatchingError::Kernel {
                        what: "restoring counterterm (graded)".into(),
                        dimension: free.len(),
                        free: Vec::new(),
                        classes: Vec::new(),
                    }),
                };
            }
            let a = e.a.at(point);
            let mut lhs: Vec<Vec<u64>> = a
                .iter()
                .map(|r| dom.iter().map(|k| r[*k]).collect())
                .collect();
            for c in &e.c {
                if c.shape().0 == 0 {
                    continue;
                }
                for r in c.at(point) {
                    lhs.push(dom.iter().map(|k| r[*k]).collect());
                }
            }
            match linalg::solve(&f, &lhs, &[rhs], n0, true) {
                Ok(x) => Ok(x.into_iter().next().expect("one column")),
                Err(None) => Err(MatchingError::NotInSpan {
                    what: "restoring counterterm (graded)".into(),
                    classes: Vec::new(),
                }),
                Err(Some(free)) => Err(MatchingError::Kernel {
                    what: "restoring counterterm (graded)".into(),
                    dimension: free.len(),
                    free: Vec::new(),
                    classes: Vec::new(),
                }),
            }
        }))
    };
    let sup0: Vec<Vec<Vec<i64>>> = dom0.iter().map(|a| supports[*a].clone()).collect();
    let polys = match ctx.reconstruct(prepare, &sup0, max_primes) {
        Ok(p) => p,
        Err(e) => {
            if let Some(st) = err.into_inner() {
                return Err(st);
            }
            return Err(match e {
                MatchingError::NotPorted(_) => StError::Matching(e),
                other => StError::RestoringReconstruction(format!(
                    "the certificates passed on the fields {primes:?} but the graded reconstruction failed: {other}"
                )),
            });
        }
    };
    let mut coefficients: BTreeMap<String, Polynomial> = cols
        .names
        .iter()
        .map(|nm| (nm.clone(), Polynomial::new()))
        .collect();
    for (a, p) in dom0.iter().zip(polys) {
        coefficients.insert(cols.names[*a].clone(), p);
    }
    // reality: every coefficient of a hermitian column is real (both embeddings)
    check_real_coefficients(ctx, basis, &coefficients, &primes)?;
    let (verified_classes, verified_samples, verified_condition_rows) = verify(
        ctx,
        data,
        norm,
        basis,
        &images,
        &coefficients,
        &counts,
        &producer,
        m,
    )?;
    let r0 = &runs[0][0];
    let conditions: Vec<ConditionReport> = norm
        .conditions
        .iter()
        .zip(&emb_dense[0].1.c)
        .enumerate()
        .map(|(j, (c, _))| {
            let rows = emb_dense[0].0.c[j].shape().0;
            ConditionReport {
                name: c.name().to_owned(),
                description: c.description().to_owned(),
                rows,
                applied: (0..rows).collect(),
                relaxed: false,
                dropped: Vec::new(),
                fixed: r0.fixed.get(j).copied().unwrap_or(0),
            }
        })
        .collect();
    let allowed = n0 - r0.rank_conditions;
    let rank_allowed = r0.rank_final - r0.rank_conditions;
    let powers: Vec<PowerCertificate> = runs[0]
        .iter()
        .enumerate()
        .map(|(k, r)| PowerCertificate {
            power: k as u32,
            columns: domains[k].len(),
            excluded: (0..n)
                .filter(|a| !domains[k].contains(a))
                .map(|a| cols.names[a].clone())
                .collect(),
            stages: r.stages.clone(),
            unique: r.unique,
        })
        .collect();
    Ok(RestoringResult {
        relaxed: Vec::new(),
        basis: basis.clone(),
        coefficients,
        conditions,
        unknowns: n,
        allowed,
        rank_allowed,
        rank_all: r0.rank_all,
        existence_total: r0.rank_all - rank_allowed.min(r0.rank_all),
        existence: Vec::new(),
        rows: emb_dense[0].1.a.len(),
        outcome: super::ExistenceOutcome::Graded,
        graded: Some(GradedReport {
            fields: primes,
            powers,
            rank_complex: r0.rank_complex,
            verified_classes,
            verified_samples,
            verified_condition_rows,
        }),
    })
}

/// Every coefficient of a column of `basis` (hermitian columns: the ghost-number-0 basis `Q`) is real: no
/// imaginary part in any monomial (the coefficients come from both embeddings of `i`). `fields` names the fields
/// of the decision in the refusal.
///
/// # Errors
///
/// [`StError::NonHermitianRestoring`] naming the column, its class and word, the power of `N_g`, the monomial and
/// the imaginary part.
pub fn check_real_coefficients(
    ctx: &OrderContext,
    basis: &Basis,
    coefficients: &BTreeMap<String, Polynomial>,
    fields: &[u64],
) -> Result<(), StError> {
    let (m, _) = axis(ctx)?;
    let cols = Columns {
        basis,
        names: basis.names(),
    };
    for (a, name) in cols.names.iter().enumerate() {
        let Some(p) = coefficients.get(name) else {
            continue;
        };
        if let Some((exps, c)) = p.iter().find(|(_, c)| !c.im.is_zero()) {
            let power = u32::try_from(exps[m]).unwrap_or(0);
            return Err(StError::NonHermitianRestoring(Box::new(Obstruction {
                kind: ObstructionKind::NonHermitian,
                power,
                stage: "reconstructed coefficients".into(),
                condition: None,
                entries: vec![WitnessEntry {
                    class: cols.class(a),
                    word: cols.word(a),
                    ng_power: power,
                    item: format!("column {name} at the monomial {exps:?}"),
                    residual: format!("imaginary part {}", c.im),
                }],
                fields: fields.to_vec(),
                note: "a hermitian column carries an imaginary coefficient".into(),
            })));
        }
    }
    Ok(())
}

/// The full post-solve check on the two fields of the zero route, both embeddings of `i` (module documentation).
#[allow(clippy::too_many_arguments)]
fn verify(
    ctx: &OrderContext,
    data: &dyn ClassData,
    norm: &Normalisation,
    basis: &Basis,
    images: &[LocalFunctional],
    coefficients: &BTreeMap<String, Polynomial>,
    counts: &[(Vec<String>, usize)],
    producer: &crate::ng_cert::Producer,
    axis: usize,
) -> Result<(usize, usize, usize), StError> {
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
    let names = basis.names();
    let l = ctx.order;
    // the coefficient of N_g^k of every coefficient, the exponent set to zero
    let parts: Vec<Vec<Polynomial>> = (0..=l)
        .map(|k| {
            names
                .iter()
                .map(|nm| {
                    coefficients[nm]
                        .iter()
                        .filter(|(e, _)| e[axis] == i64::from(k))
                        .map(|(e, c)| {
                            let mut e = e.clone();
                            e[axis] = 0;
                            (e, c.clone())
                        })
                        .collect()
                })
                .collect()
        })
        .collect();
    // the boundary sm_ng.restoring_verification: the checks below hold in EVERY field of the one function (not in the
    // first field: refused with its list; a disagreement of the fields refused by its name); every normalisation row of
    // the prescription is replayed on the published coefficients (the strict normalisation boundary)
    let mut first_bad: Vec<String> = Vec::new();
    let (mut classes, mut samples, mut crow_count) = (0, 0, 0);
    let all_hold = crate::ng_cert::decide(
        crate::ng_cert::Boundary::RestoringVerification,
        producer,
        |fi, field| -> Result<bool, StError> {
        let mut bad: Vec<String> = Vec::new();
        for sign in [ISign::Plus, ISign::Minus] {
            let fp = ctx.fingerprinter(field, 4, sign)?;
            let iv = fp.representation().i();
            let tag = format!(
                "p = {}, embedding {}",
                field.p(),
                if sign == ISign::Plus { "+i" } else { "-i" }
            );
            // (i) the combined functional against the class data, every ghost-number-1 class
            let (mut nc, mut ns) = (0, 0);
            for (c, cnt) in counts {
                let smp = physical_samples(&fp, &layer!(fp.samples(c, (*cnt).max(3), 977))?)?;
                let x = vertex_values(ctx, data, &Readout::finite(), c, &fp, &smp)?;
                let b = if bds.is_zero() {
                    vec![0; smp.n()]
                } else {
                    layer!(fp.functional(&bds, &smp))?
                };
                if b.iter().zip(&x).any(|(u, v)| field.add(*u, *v) != 0) {
                    bad.push(format!("b DeltaS + X != 0 on {} ({tag})", c.join(" ")));
                }
                nc += 1;
                ns += smp.n();
            }
            classes = nc;
            samples = ns;
            // (ii) the residual per power of N_g on fresh rows; (iii) every normalisation row on the solution
            let e = embedded(ctx, data, norm, basis, images, counts, field, sign, 979)?;
            let point = if ctx.space.is_empty() {
                Vec::new()
            } else {
                ctx.space
                    .random_points(field, 1, ctx.seed + 919 + 13 * fi as u64)
                    .remove(0)
            };
            let a = e.a.at(&point);
            for k in 0..=l {
                let u: Vec<u64> = parts[k as usize]
                    .iter()
                    .map(|p| poly_at(p, &point, field, iv))
                    .collect::<Result<_, _>>()?;
                let x = power_part(&e.x, field, axis, k).at(&point);
                let au = linalg::mat_vec(field, &a, &u);
                if au.iter().zip(&x).any(|(v, r)| field.add(*v, r[0]) != 0) {
                    bad.push(format!("b DeltaS + X != 0 at N_g^{k} ({tag})"));
                }
            }
            // every normalisation row on the coefficient of each power of N_g (the rows hold no N_g)
            let per_power: Vec<Vec<u64>> = (0..=l)
                .map(|k| {
                    parts[k as usize]
                        .iter()
                        .map(|p| poly_at(p, &point, field, iv))
                        .collect::<Result<Vec<u64>, _>>()
                })
                .collect::<Result<_, _>>()?;
            let mut rows_here = 0;
            for (cond, rows) in norm.conditions.iter().zip(&e.c) {
                if rows.shape().0 == 0 {
                    continue;
                }
                let cr = rows.at(&point);
                rows_here += cr.len();
                for (k, u) in per_power.iter().enumerate() {
                    if linalg::mat_vec(field, &cr, u).iter().any(|v| *v != 0) {
                        bad.push(format!(
                            "the condition {} fails on the solution at N_g^{k} ({tag})",
                            cond.name()
                        ));
                    }
                }
            }
            crow_count = rows_here;
        }
        let holds = bad.is_empty();
        if fi == 0 {
            first_bad = bad;
        }
        Ok(holds)
        },
        |e| StError::RestoringUndecided(format!("the verification of the solved counterterm: {e}")),
    )?;
    if all_hold {
        Ok((classes, samples, crow_count))
    } else {
        let bad = first_bad;
        let total = bad.len();
        let mut shown: Vec<String> = bad.into_iter().take(SHOWN).collect();
        if total > SHOWN {
            shown.push(format!("(and {} more)", total - SHOWN));
        }
        Err(StError::RestoringVerification(shown.join("; ")))
    }
}
