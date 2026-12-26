//! The cost of the joint fits of a flavoured model, measured before an order is scheduled.
//!
//! A joint fit of the order-`l` matching ([`crate::orders::fit`]) allocates, per prime field and
//! embedding of `i` it is prepared on (the evaluators are cached per `(prime, embedding)` in
//! [`crate::matching::OrderContext::reconstruct_with`]), the parametric matrices of each connected
//! component ALONE: its elements on the rows of its classes in every fit dimension (`rows_c x columns_c`
//! per exponent of the parameters the elements hold) and its data rows (per channel, per exponent of its
//! supports); every evaluation point materialises one component's dense matrix at a time. (One dense
//! matrix of every element on every row, the zeros between components included, would be larger:
//! [`FitLayout::global_bound_bytes`] states that bound for the comparison.) [`fit_layout`] reads the
//! REAL layout of a fit (the rows of [`crate::matching::counts`] per class, the fit dimensions, the
//! columns, the components, the supports of [`crate::matching::OrderContext::element_support`]) and
//! states the allocation bound of the code as it stands; [`restoring_layout`] does the same for the
//! stacked matrix of the restoring solve ([`crate::st_solve`]: every ghost-number-1 leg class, `D = 4`,
//! the `b` images of `Q_l`). [`synthetic_data`] makes data of FULL support on given elements (every
//! element with every monomial of its support, small integer coefficients), the input of a timed pilot
//! of the real fit.
//!
//! Nothing here decides a result: the numbers are measurements and bounds, written by the caller.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::Atom;

use crate::{
    fingerprint::{Fingerprinter, Samples},
    forest_keys::class_records::ClassRecordSource,
    functional::{Density, LocalFunctional},
    laurent_data::{LaurentData, LaurentSource, ParametricLaurent},
    matching::{Element, MatchingError, OrderContext, components, counts},
    orders::{ClassSelection, FitOptions, KeyTextData, OrderError, channels},
    params::{Exponents, GaussianRational},
};

/// Bytes of one field element of a dense matrix (`u64`).
pub const WORD: u128 = 8;

/// The layout of one joint fit and its allocation bound.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FitLayout {
    /// Columns (elements).
    pub columns: usize,
    /// Fitted classes.
    pub classes: usize,
    /// Rows per fit dimension (`sum` over classes of the elements touching it plus the margin).
    pub rows_per_dimension: usize,
    /// The fit dimensions.
    pub fit_dimensions: Vec<usize>,
    /// The channels of the order.
    pub channels: usize,
    /// Connected components: their number, and the largest by rows (classes, columns, rows per dimension).
    pub components: usize,
    /// The largest component by rows: `(classes, columns, rows per dimension)`.
    pub largest: (usize, usize, usize),
    /// The largest support of a coefficient, and the union of the exponents of all supports.
    pub support_max: usize,
    /// The union of the support exponents (the exponents of the data's right-hand side).
    pub support_union: usize,
    /// Exponents of the parameters the elements hold (1: the elements carry no parameter).
    pub element_exponents: usize,
    /// Evaluators kept at once: embeddings (2 for a complex fit) times the primes of the reconstruction.
    pub evaluators: usize,
    /// Points evaluated per prime and embedding (`support_max + 3`).
    pub points: usize,
    /// Entries of the element matrices stored per component, per exponent: `sum_c rows_c x columns_c`
    /// (rows of every fit dimension).
    pub stored_entries: u128,
    /// Entries of the data rows stored per component: `sum_c rows_c x channels x exponents_c` (the union
    /// of the supports of the component's elements).
    pub data_entries: u128,
    /// The largest dense component (rows of every fit dimension x columns), the transient of a point.
    pub largest_dense_entries: u128,
}

impl FitLayout {
    /// Rows of the dense matrix (`rows_per_dimension x fit dimensions`).
    pub fn rows(&self) -> u128 {
        (self.rows_per_dimension * self.fit_dimensions.len()) as u128
    }

    /// Bytes of ONE dense copy of a GLOBAL element matrix at one exponent (`rows x columns x 8`): the
    /// former storage, for the comparison.
    pub fn dense_bytes(&self) -> u128 {
        self.rows() * self.columns as u128 * WORD
    }

    /// Bytes ONE kept evaluator holds (per-component storage): the element matrices of the components at
    /// every exponent and their data rows.
    pub fn evaluator_bytes(&self) -> u128 {
        (self.stored_entries * self.element_exponents as u128 + self.data_entries) * WORD
    }

    /// The payload live while the LAST evaluator stacks its matrices: the `evaluators - 1` kept evaluators,
    /// its per-dimension matrices (element and data rows of every component, one evaluator's worth) and
    /// their stacked copies (`ParametricMatrix::vstack` allocates them while the parts live): `(evaluators +
    /// 1) x evaluator_bytes`.
    pub fn stacking_bytes(&self) -> u128 {
        (self.evaluators as u128 + 1) * self.evaluator_bytes()
    }

    /// The payload live while the last evaluator reads a fit dimension: the kept evaluators, its parts (at
    /// most one evaluator's), the data rows of the dimension on every class and their row selection for a
    /// component (at most as many).
    pub fn preparing_bytes(&self) -> u128 {
        let one = (self.rows_per_dimension * self.channels * self.support_union) as u128;
        self.evaluators as u128 * self.evaluator_bytes() + 2 * one * WORD
    }

    /// The payload live at an evaluation point: every evaluator, and three dense copies of the largest
    /// component (its values at the point, the copy `solve_components` takes, the elimination's augmented
    /// working copy).
    pub fn point_bytes(&self) -> u128 {
        self.evaluators as u128 * self.evaluator_bytes() + 3 * self.largest_dense_entries * WORD
    }

    /// The allocation bound of the code as it stands (per-component storage): the largest payload live at
    /// once, over the stacking ([`Self::stacking_bytes`]), the preparing ([`Self::preparing_bytes`]) and
    /// the point ([`Self::point_bytes`]). Matrix payload only (no object overhead): a storage bound, the
    /// peak memory of a run is measured.
    pub fn bound_bytes(&self) -> u128 {
        self.stacking_bytes()
            .max(self.preparing_bytes())
            .max(self.point_bytes())
    }

    /// The bound of the FORMER storage (one global dense matrix per evaluator), for the comparison.
    pub fn global_bound_bytes(&self) -> u128 {
        let per_evaluator = self.dense_bytes() * self.element_exponents as u128
            + self.rows() * (self.channels * self.support_union) as u128 * WORD;
        self.evaluators as u128 * per_evaluator + self.dense_bytes()
    }

    /// Bytes of the largest dense component (rows of every fit dimension x columns).
    pub fn component_bytes(&self) -> u128 {
        self.largest_dense_entries * WORD
    }

    /// The record.
    pub fn to_json(&self) -> Value {
        json!({
            "columns": self.columns, "classes": self.classes,
            "rows_per_dimension": self.rows_per_dimension, "fit_dimensions": self.fit_dimensions,
            "rows": self.rows().to_string(), "channels": self.channels,
            "components": self.components,
            "largest_component": {"classes": self.largest.0, "columns": self.largest.1, "rows_per_dimension": self.largest.2},
            "support_max": self.support_max, "support_union": self.support_union,
            "element_exponents": self.element_exponents, "evaluators": self.evaluators, "points_per_field": self.points,
            "stored_entries": self.stored_entries.to_string(), "data_entries": self.data_entries.to_string(),
            "bound_bytes": self.bound_bytes().to_string(),
            "bound_gib": gib(self.bound_bytes()),
            "stacking_bytes": self.stacking_bytes().to_string(),
            "preparing_bytes": self.preparing_bytes().to_string(),
            "point_bytes": self.point_bytes().to_string(),
            "largest_component_dense_gib": gib(self.component_bytes()),
            "rule": "per-component storage (orders::fit), the buffers live at once: E = evaluators = embeddings (2 complex) x max_primes, P = (sum_c rows_c x columns_c x element exponents + sum_c rows_c x channels x exponents_c) x 8 (one evaluator); bound = max(stacking (E + 1) x P: the kept evaluators, the last one's per-dimension matrices and their vstack copies; preparing E x P + 2 x data rows of one dimension on every class x 8; point E x P + 3 x the largest dense component x 8: its values, the solve's copy, the elimination's working copy); rows_c = the component's rows in every fit dimension; matrix payload only",
            "former_global_dense_bytes_one_copy": self.dense_bytes().to_string(),
            "former_global_bound_gib": gib(self.global_bound_bytes()),
        })
    }
}

/// Bytes as GiB with three decimals (text).
pub fn gib(bytes: u128) -> String {
    format!("{:.3}", bytes as f64 / (1u128 << 30) as f64)
}

/// True if a functional holds a symbol of the context's parameter space.
fn holds_parameter(ctx: &OrderContext, f: &LocalFunctional) -> bool {
    ctx.space.symbols().iter().any(|s| match s.as_view() {
        symbolica::atom::AtomView::Var(v) => crate::orders::contains(f, v.get_symbol()),
        _ => false,
    })
}

/// The real layout of the joint fit of `elements` on `classes` with `opts` ([`crate::orders::fit`]:
/// rows of [`counts`] with the context's margin, the fit dimensions of `opts`, the supports of
/// [`OrderContext::element_support`], `complex` for both embeddings of `i`).
///
/// # Errors
///
/// From the supports and the parameter expansion.
pub fn fit_layout(
    ctx: &OrderContext,
    elements: &[Element],
    classes: &[Vec<String>],
    opts: &FitOptions,
    complex: bool,
) -> Result<FitLayout, OrderError> {
    let layout = counts(elements, classes, ctx.margin);
    let rows_of: BTreeMap<&Vec<String>, usize> = layout.iter().map(|(c, n)| (c, *n)).collect();
    let comps = components(elements, classes);
    let dims = opts.fit_dimensions.len() as u128;
    let n_channels = channels(ctx.order)?.len() as u128;
    let largest = comps
        .iter()
        .map(|(cs, es)| {
            (
                cs.len(),
                es.len(),
                cs.iter().map(|c| rows_of[c]).sum::<usize>(),
            )
        })
        .max_by_key(|x| x.2)
        .unwrap_or((0, 0, 0));
    let mut union: BTreeSet<Exponents> = BTreeSet::new();
    let mut support_max = 0;
    let mut exps: BTreeSet<Exponents> = BTreeSet::new();
    let mut supports: Vec<Vec<Exponents>> = Vec::with_capacity(elements.len());
    for e in elements {
        let s = ctx.element_support(e)?;
        support_max = support_max.max(s.len());
        union.extend(s.iter().cloned());
        supports.push(s);
        if holds_parameter(ctx, &e.functional) {
            let parts = ctx
                .space
                .expand(&e.functional)
                .map_err(|x| OrderError::Invalid(x.to_string()))?;
            exps.extend(parts.into_keys());
        } else {
            exps.insert(vec![0; ctx.space.len()]);
        }
    }
    let (mut stored, mut data, mut largest_dense) = (0u128, 0u128, 0u128);
    for (cs, es) in &comps {
        let rows_c = cs.iter().map(|c| rows_of[c]).sum::<usize>() as u128 * dims;
        let exps_c: BTreeSet<&Exponents> = es.iter().flat_map(|k| supports[*k].iter()).collect();
        stored += rows_c * es.len() as u128;
        data += rows_c * n_channels * exps_c.len() as u128;
        largest_dense = largest_dense.max(rows_c * es.len() as u128);
    }
    let embeddings = if complex { 2 } else { 1 };
    Ok(FitLayout {
        columns: elements.len(),
        classes: classes.len(),
        rows_per_dimension: layout.iter().map(|(_, n)| n).sum(),
        fit_dimensions: opts.fit_dimensions.clone(),
        channels: channels(ctx.order)?.len(),
        components: comps.len(),
        largest,
        support_max,
        support_union: union.len(),
        element_exponents: exps.len().max(1),
        evaluators: embeddings * opts.max_primes,
        points: support_max + 3,
        stored_entries: stored,
        data_entries: data,
        largest_dense_entries: largest_dense,
    })
}

/// The layout of the restoring solve's stacked matrix ([`crate::st_solve`]): rows of every
/// ghost-number-1 leg class ([`OrderContext::structure_counts`]: structures times flavour structures
/// plus the margin, `D = 4`), columns the elements of `Q_l` (the context's `q`), the exponents of the
/// parameters of their `b` images; kept per prime and embedding as in the fits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RestoringLayout {
    /// Rows (all ghost-number-1 leg classes).
    pub rows: usize,
    /// Ghost-number-1 leg classes.
    pub classes: usize,
    /// Columns (`Q_l`).
    pub columns: usize,
    /// Exponents of the parameters of the `b` images.
    pub exponents: usize,
    /// Evaluators kept at once.
    pub evaluators: usize,
}

impl RestoringLayout {
    /// Bytes of one dense copy at one exponent.
    pub fn dense_bytes(&self) -> u128 {
        self.rows as u128 * self.columns as u128 * WORD
    }

    /// The allocation bound: every evaluator holds the stacked matrix at every exponent; while the last
    /// evaluator stacks its conditions' parts, the parts and their stacked copy are live; at an evaluation
    /// point, one dense copy and the elimination's working copy.
    pub fn bound_bytes(&self) -> u128 {
        let stacked = self.dense_bytes() * self.exponents as u128;
        self.evaluators as u128 * stacked + stacked.max(2 * self.dense_bytes())
    }

    /// The record.
    pub fn to_json(&self) -> Value {
        json!({
            "rows": self.rows, "classes": self.classes, "columns": self.columns,
            "exponents": self.exponents, "evaluators": self.evaluators,
            "dense_bytes_one_copy": self.dense_bytes().to_string(),
            "bound_bytes": self.bound_bytes().to_string(), "bound_gib": gib(self.bound_bytes()),
            "rule": "S = rows x columns x 8 x exponents (one evaluator's stacked matrix); bound = evaluators x S + max(S: the last evaluator's parts while vstack copies them, 2 dense copies: the evaluation point and the elimination); rows = sum of OrderContext::structure_counts(1) (st_solve::solve_restoring)",
        })
    }
}

/// [`RestoringLayout`] of the context (`Q_l` its `q`), with `max_primes` primes and both embeddings.
///
/// # Errors
///
/// From the classes, the flavour structures, `b` and the parameter expansion.
pub fn restoring_layout(
    ctx: &OrderContext,
    max_primes: usize,
) -> Result<RestoringLayout, OrderError> {
    let counts = ctx.structure_counts(1)?;
    let images = ctx.b_images(ctx.q())?;
    let mut exps: BTreeSet<Exponents> = BTreeSet::new();
    for img in &images {
        let parts = ctx
            .space
            .expand(img)
            .map_err(|x| OrderError::Invalid(x.to_string()))?;
        exps.extend(parts.into_keys());
    }
    Ok(RestoringLayout {
        rows: counts.iter().map(|(_, n)| n).sum(),
        classes: counts.len(),
        columns: ctx.q().len(),
        exponents: exps.len().max(1),
        evaluators: 2 * max_primes,
    })
}

/// Data of FULL support on `elements`: `sum_e sum_(m in support(e)) c(e, m) m E_e` with small integer
/// coefficients `c = 1 + (7 k + 3 j) mod 11` (`k` the element, `j` the monomial), real (hermitian data on
/// hermitian columns), as a vertex function of the context's order.
///
/// # Errors
///
/// From the supports and the functionals.
pub fn synthetic_data(
    ctx: &OrderContext,
    elements: &[Element],
) -> Result<LocalFunctional, OrderError> {
    let fields = ctx.model.fields();
    let mut total = Density::zero();
    for (k, e) in elements.iter().enumerate() {
        let support = ctx.element_support(e)?;
        if support.is_empty() {
            continue;
        }
        let poly = support
            .into_iter()
            .enumerate()
            .map(|(j, m)| {
                let c = 1 + ((7 * k + 3 * j) % 11) as i64;
                (m, GaussianRational::real(c.into()))
            })
            .collect();
        let coefficient: Atom = ctx.space.expression(&poly);
        let part = e
            .functional
            .density()
            .scale(fields, &coefficient)
            .map_err(|x| OrderError::Invalid(x.to_string()))?;
        total = &total + &part;
    }
    LocalFunctional::integrate(total).map_err(|x| OrderError::Invalid(x.to_string()))
}

// ------------------------------------------------------------------------------------------ fits on class records

/// The class records of a run, read by the reader of class records ([`ClassRecordSource`], with its `sm_ng`
/// reading), as the data of a MEASUREMENT of the joint fits: their time and memory on real records. The records
/// are NOT bound by a gate verdict (the order step's binding, `mu_ladder::binding`, makes the fit data of a step):
/// nothing measured on them is a result or closes an order.
struct MeasuredRecords<'m> {
    src: ClassRecordSource<'m>,
}

impl LaurentSource for MeasuredRecords<'_> {
    fn has_key_text(&self) -> bool {
        true
    }

    fn classes(&self) -> Vec<Vec<String>> {
        self.src.classes()
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        self.src.laurent_of(class, fp, names, samples)
    }
}

/// One measured fit of a key on a run's class records ([`record_fits`]).
#[derive(Clone, Debug)]
pub struct RecordFit {
    /// The ghost number.
    pub ghost: i32,
    /// The key `(r, k)`.
    pub key: (u32, u32),
    /// The classes fitted (those of the ghost number that hold a record).
    pub classes: usize,
    /// The elements fitted.
    pub columns: usize,
    /// Wall seconds of the fit (`tree_side::fit_keys`, one key).
    pub seconds: f64,
    /// [`fit_outcome`] (`fitted and verified` only for a verified fit), or the refusal.
    pub outcome: String,
    /// The sha256 of the fitted coefficients as text ([`coefficients_digest`]).
    pub coefficients_sha256: Option<String>,
}

/// The fitted coefficients as text (channel, element, exponents, real and imaginary parts), hashed: two builds of
/// the joint fit compare their results by this digest.
pub fn coefficients_digest(channels: &crate::orders::Channels) -> String {
    let mut text = String::new();
    for (t, per) in channels {
        for (name, poly) in per {
            for (e, c) in poly {
                text.push_str(&format!("{t};{name};{e:?};{};{}\n", c.re, c.im));
            }
        }
    }
    crate::group_graphs::sha256_hex(text.as_bytes())
}

/// The outcome of a fit by the verification it actually ran: "fitted and verified" for a verified fit only;
/// "fitted, not verified (<reason>)" for a switched-off one ([`crate::orders::FitOptions::unverified`]);
/// "fitted, not verified" for one never run.
pub fn fit_outcome(dimensions: &crate::orders::DimensionSet) -> String {
    match &dimensions.verification {
        crate::orders::Verification::Verified(_) => "fitted and verified".to_owned(),
        crate::orders::Verification::Skipped(r) => format!("fitted, not verified ({r})"),
        crate::orders::Verification::NotRun => "fitted, not verified".to_owned(),
    }
}

/// The joint fits of an order step's keys ([`crate::order_loop::order_keys`] of the context's order and `target`;
/// ghost number 1 with the diagonal keys) on a run's class records `records` (`(path, text)`) of the run's model
/// `model_text`, one fit per key and ghost number on the classes that hold a record (a named subset), timed: a
/// MEASUREMENT ([`MeasuredRecords`]). Returns the number of records read and the fits. The ONE entry where a fit of
/// a symbolic model may run without its verification (`opts` with [`crate::orders::FitOptions::unverified`] becomes
/// [`crate::orders::Verify::Measurement`]): it returns outcomes and digests, never a fit a step consumes, and writes
/// no store.
///
/// # Errors
///
/// A record the reader refuses; the key-text bound; an order outside the target.
pub fn record_fits(
    ctx: &OrderContext,
    model_text: &str,
    records: &[(String, String)],
    target: u32,
    opts: &FitOptions,
) -> Result<(usize, Vec<RecordFit>), String> {
    let opts = &opts.measurement();
    let mut src =
        ClassRecordSource::new(ctx.model, model_text).map_err(|e| format!("reader: {e}"))?;
    let mut classes = Vec::new();
    for (path, text) in records {
        classes.push(
            src.add(text)
                .map_err(|e| format!("{path}: refused by the reader: {e}"))?,
        );
    }
    let (kt, _) = crate::mu_ladder::order1::class_key_text_bound(
        ctx.model,
        &src,
        &classes,
        "the run's class records (a measurement)",
    )?;
    let measured = MeasuredRecords { src };
    let bare = LaurentData::new(&measured, ctx.order, &ctx.space).map_err(|e| e.to_string())?;
    let data = KeyTextData {
        data: &bare,
        bound: kt,
    };
    let keys = crate::order_loop::order_keys(ctx.order, target).map_err(|e| e.to_string())?;
    let sorted = |c: &[String]| {
        let mut c = c.to_vec();
        c.sort();
        c
    };
    let mut out = Vec::new();
    for ghost in [0, 1] {
        let fit: BTreeSet<Vec<String>> = crate::orders::fit_classes(ctx, ghost)
            .map_err(|e| e.to_string())?
            .iter()
            .map(|c| sorted(c))
            .collect();
        let taken: Vec<Vec<String>> = classes
            .iter()
            .filter(|c| fit.contains(&sorted(c)))
            .cloned()
            .collect();
        let selection = ClassSelection::subset(
            &taken,
            "a measurement on the classes the run's records hold",
        );
        let mut ks = keys.clone();
        if ghost == 1 {
            for k in 1..=ctx.order {
                if !ks.contains(&(k, k)) {
                    ks.push((k, k));
                }
            }
        }
        for key in ks {
            let t = std::time::Instant::now();
            let r = crate::tree_side::fit_keys(ctx, &data, ghost, &[key], &selection, opts);
            let seconds = t.elapsed().as_secs_f64();
            let (outcome, digest, columns) = match r {
                Ok(m) => {
                    let lm = &m[&key];
                    (
                        fit_outcome(&lm.dimensions),
                        Some(coefficients_digest(&lm.channels)),
                        lm.elements.len(),
                    )
                }
                Err(e) => (format!("refused: {e}"), None, 0),
            };
            out.push(RecordFit {
                ghost,
                key,
                classes: taken.len(),
                columns,
                seconds,
                outcome,
                coefficients_sha256: digest,
            });
        }
    }
    Ok((classes.len(), out))
}
