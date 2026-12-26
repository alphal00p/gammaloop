//! Class data from Laurent data of a loop back-end: the only way loop data
//! reach the fits.
//!
//! A loop back-end (the forest, per graph or per class) states the summed
//! ultraviolet data of a class on the samples of a fingerprinter as
//! [`Laurent`] data (`K_f T G = (i/(16 pi^2))^L sum c[r, k] eta^r / eps^k`,
//! one value per sample, rational and transcendental channels), as a
//! polynomial in the free parameters of the order: a [`ParametricLaurent`],
//! given by its terms or interpolated from values at evaluation points
//! ([`ParametricLaurent::interpolate`]). A back-end implements
//! [`LaurentSource`]; [`LaurentData`] turns it into
//! [`crate::matching::ClassData`] for the fits of [`crate::matching`] and
//! [`crate::st_solve`], and it does so ONLY through
//!
//! ```text
//! Readout::apply(lau.in_order(order, i), class_admission(lau, order, ghost number of the class))
//! ```
//!
//! so that every readout of a fit goes through the `(r, k)` key sums of the
//! readout, the order units and the refusal, key by key, of a transcendental
//! monomial the class rule ([`crate::constants::ClassAdmission`]) does not
//! admit at that key (`logM` anywhere, `zeta3` below order 3 or outside its
//! rows of [`crate::constants::KEY_ADMISSIONS`]): such data are refused by
//! name ([`MatchingError::Readout`] with the monomial, the key and the class),
//! never dropped. A back-end never reads `c[0, 1]` itself and never carries its own
//! sign.
//!
//! Two checks of a provider beside the fits:
//!
//! * [`LaurentData::check_support`]: class sums with a non-zero value in a
//!   class outside the fitted classes are refused by name (the fits read the
//!   ghost-number-0 and -1 classes of the basis layout only; data elsewhere
//!   would otherwise be neither fitted nor verified).
//! * [`unported_parameters`]: a model with a complex scalar parameter is
//!   refused by name before an order context is built (its directions and
//!   its grading are not ported).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use crate::{
    direct::DataForm,
    exact::PrimeField,
    fingerprint::{Fingerprinter, ISign, Samples},
    matching::{ClassData, MatchingError, OrderContext},
    params::{Exponents, ParameterSpace, ParametricMatrix, interpolate_outputs},
    readout::{Key, Laurent, Readout, ReadoutError},
    spec::Model,
};

fn readout_error(what: &str, class: &[String], source: ReadoutError) -> MatchingError {
    MatchingError::Readout {
        what: what.to_owned(),
        source,
        classes: vec![class.to_vec()],
    }
}

/// The value of the monomial with exponents `e` at `point`.
fn monomial_at(f: &PrimeField, point: &[u64], e: &[i64]) -> Result<u64, MatchingError> {
    let mut v = 1;
    for (k, x) in e.iter().enumerate() {
        if *x == 0 {
            continue;
        }
        let base = *point.get(k).ok_or_else(|| {
            MatchingError::Layer(format!(
                "a monomial in {} variables at a point of {}",
                e.len(),
                point.len()
            ))
        })?;
        let pw = f.pow(base, x.unsigned_abs());
        v = f.mul(
            v,
            if *x < 0 {
                f.inv(pw).map_err(|e| MatchingError::Layer(e.to_string()))?
            } else {
                pw
            },
        );
    }
    Ok(v)
}

/// Laurent data of one class on samples as a polynomial in the free
/// parameters: `sum_e x^e L_e`, every term [`Laurent`] data of the same loop
/// number, prime and number of samples.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ParametricLaurent {
    loops: u32,
    field: PrimeField,
    n: usize,
    terms: BTreeMap<Exponents, Laurent>,
    /// The form of every term ([`crate::direct`]): tagged unless made by [`ParametricLaurent::zero_of`].
    form: DataForm,
}

impl ParametricLaurent {
    /// Zero data (a class whose sum the back-end states to be zero), tagged.
    pub fn zero(loops: u32, field: PrimeField, n: usize) -> Self {
        Self::zero_of(DataForm::Tagged, loops, field, n)
    }

    /// Zero data of form `form` (direct data: every term added must be of that form).
    pub fn zero_of(form: DataForm, loops: u32, field: PrimeField, n: usize) -> Self {
        Self {
            loops,
            field,
            n,
            terms: BTreeMap::new(),
            form,
        }
    }

    /// The form of the data.
    pub fn form(&self) -> DataForm {
        self.form
    }

    /// Data from their terms; terms with equal exponents (after dropping
    /// trailing zeros) are added.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Incompatible`] for a term of another loop number, prime
    /// or number of samples.
    pub fn new(
        loops: u32,
        field: PrimeField,
        n: usize,
        terms: impl IntoIterator<Item = (Exponents, Laurent)>,
    ) -> Result<Self, ReadoutError> {
        let mut out = Self::zero(loops, field, n);
        for (e, lau) in terms {
            out.add_term(e, lau)?;
        }
        Ok(out)
    }

    /// Adds `x^e lau`.
    ///
    /// # Errors
    ///
    /// As [`ParametricLaurent::new`].
    pub fn add_term(&mut self, mut e: Exponents, lau: Laurent) -> Result<(), ReadoutError> {
        if lau.loops != self.loops || lau.field.p() != self.field.p() || lau.n != self.n {
            return Err(ReadoutError::Incompatible(format!(
                "a term ({}, {}, {}) in data ({}, {}, {})",
                lau.loops,
                lau.field.p(),
                lau.n,
                self.loops,
                self.field.p(),
                self.n
            )));
        }
        // two forms never meet in one sum (crate::direct::join); the term admitted by its own stamp, and the JOINED
        // stamp kept (a complete term added to convergent data makes them complete)
        let form =
            crate::direct::join(self.form, lau.form).map_err(|e| ReadoutError::Form(e.to_string()))?;
        lau.admit_stamp()?;
        self.form = form;
        while e.last() == Some(&0) {
            e.pop();
        }
        let new = match self.terms.remove(&e) {
            Some(old) => old.add(&lau)?,
            None => lau,
        };
        self.terms.insert(e, new);
        Ok(())
    }

    /// The loop number of the data.
    pub fn loops(&self) -> u32 {
        self.loops
    }

    /// The prime field.
    pub fn field(&self) -> &PrimeField {
        &self.field
    }

    /// The number of samples.
    pub fn n(&self) -> usize {
        self.n
    }

    /// The terms (exponents without trailing zeros).
    pub fn terms(&self) -> &BTreeMap<Exponents, Laurent> {
        &self.terms
    }

    /// Data are exact iff every term is (zero data are exact).
    pub fn exact(&self) -> bool {
        self.terms.values().all(|l| l.exact)
    }

    /// The names of the channels ([`crate::constants::RATIONAL`] or a transcendental monomial) with a non-zero
    /// value in some term.
    pub fn nonzero_channels(&self) -> BTreeSet<String> {
        self.terms
            .values()
            .flat_map(|l| {
                l.channels()
                    .into_iter()
                    .filter(|(_, c)| c.values().any(|v| v.iter().any(|x| *x != 0)))
                    .map(|(n, _)| n.to_owned())
                    .collect::<Vec<_>>()
            })
            .collect()
    }

    /// True if every value of every channel is zero.
    pub fn is_zero(&self) -> bool {
        self.terms.values().all(|l| {
            l.channels()
                .iter()
                .all(|(_, c)| c.values().all(|v| v.iter().all(|x| *x == 0)))
        })
    }

    /// The data at a point of the free parameters.
    ///
    /// # Errors
    ///
    /// A point with fewer coordinates than a monomial needs, a vanishing
    /// variable under a negative exponent.
    pub fn at(&self, point: &[u64]) -> Result<Laurent, MatchingError> {
        let f = &self.field;
        let mut out = Laurent::with_transcendental(
            self.loops,
            f.clone(),
            self.n,
            BTreeMap::new(),
            BTreeMap::new(),
            self.exact(),
        )
        .and_then(|x| x.with_form(self.form))
        .map_err(|e| MatchingError::Layer(e.to_string()))?;
        for (e, lau) in &self.terms {
            let m = monomial_at(f, point, e)?;
            out = out
                .add(&lau.multiply(m))
                .map_err(|e| MatchingError::Layer(e.to_string()))?;
        }
        Ok(out)
    }

    /// Data interpolated from their values at evaluation points: `evaluate`
    /// returns the data at a point of the free parameters of `space`; the
    /// result is the polynomial on `support` (exponent vectors) through
    /// `support.len() + extra_points` deterministic random points of `seed`
    /// (the extra points check that the data are polynomials on the support).
    ///
    /// # Errors
    ///
    /// Data that are not polynomials on `support` ([`MatchingError::Layer`]
    /// naming the channels and keys); incompatible values; the errors of
    /// `evaluate`.
    pub fn interpolate(
        mut evaluate: impl FnMut(&[u64]) -> Result<Laurent, MatchingError>,
        support: &[Exponents],
        space: &ParameterSpace,
        field: &PrimeField,
        seed: u64,
        extra_points: usize,
    ) -> Result<ParametricLaurent, MatchingError> {
        let npts = support.len() + extra_points;
        let points = if space.is_empty() {
            vec![Vec::new()]
        } else {
            space.random_points(field, npts, seed)
        };
        let values: Vec<Laurent> = points
            .iter()
            .map(|pt| evaluate(pt))
            .collect::<Result<_, _>>()?;
        let first = values
            .first()
            .ok_or_else(|| MatchingError::Layer("no evaluation point".into()))?;
        let (loops, n, exact) = (first.loops, first.n, values.iter().all(|v| v.exact));
        // every point admitted by its OWN stamp before anything is joined, and one stamp for every evaluation of the
        // same object (a joined `complete` certified a point stamped `zero_convergent_root` that carried a constant)
        for v in &values {
            v.admit_stamp()
                .map_err(|e| MatchingError::Layer(format!("an evaluation point: {e}")))?;
        }
        if let Some(v) = values.iter().find(|v| v.form != first.form) {
            return Err(MatchingError::Layer(format!(
                "InconsistentStamps: evaluations of one object stamped {} and {} (refused)",
                first.form.describe(),
                v.form.describe()
            )));
        }
        let form = first.form;
        // every (channel, key) present at some point; outputs: (channel, key, sample)
        let mut slots: BTreeSet<(String, Key)> = BTreeSet::new();
        for v in &values {
            if v.loops != loops || v.n != n || v.field.p() != field.p() {
                return Err(MatchingError::Layer(format!(
                    "evaluations of incompatible data: ({}, {}, {}) and ({loops}, {}, {n})",
                    v.loops,
                    v.field.p(),
                    v.n,
                    field.p()
                )));
            }
            for (name, per) in v.channels() {
                for k in per.keys() {
                    slots.insert((name.to_owned(), *k));
                }
            }
        }
        let slots: Vec<(String, Key)> = slots.into_iter().collect();
        let flat = |v: &Laurent| -> Vec<u64> {
            let mut out = Vec::with_capacity(slots.len() * n);
            for (name, k) in &slots {
                match v.channel(name).get(k) {
                    Some(x) => out.extend(x.iter().copied()),
                    None => out.extend(std::iter::repeat_n(0, n)),
                }
            }
            out
        };
        let lookup: HashMap<Vec<u64>, Vec<u64>> = points
            .iter()
            .cloned()
            .zip(values.iter().map(flat))
            .collect();
        let nout = slots.len() * n;
        let supports = vec![support.to_vec(); nout];
        let coefficients = interpolate_outputs(
            |pt| {
                lookup.get(pt).cloned().ok_or_else(|| {
                    crate::params::ParamsError::Grading(
                        "an interpolation point that was not evaluated".into(),
                    )
                })
            },
            &supports,
            space,
            field,
            seed,
            extra_points,
        )
        .map_err(|e| match e {
            crate::params::ParamsError::Inconsistent(outs) => {
                let named: BTreeSet<String> = outs
                    .iter()
                    .map(|o| {
                        let (name, k) = &slots[o / n.max(1)];
                        format!("{name}{k:?}")
                    })
                    .collect();
                MatchingError::Layer(format!(
                    "Laurent data that are not polynomials on their support at the keys {named:?}"
                ))
            }
            other => MatchingError::Layer(other.to_string()),
        })?;
        // coefficients: output j has support.len() coefficients, in order
        let m = support.len();
        let mut out = ParametricLaurent::zero_of(form, loops, field.clone(), n);
        for (s, e) in support.iter().enumerate() {
            let mut rational = BTreeMap::new();
            let mut transcendental: BTreeMap<String, BTreeMap<Key, Vec<u64>>> = BTreeMap::new();
            for (slot, (name, k)) in slots.iter().enumerate() {
                let vals: Vec<u64> = (0..n)
                    .map(|i| coefficients[(slot * n + i) * m + s])
                    .collect();
                if vals.iter().all(|x| *x == 0) {
                    continue;
                }
                if name == crate::readout::RATIONAL {
                    rational.insert(*k, vals);
                } else {
                    transcendental
                        .entry(name.clone())
                        .or_default()
                        .insert(*k, vals);
                }
            }
            if rational.is_empty() && transcendental.is_empty() {
                continue;
            }
            let lau = Laurent::with_transcendental(
                loops,
                field.clone(),
                n,
                rational,
                transcendental,
                exact,
            )
            .and_then(|x| x.with_form(form))
            .map_err(|e| MatchingError::Layer(e.to_string()))?;
            out.add_term(e.clone(), lau)
                .map_err(|e| MatchingError::Layer(e.to_string()))?;
        }
        Ok(out)
    }
}

/// A loop back-end: the summed Laurent data of the classes.
pub trait LaurentSource {
    /// The classes (sorted field names) in which the back-end has data
    /// (diagrams); data in other classes are zero.
    fn classes(&self) -> Vec<Vec<String>>;

    /// The summed data of `class` on `samples` of `fp` (over `fp`'s prime and
    /// in its dimension), as a polynomial in the free parameters `names` (in
    /// that order; every other parameter at its value in `fp`). A class
    /// without data is answered with [`ParametricLaurent::zero`] only when the
    /// back-end states that the sum vanishes; a class it cannot compute is an
    /// error, never zero.
    ///
    /// # Errors
    ///
    /// The back-end's refusals.
    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError>;

    /// True if the run produced the key text of these data
    /// ([`crate::matching::ClassData::has_key_text`]). No default (m2): every
    /// source states it.
    fn has_key_text(&self) -> bool;

    /// The one form of every class's data ([`crate::direct`]); a source of records of two forms refuses. Default:
    /// tagged (every source that existed before the direct form).
    ///
    /// # Errors
    ///
    /// Mixed forms, by name.
    fn form(&self) -> Result<DataForm, MatchingError> {
        Ok(DataForm::Tagged)
    }
}

/// [`ClassData`] over a [`LaurentSource`] (module documentation): every
/// readout is `Readout::apply(lau.in_order(order, i), adm)` with `adm` the class
/// rule of the class ([`crate::readout::class_admission`]).
pub struct LaurentData<'s> {
    source: &'s dyn LaurentSource,
    order: u32,
    names: Vec<String>,
    /// The ghost number of every field of the model (the ghost number of a class is
    /// the sum over its legs, as [`crate::matching::ghost_number`]).
    ghosts: BTreeMap<String, i32>,
    /// The back-end's data already evaluated, per class and fingerprinter identity
    /// ([`Fingerprinter::evaluation_identity`]), with the samples they were evaluated on: a
    /// second request on equal inputs (the per-key fits of one ghost number, their
    /// verifications) is served from here, never re-evaluated. Exact: equal inputs only.
    evaluated: Mutex<EvaluatedData>,
    source_calls: AtomicUsize,
    reused: AtomicUsize,
}

/// Evaluated back-end data per `(class, fingerprinter identity)`, with their samples.
type EvaluatedData = HashMap<(Vec<String>, String), Vec<(Samples, ParametricLaurent)>>;

impl<'s> LaurentData<'s> {
    /// The class data of order `order` (units `(i/(16 pi^2))^order`) of
    /// `source` in the free parameters of `space`.
    ///
    /// # Errors
    ///
    /// Order 0 and an order above four, whose constants are not stated
    /// ([`MatchingError::Readout`]).
    pub fn new(
        source: &'s dyn LaurentSource,
        order: u32,
        space: &ParameterSpace,
    ) -> Result<Self, MatchingError> {
        if order == 0 {
            return Err(readout_error(
                "class data",
                &[],
                ReadoutError::Invalid(format!("order {order}: readouts exist from order 1")),
            ));
        }
        if order > 4 {
            return Err(readout_error("class data", &[], ReadoutError::NotStated(order)));
        }
        let ghosts = space
            .model()
            .fields()
            .iter()
            .map(|f| (f.name.clone(), f.ghost_number))
            .collect();
        Ok(Self {
            source,
            order,
            names: space.names().to_vec(),
            ghosts,
            evaluated: Mutex::new(HashMap::new()),
            source_calls: AtomicUsize::new(0),
            reused: AtomicUsize::new(0),
        })
    }

    /// `(evaluations by the back-end, requests served from evaluated data)` so far.
    pub fn evaluation_counts(&self) -> (usize, usize) {
        (
            self.source_calls.load(Ordering::Relaxed),
            self.reused.load(Ordering::Relaxed),
        )
    }

    /// The ghost number of `class`: the sum of its legs' ghost numbers (equal to
    /// [`crate::matching::ghost_number`] on the model of the space).
    fn ghost_number(&self, class: &[String]) -> Result<i64, MatchingError> {
        let mut g = 0i64;
        for n in class {
            let Some(x) = self.ghosts.get(n) else {
                return Err(MatchingError::Layer(format!("class {class:?}: unknown field {n}")));
            };
            g += i64::from(*x);
        }
        Ok(g)
    }

    fn data(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        let id = (class.to_vec(), fp.evaluation_identity());
        {
            let done = self
                .evaluated
                .lock()
                .map_err(|_| MatchingError::Layer("evaluated class data: lock poisoned".into()))?;
            if let Some((_, pl)) = done
                .get(&id)
                .and_then(|v| v.iter().find(|(s, _)| s == samples))
            {
                self.reused.fetch_add(1, Ordering::Relaxed);
                return Ok(pl.clone());
            }
        }
        self.source_calls.fetch_add(1, Ordering::Relaxed);
        let pl = self.source.laurent(class, fp, &self.names, samples)?;
        if pl.n() != samples.n() || pl.field().p() != fp.field().p() {
            return Err(MatchingError::Layer(format!(
                "class {class:?}: the back-end returned {} values over p = {} for {} samples over p = {}",
                pl.n(),
                pl.field().p(),
                samples.n(),
                fp.field().p()
            )));
        }
        self.evaluated
            .lock()
            .map_err(|_| MatchingError::Layer("evaluated class data: lock poisoned".into()))?
            .entry(id)
            .or_default()
            .push((samples.clone(), pl.clone()));
        Ok(pl)
    }

    /// The readout of `lau` in the units of the order: the one path of the
    /// data to the fits.
    fn read(
        &self,
        readout: &Readout,
        class: &[String],
        lau: &Laurent,
        i_value: u64,
    ) -> Result<Vec<u64>, MatchingError> {
        let lau = lau
            .in_order(self.order, i_value)
            .map_err(|e| readout_error("class data", class, e))?;
        let adm = crate::readout::class_admission(&lau, self.order, self.ghost_number(class)?)
            .map_err(|e| readout_error("class data", class, e))?;
        let mut channels = readout
            .apply(&lau, &adm)
            .map_err(|e| readout_error("class data", class, e))?;
        Ok(channels
            .remove(&readout.monomial)
            .unwrap_or_else(|| vec![0; lau.n]))
    }

    /// The parameter point of `fp` in the free parameters.
    fn point(&self, fp: &Fingerprinter) -> Result<Vec<u64>, MatchingError> {
        self.names
            .iter()
            .map(|n| {
                fp.scalar_value(n)
                    .map_err(|e| MatchingError::Layer(e.to_string()))
            })
            .collect()
    }

    /// Refuses class sums that are non-zero in a class outside the fitted
    /// classes (ghost numbers 0 and 1 of the context): the source's data on
    /// `samples` samples of each such class in `D = 6` (full spinors) and `D =
    /// 4` (physical samples) in every field of
    /// [`crate::exact::decision_fields`] (the fields disagreeing is refused by
    /// name), every channel and key.
    ///
    /// # Errors
    ///
    /// [`MatchingError::Orphan`] naming the classes; the source's errors.
    pub fn check_support(&self, ctx: &OrderContext, samples: usize) -> Result<(), MatchingError> {
        let mut fitted: BTreeSet<Vec<String>> = BTreeSet::new();
        for g in [0, 1] {
            for mut c in ctx.classes(g)? {
                c.sort();
                fitted.insert(c);
            }
        }
        let mut bad = Vec::new();
        // each class is asked in the source's own leg order (a sorted copy only decides whether
        // it is fitted): a source refuses a class asked in another order than its run's
        for c in self.source.classes() {
            let mut sorted = c.clone();
            sorted.sort();
            if fitted.contains(&sorted) {
                continue;
            }
            // zero in every field of the one function, the fields disagreeing refused by name; evaluated inside
            // the decision scope (crate::exact::in_decision: the standard pair with the independent pair)
            let zero = crate::exact::in_decision(|| -> Result<Vec<bool>, MatchingError> {
                let mut zero = Vec::new();
                for df in crate::exact::decision_fields() {
                    let mut z = true;
                    for (d, physical) in [(6, false), (4, true)] {
                        let fp = ctx.fingerprinter(&df.field, d, ISign::Plus)?;
                        let blocks = ctx.blocks(&fp, &[(c.clone(), samples)], 717, physical)?;
                        let (_, smp) = &blocks[0];
                        if !self.data(&c, &fp, smp)?.is_zero() {
                            z = false;
                        }
                    }
                    zero.push(z);
                }
                Ok(zero)
            })?;
            // a symbolic model's verdict through crate::ng_cert, the producer the engine's records (the reader's
            // data)
            let zero = if ctx.model.is_symbolic() {
                crate::ng_cert::verdict(
                    crate::ng_cert::Boundary::ReaderDecoding,
                    &crate::ng_cert::Producer::Window(crate::exact::RECONSTRUCTION_PRIMES),
                    &zero,
                )
                .map_err(|e| MatchingError::Layer(format!("the support check of the class {c:?}: {e}")))?
            } else {
                crate::exact::fields_verdict(&zero).map_err(|e| {
                    MatchingError::Layer(format!("the support check of the class {c:?}: {e}"))
                })?
            };
            if !zero {
                bad.push(c);
            }
        }
        if bad.is_empty() {
            Ok(())
        } else {
            Err(MatchingError::Orphan {
                what: "class sums outside the fitted classes (ghost numbers 0 and 1)".into(),
                classes: bad,
            })
        }
    }
}

impl ClassData for LaurentData<'_> {
    fn order(&self) -> Option<u32> {
        Some(self.order)
    }

    fn has_key_text(&self) -> bool {
        self.source.has_key_text()
    }

    fn form(&self) -> Result<DataForm, MatchingError> {
        self.source.form()
    }

    fn parametric(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        space: &ParameterSpace,
        samples: &Samples,
    ) -> Result<ParametricMatrix, MatchingError> {
        if space.names() != self.names.as_slice() {
            return Err(MatchingError::Layer(format!(
                "class data in the parameters {:?} asked in {:?}",
                self.names,
                space.names()
            )));
        }
        let pl = self.data(class, fp, samples)?;
        // the readout against the class's OWN form before any term is read: empty data of a form the readout does
        // not admit (a pole-only class asked for its constant) are refused, never read as zero
        readout
            .admit_form(pl.form())
            .map_err(|e| readout_error("class data", class, e))?;
        let i = fp.representation().i();
        let k = space.len();
        let mut terms: BTreeMap<Exponents, Vec<u64>> = BTreeMap::new();
        for (e, lau) in pl.terms() {
            let v = self.read(readout, class, lau, i)?;
            if v.iter().all(|x| *x == 0) {
                continue;
            }
            let mut e = e.clone();
            if e.len() > k {
                return Err(MatchingError::Layer(format!(
                    "class {class:?}: a monomial in {} variables for {k} free parameters",
                    e.len()
                )));
            }
            e.resize(k, 0);
            terms.insert(e, v);
        }
        Ok(ParametricMatrix::new(
            fp.field().clone(),
            (samples.n(), 1),
            terms,
        ))
    }

    fn values(
        &self,
        readout: &Readout,
        class: &[String],
        fp: &Fingerprinter,
        samples: &Samples,
    ) -> Result<Vec<u64>, MatchingError> {
        let pl = self.data(class, fp, samples)?;
        readout
            .admit_form(pl.form())
            .map_err(|e| readout_error("class data", class, e))?;
        let lau = pl.at(&self.point(fp)?)?;
        self.read(readout, class, &lau, fp.representation().i())
    }
}

/// Refuses a model whose matching at order 1 is not ported, by name: a complex
/// scalar (non-matrix) parameter (its directions and its grading). Call it
/// before [`OrderContext::new`], which otherwise fails in the grading of the
/// parameter space without naming the parameter.
///
/// # Errors
///
/// [`MatchingError::NotPorted`] naming the parameters.
pub fn unported_parameters(model: &Model) -> Result<(), MatchingError> {
    let complex: Vec<&str> = model
        .spec()
        .parameters
        .iter()
        .filter(|p| !p.real && !model.is_matrix(&p.name))
        .map(|p| p.name.as_str())
        .collect();
    if complex.is_empty() {
        Ok(())
    } else {
        Err(MatchingError::NotPorted(format!(
            "the complex scalar parameters {complex:?} (their directions and grading at order 1)"
        )))
    }
}
