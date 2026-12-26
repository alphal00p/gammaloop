//! The zero and equality decisions at the boundaries of the path of a model with a SYMBOLIC multiplicity (`sm_ng`).
//!
//! A NON-EXACT zero or equality decision that TAKES EFFECT on that path (it admits, discards or publishes
//! something) is taken by [`decide`] (or, for a decision whose outcome per field is more than one bit, by
//! [`agree`]): in every field of [`crate::exact::decision_fields`], the standard pair AND the independent pair,
//! through [`crate::exact::decide_in_fields`] (zero or equal needs it in every field; not zero in the first field
//! is final; a disagreement is refused by its name, `FieldsDisagree` for the signature of a wrong reconstruction),
//! AFTER a check that no field of the independent pair is a field the decided operand was produced in
//! (`FieldsOverlap`; a producer without recorded fields: `ProducerFieldsMissing`). No field is chosen here: there
//! is ONE field function.
//!
//! The boundary is named from a closed list ([`Boundary`]). The record of a decision (`gamma5-zero-cert/2`) is
//! written by the writer, which does not exist yet: every decision passes through [`record_hook`], the ONE place
//! where that call goes; until then it counts the decisions per boundary and outcome ([`hook_counts`]), so that a
//! test shows the hook is reached.
//!
//! The guard ([`crate::exact::ZeroFields::check_field`]: the zero test of a symbolic model on a field of the
//! standard pair, a producing field, is refused) admits that field INSIDE a decision of this module only
//! (`crate::exact::in_decision`): there the independent pair is evaluated whenever the standard pair says zero, so
//! no decision rests on a producing field alone.

use std::collections::BTreeMap;

use crate::exact::{FieldRole, FieldsRefusal, PrimeField, PrimeSequence, decision_fields};

/// The boundaries of the `sm_ng` path where a decision takes effect (closed list; a new one is added here).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Boundary {
    /// (a) the published flavour-covariance verdict ([`crate::flavour_checks::covariance`]): per class, the
    /// functional at the samples equals the functional at the rotated samples.
    FlavourCovariance,
    /// (b) the verification of a joint fit of a symbolic model ([`crate::matching::verify`]): the fitted
    /// functional equals the data on independent samples (it admits the fit, the zero coefficients dropped with
    /// it, its reality and its support).
    FitVerification,
    /// (c) the per-power certificates of the restoring solve of a symbolic model (inclusions, real domain,
    /// cumulative N1..N4, uniqueness; `st_solve::graded`): the outcomes agree in every field.
    RestoringCertificate,
    /// (c) the verification of the solved restoring counterterm (`st_solve::graded`): `b DeltaS + X = 0` on the
    /// class data, the residual per power of `N_g`, and EVERY normalisation row of the prescription replayed on the
    /// published coefficients (the strict normalisation boundary), both embeddings of `i`.
    RestoringVerification,
    /// (d) the crate's one zero decision ([`crate::orders::recorded_zero_decision`]) on a symbolic model: the
    /// dimension rule at the sampling size.
    ZeroDecision,
    /// (d) the group step of the exact reduction of a symbolic model's object
    /// ([`crate::dirac_basis::decide_zero`], [`crate::dirac_basis::decide_key_difference_in`],
    /// [`crate::dirac_basis::decide_text_zero_in`]).
    GroupStep,
    /// (d) the reader's decoding check of a class record of a symbolic model
    /// ([`crate::forest_keys::ng_decode::decode_check`]): the reader's assembled coefficients equal the witness
    /// built from the written record.
    ReaderDecoding,
}

impl Boundary {
    /// Every boundary, in order.
    pub const ALL: [Boundary; 7] = [
        Boundary::FlavourCovariance,
        Boundary::FitVerification,
        Boundary::RestoringCertificate,
        Boundary::RestoringVerification,
        Boundary::ZeroDecision,
        Boundary::GroupStep,
        Boundary::ReaderDecoding,
    ];

    /// The stable name (a record's `boundary`).
    pub fn name(self) -> &'static str {
        match self {
            Boundary::FlavourCovariance => "sm_ng.flavour_covariance",
            Boundary::FitVerification => "sm_ng.fit_verification",
            Boundary::RestoringCertificate => "sm_ng.restoring_certificate",
            Boundary::RestoringVerification => "sm_ng.restoring_verification",
            Boundary::ZeroDecision => "sm_ng.zero_decision",
            Boundary::GroupStep => "sm_ng.group_step",
            Boundary::ReaderDecoding => "sm_ng.reader_decoding",
        }
    }
}

impl std::fmt::Display for Boundary {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}

/// Where the numbers of a decided operand were made (a record's `producer_fields`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Producer {
    /// The operand is exact (a text object, exact rationals of the model): no field made it.
    Exact,
    /// The operand was made inside the first `n` primes of [`PrimeSequence::standard`]: the window of an order
    /// step of a symbolic model ([`crate::orders::SYMBOLIC_STEP_PRIMES`], which
    /// [`crate::matching::OrderContext::reconstruct_with`] enforces for every reconstruction and its verification
    /// prime of the step) and the engine's projections (`exact::RECONSTRUCTION_PRIMES`).
    Window(usize),
    /// The operand was made in these primes (a fit's context primes, an imported ledger).
    Fields(Vec<u64>),
}

impl Producer {
    /// The primes (`None` for an exact operand).
    pub fn primes(&self) -> Option<Vec<u64>> {
        match self {
            Producer::Exact => None,
            Producer::Window(n) => Some(PrimeSequence::standard().take(*n).map(|f| f.p()).collect()),
            Producer::Fields(p) => Some(p.clone()),
        }
    }
}

/// The producers' bound that the step fields `fields` state ([`crate::exact::ZeroFields`]: a caller draws them
/// after every producer's primes): [`Producer::Window`] up to the position of their first prime in
/// [`PrimeSequence::standard`]; fields that are not drawn from that sequence state no bound
/// ([`Producer::Fields`] empty: `ProducerFieldsMissing`).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::ZeroFields, ng_cert::{Producer, producer_of}};
///
/// assert_eq!(producer_of(&ZeroFields::after_reconstruction(8)), Producer::Window(8));
/// assert_eq!(producer_of(&ZeroFields::after_reconstruction(4)), Producer::Window(4));
/// ```
pub fn producer_of(fields: &crate::exact::ZeroFields) -> Producer {
    let first = fields.primes()[0];
    match PrimeSequence::standard()
        .take(crate::exact::ZERO_FIELDS_SEARCH)
        .position(|f| f.p() == first)
    {
        Some(n) => Producer::Window(n),
        None => Producer::Fields(Vec::new()),
    }
}

/// A refusal of a decision at a boundary, by the names of [`crate::certificate`].
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
pub enum CertError {
    /// A field of the independent pair is a field the operand was produced in: the decision there is not
    /// independent of the producer.
    #[error(
        "FieldsOverlap: {boundary}: the independent field p = {prime} is a field the operand was produced in ({producer:?})"
    )]
    FieldsOverlap {
        /// The boundary.
        boundary: Boundary,
        /// The shared prime.
        prime: u64,
        /// The producer's primes.
        producer: Vec<u64>,
    },
    /// A producer that names no field.
    #[error("ProducerFieldsMissing: {boundary}: the producer of the operand names no field")]
    ProducerFieldsMissing {
        /// The boundary.
        boundary: Boundary,
    },
    /// The fields disagree ([`FieldsRefusal`]: `FieldsDisagree`, `StandardPairDisagree`,
    /// `IndependentPairDisagree`).
    #[error("{boundary}: {refusal}")]
    Fields {
        /// The boundary.
        boundary: Boundary,
        /// The refusal.
        refusal: FieldsRefusal,
    },
}

impl CertError {
    /// The refusal's name (`FieldsOverlap`, `ProducerFieldsMissing`, `FieldsDisagree`, ...).
    pub fn name(&self) -> &'static str {
        match self {
            CertError::FieldsOverlap { .. } => "FieldsOverlap",
            CertError::ProducerFieldsMissing { .. } => "ProducerFieldsMissing",
            CertError::Fields { refusal, .. } => match refusal {
                FieldsRefusal::FieldsDisagree { .. } => "FieldsDisagree",
                FieldsRefusal::StandardPairDisagree(_) => "StandardPairDisagree",
                FieldsRefusal::IndependentPairDisagree(_) => "IndependentPairDisagree",
                FieldsRefusal::Count { .. } => "Count",
            },
        }
    }
}

/// `Ok` unless a field of the independent pair of [`decision_fields`] is a field of `producer`
/// (`FieldsOverlap`) or the producer names no field (`ProducerFieldsMissing`).
///
/// # Errors
///
/// [`CertError::FieldsOverlap`], [`CertError::ProducerFieldsMissing`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::{FieldRole, decision_fields}, ng_cert::{Boundary, Producer, check_producer}};
///
/// let b = Boundary::FitVerification;
/// assert!(check_producer(b, &Producer::Exact).is_ok());
/// assert!(check_producer(b, &Producer::Window(8)).is_ok());
/// let independent = decision_fields().iter().find(|f| f.role == FieldRole::Independent).unwrap().field.p();
/// assert_eq!(check_producer(b, &Producer::Fields(vec![independent])).unwrap_err().name(), "FieldsOverlap");
/// assert_eq!(check_producer(b, &Producer::Window(10)).unwrap_err().name(), "FieldsOverlap");
/// assert_eq!(check_producer(b, &Producer::Fields(vec![])).unwrap_err().name(), "ProducerFieldsMissing");
/// ```
pub fn check_producer(boundary: Boundary, producer: &Producer) -> Result<(), CertError> {
    let Some(primes) = producer.primes() else {
        return Ok(());
    };
    if primes.is_empty() {
        return Err(CertError::ProducerFieldsMissing { boundary });
    }
    for f in decision_fields().iter().filter(|f| f.role == FieldRole::Independent) {
        if primes.contains(&f.field.p()) {
            return Err(CertError::FieldsOverlap {
                boundary,
                prime: f.field.p(),
                producer: primes,
            });
        }
    }
    Ok(())
}

/// [`check_producer`] for a decision whose fields are evaluated further on: a refusal reaches [`record_hook`].
///
/// # Errors
///
/// As [`check_producer`].
pub fn admit_producer(boundary: Boundary, producer: &Producer) -> Result<(), CertError> {
    check_producer(boundary, producer).inspect_err(|_| record_hook(boundary, Outcome::Refused))
}

/// The ACTUAL producer of an operand made in the primes of `ctx` (from its `prime_offset`): the `max_primes` primes
/// of a reconstruction and its verification prime ([`crate::matching::OrderContext::reconstruct_with`];
/// [`crate::matching::verify`] states the same), so that a producer reaching an independent field is
/// `FieldsOverlap` at the boundary.
///
/// # Errors
///
/// [`crate::matching::OrderContext::prime`]'s (`UnsupportedPrimeOffset`).
pub fn producer_in(
    ctx: &crate::matching::OrderContext,
    max_primes: usize,
) -> Result<Producer, crate::matching::MatchingError> {
    Ok(Producer::Fields(
        (0..=max_primes)
            .map(|k| ctx.prime(k).map(|f| f.p()))
            .collect::<Result<_, _>>()?,
    ))
}

/// The fields a decision of `model` is handed, ADMITTED (no caller fields on the symbolic route). A NUMERIC model's
/// (independent of the producing fields, [`crate::exact::ZeroFields::check_independent`]), the standard pair only
/// (`ZeroFieldsNotTheStep` otherwise). A model with a SYMBOLIC multiplicity takes no field from its caller: its
/// decisions are taken in every field of [`decision_fields`] (through this module); the only fields it is handed are
/// the step's ([`crate::orders::step_zero_fields`], which choose nothing), any other refused before any evaluation
/// (`ZeroFieldsNotIndependent`, `ZeroFieldsNotTheStep`). Every decision function that takes fields calls this.
///
/// # Errors
///
/// [`crate::exact::ZeroFieldsError::NotIndependent`], [`crate::exact::ZeroFieldsError::NotTheStep`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::ZeroFields, ng_cert::admit_fields, orders::step_zero_fields, spec::{Model, SamplingSize}};
///
/// let one = Model::builtin("sm_one_family")?;
/// assert!(admit_fields(&one, &ZeroFields::standard()).is_ok());
/// assert!(admit_fields(&one, &ZeroFields::after_reconstruction(4)).is_err()); // ZeroFieldsNotTheStep
/// let ng = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 4, margin: 0 })?;
/// assert!(admit_fields(&ng, &step_zero_fields(&ng)).is_ok());
/// for f in [ZeroFields::standard(), ZeroFields::after_reconstruction(2), ZeroFields::after_reconstruction(9)] {
///     assert!(admit_fields(&ng, &f).is_err());
/// }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// The scope that admits the standard pair inside a decision of this module is crate only:
///
/// ```compile_fail
/// let _ = feynkit_renorm::exact::in_decision(|| ());
/// ```
pub fn admit_fields(
    model: &crate::spec::Model,
    fields: &crate::exact::ZeroFields,
) -> Result<(), crate::exact::ZeroFieldsError> {
    fields.check_independent(model.name(), model.is_symbolic())?;
    // Every model decides on its step's fields only: a symbolic one after the reconstruction's primes, a numeric
    // one on the standard pair (the two-prime numeric route is removed, as the deletion of the standard-pair
    // variant; a numeric model handed other fields is refused here, not decided on two primes)
    let step = crate::orders::step_zero_fields(model);
    if *fields != step {
        return Err(crate::exact::ZeroFieldsError::NotTheStep {
            model: model.name().to_owned(),
            primes: fields.primes(),
            step: step.primes(),
        });
    }
    Ok(())
}

/// The outcome of a decision at a boundary, as the hook sees it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Outcome {
    /// Zero, or equal, in every field.
    Zero,
    /// Not zero, or not equal (final in the first field, or in every field).
    NonZero,
    /// Refused (overlap, missing producer fields, a disagreement of the fields).
    Refused,
    /// The evaluation failed (an error of the caller's evaluation, passed on).
    Error,
    /// The decision was switched off on the measurement path (a fit without its verification,
    /// [`crate::orders::Verify::Measurement`]; its outcome is a measurement, never consumed): no certificate exists.
    /// The step path refuses such a fit at the fit (`EvidenceMissing`).
    Unverified,
}

static HOOK: std::sync::Mutex<BTreeMap<(Boundary, Outcome), u64>> = std::sync::Mutex::new(BTreeMap::new());

/// The decisions that reached the hook with a consumer's identity ([`with_identity`]).
static IDENTIFIED: std::sync::Mutex<Vec<(Boundary, String, Outcome)>> = std::sync::Mutex::new(Vec::new());

thread_local! {
    /// The identities of the typed decisions being taken on this thread ([`with_identity`]), innermost last.
    static IDENTITY: std::cell::RefCell<Vec<String>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Runs `f` with `identity` (what a consumer decides, naming its class: a closing's typed zero decision,
/// `order_loop::ClosingZero`) attached to every decision of this module inside it: [`record_hook`] receives it, so
/// that the boundary record of the decision is the consumer's typed decision, not a second record beside it.
pub fn with_identity<R>(identity: &str, f: impl FnOnce() -> R) -> R {
    struct Pop;
    impl Drop for Pop {
        fn drop(&mut self) {
            IDENTITY.with(|s| {
                s.borrow_mut().pop();
            });
        }
    }
    IDENTITY.with(|s| s.borrow_mut().push(identity.to_owned()));
    let _pop = Pop;
    f()
}

/// The decisions that reached [`record_hook`] inside [`with_identity`] in this process: boundary, identity, outcome.
pub fn identified_records() -> Vec<(Boundary, String, Outcome)> {
    IDENTIFIED.lock().map(|v| v.clone()).unwrap_or_default()
}

/// THE place where the record of a decision at `boundary` (`gamma5-zero-cert/2`: boundary, identity, kind,
/// operand, producer fields, fields, outcome, refusal) is written by the writer (it does not exist yet; this
/// package writes no record format of its own). Until then it counts the decisions per boundary and outcome
/// ([`hook_counts`]) and keeps those taken for a consumer's typed decision with its identity
/// ([`with_identity`], [`identified_records`]).
pub fn record_hook(boundary: Boundary, outcome: Outcome) {
    if let Ok(mut h) = HOOK.lock() {
        *h.entry((boundary, outcome)).or_default() += 1;
    }
    if let Some(identity) = IDENTITY.with(|s| s.borrow().last().cloned())
        && let Ok(mut v) = IDENTIFIED.lock()
    {
        v.push((boundary, identity, outcome));
    }
}

/// The decisions that reached [`record_hook`] in this process, per boundary and outcome.
pub fn hook_counts() -> BTreeMap<(Boundary, Outcome), u64> {
    HOOK.lock().map(|h| h.clone()).unwrap_or_default()
}

/// A zero or equality decision at `boundary` (module documentation): the producer checked
/// ([`check_producer`]), then `decide(i, field)` (whether the decided quantity vanishes, or the two sides are
/// equal, in field `i` of [`decision_fields`]) through [`crate::exact::decide_in_fields`], inside
/// `crate::exact::in_decision`; the outcome goes to [`record_hook`]. A refusal is mapped by `refused`.
///
/// # Errors
///
/// The first error of `decide`; [`CertError`] through `refused`.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{exact::PrimeField, ng_cert::{Boundary, Producer, decide}};
///
/// let p1p2 = u128::from(PrimeField::standard().p()) * u128::from(PrimeField::second().p());
/// let zero_mod = |x: u128| move |_: usize, f: &PrimeField| Ok::<bool, String>(x.is_multiple_of(u128::from(f.p())));
/// let b = Boundary::FitVerification;
/// assert_eq!(decide(b, &Producer::Window(8), zero_mod(0), |e| e.to_string()), Ok(true));
/// assert_eq!(decide(b, &Producer::Window(8), zero_mod(7), |e| e.to_string()), Ok(false));
/// // a residual divisible by the standard pair: refused by name, never zero
/// let e = decide(b, &Producer::Window(8), zero_mod(p1p2), |e| e.to_string()).unwrap_err();
/// assert!(e.contains("FieldsDisagree:"), "{e}");
/// ```
pub fn decide<E>(
    boundary: Boundary,
    producer: &Producer,
    decide: impl FnMut(usize, &PrimeField) -> Result<bool, E>,
    refused: impl FnOnce(CertError) -> E,
) -> Result<bool, E> {
    if let Err(e) = check_producer(boundary, producer) {
        record_hook(boundary, Outcome::Refused);
        return Err(refused(e));
    }
    let by_fields = std::cell::Cell::new(false);
    let out = crate::exact::in_decision(|| {
        crate::exact::decide_in_fields(decide, |refusal| {
            by_fields.set(true);
            refused(CertError::Fields { boundary, refusal })
        })
    });
    record_hook(
        boundary,
        match &out {
            Ok(true) => Outcome::Zero,
            Ok(false) => Outcome::NonZero,
            Err(_) if by_fields.get() => Outcome::Refused,
            Err(_) => Outcome::Error,
        },
    );
    out
}

/// A decision at `boundary` taken in EVERY field of [`decision_fields`] by the caller (inside
/// `crate::exact::in_decision`): `zero[i]` says whether the decided quantity vanishes (or the sides are equal) in
/// field `i`; the producer is checked ([`check_producer`]) and the outcomes combined by
/// [`crate::exact::fields_verdict`] (zero only if zero in all; a disagreement refused by its name). The outcome
/// goes to [`record_hook`].
///
/// # Errors
///
/// [`CertError`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::ng_cert::{Boundary, Producer, verdict};
///
/// let b = Boundary::GroupStep;
/// assert_eq!(verdict(b, &Producer::Window(8), &[true; 4]), Ok(true));
/// assert_eq!(verdict(b, &Producer::Window(8), &[false; 4]), Ok(false));
/// assert_eq!(verdict(b, &Producer::Window(8), &[true, true, false, false]).unwrap_err().name(), "FieldsDisagree");
/// ```
pub fn verdict(boundary: Boundary, producer: &Producer, zero: &[bool]) -> Result<bool, CertError> {
    let out = check_producer(boundary, producer)
        .and_then(|()| crate::exact::fields_verdict(zero).map_err(|refusal| CertError::Fields { boundary, refusal }));
    record_hook(
        boundary,
        match &out {
            Ok(true) => Outcome::Zero,
            Ok(false) => Outcome::NonZero,
            Err(_) => Outcome::Refused,
        },
    );
    out
}

/// A decision at `boundary` whose outcome in a field is more than one bit (the stages, ranks and witnesses of a
/// certificate), evaluated by the caller in EVERY field of [`decision_fields`] (inside `crate::exact::in_decision`):
/// the producer is checked ([`check_producer`]) and the outcomes must all be equal, a difference refused by the
/// names ([`crate::exact::fields_verdict`] on each field's outcome against its own pair's first field, the
/// independent pair's against the standard pair's: the pairs differing is `FieldsDisagree`, a pair differing within
/// itself `StandardPairDisagree` / `IndependentPairDisagree`, also when all differ). The hook records an agreement
/// as `Zero`.
///
/// # Errors
///
/// [`CertError`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::ng_cert::{Boundary, Producer, agreed};
///
/// let b = Boundary::RestoringCertificate;
/// assert!(agreed(b, &Producer::Window(8), &[3, 3, 3, 3]).is_ok());
/// // the standard pair says rank 2 (a multiple of its primes), the independent pair rank 3
/// assert_eq!(agreed(b, &Producer::Window(8), &[2, 2, 3, 3]).unwrap_err().name(), "FieldsDisagree");
/// assert_eq!(agreed(b, &Producer::Window(8), &[3, 3, 3, 2]).unwrap_err().name(), "IndependentPairDisagree");
/// // the independent pair differs within itself AND from the standard pair: [1, 1, 2, 3]
/// assert_eq!(agreed(b, &Producer::Window(8), &[1, 1, 2, 3]).unwrap_err().name(), "IndependentPairDisagree");
/// assert_eq!(agreed(b, &Producer::Window(8), &[1, 2, 3, 3]).unwrap_err().name(), "StandardPairDisagree");
/// ```
pub fn agreed<T: PartialEq>(boundary: Boundary, producer: &Producer, outcomes: &[T]) -> Result<(), CertError> {
    // per field: its pair's first field's outcome equal to its own, the independent pair's first field's compared
    // with the standard pair's, so that fields_verdict names the pair that differs; a wrong count is
    // fields_verdict's `Count`
    let fields = decision_fields();
    let first = |role: FieldRole| fields.iter().zip(outcomes).find(|(f, _)| f.role == role).map(|(_, o)| o);
    let same: Vec<bool> = match (first(FieldRole::Standard), first(FieldRole::Independent)) {
        (Some(s), Some(i)) if outcomes.len() == fields.len() => fields
            .iter()
            .zip(outcomes)
            .map(|(f, o)| if f.role == FieldRole::Standard { o == s } else { (o == i) == (i == s) })
            .collect(),
        _ => outcomes.iter().map(|o| outcomes.first() == Some(o)).collect(),
    };
    let out = check_producer(boundary, producer)
        .and_then(|()| crate::exact::fields_verdict(&same).map_err(|refusal| CertError::Fields { boundary, refusal }))
        .map(|_| ());
    record_hook(
        boundary,
        if out.is_ok() {
            Outcome::Zero
        } else {
            Outcome::Refused
        },
    );
    out
}

#[cfg(test)]
mod tests {
    use super::{Boundary, hook_counts};
    use crate::{
        exact::{ZeroFields, ZeroFieldsError, in_decision},
        functional::LocalFunctional,
        orders::{OrderError, recorded_zero_decision, step_zero_fields},
        spec::{Model, SamplingSize},
    };

    /// Inside `exact::in_decision` (visible in the crate only) the one zero decision of a symbolic model still takes
    /// no caller fields: the standard pair is refused by
    /// name before any evaluation (the symbolic route is checked before the standard pair's numeric route) and no
    /// zero decision reaches the hook; the step's fields are admitted (control).
    #[test]
    fn in_decision_opens_no_numeric_route_of_a_symbolic_model() {
        let model = Model::builtin_sampled("sm_ng", SamplingSize { minimum: 4, margin: 0 }).unwrap();
        let rule = crate::dirac_basis::DecisionRule::interim();
        let zero = LocalFunctional::default();
        let decisions = || {
            hook_counts()
                .iter()
                .filter(|((b, _), _)| *b == Boundary::ZeroDecision)
                .map(|(_, n)| *n)
                .sum::<u64>()
        };
        let before = decisions();
        let r = in_decision(|| recorded_zero_decision(&model, &zero, &[], &rule, None, &ZeroFields::standard()));
        assert!(
            matches!(
                r,
                Err(OrderError::ZeroFields(ZeroFieldsError::NotIndependent { .. } | ZeroFieldsError::NotTheStep { .. }))
            ),
            "{r:?}"
        );
        assert_eq!(decisions(), before);
        assert!(super::admit_fields(&model, &step_zero_fields(&model)).is_ok());
    }
}
