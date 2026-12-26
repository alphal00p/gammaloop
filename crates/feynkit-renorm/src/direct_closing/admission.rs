//! Admission of an order-`l` direct store at the consuming order `c = l + 1` (checks 0-9, then the producer fields).
//!
//! Order: 0 the order inside the target, before anything is read; 1-2 the integrity of the producer report and of the
//! store; 3 the direct stamp and the producer; 4 order, target, binding; 5 the option; 6 the store's target and stamps;
//! 7 names; 8 the exact shape. Checks 0-8 read bytes and structure only and make NO decision; the lower report's
//! producer fields are read only after them (`ProducerFieldsMissing`), declared together with the caller's
//! (`caller_primes ∪ lower`) and BOUND to the token, and only then are checks 8b and 9 decided, every decision under
//! ONE scope ([`super::producer_scope_admission`]) through `orders::zero_in_check_certified`; the guard returns this
//! invocation's records for that scope in [`AdmittedLower`], which every gate that uses it adds to its own. Check 9's
//! recomputation reaches `Brst::bd_image`: it runs inside the collector, and its certified prunes are carried BY VALUE
//! in the token's ONE prune list ([`AdmittedLower::prunes`]). The token binds the consumer order, the model identity
//! and the required producer fields.

use serde_json::{Value, json};
use symbolica::atom::AtomCore;

use super::decide::{Ask, Decider, Ledger};
use super::{
    DirectClosingError as E, PROVENANCE_LOWER_CHAIN, PROVENANCE_REPORT_ONLY, PROVENANCE_REQUIRED, PRODUCER, Res,
    has_direct_stamp,
    is_tagged_remainder, layer, model_identity,
    restoring_name, rule_text, source_name, store_shape, table_order,
};
use crate::certificate::{self, Boundary, Certificate};
use crate::direct::DirectOptionLabel;
use crate::functional::LocalFunctional;
use crate::mu_ladder::binding::{BindingKind, ReadRefusal, Verified, read_verified_typed};
use crate::mu_ladder::order_l::{LowerBytes, LowerInput, lower_provenance};
use crate::spec::Model;
use crate::store::{Normalisation, OrderStore};

/// A direct store admitted at the consuming order: private fields, made only by [`admit_lower`].
#[derive(Clone, Debug)]
pub struct AdmittedLower {
    store: OrderStore,
    model: String,
    order: u32,
    consumer: u32,
    target: u32,
    option: DirectOptionLabel,
    provenance: Value,
    producer_fields: Vec<u64>,
    required_fields: Vec<u64>,
    records: Vec<Certificate>,
    ledger: Ledger,
    prunes: super::prunes::PruneList,
    report: Value,
}

impl AdmittedLower {
    /// The admitted store (order `l`).
    #[must_use]
    pub fn store(&self) -> &OrderStore {
        &self.store
    }

    /// Its order `l`.
    #[must_use]
    pub fn order(&self) -> u32 {
        self.order
    }

    /// The consuming order `c = l + 1` the token was admitted for (bound).
    #[must_use]
    pub fn consumer(&self) -> u32 {
        self.consumer
    }

    /// The identity of the model the token was admitted under ([`super::model_identity`]: bound).
    #[must_use]
    pub fn model_identity(&self) -> &str {
        &self.model
    }

    /// The check of every public consumer of the token: the order and the model it is used for are those it was
    /// admitted for.
    ///
    /// # Errors
    ///
    /// `AdmittedLowerMismatch`.
    pub fn bound_to(&self, model: &Model, consumer_order: u32, what: &str) -> Res<()> {
        let id = model_identity(model);
        if consumer_order != self.consumer || id != self.model {
            return Err(E::AdmittedLowerMismatch(format!(
                "{what}: the lower store was admitted for order {} under the model {}; used for order {consumer_order} under the model {id} (a token is never reused; refused)",
                self.consumer, self.model
            )));
        }
        Ok(())
    }

    /// The target `T`.
    #[must_use]
    pub fn target(&self) -> u32 {
        self.target
    }

    /// The direct option of the chain.
    #[must_use]
    pub fn option(&self) -> DirectOptionLabel {
        self.option
    }

    /// The lower chain's provenance (`order_l::lower_provenance`: `final`, the producer's binding, the digests).
    #[must_use]
    pub fn provenance(&self) -> &Value {
        &self.provenance
    }

    /// The lower producer's fields as its report states them.
    #[must_use]
    pub fn producer_fields(&self) -> &[u64] {
        &self.producer_fields
    }

    /// The REQUIRED producer fields bound to the token: the lower producer's and the admitting caller's, as declared
    /// for checks 8b and 9.
    #[must_use]
    pub fn required_fields(&self) -> &[u64] {
        &self.required_fields
    }

    /// Installs the token's required producer fields (`certificate::set_producer_fields`, which REPLACES the
    /// process-wide value): a public consumer calls it under the module's lock, never relying on a value another
    /// admission set (the A-B-A sequence).
    pub(crate) fn install_fields(&self) {
        certificate::set_producer_fields(&self.required_fields);
    }

    /// The records of checks 8b and 9, taken out of the sink by the admission's scope.
    #[must_use]
    pub fn records(&self) -> &[Certificate] {
        &self.records
    }

    /// The obligations of checks 8b and 9 (with their operand digests).
    #[must_use]
    pub fn ledger(&self) -> &Ledger {
        &self.ledger
    }

    /// Check 9's certified prunes, BY VALUE: THE token's prune list.
    pub(crate) fn prunes(&self) -> &super::prunes::PruneList {
        &self.prunes
    }

    /// The admission's report (checks passed, decisions counted, digests).
    #[must_use]
    pub fn report(&self) -> &Value {
        &self.report
    }
}

/// The one rule of reading (`mu_ladder::binding::read_verified_typed`), its two refusals matched by VARIANT (never
/// by the text) onto the module's names; the detail carries no second copy of the name.
fn read_pinned(
    path: &std::path::Path,
    stated: &str,
    names: &Verified<'_>,
    missing: fn(String) -> E,
    mismatch: fn(String) -> E,
) -> Res<Vec<u8>> {
    read_verified_typed(path, stated, names).map_err(|r| match r {
        ReadRefusal::Missing { detail } => missing(detail),
        ReadRefusal::Mismatch { detail } => mismatch(detail),
    })
}

fn hex64(v: &Value) -> bool {
    v.as_str().is_some_and(|s| {
        s.len() == 64
            && s.bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    })
}

/// The producer report's one form (as `order_l`'s reader): an object, `order`, `target` integers, `store.sha256` hex,
/// `provenance.final` a boolean.
fn report_form(bytes: &[u8]) -> Res<Value> {
    let p: Value = serde_json::from_slice(bytes).map_err(|e| {
        E::LowerProducerUnreadable(format!("the lower store's producer report is not JSON: {e} (refused)"))
    })?;
    let mut form = Vec::new();
    if !p.is_object() {
        form.push("the report (an object)");
    }
    if !p["order"].is_u64() {
        form.push("order (an integer)");
    }
    if !p["target"].is_u64() {
        form.push("target (an integer)");
    }
    if !hex64(&p["store"]["sha256"]) {
        form.push("store.sha256 (64 lower-case hex)");
    }
    if !p["provenance"]["final"].is_boolean() {
        form.push("provenance.final (a boolean)");
    }
    if !form.is_empty() {
        return Err(E::LowerProducerMalformed(format!(
            "the lower store's producer report lacks or mistypes {} (refused, never read as final)",
            form.join(", ")
        )));
    }
    Ok(p)
}

/// The producer fields a report states (`producer_fields`: a non-empty list of integers).
fn stated_fields(report: &Value) -> Option<Vec<u64>> {
    let a = report["producer_fields"].as_array()?;
    let v: Option<Vec<u64>> = a.iter().map(Value::as_u64).collect();
    v.filter(|v| !v.is_empty())
}

/// One prime offset as a report states it, admitted ([`certificate::admit_prime_offset`]) before any window is built.
///
/// # Errors
///
/// `ProducerFieldsMissing` (not a non-negative integer: never a default offset); `Layer` (`UnsupportedPrimeOffset`).
pub(crate) fn stated_offset(v: &Value, what: &str) -> Res<usize> {
    let k = v.as_u64().and_then(|k| usize::try_from(k).ok()).ok_or_else(|| {
        E::ProducerFieldsMissing(format!(
            "the producer report states no {what} (an integer): the producers' prime offsets of its store are not known (refused, never a default)"
        ))
    })?;
    certificate::admit_prime_offset(k, what).map_err(E::Layer)
}

/// The prime offsets of every producer of a direct store, as its producer report's `provenance` (`prov`, of a report
/// of order `order`) states them, for the writer (`order_l::producer_offsets`). The producer's own offset is
/// `prime_sampling.prime_offset` (every direct step report states it, `closing::provenance`) or
/// `sampling.prime_offset` (stated since this rule); both stated must agree, neither is refused. The offsets below it
/// are its `producer_offsets` (stated since this rule); a report without them is taken at order 1 only (nothing is
/// below order 1). Returns the producer's sampling (as stated) and the offsets, sorted, each once.
///
/// # Errors
///
/// `ProducerFieldsMissing` naming what the report does not state, or the two offsets that disagree; `Layer`
/// (`UnsupportedPrimeOffset`).
pub(crate) fn producer_offsets_of(prov: &Value, order: u64) -> Res<(Value, Vec<usize>)> {
    let (sampling, own) = match (&prov["sampling"]["prime_offset"], &prov["prime_sampling"]["prime_offset"]) {
        (Value::Null, Value::Null) => {
            return Err(E::ProducerFieldsMissing(
                "the producer report's provenance states neither prime_sampling.prime_offset nor sampling.prime_offset: the producers' prime offsets of its store are not known (refused, never a default)".into(),
            ));
        }
        (s, Value::Null) => (prov["sampling"].clone(), stated_offset(s, "sampling.prime_offset")?),
        (Value::Null, p) => (prov["prime_sampling"].clone(), stated_offset(p, "prime_sampling.prime_offset")?),
        (s, p) => {
            let (a, b) = (stated_offset(s, "sampling.prime_offset")?, stated_offset(p, "prime_sampling.prime_offset")?);
            if a != b {
                return Err(E::ProducerFieldsMissing(format!(
                    "the producer report's provenance states sampling.prime_offset {a} and prime_sampling.prime_offset {b}: its producer's offset is not known (refused)"
                )));
            }
            (prov["sampling"].clone(), a)
        }
    };
    let mut out = std::collections::BTreeSet::from([own]);
    match &prov["producer_offsets"] {
        Value::Null if order <= 1 => {}
        Value::Null => {
            return Err(E::ProducerFieldsMissing(format!(
                "the producer report of order {order} states no provenance.producer_offsets (a store of order 2 or more states every offset below it; refused)"
            )));
        }
        Value::Array(list) => {
            for v in list {
                out.insert(stated_offset(v, "provenance.producer_offsets as offsets")?);
            }
        }
        _ => {
            return Err(E::ProducerFieldsMissing(
                "the producer report's provenance.producer_offsets is not a list (refused)".into(),
            ));
        }
    }
    Ok((sampling, out.into_iter().collect()))
}

/// Check 4's binding kind of a DIRECT chain: a direct gate verdict only (`BindingKind::GateVerdictDirect`, a
/// PASSING `/3` admitted through the `DirectVerdict::admit`); the tagged gate verdict (`/2`) and the order-1
/// rehearsal kind are refused `LowerProducerUnbound`. The kind is read from the BOUND copy, the report's
/// `provenance.binding` (the one check 6 binds to the store); a top-level `binding` that is not that one is
/// refused too (finality, `order_l`, reads the top level).
fn direct_kind(p: &Value) -> Res<()> {
    let bound = &p["provenance"]["binding"];
    if let Some(top) = p.get("binding")
        && top != bound
    {
        return Err(E::LowerProducerUnbound(format!(
            "the producer report's top-level binding {top} is not its provenance's (bound) binding {bound}: one binding per chain (refused)"
        )));
    }
    let kind = bound["kind"].as_str().and_then(BindingKind::from_report_kind);
    if kind == Some(BindingKind::GateVerdictDirect) {
        return Ok(());
    }
    Err(E::LowerProducerUnbound(format!(
        "the producer report's provenance.binding.kind is {}; a direct chain takes only the direct gate verdict {:?} (BindingKind::GateVerdictDirect): the tagged gate verdict and the rehearsal kind are refused",
        bound["kind"],
        BindingKind::GateVerdictDirect.report_kind()
    )))
}

/// Check 6's provenance: the store's provenance holds every key of [`PROVENANCE_REQUIRED`] (and
/// [`PROVENANCE_LOWER_CHAIN`] at `l >= 2`), `external_space` one space per order `1..=l`, and it EQUALS the report's
/// provenance on every key but the report's own ([`PROVENANCE_REPORT_ONLY`]).
pub(crate) fn same_provenance(store_prov: &Value, report_prov: &Value, l: u32) -> Res<()> {
    let store = store_prov.as_object().cloned().unwrap_or_default();
    let mut report = report_prov.as_object().cloned().unwrap_or_default();
    for k in PROVENANCE_REPORT_ONLY {
        report.remove(k);
    }
    let lower: &[&str] = if l >= 2 { &PROVENANCE_LOWER_CHAIN } else { &[] };
    let required = PROVENANCE_REQUIRED.iter().chain(lower);
    let absent: Vec<&str> =
        required.copied().filter(|k| !matches!(store.get(*k), Some(v) if !v.is_null())).collect();
    if !absent.is_empty() {
        return Err(E::LowerStampMismatch(format!(
            "the lower store's provenance lacks {} (section 1: all required; refused)",
            absent.join(", ")
        )));
    }
    let spaces = &store["external_space"];
    let orders: Vec<String> = (1..=l).map(|j| j.to_string()).collect();
    let stated: Vec<&String> = spaces.as_object().map(|o| o.keys().collect()).unwrap_or_default();
    if stated.len() != orders.len() || orders.iter().any(|j| !spaces[j.as_str()].is_string()) {
        return Err(E::LowerStampMismatch(format!(
            "the lower store's provenance states external_space {spaces}; section 1 records one space per order 1..={l} (refused)"
        )));
    }
    let keys: std::collections::BTreeSet<&String> = store.keys().chain(report.keys()).collect();
    let differ: Vec<&str> = keys.into_iter().filter(|k| store.get(*k) != report.get(*k)).map(String::as_str).collect();
    if !differ.is_empty() {
        return Err(E::LowerStampMismatch(format!(
            "the lower store's provenance and its producer report's differ (or one is absent) on {} (refused)",
            differ.join(", ")
        )));
    }
    Ok(())
}

/// THE verification of a lower producer report on its own (check 10 re-reads the publication's recorded predecessor
/// report and requires "the same report verification as step 4b"): the report against its pin (check 1), its one form,
/// the direct stamp and the producer `direct_closing` (check 3, report side), its order `l` and target (check 4: the
/// PUBLICATION's target, `C_orig.target() >= c`, never the consumer's `T`), its binding kind (check 4:
/// `GateVerdictDirect`, revisions 13, 14), its direct option (check 5, report side), and its producer fields (step 4b
/// (b)). The same predicates as [`admit_lower_locked`] in the same order; the store-side halves of checks 2-8 are not
/// repeated here (check 10 compares the report's `store.sha256` with the manifest's and the original composition's
/// instead). Returns the report.
///
/// # Errors
///
/// The admission's refusal of the first failing check, by its name.
pub(crate) fn verify_report(bytes: &[u8], pin: &str, l: u32, target: u32, option: DirectOptionLabel) -> Res<Value> {
    if pin.is_empty() {
        return Err(E::LowerProducerNotPinned(
            "the lower store's producer report is taken only with its pin (refused)".into(),
        ));
    }
    if certificate::sha256_hex(bytes) != pin {
        return Err(E::LowerProducerNotThePin(format!(
            "the lower store's producer report has sha256 {}; its pin is {pin} (refused)",
            certificate::sha256_hex(bytes)
        )));
    }
    let p = report_form(bytes)?;
    if !has_direct_stamp(&p) {
        return Err(E::TaggedLowerStore(format!(
            "the lower producer report carries no direct stamp (value_form {:?}): a tagged (B*) store never feeds a direct step (refused)",
            super::VALUE_FORM
        )));
    }
    if p["provenance"]["producer"] != PRODUCER {
        return Err(E::LowerProducerNotDirectClosing(format!(
            "the lower producer report names the producer {}; a direct store is admitted only from {PRODUCER:?} (refused)",
            p["provenance"]["producer"]
        )));
    }
    if p["order"].as_u64() != Some(u64::from(l)) {
        return Err(E::LowerProducerOrder(format!(
            "the producer report is of order {}; the composition consumes a store of order {l} (refused)",
            p["order"]
        )));
    }
    if p["target"].as_u64() != Some(u64::from(target)) {
        return Err(E::LowerProducerTarget(format!(
            "the producer report is of target {}; the composition's is {target} (refused)",
            p["target"]
        )));
    }
    direct_kind(&p)?;
    let got = crate::direct::option_from_json(&p["provenance"][crate::direct::OPTION_FIELD]).ok();
    if got != Some(option) {
        return Err(E::DirectLowerOptionMismatch(format!(
            "the lower producer report is of direct option {}; the composition's is {} (refused)",
            p["provenance"][crate::direct::OPTION_FIELD],
            option.label()
        )));
    }
    if stated_fields(&p).is_none() {
        return Err(E::ProducerFieldsMissing(
            "the lower producer report states no producer_fields (refused)".into(),
        ));
    }
    Ok(p)
}

/// THE admission of a direct store (checks 0-9): `input` the lower chain (store, producer report, its pin),
/// `consumer_order` `c`, `target` `T`, `option` the step's direct option, `caller_primes` the caller's own producing
/// primes (empty for the composition). Each file is verified before it is decoded; checks 0-8 make no decision and
/// fire by their own names before any producer-field refusal.
///
/// # Errors
///
/// Every admission refusal by name; `ProducerFieldsMissing` after checks 0-8; the decision layer's.
pub fn admit_lower(
    model: &Model,
    input: &LowerInput<'_>,
    consumer_order: u32,
    target: u32,
    option: DirectOptionLabel,
    caller_primes: &[u64],
) -> Res<AdmittedLower> {
    let _serial = super::serial();
    admit_lower_locked(model, input, consumer_order, target, option, caller_primes)
}

/// [`admit_lower`] with the module's lock held by the caller (a public entry takes it once).
pub(crate) fn admit_lower_locked(
    model: &Model,
    input: &LowerInput<'_>,
    consumer_order: u32,
    target: u32,
    option: DirectOptionLabel,
    caller_primes: &[u64],
) -> Res<AdmittedLower> {
    admit_lower_locked_with(model, input, consumer_order, target, option, &|| Ok(caller_primes.to_vec()))
}

/// The admission's checks 0-9: [`admit_lower_locked`] with the caller's producing primes computed by `caller` only once
/// checks 0-8 have accepted the store, beside the lower report's fields (the direct step's own `ProducerFieldsMissing`
/// never pre-empts a structural refusal).
#[allow(clippy::too_many_lines)]
pub(crate) fn admit_lower_locked_with(
    model: &Model,
    input: &LowerInput<'_>,
    consumer_order: u32,
    target: u32,
    option: DirectOptionLabel,
    caller: &dyn Fn() -> Res<Vec<u64>>,
) -> Res<AdmittedLower> {
    // 0. before anything is read
    if consumer_order < 2 || consumer_order > target {
        return Err(E::OrderOutsideTarget(format!(
            "a lower store is consumed at order c = {consumer_order} of target T = {target}; admission needs 2 <= c <= T (nothing read; refused)"
        )));
    }
    let l = consumer_order - 1;
    // 1. the producer report against its pin
    if input.producer_pin.is_empty() {
        return Err(E::LowerProducerNotPinned(
            "the lower store's producer report is taken only with its pin (refused)".into(),
        ));
    }
    let report_bytes = read_pinned(
        input.producer,
        input.producer_pin,
        &Verified {
            missing: "LowerProducerUnreadable",
            mismatch: "LowerProducerNotThePin",
            what: "the lower store's producer report",
            stated_by: "its pin",
        },
        E::LowerProducerUnreadable,
        E::LowerProducerNotThePin,
    )?;
    let p = report_form(&report_bytes)?;
    // 2. the store against the report's digest
    let stated = p["store"]["sha256"].as_str().unwrap_or_default().to_owned();
    let store_bytes = read_pinned(
        input.store,
        &stated,
        &Verified {
            missing: "LowerStoreUnreadable",
            mismatch: "LowerStoreNotTheProducers",
            what: "the lower store",
            stated_by: "its producer report",
        },
        E::LowerStoreUnreadable,
        E::LowerStoreNotTheProducers,
    )?;
    // 3. the direct stamp, then the producer (after the integrity checks, before the target comparison)
    let doc: Value = serde_json::from_slice(&store_bytes).map_err(|e| {
        E::LowerStoreMalformed(format!("the lower store is not JSON: {e} (refused)"))
    })?;
    let store_prov = doc["header"]["provenance"].clone();
    if !has_direct_stamp(&p) || !has_direct_stamp(&store_prov) {
        return Err(E::TaggedLowerStore(format!(
            "the lower {} carries no direct stamp (value_form {:?}): a tagged (B*) store never feeds a direct step (refused)",
            if has_direct_stamp(&p) { "store's provenance" } else { "producer report" },
            super::VALUE_FORM
        )));
    }
    for (what, v) in [("producer report", &p["provenance"]), ("store", &store_prov)] {
        if v["producer"] != PRODUCER {
            return Err(E::LowerProducerNotDirectClosing(format!(
                "the lower {what} names the producer {}; a direct store is admitted only from {PRODUCER:?} (refused)",
                v["producer"]
            )));
        }
    }
    // 3b. A store whose stage scope has no stage 4 (`stages_1_2`) is never read as checked by stage 4
    for (what, v) in [("producer report", &p["provenance"]), ("store", &store_prov)] {
        let scope = crate::group_plan::StageScope::read_stamp(v).map_err(|e| E::UnknownStageScope(format!("the lower {what}: {e}")))?;
        if !scope.checks_stage4() {
            return Err(E::LowerStoreStage4Unchecked(format!(
                "the lower {what} states the stage scope {scope} (stages {:?}): its DeltaS<{l}> was not checked by stage 4, and it never feeds order {consumer_order} (refused)",
                scope.stages()
            )));
        }
    }
    // 4. order, target, binding
    if p["order"].as_u64() != Some(u64::from(l)) {
        return Err(E::LowerProducerOrder(format!(
            "the producer report is of order {}; order {consumer_order} consumes a store of order {l} (refused)",
            p["order"]
        )));
    }
    if p["target"].as_u64() != Some(u64::from(target)) {
        return Err(E::LowerProducerTarget(format!(
            "the producer report is of target {}; the consuming step's is {target} (a store of target T feeds only a step of target T; refused)",
            p["target"]
        )));
    }
    direct_kind(&p)?;
    // 5. the option
    for (what, v) in [("producer report", &p["provenance"]), ("store", &store_prov)] {
        let got = crate::direct::option_from_json(&v[crate::direct::OPTION_FIELD]).ok();
        if got != Some(option) {
            return Err(E::DirectLowerOptionMismatch(format!(
                "the lower {what} is of direct option {}; the step's is {} (options never mix; refused)",
                v[crate::direct::OPTION_FIELD],
                option.label()
            )));
        }
    }
    // 6. the store's target, the stamps
    let text = std::str::from_utf8(&store_bytes)
        .map_err(|e| E::LowerStoreMalformed(format!("the lower store is not UTF-8: {e} (refused)")))?;
    let store = OrderStore::from_native_json(model, text)
        .map_err(|e| E::LowerStoreMalformed(format!("the lower store does not decode: {e} (refused)")))?;
    if store.target() != target {
        return Err(E::LowerStoreTarget(format!(
            "the lower store is of target {}; the step's is {target} (refused)",
            store.target()
        )));
    }
    same_provenance(&store_prov, &p["provenance"], l)?;
    if store_prov["order"].as_u64() != Some(u64::from(l)) || store_prov["target"].as_u64() != Some(u64::from(target))
    {
        return Err(E::LowerStampMismatch(format!(
            "the lower store's provenance states order {} target {}; its report states order {l} target {target} (refused)",
            store_prov["order"], store_prov["target"]
        )));
    }
    // 7. names
    for e in store.entries() {
        if is_tagged_remainder(&e.name) {
            return Err(E::TaggedRemainderInDirectStore(format!(
                "the lower store holds {} (tagged bookkeeping; a direct store never does; refused)",
                e.name
            )));
        }
    }
    for e in store.entries() {
        if e.loop_order > l || table_order(&e.name).is_some_and(|j| j > l) {
            return Err(E::LowerStoreWrongOrder(format!(
                "the lower store holds {} of loop order {}; an order-{l} store holds orders <= {l} only (refused)",
                e.name, e.loop_order
            )));
        }
    }
    let shape = store_shape(l, target);
    for e in store.entries() {
        if !shape.iter().any(|s| s.name == e.name) {
            return Err(E::UnexpectedLowerEntry(format!(
                "the lower store holds {}, outside the exact shape of an order-{l} direct store of target {target} (refused)",
                e.name
            )));
        }
    }
    // 8. exact shape
    for s in &shape {
        let Some(e) = store.entry(&s.name) else {
            return Err(if s.name.starts_with('a') {
                E::MissingSource(format!(
                    "the lower store has no {} (an order-{l} direct store of target {target} holds it; refused)",
                    s.name
                ))
            } else {
                E::MissingLowerRecord(format!(
                    "the lower store has no {} (refused)",
                    s.name
                ))
            });
        };
        if e.loop_order != s.loop_order || e.role != s.role || e.bookkeeping != s.bookkeeping || e.vertex != s.vertex {
            return Err(E::LowerEntryShape(format!(
                "{}: loop order {}, role {:?}, bookkeeping {:?}, vertex {}; the shape is {}, {:?}, {:?}, {} (refused)",
                e.name, e.loop_order, e.role, e.bookkeeping, e.vertex, s.loop_order, s.role, s.bookkeeping, s.vertex
            )));
        }
        let keys: std::collections::BTreeSet<_> = e.laurent.keys().copied().collect();
        if keys != s.keys {
            return Err(E::LowerKeySet(format!(
                "{}: keys {:?}; the shape is exactly {:?} (a key missing or extra; refused)",
                e.name, keys, s.keys
            )));
        }
    }
    for j in 1..=l {
        let name = restoring_name(j);
        let strict = matches!(store.restoring_normalisation(&name), Some(Normalisation::Strict));
        let rule = store.restoring_rule(&name);
        if !strict || rule != Some(rule_text(j).as_str()) {
            return Err(E::LowerNormalisationNotStrict(format!(
                "{name}: normalisation {:?}, rule {:?}; a direct store records Strict and the rule text {:?} exactly (refused)",
                store.restoring_normalisation(&name),
                rule,
                rule_text(j)
            )));
        }
    }
    // step 4b (b): the producer fields, only now
    let caller_primes = caller()?;
    let caller_primes = caller_primes.as_slice();
    let lower_fields = stated_fields(&p).ok_or_else(|| {
        E::ProducerFieldsMissing(
            "the lower producer report states no producer_fields (the fields its numbers were made in; refused after checks 0-8)"
                .into(),
        )
    })?;
    let mut fields: Vec<u64> = caller_primes.iter().copied().chain(lower_fields.iter().copied()).collect();
    fields.sort_unstable();
    fields.dedup();
    certificate::set_producer_fields(&fields);
    let provenance = lower_provenance(
        &LowerBytes {
            store: &store_bytes,
            producer_report: &report_bytes,
            producer_pin: input.producer_pin,
        },
        consumer_order,
        target,
    )
    .map_err(|e| layer("the lower chain's provenance", e))?;
    let store_sha = certificate::sha256_hex(&store_bytes);
    let scope = super::producer_scope_admission(&store_sha);
    let mut dec = Decider::new(model, &scope);
    let (counts, records) = with_admission_records(&scope, || {
        decide_admission(model, &store, l, target, &mut dec)
    })?;
    let report = json!({
        "consumer_order": consumer_order, "lower_order": l, "target": target, "option": option.label(),
        "lower_store_sha256": store_sha, "producer_report_sha256": input.producer_pin,
        "checks_0_8": "pass", "check_8b": counts.0, "check_9": counts.1,
        "producer_fields": {"caller": caller_primes, "lower": lower_fields, "declared": fields},
        "scope": scope, "decisions": dec.ledger.report(), "records": records.len(),
        "check_10": "made by the step (section 4 step 5)",
    });
    Ok(AdmittedLower {
        store,
        model: model_identity(model),
        order: l,
        consumer: consumer_order,
        target,
        option,
        provenance,
        producer_fields: lower_fields,
        required_fields: fields,
        records,
        ledger: dec.ledger,
        prunes: dec.prunes,
        report,
    })
}

/// Keep the decision evidence in this invocation, even inside a caller admitting the same store.
/// Dropping the guard first would discard the records and make a subsequent read consume the caller's.
pub(super) fn with_admission_records<T>(
    scope: &str,
    checks: impl FnOnce() -> Res<T>,
) -> Res<(T, Vec<Certificate>)> {
    let guard = certificate::ScopeGuard::hold();
    let result = checks()?;
    let records = guard.finish(scope).map_err(|rest| {
        E::Gate(certificate::GateRefusal {
            name: rest.refusal,
            identity: rest.records.first().cloned().map(Box::new),
            detail: rest.to_string(),
        })
    })?;
    Ok((result, records))
}

fn strip(model: &Model, f: &LocalFunctional, j: u32, what: &str) -> Res<LocalFunctional> {
    crate::brst::without_loop_factor(model.fields(), f, j).map_err(|e| layer(&format!("{what}: the loop factor"), e))
}

fn minus(a: &LocalFunctional, b: &LocalFunctional, what: &str) -> Res<LocalFunctional> {
    LocalFunctional::integrate(a.density() - b.density()).map_err(|e| layer(what, e))
}

/// Check 8b on one `DeltaS<j>` (its stored value at `(0, 0)`, loop factor included): (ii) the structural scan for the
/// regularisation symbol `eps`, then (iii) `f - f.four_dimensional_limit()` decided zero per class (`Vanishes`, stage
/// `deltaS_four_dim`). Returns the number of classes decided.
pub(crate) fn check_8b(model: &Model, j: u32, stored: &LocalFunctional, dec: &mut Decider<'_>) -> Res<usize> {
    let name = restoring_name(j);
    let f = strip(model, stored, j, &name)?;
    if f.density().expression().contains_symbol(crate::tree_side::eps()) {
        return Err(E::DeltaSNotFourDimensional(format!(
            "{name} carries the regularisation symbol eps in a coefficient (Evan DeltaS = 0; refused)"
        )));
    }
    let p = f
        .density()
        .four_dimensional_limit(model.fields())
        .map_err(|e| layer(&format!("{name}: its four-dimensional limit"), e))?;
    let p = LocalFunctional::integrate(p).map_err(|e| layer(&name, e))?;
    let diff = minus(&f, &p, &name)?;
    let ask = Ask::new(Boundary::Vanishes, "deltaS_four_dim", "8b", &name, None);
    let decided = dec.decide_by_class(&ask, &diff, &format!("check 8b: {name} minus its four-dimensional limit"))?;
    let bad: Vec<&Vec<String>> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c).collect();
    if !bad.is_empty() {
        return Err(E::DeltaSNotFourDimensional(format!(
            "{name} minus its four-dimensional limit is not zero on the classes {bad:?} (a hatted object or an explicit d; refused)"
        )));
    }
    Ok(decided.len())
}

/// N1 on one stored source (check 9; step 13 after the read-back): `P a^(j)[0] = 0` on `stripped` (the entry's
/// `(0, 0)` slot AS READ, loop factor stripped), decided per class (`Vanishes`, stage `n1`). Returns the number of
/// classes decided (zero: a vacuous N1, counted by the ledger).
pub(crate) fn check_n1(model: &Model, j: u32, stripped: &LocalFunctional, dec: &mut Decider<'_>) -> Res<usize> {
    let name = source_name(j);
    let p = stripped
        .density()
        .four_dimensional_limit(model.fields())
        .map_err(|e| layer(&format!("P {name}[0]"), e))?;
    let p = LocalFunctional::integrate(p).map_err(|e| layer(&format!("P {name}[0]"), e))?;
    let ask = Ask::new(Boundary::Vanishes, "n1", "N1", &name, Some(0));
    let decided = dec.decide_by_class(&ask, &p, &format!("N1: P {name}[eps^0] as read"))?;
    let bad: Vec<&Vec<String>> = decided.iter().filter(|(_, z)| !z).map(|(c, _)| c).collect();
    if !bad.is_empty() {
        return Err(E::N1Fails(format!(
            "P a^({j})[0] of the stored {name} is not zero on the classes {bad:?} (a^({j}) is not evanescent; refused)"
        )));
    }
    Ok(decided.len())
}

/// Checks 8b and 9 (decisions under the admission's scope). Returns what each check did.
fn decide_admission(
    model: &Model,
    store: &OrderStore,
    l: u32,
    target: u32,
    dec: &mut Decider<'_>,
) -> Res<(Value, Value)> {
    let mut c8b = Vec::new();
    for j in 1..=l {
        let name = restoring_name(j);
        let stored = store
            .entry(&name)
            .and_then(|e| e.laurent.get(&(0, 0)))
            .cloned()
            .unwrap_or_default();
        let classes = check_8b(model, j, &stored, dec)?;
        c8b.push(json!({"entry": name, "classes_decided": classes}));
    }
    // 9. values: the sources recomputed, N1 on the stored entry; on a symbolic model the same recomputation and
    // N1; the N_g support and envelope checks are not run here (a documented limit)
    let mut c9 = Vec::new();
    for j in 1..=l.min(target.saturating_sub(1)) {
        let name = source_name(j);
        let upto = target - j;
        let entry = store
            .entry(&name)
            .ok_or_else(|| E::MissingSource(format!("the lower store has no {name} (refused)")))?;
        // the recomputation reaches Brst::bd_image: inside the collector, its prunes into the token's list
        let a = super::prunes::collected(&mut dec.prunes, || {
            crate::direct_sources::sources_a(model, store, j, upto)
                .map_err(|e| layer(&format!("check 9: {name} recomputed (direct_sources::sources_a)"), e))
        })?;
        let mut n1 = 0;
        for n in 0..=upto {
            let stored = entry.laurent.get(&(0, n as i32)).cloned().unwrap_or_default();
            let stored = strip(model, &stored, j, &format!("{name}[{n}]"))?;
            let fresh = recomputed_slot(&a, &name, j, n)?;
            let diff = minus(&stored, &fresh, &format!("{name}[{n}]"))?;
            let ask = Ask::new(
                Boundary::CompareStores,
                "source_of_store",
                "9 SourceNotOfStore",
                &name,
                Some(i64::from(n)),
            );
            let bad = dec.nonzero_classes(&ask, &diff, &format!("check 9: stored {name}[eps^{n}] minus recomputed"))?;
            if !bad.is_empty() {
                return Err(E::SourceNotOfStore(format!(
                    "{name} at eps^{n}: the stored value differs from a^({j}) recomputed from the store's counterterms on the classes {bad:?} (refused)"
                )));
            }
            if n == 0 {
                n1 = check_n1(model, j, &stored, dec)?;
            }
        }
        c9.push(json!({"entry": name, "slots": upto + 1, "n1_classes": n1}));
    }
    Ok((json!(c8b), json!(c9)))
}

/// Check 9's recomputed slot `a^(j)[eps^n]`: a slot the recomputation did not reach (`n` above its `upto`) is refused
/// `SourceNotOfStore` (the stored value cannot be shown to be the store's source), never read as zero.
///
/// # Errors
///
/// `SourceNotOfStore`.
pub(crate) fn recomputed_slot(
    a: &crate::direct_sources::SourceSeries,
    name: &str,
    j: u32,
    n: u32,
) -> Res<LocalFunctional> {
    a.get(n).ok_or_else(|| {
        E::SourceNotOfStore(format!(
            "{name} at eps^{n}: a^({j}) recomputed from the store's counterterms has no slot eps^{n} (computed through eps^{}; refused, never read as zero)",
            a.upto
        ))
    })
}
