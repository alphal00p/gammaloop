//! `direct-composition`'s library side. It builds the insertion store of the consuming order `c` from the admitted
//! lower store, in its OWN certificate scope:
//! - [`super::admit_lower`]'s behaviour, the producer fields of step 4b with no primes of its own;
//! - the ONE composition ([`super::composition`]);
//! - the gate as step 15 runs it (the admission's records with this scope's, `Prune` set apart).
//!
//! It writes NO file: the CLI writes the store and `certificates.jsonl` first and seals its report last.

use serde_json::{Value, json};

use super::admission::admit_lower_locked;
use super::compose::composition_locked;
use super::step::Refused;
use super::{DirectClosingError as E, PRODUCER, VALUE_FORM, gate, serial};
use crate::certificate::{self, Certificate};
use crate::direct::DirectOptionLabel;
use crate::mu_ladder::order_l::LowerInput;
use crate::spec::Model;
use crate::store::OrderStore;

/// The inputs of a composition.
pub struct CompositionInputs<'a> {
    /// The run model of the lower store (the model the composition is built on).
    pub model: &'a Model,
    /// The lower store, its producer's report and that report's pin.
    pub lower: LowerInput<'a>,
    /// The consuming order `c` (the insertion store is order `c`'s).
    pub order: u32,
    /// The target.
    pub target: u32,
    /// The direct option.
    pub option: DirectOptionLabel,
}

/// What a composition returns: the unsealed report, the insertion store and the certificate records of its scope.
pub struct CompositionOutput {
    /// The report (the CLI fills `store.sha256`, `certificates.sha256` and seals it last).
    pub report: Value,
    /// The insertion store of order `c`.
    pub store: OrderStore,
    /// The records of this composition's scope with the admission's (`certificates.jsonl`).
    pub certificates: Vec<Certificate>,
}

/// The scope string of a composition.
#[must_use]
pub fn producer_scope_composition(c: u32, t: u32) -> String {
    format!("direct_closing/composition/order{c}/target{t}")
}

fn at(refusal: E, evidence: &Value) -> Refused {
    Refused {
        refusal,
        evidence: evidence.clone(),
    }
}

/// The insertion store of order `inp.order` with its gate:
/// - `OrderOutsideTarget` (`c` not in `2..=T`) before anything is read;
/// - `DirectAdmissionBeyondOrderThree` at `c > REVIEWED_COMPOSITION_ORDER` (3), before any admission;
/// - the lower store admitted ([`super::admit_lower`]'s checks, consumer `c`), then bound to the model and order;
/// - the composition;
/// - the gate as step 15 runs it.
///
/// # Errors
///
/// Every refusal by name, with the evidence gathered up to it ([`Refused`]).
pub fn composition_step(inp: &CompositionInputs<'_>) -> Result<CompositionOutput, Refused> {
    let _lock = serial();
    let _scope = certificate::ScopeGuard::hold();
    let (c, t) = (inp.order, inp.target);
    let mut ev = json!({"order": c, "target": t, "direct": {"value_form": VALUE_FORM,
        crate::direct::OPTION_FIELD: inp.option.label()}, "scope": producer_scope_composition(c, t)});
    if !(2..=t).contains(&c) {
        return Err(at(
            E::OrderOutsideTarget(format!(
                "the composition for order {c} at target {t}: c is in 2..={t} (nothing read; refused)"
            )),
            &ev,
        ));
    }
    // c > REVIEWED_COMPOSITION_ORDER FIRST, before any admission
    super::compose::beyond_reviewed_order(c, "the composition").map_err(|e| at(e, &ev))?;
    // the lower store, its admission records in their own scope (the composition's own primes are empty: it declares
    // the lower producer's fields, step 4b)
    let admitted =
        admit_lower_locked(inp.model, &inp.lower, c, t, inp.option, &[]).map_err(|e| at(e, &ev))?;
    ev["lower"] = admitted.report().clone();
    admitted.bound_to(inp.model, c, "the composition").map_err(|e| at(e, &ev))?;
    admitted.install_fields();
    let composed = composition_locked(inp.model, &admitted, c).map_err(|e| at(e, &ev))?;
    // the gate, as step 15: the admission's records with this scope's; the certified prunes by value (the admission's
    // and the composition's ONE list), never in the sink
    let rest = gate::drain().map_err(|e| at(e, &ev))?;
    let mut prunes = admitted.prunes().clone();
    prunes.extend(composed.prunes()).map_err(|e| at(e, &ev))?;
    let store = composed.into_store();
    let mut records: Vec<Certificate> = admitted.records().to_vec();
    records.extend(rest);
    let ledger = admitted.ledger();
    let replay = |r: &Certificate| ledger.operand(&r.identity).cloned();
    let released = gate::release(ledger.obligations(), ledger.kept(), &records, admitted.required_fields(), &replay)
        .map_err(|e| at(e, &ev))?;
    let report = |r: &certificate::GateReport| {
        json!({"obligations": r.obligations, "kept": r.kept, "holds": r.holds, "fails": r.fails})
    };
    ev["gate"] = json!({
        "invariants": report(&released.invariants),
        "classifications": report(&released.classifications),
        "records": records.len(), "prunes": prunes.report(), "prune_records": prunes.records(),
    });
    records.extend(prunes.entries().iter().flat_map(|p| p.prune().records.iter().cloned()));
    let lower_prov = admitted.provenance();
    ev["store"] = json!({"entries": store.entries().iter().map(|e| e.name.clone()).collect::<Vec<_>>(), "sha256": null});
    ev["certificates"] = json!({"records": records.len(), "sha256": null});
    ev["provenance"] = json!({
        "producer": PRODUCER,
        "kind": "direct composition (the insertion store of the consuming order)",
        "order": c, "target": t, "value_form": VALUE_FORM, crate::direct::OPTION_FIELD: inp.option.label(),
        // as far as its input allows: the lower store's own producer was final
        "inputs_allow_final": lower_prov["final"] == Value::Bool(true),
        "lower_store_sha256": lower_prov["lower_store_sha256"],
        "producer_report_sha256": lower_prov["producer_report_sha256"],
        "producer_report_pin": lower_prov["producer_report_pin"],
    });
    // The composition samples no prime (no PrimeSequence, reconstruction or fit here or in compose.rs), so its
    // producers' offsets ARE its lower producer's: read from the pinned lower report's provenance
    // (`order_l::lower_provenance`'s `producer_provenance`), stated for the writer (`order_l::producer_offsets`: its
    // own offset and the explicit list, since the lower is kept under `lower`)
    let (sampling, offsets) =
        super::admission::producer_offsets_of(&lower_prov["producer_provenance"], u64::from(admitted.order()))
            .map_err(|e| at(e, &ev))?;
    ev["provenance"]["sampling"] = sampling;
    ev["provenance"]["producer_offsets"] = json!(offsets);
    ev["pass"] = json!(true);
    Ok(CompositionOutput {
        report: ev,
        store,
        certificates: records,
    })
}
