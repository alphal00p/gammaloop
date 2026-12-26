//! THE decision and check of the pre-use route made by every reader that opens a run model for work: the plan writer
//! (`feynkit-group-graphs plan` and `dropped-classes` with a model) and the multiplet runner, its workers and the gate
//! (`gammaloop-renorm-forest`). The record and its check are in [`crate::model_admission`]; this module decides WHETHER
//! a reader needs it and calls that check over the reader's own bytes, port model and order.
//!
//! The decision ([`admit`]):
//! - at an order of [`crate::model_admission::SEALED_LOWER_ORDERS`] (no symbolic model needs a pre-use record there:
//!   [`on_route`] false) NOTHING is read or decided: a sealed order keeps its retrospective records and every byte; a
//!   pin or a record stated there is refused ([`STATED_NOT_REQUIRED`]);
//! - at a higher order the reader's port model decides by its builtin specification
//!   ([`crate::model_admission::port_is_symbolic`], never a supplied file), and the RUN MODEL'S OWN BYTES must agree:
//!   a space of a flavour group whose dimension is a symbol ([`block_symbolic`], `N_g`) exactly when the port has a
//!   symbolic multiplicity ([`PORT_NOT_THE_RUN_MODEL`] otherwise). A missing or relabelled port can therefore not turn
//!   a symbolic run model into a numeric run: the port is either refused by name, or disagrees with the model;
//! - on a symbolic port the reader must state the pin and the record ([`PIN_NOT_STATED`], [`RECORD_NOT_GIVEN`]), and
//!   the record is checked by [`crate::model_admission::read_and_check_pre_use`] against the very bytes the reader
//!   loads, BEFORE they are parsed for anything (the agreement of the model is read after the check);
//! - on a numeric port nothing is stated ([`STATED_NOT_REQUIRED`]: the maker makes no such record);
//! - the reader's TRUSTED COMPOSITION ([`Stated::composition_producer`]: the composition producer report's sha256, held
//!   outside the record) is stated like the pin: refused where nothing is read; on the route the record's check
//!   requires it ([`crate::model_admission::COMPOSITION_ANCHOR_OWED`] after the record's own refusals) and binds the
//!   record's composition to it; before the run's seal ([`Stated::sealed`] false, the default) the composition's report
//!   and store are read, after a verified seal (the runner's frozen identity) no file of the maker is read
//!   ([`crate::model_admission::CompositionAnchor`]).
//!
//! - under a vertex cut of loop order 0 ([`Stated::vertex_cut`]: [`crate::group_plan::vertex_cut`]) no graph of the run
//!   has a counterterm vertex, so no value depends on the composition of the counterterms the record is about: no
//!   record is needed, and one stated is refused ([`STATED_NOT_REQUIRED`]; never accepted and ignored). The run model
//!   must still agree with the port. The run model itself stays pinned by its sha256 in the plan and the run.
//!
//! What it does not do: it re-derives nothing of the record (the regeneration and the pre-launch stages are the
//! maker's); it binds no plan (the plan writer stamps the returned pin; the runner freezes it); the consuming step's
//! own check is separate.
//!
//! The plan writer's PORT on the route is loaded by the consuming step's own resolver ([`plan_port`],
//! [`crate::classes::step_model`]`(port, order, None)`), so planning, admission and closing use the same named port;
//! off the route it is loaded as before.

use std::collections::BTreeSet;
use std::path::Path;

use serde_json::Value;

use crate::group_plan::vertex_cut::VertexCut;
use crate::index_model::{Dim, GroupKind, IndexModel};
use crate::model_admission::{Admitted, CompositionAnchor, PreUseSubject, Refusal};

/// The run model's own symbolic fact disagrees with the reader's port model (a relabelled port, or a run model of
/// another port).
pub const PORT_NOT_THE_RUN_MODEL: &str = "PreUsePortNotTheRunModel";
/// The reader states no pin on the pre-use route (the plan writer's `--model-admission-sha256`; the runner's plan has
/// no [`crate::group_plan::plan3::MODEL_ADMISSION_FIELD`]: an older plan, or a plan written without the record).
pub const PIN_NOT_STATED: &str = "PreUsePinNotStated";
/// The reader is given no record on the pre-use route (the plan writer's `--model-admission`; the runner's
/// `[backend] model_admission`).
pub const RECORD_NOT_GIVEN: &str = "PreUseRecordNotGiven";
/// A pin or a record is stated where the route reads none (a sealed order, or a port without a symbolic multiplicity).
pub const STATED_NOT_REQUIRED: &str = "PreUseStatedWhereNotRequired";
/// The run model's bytes are not JSON, or its index-model block is not read by its schema reader.
pub const RUN_MODEL_UNREADABLE: &str = "PreUseRunModelUnreadable";
/// A run whose order is not stated by its configuration (the runner's pins built without a config) on a symbolic run
/// model.
pub const ORDER_NOT_STATED: &str = "PreUseOrderNotStated";
/// The plan states no port model.
pub const PORT_NOT_STATED: &str = "PreUsePortNotStated";
/// The run's configured record pin is not the plan's pin.
pub const PIN_NOT_THE_PLAN: &str = "PreUsePinNotThePlan";
/// A seeded run on the pre-use route: its seed source's provenance is not verified against the record (a scoped
/// refusal of unsupported reuse).
pub const SEEDED: &str = "PreUseSeededRunUnsupported";
/// The plan has no place for the pin (a component plan `/2`, or a plan made before the key was read).
pub const PLAN_HAS_NO_PIN: &str = "PreUsePlanHasNoPin";
/// A run input changed between its hashing into the run's identity and its reading here.
pub const INPUT_CHANGED: &str = "PreUseInputChanged";

/// The refusal names of this module (the names of [`crate::model_admission`] pass through unchanged).
pub const REFUSALS: [&str; 11] = [
    PORT_NOT_THE_RUN_MODEL,
    PIN_NOT_STATED,
    RECORD_NOT_GIVEN,
    STATED_NOT_REQUIRED,
    RUN_MODEL_UNREADABLE,
    ORDER_NOT_STATED,
    PORT_NOT_STATED,
    PIN_NOT_THE_PLAN,
    SEEDED,
    PLAN_HAS_NO_PIN,
    INPUT_CHANGED,
];

fn refuse(name: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal { name, detail: detail.into() }
}

/// Whether a reader at `order` is on the pre-use route at all: a symbolic model there needs a pre-use record
/// ([`crate::model_admission::pre_use_required`] of a symbolic model). False at the sealed orders, where nothing is read.
#[must_use]
pub fn on_route(order: u32) -> bool {
    crate::model_admission::pre_use_required(true, order)
}

/// Whether an index-model block has a space of a flavour group whose dimension is a symbol (`N_g`): the run model's
/// own symbolic fact, the counterpart of a port model's symbolic multiplicity.
#[must_use]
pub fn block_symbolic(block: &IndexModel) -> bool {
    let flavour: BTreeSet<&str> = block
        .groups
        .iter()
        .flatten()
        .filter(|g| g.kind == GroupKind::Flavour)
        .flat_map(|g| g.spaces.iter().flatten().map(|(_, s)| s.as_str()))
        .collect();
    block.index_spaces.iter().any(|s| flavour.contains(s.name.as_str()) && matches!(s.dim, Dim::Symbol(_)))
}

/// [`block_symbolic`] of a run model's bytes (no block: not symbolic), read by the block's schema reader only.
///
/// # Errors
///
/// [`RUN_MODEL_UNREADABLE`].
pub fn run_model_symbolic(model_bytes: &[u8]) -> Result<bool, Refusal> {
    let v: Value = serde_json::from_slice(model_bytes)
        .map_err(|e| refuse(RUN_MODEL_UNREADABLE, format!("the run model is not JSON: {e}")))?;
    let block = IndexModel::from_model(&v)
        .map_err(|e| refuse(RUN_MODEL_UNREADABLE, format!("the run model's index-model block: {e}")))?;
    Ok(block.as_ref().is_some_and(block_symbolic))
}

/// What a reader states of the route: the pin it holds, the record file it was given and the composition it trusts.
#[derive(Clone, Copy, Debug, Default)]
pub struct Stated<'a> {
    /// The pin (the plan writer's `--model-admission-sha256`; the runner's plan key).
    pub pin: Option<&'a str>,
    /// The record file (the plan writer's `--model-admission`; the runner's `[backend] model_admission`).
    pub record: Option<&'a Path>,
    /// The trusted composition: the sha256 of the composition's producer report, stated outside the record (the plan
    /// writer's `--composition-producer-sha256`; the runner's `[backend] model_admission.composition_producer_sha256`).
    /// Required on the route (after the record's own check); stated off the route it is refused like a pin
    /// ([`STATED_NOT_REQUIRED`]).
    pub composition_producer: Option<&'a str>,
    /// Whether the reader runs after the run's VERIFIED seal (the runner's existing freeze, compared): then no file of
    /// the maker is read ([`CompositionAnchor::Sealed`]). `false` (the default, every planning reader): the
    /// composition's files are read ([`CompositionAnchor::BeforeSeal`]).
    pub sealed: bool,
    /// The vertex cut of the plan the reader writes or runs (the plan writer's `--max-vertex-loop-order`; the runner's
    /// plan header, checked against its configuration). Not a statement of the route: it is what makes a record
    /// unnecessary (module documentation).
    pub vertex_cut: VertexCut,
}

impl Stated<'_> {
    fn any(&self) -> bool {
        self.pin.is_some() || self.record.is_some() || self.composition_producer.is_some()
    }

    fn anchor(&self) -> Option<CompositionAnchor<'_>> {
        self.composition_producer.map(|h| if self.sealed { CompositionAnchor::Sealed(h) } else { CompositionAnchor::BeforeSeal(h) })
    }
}

/// THE reader's decision and check (module documentation): `Ok(None)` off the route (a sealed order, or a numeric
/// port whose run model agrees, nothing stated) and under a vertex cut (the run model agrees, nothing stated);
/// `Ok(Some(admitted))` on it, the record checked against `model_bytes`, `port_model`, `order` and the rank table's
/// bytes when the reader holds them (`admitted.pin` the stated pin).
///
/// # Errors
///
/// This module's refusals; [`crate::model_admission::read_and_check_pre_use`]'s, and
/// [`crate::model_admission::port_is_symbolic`]'s for an unknown port model.
pub fn admit(
    order: u32,
    port_model: &str,
    model_bytes: &[u8],
    rank_table_bytes: Option<&[u8]>,
    stated: Stated<'_>,
) -> Result<Option<Admitted>, Refusal> {
    admit_with(order, port_model, model_bytes, rank_table_bytes, stated, crate::model_admission::read_and_check_pre_use)
}

/// [`admit`] with the record's check `check` (the production check, or a test double of this module's tests).
fn admit_with(
    order: u32,
    port_model: &str,
    model_bytes: &[u8],
    rank_table_bytes: Option<&[u8]>,
    stated: Stated<'_>,
    check: impl FnOnce(&Path, &str, &PreUseSubject<'_>, Option<CompositionAnchor<'_>>) -> Result<Admitted, Refusal>,
) -> Result<Option<Admitted>, Refusal> {
    if !on_route(order) {
        // a sealed order: nothing read, nothing decided
        if stated.any() {
            return Err(refuse(
                STATED_NOT_REQUIRED,
                format!("a pre-use pin or record is stated at order {order}: the route reads none at a sealed order"),
            ));
        }
        return Ok(None);
    }
    let port_symbolic = crate::model_admission::port_is_symbolic(port_model)?;
    if !port_symbolic {
        model_agrees(port_model, false, model_bytes)?;
        if stated.any() {
            return Err(refuse(
                STATED_NOT_REQUIRED,
                format!(
                    "a pre-use pin or record is stated for the port model {port_model:?}, which has no symbolic \
                     multiplicity: the route reads none"
                ),
            ));
        }
        return Ok(None);
    }
    if stated.vertex_cut == VertexCut::LoopOrderZero {
        // No graph of the run has a counterterm vertex
        model_agrees(port_model, true, model_bytes)?;
        if stated.any() {
            return Err(refuse(
                STATED_NOT_REQUIRED,
                "a pre-use pin or record is stated for a run whose vertices have loop order 0: no counterterm is used and \
                 the route reads none"
                    .to_owned(),
            ));
        }
        return Ok(None);
    }
    let Some(pin) = stated.pin else {
        return Err(refuse(
            PIN_NOT_STATED,
            format!("a new run of the symbolic port model {port_model:?} at order {order} states no pre-use pin"),
        ));
    };
    let Some(record) = stated.record else {
        return Err(refuse(
            RECORD_NOT_GIVEN,
            format!("a new run of the symbolic port model {port_model:?} at order {order} is given no pre-use record"),
        ));
    };
    // the record against the very bytes the reader loads, before any parse of them
    let subject = PreUseSubject { model_bytes, port_model, order, rank_table_bytes };
    let admitted = check(record, pin, &subject, stated.anchor())?;
    if admitted.pin != pin {
        return Err(refuse(
            crate::model_admission::RECORD_NOT_THE_PIN,
            format!("the check admitted the pin {}, the reader states {pin}", admitted.pin),
        ));
    }
    model_agrees(port_model, true, model_bytes)?;
    Ok(Some(admitted))
}

/// THE port model of a plan-writing reader (`plan` /3, `dropped-classes` with a model) at `order`.
/// - On the route ([`on_route`]): the consuming step's own resolver, [`crate::classes::step_model`]`(name, order,
///   None)`, as `feynkit-mu-ladder`'s order step, direct step and composition load their `--port-model`: a symbolic
///   port sampled at the order's step minimum with margin 0, a numeric port built as it is (the very model
///   [`crate::spec::Model::builtin`] builds, so a numeric plan keeps its bytes).
/// - Off the route (a sealed order): [`crate::spec::Model::builtin`] exactly as before (a symbolic port refused there
///   by its multiplicity, as before; the sealed plans keep their planning port and bytes).
///
/// The port is the one the reader NAMES (`--port-model`), never derived from the model file; its symbolic fact is
/// cross-checked against the run model's bytes by [`admit`], which the reader runs first. No fallback: a port that
/// does not load is refused by name, never replaced by another (the one-family model in particular).
///
/// # Errors
///
/// The resolver's refusal of `name` (unknown model, the enumeration's error, a symbolic port off the route).
pub fn plan_port(name: &str, order: u32) -> Result<crate::spec::Model, String> {
    if on_route(order) {
        return crate::classes::step_model(name, order, None)
            .map(|(model, _)| model)
            .map_err(|e| {
                format!("--port-model {name:?} at order {order} (the step's resolver classes::step_model): {e}")
            });
    }
    crate::spec::Model::builtin(name).map_err(|e| format!("--port-model {name:?}: {e}"))
}

/// The run model's own symbolic fact must be the port's.
fn model_agrees(port_model: &str, port_symbolic: bool, model_bytes: &[u8]) -> Result<(), Refusal> {
    let model_symbolic = run_model_symbolic(model_bytes)?;
    if model_symbolic == port_symbolic {
        return Ok(());
    }
    Err(refuse(
        PORT_NOT_THE_RUN_MODEL,
        format!(
            "the port model {port_model:?} {} a symbolic multiplicity; the run model {} a flavour space of symbolic \
             dimension",
            if port_symbolic { "has" } else { "has no" },
            if model_symbolic { "has" } else { "has no" }
        ),
    ))
}

#[cfg(test)]
mod tests;
