//! `groups-gate`: THE END GATE of a multiplet groups run.
//!
//! ```text
//! gammaloop-renorm-forest groups-gate --run RUN --out VERDICT.json --engine-commit C --tool-commit C
//!     --frozen FILE --dot-only-list FILE
//!     --expect-generated N --expect-empty N --expect-graphs N --expect-chunks N --attempt ID
//! ```
//!
//! Read only. It reads the run's files AS THE DRIVER READS THEM and compares their CONTENT with the receipts, the
//! barrier's record, the frozen DOT-only outputs, the sealed identifiers and the sealed profile's totals; it fails
//! on nothing (a run without classes, records or barrier is refused by name, never passed).
//!
//! THE ORDER OF WORK (the command-line contract): `--out` is read first and the previous verdict REMOVED before
//! anything else is read (an attempt whose gate cannot start leaves no pass); then every other argument (all
//! required; a missing or unknown one: exit 1); then the run. Every diagnostic goes to stderr through a write whose
//! failure is ignored; the verdict is written LAST (a temporary file renamed into place); after the rename the gate
//! only returns. Exit 0: pass; 2: refused (the verdict names every refusal); 1: the gate could not run (no verdict).
//!
//! THE VERDICT (`gamma5-groups-gate-verdict/2`): verdict, attempt, run_id, auditor_commit, engine_commit,
//! tool_commit, plan_sha256, frozen_sha256, barrier_sha256 (of the bytes of the barrier record verified),
//! outputs_digest (`groups_status::outputs_digest`: the lines `"<class> <sha256 of its class_record.json>\n"` over
//! the expected classes with graphs in the plan's order, `-` for a missing record), expected, counted, refusals
//! (`{name, class, unit, detail}`; every refusal counted in `refusals_by_name`, details capped at 2,000), utc.
//! `groups-status --gate-verdict FILE --attempt ID` says `finished` only for a passed verdict that binds.
//!
//! THE DIRECT VERDICT (`gamma5-groups-gate-verdict/3`): written EXACTLY when the run's configured settings are verified
//! against the `--frozen` seal and declare the direct method by the engine's own settings type
//! ([`crate::direct_scheme::direct_scheme_of`]), on a pass and on a refusal; every other run gets the `/2` above,
//! unchanged. A `/3` holds the `/2` fields and `scheme`, `direct_option`, `not_computed` (the typed C12 entry),
//! `limits` ([`feynkit_renorm::direct_verdict::DIRECT_LIMITS`]), `direct_records` and `direct_run_evidence` (the two
//! attestations). Its one admission is [`feynkit_renorm::direct_verdict::DirectVerdict::admit`]. On a `/3` the
//! per-class checks below also take the direct readers' findings by their names ([`crate::direct_readers`]: the
//! completion check, the flagged-group rule, the strict journal, one admission per document, the typed C12, the
//! certificate, the pairing, the admission of the chunk sums and the class record with the join of the gate's own
//! admitted chunks), in place of the witness checks, the format check and the base admission of a contracted line
//! ([`check_class_with`]); `not_computed[0].documents` counts the documents whose typed C12 entry was verified. A
//! would-be direct pass carries both attestations, `direct_records` and `direct_run_evidence`, filled from what the
//! gate read ([`crate::direct_fill`]); a section that cannot be filled refuses it (`DirectEvidenceUnfilled`).
//!
//! WHAT IS CHECKED (each refusal name of [`GATE_REFUSALS`] says what it is):
//! - THE SEALED IDENTITY: `RUN/frozen.json` byte-equal to `--frozen` (`FrozenNotSealed`); the identifiers
//!   recomputed from the files at the paths of `RUN/config.toml` by the runner's own function
//!   (`multiplet::multiplet_identity`; the runner's sha256 = that of the configured worker executable) equal to
//!   the sealed ones, key by key (`FrozenFileChanged`); the commits given on the command line (`ForeignBuild`).
//! - THE DOT-ONLY OUTPUTS: the run's directory is exactly the sealed `sha256  path` list (`DotOnlyInventory`).
//! - THE RECONSTRUCTION MONITOR ([`crate::recon_monitor`]): the verdict's member `reconstruction_monitor` reports, from
//!   those outputs, every graph projection that used more than two primes (flag `ReconstructionBeyondTwoPrimes`), the
//!   basis calls whose primes the outputs do not show (flag `BasisPrimesNotRecorded`) and the largest reconstructed
//!   numerators and denominators (graph coordinates and basis entries separately); a flag does not refuse; outputs it
//!   cannot read refuse (`ReconstructionMonitor`).
//! - THE SELECTION: the config's `groups` an array of distinct strings naming classes of the plan
//!   (`SelectionInvalid`), whole classes only (`PartialSelection`); the four totals of the sealed profile against
//!   the plan over the selection and against what was counted on disk (`ExpectedTotals`); every plan group's
//!   ghost number a non-negative integer (`PlanGhostNumber`; exact integers).
//! - THE CURRENT RESULTS: the DRIVER'S OWN read-only scan (`groups_status::driver_scan`): `RUN/build.json`
//!   present (`BuildRecordMissing`), its build that of the configured worker executable and of this config
//!   (`WorkerExecutableChanged`); the scan complete (`PhaseIncomplete`: a missing or stale result, a heavy-lane
//!   mark without its delivered unit, a pending diagnosis), no corrupt result (`ResultCorrupt`), no current
//!   quarantine mark (`UnitQuarantined`, even beside an old good result), no unit delivered twice with other
//!   content (`SecondDelivery`). Each unit's outcome is the one the scan gathered, read in full from its verified
//!   file.
//! - THE BARRIER: its record reads and is of this plan (`BarrierNotPassed`), its `state_hash` and `input_shas` are
//!   the scan's now (`BarrierStateChanged`), its two named checks present and true (`BarrierCheckMissing`,
//!   `BarrierCheckFalse`), its recorded files the current ones (`BarrierOutputsChanged`, the driver's
//!   `barrier_files_changed`); one summary row per expected class and none else (`SummaryRows`); no class
//!   directory outside the expected classes with graphs (`UnexpectedClassRecord`).
//! - PER CLASS WITH GRAPHS: the listing `dots/<class>/graphs.json` distinct strings (`ListingInvalid`), of the plan's
//!   count (`GeneratedNotThePlan`), and EQUAL AS A SEQUENCE to the graphs of the frozen `networks.jsonl`
//!   (`ListingNotTheNetworks`; every network line valid and of its class: `NetworkLineInvalid`); every chunk of the
//!   plan's rule has a current `Values` outcome (`ChunkNotComputed`) whose five named checks are present and true
//!   (`UnitCheckMissing`, `UnitCheckFalse`), whose receipt is complete (`ReceiptIncomplete`) and is the planned slice
//!   of the listing (group, chunk, chunks, first, end, graphs, graph_ids_sha256, work directory: `ChunkNotItsSlice`),
//!   and whose files have the receipt's sha256 NOW (`RecordsChanged`, `ContractedChanged`, `ChunkSumChanged`); the
//!   chunk's raw records and contracted lines are exactly its slice, each graph once, in any order
//!   (`ChunkNotItsSlice`); every raw record ok (`RawRecordNotOk`), raw (`RawRecordState`), of the sealed engine
//!   (`ForeignBuild`), with no engine check flag raised and the four flags present (`RawRecordFlagged`), its witness
//!   C12 computed (`WitnessNotComputed`) and, by its schema, case (i) `pass` on a ghost-0 class and `not_applicable` on
//!   a ghost-1 class (`WitnessCaseI`; `not_applicable` on ghost 0: `NotApplicableOnGhostZero`), case (ii) `pass` or
//!   `vacuous` (`WitnessCaseII`), `failures` an empty list (`WitnessFailures`), `clean` (`WitnessUnclean`) and
//!   consistent: `clean` = both support lists empty, `vacuous` = no ordinary child examined = case (ii) `vacuous`
//!   (`WitnessInconsistent`); every contracted line through THE admission and the strict reader
//!   (`ContractedNotAdmitted`), contracted (`ContractedState`), of the sealed build (`ForeignBuild`); the class's raw
//!   records and contracted lines exactly the listing (`RawRecordCount`, `RawRecordDuplicate`, `ContractedCount`); PER
//!   GRAPH the decorations (labels, network sha256) of the frozen networks, the contracted line and the class record
//!   equal in number (`DecorationCount`) and as a multiset (`DecorationIdentity`); the class record present and strict
//!   (`ClassRecordMissing`), its header the sealed identifiers' (`ClassRecordHeader`, `ForeignBuild`), its graphs
//!   exactly the listing, each once (`ClassRecordGraphs`), its witness summary present, clean and of the raw records'
//!   counts (`ClassWitnessSummary`, `WitnessUnclean`); the summary row and the status entry `done` with that record's
//!   sha256 and the counts the gate counted (`SummaryDisagrees`, `StatusDisagrees`). Every contracted line and the
//!   class record are read in the form of the run's LOADED model (schema `/1` without a flavour group, `/2` and a word
//!   on every value with one); a class whose flavour reading the model refuses: `ClassWords`.
//! - PROVED EMPTY: the summary and the status say `proved_empty`; a plan class `refused`: `ClassRefused`.
//! - THE VERTEX CUT (`feynkit_renorm::group_plan::vertex_cut`; only a plan that states `max_vertex_loop_order`): it is
//!   0 (`UnknownVertexCut`) and the config's (`VertexCutNotTheRuns`); PER GRAPH of the frozen networks, every vertex
//!   rule has loop order 0 in the run model, none is a counterterm, and the graph has as many integration loops as the
//!   order (`VertexAboveCut`, the first graph named); a graph whose vertices cannot be read, or another number of
//!   graphs than the plan's, is no pass (`VertexCutUnchecked`). The verdict states the cut and the graphs checked. The
//!   configured environment of the workers names no variable that campaign A's kit does not know (`WorkerEnvironment`).
//! - THE RUN: a run directory of a multiplet plan (`NoRun`, `NotMultiplet`), at least one class with graphs and one
//!   record (`NothingToGate`, `NoRecords`), the summary's and the status's totals the counted ones
//!   (`SummaryDisagrees`, `StatusDisagrees`), the status file equal in every class state to the status computed
//!   now, which says `finished` (`StatusDisagrees`, `StatusNotFinished`).
//!
//! NOT CHECKED (the report says why): the values themselves (no class sum or contraction is recomputed), the graph
//! files under `RUN/dots` (not hashed by the run; their ids and order are pinned through the frozen networks), the
//! runner's commit beyond the sha256 of its file.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::{Path, PathBuf};

use eyre::{Result, eyre};
use feynkit_renorm::direct_admission::{C12NotComputed, DirectStamp};
use feynkit_renorm::direct_verdict::{C12_CHECK, DIRECT_LIMITS, DIRECT_SCHEME, DIRECT_VERDICT_FORMAT};
use feynkit_renorm::group_graphs::Role;
use feynkit_renorm::group_plan::chunk_bounds;
use feynkit_renorm::group_plan::vertex_cut::{UNKNOWN_VERTEX_CUT, VERTEX_ABOVE_CUT, VERTEX_CUT_OVERLAP, Vertex, VertexCut};
use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::flavour::value_form;
use feynkit_renorm::networks::formats::{ClassRecord, ContractedLine, ValueForm};
use feynkit_renorm::record_admission::admit_record;
use gammaloop_renorm::backend::UnitOutcome;
use gammaloop_renorm::config::{Layout, RunConfig, WorkerSection};
use gammaloop_renorm::driver::{BarrierRecord, barrier_files_changed, barrier_record_from_bytes};
use gammaloop_renorm::fsutil::{sha256_file, sha256_hex, utc_stamp, write_atomic};
use gammaloop_renorm::packed::source::ExternalSpace;
use serde::Deserialize;
use serde_json::{Value, json};

use crate::direct_readers::{
    DIRECT_CLASS_NOT_ADMITTED, DIRECT_READER_NAMES, DirectChunkFacts, DirectClassRecordFacts, read_chunk_documents,
    read_class_record_document,
};
use crate::direct_fill::{DirectTally, FillSources, direct_fill, eligibility_model};
use crate::direct_scheme::{DirectDeclared, direct_publication_manifest_of_file, direct_scheme_of_file};
use crate::groups::{PHASE, WORKER_ENVIRONMENT, frozen_path, refuse_other_worker_env, unit_id};
use crate::groups_status::{
    BarrierState, DriverScan, ShaCache, StatusInputs, VERDICT_FORMAT, driver_scan, outputs_digest_of, status_document,
};
use crate::multiplet::{EXTERNAL_SPACE_NOT_THE_CLASS, space_of_class};

/// The format of the gate's verdict.
pub const GATE_SCHEMA: &str = VERDICT_FORMAT;

/// The five named checks of a multiplet unit (`multiplet.rs`, the worker's `checks`).
pub const UNIT_CHECKS: [&str; 5] = [
    "every_graph_of_the_chunk_ok",
    "no_unclean_record",
    "dot_only_outputs_equal_the_frozen",
    "contracted_records_are_the_chunk",
    "rows_from_contracted_records",
];

/// The two named checks of the multiplet barrier (`multiplet.rs`, the barrier's `checks`).
pub const BARRIER_CHECKS: [&str; 2] =
    ["every_summable_class_has_its_class_record", "class_records_from_contracted_records_only"];

/// The engine's check flags a raw record carries (`checks`); every one present and `false`.
pub const RAW_FLAGS: [&str; 4] = ["auxiliary_mass", "float", "logarithm", "master_constant"];

/// The closed list of the gate's refusal names (`BarrierNotPassed` is [`BARRIER_NOT_PASSED`]).
pub const GATE_REFUSALS: [&str; 75] = [
    "NoRun",
    "NotMultiplet",
    "PartialSelection",
    "NothingToGate",
    "NoRecords",
    "ClassRefused",
    "ChunkNotComputed",
    "GeneratedNotThePlan",
    "RawRecordCount",
    "RawRecordDuplicate",
    "RawRecordNotOk",
    "RawRecordState",
    "WitnessNotComputed",
    "WitnessUnclean",
    "NotApplicableOnGhostZero",
    "ContractedCount",
    "ContractedState",
    "DecorationCount",
    "ClassRecordMissing",
    "ClassRecordGraphs",
    "ForeignBuild",
    "SummaryDisagrees",
    "StatusDisagrees",
    "StatusNotFinished",
    // (a) the unit's content
    "ReceiptIncomplete",
    "RecordsChanged",
    "ContractedChanged",
    "ChunkSumChanged",
    "ChunkNotItsSlice",
    "ContractedNotAdmitted",
    // (b) the witness
    "WitnessCaseI",
    "WitnessCaseII",
    "WitnessFailures",
    "WitnessInconsistent",
    "RawRecordFlagged",
    "ClassWitnessSummary",
    // (c) the named checks
    "UnitCheckMissing",
    "UnitCheckFalse",
    "BarrierCheckMissing",
    "BarrierCheckFalse",
    // (d) the barrier's outputs
    "BarrierOutputsChanged",
    "SummaryRows",
    "UnexpectedClassRecord",
    // (e) the graph set
    "DotOnlyInventory",
    "ListingInvalid",
    "ListingNotTheNetworks",
    "NetworkLineInvalid",
    "DecorationIdentity",
    "ClassRecordHeader",
    // (f) the current results
    "BuildRecordMissing",
    "WorkerExecutableChanged",
    "PhaseIncomplete",
    "UnitQuarantined",
    "ResultCorrupt",
    "SecondDelivery",
    "BarrierStateChanged",
    // (g) the selection and the sealed identity
    "ExpectedTotals",
    "FrozenNotSealed",
    "FrozenFileChanged",
    "SelectionInvalid",
    // (h) the form of the run's loaded model
    "ClassWords",
    // (i) the reconstruction monitor: it could not read the DOT-only outputs
    "ReconstructionMonitor",
    // (i) a record of a format other than the base's tagged one
    "UnknownRecordFormat",
    // (i) the step 4c, the direct verdict /3: a would-be direct pass whose evidence cannot be filled
    "DirectEvidenceUnfilled",
    // (j) exact integers (targeted port, guard 3): a plan group's ghost number
    "PlanGhostNumber",
    // (k) the plan's stage scope (`group_plan::StageScope`) and the stage of each of its rows
    "UnknownStageScope",
    "UnlistedStageInScope",
    "StageOutOfScope",
    // (l) the plan's vertex cut and each graph against it
    UNKNOWN_VERTEX_CUT,
    "VertexCutNotTheRuns",
    VERTEX_ABOVE_CUT,
    VERTEX_CUT_OVERLAP,
    "VertexCutUnchecked",
    // under a cut, the external space of a direct run's records, contracted lines and class records against the ghost
    // number of their class in the plan
    EXTERNAL_SPACE_NOT_THE_CLASS,
    // under a cut, the workers' configured environment (`groups::refuse_other_worker_env`)
    WORKER_ENVIRONMENT,
];

/// The vertex cut of the plan (absent: none), which must be the one the run's config states; an unreadable or
/// another one is refused by name and the plan's reading kept, so the graphs are checked against the plan's cut.
fn plan_vertex_cut(plan: &Value, backend: &toml::Table, refusals: &mut Vec<Refusal>) -> VertexCut {
    let cut = VertexCut::read_stamp(plan).unwrap_or_else(|e| {
        refusals.push(Refusal::new(UNKNOWN_VERTEX_CUT, None, e));
        VertexCut::Uncut
    });
    let config = match VertexCut::read_table(backend) {
        Ok(c) => c,
        Err(e) => {
            refusals.push(Refusal::new(UNKNOWN_VERTEX_CUT, None, format!("[backend]: {e}")));
            return cut;
        }
    };
    if config != cut {
        refusals.push(Refusal::new(
            "VertexCutNotTheRuns",
            None,
            format!("the plan states {}, the config {}", cut.describe(), config.describe()),
        ));
    }
    cut
}

/// The configured environment of the workers of a run under a vertex cut ([`refuse_other_worker_env`]): it is a key of the
/// site and can be edited after the plan.
fn check_worker_environment(cut: VertexCut, workers: &WorkerSection) -> Option<Refusal> {
    let refused = refuse_other_worker_env(workers).err().filter(|_| cut.is_cut())?;
    Some(Refusal::new(WORKER_ENVIRONMENT, None, format!("{refused:#}")))
}

/// The raw records, the contracted lines and the class record of the class `id`, as the direct reader read them, against
/// the space `of_class` that its ghost number gives it ([`space_of_class`]): one refusal for each kind of document.
fn check_external_space(
    of_class: ExternalSpace,
    id: &str,
    chunks: &[Option<DirectChunkFacts>],
    record: Option<&DirectClassRecordFacts>,
) -> Vec<Refusal> {
    let of_chunks = |spaces: fn(&DirectChunkFacts) -> &BTreeSet<String>| -> BTreeSet<&str> {
        chunks.iter().flatten().flat_map(spaces).map(String::as_str).collect()
    };
    let of_record = record.and_then(|r| r.external_space.as_deref()).into_iter().collect();
    [
        ("raw records", of_chunks(|f| &f.external_spaces)),
        ("contracted lines", of_chunks(|f| &f.line_spaces)),
        ("class record", of_record),
    ]
    .into_iter()
    .filter(|(_, stated)| stated.iter().any(|s| *s != of_class.name()))
    .map(|(what, stated)| {
        let why = format!("stated by its {what}: {stated:?}, the class by its ghost number {}", of_class.name());
        Refusal::new(EXTERNAL_SPACE_NOT_THE_CLASS, Some(id), why)
    })
    .collect()
}

/// Every graph of the class `id` against the vertex cut `cut` at the order `order`: the graphs, their loops and their
/// vertex rules are the frozen networks' (`networks`, whose graph list and decorations the gate compares with the
/// listing and the records), the rules' loop orders, roles and operators the run model's, `ghost` the class's ghost
/// number. Returns the number of graphs that pass; the FIRST graph that does not is refused ([`VertexCut::outside`],
/// with the number of such graphs), and so is a class whose passing and refused graphs are not the plan's `total`
/// (`VertexCutUnchecked`).
fn check_vertex_cut(
    cut: VertexCut,
    order: u32,
    id: &str,
    ghost: u64,
    total: Option<usize>,
    networks: Option<&NetworkFacts>,
    model: &std::result::Result<std::sync::Arc<feynkit_model::Model>, String>,
) -> (usize, Vec<Refusal>) {
    let unchecked = |why: String| Refusal::new("VertexCutUnchecked", Some(id), why);
    let model = match model {
        Ok(m) => m,
        Err(e) => return (0, vec![unchecked(format!("the run model's loop orders: {e}"))]),
    };
    let Some(networks) = networks else {
        return (0, vec![unchecked("the frozen networks of the class cannot be read".to_owned())]);
    };
    let (mut passed, mut above, mut unread) = (0usize, Vec::new(), Vec::new());
    for (graph, stated) in &networks.occurrences {
        let one = match (stated.len(), stated.first()) {
            (1, Some(Ok(one))) => one,
            (1, Some(Err(e))) => {
                unread.push(format!("{graph}: {e}"));
                continue;
            }
            _ => {
                unread.push(format!("{graph}: its lines state {} different vertex lists", stated.len()));
                continue;
            }
        };
        let (loops, rules) = one;
        let vertices: std::result::Result<Vec<Vertex>, String> = rules
            .iter()
            .map(|r| {
                let v = model.vertex_rule(r).map_err(|e| format!("rule {r}: {e}"))?;
                let operator = v.operator.map(|o| model.operator_by_id(o)).transpose().map_err(|e| format!("rule {r}: {e}"))?;
                let operator = operator.map_or("", |o| o.name.as_str());
                Ok(Vertex { rule: r, loop_order: u64::from(v.loop_order), role: Role::of(v.role), operator })
            })
            .collect();
        match vertices {
            Err(e) => unread.push(format!("{graph}: {e}")),
            Ok(v) if v.is_empty() => unread.push(format!("{graph}: no vertex")),
            Ok(v) => match cut.check_graph(graph, order as usize, *loops as usize, ghost as i64, v) {
                Ok(()) => passed += 1,
                Err(e) => above.push(e),
            },
        }
    }
    let mut refusals = Vec::new();
    let found = passed + above.len();
    if let Some(first) = above.first() {
        refusals.push(Refusal::new(cut.outside(), Some(id), format!("{first}; {} such graph(s) in the class", above.len())));
    }
    if let Some(first) = unread.first() {
        refusals.push(unchecked(format!("{first}; {} such graph(s) in the class", unread.len())));
    } else if Some(found) != total {
        refusals.push(unchecked(format!("{found} graphs in the frozen networks, the plan counts {total:?}")));
    }
    (passed, refusals)
}

/// THE stage filter a plan `/3` states (absent: `full`); an unreadable one is refused
/// (`UnknownStageScope`) and read as `full`.
fn plan_stage_scope(plan: &Value, refusals: &mut Vec<Refusal>) -> feynkit_renorm::group_plan::StageScope {
    feynkit_renorm::group_plan::StageScope::read_stamp(plan).unwrap_or_else(|e| {
        refusals.push(Refusal::new("UnknownStageScope", None, e));
        feynkit_renorm::group_plan::StageScope::Full
    })
}

/// Whether the gate checks the plan row `id` of stage `stage` under `scope`: `Ok(true)` in it, `Ok(false)` outside it,
/// refused `StageOutOfScope` when such a row is selected; a row the scope cannot place is refused by name, an unknown
/// stage `UnknownStageScope`, a row without a stage `UnlistedStageInScope`.
pub(crate) fn stage_admits(
    scope: feynkit_renorm::group_plan::StageScope,
    id: &str,
    stage: &Value,
    selected: bool,
) -> Result<bool, Refusal> {
    match scope.admits(stage.as_str()) {
        Ok(true) => Ok(true),
        Ok(false) if selected => Err(Refusal::new(
            "StageOutOfScope",
            Some(id),
            format!("selected, and of stage {stage}, outside the plan's stage scope {scope}"),
        )),
        Ok(false) => Ok(false),
        Err(e) if e.starts_with("UnknownStageScope") => Err(Refusal::new("UnknownStageScope", Some(id), e)),
        Err(e) => Err(Refusal::new("UnlistedStageInScope", Some(id), e)),
    }
}

/// `BarrierNotPassed` (kept apart: it is the barrier's own verdict).
pub const BARRIER_NOT_PASSED: &str = "BarrierNotPassed";

/// The usage text (`--help`): the contract and the closed list of refusal names.
pub fn usage() -> String {
    let mut s = String::from(
        "gammaloop-renorm-forest groups-gate --run RUN --out VERDICT.json --engine-commit C --tool-commit C\n\
         \x20   --frozen FILE --dot-only-list FILE --expect-generated N --expect-empty N --expect-graphs N\n\
         \x20   --expect-chunks N --attempt ID\n\
         The end gate of a multiplet groups run (read only). Exit 0: pass; 2: refused; 1: could not run.\n\
         The previous VERDICT.json is removed first; the new one (gamma5-groups-gate-verdict/2, or /3 when the run's\n\
         \x20   settings are verified against --frozen and declare the direct method) is written last.\n\
         Refusal names (closed list):\n",
    );
    for n in GATE_REFUSALS.iter().chain([&BARRIER_NOT_PASSED]) {
        s.push_str("  ");
        s.push_str(n);
        s.push('\n');
    }
    s.push_str("On a direct run (/3), also the direct readers' names (crate::direct_readers):\n");
    for n in DIRECT_READER_NAMES.iter().chain([&DIRECT_CLASS_NOT_ADMITTED]).filter(|n| !GATE_REFUSALS.contains(*n)) {
        s.push_str("  ");
        s.push_str(n);
        s.push('\n');
    }
    s
}

/// A refusal of the gate: its name, the class and unit (if any) and what was found.
#[derive(Debug, Clone, PartialEq)]
pub struct Refusal {
    pub name: &'static str,
    pub class: Option<String>,
    pub unit: Option<String>,
    pub detail: String,
}

impl Refusal {
    fn new(name: &'static str, class: Option<&str>, detail: impl Into<String>) -> Self {
        Refusal { name, class: class.map(str::to_owned), unit: None, detail: detail.into() }
    }

    fn at(mut self, unit: &str) -> Self {
        self.unit = Some(unit.to_owned());
        self
    }

    fn to_json(&self) -> Value {
        json!({"name": self.name, "class": self.class, "unit": self.unit, "detail": self.detail})
    }
}

/// The build the run must be made of (the package's sealed binaries).
#[derive(Debug, Clone)]
pub struct Sealed {
    pub engine_commit: String,
    pub tool_commit: String,
}

/// What the gate reads of one raw record line.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct RawFacts {
    pub id: String,
    pub status: String,
    pub state: String,
    pub gammaloop_id: String,
    pub c12_computed: Option<bool>,
    pub c12_clean: Option<bool>,
    pub c12_i: Option<String>,
    pub c12_ii: Option<String>,
    /// The length of `failures` (`None`: not a list).
    pub c12_failures: Option<usize>,
    pub c12_vacuous: Option<bool>,
    pub c12_examined: Option<u64>,
    /// Both support lists (`tagged_ordinary`, `hatted_ordinary_children`) are lists and empty (`None`: not lists).
    pub c12_supports_empty: Option<bool>,
    /// The engine's check flags: every one of [`RAW_FLAGS`] present and every flag `false` (`None`: no object;
    /// [`crate::groups::record_flags_clear`]).
    pub flags_clear: Option<bool>,
}

impl RawFacts {
    pub fn of(v: &Value) -> Self {
        let s = |x: &Value| x.as_str().unwrap_or("").to_owned();
        let c = &v["c12"];
        RawFacts {
            id: s(&v["id"]),
            status: s(&v["status"]),
            state: s(&v["index_model"]["state"]),
            gammaloop_id: s(&v["gammaloop_id"]),
            c12_computed: c["computed"].as_bool(),
            c12_clean: c["clean"].as_bool(),
            c12_i: c["i"].as_str().map(str::to_owned),
            c12_ii: c["ii"].as_str().map(str::to_owned),
            c12_failures: c["failures"].as_array().map(Vec::len),
            c12_vacuous: c["vacuous"].as_bool(),
            c12_examined: c["ordinary_children_examined"].as_u64(),
            c12_supports_empty: match (c["tagged_ordinary"].as_array(), c["hatted_ordinary_children"].as_array()) {
                (Some(a), Some(b)) => Some(a.is_empty() && b.is_empty()),
                _ => None,
            },
            // THE rule, one definition (`crate::groups::record_flags_clear`); `None` without a `checks` object
            flags_clear: v["checks"].as_object().map(|_| crate::groups::record_flags_clear(v)),
        }
    }
}

/// The fields of a raw record the gate reads (the rest is skipped while parsing).
#[derive(Deserialize)]
struct RawLine {
    #[serde(default)]
    id: Value,
    #[serde(default)]
    status: Value,
    #[serde(default)]
    index_model: Value,
    #[serde(default)]
    gammaloop_id: Value,
    #[serde(default)]
    c12: Value,
    #[serde(default)]
    checks: Value,
}

impl RawLine {
    fn facts(self) -> RawFacts {
        RawFacts::of(&json!({
            "id": self.id, "status": self.status, "index_model": self.index_model,
            "gammaloop_id": self.gammaloop_id, "c12": self.c12, "checks": self.checks,
        }))
    }
}

/// A decoration's identity: its labels (canonical JSON) and its network's sha256.
pub fn decoration_id(labels: &Value, network_sha256: &str) -> String {
    format!("{}|{network_sha256}", serde_json::to_string(labels).unwrap_or_default())
}

/// The identities of a list of decorations `[{labels, network_sha256}]`, sorted (`None`: not a list of such).
fn decoration_ids(v: &Value) -> Option<Vec<String>> {
    let mut out = Vec::new();
    for d in v.as_array()? {
        out.push(decoration_id(&d["labels"], d["network_sha256"].as_str()?));
    }
    out.sort();
    Some(out)
}

/// What the gate reads of one contracted line.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ContractedFacts {
    pub id: String,
    pub state: String,
    pub gammaloop_id: String,
    pub tool_commit: String,
    pub decorations: usize,
    /// The decorations' identities, sorted.
    pub decoration_ids: Vec<String>,
    /// Why THE admission or the strict contracted reader refused the line (`None`: admitted).
    pub refused: Option<String>,
}

impl ContractedFacts {
    pub fn of(v: &Value) -> Self {
        let s = |x: &Value| x.as_str().unwrap_or("").to_owned();
        let decoration_ids = decoration_ids(&v["decorations"]).unwrap_or_default();
        ContractedFacts {
            id: s(&v["id"]),
            state: s(&v["index_model"]["state"]),
            gammaloop_id: s(&v["gammaloop_id"]),
            tool_commit: s(&v["contraction"]["tool_commit"]),
            decorations: v["decorations"].as_array().map_or(0, Vec::len),
            decoration_ids,
            refused: None,
        }
    }

    /// [`ContractedFacts::of`] with the line through THE admission (`admit_record`, the run's index model): of a direct
    /// line all that is asked here, its strict reading is the direct reader's (`contracted_line_v1`).
    pub fn admitted_direct(v: &Value, index_sha: &str) -> Self {
        let refused = admit_record(Some(index_sha), v).err().map(|e| format!("[{}] {e}", e.name()));
        ContractedFacts { refused, ..Self::of(v) }
    }

    /// [`ContractedFacts::admitted_direct`] and the strict contracted reader (`ContractedLine::read`) in the form of
    /// the run's loaded model (`form`).
    pub fn admitted(v: &Value, index_sha: &str, form: ValueForm<'_>) -> Self {
        let mut f = Self::admitted_direct(v, index_sha);
        if f.refused.is_none()
            && let Err(e) = ContractedLine::read(v, form)
        {
            f.refused = Some(format!("the strict reader: {}", e.0));
        }
        f
    }
}

/// What the gate reads of a chunk's receipt (its unit's `Values` record) against the planned slice.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ChunkReceipt {
    /// The unit's named checks.
    pub checks: BTreeMap<String, bool>,
    /// Fields of the receipt missing or of the wrong type.
    pub incomplete: Vec<String>,
    /// Fields of the receipt that are not the planned slice (or a work directory not the chunk's).
    pub not_slice: Vec<String>,
    /// A file not as the receipt hashed it: (refusal name, detail).
    pub changed: Vec<(&'static str, String)>,
    /// The chunk's planned graphs (the listing's slice `first..end`; empty when the listing does not cover it).
    pub slice: Vec<String>,
    /// The format check: the chunk's records of a format other than the base's tagged one, one
    /// detail each (`UnknownRecordFormat`).
    pub foreign: Vec<String>,
}

/// A chunk of a class as the gate found it.
#[derive(Debug, Clone, PartialEq)]
pub enum ChunkFound {
    /// A current `Values` outcome, with its receipt, raw records and contracted lines.
    Values { receipt: ChunkReceipt, raw: Vec<RawFacts>, contracted: Vec<ContractedFacts> },
    /// A current outcome that is not `Values`, or a unit the driver excludes.
    NotValues(String),
    /// No current outcome.
    Missing,
}

/// What the gate reads of the frozen DOT-only `networks.jsonl` of a class.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct NetworkFacts {
    /// The graphs in the order of their lines (one entry per run of consecutive lines of a graph).
    pub sequence: Vec<String>,
    /// Per graph, its decorations' identities, sorted.
    pub decorations: BTreeMap<String, Vec<String>>,
    /// Lines that are not valid network lines of the class.
    pub invalid: Vec<String>,
    /// Per graph, the distinct `(loops, occurrences[].rule sorted)` its lines state, or why a line's cannot be read
    /// (the `/3` evidence fill's eligibility rows; read on every path, used on `/3` only).
    pub occurrences: BTreeMap<String, BTreeSet<std::result::Result<(u32, Vec<String>), String>>>,
}

/// What the gate reads of a class record.
#[derive(Debug, Clone, PartialEq)]
pub struct ClassRecordFacts {
    pub sha256: String,
    pub engine_commit: String,
    pub tool_commit: String,
    /// The graphs in the record's order, each with its decorations' identities (sorted).
    pub graphs: Vec<(String, Vec<String>)>,
    pub decorations: usize,
    pub unclean: usize,
    pub keys: usize,
    /// The record's witness summary (`c12.summary`).
    pub witness: Value,
    /// The header against the sealed identifiers (`multiplet::check_class_header`).
    pub header_problem: Option<String>,
}

/// One class of the run as found on disk.
#[derive(Debug, Clone)]
pub struct ClassFacts {
    pub id: String,
    /// The plan's class status (`generated`, `proved empty`, `refused`).
    pub status: String,
    pub total: Option<usize>,
    pub ghost_number: u64,
    pub chunks_planned: usize,
    pub chunks: Vec<ChunkFound>,
    /// The run's listing of the class's generated graphs (`dots/<class>/graphs.json`), in its order.
    pub generated: Option<Vec<String>>,
    /// Entries of the listing that are not strings, or repeated.
    pub listing_invalid: Vec<String>,
    /// The frozen DOT-only networks of the class.
    pub networks: Option<NetworkFacts>,
    pub class_record: Option<ClassRecordFacts>,
    /// The barrier summary's entry of the class.
    pub summary: Option<Value>,
    /// The status file's entry of the class.
    pub status_entry: Option<Value>,
}

/// The direct readers' findings of one class (the `/3` path only): per chunk of the plan's rule (`None` for a
/// chunk without a current `Values` outcome) and of its class record.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct DirectClassFacts {
    pub chunks: Vec<Option<DirectChunkFacts>>,
    pub class_record: Option<DirectClassRecordFacts>,
}

impl DirectClassFacts {
    /// The documents whose typed C12 entry was verified (raw records, contracted lines, chunk sums, the class record).
    pub fn c12_verified(&self) -> usize {
        self.chunks.iter().flatten().map(|f| f.c12_verified).sum::<usize>()
            + usize::from(self.class_record.as_ref().is_some_and(|r| r.c12_verified))
    }
}

/// The run's counts the verdict states.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Counts {
    pub classes_with_graphs: usize,
    pub classes_proved_empty: usize,
    /// Chunks of the plan's rule over the classes with graphs.
    pub chunks: usize,
    pub graphs_planned: usize,
    /// Chunks with a current `Values` outcome.
    pub chunks_computed: usize,
    /// Distinct graphs of the raw records.
    pub graphs_counted: usize,
    pub raw_records: usize,
    pub contracted_lines: usize,
    pub decorations: usize,
    pub class_records: usize,
    pub witnesses_computed: usize,
    pub witnesses_not_applicable: usize,
    /// Computed witnesses by outcome: `"ghost<g> <i>/<ii>"` -> number.
    pub witnesses: BTreeMap<String, usize>,
}

/// The totals of the sealed profile (`--expect-*`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Expect {
    pub generated: usize,
    pub empty: usize,
    pub graphs: usize,
    pub chunks: usize,
}

const MAX_NAMED: usize = 5;

fn first<T: std::fmt::Debug>(it: impl IntoIterator<Item = T>) -> String {
    let v: Vec<T> = it.into_iter().take(MAX_NAMED).collect();
    format!("{v:?}")
}

fn sorted<T: Ord + Clone>(v: &[T]) -> Vec<T> {
    let mut v = v.to_vec();
    v.sort();
    v
}

/// The checks of one class (module documentation); adds its counts to `counts`.
pub fn check_class(c: &ClassFacts, sealed: &Sealed, counts: &mut Counts) -> Vec<Refusal> {
    check_class_with(c, sealed, counts, None)
}

/// [`check_class`]; on the `/3` path (`direct` `Some`) also the direct readers' findings of the class's chunks and
/// class record, by their names, in place of the base checks a direct document does not answer: the format check
/// (`UnknownRecordFormat`: on `/3` the direct format is the expected one, and the direct admission refuses any other,
/// `DirectRecordNotAdmitted`), the witness checks (a direct document is never counted as a witness: its typed C12
/// entry is the reader's, `DirectWitnessForm`), the strict reading of a contracted line (the reader's
/// `contracted_line_v1`, `ContractedNotAdmitted`) and the class record's witness summary. Every other check is the
/// base's, THE admission of a contracted line among them. With `None`, exactly [`check_class`].
pub fn check_class_with(
    c: &ClassFacts,
    sealed: &Sealed,
    counts: &mut Counts,
    direct: Option<&DirectClassFacts>,
) -> Vec<Refusal> {
    let mut out = Vec::new();
    let cl = Some(c.id.as_str());
    match c.status.as_str() {
        "proved empty" => {
            counts.classes_proved_empty += 1;
            let s = c.summary.as_ref().map(|e| e["state"].clone());
            if s != Some(json!("proved_empty")) {
                out.push(Refusal::new("SummaryDisagrees", cl, format!("a proved-empty class; the summary: {s:?}")));
            }
            let t = c.status_entry.as_ref().map(|e| e["state"].clone());
            if t != Some(json!("proved_empty")) {
                out.push(Refusal::new("StatusDisagrees", cl, format!("a proved-empty class; the status: {t:?}")));
            }
            return out;
        }
        "generated" => {}
        other => {
            out.push(Refusal::new("ClassRefused", cl, format!("the plan's class status {other:?}")));
            return out;
        }
    }
    let total = c.total.unwrap_or(0);
    counts.classes_with_graphs += 1;
    counts.graphs_planned += total;
    counts.chunks += c.chunks_planned;
    if total == 0 {
        out.push(Refusal::new("GeneratedNotThePlan", cl, "a generated class without graphs in the plan"));
    }
    let listing: &[String] = c.generated.as_deref().unwrap_or(&[]);
    match &c.generated {
        None => {
            out.push(Refusal::new("GeneratedNotThePlan", cl, "no listing of the generated graphs"));
            out.push(Refusal::new("ListingInvalid", cl, "dots/<class>/graphs.json cannot be read as a listing"));
        }
        Some(g) if g.len() != total => out.push(Refusal::new(
            "GeneratedNotThePlan",
            cl,
            format!("{} generated graphs for the plan's {total}", g.len()),
        )),
        _ => {}
    }
    if !c.listing_invalid.is_empty() {
        out.push(Refusal::new(
            "ListingInvalid",
            cl,
            format!("{} entries not a string or repeated, first {}", c.listing_invalid.len(), first(&c.listing_invalid)),
        ));
    }
    match &c.networks {
        None => {
            out.push(Refusal::new("NetworkLineInvalid", cl, "no readable frozen networks.jsonl"));
            out.push(Refusal::new("ListingNotTheNetworks", cl, "the listing cannot be compared with frozen networks"));
        }
        Some(n) => {
            if !n.invalid.is_empty() {
                out.push(Refusal::new(
                    "NetworkLineInvalid",
                    cl,
                    format!("{} lines, first {}", n.invalid.len(), first(&n.invalid)),
                ));
            }
            if n.sequence.as_slice() != listing {
                let at = n.sequence.iter().zip(listing).position(|(a, b)| a != b).unwrap_or(n.sequence.len().min(listing.len()));
                out.push(Refusal::new(
                    "ListingNotTheNetworks",
                    cl,
                    format!(
                        "the listing ({} graphs) is not the sequence of graphs of the frozen networks ({}); first \
                         difference at position {at}: listing {:?}, networks {:?}",
                        listing.len(),
                        n.sequence.len(),
                        listing.get(at),
                        n.sequence.get(at)
                    ),
                ));
            }
        }
    }
    if c.chunks.len() != c.chunks_planned {
        out.push(Refusal::new(
            "ChunkNotComputed",
            cl,
            format!("{} chunks read for the plan's {}", c.chunks.len(), c.chunks_planned),
        ));
    }
    let mut raw_ids: BTreeMap<&str, usize> = BTreeMap::new();
    let mut con_ids: BTreeMap<&str, usize> = BTreeMap::new();
    let mut con_dec: BTreeMap<&str, Vec<String>> = BTreeMap::new();
    let (mut not_ok, mut bad_state, mut foreign, mut not_computed, mut unclean, mut na_ghost0) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut case_i, mut case_ii, mut failures, mut inconsistent, mut flagged) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut con_state, mut con_foreign, mut con_refused) = (Vec::new(), Vec::new(), Vec::new());
    let (mut vacuous_n, mut examined_n, mut counted_witnesses) = (0u64, 0u64, 0u64);
    for (k, ch) in c.chunks.iter().enumerate() {
        let unit = unit_id(&c.id, k);
        let (receipt, raw, contracted) = match ch {
            ChunkFound::Values { receipt, raw, contracted } => (receipt, raw, contracted),
            ChunkFound::NotValues(why) => {
                out.push(Refusal::new("ChunkNotComputed", cl, format!("chunk {k}: {why}")).at(&unit));
                continue;
            }
            ChunkFound::Missing => {
                out.push(Refusal::new("ChunkNotComputed", cl, format!("chunk {k}: no current result")).at(&unit));
                continue;
            }
        };
        counts.chunks_computed += 1;
        for name in UNIT_CHECKS {
            match receipt.checks.get(name) {
                None => out.push(Refusal::new("UnitCheckMissing", cl, format!("{name}: absent from chunk {k}")).at(&unit)),
                Some(false) => out.push(Refusal::new("UnitCheckFalse", cl, format!("{name}: false in chunk {k}")).at(&unit)),
                Some(true) => {}
            }
        }
        for (name, v) in &receipt.checks {
            if !*v && !UNIT_CHECKS.contains(&name.as_str()) {
                out.push(Refusal::new("UnitCheckFalse", cl, format!("{name}: false in chunk {k}")).at(&unit));
            }
        }
        if !receipt.incomplete.is_empty() {
            out.push(Refusal::new("ReceiptIncomplete", cl, format!("chunk {k}: {}", receipt.incomplete.join("; "))).at(&unit));
        }
        if !receipt.not_slice.is_empty() {
            out.push(Refusal::new("ChunkNotItsSlice", cl, format!("chunk {k}: {}", receipt.not_slice.join("; "))).at(&unit));
        }
        for (name, detail) in &receipt.changed {
            out.push(Refusal::new(name, cl, format!("chunk {k}: {detail}")).at(&unit));
        }
        if direct.is_none() {
            for detail in &receipt.foreign {
                out.push(Refusal::new("UnknownRecordFormat", cl, format!("chunk {k}: {detail}")).at(&unit));
            }
        }
        // the `/3` path: the direct reader's findings of the chunk, by their names
        if let Some(d) = direct {
            match d.chunks.get(k).and_then(Option::as_ref) {
                Some(f) => {
                    for x in &f.findings {
                        out.push(Refusal::new(x.name, cl, format!("chunk {k}: {}", x.detail)).at(&unit));
                    }
                }
                None => out.push(
                    Refusal::new("ChunkNotComputed", cl, format!("chunk {k}: not read by the direct reader")).at(&unit),
                ),
            }
        }
        let slice = sorted(&receipt.slice);
        let raw_here = sorted(&raw.iter().map(|r| r.id.clone()).collect::<Vec<_>>());
        if raw_here != slice {
            out.push(
                Refusal::new(
                    "ChunkNotItsSlice",
                    cl,
                    format!(
                        "chunk {k}: {} raw records are not its {} planned graphs (each once): missing {}, not of the slice {}",
                        raw_here.len(),
                        slice.len(),
                        first(slice.iter().filter(|g| !raw_here.contains(g))),
                        first(raw_here.iter().filter(|g| slice.binary_search(g).is_err()))
                    ),
                )
                .at(&unit),
            );
        }
        let con_here = sorted(&contracted.iter().map(|l| l.id.clone()).collect::<Vec<_>>());
        if con_here != slice {
            out.push(
                Refusal::new(
                    "ChunkNotItsSlice",
                    cl,
                    format!(
                        "chunk {k}: {} contracted lines are not its {} planned graphs (each once)",
                        con_here.len(),
                        slice.len()
                    ),
                )
                .at(&unit),
            );
        }
        for r in raw {
            *raw_ids.entry(r.id.as_str()).or_default() += 1;
            counts.raw_records += 1;
            if r.status != "ok" {
                not_ok.push(format!("{} ({})", r.id, r.status));
            }
            if r.state != "raw" {
                bad_state.push(format!("{} ({:?})", r.id, r.state));
            }
            if r.gammaloop_id != sealed.engine_commit {
                foreign.push(format!("{} (gammaloop_id {:?})", r.id, r.gammaloop_id));
            }
            // A raised flag resolved by the graph's admitted twin (THE shared decision, on the gate's own hashed
            // bytes) is not refused; a missing, malformed or unrelated flag always is
            let resolved = direct
                .and_then(|d| d.chunks.get(k).and_then(Option::as_ref))
                .is_some_and(|f| f.raw_flags_resolved.contains(&r.id));
            if r.flags_clear != Some(true) && !resolved {
                flagged.push(r.id.clone());
            }
            // a direct record is never counted as a witness (its typed C12 entry: the direct reader's)
            if direct.is_some() {
                continue;
            }
            if r.c12_i.as_deref() == Some("not_applicable") {
                counts.witnesses_not_applicable += 1;
            }
            if r.c12_computed != Some(true) {
                not_computed.push(r.id.clone());
                if r.c12_clean != Some(true) {
                    unclean.push(r.id.clone());
                }
                continue;
            }
            counts.witnesses_computed += 1;
            counted_witnesses += 1;
            *counts
                .witnesses
                .entry(format!(
                    "ghost{} {}/{}",
                    c.ghost_number,
                    r.c12_i.as_deref().unwrap_or("-"),
                    r.c12_ii.as_deref().unwrap_or("-")
                ))
                .or_default() += 1;
            if r.c12_clean != Some(true) {
                unclean.push(r.id.clone());
            }
            match (c.ghost_number, r.c12_i.as_deref()) {
                (0, Some("pass")) | (1, Some("not_applicable")) => {}
                (0, Some("not_applicable")) => na_ghost0.push(r.id.clone()),
                (g, i) => case_i.push(format!("{} (ghost {g}, i {i:?})", r.id)),
            }
            if !matches!(r.c12_ii.as_deref(), Some("pass" | "vacuous")) {
                case_ii.push(format!("{} (ii {:?})", r.id, r.c12_ii));
            }
            if r.c12_failures != Some(0) {
                failures.push(format!("{} ({:?} failures)", r.id, r.c12_failures));
            }
            let mut why = Vec::new();
            if r.c12_supports_empty.is_none() || r.c12_clean != r.c12_supports_empty {
                why.push(format!("clean {:?}, support lists empty {:?}", r.c12_clean, r.c12_supports_empty));
            }
            match (r.c12_vacuous, r.c12_examined) {
                (Some(v), Some(n)) => {
                    if v != (n == 0) {
                        why.push(format!("vacuous {v}, {n} ordinary children examined"));
                    }
                    if matches!(r.c12_ii.as_deref(), Some("pass" | "vacuous")) && (r.c12_ii.as_deref() == Some("vacuous")) != v {
                        why.push(format!("vacuous {v}, ii {:?}", r.c12_ii));
                    }
                    vacuous_n += u64::from(v);
                    examined_n += n;
                }
                (v, n) => why.push(format!("vacuous {v:?}, ordinary children examined {n:?}")),
            }
            if !why.is_empty() {
                inconsistent.push(format!("{} ({})", r.id, why.join("; ")));
            }
        }
        for l in contracted {
            *con_ids.entry(l.id.as_str()).or_default() += 1;
            con_dec.entry(l.id.as_str()).or_default().extend(l.decoration_ids.iter().cloned());
            counts.contracted_lines += 1;
            counts.decorations += l.decorations;
            if l.state != "contracted" {
                con_state.push(format!("{} ({:?})", l.id, l.state));
            }
            if l.gammaloop_id != sealed.engine_commit || l.tool_commit != sealed.tool_commit {
                con_foreign.push(format!("{} (gammaloop_id {:?}, tool {:?})", l.id, l.gammaloop_id, l.tool_commit));
            }
            if let Some(why) = &l.refused {
                con_refused.push(format!("{}: {why}", l.id));
            }
        }
    }
    let named = |v: &Vec<String>| format!("{} of them, first {}", v.len(), first(v.iter()));
    for (name, v, what) in [
        ("RawRecordNotOk", &not_ok, ""),
        ("RawRecordState", &bad_state, "not raw: "),
        ("ForeignBuild", &foreign, "raw records: "),
        ("RawRecordFlagged", &flagged, "an engine check flag raised or missing: "),
        ("WitnessNotComputed", &not_computed, ""),
        ("WitnessUnclean", &unclean, ""),
        ("NotApplicableOnGhostZero", &na_ghost0, ""),
        ("WitnessCaseI", &case_i, "case (i) not as the class's ghost number requires: "),
        ("WitnessCaseII", &case_ii, "case (ii) neither pass nor vacuous: "),
        ("WitnessFailures", &failures, "failures not an empty list: "),
        ("WitnessInconsistent", &inconsistent, ""),
        ("ContractedState", &con_state, ""),
        ("ForeignBuild", &con_foreign, "contracted lines: "),
        ("ContractedNotAdmitted", &con_refused, ""),
    ] {
        if !v.is_empty() {
            out.push(Refusal::new(name, cl, format!("{what}{}", named(v))));
        }
    }
    let dup: Vec<&&str> = raw_ids.iter().filter(|(_, n)| **n > 1).map(|(id, _)| id).collect();
    if !dup.is_empty() {
        out.push(Refusal::new("RawRecordDuplicate", cl, format!("{} graphs, first {}", dup.len(), first(dup))));
    }
    let raw_set: BTreeSet<&str> = raw_ids.keys().copied().collect();
    counts.graphs_counted += raw_set.len();
    let gen_set: BTreeSet<&str> = listing.iter().map(String::as_str).collect();
    if raw_set.len() != total || raw_set != gen_set {
        out.push(Refusal::new(
            "RawRecordCount",
            cl,
            format!(
                "{} raw records ({} graphs) for the plan's {total}; missing {}; not generated {}",
                raw_ids.values().sum::<usize>(),
                raw_set.len(),
                first(gen_set.difference(&raw_set)),
                first(raw_set.difference(&gen_set))
            ),
        ));
    }
    let con_set: BTreeSet<&str> = con_ids.keys().copied().collect();
    let con_lines: usize = con_ids.values().sum();
    if con_lines != total || con_set != gen_set {
        out.push(Refusal::new(
            "ContractedCount",
            cl,
            format!(
                "{con_lines} contracted lines ({} graphs) for the plan's {total}; missing {}",
                con_set.len(),
                first(gen_set.difference(&con_set))
            ),
        ));
    }
    // PER GRAPH: the decorations of the frozen networks, the contracted line and the class record
    let empty: Vec<String> = Vec::new();
    let net_dec = |g: &str| c.networks.as_ref().and_then(|n| n.decorations.get(g)).unwrap_or(&empty);
    let rec_dec: BTreeMap<&str, Vec<String>> = c
        .class_record
        .as_ref()
        .map(|r| {
            let mut m: BTreeMap<&str, Vec<String>> = BTreeMap::new();
            for (g, d) in &r.graphs {
                m.entry(g.as_str()).or_default().extend(d.iter().cloned());
            }
            m.values_mut().for_each(|v| v.sort());
            m
        })
        .unwrap_or_default();
    let (mut dec_count, mut dec_ident) = (Vec::new(), Vec::new());
    for g in &gen_set {
        let want = net_dec(g);
        let mut have = con_dec.get(g).cloned().unwrap_or_default();
        have.sort();
        let mut sides = vec![("contracted", have)];
        if c.class_record.is_some() {
            sides.push(("class record", rec_dec.get(g).cloned().unwrap_or_default()));
        }
        for (side, have) in sides {
            if have.len() != want.len() {
                dec_count.push(format!("{g}: {} in the {side}, {} in the frozen networks", have.len(), want.len()));
            } else if &have != want {
                dec_ident.push(format!("{g}: the {side}'s decorations are not the frozen networks'"));
            }
        }
    }
    let dec_total: usize = con_dec.values().map(Vec::len).sum();
    let want_total: usize = gen_set.iter().map(|g| net_dec(g).len()).sum();
    if !dec_count.is_empty() || want_total == 0 {
        out.push(Refusal::new(
            "DecorationCount",
            cl,
            format!("{dec_total} decorations for the DOT-only outputs' {want_total}; {}", named(&dec_count)),
        ));
    }
    if !dec_ident.is_empty() {
        out.push(Refusal::new("DecorationIdentity", cl, named(&dec_ident)));
    }
    match &c.class_record {
        None => out.push(Refusal::new("ClassRecordMissing", cl, "no class record")),
        Some(r) => {
            counts.class_records += 1;
            if let Some(why) = &r.header_problem {
                out.push(Refusal::new("ClassRecordHeader", cl, why.clone()));
            }
            if r.engine_commit != sealed.engine_commit || r.tool_commit != sealed.tool_commit {
                out.push(Refusal::new(
                    "ForeignBuild",
                    cl,
                    format!("class record: engine {:?}, tool {:?}", r.engine_commit, r.tool_commit),
                ));
            }
            let mut seen: BTreeMap<&str, usize> = BTreeMap::new();
            for (g, _) in &r.graphs {
                *seen.entry(g.as_str()).or_default() += 1;
            }
            let rg: BTreeSet<&str> = seen.keys().copied().collect();
            let twice: Vec<&&str> = seen.iter().filter(|(_, n)| **n > 1).map(|(g, _)| g).collect();
            if rg != gen_set || !twice.is_empty() {
                out.push(Refusal::new(
                    "ClassRecordGraphs",
                    cl,
                    format!(
                        "{} graph entries ({} graphs) for the {} generated; missing {}; not generated {}; twice {}",
                        r.graphs.len(),
                        rg.len(),
                        gen_set.len(),
                        first(gen_set.difference(&rg)),
                        first(rg.difference(&gen_set)),
                        first(twice)
                    ),
                ));
            }
            if r.decorations != dec_total {
                out.push(Refusal::new(
                    "DecorationCount",
                    cl,
                    format!("the class record has {} decorations, the contracted lines {dec_total}", r.decorations),
                ));
            }
            // the witness checks of the class record: the base path only (a direct record's typed C12 summary is the
            // direct reader's)
            if direct.is_none() {
                if r.unclean > 0 {
                    let detail = format!("the class record counts {} unclean", r.unclean);
                    out.push(Refusal::new("WitnessUnclean", cl, detail));
                }
                // the class record's witness summary: present, clean, of the raw records' counts
                let w = &r.witness;
                let n = raw_set.len() as u64;
                let mut why = Vec::new();
                if !w.is_object() {
                    why.push("absent".to_owned());
                } else {
                    if w["clean"].as_bool() != Some(true) {
                        why.push(format!("clean {}", w["clean"]));
                    }
                    if !w["failing"].as_array().is_some_and(Vec::is_empty) {
                        why.push(format!("failing {}", w["failing"]));
                    }
                    for (k, want) in [
                        ("graphs", n),
                        ("with_witness", counted_witnesses),
                        ("vacuous", vacuous_n),
                        ("ordinary_children_examined", examined_n),
                    ] {
                        if w[k].as_u64() != Some(want) {
                            why.push(format!("{k} {} (the raw records': {want})", w[k]));
                        }
                    }
                }
                if !why.is_empty() {
                    out.push(Refusal::new("ClassWitnessSummary", cl, why.join("; ")));
                }
            }
        }
    }
    // the `/3` path: the direct reader's findings of the class record, by their names
    if let Some(f) = direct.and_then(|d| d.class_record.as_ref()) {
        for x in &f.findings {
            out.push(Refusal::new(x.name, cl, format!("class record: {}", x.detail)));
        }
    }
    let rec_sha = c.class_record.as_ref().map(|r| r.sha256.clone());
    let rec_keys = c.class_record.as_ref().map(|r| r.keys as u64);
    match &c.summary {
        Some(e)
            if e["state"] == "done"
                && e["sha256"].as_str().map(str::to_owned) == rec_sha
                && e["graphs"].as_u64() == Some(raw_set.len() as u64)
                && e["decorations"].as_u64() == Some(dec_total as u64)
                && e["keys"].as_u64() == rec_keys
                && e["unclean"].as_u64() == Some(0) => {}
        e => out.push(Refusal::new(
            "SummaryDisagrees",
            cl,
            format!(
                "the barrier summary: state {:?}, sha256 {:?}, graphs {:?}, decorations {:?}, keys {:?}, unclean {:?}; \
                 counted: the class record {rec_sha:?}, {} graphs, {dec_total} decorations, keys {rec_keys:?}",
                e.as_ref().map(|e| e["state"].clone()),
                e.as_ref().map(|e| e["sha256"].clone()),
                e.as_ref().map(|e| e["graphs"].clone()),
                e.as_ref().map(|e| e["decorations"].clone()),
                e.as_ref().map(|e| e["keys"].clone()),
                e.as_ref().map(|e| e["unclean"].clone()),
                raw_set.len()
            ),
        )),
    }
    let computed = c.chunks.iter().filter(|ch| matches!(ch, ChunkFound::Values { .. })).count() as u64;
    match &c.status_entry {
        Some(e)
            if e["state"] == "done"
                && e["graphs_done"].as_u64() == Some(total as u64)
                && e["class_record"]["sha256"].as_str().map(str::to_owned) == rec_sha
                && e["decorations_done"].as_u64() == Some(dec_total as u64)
                && e["chunks_done"].as_u64() == Some(computed) => {}
        e => out.push(Refusal::new(
            "StatusDisagrees",
            cl,
            format!(
                "the status: state {:?}, graphs done {:?}, class record {:?}, decorations {:?}, chunks {:?}; counted: \
                 the class record {rec_sha:?}, {dec_total} decorations, {computed} chunks",
                e.as_ref().map(|e| e["state"].clone()),
                e.as_ref().map(|e| e["graphs_done"].clone()),
                e.as_ref().map(|e| e["class_record"]["sha256"].clone()),
                e.as_ref().map(|e| e["decorations_done"].clone()),
                e.as_ref().map(|e| e["chunks_done"].clone()),
            ),
        )),
    }
    out
}

/// The run-level checks of the status and the barrier's verdict once every class was checked.
pub fn check_run(
    counts: &Counts,
    barrier: &BarrierState,
    summary_ids: &BTreeSet<String>,
    run_ids: &BTreeSet<String>,
    status_file: Option<&Value>,
    status_now: &Value,
    plan_sha256: &str,
) -> Vec<Refusal> {
    let mut out = Vec::new();
    if counts.classes_with_graphs == 0 {
        out.push(Refusal::new("NothingToGate", None, "the run has no class with graphs"));
    }
    if counts.raw_records == 0 {
        out.push(Refusal::new("NoRecords", None, "no raw record"));
    }
    if *barrier != BarrierState::Passed {
        out.push(Refusal::new(BARRIER_NOT_PASSED, None, barrier.note()));
    }
    if summary_ids != run_ids {
        out.push(Refusal::new(
            "SummaryDisagrees",
            None,
            format!(
                "the summary's classes are not the run's: missing {}, extra {}",
                first(run_ids.difference(summary_ids)),
                first(summary_ids.difference(run_ids))
            ),
        ));
    }
    match status_file {
        None => out.push(Refusal::new("StatusNotFinished", None, "no status file")),
        Some(s) => {
            // the status file written with this gate's verdict (`--gate-verdict`) says `gate_pending` while the gate
            // runs, `gate_failed` after a refused one: both mean the barrier passed; anything else does not
            if !matches!(s["state"].as_str(), Some("finished" | "gate_pending" | "gate_failed")) {
                out.push(Refusal::new("StatusNotFinished", None, format!("the status file says {}", s["state"])));
            }
            if s["plan_sha256"].as_str() != Some(plan_sha256) {
                out.push(Refusal::new("StatusDisagrees", None, "the status file is of another plan"));
            }
            let states = |d: &Value| -> BTreeMap<String, Value> {
                d["groups"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|g| Some((g["id"].as_str()?.to_owned(), g["state"].clone())))
                    .collect()
            };
            if states(s) != states(status_now) {
                out.push(Refusal::new(
                    "StatusDisagrees",
                    None,
                    "the status file's class states are not the status computed now (a stale status)",
                ));
            }
        }
    }
    if status_now["state"] != "finished" {
        out.push(Refusal::new("StatusNotFinished", None, format!("the status computed now says {}", status_now["state"])));
    }
    out
}

/// The totals of the barrier summary (`groups.json`) and of the status file against the counted ones, and the
/// summary's rows: exactly one per class of the run (`SummaryRows`).
pub fn check_totals(summary: Option<&Value>, status_file: Option<&Value>, run_ids: &[String], counts: &Counts) -> Vec<Refusal> {
    let mut out = Vec::new();
    match summary {
        None => out.push(Refusal::new("SummaryRows", None, "no barrier summary (outputs/groups.json)")),
        Some(s) => {
            let mut rows: BTreeMap<String, usize> = BTreeMap::new();
            let mut bad = 0usize;
            for e in s["groups"].as_array().into_iter().flatten() {
                match e["id"].as_str() {
                    Some(id) => *rows.entry(id.to_owned()).or_default() += 1,
                    None => bad += 1,
                }
            }
            let want: BTreeSet<&str> = run_ids.iter().map(String::as_str).collect();
            let twice: Vec<&String> = rows.iter().filter(|(_, n)| **n > 1).map(|(id, _)| id).collect();
            let extra: Vec<&String> = rows.keys().filter(|id| !want.contains(id.as_str())).collect();
            let missing: Vec<&&str> = want.iter().filter(|id| !rows.contains_key(**id)).collect();
            if !twice.is_empty() || !extra.is_empty() || !missing.is_empty() || bad > 0 || !s["groups"].is_array() {
                out.push(Refusal::new(
                    "SummaryRows",
                    None,
                    format!(
                        "rows twice {}, of no expected class {}, missing {}, without an id {bad}",
                        first(twice),
                        first(extra),
                        first(missing)
                    ),
                ));
            }
            let n = |k: &str| s[k].as_u64();
            let want = [
                ("done", counts.classes_with_graphs as u64),
                ("proved_empty", counts.classes_proved_empty as u64),
                ("failed", 0),
                ("partial", 0),
                ("refused", 0),
            ];
            let bad: Vec<String> = want
                .iter()
                .filter(|(k, w)| n(k) != Some(*w))
                .map(|(k, w)| format!("{k} {:?} (counted {w})", n(k)))
                .collect();
            if !bad.is_empty() {
                out.push(Refusal::new("SummaryDisagrees", None, format!("the summary's totals: {}", bad.join(", "))));
            }
        }
    }
    if let Some(s) = status_file {
        let t = &s["totals"];
        let want = [
            ("groups.done", &t["groups"]["done"], counts.classes_with_graphs as u64),
            ("groups.proved_empty", &t["groups"]["proved_empty"], counts.classes_proved_empty as u64),
            ("groups.failed", &t["groups"]["failed"], 0),
            ("graphs.total", &t["graphs"]["total"], counts.graphs_planned as u64),
            ("graphs.done", &t["graphs"]["done"], counts.graphs_counted as u64),
            ("decorations_done", &t["decorations_done"], counts.decorations as u64),
        ];
        let bad: Vec<String> = want
            .iter()
            .filter(|(_, v, w)| v.as_u64() != Some(*w))
            .map(|(k, v, w)| format!("{k} {v} (counted {w})"))
            .collect();
        if !bad.is_empty() {
            out.push(Refusal::new("StatusDisagrees", None, format!("the status file's totals: {}", bad.join(", "))));
        }
    }
    out
}

/// The four totals of the sealed profile against the plan over the selection AND against what was counted.
pub fn check_expected(e: &Expect, c: &Counts) -> Vec<Refusal> {
    let mut bad = Vec::new();
    let mut cmp = |what: &str, want: usize, have: usize| {
        if want != have {
            bad.push(format!("{what} {have} (expected {want})"));
        }
    };
    cmp("classes with graphs (plan, selection)", e.generated, c.classes_with_graphs);
    cmp("classes proved empty (plan, selection)", e.empty, c.classes_proved_empty);
    cmp("graphs (plan, selection)", e.graphs, c.graphs_planned);
    cmp("graphs (distinct raw records counted)", e.graphs, c.graphs_counted);
    cmp("chunks (plan's rule, selection)", e.chunks, c.chunks);
    cmp("chunks (current Values outcomes counted)", e.chunks, c.chunks_computed);
    if bad.is_empty() {
        vec![]
    } else {
        vec![Refusal::new("ExpectedTotals", None, format!("not the sealed profile's totals: {}", bad.join("; ")))]
    }
}

/// The run's selection (`[backend] groups`) against the plan: `None` (every class), or an array of distinct
/// strings naming classes of the plan, whole classes only. Returns the refusals and the selected classes.
pub fn check_selection(groups: Option<&toml::Value>, plan_ids: &[String]) -> (Vec<Refusal>, Option<BTreeSet<String>>) {
    let mut out = Vec::new();
    let Some(v) = groups else {
        return (out, None);
    };
    let Some(list) = v.as_array() else {
        out.push(Refusal::new("SelectionInvalid", None, format!("[backend] groups is not an array: {v}")));
        return (out, Some(BTreeSet::new()));
    };
    let known: BTreeSet<&str> = plan_ids.iter().map(String::as_str).collect();
    let mut sel = BTreeSet::new();
    for item in list {
        let Some(s) = item.as_str() else {
            out.push(Refusal::new("SelectionInvalid", None, format!("an entry that is not a string: {item}")));
            continue;
        };
        if s.contains('#') {
            out.push(Refusal::new("PartialSelection", None, format!("the selection names a chunk: {s}")));
        }
        let class = s.split('#').next().unwrap_or(s).to_owned();
        if !known.contains(class.as_str()) {
            out.push(Refusal::new("SelectionInvalid", None, format!("{s:?} is no class of the plan")));
        }
        if !sel.insert(class) && !s.contains('#') {
            out.push(Refusal::new("SelectionInvalid", None, format!("{s:?} is selected twice")));
        }
    }
    (out, Some(sel))
}

/// `RUN/frozen.json` against the sealed copy (byte-equal), the commits given, and the identifiers recomputed from
/// the run's files (`now`; key by key).
pub fn check_frozen_identity(run_frozen: Option<&[u8]>, sealed_bytes: &[u8], now: &Result<Value, String>, s: &Sealed) -> Vec<Refusal> {
    let mut out = Vec::new();
    match run_frozen {
        None => out.push(Refusal::new("FrozenNotSealed", None, "the run has no frozen.json")),
        Some(b) if b != sealed_bytes => {
            out.push(Refusal::new("FrozenNotSealed", None, "RUN/frozen.json is not byte-equal to the sealed copy"))
        }
        Some(_) => {}
    }
    let sealed: Option<Value> = serde_json::from_slice(sealed_bytes).ok();
    match &sealed {
        None => out.push(Refusal::new("FrozenNotSealed", None, "the sealed copy is not JSON")),
        Some(f) => {
            if f["engine_commit"].as_str() != Some(s.engine_commit.as_str())
                || f["contraction_tool_commit"].as_str() != Some(s.tool_commit.as_str())
            {
                out.push(Refusal::new(
                    "ForeignBuild",
                    None,
                    format!("frozen: engine {}, tool {}", f["engine_commit"], f["contraction_tool_commit"]),
                ));
            }
            match now {
                Err(e) => out.push(Refusal::new("FrozenFileChanged", None, format!("the identifiers cannot be computed: {e}"))),
                Ok(v) => {
                    for d in crate::multiplet::frozen_differences(f, v) {
                        out.push(Refusal::new("FrozenFileChanged", None, d));
                    }
                }
            }
        }
    }
    out
}

/// The run's DOT-only directory against the sealed list (`<sha256>  <path>` per line, the paths relative to the
/// directory): exactly that inventory of regular files (no missing, changed or extra file, no other entry).
pub fn check_dot_only_inventory(list: &str, dir: &Path) -> Vec<Refusal> {
    let mut out = Vec::new();
    let mut want: BTreeMap<String, String> = BTreeMap::new();
    for (i, l) in list.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let parsed = l.split_once(' ').and_then(|(h, p)| {
            let p = p.trim_start_matches(' ').trim_start_matches('*');
            (h.len() == 64 && h.bytes().all(|b| b.is_ascii_hexdigit()) && !p.is_empty()).then(|| (h.to_lowercase(), p.to_owned()))
        });
        match parsed {
            Some((h, p)) if !p.starts_with('/') && !p.split('/').any(|c| c == ".." || c == "." || c.is_empty()) => {
                if want.insert(p.clone(), h).is_some() {
                    out.push(Refusal::new("DotOnlyInventory", None, format!("the sealed list names {p} twice")));
                }
            }
            _ => out.push(Refusal::new("DotOnlyInventory", None, format!("line {} of the sealed list is not `sha256  path`", i + 1))),
        }
    }
    if want.is_empty() {
        out.push(Refusal::new("DotOnlyInventory", None, "the sealed list is empty"));
    }
    let mut found: BTreeMap<String, Option<String>> = BTreeMap::new();
    let mut stack = vec![(dir.to_path_buf(), String::new())];
    while let Some((d, rel)) = stack.pop() {
        let rd = match std::fs::read_dir(&d) {
            Ok(rd) => rd,
            Err(e) => {
                out.push(Refusal::new("DotOnlyInventory", None, format!("{}: {e}", if rel.is_empty() { "the directory" } else { &rel })));
                continue;
            }
        };
        let mut n = 0usize;
        for e in rd.flatten() {
            n += 1;
            let name = e.file_name().to_string_lossy().into_owned();
            let r = if rel.is_empty() { name } else { format!("{rel}/{name}") };
            match std::fs::symlink_metadata(e.path()) {
                Ok(m) if m.is_dir() => stack.push((e.path(), r)),
                Ok(m) if m.is_file() => {
                    found.insert(r, sha256_file(&e.path()).ok());
                }
                _ => out.push(Refusal::new("DotOnlyInventory", None, format!("{r}: not a regular file or directory"))),
            }
        }
        if n == 0 && !rel.is_empty() {
            out.push(Refusal::new("DotOnlyInventory", None, format!("{rel}: an empty directory the sealed list does not name")));
        }
    }
    for (p, h) in &want {
        match found.get(p) {
            None => out.push(Refusal::new("DotOnlyInventory", None, format!("{p}: missing"))),
            Some(got) if got.as_deref() != Some(h.as_str()) => {
                out.push(Refusal::new("DotOnlyInventory", None, format!("{p}: changed (sha256 {got:?})")))
            }
            Some(_) => {}
        }
    }
    for p in found.keys().filter(|p| !want.contains_key(*p)) {
        out.push(Refusal::new("DotOnlyInventory", None, format!("{p}: a file the sealed list does not name")));
    }
    out
}

/// The barrier record against the driver's scan now, its two named checks and its files.
pub fn check_barrier(
    rec: &std::result::Result<Option<BarrierRecord>, String>,
    of_this_plan: bool,
    scan: Option<(&str, &BTreeMap<String, String>)>,
    files_changed: Option<&str>,
) -> Vec<Refusal> {
    let mut out = Vec::new();
    let r = match rec {
        Ok(None) => {
            out.push(Refusal::new(BARRIER_NOT_PASSED, None, "no barrier record"));
            return out;
        }
        Err(e) => {
            out.push(Refusal::new(BARRIER_NOT_PASSED, None, format!("the barrier record does not read: {e}")));
            return out;
        }
        Ok(Some(r)) => r,
    };
    if !of_this_plan {
        out.push(Refusal::new(BARRIER_NOT_PASSED, None, "the barrier record is not of this plan (phase or plan.json)"));
    }
    match scan {
        None => out.push(Refusal::new("BarrierStateChanged", None, "no scan of the phase to compare the record with")),
        Some((sh, shas)) => {
            if r.state_hash != sh {
                out.push(Refusal::new(
                    "BarrierStateChanged",
                    None,
                    "the phase's verified results are not those of the barrier record (state hash)",
                ));
            }
            if &r.input_shas != shas {
                let changed: Vec<&String> =
                    shas.keys().chain(r.input_shas.keys()).filter(|k| shas.get(*k) != r.input_shas.get(*k)).collect();
                out.push(Refusal::new("BarrierStateChanged", None, format!("inputs changed since the record: {}", first(changed))));
            }
        }
    }
    for name in BARRIER_CHECKS {
        match r.checks.get(name) {
            None => out.push(Refusal::new("BarrierCheckMissing", None, format!("{name}: absent from the barrier record"))),
            Some(false) => out.push(Refusal::new("BarrierCheckFalse", None, format!("{name}: false in the barrier record"))),
            Some(true) => {}
        }
    }
    let failed = r.failed_checks();
    if !failed.is_empty() {
        out.push(Refusal::new(BARRIER_NOT_PASSED, None, format!("barrier failed: {}", failed.join(", "))));
    }
    if let Some(why) = files_changed {
        out.push(Refusal::new("BarrierOutputsChanged", None, why.to_owned()));
    }
    out
}

/// What the gate takes of the driver's scan: the build, completeness, corruption, quarantine, second deliveries.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ScanFacts {
    pub build_recorded: bool,
    /// Why the recorded build is not that of the configured worker and config (empty: it is).
    pub build_problems: Vec<String>,
    pub complete: bool,
    /// The scan's remaining items (ids).
    pub remaining: Vec<String>,
    pub corrupt: Vec<String>,
    /// Quarantined units: (unit, reason).
    pub quarantined: Vec<(String, String)>,
    pub second_deliveries: Vec<String>,
}

/// Why `RUN/build.json` (its build string `build` and proof `proof`) is not the record of this configuration: its
/// proof's build is not the back-end's `build_id`, its science digest is not the configuration's `science_sha`,
/// or its build string is not its proof's. The worker program's digest is checked apart.
pub fn build_record_problems(
    build: &str,
    proof: &gammaloop_renorm::chunkfile::Proof,
    build_id: &str,
    science_sha: &str,
) -> Vec<String> {
    let mut problems = Vec::new();
    if proof.build != build_id {
        problems.push(format!("build.json's build {:?} is not the back-end's {:?}", proof.build, build_id));
    }
    if proof.science_sha256 != science_sha {
        problems.push("build.json's science digest is not this config's science".to_owned());
    }
    if build != format!("{}|exe:{}", proof.build, proof.exe_sha256) {
        problems.push("build.json's build string is not its proof's".to_owned());
    }
    problems
}

/// The checks of the driver's scan.
pub fn check_scan(f: &ScanFacts) -> Vec<Refusal> {
    let mut out = Vec::new();
    if !f.build_recorded {
        out.push(Refusal::new("BuildRecordMissing", None, "RUN/build.json is absent or does not read"));
    }
    for p in &f.build_problems {
        out.push(Refusal::new("WorkerExecutableChanged", None, p.clone()));
    }
    if !f.complete {
        out.push(Refusal::new(
            "PhaseIncomplete",
            None,
            format!("the driver's scan is not complete: {} items to do, first {}", f.remaining.len(), first(&f.remaining)),
        ));
    }
    for p in &f.corrupt {
        out.push(Refusal::new("ResultCorrupt", None, format!("a corrupt result file {p}")));
    }
    for (u, why) in &f.quarantined {
        out.push(Refusal::new("UnitQuarantined", None, format!("a current quarantine mark: {why}")).at(u));
    }
    for u in &f.second_deliveries {
        out.push(Refusal::new("SecondDelivery", None, "delivered twice with different content").at(u));
    }
    out
}

/// Class directories under the barrier's outputs outside the expected classes with graphs.
pub fn check_class_dirs(dirs: &[String], generated: &BTreeSet<String>) -> Vec<Refusal> {
    dirs.iter()
        .filter(|d| !generated.contains(*d))
        .map(|d| Refusal::new("UnexpectedClassRecord", Some(d), "a class directory among the outputs of no expected class with graphs"))
        .collect()
}

fn diag(msg: &str) {
    let _ = writeln!(std::io::stderr(), "{msg}");
}

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter().position(|a| a == key).and_then(|i| args.get(i + 1)).cloned()
}

/// The non-blank lines of a file's bytes.
fn lines(bytes: &[u8]) -> impl Iterator<Item = &[u8]> {
    bytes.split(|b| *b == b'\n').filter(|l| !l.iter().all(u8::is_ascii_whitespace))
}

/// Reads one chunk: its receipt against the planned slice, its files against the receipt's sha256, its raw records
/// and contracted lines (one file in memory at a time).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn read_chunk(
    run: &Path,
    class: &str,
    k: usize,
    n_chunks: usize,
    bounds: (usize, usize),
    listing: Option<&[String]>,
    record: &Value,
    checks: &BTreeMap<String, bool>,
    index_sha: &str,
    form: ValueForm<'_>,
) -> ChunkFound {
    read_chunk_with(run, class, k, n_chunks, bounds, listing, record, checks, index_sha, form, None).0
}

/// [`read_chunk`]; with `direct` (`Some((ghost number, unit, the run's frozen side pin))`, the `/3` path,
/// `read_chunk_direct`) also the direct reader on the bytes the receipt checks hashed, read ONCE
/// ([`read_chunk_documents`]: the completion check, the flagged-group rule, the strict journal, ONE admission per
/// document, the typed C12, the certificate, the pairing, the admission of the chunk sum). The receipt and the slice
/// are read as the base reads them; a contracted line is not given the base admission there (one admission per
/// document: the reader's). On the same hashed bytes, THE per-graph decision on raised raw flags
/// ([`crate::direct_readers::resolved_raw_flags`], with the frozen side pin). With `None`, exactly [`read_chunk`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn read_chunk_with(
    run: &Path,
    class: &str,
    k: usize,
    n_chunks: usize,
    (first_g, end_g): (usize, usize),
    listing: Option<&[String]>,
    record: &Value,
    checks: &BTreeMap<String, bool>,
    index_sha: &str,
    form: ValueForm<'_>,
    direct: Option<(u64, &str, Option<&str>)>,
) -> (ChunkFound, Option<DirectChunkFacts>) {
    let mut rc = ChunkReceipt { checks: checks.clone(), ..Default::default() };
    for f in ["formulation", "group", "work_dir", "graph_ids_sha256", "records_sha256", "contracted_sha256", "chunk_sum_sha256"] {
        if record[f].as_str().is_none() {
            rc.incomplete.push(format!("{f} {}", record[f]));
        }
    }
    for f in ["chunk", "chunks", "first", "end", "graphs"] {
        if record[f].as_u64().is_none() {
            rc.incomplete.push(format!("{f} {}", record[f]));
        }
    }
    let mut ne = |what: String| rc.not_slice.push(what);
    if record["formulation"].as_str().is_some_and(|f| f != crate::multiplet::FORMULATION) {
        ne(format!("formulation {}", record["formulation"]));
    }
    if record["group"].as_str().is_some_and(|g| g != class) {
        ne(format!("group {}", record["group"]));
    }
    for (f, want) in [("chunk", k), ("chunks", n_chunks), ("first", first_g), ("end", end_g), ("graphs", end_g - first_g)] {
        if let Some(v) = record[f].as_u64()
            && v as usize != want
        {
            ne(format!("{f} {v} (planned {want})"));
        }
    }
    match listing.and_then(|l| l.get(first_g..end_g)) {
        Some(slice) => {
            let ids_sha = sha256_hex(slice.join("\n").as_bytes());
            if record["graph_ids_sha256"].as_str().is_some_and(|s| s != ids_sha) {
                ne("graph_ids_sha256 is not that of the listing's slice".into());
            }
            rc.slice = slice.to_vec();
        }
        None => ne(format!("the listing does not cover the planned slice {first_g}..{end_g}")),
    }
    let work_rel = record["work_dir"].as_str().unwrap_or("");
    let prefix = format!("work/{class}/c{k}-");
    let wp = Path::new(work_rel);
    if !work_rel.starts_with(&prefix)
        || wp.is_absolute()
        || wp.components().any(|c| !matches!(c, std::path::Component::Normal(_)))
        || work_rel.matches('/').count() != 2
    {
        rc.not_slice.push(format!("work_dir {work_rel:?} is not a directory of chunk {k} of the class"));
    }
    let work = run.join(work_rel);
    let file = |name: &str, key: &str, refusal: &'static str, rc: &mut ChunkReceipt| -> Option<Vec<u8>> {
        match std::fs::read(work.join(name)) {
            Ok(b) => {
                if record[key].as_str().is_some_and(|want| sha256_hex(&b) != want) {
                    rc.changed.push((refusal, format!("{name} is not the file its receipt hashed (sha256)")));
                }
                Some(b)
            }
            Err(e) => {
                rc.changed.push((refusal, format!("{name} cannot be read: {e}")));
                None
            }
        }
    };
    // The format check: every record read here whose explicit format value is not the base's tagged
    // one
    let mut foreign = Vec::new();
    let records_bytes = file("records.jsonl", "records_sha256", "RecordsChanged", &mut rc);
    let raw: Vec<RawFacts> = match &records_bytes {
        Some(bytes) => lines(bytes)
            .map(|l| match serde_json::from_slice::<RawLine>(l) {
                Ok(r) => {
                    if let Some(d) = crate::multiplet::foreign_format_bytes(crate::multiplet::RecordKind::Raw, l) {
                        foreign.push(format!("records.jsonl: raw record {}: {d}", r.id));
                    }
                    r.facts()
                }
                Err(_) => RawFacts::default(),
            })
            .collect(),
        None => Vec::new(),
    };
    // the base holds one file in memory at a time; the direct reader reads the chunk's three files together
    let records_bytes = records_bytes.filter(|_| direct.is_some());
    let contracted_bytes = file("contracted.jsonl", "contracted_sha256", "ContractedChanged", &mut rc);
    let contracted: Vec<ContractedFacts> = match &contracted_bytes {
        Some(bytes) => lines(bytes)
            .map(|l| match serde_json::from_slice::<Value>(l) {
                Ok(v) => {
                    if let Some(d) = crate::multiplet::foreign_format_bytes(crate::multiplet::RecordKind::Contracted, l) {
                        foreign.push(format!("contracted.jsonl: contracted line {}: {d}", v["id"]));
                    }
                    if direct.is_some() {
                        ContractedFacts::admitted_direct(&v, index_sha)
                    } else {
                        ContractedFacts::admitted(&v, index_sha, form)
                    }
                }
                Err(e) => ContractedFacts { refused: Some(format!("a line that is not JSON: {e}")), ..Default::default() },
            })
            .collect(),
        None => Vec::new(),
    };
    let contracted_bytes = contracted_bytes.filter(|_| direct.is_some());
    let sum_bytes = file("chunk_sum.json", "chunk_sum_sha256", "ChunkSumChanged", &mut rc);
    if let Some(bytes) = &sum_bytes
        && let Some(d) = crate::multiplet::foreign_format_bytes(crate::multiplet::RecordKind::Class, bytes)
    {
        foreign.push(format!("chunk_sum.json: {d}"));
    }
    rc.foreign = foreign;
    // an unreadable records file is the receipt check's refusal (`RecordsChanged`)
    let read_direct = direct.map(|(ghost, unit, side_pin)| match &records_bytes {
        Some(r) => {
            let mut facts = read_chunk_documents(
                ghost,
                unit,
                (&work.join("records.jsonl"), r),
                contracted_bytes.as_deref(),
                sum_bytes.as_deref(),
                form,
            );
            facts.raw_flags_resolved =
                crate::direct_readers::resolved_raw_flags(r, contracted_bytes.as_deref(), side_pin);
            facts
        }
        None => DirectChunkFacts::default(),
    });
    (ChunkFound::Values { receipt: rc, raw, contracted }, read_direct)
}

/// The frozen networks of a class (`None`: the file cannot be read).
fn read_networks(path: &Path, class: &str) -> Option<NetworkFacts> {
    let bytes = std::fs::read(path).ok()?;
    let mut n = NetworkFacts::default();
    for (i, l) in lines(&bytes).enumerate() {
        let Ok(v) = serde_json::from_slice::<Value>(l) else {
            n.invalid.push(format!("line {}: not JSON", i + 1));
            continue;
        };
        let (Some(g), Some(sha)) = (v["graph"].as_str(), v["network"]["sha256"].as_str()) else {
            n.invalid.push(format!("line {}: no graph or no network sha256", i + 1));
            continue;
        };
        if v["class"].as_str() != Some(class) {
            n.invalid.push(format!("line {} (graph {g}): of class {}", i + 1, v["class"]));
            continue;
        }
        if !v["labels"].is_array() {
            n.invalid.push(format!("line {} (graph {g}): labels {}", i + 1, v["labels"]));
            continue;
        }
        if n.sequence.last().map(String::as_str) != Some(g) {
            n.sequence.push(g.to_owned());
        }
        n.decorations.entry(g.to_owned()).or_default().push(decoration_id(&v["labels"], sha));
        let occurrences = line_occurrences(&v).map_err(|e| format!("line {}: {e}", i + 1));
        n.occurrences.entry(g.to_owned()).or_default().insert(occurrences);
    }
    n.decorations.values_mut().for_each(|d| d.sort());
    Some(n)
}

/// The flavour reading of a class under the run's LOADED model: its words (`None` for a model without a flavour
/// group), or the refusal `ClassWords` when the model refuses the class's reading (no class line in the DOT-only
/// outputs, two generation slots on a leg, an alphabet the model does not form); its files are then read in the form
/// of a model without one and the refusal fails the gate.
fn class_form(
    nets: &NetModel,
    dot_only: &Path,
    id: &str,
) -> (Option<feynkit_renorm::networks::flavour::FlavourCtx>, Option<Refusal>) {
    match crate::multiplet::class_words(nets, dot_only, id) {
        Ok(w) => (w, None),
        Err(e) => (None, Some(Refusal::new("ClassWords", Some(id), format!("{e:#}")))),
    }
}

/// A network line's `loops` and the rules of its `occurrences`, sorted (`networks.jsonl`,
/// `feynkit_renorm::networks::formats` `NETWORKS_SCHEMA`).
fn line_occurrences(v: &Value) -> std::result::Result<(u32, Vec<String>), String> {
    let loops = v["loops"].as_u64().and_then(|l| u32::try_from(l).ok()).ok_or_else(|| format!("loops {}", v["loops"]))?;
    let occurrences = v["occurrences"].as_array().ok_or_else(|| format!("occurrences {}", v["occurrences"]))?;
    let mut rules = occurrences
        .iter()
        .map(|o| o["rule"].as_str().map(str::to_owned).ok_or_else(|| format!("an occurrence's rule {}", o["rule"])))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    rules.sort();
    Ok((loops, rules))
}

/// Why a class record was not read: of another format (`UnknownRecordFormat`), or not strictly
/// (`ClassRecordMissing`, as the base).
#[derive(Debug, Clone, PartialEq)]
enum ClassRecordUnread {
    Foreign(String),
    Unreadable(String),
}

/// A class record (`Ok(None)`: none; `Err`: of another format, or it does not read strictly in the form of the loaded
/// model, `form`).
fn read_class_record_facts(
    path: &Path,
    class: &str,
    frozen: &Value,
    order: u32,
    form: ValueForm<'_>,
) -> std::result::Result<Option<ClassRecordFacts>, ClassRecordUnread> {
    let bytes = match std::fs::read(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(ClassRecordUnread::Unreadable(e.to_string())),
    };
    class_record_facts_of(&bytes, class, frozen, order, false, form).map(Some)
}

/// What the gate reads of a class record's bytes. `direct`: the `/3` path, where the direct form is the expected one
/// (no format check; the strict reader of both forms, [`ClassRecord::read_any`]); `form`: the value form of the loaded
/// model.
fn class_record_facts_of(
    bytes: &[u8],
    class: &str,
    frozen: &Value,
    order: u32,
    direct: bool,
    form: ValueForm<'_>,
) -> std::result::Result<ClassRecordFacts, ClassRecordUnread> {
    let v: Value = serde_json::from_slice(bytes).map_err(|e| ClassRecordUnread::Unreadable(format!("not JSON: {e}")))?;
    if !direct && let Some(d) = crate::multiplet::foreign_format_bytes(crate::multiplet::RecordKind::Class, bytes) {
        return Err(ClassRecordUnread::Foreign(format!("class_record.json: {d}")));
    }
    let read = if direct { ClassRecord::read_any(&v, form) } else { ClassRecord::read(&v, form) };
    let r = read.map_err(|e| ClassRecordUnread::Unreadable(e.0))?;
    let graphs: Vec<(String, Vec<String>)> = v["graphs"]
        .as_array()
        .into_iter()
        .flatten()
        .map(|g| (g["id"].as_str().unwrap_or("").to_owned(), decoration_ids(&g["decorations"]).unwrap_or_default()))
        .collect();
    Ok(ClassRecordFacts {
        sha256: sha256_hex(bytes),
        engine_commit: r.header.engine_commit.clone(),
        tool_commit: r.header.contraction_tool_commit.clone(),
        graphs,
        decorations: r.graphs.iter().map(|x| x.decorations.len()).sum(),
        unclean: r.c12.unclean as usize,
        keys: r.keys.len(),
        witness: r.c12.summary.clone(),
        header_problem: crate::multiplet::check_class_header(&r, frozen, class, order).err().map(|e| format!("{e:#}")),
    })
}

/// The arguments of the gate (module documentation).
#[derive(Debug, Clone)]
pub struct GateArgs {
    pub run: PathBuf,
    pub sealed: Sealed,
    pub frozen: PathBuf,
    pub dot_only_list: PathBuf,
    pub expect: Expect,
    pub attempt: String,
}

/// What the scan of the phase gives the classes: the unit outcomes and the source files they were read from.
struct Outcomes<'a> {
    scan: Option<&'a DriverScan>,
    quarantined: BTreeSet<String>,
}

impl Outcomes<'_> {
    /// The unit's current outcome as the driver gathered it, read in full from its verified result file.
    fn get(&self, unit: &str) -> std::result::Result<Option<UnitOutcome>, String> {
        let Some(ds) = self.scan else { return Ok(None) };
        if self.quarantined.contains(unit) {
            return Err("quarantined by a current mark: the driver excludes it".into());
        }
        let Some((_, lite)) = ds.gathered.units.get(unit) else { return Ok(None) };
        let Some((path, sha)) = ds.gathered.sources.get(unit) else {
            return Ok(Some(lite.outcome.clone()));
        };
        let f = gammaloop_renorm::chunkfile::read_result(path, None)
            .map_err(|e| format!("its result file {} does not read again: {e:?}", path.display()))?;
        if &f.file_sha256 != sha {
            return Err(format!("its result file {} changed during the gate", path.display()));
        }
        f.units
            .into_iter()
            .find(|u| u.unit == unit)
            .map(|u| Some(u.outcome))
            .ok_or_else(|| format!("its result file {} does not hold it", path.display()))
    }
}

/// The two values of a verdict that name its maker and its moment and nothing of the run: `auditor_commit` and `utc`
/// (the production serializer is replayed with a pinned verdict's two values, so that its complete bytes can be
/// compared).
#[derive(Debug, Clone, PartialEq)]
pub struct VerdictMeta {
    /// `auditor_commit`: the commit this binary was built from ([`feynkit_renorm::build_identity::build_commit`]).
    pub auditor_commit: String,
    /// `utc`: `None` stamps the clock when the verdict is made ([`utc_stamp`]).
    pub utc: Option<String>,
}

impl VerdictMeta {
    /// The production values: this build's commit, the clock at the verdict.
    pub fn of_build() -> Self {
        VerdictMeta { auditor_commit: feynkit_renorm::build_identity::build_commit().to_owned(), utc: None }
    }
}

/// THE serializer of a verdict document: the bytes `groups-gate` writes (pretty JSON and one newline).
pub fn render_verdict(doc: &Value) -> Result<String> {
    Ok(serde_json::to_string_pretty(doc)? + "\n")
}

/// The fields a direct verdict (`/3`) adds to the `/2` document of the same run (module documentation): the format,
/// `scheme`, `direct_option`, `not_computed` (the typed C12 entry, never credited), `limits`, and the two
/// attestations, `null` (they are written only on a would-be pass, beside the direct closing's evidence fill, which
/// this build does not have).
pub fn direct_fields(doc: &mut Value, scheme: DirectDeclared) {
    doc["format"] = json!(DIRECT_VERDICT_FORMAT);
    doc["scheme"] = json!(DIRECT_SCHEME);
    doc["direct_option"] = json!(scheme.option.label());
    doc["not_computed"] = json!([{
        "check": C12_CHECK,
        "not_computed": C12NotComputed::DirectScheme.label(),
        "reason": C12NotComputed::DirectScheme.reason(),
    }]);
    doc["limits"] = json!(DIRECT_LIMITS);
    doc["direct_records"] = Value::Null;
    doc["direct_run_evidence"] = Value::Null;
}

/// The attestations of a would-be pass of a DIRECT run ([`crate::direct_fill::direct_fill`]'s outcome `fill`):
/// `(direct_records, direct_run_evidence)`, or `DirectEvidenceUnfilled` naming every section that cannot be filled
/// (the direct arm still fails closed). The caller computes `fill` only for a direct run with no refusal; a
/// refused run, and every run that is not direct, writes neither (`null`).
pub fn direct_attest(
    refusals: &mut Vec<Refusal>,
    fill: std::result::Result<(Value, Value), Vec<String>>,
) -> Option<(Value, Value)> {
    match fill {
        Ok(attestations) => Some(attestations),
        Err(sections) => {
            refusals.push(Refusal::new(
                "DirectEvidenceUnfilled",
                None,
                format!("the direct run evidence cannot be filled: {}", sections.join(" | ")),
            ));
            None
        }
    }
}

/// The gate on a run directory: (verdict document, passed). `Err`: the gate could not run.
pub fn gate_run(a: &GateArgs) -> Result<(Value, bool)> {
    gate_run_with(a, &VerdictMeta::of_build())
}

/// [`gate_run`] with the verdict's two values of [`VerdictMeta`] given.
pub fn gate_run_with(a: &GateArgs, meta: &VerdictMeta) -> Result<(Value, bool)> {
    let run = a.run.as_path();
    let mut refusals: Vec<Refusal> = Vec::new();
    let mut counts = Counts::default();
    let mut classes_out = Vec::new();
    let sealed_bytes = std::fs::read(&a.frozen).map_err(|e| eyre!("--frozen {}: {e}", a.frozen.display()))?;
    let list_text = std::fs::read_to_string(&a.dot_only_list)
        .map_err(|e| eyre!("--dot-only-list {}: {e}", a.dot_only_list.display()))?;
    let mut binding = (None::<String>, None::<String>, None::<String>);
    let verdict = |refusals: &[Refusal],
                   counts: &Counts,
                   classes: Vec<Value>,
                   binding: &(Option<String>, Option<String>, Option<String>),
                   scheme: Option<DirectDeclared>| {
        let mut by_name: BTreeMap<&str, usize> = BTreeMap::new();
        for r in refusals {
            *by_name.entry(r.name).or_default() += 1;
        }
        let mut doc = json!({
            "format": GATE_SCHEMA,
            "verdict": if refusals.is_empty() { "pass" } else { "refused" },
            "attempt": a.attempt,
            "run_id": run.file_name().map(|s| s.to_string_lossy().into_owned()),
            "auditor_commit": meta.auditor_commit,
            "engine_commit": a.sealed.engine_commit,
            "tool_commit": a.sealed.tool_commit,
            "plan_sha256": binding.0,
            "frozen_sha256": sha256_hex(&sealed_bytes),
            "barrier_sha256": binding.1,
            "outputs_digest": binding.2,
            "expected": {"generated": a.expect.generated, "empty": a.expect.empty, "graphs": a.expect.graphs,
                         "chunks": a.expect.chunks},
            "counted": {
                "generated": counts.classes_with_graphs, "empty": counts.classes_proved_empty,
                "graphs": counts.graphs_counted, "chunks": counts.chunks_computed,
                "graphs_planned": counts.graphs_planned, "chunks_planned": counts.chunks,
                "raw_records": counts.raw_records, "contracted_lines": counts.contracted_lines,
                "decorations": counts.decorations, "class_records": counts.class_records,
                "witnesses_computed": counts.witnesses_computed,
                "witnesses_not_applicable": counts.witnesses_not_applicable,
                "witnesses_by_outcome": counts.witnesses,
            },
            "refusals_by_name": by_name,
            "refusals_total": refusals.len(),
            "refusals": refusals.iter().take(2000).map(Refusal::to_json).collect::<Vec<_>>(),
            "rule": "the run's content against its receipts, its barrier, the frozen DOT-only \
                     outputs, the sealed identifiers and the sealed profile; refused on nothing",
            "utc": meta.utc.clone().unwrap_or_else(utc_stamp),
            "classes": classes,
        });
        if let Some(s) = scheme {
            direct_fields(&mut doc, s);
        }
        doc
    };
    if !run.join("config.toml").exists() {
        refusals.push(Refusal::new("NoRun", None, "no config.toml: not a run directory"));
        refusals.push(Refusal::new("NothingToGate", None, "the run has no class with graphs"));
        return Ok((verdict(&refusals, &counts, vec![], &binding, None), false));
    }
    let cfg = RunConfig::load(run)?;
    let inputs = cfg.resolved_inputs(run);
    // `/3` EXACTLY when the configured settings are verified against the SEALED identity (`--frozen`) and declare
    // the direct method by the engine's own type; otherwise the base `/2` path below, unchanged
    let sealed_identity: Value = serde_json::from_slice(&sealed_bytes).unwrap_or(Value::Null);
    let scheme = inputs
        .get("settings")
        .and_then(|p| direct_scheme_of_file(p, sealed_identity["settings_sha256"].as_str().unwrap_or("")));
    // On `/3`, the tally of the evidence fill and the run model of its eligibility rows
    let mut tally = scheme.map(|_| DirectTally::default());
    let load_model = || {
        let model = inputs.get("rules").ok_or_else(|| "the run has no rules (model) input".to_owned());
        model.and_then(|p| eligibility_model(p))
    };
    let fill_model = scheme.map(|_| load_model());
    let layout = Layout::new(run);
    let plan_path = inputs.get("plan").cloned().ok_or_else(|| eyre!("the run has no plan input"))?;
    let plan_bytes = std::fs::read(&plan_path).map_err(|e| eyre!("the run's plan {}: {e}", plan_path.display()))?;
    let plan: Value = serde_json::from_slice(&plan_bytes).map_err(|e| eyre!("the run's plan is not JSON: {e}"))?;
    let plan_sha = sha256_hex(&plan_bytes);
    binding.0 = Some(plan_sha.clone());
    if plan["format"].as_str() != Some(feynkit_renorm::group_plan::plan3::PLAN3_FORMAT) {
        refusals.push(Refusal::new("NotMultiplet", None, format!("plan format {}", plan["format"])));
        return Ok((verdict(&refusals, &counts, vec![], &binding, scheme), false));
    }
    // THE stage filter, read from the plan (absent: full); the gate checks exactly the classes it admits and stamps
    // the verdict with it
    let stage_scope = plan_stage_scope(&plan, &mut refusals);
    // The plan's vertex cut (absent: none), checked per graph below, and the run model that gives the rules' loop
    // orders (the evidence fill's, when it is loaded)
    let vertex_cut = plan_vertex_cut(&plan, &cfg.backend, &mut refusals);
    refusals.extend(check_worker_environment(vertex_cut, &cfg.workers));
    if let Some(t) = tally.as_mut().filter(|_| vertex_cut.is_cut()) {
        t.empty_ghost_one = Some(BTreeMap::new());
    }
    let cut_model = vertex_cut.is_cut().then(|| fill_model.clone().unwrap_or_else(load_model));
    let mut cut_checked = 0usize;
    let row_form = cfg.backend.get("row_form").and_then(|v| v.as_str()).unwrap_or("").to_owned();
    // exact integers (targeted port, guard 3): the config's order is read exactly by `config_order`; a missing,
    // mistyped or oversized order is refused by name (each was read as 2, or narrowed by `as u32`)
    let order: u32 = config_order(&cfg.backend, "groups_gate::gate_run")?;
    // THE SEALED IDENTITY: the run's frozen.json byte-equal to the sealed copy; the identifiers recomputed from the
    // files the config names (the runner = the configured worker executable, not the program that checks)
    let now = crate::multiplet::multiplet_identity_of_runner(&inputs, &row_form, || {
        let worker = cfg.workers.command.first().ok_or_else(|| eyre!("the config names no worker command"))?;
        let exe = gammaloop_renorm::driver::resolve_exe(worker)?;
        let sha = sha256_file(&exe).map_err(|e| eyre!("the runner {}: {e:#}", exe.display()))?;
        // the runner's commit is its build's: the sealed value stands, the sha256 above pins the file
        let sealed: Value = serde_json::from_slice(&sealed_bytes).unwrap_or(Value::Null);
        Ok((sha, sealed["runner_commit"].as_str().unwrap_or("").to_owned()))
    })
    // Run control's pins of the run's own config, as the back-end froze them (none: the identity as before)
    .and_then(|identity| {
        let pins = crate::multiplet::RunPins::of_backend(&cfg.backend)?;
        let identity = crate::multiplet::with_pins(identity, &pins, run)?;
        // the pre-use record checked again on the run's files and its digest recomputed (a run off the route: the
        // identity as before); a refusal is this identity's, so the gate refuses `FrozenFileChanged` naming it
        let identity = crate::multiplet::with_model_admission(identity, &inputs, &pins)?;
        // The engine switches are no file: a new identity's SEALED record is admitted again by the engine's own
        // resolvers and the run's role, then stands as sealed; an earlier identity records none (as before)
        crate::multiplet::with_recorded_switches(identity, &sealed_identity, &pins)
    })
    .map_err(|e| format!("{e:#}"));
    let run_frozen = std::fs::read(frozen_path(run)).ok();
    refusals.extend(check_frozen_identity(run_frozen.as_deref(), &sealed_bytes, &now, &a.sealed));
    let sealed_frozen: Value = serde_json::from_slice(&sealed_bytes).unwrap_or(Value::Null);
    let index_sha = sealed_frozen["index_model_sha256"].as_str().unwrap_or("").to_owned();
    // The fill admits only erasures of the SEALED pinned side file
    if let Some(t) = tally.as_mut() {
        t.second_verdicts_sha256 = sealed_frozen["second_verdicts_sha256"].as_str().map(str::to_owned);
        // A run frozen with a seed states it in its evidence (replayed_from)
        t.replayed_from = sealed_frozen["seed_source"]["run_dir"].as_str().map(|source_run| {
            feynkit_renorm::mu_ladder::binding::ReplayedFrom {
                source_run: source_run.to_owned(),
                engine_commit: sealed_frozen["engine_commit"].as_str().unwrap_or_default().to_owned(),
            }
        });
    }
    // THE DOT-ONLY OUTPUTS: exactly the sealed inventory
    let dot_only = match inputs.get("dot_only").and_then(|p| p.parent().map(Path::to_path_buf)) {
        Some(d) => d,
        None => return Err(eyre!("the run has no dot_only input")),
    };
    refusals.extend(check_dot_only_inventory(&list_text, &dot_only));
    // THE LOADED MODEL decides the form of every contracted line and class record read here: never the files
    let nets = match inputs.get("rules").map(std::fs::read_to_string) {
        Some(Ok(text)) => NetModel::from_text(&text).map_err(|e| eyre!("REFUSED [{}] the run's model: {}", e.name, e.detail))?,
        _ => return Err(eyre!("the run's model (input rules) is not readable")),
    };
    // THE RECONSTRUCTION MONITOR: read only, it flags and reports; it refuses only when it cannot read
    let (monitor, monitor_refusals) = check_reconstruction(&dot_only, &nets);
    refusals.extend(monitor_refusals);
    // THE SELECTION
    let plan_ids: Vec<String> =
        plan["groups"].as_array().into_iter().flatten().filter_map(|g| g["id"].as_str().map(str::to_owned)).collect();
    let (sel_refusals, selection) = check_selection(cfg.backend.get("groups"), &plan_ids);
    refusals.extend(sel_refusals);
    // THE DRIVER'S OWN SCAN the gate's one projection: its scan and its status document take it
    let science = crate::groups_status::run_projection(&cfg)?;
    let ds = match driver_scan(run, &cfg, &science) {
        Ok(Some(ds)) => Some(ds),
        Ok(None) => {
            refusals.push(Refusal::new("PhaseIncomplete", None, "the phase has no manifest (never planned)"));
            None
        }
        Err(e) => {
            refusals.push(Refusal::new("PhaseIncomplete", None, format!("the driver's scan cannot be made: {e:#}")));
            None
        }
    };
    if let Some(ds) = &ds {
        let mut problems = build_record_problems(&ds.build, &ds.proof, &ds.build_id, &science.sha256);
        match cfg.workers.command.first().map(|w| gammaloop_renorm::driver::resolve_exe(w)) {
            Some(Ok(exe)) => match gammaloop_renorm::fsutil::exe_digest(&exe) {
                Ok(d) if d == ds.proof.exe_sha256 => {}
                Ok(d) => problems.push(format!(
                    "the configured worker {} has the digest {d}, build.json's results were computed by {}",
                    exe.display(),
                    ds.proof.exe_sha256
                )),
                Err(e) => problems.push(format!("the configured worker {}: {e:#}", exe.display())),
            },
            Some(Err(e)) => problems.push(format!("the configured worker: {e:#}")),
            None => problems.push("the config names no worker command".to_owned()),
        }
        refusals.extend(check_scan(&ScanFacts {
            build_recorded: ds.build_recorded,
            build_problems: problems,
            complete: ds.scan.complete,
            remaining: ds.scan.items.iter().map(|i| i.id.clone()).collect(),
            corrupt: ds.scan.corrupt.iter().map(|p| p.display().to_string()).collect(),
            quarantined: ds.scan.quarantined.iter().map(|(u, m)| (u.clone(), m.reason.clone())).collect(),
            second_deliveries: ds.gathered.second_deliveries.iter().map(|s| s.unit.clone()).collect(),
        }));
    }
    let outcomes = Outcomes {
        scan: ds.as_ref(),
        quarantined: ds.as_ref().map(|d| d.scan.quarantined.keys().cloned().collect()).unwrap_or_default(),
    };
    // THE BARRIER: the record's bytes read once (their sha256 is the verdict's binding)
    let merged = layout.merged_dir(PHASE);
    let rec_path = merged.join("barrier.json");
    let rec: std::result::Result<Option<BarrierRecord>, String> = match std::fs::read(&rec_path) {
        Ok(b) => {
            binding.1 = Some(sha256_hex(&b));
            barrier_record_from_bytes(&rec_path, &b).map(Some)
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(e.to_string()),
    };
    let side_plan = layout.phase_dir(PHASE).join("plan.json");
    let side_key = side_plan.strip_prefix(run).map(|p| p.display().to_string()).unwrap_or_default();
    let of_this_plan = rec.as_ref().ok().and_then(Option::as_ref).is_some_and(|r| {
        let recorded = r.side_files.as_ref().and_then(|m| m.get(&side_key));
        r.phase == PHASE && recorded.is_some() && recorded.cloned() == sha256_file(&side_plan).ok()
    });
    let files_changed = rec.as_ref().ok().and_then(Option::as_ref).and_then(|r| barrier_files_changed(run, &merged, r));
    refusals.extend(check_barrier(
        &rec,
        of_this_plan,
        ds.as_ref().map(|d| (d.state_hash.as_str(), &d.shas)),
        files_changed.as_deref(),
    ));
    let barrier_passed = matches!(&rec, Ok(Some(r)) if r.passed()) && of_this_plan;
    // the summary, the status file and the status computed now
    let summary_doc: Option<Value> =
        std::fs::read(merged.join("outputs").join("groups.json")).ok().and_then(|b| serde_json::from_slice(&b).ok());
    let summary: BTreeMap<String, Value> = summary_doc
        .as_ref()
        .map(|v| {
            v["groups"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|e| Some((e["id"].as_str()?.to_owned(), e.clone())))
                .collect()
        })
        .unwrap_or_default();
    let status_file: Option<Value> = std::fs::read(run.join("status.json")).ok().and_then(|b| serde_json::from_slice(&b).ok());
    let status_now = status_document(
        &StatusInputs {
            plan: &plan_path,
            run: Some(run),
            run_id: "gate",
            engine: None,
            model: None,
            config: Some((&cfg, &science)),
        },
        &mut ShaCache::default(),
    )?;
    let entries = |d: Option<&Value>| -> BTreeMap<String, Value> {
        d.and_then(|d| d["groups"].as_array())
            .into_iter()
            .flatten()
            .filter_map(|g| Some((g["id"].as_str()?.to_owned(), g.clone())))
            .collect()
    };
    let status_entries = entries(status_file.as_ref());
    let max_chunk = plan["chunk_rule"]["max_graphs_per_chunk"].as_u64().unwrap_or(0) as usize;
    let classes_dir = merged.join("outputs").join("classes");
    let mut run_ids = BTreeSet::new();
    let mut run_list: Vec<String> = Vec::new();
    let mut generated_ids: BTreeSet<String> = BTreeSet::new();
    let mut digest_lines: Vec<(String, Option<String>)> = Vec::new();
    // the `/3` path: the documents whose typed C12 entry the direct readers verified
    let mut c12_verified = 0usize;
    for g in plan["groups"].as_array().into_iter().flatten() {
        let id = g["id"].as_str().unwrap_or("").to_owned();
        let selected = selection.as_ref().is_some_and(|s| s.contains(&id));
        match stage_admits(stage_scope, &id, &g["stage"], selected) {
            Ok(true) => {}
            Ok(false) => continue,
            Err(r) => {
                refusals.push(r);
                continue;
            }
        }
        if selection.as_ref().is_some_and(|s| !s.contains(&id)) {
            continue;
        }
        run_ids.insert(id.clone());
        run_list.push(id.clone());
        let status = g["status"].as_str().unwrap_or("").to_owned();
        let total = g["graphs"]["total"].as_u64().map(|n| n as usize);
        let generated_class = status == "generated";
        let bounds = if generated_class && max_chunk > 0 { chunk_bounds(total.unwrap_or(0), max_chunk) } else { vec![] };
        let (mut generated, mut listing_invalid) = (None, Vec::new());
        let mut networks = None;
        let mut chunks = Vec::new();
        let mut class_record = None;
        let words = if generated_class {
            let (w, r) = class_form(&nets, &dot_only, &id);
            refusals.extend(r);
            w
        } else {
            None
        };
        // exact integers (targeted port, guard 3): a group without a non-negative integer ghost number is refused
        // by name (it was read as 0, and a ghost-1 class then read by the ghost-0 rules)
        let ghost = plan_ghost_number(g, &id, &mut refusals);
        let (mut direct_chunks, mut direct_record): (Vec<Option<DirectChunkFacts>>, Option<DirectClassRecordFacts>) =
            (Vec::new(), None);
        // the class's own external space (a direct run under a vertex cut)
        let space = match space_of_class(vertex_cut, scheme.is_some(), ghost) {
            Ok(space) => space,
            Err(e) => {
                refusals.push(Refusal::new(EXTERNAL_SPACE_NOT_THE_CLASS, Some(&id), format!("{e:#}")));
                None
            }
        };
        if let (Some(empty), 1, false) = (tally.as_mut().and_then(|t| t.empty_ghost_one.as_mut()), ghost, generated_class) {
            empty.insert(id.clone(), status == "proved empty");
        }
        if generated_class {
            generated_ids.insert(id.clone());
            let listing: Option<Value> =
                std::fs::read(run.join("dots").join(&id).join("graphs.json")).ok().and_then(|b| serde_json::from_slice(&b).ok());
            if let Some(ids) = listing.as_ref().and_then(|v| v["ids"].as_array()) {
                let mut seen = BTreeSet::new();
                let mut list = Vec::new();
                for x in ids {
                    match x.as_str() {
                        Some(s) => {
                            if !seen.insert(s.to_owned()) {
                                listing_invalid.push(format!("{s} (repeated)"));
                            }
                            list.push(s.to_owned());
                        }
                        None => listing_invalid.push(format!("{x} (not a string)")),
                    }
                }
                generated = Some(list);
            }
            networks = read_networks(&dot_only.join(&id).join("networks.jsonl"), &id);
            if let Some(m) = &cut_model {
                let (passed, r) = check_vertex_cut(vertex_cut, order, &id, ghost, total, networks.as_ref(), m);
                cut_checked += passed;
                refusals.extend(r);
            }
            for (k, b) in bounds.iter().enumerate() {
                let unit = unit_id(&id, k);
                let (found, read_direct) = match outcomes.get(&unit) {
                    Err(why) => (ChunkFound::NotValues(why), None),
                    Ok(None) => (ChunkFound::Missing, None),
                    Ok(Some(UnitOutcome::Values { record, checks, .. })) => read_chunk_with(
                        run,
                        &id,
                        k,
                        bounds.len(),
                        *b,
                        generated.as_deref(),
                        &record,
                        &checks,
                        &index_sha,
                        value_form(&words),
                        scheme.map(|_| (ghost, unit.as_str(), sealed_frozen["second_verdicts_sha256"].as_str())),
                    ),
                };
                chunks.push(found);
                direct_chunks.push(read_direct);
            }
            if let (Some(t), Some(m)) = (tally.as_mut(), fill_model.as_ref()) {
                t.add_chunks(&id, ghost, &direct_chunks);
                t.add_rows(&id, ghost, networks.as_ref(), m, order);
            }
            let rec_path = classes_dir.join(&id).join("class_record.json");
            let read = if scheme.is_some() {
                // the `/3` path: the class record's bytes read ONCE, for its facts and for the direct reader, with the
                // join of the stamps of the gate's OWN admitted chunks
                match std::fs::read(&rec_path) {
                    Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
                    Err(e) => Err(ClassRecordUnread::Unreadable(e.to_string())),
                    Ok(bytes) => {
                        let members: Vec<DirectStamp> =
                            direct_chunks.iter().flatten().flat_map(|f| f.stamps.iter().cloned()).collect();
                        // the graphs that those chunks count as cleaned; a graph in two chunks is refused with their slices
                        let cleaned = direct_chunks.iter().flatten().flat_map(|f| f.cleaned.iter().cloned()).collect();
                        direct_record =
                            Some(read_class_record_document(&id, &bytes, &members, &cleaned, value_form(&words)));
                        class_record_facts_of(&bytes, &id, &sealed_frozen, order, true, value_form(&words)).map(Some)
                    }
                }
            } else {
                read_class_record_facts(&rec_path, &id, &sealed_frozen, order, value_form(&words))
            };
            if let Some(space) = space {
                refusals.extend(check_external_space(space, &id, &direct_chunks, direct_record.as_ref()));
            }
            match read {
                Ok(r) => class_record = r,
                Err(ClassRecordUnread::Unreadable(e)) => {
                    refusals.push(Refusal::new("ClassRecordMissing", Some(&id), format!("not read: {e}")))
                }
                Err(ClassRecordUnread::Foreign(d)) => {
                    refusals.push(Refusal::new("UnknownRecordFormat", Some(&id), format!("not read: {d}")))
                }
            }
            digest_lines.push((id.clone(), sha256_file(&rec_path).ok()));
        }
        let facts = ClassFacts {
            id: id.clone(),
            status,
            total,
            ghost_number: ghost,
            chunks_planned: bounds.len(),
            chunks,
            generated,
            listing_invalid,
            networks,
            class_record,
            summary: summary.get(&id).cloned(),
            status_entry: status_entries.get(&id).cloned(),
        };
        let direct_facts = scheme.map(|_| DirectClassFacts { chunks: direct_chunks, class_record: direct_record });
        c12_verified += direct_facts.as_ref().map_or(0, DirectClassFacts::c12_verified);
        let before = counts.clone();
        let mine = check_class_with(&facts, &a.sealed, &mut counts, direct_facts.as_ref());
        classes_out.push(json!({
            "id": id, "status": facts.status, "graphs_planned": total, "chunks": facts.chunks_planned,
            "raw_records": counts.raw_records - before.raw_records,
            "contracted_lines": counts.contracted_lines - before.contracted_lines,
            "decorations": counts.decorations - before.decorations,
            "witnesses_computed": counts.witnesses_computed - before.witnesses_computed,
            "class_record_sha256": facts.class_record.as_ref().map(|r| r.sha256.clone()),
            "refusals": mine.iter().map(|r| r.name).collect::<BTreeSet<_>>(),
        }));
        refusals.extend(mine);
    }
    binding.2 = Some(outputs_digest_of(&digest_lines));
    // no class directory outside the expected classes with graphs
    let dirs: Vec<String> = std::fs::read_dir(&classes_dir)
        .map(|rd| rd.flatten().map(|e| e.file_name().to_string_lossy().into_owned()).collect())
        .unwrap_or_default();
    refusals.extend(check_class_dirs(&dirs, &generated_ids));
    refusals.extend(check_totals(summary_doc.as_ref(), status_file.as_ref(), &run_list, &counts));
    let summary_ids: BTreeSet<String> = summary.keys().cloned().collect();
    let barrier = if barrier_passed { BarrierState::Passed } else { BarrierState::Stale };
    refusals.extend(check_run(&counts, &barrier, &summary_ids, &run_ids, status_file.as_ref(), &status_now, &plan_sha));
    refusals.extend(check_expected(&a.expect, &counts));
    let run_id = run.file_name().map(|s| s.to_string_lossy().into_owned());
    let attestations = match (scheme, tally.as_ref()) {
        (Some(s), Some(t)) if refusals.is_empty() => {
            let sources = FillSources {
                option: s.option,
                run_id: run_id.as_deref(),
                binding: &binding,
                graphs_planned: counts.graphs_planned as u64,
                graphs_counted: counts.graphs_counted as u64,
                publication: inputs.get("settings").and_then(|p| {
                    direct_publication_manifest_of_file(p, sealed_identity["settings_sha256"].as_str().unwrap_or(""))
                }),
            };
            direct_attest(&mut refusals, direct_fill(&sources, t))
        }
        _ => None,
    };
    let passed = refusals.is_empty();
    let mut v = verdict(&refusals, &counts, classes_out, &binding, scheme);
    stage_scope.stamp(&mut v);
    if vertex_cut.is_cut() {
        vertex_cut.stamp(&mut v);
        v["vertex_cut_graphs_checked"] = json!(cut_checked);
    }
    if let Some((records, evidence)) = attestations {
        v["direct_records"] = records;
        v["direct_run_evidence"] = evidence;
    }
    v["reconstruction_monitor"] = monitor;
    // the `/3` path: the typed C12 entry counts the documents whose entry the direct readers verified
    if scheme.is_some()
        && let Some(entry) = v["not_computed"].get_mut(0)
    {
        entry["documents"] = json!(c12_verified);
    }
    Ok((v, passed))
}

/// THE RECONSTRUCTION MONITOR of the gate ([`crate::recon_monitor`]): its report on the run's DOT-only outputs
/// (the verdict's member `reconstruction_monitor`; its flags are printed on stderr and do not refuse), or
/// `ReconstructionMonitor` when it cannot read them (fail closed: never a verdict without the monitor).
pub fn check_reconstruction(dot_only: &Path, nets: &NetModel) -> (Value, Vec<Refusal>) {
    match crate::recon_monitor::monitor_in(dot_only, Some(nets)) {
        Ok(m) => {
            let flags = m["flags"].as_array().cloned().unwrap_or_default();
            if !flags.is_empty() {
                let _ = writeln!(
                    std::io::stderr(),
                    "groups-gate: reconstruction monitor FLAGS {flags:?}: projections by primes {}, basis calls whose \
                     primes are not recorded {}",
                    m["projections"]["by_primes"],
                    m["basis"]["calls_primes_not_recorded"]
                );
            }
            (m, Vec::new())
        }
        Err(e) => (
            json!({"error": format!("{e:#}")}),
            vec![Refusal::new("ReconstructionMonitor", None, format!("the DOT-only outputs: {e:#}"))],
        ),
    }
}

/// The options of `groups-gate`, each with a value.
const OPTIONS: [&str; 12] = [
    "--run",
    "--out",
    "--engine-commit",
    "--tool-commit",
    "--frozen",
    "--dot-only-list",
    "--expect-generated",
    "--expect-empty",
    "--expect-graphs",
    "--expect-chunks",
    "--attempt",
    "--help",
];

/// The arguments after `--out` was read and the old verdict removed (module documentation).
pub fn parse_args(args: &[String]) -> Result<GateArgs> {
    let mut i = 0;
    let mut seen = BTreeSet::new();
    while i < args.len() {
        let a = &args[i];
        if !OPTIONS.contains(&a.as_str()) || a == "--help" {
            return Err(eyre!("groups-gate: unknown option or stray argument {a:?} (refused)"));
        }
        if !seen.insert(a.clone()) {
            return Err(eyre!("groups-gate: {a} given twice (refused)"));
        }
        if args.get(i + 1).is_none_or(|v| v.starts_with("--")) {
            return Err(eyre!("groups-gate: {a} needs a value (refused)"));
        }
        i += 2;
    }
    let req = |k: &str| arg(args, k).filter(|v| !v.is_empty()).ok_or_else(|| eyre!("groups-gate: {k} is required"));
    let num = |k: &str| -> Result<usize> {
        let v = req(k)?;
        v.parse::<usize>().map_err(|_| eyre!("groups-gate: {k} {v:?} is not a non-negative integer"))
    };
    Ok(GateArgs {
        run: PathBuf::from(req("--run")?),
        sealed: Sealed { engine_commit: req("--engine-commit")?, tool_commit: req("--tool-commit")? },
        frozen: PathBuf::from(req("--frozen")?),
        dot_only_list: PathBuf::from(req("--dot-only-list")?),
        expect: Expect {
            generated: num("--expect-generated")?,
            empty: num("--expect-empty")?,
            graphs: num("--expect-graphs")?,
            chunks: num("--expect-chunks")?,
        },
        attempt: req("--attempt")?,
    })
}

/// `groups-gate` (module documentation). `Ok(code)`: 0 pass, 2 refused; `Err`: could not run (exit 1).
pub fn gate_main(args: &[String]) -> Result<i32> {
    if args.iter().any(|a| a == "--help" || a == "-h") {
        diag(&usage());
        return Ok(0);
    }
    // the old verdict goes FIRST, before any other argument or the run is read (an attempt whose gate cannot
    // start leaves no pass)
    let out = PathBuf::from(arg(args, "--out").filter(|o| !o.is_empty() && !o.starts_with("--")).ok_or_else(|| eyre!("groups-gate: --out is required"))?);
    match std::fs::remove_file(&out) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
        Err(e) => return Err(eyre!("removing the old verdict {}: {e}", out.display())),
    }
    let a = parse_args(args)?;
    // a panic inside the gate is an error (exit 1, no verdict), never an exit after a pass
    let (doc, passed) = match std::panic::catch_unwind(|| gate_run(&a)) {
        Ok(r) => r?,
        Err(_) => return Err(eyre!("groups-gate: the gate stopped on an internal error (no verdict)")),
    };
    let text = render_verdict(&doc)?;
    diag(&format!(
        "groups-gate: {} ({} refusals: {}) attempt {}",
        doc["verdict"].as_str().unwrap_or(""),
        doc["refusals_total"],
        doc["refusals_by_name"],
        a.attempt
    ));
    // the verdict LAST: written to a temporary file and renamed into place; nothing after it can fail
    write_atomic(&out, text.as_bytes())?;
    Ok(if passed { 0 } else { 2 })
}

/// The groups config's `[backend] order`, read exactly: the ONE reader of the gate and of `groups-dots`
/// (`groups_status::dots_main`). A config that names no order, an order that is not an integer and an order beyond
/// `u32` are refused by name (each was read as 2 or narrowed by `as u32`), each an
/// [`feynkit_renorm::exact_int::ExactIntError`] at `site`.
pub(crate) fn config_order(backend: &toml::Table, site: &'static str) -> Result<u32> {
    let refuse = |reason: &str, operand: &dyn std::fmt::Display| {
        eyre::Report::new(feynkit_renorm::exact_int::ExactIntError::new(site, reason, operand))
    };
    match backend.get("order") {
        None => Err(refuse("the config names no order", &"[backend] order")),
        Some(v) => {
            let n = v.as_integer().ok_or_else(|| refuse("the config's order is not an integer", v))?;
            Ok(feynkit_renorm::exact_int::narrow(site, "the config's order", n)?)
        }
    }
}

/// The ghost number of a plan group: a group without a non-negative integer ghost number (read as 0 before) is
/// refused by name (`PlanGhostNumber`, with the refusal text of `feynkit_renorm::exact_int`); the 0 returned then is
/// never part of a passing verdict.
fn plan_ghost_number(g: &Value, id: &str, refusals: &mut Vec<Refusal>) -> u64 {
    match g["ghost_number"].as_u64() {
        Some(n) => n,
        None => {
            refusals.push(Refusal::new(
                "PlanGhostNumber",
                Some(id),
                feynkit_renorm::exact_int::ExactIntError::new(
                    "groups_gate::plan_ghost_number",
                    "a plan group without a non-negative integer ghost number",
                    &g["ghost_number"],
                )
                .to_string(),
            ));
            0
        }
    }
}

#[cfg(test)]
#[path = "groups_gate_tests.rs"]
mod tests;
