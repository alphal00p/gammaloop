//! What a campaign says about itself, bound to its gate verdict: the join takes no statement from its caller.
//!
//! The verdict states the digests of the plan and of the run's frozen identity; the frozen identity states the digests
//! of the model, the rank table, the settings, the class bases and the frozen networks, and the engine and the
//! contraction tool that made the values. A file that is not the one named there is refused, so every check of the join
//! is about the run the gate passed.

use std::collections::BTreeMap;

use serde_json::{Value, json};

use super::{Engine, Run};
use crate::direct_verdict::{DirectOutcome, DirectVerdict};
use crate::group_graphs::sha256_hex;
use crate::group_plan::plan3::Plan3;
use crate::run_class_verdict::class_records;

/// The refusal of a file the run's verdict does not lead to, or of a run that did not pass its gate.
pub const JOIN_INPUT_NOT_BOUND: &str = "JoinInputNotBound";

/// The files of one campaign, as bytes.
#[derive(Clone, Copy, Debug)]
pub struct Files<'a> {
    /// The gate verdict.
    pub verdict: &'a [u8],
    /// The run's frozen identity (`frozen.json`).
    pub frozen: &'a [u8],
    /// The plan `/3`.
    pub plan: &'a [u8],
    /// The run model.
    pub model: &'a [u8],
    /// The rank table.
    pub rank_table: &'a [u8],
    /// The settings file.
    pub settings: &'a [u8],
    /// `class_bases.jsonl`.
    pub class_bases: &'a [u8],
}

/// One campaign whose files are those of its verdict.
#[derive(Clone, Debug)]
pub struct Bound {
    /// Settings and engine.
    pub run: Run,
    /// The plan.
    pub plan: Plan3,
    /// sha256 by name: `verdict`, `plan`, `model`, `rank_table`, `settings`, `class_bases`, `graphs` (the manifest of the
    /// frozen networks, which the caller checks against the files it reads). Those of a campaign of packs: [`super::packs`].
    pub sha256: BTreeMap<&'static str, String>,
    /// By class with graphs the sha256 of its class record, as the verdict states it.
    pub class_records: BTreeMap<String, String>,
}

/// Binds the files of the campaign `side` (module documentation).
///
/// # Errors
///
/// [`JOIN_INPUT_NOT_BOUND`], naming the file or the statement.
pub fn bind(side: &str, f: &Files) -> Result<Bound, String> {
    let no = |t: String| format!("{JOIN_INPUT_NOT_BOUND}: {side}: {t} (refused)");
    let json_of = |bytes: &[u8], what: &str| {
        serde_json::from_slice::<Value>(bytes).map_err(|e| no(format!("the {what} is not JSON: {e}")))
    };
    let admitted = DirectVerdict::admit(f.verdict, None).map_err(|e| no(e.to_string()))?;
    if admitted.outcome != DirectOutcome::Pass {
        return Err(no("the gate did not pass the run".into()));
    }
    let (verdict, frozen) = (json_of(f.verdict, "verdict")?, json_of(f.frozen, "frozen identity")?);
    let stated = |doc: &Value, key: &str| {
        doc[key].as_str().filter(|s| !s.is_empty()).map(str::to_owned).ok_or_else(|| no(format!("no {key} is stated")))
    };
    let mut sha256 = BTreeMap::from([("verdict", sha256_hex(f.verdict))]);
    for (name, bytes, doc, key) in [
        ("frozen", f.frozen, &verdict, "frozen_sha256"),
        ("plan", f.plan, &verdict, "plan_sha256"),
        ("plan", f.plan, &frozen, "plan_sha256"),
        ("model", f.model, &frozen, "model_sha256"),
        ("rank_table", f.rank_table, &frozen, "rank_table_sha256"),
        ("settings", f.settings, &frozen, "settings_sha256"),
        ("class_bases", f.class_bases, &frozen, "dot_only_class_bases_sha256"),
    ] {
        let (have, want) = (sha256_hex(bytes), stated(doc, key)?);
        if have != want {
            return Err(no(format!("the file given as {name} has sha256 {have}, the run states {key} {want}")));
        }
        sha256.insert(name, have);
    }
    // the frozen identity stands behind the verdict; the document names the verdict
    sha256.remove("frozen");
    sha256.insert("graphs", stated(&frozen, "dot_only_manifest_sha256")?);

    let text = std::str::from_utf8(f.plan).map_err(|e| no(format!("the plan: {e}")))?;
    let plan = Plan3::read_with_cut(text).map_err(|e| no(format!("the plan: {}", e.0)))?;
    let space = &verdict["direct_run_evidence"]["ghost_one_external_space"];
    let settings = [
        ("settings_sha256", json!(sha256["settings"])),
        ("row_form", json!(stated(&frozen, "row_form")?)),
        ("external_space", json!(space.as_str().ok_or_else(|| no("no external space is stated".into()))?)),
        ("direct_option", json!(admitted.option.label())),
        ("port_model", json!(plan.header.port_model)),
        ("order", json!(plan.header.order)),
        ("stage_scope", json!(plan.header.stage_scope.label())),
    ];
    let engine = Engine {
        engine_commit: stated(&frozen, "engine_commit")?,
        engine_sha256: stated(&frozen, "engine_sha256")?,
        contraction_tool_commit: stated(&frozen, "contraction_tool_commit")?,
        contraction_tool_sha256: stated(&frozen, "contraction_tool_sha256")?,
    };
    let settings = settings.into_iter().map(|(k, v)| (k.to_owned(), v)).collect();
    let class_records = class_records(&verdict).map_err(no)?;
    Ok(Bound { run: Run { engine, settings }, plan, sha256, class_records })
}
