//! Synthetic hash chains for the binding tests.
//!
//! [`run`]: a gate verdict (`pass`, no refusal) stating the plan's digest and each generated class's record digest,
//! and the records in a records directory (`<dir>/<id>/class_record.json`). [`index_run`]: an order-1 merged outputs
//! index (the rehearsal) and its records. Nothing else: the entry reads nothing else of a run.

#![allow(dead_code)]

use std::path::PathBuf;

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::mu_ladder::binding::{BindingInput, VerifiedBinding};
use serde_json::{Value, json};

pub const IDS: [&str; 2] = ["B_B", "B_gh_B"];
pub const PLAN: &[u8] = br#"{"plan": "synthetic"}"#;

/// The digest of the synthetic plan (what the verdict states, and what a caller passes as the plan read).
pub fn plan_sha() -> String {
    sha256_hex(PLAN)
}

pub struct Run {
    /// The records' directory (`<dir>/<id>/class_record.json`).
    pub dir: PathBuf,
    /// The binding's bytes (the verdict, or the order-1 index).
    pub binding: Vec<u8>,
    pub records: Vec<(String, String)>,
}

pub fn record(id: &str, order: u32) -> String {
    json!({"header": {"class": id, "order": order}, "keys": []}).to_string()
}

/// The verdict: `pass`, no refusal, the plan's digest, a row per class (two generated, one proved empty).
pub fn verdict_doc() -> Value {
    let mut classes: Vec<Value> = IDS
        .iter()
        .map(|id| json!({"id": id, "status": "generated", "class_record_sha256": sha256_hex(record(id, 2).as_bytes())}))
        .collect();
    classes
        .push(json!({"id": "gh_B_src_B", "status": "proved empty", "class_record_sha256": null}));
    json!({"format": "gamma5-groups-gate-verdict/2", "verdict": "pass", "attempt": "2", "run_id": "run",
        "plan_sha256": plan_sha(), "frozen_sha256": "0".repeat(64),
        "refusals": [], "refusals_by_name": {}, "refusals_total": 0, "classes": classes})
}

fn fresh(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("order_entry_chain_{}_{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn write_records(dir: &PathBuf, order: u32) -> Vec<(String, String)> {
    let mut records = Vec::new();
    for id in IDS {
        let text = record(id, order);
        let f = dir.join(id).join("class_record.json");
        std::fs::create_dir_all(f.parent().unwrap()).unwrap();
        std::fs::write(&f, &text).unwrap();
        records.push((f.display().to_string(), text));
    }
    records
}

/// A two-loop chain: the verdict (as bytes) and its records.
pub fn run(name: &str) -> Run {
    let dir = fresh(name);
    let records = write_records(&dir, 2);
    let binding = serde_json::to_vec(&verdict_doc()).unwrap();
    Run {
        dir,
        binding,
        records,
    }
}

/// An order-1 chain: the merged outputs index (as bytes) and its records (header order 1).
pub fn index_run(name: &str) -> Run {
    let dir = fresh(&format!("index_{name}"));
    let records = write_records(&dir, 1);
    let mut groups: Vec<Value> = IDS
        .iter()
        .map(
            |id| json!({"id": id, "state": "done", "sha256": sha256_hex(record(id, 1).as_bytes())}),
        )
        .collect();
    groups.push(json!({"id": "gh_B_src_B", "state": "proved_empty", "sha256": null}));
    let binding = serde_json::to_vec(
        &json!({"done": 2, "failed": 0, "partial": 0, "formulation": "multiplet",
        "proved_empty": 1, "refused": 0, "groups": groups}),
    )
    .unwrap();
    Run {
        dir,
        binding,
        records,
    }
}

/// `bytes` admitted at `order` under their own digest as the pin.
pub fn admit(bytes: &[u8], order: u32) -> Result<VerifiedBinding, String> {
    let pin = sha256_hex(bytes);
    VerifiedBinding::admit(&BindingInput { bytes, pin: &pin }, order)
}
