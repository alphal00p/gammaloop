//! Shared pieces of the tests of the model binding of the tools that decide on a store (`ng_result::bind_tool`): a
//! step record SYNTHESIZED here that binds a store and a model file by their digests (a fixture, not a run's
//! record), with the completeness, the bases admission and the provenance that the project's ledger of step
//! records reads, and the files of one bound case written to a private directory.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

use feynkit_renorm::group_graphs::sha256_hex;
use serde_json::{Value, json};

/// The sampling a step of order `order` states for the port model `name` (`header.port_sampling`), as the step
/// writes it ([`feynkit_renorm::classes::sampling_record`] of [`feynkit_renorm::classes::step_model`] at margin 0):
/// `null` for a model with a numeric multiplicity, or a name that is no built-in.
pub fn port_sampling(name: &str, order: u32) -> Value {
    match feynkit_renorm::classes::step_model(name, order, None) {
        Ok((_, Some((step, size)))) => feynkit_renorm::classes::sampling_record(&step, &size),
        _ => Value::Null,
    }
}

/// A step record of order `order` and target `target` that binds `store` and `model_file` by their sha256, and names
/// the store header's model as its port model, with the sampling the step states for it ([`port_sampling`]) and, at
/// order 2 or more, the sha256 of a lower store in each of its copies.
pub fn record_for(store: &[u8], model_file: &[u8], order: u32, target: u32) -> Value {
    let doc: Value = serde_json::from_slice(store).expect("JSON");
    let d = |s: &str| sha256_hex(s.as_bytes());
    let bases = json!({"breaking": d("breaking"), "counterterm": d("counterterm"), "singular": d("singular")});
    let sampling = port_sampling(doc["header"]["model"].as_str().unwrap_or_default(), order);
    let mut r = json!({
        "pass": true,
        "provenance": {"final": true, "records_binding": "gate verdict", "records_binding_pin": d("verdict")},
        "order": order, "target": target,
        "header": {"port_model": doc["header"]["model"], "tool": "feynkit-mu-ladder order-step",
                   "build_commit": "0123456789abcdef0123456789abcdef01234567", "model_file_sha256": sha256_hex(model_file),
                   "plan_sha256": d("plan"), "binding": {"kind": "gate verdict", "pin": d("verdict"), "sha256": d("verdict")},
                   "lower_store_sha256": null,
                   "bases_sha256": bases, "port_sampling": sampling,
                   "bases_sampling": {"files": bases}},
        "inputs": {
            "binding": {"kind": "gate verdict", "pin": d("verdict")},
            "plan": {"sha256": d("plan")},
            "model": {"sha256": sha256_hex(model_file)},
            "bases": bases,
            "component_model": null,
        },
        "completeness": {"named_by_the_binding": 3, "records_read_and_verified": 3,
                         "rows_against_the_plan": {"one_to_one": true, "plan_classes": 4, "rows": 4}},
        "proved_empty": [{"class": "f1 f2"}],
        "solve_admission": {"order": order, "value_form": "bmhv_blocks/2"},
        "store": {"sha256": sha256_hex(store)},
        "fit_verification": {"fits": 6, "verified": 6, "unverified": 0},
    });
    if order >= 2 {
        r["inputs"]["lower_store"] = json!({"sha256": d("lower store")});
        r["header"]["lower_store_sha256"] = Value::String(d("lower store"));
        r["lower_store"] = json!({"sha256": d("lower store")});
    }
    r
}

/// The record's run: its gate verdict's pin and its plan's sha256, in every copy the record states.
pub fn tie_run(r: &mut Value, verdict_sha256: &str, plan_sha256: &str) {
    for at in ["/inputs/binding/pin", "/provenance/records_binding_pin", "/header/binding/pin", "/header/binding/sha256"] {
        *r.pointer_mut(at).unwrap() = Value::String(verdict_sha256.to_owned());
    }
    for at in ["/inputs/plan/sha256", "/header/plan_sha256"] {
        *r.pointer_mut(at).unwrap() = Value::String(plan_sha256.to_owned());
    }
}

/// The record's counterterm basis (Q) sha256, in every copy the record states.
pub fn tie_counterterm(r: &mut Value, sha256: &str) {
    for at in ["/inputs/bases/counterterm", "/header/bases_sha256/counterterm", "/header/bases_sampling/files/counterterm"] {
        *r.pointer_mut(at).unwrap() = Value::String(sha256.to_owned());
    }
}

/// The bytes of a record as written.
pub fn bytes(v: &Value) -> Vec<u8> {
    serde_json::to_vec_pretty(v).unwrap()
}

/// The files of one bound case in a fresh private directory: `store.json`, `step.json`, `model.json`, and the
/// record's pin (the sha256 of its bytes unless `pin` is given).
pub struct Case {
    pub dir: PathBuf,
    pub store: PathBuf,
    pub step: PathBuf,
    pub model: PathBuf,
    pub pin: String,
}

impl Case {
    pub fn new(name: &str, store: &[u8], record: &Value, model_file: &[u8], pin: Option<&str>) -> Case {
        let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(format!("modelbind_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (s, st, m) = (dir.join("store.json"), dir.join("step.json"), dir.join("model.json"));
        std::fs::write(&s, store).unwrap();
        let rec = bytes(record);
        std::fs::write(&st, &rec).unwrap();
        std::fs::write(&m, model_file).unwrap();
        let pin = pin.map_or_else(|| sha256_hex(&rec), str::to_owned);
        Case { dir, store: s, step: st, model: m, pin }
    }

    /// `--store S --step R --step-sha256 P --model-file M`.
    pub fn options(&self) -> Vec<String> {
        let p = |x: &Path| x.to_str().unwrap().to_owned();
        vec![
            "--store".into(),
            p(&self.store),
            "--step".into(),
            p(&self.step),
            "--step-sha256".into(),
            self.pin.clone(),
            "--model-file".into(),
            p(&self.model),
        ]
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}
