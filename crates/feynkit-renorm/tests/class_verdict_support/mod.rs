//! The files of a made-up campaign of packs, as far as the join and the closing read them: every file is stated by its
//! digest in the one before it, and at last in the class verdict.

use std::collections::BTreeMap;
use std::path::Path;

use serde_json::{Value, json};
use sha2::{Digest, Sha256};

pub fn sha(bytes: &[u8]) -> String {
    Sha256::digest(bytes).iter().map(|b| format!("{b:02x}")).collect()
}

/// A class of the campaign with its graphs, by what the gate says of their retained groups.
#[derive(Clone, Default)]
pub struct Class {
    pub id: &'static str,
    pub ghost: u8,
    pub clean: Vec<String>,
    pub own_constant: Vec<String>,
    pub in_elements: Vec<String>,
    /// As `in_elements`, but a group is zero only with the momentum conservation of its element.
    pub by_conservation: Vec<String>,
}

impl Class {
    pub fn graphs(&self) -> Vec<String> {
        [&self.clean[..], &self.own_constant, &self.in_elements, &self.by_conservation].concat()
    }
}

pub struct World<'a> {
    pub dir: &'a Path,
    pub order: u32,
    pub classes: &'a [Class],
    pub model: &'a str,
    pub settings: &'a str,
    pub seal: &'a str,
    pub chunk_table: &'a str,
    pub plan: &'a str,
}

/// The digest of the made-up record of a graph.
pub fn record(graph: &str) -> String {
    sha(format!("the record of {graph}").as_bytes())
}

/// An erased group of the graph `graph` at `location`, with its complete identity.
pub fn erased(graph: &str, location: &str) -> Value {
    let terms_sha256 = sha(format!("the terms of {graph} at {location}").as_bytes());
    json!({"group": format!("{graph}/{location}/(0,0)/identified/{}", &terms_sha256[..16]), "terms_sha256": terms_sha256,
        "deciders": {"exact_reduction": "zero", "second_decider": "zero"},
        "identity": {"engine_commit": "a".repeat(40), "contraction_tool_commit": "c".repeat(40),
            "second_decider_sha256": "2".repeat(64), "side_file_sha256": "3".repeat(64)}})
}

/// The command text of a kit.
const COMMANDS: &str = r#"commands = [
  "set global file @KIT@/in/settings.toml",
  "import model @KIT@/in/model.json",
  "import graphs @RUN@/dots -p grp -i grp",
  "renormalize -p grp -i grp --records @RUN@/out/records.jsonl --loop-momentum-rule on@SPACE@ --wall-limit @WALL@",
  "quit",
]
"#;

/// Brings a verdict to its second form: `n` coordinates of `class` agree only after identities, 0 of every other class.
pub fn second_form(verdict: &mut Value, class: &str, n: usize) {
    verdict["schema"] = json!("gamma5.class-verdict/2");
    for (id, c) in verdict["classes"].as_object_mut().unwrap() {
        c["equal_after_identities"] = if c["graphs"] == 0 { Value::Null } else { json!(if id == class { n } else { 0 }) };
    }
}

/// Writes the files; the class verdict comes back. `change` sees every document before it is written, by its name; a text
/// is a JSON string.
pub fn write(w: &World, change: &dyn Fn(&str, &mut Value)) -> Vec<u8> {
    let put = |name: &str, at: &str, mut doc: Value| {
        change(name, &mut doc);
        let bytes = doc.as_str().map_or_else(|| doc.to_string(), str::to_owned);
        let path = w.dir.join(at);
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(&path, &bytes).unwrap();
        json!({"path": path, "sha256": sha(bytes.as_bytes())})
    };
    let text = |t: &str| Value::String(t.to_owned());
    let (seal, chunk_table) = (put("seal", "seal.tsv", text(w.seal)), put("chunks", "chunks.tsv", text(w.chunk_table)));
    let (plan, rulings) = (put("plan", "plan.json", text(w.plan)), put("rulings", "rulings.json", json!({})));

    let frozen = put("frozen.json", "run/frozen.json", json!({"formulation": "multiplet-packed", "engine_switches": {"MEMO": "on"}}));
    let build = put("build.json", "run/build.json", json!({"engine": "a program"}));
    // the attempts of a cluster, made with a kit
    let in_kit = [("env.txt", "MEMO=on\n"), ("commands.txt", COMMANDS), ("chunks.tsv", w.chunk_table)]
        .map(|(name, t)| (name, put(&format!("the kit's {name}"), &format!("kit/in/{name}"), text(t))));
    let sealed: String = in_kit.iter().map(|(name, file)| format!("{}  in/{name}\n", file["sha256"].as_str().unwrap())).collect();
    let kit = put("SEALED", "kit/SEALED", text(&sealed));
    let attempts = put("attempts.json", "attempts.json", json!({"store": w.dir, "kit": w.dir.join("kit"), "sealed_sha256": kit["sha256"]}));
    let config = format!("[inputs]\nrules = \"model.json\"\nattempts = {}\n[workers]\npass_env = [\"SYMBOLICA_LICENSE\"]\n", attempts["path"]);
    let config = put("config.toml", "run/config.toml", text(&config));
    let mut held = "class\tstate\tgroups\trun\tgraph\trecord_sha256\n".to_owned();
    for c in w.classes {
        for (state, graphs) in [("own_constant", &c.own_constant), ("element_zero", &c.in_elements), ("element_not_zero", &c.by_conservation)] {
            held.extend(graphs.iter().map(|g| format!("{}\t{state}\t1\trun\t{g}\t{}\n", c.id, record(g))));
        }
    }
    let held = put("held_graphs.tsv", "gate/held_graphs.tsv", text(&held));
    let with_graphs = || w.classes.iter().filter(|c| !c.graphs().is_empty());
    let clean: BTreeMap<&str, usize> = with_graphs().map(|c| (c.id, c.clean.len())).collect();
    let gate = put("gate", "gate/verdict.json", json!({"schema": "gammaloop-renorm.gate/7", "trial": null, "not_passed": {}, "clean": clean,
        "files": {"held_graphs.tsv": held["sha256"]},
        "runs": [{"run": w.dir.join("run"), "seal_sha256": seal["sha256"], "chunk_table_sha256": chunk_table["sha256"],
            "files": {"frozen.json": frozen["sha256"], "build.json": build["sha256"], "config.toml": config["sha256"]},
            "inputs": {"settings": sha(w.settings.as_bytes()), "rules": sha(w.model.as_bytes()), "plan": plan["sha256"], "attempts": attempts["sha256"]}}]}));

    let (mut of_list, mut judged) = (BTreeMap::new(), BTreeMap::new());
    for c in w.classes {
        let (id, graphs) = (c.id, c.graphs());
        let mut class = json!({"state": "passed", "stage": "1", "ghost_number": c.ghost, "graphs": graphs.len(), "packs": 0,
            "retained": {"held": c.own_constant.len(), "elements": c.in_elements.len(), "by_conservation": c.by_conservation}, "from_supplement": [],
            "dropped": null, "graphs_without_a_final_key": null, "joined_reading_since_the_interim_one": null, "pole_identities": [],
            "class_record": null, "lines": {"9": [], "plan": []}});
        if !graphs.is_empty() {
            let of: BTreeMap<&String, String> = graphs.iter().map(|g| (g, record(g))).collect();
            let all = sha(of.iter().map(|(g, d)| format!("{g}\t{d}\n")).collect::<String>().as_bytes());
            let rows = of.iter().map(|(g, d)| format!("{g}\t{d}\t0\t0,0\n")).collect::<String>();
            let table = put(&format!("graphs.tsv {id}"), &format!("dropped/{id}/graphs.tsv"), text(&format!("graph\trecord_sha256\ttexts\torders\n{rows}")));
            let dropped = put(&format!("dropped {id}"), &format!("dropped/{id}/dropped.json"), json!({"files": {"graphs.tsv": table["sha256"]}}));
            let d = |digit: &str| digit.repeat(64);
            let mut header = json!({"class": id, "contraction_tool_commit": "c".repeat(40), "row_form": "exact_rank", "direct_option": "A",
                "campaign": {"gate_verdict_sha256": gate["sha256"], "reconciliation_sha256": d("4"), "passed_packs_sha256": d("5"),
                    "seal_sha256": seal["sha256"], "plan_sha256": plan["sha256"], "engine_sha256": d("a"), "contract_sha256": d("c"),
                    "graphs": graphs.len(), "packs": 1, "records_sha256": all}});
            if c.ghost == 1 {
                header["external_space"] = json!("four_dimensional");
            }
            let ids: Vec<Value> = graphs.iter().map(|g| json!({"id": g})).collect();
            let record = put(&format!("record {id}"), &format!("classes/{id}/class_record.json"), json!({"header": header, "graphs": ids}));
            let reading = put(&format!("reading {id}"), &format!("closure/{id}/reading.json"), json!({"scope": "every graph"}));
            let result = put(&format!("closure {id}"), &format!("closure/{id}/class.json"), json!({
                "common": {"identity": {"engine_switches": "MEMO on"}, "kit_sha256": kit["sha256"]}, "entry": {"reading": reading}}));
            let pointer = put(&format!("pointer {id}"), &format!("closure/{id}.json"), json!({"path": result["path"], "sha256": result["sha256"]}));
            class["packs"] = json!(1);
            class["class_record"] = record.clone();
            class["lines"] = json!({"1": [], "2": [], "3": [], "4": [], "5": [], "6": [], "7a": [], "7b": [], "7c": [], "7d": [], "7e": [], "8": [], "9": []});
            of_list.insert(id, json!({"closure": pointer, "dropped": dropped, "class_record": record, "contraction_check": null, "sum_check": null}));
        }
        judged.insert(id, class);
    }
    let list = put("list", "list.json", json!({"schema": "gamma5.class-verdict.list/2", "rulings": rulings, "seal": seal, "chunk_table": chunk_table,
        "plan": plan, "vertex_check": rulings, "gate": gate, "reconciliations": [], "classes": of_list}));
    let program = |digit: &str| json!({"sha256": digit.repeat(64), "reviews": []});
    let verdict = json!({"schema": "gamma5.class-verdict/1", "program_sha256": "d".repeat(64), "list": list, "rulings": rulings,
        "rulings_utc": "2026-12-23T00:00:00Z", "trial": null,
        "scope": {"order": w.order, "max_vertex_loop_order": 0, "stages": ["1", "2a", "2b", "2c"], "seal_sha256": seal["sha256"],
            "chunk_table_sha256": chunk_table["sha256"], "plan_sha256": plan["sha256"], "model_sha256": sha(w.model.as_bytes()),
            "engine_commit": "a".repeat(40), "engine_sha256": "a".repeat(64)},
        "counts": {"passed": judged.len(), "refused": 0, "waiting": 0}, "interim": [], "classes": judged,
        "programs": {"contract": program("c")}, "taken_over": [["gate", "what it checks"]], "files": {}});
    put("verdict", "verdict.json", verdict);
    std::fs::read(w.dir.join("verdict.json")).unwrap()
}
