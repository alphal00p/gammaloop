//! `feynkit-port-enum`: the port's view of a run's plan against the native
//! generator (`feynkit_renorm::native_enumeration`, `feynkit_renorm::empty_groups`).
//!
//! ```text
//! feynkit-port-enum empty --model M --plan PLAN.json --order L --out FILE.json [--jobs N] [--dashboard-out FILE]
//! feynkit-port-enum selection --model M --order L --out FILE.json
//! feynkit-port-enum check --sets DIR [--sets DIR ...] --plan PLAN.json --generator-commit HASH
//!                             --order L --out FILE.json
//! ```
//!
//! `empty`: every group of the plan without a generated graph is given its proof of vanishing
//! (`empty_groups::prove_empty`, re-run from the model's rules) or marked UNDECIDED with the reason;
//! every group WITH graphs is a control (the proof routes must not claim it empty: a claim there is
//! a false proof, counted and listed). Classes refused before generation (no component tuple) are
//! derived from the port model (`--port-model`, default the plan's `port_model`): the BRST image of
//! the field each source belongs to, and whether any monomial of the tree action with its sources
//! or of the breaking functional carries the source. Per class: an empty class (every tuple
//! empty), the port's class-level route (`order_loop::recheck_proven_zeros`) re-run on the model.
//!
//! `selection`: the rules of the model by operator with role, loop orders, bookkeeping and whether
//! the selection of the order admits them at ghost number 0 and 1.
//!
//! `check`: the native completeness of every class of the sets (`EngineSets::check_completeness`).

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    empty_groups::{RuleSet, Su2Premise, admissible, prove_empty},
    engine_sets::read_engine_sets,
    group_graphs::{Bookkeeping, Scheme},
    native_enumeration::{GeneratorIdentity, NativeContext, RunGenerator},
    order_loop::recheck_proven_zeros,
};
use rayon::prelude::*;
use serde_json::{Value, json};

type Res<T> = Result<T, String>;

fn main() {
    // The producers' fields of this process's inputs, the engine's and the fits' window (prime offset 0, the only
    // admitted one); see certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let r = match args.first().map(String::as_str) {
        Some("empty") => empty(&args[1..]),
        Some("selection") => selection(&args[1..]),
        Some("check") => check(&args[1..]),
        _ => Err(
            "usage: feynkit-port-enum <empty|selection|check> ... (module documentation)".into(),
        ),
    };
    if let Err(e) = r {
        eprintln!("feynkit-port-enum: {e}");
        std::process::exit(2);
    }
}

fn args(a: &[String]) -> Res<BTreeMap<String, Vec<String>>> {
    let mut m: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut i = 0;
    while i < a.len() {
        let k = a[i]
            .strip_prefix("--")
            .ok_or_else(|| format!("unexpected argument {:?}", a[i]))?;
        let v = a.get(i + 1).ok_or_else(|| format!("--{k} needs a value"))?;
        m.entry(k.to_owned()).or_default().push(v.clone());
        i += 2;
    }
    Ok(m)
}

fn one<'a>(m: &'a BTreeMap<String, Vec<String>>, k: &str) -> Res<&'a str> {
    match m.get(k).map(Vec::as_slice) {
        Some([v]) => Ok(v),
        _ => Err(format!("--{k} once")),
    }
}

fn read(path: &str) -> Res<String> {
    std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))
}

fn write(path: &str, v: &Value) -> Res<()> {
    std::fs::write(path, serde_json::to_string_pretty(v).expect("json") + "\n")
        .map_err(|e| format!("{path}: {e}"))
}

fn strings(v: &Value) -> Vec<String> {
    v.as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_str().map(str::to_owned))
        .collect()
}

/// The derivation for a class refused before generation
/// ([`feynkit_renorm::native_enumeration::zero_by_structure`]).
fn refused_class(port: &feynkit_renorm::spec::Model, class: &[String]) -> Value {
    match feynkit_renorm::native_enumeration::zero_by_structure(port, class) {
        Ok(v) => v,
        Err(t) => serde_json::from_str::<Value>(&t).unwrap_or_else(|_| json!(t)),
    }
}

fn empty(a: &[String]) -> Res<()> {
    let m = args(a)?;
    let model_path = one(&m, "model")?;
    let text = read(model_path)?;
    let scheme = Scheme::from_text(&text).map_err(|e| e.to_string())?;
    let rules = RuleSet::from_text(&text)?;
    let plan_text = read(one(&m, "plan")?)?;
    let plan = feynkit_renorm::group_plan::vertex_cut::whole_order_plan(&plan_text, "--plan")?;
    let order: usize = one(&m, "order")?.parse().map_err(|_| "--order")?;
    let jobs: usize = m
        .get("jobs")
        .and_then(|v| v.first())
        .and_then(|s| s.parse().ok())
        .unwrap_or(8);
    let port_name = m
        .get("port-model")
        .and_then(|v| v.first().cloned())
        .or_else(|| plan["port_model"].as_str().map(str::to_owned))
        .ok_or("no port model (--port-model or the plan's port_model)")?;
    let port = feynkit_renorm::spec::Model::builtin(&port_name).map_err(|e| e.to_string())?;
    if plan["model"]["sha256"].as_str() != Some(scheme.model_sha256.as_str()) {
        return Err(format!(
            "the plan was made with the model {}, --model is {}",
            plan["model"]["sha256"], scheme.model_sha256
        ));
    }
    let groups: Vec<Value> = plan["groups"].as_array().ok_or("plan: no groups")?.clone();
    // the rigid SU(2) premise (crate::rigid_su2::premise_check), called once
    let premise = Su2Premise::check(&text, &port_name);
    println!(
        "rigid SU(2) premise: {}",
        match &premise {
            Ok(p) => p.record.clone(),
            Err(e) => e.clone(),
        }
    );
    rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build_global()
        .map_err(|e| e.to_string())?;
    let t0 = std::time::Instant::now();
    let rows: Vec<Value> = groups
        .par_iter()
        .map(|g| {
            let id = g["id"].as_str().unwrap_or("?").to_owned();
            let class: Vec<String> = g["class_id"]
                .as_str()
                .unwrap_or_default()
                .split(' ')
                .map(str::to_owned)
                .collect();
            let ghost = g["ghost_number"].as_i64().unwrap_or(-99);
            let tuple: Vec<String> = g["legs"]
                .as_array()
                .into_iter()
                .flatten()
                .filter_map(|l| l["particle"].as_str().map(str::to_owned))
                .collect();
            let total = g["graphs"]["total"].as_u64();
            if tuple.is_empty() {
                // derived below, sequentially (the port model is read once, outside the pool)
                return json!({"id": id, "class": class, "ghost_number": ghost, "kind": "refused before generation",
                    "plan_reason": g["no_graphs_reason"], "derivation": null});
            }
            match total {
                Some(0) => match prove_empty(&rules, &scheme, order, ghost, &class, &tuple,
                    premise.as_ref().map_err(String::as_str)) {
                    Ok(p) => json!({"id": id, "class": class, "ghost_number": ghost, "tuple": tuple,
                        "kind": "empty", "decided": true, "route": p.route(), "proof": p.to_json()}),
                    Err(why) => json!({"id": id, "class": class, "ghost_number": ghost, "tuple": tuple,
                        "kind": "empty", "decided": false, "why": why}),
                },
                Some(n) => {
                    // the CONTROL of the routes that claim that no graph exists (no loop vertex, a
                    // conserved charge): on a group WITH graphs a claim is a false proof. The rigid SU(2)
                    // route certifies a zero SUM (never applied where the generator makes graphs): on a
                    // group with graphs it holds where the graphs cancel by the symmetry (computed by the
                    // engine, checked by su2_check), reported apart
                    let control = prove_empty(&rules, &scheme, order, ghost, &class, &tuple,
                        Err("the control tests the routes that claim no graph exists"));
                    let su2 = premise.as_ref().is_ok_and(|p| {
                        matches!(feynkit_renorm::rigid_su2::tuple_has_invariant_component(&p.table, &tuple), Ok(false))
                    });
                    match control {
                        Ok(p) => json!({"id": id, "class": class, "ghost_number": ghost, "tuple": tuple,
                            "kind": "has graphs", "graphs": n, "FALSE_PROOF": p.to_json()}),
                        Err(_) => json!({"id": id, "class": class, "ghost_number": ghost, "kind": "has graphs",
                            "graphs": n, "rigid_su2_zero_with_graphs": su2}),
                    }
                }
                None => json!({"id": id, "class": class, "ghost_number": ghost, "tuple": tuple,
                    "kind": "not counted", "plan_reason": g["no_graphs_reason"]}),
            }
        })
        .collect();
    let mut rows = rows;
    for r in &mut rows {
        if r["kind"] == "refused before generation" {
            r["derivation"] = refused_class(&port, &strings(&r["class"]));
        }
    }
    // per class
    let mut classes: BTreeMap<String, Vec<&Value>> = BTreeMap::new();
    for r in &rows {
        classes
            .entry(strings(&r["class"]).join(" "))
            .or_default()
            .push(r);
    }
    let mut class_rows = Vec::new();
    let mut summary: BTreeMap<String, usize> = BTreeMap::new();
    let mut bump = |k: String| *summary.entry(k).or_default() += 1;
    for (c, rs) in &classes {
        let ghost = rs[0]["ghost_number"].as_i64().unwrap_or(-99);
        let refused = rs.iter().any(|r| r["kind"] == "refused before generation");
        let with = rs.iter().filter(|r| r["kind"] == "has graphs").count();
        let empty_rows: Vec<&&Value> = rs.iter().filter(|r| r["kind"] == "empty").collect();
        let undecided = empty_rows.iter().filter(|r| r["decided"] == false).count();
        let kind = if refused {
            "refused before generation"
        } else if with == 0 {
            "empty class"
        } else if !empty_rows.is_empty() {
            "class with empty groups"
        } else {
            "class without empty groups"
        };
        bump(format!("classes g{ghost}: {kind}"));
        let mut routes: BTreeMap<String, usize> = BTreeMap::new();
        for r in &empty_rows {
            let k = if r["decided"] == true {
                r["route"].as_str().unwrap_or("?").to_owned()
            } else if r["why"]
                .as_str()
                .is_some_and(|w| w.contains("rigid SU(2) not tried"))
            {
                "undecided (rigid SU(2) not tried: no premise)".to_owned()
            } else if r["why"]
                .as_str()
                .is_some_and(|w| w.contains("one-point class"))
            {
                "undecided (one-point class, generator limit)".to_owned()
            } else {
                "undecided".to_owned()
            };
            *routes.entry(k.clone()).or_default() += 1;
            bump(format!("groups g{ghost} ({kind}): {k}"));
            match k.as_str() {
                "charge" => bump(format!(
                    "named charge {} {}",
                    r["proof"]["charge"].as_str().unwrap_or("?"),
                    r["proof"]["charges"]
                )),
                "no-loop-vertex" | "no-vertex" => bump(format!(
                    "{k}: leg {} (admissible rules with it {}, at most {} other propagating slots)",
                    r["proof"]["particle"].as_str().unwrap_or("?"),
                    r["proof"]["admissible_rules_with_particle"],
                    r["proof"]["max_other_propagating_slots"]
                )),
                _ => {}
            }
        }
        let class_vec: Vec<String> = c.split(' ').map(str::to_owned).collect();
        let old_route = if kind == "empty class" || refused {
            let claim: BTreeMap<Vec<String>, String> =
                [(class_vec.clone(), "the table's question".to_owned())].into();
            match recheck_proven_zeros(&text, &claim) {
                Ok(v) => json!({"covered": true, "text": v.values().next()}),
                Err(e) => json!({"covered": false, "text": e.to_string()}),
            }
        } else {
            Value::Null
        };
        if kind == "empty class" {
            bump(format!(
                "empty classes g{ghost}: old class-level route covers: {}",
                old_route["covered"]
            ));
            bump(format!(
                "empty classes g{ghost}: every tuple proven: {}",
                undecided == 0
            ));
        }
        class_rows.push(json!({"class": c, "ghost_number": ghost, "kind": kind, "tuples": rs.len(),
            "tuples_with_graphs": with, "tuples_empty": empty_rows.len(), "tuples_undecided": undecided,
            "routes": routes, "old_class_level_route": old_route}));
    }
    let false_proofs: Vec<&Value> = rows
        .iter()
        .filter(|r| !r["FALSE_PROOF"].is_null())
        .collect();
    let controls = rows.iter().filter(|r| r["kind"] == "has graphs").count();
    let su2_with_graphs = rows
        .iter()
        .filter(|r| r["rigid_su2_zero_with_graphs"] == true)
        .count();
    let out = json!({
        "format": "port-enum-empty/1",
        "model_sha256": scheme.model_sha256, "plan_sha256": feynkit_renorm::group_graphs::sha256_hex(plan_text.as_bytes()),
        "plan_generated_utc": plan["generated_utc"], "order": order, "port_model": port_name,
        "seconds": t0.elapsed().as_secs_f64(),
        "controls_groups_with_graphs": controls, "false_proofs": false_proofs.len(),
        "groups_with_graphs_where_rigid_su2_says_the_sum_is_zero (information, not an emptiness claim)": su2_with_graphs,
        "rigid_su2_premise": match &premise { Ok(p) => p.record.clone(), Err(e) => e.clone() },
        "summary": summary, "classes": class_rows, "groups": rows,
    });
    write(one(&m, "out")?, &out)?;
    // the table for the dashboard (public: no path, user or account): counts of the groups without
    // a graph by proof kind, ghost number and stage of their class, and the classes by kind
    if let Some(dash) = m.get("dashboard-out").and_then(|v| v.first()) {
        let mut by_kind: BTreeMap<String, BTreeMap<String, BTreeMap<String, usize>>> =
            BTreeMap::new();
        let class_kind: BTreeMap<String, String> = out["classes"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|c| {
                (
                    c["class"].as_str().unwrap_or("?").to_owned(),
                    c["kind"].as_str().unwrap_or("?").to_owned(),
                )
            })
            .collect();
        let groups_out: Vec<Value> = out["groups"].as_array().cloned().unwrap_or_default();
        for r in &groups_out {
            let kind = match (r["kind"].as_str(), r["decided"].as_bool()) {
                (Some("empty"), Some(true)) => r["route"].as_str().unwrap_or("?").to_owned(),
                (Some("empty"), _) => "undecided".to_owned(),
                (Some("refused before generation"), _) => {
                    if r["derivation"]["zero_by_structure"] == true {
                        "zero by structure (no component tuple)".to_owned()
                    } else {
                        "refused before generation".to_owned()
                    }
                }
                _ => continue,
            };
            let class = strings(&r["class"]).join(" ");
            *by_kind
                .entry(kind)
                .or_default()
                .entry(format!("ghost {}", r["ghost_number"]))
                .or_default()
                .entry(class_kind.get(&class).cloned().unwrap_or_default())
                .or_default() += 1;
        }
        let mut classes: BTreeMap<String, BTreeMap<String, usize>> = BTreeMap::new();
        for c in out["classes"].as_array().into_iter().flatten() {
            *classes
                .entry(c["kind"].as_str().unwrap_or("?").to_owned())
                .or_default()
                .entry(format!("ghost {}", c["ghost_number"]))
                .or_default() += 1;
        }
        write(
            dash,
            &json!({
                "format": "port-enum-empty-table/1",
                "plan": {"format": plan["format"], "generated_utc": plan["generated_utc"],
                         "tool_commit": plan["tool_commit"], "sha256": out["plan_sha256"]},
                "model_sha256": scheme.model_sha256, "order": order,
                "groups_without_graph_by_proof_kind": by_kind,
                "classes_by_kind": classes,
                "control": {"groups_with_graphs": controls,
                    "false_proofs (no loop vertex, conserved charge)": false_proofs.len(),
                    "rigid SU(2) sum zero on groups with graphs (information)": su2_with_graphs},
                "rigid_su2_premise": out["rigid_su2_premise"],
                "undecided": groups_out.iter().filter(|r| r["kind"] == "empty" && r["decided"] == false)
                    .map(|r| json!({"group": r["id"], "why": r["why"]})).collect::<Vec<_>>(),
            }),
        )?;
    }
    // the classes with an empty or undecided tuple, one line each (for the report)
    println!(
        "class\tghost\tkind\ttuples\twith graphs\tempty\tundecided\troutes\told class-level route"
    );
    for c in out["classes"].as_array().into_iter().flatten() {
        if c["tuples_empty"].as_u64().unwrap_or(0) == 0 && c["kind"] != "refused before generation"
        {
            continue;
        }
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            c["class"].as_str().unwrap_or("?"),
            c["ghost_number"],
            c["kind"].as_str().unwrap_or("?"),
            c["tuples"],
            c["tuples_with_graphs"],
            c["tuples_empty"],
            c["tuples_undecided"],
            c["routes"],
            c["old_class_level_route"]["covered"]
        );
    }
    println!(
        "{} groups, {} controls, {} false proofs, {:.1} s",
        rows.len(),
        controls,
        false_proofs.len(),
        t0.elapsed().as_secs_f64()
    );
    for (k, v) in &out["summary"].as_object().cloned().unwrap_or_default() {
        println!("{k}: {v}");
    }
    Ok(())
}

fn selection(a: &[String]) -> Res<()> {
    let m = args(a)?;
    let text = read(one(&m, "model")?)?;
    let scheme = Scheme::from_text(&text).map_err(|e| e.to_string())?;
    let order: usize = one(&m, "order")?.parse().map_err(|_| "--order")?;
    // operator -> (roles, loop orders, bookkeeping, rules, admissible at g=0, g=1)
    type OperatorRow = (BTreeSet<String>, BTreeSet<u64>, String, usize, usize, usize);
    let mut ops: BTreeMap<String, OperatorRow> = BTreeMap::new();
    for (name, r) in &scheme.rules {
        let e = ops.entry(r.operator.clone()).or_default();
        e.0.insert(r.role.as_str().to_owned());
        e.1.insert(r.loop_order);
        e.2 = match r.bookkeeping {
            Bookkeeping::Plain => "plain",
            Bookkeeping::B => "B",
            Bookkeeping::A => "A",
        }
        .to_owned();
        e.3 += 1;
        e.4 += usize::from(admissible(&scheme, name, order, 0));
        e.5 += usize::from(admissible(&scheme, name, order, 1));
    }
    let rows: Vec<Value> = ops
        .iter()
        .map(|(op, (roles, orders, book, n, a0, a1))| {
            json!({"operator": op, "roles": roles, "loop_orders": orders, "bookkeeping": book, "rules": n,
                "admitted_rules_ghost0": a0, "admitted_rules_ghost1": a1})
        })
        .collect();
    for r in &rows {
        println!(
            "{:<16} roles {:<30} loop orders {:<8} bookkeeping {:<6} rules {:>4}  admitted g0 {:>4}  g1 {:>4}",
            r["operator"].as_str().unwrap_or_default(),
            r["roles"].to_string(),
            r["loop_orders"].to_string(),
            r["bookkeeping"].as_str().unwrap_or_default(),
            r["rules"],
            r["admitted_rules_ghost0"],
            r["admitted_rules_ghost1"]
        );
    }
    write(
        one(&m, "out")?,
        &json!({"format": "port-enum-selection/1", "model_sha256": scheme.model_sha256, "order": order,
            "operators": rows}),
    )
}

fn check(a: &[String]) -> Res<()> {
    let m = args(a)?;
    let dirs: Vec<std::path::PathBuf> = m
        .get("sets")
        .ok_or("--sets")?
        .iter()
        .map(std::path::PathBuf::from)
        .collect();
    let order: u32 = one(&m, "order")?.parse().map_err(|_| "--order")?;
    let mut sets = read_engine_sets(&dirs, order).map_err(|e| e.to_string())?;
    let run = RunGenerator::from_plan(&read(one(&m, "plan")?)?)?;
    let port = m
        .get("port-model")
        .and_then(|v| v.first().cloned())
        .unwrap_or_else(|| "sm_one_family".to_owned());
    let ctx = NativeContext::new(
        &sets.model_json,
        order,
        GeneratorIdentity::of_build(one(&m, "generator-commit")?),
        run,
        &port,
    )?;
    let t0 = std::time::Instant::now();
    let out = match sets.check_completeness(&ctx) {
        Ok(v) => {
            json!({"admitted": true, "classes": v.iter().map(|c| c.to_json()).collect::<Vec<_>>()})
        }
        Err(e) => json!({"admitted": false, "refusal": e.to_string()}),
    };
    println!(
        "admitted: {} ({:.1} s)",
        out["admitted"],
        t0.elapsed().as_secs_f64()
    );
    write(one(&m, "out")?, &out)
}
