//! The model with a symbolic number of generations `N_g` (`crate::writer::generations`): written by the
//! port's writer from the store the accepted one-family multiplet model was written from
//! (`multiplet/sm_one_family_store_T2_verified.json.gz`), at loop order 0, with the generations as declared
//! spaces and tensors; admitted for a run; every refusal of the option planted and asserted by name. (Its
//! value at `N_g = 1` against the accepted one-family model: `tests/ng_model_checks.rs`.)

use std::{collections::BTreeSet, io::Read};

use feynkit_renorm::{
    index_model::{Network, admit_for_run, validate},
    rules_min::poly,
    spec::Model,
    store::{OrderStore, json::Json},
    writer::{
        generations::{self, GenerationsRefusal, SM_NG, option, symbolic},
        index_rules::{RowForm, finish, layout_options},
        insertion_model,
    },
};
use serde_json::{Value, json};

fn gz(name: &str) -> String {
    let raw = std::fs::read(
        std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/multiplet")
            .join(name),
    )
    .expect("fixture");
    let mut text = String::new();
    flate2::read::GzDecoder::new(raw.as_slice())
        .read_to_string(&mut text)
        .expect("gzip");
    text
}

fn port() -> Model {
    Model::builtin("sm_one_family").unwrap()
}

fn store(m: &Model) -> OrderStore {
    OrderStore::from_json(m, &gz("sm_one_family_store_T2_verified.json.gz")).expect("the store")
}

fn val(doc: &Json) -> Value {
    serde_json::from_str(&doc.dumps(Some(1), false)).unwrap()
}

/// The finished one-family multiplet document at loop order 0 (the input of `symbolic`).
fn finished(m: &Model) -> Json {
    let mut o = layout_options(m, "multiplet").unwrap();
    o.max_loop_order = Some(0);
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    let w = insertion_model(m, &store(m), &o).expect("written");
    finish(
        m,
        &w.document,
        w.index.as_ref().unwrap(),
        RowForm::ExactRank,
    )
    .expect("finished")
    .document
}

fn ng(m: &Model) -> generations::WrittenGenerations {
    // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
    // 0), declared as a binary's main declares them
    feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
    generations::write(
        m,
        &store(m),
        &layout_options(m, "multiplet").unwrap(),
        Some(0),
    )
    .expect("the N_g model")
}

fn rule<'a>(doc: &'a Value, name: &str) -> &'a Value {
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("rule {name}"))
}

fn rule_mut<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|r| r["name"] == name)
        .unwrap_or_else(|| panic!("rule {name}"))
}

fn coupling_mut<'a>(doc: &'a mut Value, name: &str) -> &'a mut Value {
    doc["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|c| c["name"] == name)
        .unwrap()
}

fn block(doc: &Value) -> &Value {
    doc.pointer("/extensions/hepkit_renorm/index_model")
        .unwrap()
}

#[test]
fn the_n_g_model_is_written_from_the_one_family_store_and_admitted() {
    let m = port();
    let w = ng(&m);
    let doc = val(&w.document);
    validate(&doc).expect("schema");
    admit_for_run(&doc).expect("run");
    assert_eq!(doc["name"], SM_NG);
    // only the rules of loop order 0: 28 tree, 31 source, 10 breaking (the accepted model's count)
    let rules = doc["vertex_rules"].as_array().unwrap();
    let count = |role: &str| rules.iter().filter(|r| r["role"] == role).count();
    assert_eq!(
        (
            rules.len(),
            count("tree"),
            count("source"),
            count("breaking")
        ),
        (69, 28, 31, 10)
    );
    assert!(rules.iter().all(|r| r["loop_order"] == 0));
    let refused: BTreeSet<&str> = w.refused_entries.iter().map(|(n, _)| n.as_str()).collect();
    println!("refused store entries: {:?}", w.refused_entries);
    assert!(w.refused_entries.iter().all(|(_, k)| *k >= 1));
    assert!(refused.contains("deltaS1") && refused.contains("DeltaS1"));
    assert!(!refused.contains("S0") && !refused.contains("Delta1"));
    // the spaces, the group, the tensors
    let b = block(&doc);
    for x in ["Q", "U", "D", "L", "E"] {
        for (s, d) in [
            (format!("gen.{x}"), format!("gen.{x}bar")),
            (format!("gen.{x}bar"), format!("gen.{x}")),
        ] {
            let sp = b["index_spaces"]
                .as_array()
                .unwrap()
                .iter()
                .find(|v| v["name"] == s)
                .unwrap_or_else(|| panic!("space {s}"));
            assert_eq!((&sp["dim"], &sp["dual"]), (&json!("N_g"), &json!(d)));
        }
    }
    let fl = b["groups"]
        .as_array()
        .unwrap()
        .iter()
        .find(|g| g["name"] == "Fl")
        .unwrap();
    assert_eq!(fl["kind"], "flavour");
    assert_eq!(fl["spaces"].as_object().unwrap().len(), 10);
    let tensor = |n: &str| {
        b["tensors"]
            .as_array()
            .unwrap()
            .iter()
            .find(|t| t["name"] == n)
            .unwrap_or_else(|| panic!("tensor {n}"))
            .clone()
    };
    for (y, row, col) in [("y_u", "Q", "U"), ("y_d", "Q", "D"), ("y_e", "L", "E")] {
        let t = tensor(y);
        assert_eq!(
            t["slots"],
            json!([format!("gen.{row}bar"), format!("gen.{col}")])
        );
        assert_eq!(
            t["conjugate"],
            json!({"tensor": format!("{y}_dag"), "perm": [1, 0], "factor": "1"})
        );
        let a = tensor(&format!("{y}_dag"));
        assert_eq!(
            a["slots"],
            json!([format!("gen.{col}bar"), format!("gen.{row}")])
        );
        assert!(a.get("conjugate").is_none() && t.get("orders").is_none());
    }
    // the generation slot last, on the fermions and their sources only
    let parts = b["particles"].as_object().unwrap();
    for (p, e) in parts {
        let slots = e["slots"].as_array().unwrap();
        let gens: Vec<&Value> = slots
            .iter()
            .filter(|s| s.as_str().unwrap().starts_with("gen."))
            .collect();
        let want = match p.as_str() {
            "Q" | "src_Qbar" => Some("gen.Q"),
            "U" | "src_Ubar" => Some("gen.U"),
            "D" | "src_Dbar" => Some("gen.D"),
            "L" | "src_Lbar" => Some("gen.L"),
            "E" | "src_Ebar" => Some("gen.E"),
            _ => None,
        };
        match want {
            Some(s) => {
                assert_eq!(gens, [&json!(s)], "{p}");
                assert_eq!(slots.last().unwrap(), s, "{p}: the generation slot last");
            }
            None => assert!(gens.is_empty(), "{p}"),
        }
    }
    // the Yukawa vertices: the tensor on its legs, the coupling +-i with the order YUK 1
    let r = &w.report;
    let yuk: BTreeSet<(&str, &str)> = r
        .yukawa
        .iter()
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect();
    assert_eq!(
        yuk,
        BTreeSet::from([
            ("S0_Q_Ubar_H", "y_u_dag"),
            ("S0_Qbar_U_Hbar", "y_u"),
            ("S0_Q_Dbar_Hbar", "y_d_dag"),
            ("S0_Qbar_D_H", "y_d"),
            ("S0_L_Ebar_Hbar", "y_e_dag"),
            ("S0_Lbar_E_H", "y_e"),
        ])
    );
    let net = |s: &str| Network::parse(s).unwrap();
    assert_eq!(
        net(block(&doc)["rules"]["S0_Q_Ubar_H"]["rows"][0]["network"]
            .as_str()
            .unwrap()),
        net("epsF(leg(1),leg(3))*delta[G.F](leg(1),leg(2))*y_u_dag(leg(2),leg(1))")
    );
    assert_eq!(
        net(block(&doc)["rules"]["S0_Qbar_U_Hbar"]["rows"][0]["network"]
            .as_str()
            .unwrap()),
        net("epsFb(leg(1),leg(3))*delta[G.F](leg(2),leg(1))*y_u(leg(1),leg(2))")
    );
    assert_eq!(
        net(block(&doc)["rules"]["S0_B_E_Ebar"]["rows"][0]["network"]
            .as_str()
            .unwrap()),
        net("delta[gen.E](leg(2),leg(3))")
    );
    let new: BTreeSet<&str> = r.new_entries.iter().map(String::as_str).collect();
    println!("new rule entries: {new:?}");
    assert_eq!(
        new,
        BTreeSet::from([
            "Delta1_gh_B_E_Ebar",
            "S0_B_E_Ebar",
            "S0_gh_B_E_src_Ebarbar",
            "S0_gh_B_Ebar_src_Ebar"
        ])
    );
    let fermion_rules = rules
        .iter()
        .filter(|r| {
            r["particles"].as_array().unwrap().iter().any(|p| {
                let p = p.as_str().unwrap().trim_end_matches('~');
                ["Q", "U", "D", "L", "E"].contains(&p)
                    || p.starts_with("src_") && p.ends_with("bar")
            })
        })
        .count();
    assert_eq!(r.delta.len() + r.yukawa.len(), fermion_rules);
    assert_eq!(r.couplings.len(), 6);
    let yukawas = ["y_u", "y_d", "y_e"];
    // the scalar Yukawas removed: neither a parameter nor in the reverse map
    assert_eq!(r.parameters, yukawas);
    for p in doc["parameters"].as_array().unwrap() {
        assert!(!yukawas.contains(&p["name"].as_str().unwrap()), "{p}");
    }
    let rm = doc
        .pointer("/extensions/hepkit_renorm/reverse_map/parameters")
        .unwrap()
        .as_object()
        .unwrap();
    assert!(rm.contains_key("g_s") && yukawas.iter().all(|y| !rm.contains_key(*y)));
    for c in doc["couplings"].as_array().unwrap() {
        let p = poly::parse(c["expression"].as_str().unwrap()).unwrap();
        assert!(
            p.keys()
                .all(|m| m.iter().all(|(s, _)| !yukawas.contains(&s.as_str()))),
            "{c}"
        );
    }
    for (name, _, new) in &r.couplings {
        let c = doc["couplings"]
            .as_array()
            .unwrap()
            .iter()
            .find(|c| &c["name"] == name)
            .unwrap();
        assert!(
            new == "(1)*1\u{1d456}" || new == "(-1)*1\u{1d456}",
            "{name}: {new}"
        );
        assert_eq!(c["orders"], json!([["YUK", 1]]), "{name}");
    }
}

fn refusal(m: &Model, doc: &Value) -> GenerationsRefusal {
    match symbolic(m, &Json::from_serde(doc), SM_NG) {
        Ok(_) => panic!("accepted, a refusal was expected"),
        Err(e) => {
            println!("{e}");
            e
        }
    }
}

#[test]
fn every_refusal_of_the_option_is_planted() {
    let m = port();
    let base = val(&finished(&m));
    symbolic(&m, &Json::from_serde(&base), SM_NG).expect("the unplanted document");
    let plant = |f: &dyn Fn(&mut Value)| -> Value {
        let mut d = base.clone();
        f(&mut d);
        d
    };
    let set_rule = |d: &mut Value, name: &str, key: &str, v: Value| {
        rule_mut(d, name)[key] = v;
    };
    let yukawa_coupling = |d: &Value| -> String {
        rule(d, "S0_Q_Ubar_H")["couplings"][0][0]
            .as_str()
            .unwrap()
            .to_owned()
    };
    let cases: Vec<(&str, Value, &str)> = vec![
        (
            "a rule of loop order 1",
            plant(&|d| set_rule(d, "S0_G_Q_Qbar", "loop_order", json!(1))),
            "loop_order",
        ),
        (
            "three generation legs",
            plant(&|d| set_rule(d, "S0_G_Q_Qbar", "particles", json!(["Q~", "Q", "Q~"]))),
            "fermion_legs",
        ),
        (
            "two unbarred generation legs",
            plant(&|d| set_rule(d, "S0_G_Q_Qbar", "particles", json!(["G", "Q", "Q"]))),
            "fermion_legs",
        ),
        (
            "legs Q and E~ that no Yukawa joins",
            plant(&|d| set_rule(d, "S0_Q_Ubar_H", "particles", json!(["Q", "E~", "H"]))),
            "no_yukawa_tensor",
        ),
        (
            "y_u squared",
            plant(&|d| {
                let g = yukawa_coupling(d);
                coupling_mut(d, &g)["expression"] = json!("(1)*1\u{1d456}*(y_u)^(2)");
            }),
            "yukawa_power",
        ),
        (
            "y_u y_d in one monomial",
            plant(&|d| {
                let g = yukawa_coupling(d);
                coupling_mut(d, &g)["expression"] = json!("(1)*1\u{1d456}*y_d*y_u");
            }),
            "two_yukawas",
        ),
        (
            "y_d on the vertex of y_u",
            plant(&|d| {
                let g = yukawa_coupling(d);
                coupling_mut(d, &g)["expression"] = json!("(1)*1\u{1d456}*y_d");
            }),
            "yukawa_mismatch",
        ),
        (
            "a Yukawa on a gauge vertex",
            plant(&|d| {
                let g = rule(d, "S0_G_Q_Qbar")["couplings"][0][0]
                    .as_str()
                    .unwrap()
                    .to_owned();
                let c = coupling_mut(d, &g);
                let e = c["expression"].as_str().unwrap().to_owned();
                c["expression"] = json!(format!("{e}*y_u"));
            }),
            "yukawa_mismatch",
        ),
        (
            "a coupling that does not read",
            plant(&|d| {
                let g = yukawa_coupling(d);
                coupling_mut(d, &g)["expression"] = json!("(1)*1\u{1d456}*");
            }),
            "coupling_form",
        ),
        (
            "a Laurent block on a Yukawa coupling",
            plant(&|d| {
                let g = yukawa_coupling(d);
                coupling_mut(d, &g)["laurent"] = json!({"0": "(1)*1\u{1d456}*y_u"});
            }),
            "coupling_form",
        ),
        (
            "a coupling no rule uses that still carries y_u",
            plant(&|d| {
                d["couplings"].as_array_mut().unwrap().push(
                    json!({"name": "GC_999", "expression": "(1)*1\u{1d456}*y_u", "orders": [["YUK", 1]], "value": null}),
                );
            }),
            "parameter_in_use",
        ),
        (
            "a document without the block",
            plant(&|d| {
                d["extensions"]["hepkit_renorm"]
                    .as_object_mut()
                    .unwrap()
                    .remove("index_model");
            }),
            "document",
        ),
    ];
    for (what, d, name) in cases {
        let e = refusal(&m, &d);
        assert_eq!(e.name, name, "{what}: {e}");
    }
    // the N_g model again through the option: its names exist
    let (once, _) = symbolic(&m, &Json::from_serde(&base), SM_NG).unwrap();
    let e = symbolic(&m, &once, SM_NG).unwrap_err();
    assert_eq!(e.name, "name_clash", "{e}");
    // a specification whose Yukawa coupling is not a flavour parameter
    let text = Model::builtin_text("sm_one_family")
        .unwrap()
        .replace("y_u = { flavour = true }", "y_u = {}");
    let m2 = Model::from_toml(&text).expect("the planted specification");
    let e = generations::Flavour::of(&m2).unwrap_err();
    assert_eq!(e.name, "spec", "{e}");
    // the loop order: the T2 store holds entries of loop order 1; stated 0 names them, unstated or 1 is refused
    let st = store(&m);
    let not = generations::not_written(&st, Some(0)).expect("stated 0");
    assert!(!not.is_empty() && not.iter().all(|(_, k)| *k >= 1));
    for stated in [None, Some(1)] {
        let e = generations::not_written(&st, stated).unwrap_err();
        assert_eq!(e.name, "loop_order", "{stated:?}: {e}");
        // The producers' fields the real path binds for the order-1 store with a symbolic N_g (prime offset
        // 0), declared as a binary's main declares them
        feynkit_renorm::certificate::set_producer_fields(&feynkit_renorm::certificate::engine_and_fit_window(0).unwrap());
        let w = generations::write(&m, &st, &layout_options(&m, "multiplet").unwrap(), stated);
        assert!(
            w.as_ref()
                .is_err_and(|e| e.starts_with("refused [loop_order]")),
            "{stated:?}: {:?}",
            w.err()
        );
    }
    // the writer's option
    assert_eq!(option("symbolic", "multiplet"), Ok(()));
    assert_eq!(
        option("numeric", "multiplet").unwrap_err().name,
        "generations_option"
    );
    assert_eq!(
        option("symbolic", "component").unwrap_err().name,
        "generations_layout"
    );
}

/// The binary's command line: an option without its value is refused before anything is written; `--generations
/// symbolic` on a store with loop-order-1 entries needs `--max-loop-order 0`; `--max-loop-order` belongs to
/// `--generations symbolic`.
#[test]
fn the_command_line_refuses_a_valueless_option_and_an_unstated_loop_order() {
    let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("ng_model_cli_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let st = dir.join("store.json");
    std::fs::write(&st, gz("sm_one_family_store_T2_verified.json.gz")).unwrap();
    // The last call's stderr, read by the refusal of the loop-order-0 write below
    let last_err = std::cell::RefCell::new(String::new());
    let run = |extra: &[&str], out: &str| -> i32 {
        let mut c = std::process::Command::new(env!("CARGO_BIN_EXE_feynkit-multiplet-writer"));
        c.args([
            "write",
            "--store",
            st.to_str().unwrap(),
            "--as-is",
            "--layout",
            "multiplet",
            "--out",
        ])
        .arg(dir.join(out))
        .args(extra);
        let o = c.output().expect("the binary runs");
        println!(
            "{extra:?}: exit {:?}\n{}{}",
            o.status.code(),
            String::from_utf8_lossy(&o.stdout)
                .lines()
                .take(3)
                .collect::<Vec<_>>()
                .join("\n"),
            String::from_utf8_lossy(&o.stderr)
                .lines()
                .take(2)
                .collect::<Vec<_>>()
                .join("\n")
        );
        *last_err.borrow_mut() = String::from_utf8_lossy(&o.stderr).into_owned();
        o.status.code().unwrap_or(-1)
    };
    let written = |stem: &str| -> Vec<String> {
        std::fs::read_dir(&dir)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with(stem))
            .collect()
    };
    // A trailing --generations
    assert_eq!(run(&["--generations"], "dangling.json"), 2);
    assert!(written("dangling").is_empty(), "{:?}", written("dangling"));
    // --generations followed by another option
    assert_eq!(
        run(&["--generations", "--max-loop-order", "0"], "followed.json"),
        2
    );
    assert!(written("followed").is_empty());
    // a trailing --max-loop-order
    assert_eq!(
        run(
            &["--generations", "symbolic", "--max-loop-order"],
            "trailing.json"
        ),
        2
    );
    // --max-loop-order without --generations
    assert_eq!(run(&["--max-loop-order", "0"], "onefamily.json"), 2);
    assert!(written("onefamily").is_empty());
    // the loop order not stated, or stated 1: refused, nothing written
    assert_eq!(run(&["--generations", "symbolic"], "unstated.json"), 1);
    assert!(written("unstated").is_empty());
    // The order-1 call dispatches to write_loops, which refuses this call's --as-is by option_value (exit 2) before
    // anything is read; nothing is written either way
    assert_eq!(
        run(
            &["--generations", "symbolic", "--max-loop-order", "1"],
            "one.json"
        ),
        2
    );
    assert!(written("one").is_empty());
    // stated 0: the documented limit: the program's loop-order-0 write (write_generations) reads no producer report,
    // so the writer refuses ProducerFieldsMissing (rc 1) and nothing is written
    assert_eq!(
        run(
            &["--generations", "symbolic", "--max-loop-order", "0"],
            "sm_ng.json"
        ),
        1
    );
    assert!(last_err.borrow().contains("ProducerFieldsMissing"), "{}", last_err.borrow());
    assert!(written("sm_ng").is_empty(), "{:?}", written("sm_ng"));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The rank table of the N_g model (the runner's row-form check reads it): one line per rule of the written
/// block, the block's row count and rank on every line, the entries made by `symbolic` rank 1 with one row;
/// every refusal planted and asserted by name and context.
#[test]
fn the_rank_table_has_one_line_per_rule_of_the_block_and_refuses_a_mismatch() {
    let m = port();
    let w = ng(&m);
    let t = generations::rank_table(&w).expect("the rank table");
    assert_eq!(t["format"], generations::RANK_TABLE_FORMAT);
    assert_eq!(t["model"], SM_NG);
    let doc = val(&w.document);
    let rules = block(&doc)["rules"].as_object().unwrap();
    let lines = t["layouts"]["multiplet"]["rules"].as_array().unwrap();
    assert_eq!(lines.len(), rules.len());
    for l in lines {
        let name = l["rule"].as_str().unwrap();
        let rows = rules[name]["rows"].as_array().unwrap().len() as u64;
        assert_eq!(l["rows"]["exact_rank"].as_u64(), Some(rows), "{name}");
    }
    let made: Vec<&str> = lines
        .iter()
        .filter(|l| l["entry"] == "generations")
        .map(|l| l["rule"].as_str().unwrap())
        .collect();
    assert_eq!(made.len(), w.report.new_entries.len());
    assert!(!made.is_empty(), "the E-only rules get their entry from symbolic");
    for name in &made {
        assert!(w.report.new_entries.iter().any(|n| n == name), "{name}");
    }
    assert!(
        lines.iter().any(|l| l["rank"].as_u64().unwrap() > 1),
        "some rule of rank above 1"
    );

    let refused = |w: &generations::WrittenGenerations, what: &str| {
        let e = generations::rank_table(w).expect_err(what);
        assert_eq!(e.name, "rank_table", "{what}: {e}");
        e.context
    };
    // a line of finish dropped: its rule has neither a line nor an entry made by symbolic
    let mut a = w.clone();
    let gone = a.table.remove(0).rule;
    assert!(refused(&a, "line dropped").contains(&format!("rule {gone}: in the written block, neither")));
    // a line for a rule the block lacks
    let mut b = w.clone();
    let mut extra = b.table[0].clone();
    extra.rule = "S0_no_such_rule".into();
    b.table.push(extra);
    assert!(refused(&b, "extra line").contains("S0_no_such_rule has no rule in the written block"));
    // an entry made by symbolic that also has a line of finish
    let mut c = w.clone();
    let mut dup = c.table[0].clone();
    dup.rule = w.report.new_entries[0].clone();
    c.table.push(dup);
    assert!(refused(&c, "both").contains("a line of finish and an entry made by symbolic"));
    // a row count of the block other than the line's (one row removed from a rule of rank above 1)
    let big = lines
        .iter()
        .find(|l| l["rank"].as_u64().unwrap() > 1)
        .unwrap()["rule"]
        .as_str()
        .unwrap()
        .to_owned();
    let mut d = w.clone();
    let mut v = val(&d.document);
    v["extensions"]["hepkit_renorm"]["index_model"]["rules"][&big]["rows"]
        .as_array_mut()
        .unwrap()
        .pop();
    d.document = Json::from_serde(&v);
    let ctx = refused(&d, "row removed");
    assert!(ctx.contains(&format!("rule {big}:")) && ctx.contains("finish's line"), "{ctx}");
    // an entry made by symbolic with a second row
    let mut e = w.clone();
    let mut v = val(&e.document);
    let n0 = w.report.new_entries[0].clone();
    let rows = v["extensions"]["hepkit_renorm"]["index_model"]["rules"][&n0]["rows"]
        .as_array_mut()
        .unwrap();
    let r0 = rows[0].clone();
    rows.push(r0);
    e.document = Json::from_serde(&v);
    let ctx = refused(&e, "second row");
    assert!(ctx.contains(&format!("rule {n0}: an entry made by symbolic with 2 rows")), "{ctx}");
}
