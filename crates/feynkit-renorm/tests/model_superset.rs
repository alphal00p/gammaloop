//! Record sets made with a SUPERSET model of the loop's own insertion model
//! of the order (`model_equivalence::admit_records_model`, the superset
//! rule): admitted if, and only if, (i) every rule of the loop's model is
//! present in the records' model and equal by value, (ii) no record uses a
//! rule outside the loop's model, checked record by record from the vertices
//! of its graph, and (iii) the extra groups are named in the admission
//! record. Fixtures: two insertion models of order 2 (tree and one-loop
//! rules) cut to the same groups (`fixtures/model_equivalence/`; the Python
//! cut carries one `deltaS1` group, `deltaS1 [B B]`, the loop's model never
//! has). Two tests run on the two whole model files. Every record here is made
//! by the test: a graph with one vertex per rule it names.

use std::collections::{BTreeMap, BTreeSet};

use feynkit_renorm::{
    engine_sets::vertex_rules,
    model_equivalence::{
        AdmissionMode, ModelAdmission, RecordRules, VertexRule, admit_records_model,
    },
};
use serde_json::Value;

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!(
        "{}/tests/fixtures/model_equivalence/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

fn position(model: &str, rule: &str) -> usize {
    let doc: Value = serde_json::from_str(model).unwrap();
    doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .position(|r| r["name"] == rule)
        .unwrap_or_else(|| panic!("{rule}"))
}

/// A record whose graph has one vertex per named rule, as the generator
/// writes its dot (node statements with `interaction_id` and `interaction`,
/// invisible external stubs): every slot of a vertex is an external line that
/// ends there with the rule's particle at that slot.
fn dot(model: &str, rules: &[&str]) -> String {
    let doc: Value = serde_json::from_str(model).unwrap();
    let mut d = String::from("digraph feynkit {\n  graph [feynkit_name=\"x\", numerator=\"1\"];\n");
    let mut e = 0;
    for (i, r) in rules.iter().enumerate() {
        d.push_str(&format!(
            "  v{i} [id={i}, feynkit_name=\"v{i}\", interaction_id={}, interaction=\"{r}\", numerator=\"1\"];\n",
            position(model, r)
        ));
        let rule = &doc["vertex_rules"][position(model, r)];
        for (k, p) in rule["particles"].as_array().unwrap().iter().enumerate() {
            d.push_str(&format!(
                "  ext{e} [style=invis];\n  ext{e} -> v{i} [id={e}, particle=\"{}\", source_slot=0, target_slot={k}, external=\"{{}}\"];\n",
                p.as_str().unwrap()
            ));
            e += 1;
        }
    }
    d.push_str("}\n");
    d
}

fn records(model: &str, graphs: &[(&str, &[&str])]) -> BTreeMap<String, RecordRules> {
    graphs
        .iter()
        .map(|(id, rules)| ((*id).to_owned(), vertex_rules(&dot(model, rules))))
        .collect()
}

/// The couplings an honest record's value uses: those of the rules its graph
/// names.
fn honest(model: &str, recs: &BTreeMap<String, RecordRules>) -> BTreeMap<String, BTreeSet<String>> {
    let doc: Value = serde_json::from_str(model).unwrap();
    recs.iter()
        .filter_map(|(id, r)| {
            let list = r.as_ref().ok()?;
            let mut cs = BTreeSet::new();
            for v in list {
                if let Some(rule) = doc["vertex_rules"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .find(|x| x["name"] == v.rule.as_str())
                {
                    for row in rule["couplings"].as_array().unwrap() {
                        for c in row.as_array().unwrap() {
                            if let Some(c) = c.as_str() {
                                cs.insert(c.to_owned());
                            }
                        }
                    }
                }
            }
            Some((id.clone(), cs))
        })
        .collect()
}

/// [`admit_records_model`] with the value couplings of honest records.
fn admit(
    own: &str,
    records_model: &str,
    recs: &BTreeMap<String, RecordRules>,
) -> Result<ModelAdmission, feynkit_renorm::remainders::BstarError> {
    admit_records_model(own, records_model, recs, &honest(records_model, recs))
}

/// The Python cut (a superset: `deltaS1 [B B]` extra) is admitted for records
/// that use only rules of the loop's model, with the admission record naming
/// the extra group, its counts and both sha256; the same records against the
/// loop's own file: the same model, no extra group.
#[test]
fn a_superset_model_is_admitted_when_no_record_uses_an_extra_rule() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let recs = records(
        &py,
        &[
            ("g1", &["S0_G_G_G", "DeltaS1_B_B"]),
            (
                "g2",
                &["Delta1_gh_B_E_Ebar", "S0_G_G_G", "hatDelta1_B_gh_B"],
            ),
        ],
    );
    let adm = admit(&own, &py, &recs).unwrap();
    assert_eq!(adm.mode, AdmissionMode::Superset);
    assert_eq!(adm.extra_by_operator.len(), 1);
    assert_eq!(adm.extra_by_operator["deltaS1"], (1, 1));
    assert_eq!(adm.extra_groups.len(), 1);
    assert!(
        adm.extra_groups[0].starts_with("deltaS1 [B B]: only in the records' model"),
        "{:?}",
        adm.extra_groups
    );
    assert_eq!((adm.records_checked, adm.vertices_checked), (2, 5));
    assert_eq!(adm.vertices_by_operator["S0"], 2);
    assert_eq!(adm.equivalence.groups, 7);
    let j = adm.to_json();
    assert_eq!(j["records_sha256"], adm.equivalence.records_sha256.as_str());
    assert_eq!(j["own_sha256"], adm.equivalence.own_sha256.as_str());
    assert_ne!(j["own_sha256"], j["records_sha256"]);
    assert_eq!(
        j["extra_groups_by_operator"]["deltaS1"],
        serde_json::json!([1, 1])
    );
    // the records against their own file: the same model, nothing extra
    let same = admit(&py, &py, &recs).unwrap();
    assert_eq!(same.mode, AdmissionMode::SameModel);
    assert!(same.extra_groups.is_empty() && same.equivalence.identical);
}

/// Plant 1: one record of the set uses the `deltaS1 [B B]` vertex (a rule the
/// loop's model does not have): the set is refused, the record, its vertex,
/// the rule and its group named; the other record alone is admitted.
#[test]
fn a_record_that_uses_a_delta_s1_vertex_is_refused() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let recs = records(
        &py,
        &[
            ("good", &["S0_G_G_G", "DeltaS1_B_B"]),
            ("bad", &["S0_G_G_G", "deltaS1_B_B"]),
        ],
    );
    let err = admit(&own, &py, &recs).unwrap_err().to_string();
    assert!(
        err.contains("record bad: vertex v1 uses the rule deltaS1_B_B of deltaS1 [B B], which is not in the loop's model (condition (ii))")
            && err.contains("refused as a superset model")
            && !err.contains("record good"),
        "{err}"
    );
    let mut only_good = recs.clone();
    only_good.remove("bad");
    assert!(admit(&own, &py, &only_good).is_ok());
}

/// Plant 2: a record whose rule list is missing (its graph's vertex has no
/// `interaction`, or no node statement) cannot be admitted under a superset
/// model; under the same model the list is not needed.
#[test]
fn a_record_whose_rule_list_is_missing_is_refused() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let mut recs = records(&py, &[("good", &["S0_G_G_G"])]);
    let stripped = dot(&py, &["S0_G_G_G", "DeltaS1_B_B"]).replace(
        &format!(
            "interaction_id={}, interaction=\"DeltaS1_B_B\", ",
            position(&py, "DeltaS1_B_B")
        ),
        "",
    );
    let rules = vertex_rules(&stripped);
    assert!(
        rules
            .as_ref()
            .is_err_and(|e| e.contains("vertex v1 without its rule")),
        "{rules:?}"
    );
    recs.insert("blind".into(), rules);
    let err = admit(&own, &py, &recs).unwrap_err().to_string();
    assert!(
        err.contains(
            "record blind: does not say which rules it was built from (vertex v1 without its rule"
        ),
        "{err}"
    );
    // a vertex without a node statement
    let undeclared = "digraph g {\n  ext0 [style=invis];\n  ext0 -> v0 [id=0];\n}\n";
    assert!(vertex_rules(undeclared).is_err_and(|e| e.contains("vertex v0 has no node statement")));
    // the same model: the lists are not needed (the strict comparison decides alone)
    assert!(admit(&py, &py, &recs).is_ok());
    // a superset model and no record at all: nothing to check, refused
    let err = admit(&own, &py, &BTreeMap::new()).unwrap_err().to_string();
    assert!(
        err.contains("no record whose rules could be checked"),
        "{err}"
    );
}

/// Plant 3: an extra rule that shadows a rule of the loop's model (the same
/// operator and legs, another value: `DeltaS1 [B B]` given a second rule with
/// a `deltaS1` coupling) is condition (i): refused whatever the records use,
/// the group named as differing by value. Also refused: a rule the records'
/// model does not have, and a rule whose `interaction_id` disagrees with its
/// position.
#[test]
fn an_extra_rule_that_shadows_a_rule_of_the_loops_model_is_refused() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let mut doc: Value = serde_json::from_str(&py).unwrap();
    let rules = doc["vertex_rules"].as_array_mut().unwrap();
    let mut shadow = rules
        .iter()
        .find(|r| r["name"] == "DeltaS1_B_B")
        .unwrap()
        .clone();
    shadow["name"] = "DeltaS1_B_B_shadow".into();
    shadow["couplings"] = serde_json::json!([["GC_166", "GC_166"]]);
    shadow["lorentz_structures"] = serde_json::json!(["L46", "L47"]);
    rules.push(shadow);
    let shadowed = doc.to_string();
    let recs = records(&shadowed, &[("g1", &["S0_G_G_G"])]);
    let err = admit(&own, &shadowed, &recs).unwrap_err().to_string();
    assert!(
        err.contains("condition (i)")
            && err.contains("DeltaS1 [B B]: differs by value")
            && err.contains("DeltaS1_B_B_shadow"),
        "{err}"
    );
    // an unknown rule, a wrong position
    let mut recs = records(&py, &[("g1", &["S0_G_G_G"])]);
    recs.insert(
        "unknown".into(),
        Ok(vec![VertexRule {
            vertex: "v0".into(),
            rule: "S0_G_G_G_G".into(),
            index: None,
            legs: vec![],
        }]),
    );
    recs.insert(
        "moved".into(),
        Ok(vec![VertexRule {
            vertex: "v0".into(),
            rule: "S0_G_G_G".into(),
            index: Some(3),
            legs: vec![],
        }]),
    );
    let err = admit(&own, &py, &recs).unwrap_err().to_string();
    assert!(
        err.contains("record unknown: vertex v0 uses the rule S0_G_G_G_G, which the records' model does not have")
            && err.contains("record moved: vertex v0 names the rule S0_G_G_G with interaction_id Some(3)"),
        "{err}"
    );
}

/// The vertices of a generated graph as the generator writes them (a cut of
/// a two-loop `B B` graph, with a made-up number): four vertices, two invisible stubs.
#[test]
fn the_rules_of_a_generated_graph_are_read_from_its_vertices() {
    let d = r#"digraph feynkit {
  graph [feynkit_name="B_B-0123456789abcdef", symmetry_factor=1, numerator="(𝑖)*UFO::{}::GC_33^2"];
  v0 [id=0, feynkit_name="v0", interaction_id=114, interaction="S0_B_E_Ebar", numerator="UFO::{}::GC_33"];
  v1 [id=1, feynkit_name="v1", interaction_id=114, interaction="S0_B_E_Ebar", numerator="UFO::{}::GC_33"];
  v2 [id=2, feynkit_name="v2", interaction_id=146, interaction="S0_L1bar_E_H1", numerator="UFO::{}::GC_45"];
  v3 [id=3, feynkit_name="v3", interaction_id=144, interaction="S0_L1_Ebar_H1bar", numerator="UFO::{}::GC_44"];
  ext0 [style=invis];
  ext0 -> v1 [id=0, particle="B", source_slot=0, target_slot=0, external="{\"name\":\"ext0\",\"index\":0,\"state\":\"incoming\",\"connection\":0}"];
  ext1 [style=invis];
  ext1 -> v0 [id=1, particle="B", source_slot=0, target_slot=0, external="{\"name\":\"ext1\",\"index\":1,\"state\":\"incoming\",\"connection\":1}"];
  v0 -> v1 [id=2, particle="E", source_slot=2, target_slot=1, external="null"];
  v3 -> v0 [id=3, particle="E", source_slot=1, target_slot=1, external="null"];
  v1 -> v2 [id=4, particle="E", source_slot=2, target_slot=1, external="null"];
  v3 -> v2 [id=5, particle="H1", source_slot=2, target_slot=2, external="null"];
  v2 -> v3 [id=6, particle="L1", source_slot=0, target_slot=0, external="null"];
}
"#;
    let r = vertex_rules(d).unwrap();
    let got: Vec<(&str, &str, Option<usize>)> = r
        .iter()
        .map(|v| (v.vertex.as_str(), v.rule.as_str(), v.index))
        .collect();
    assert_eq!(
        got,
        [
            ("v0", "S0_B_E_Ebar", Some(114)),
            ("v1", "S0_B_E_Ebar", Some(114)),
            ("v2", "S0_L1bar_E_H1", Some(146)),
            ("v3", "S0_L1_Ebar_H1bar", Some(144)),
        ]
    );
    // the legs of v2 (S0_L1bar_E_H1 = [L1~ E H1]): L1 starts there at slot 0, E ends at 1, H1 ends at 2
    let legs: Vec<(usize, &str, bool)> = r[2]
        .legs
        .iter()
        .map(|l| (l.slot, l.particle.as_str(), l.ends_here))
        .collect();
    assert_eq!(legs, [(1, "E", true), (2, "H1", true), (0, "L1", false)]);
}

fn gz_text(name: &str) -> String {
    let raw = std::fs::read(format!(
        "{}/tests/fixtures/model_equivalence/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap();
    let mut t = String::new();
    std::io::Read::read_to_string(&mut flate2::read::GzDecoder::new(&raw[..]), &mut t).unwrap();
    t
}

/// The two whole model files and five made-up records on the records' model: their graphs name the rules listed here,
/// and their values are taken to use names chosen here. `quarks` and `leptons` use every coupling of their rules;
/// `left_out` uses fewer (a term that drops out of a value is no fault); `parameters` uses, beside its couplings, two
/// names that are no couplings; `ghost` has a vertex of the breaking.
fn whole_models_and_made_up_records() -> (String, String, BTreeMap<String, RecordRules>, BTreeMap<String, BTreeSet<String>>) {
    let own = gz_text("loop_order2.json.gz");
    let py = gz_text("python_order2.json.gz");
    let recs = records(
        &py,
        &[
            ("quarks", &["S0_B_U_Ubar", "S0_B_U_Ubar"]),
            ("leptons", &["S0_B_E_Ebar", "S0_L1bar_E_H1", "S0_L1_Ebar_H1bar"]),
            ("left_out", &["DeltaS1_B_B", "S0_B_H1_H1bar", "S0_B_H1_H1bar"]),
            ("parameters", &["S0_B_L1_L1bar", "DeltaS1_B_L1_L1bar_1"]),
            ("ghost", &["Delta1_gh_B_U_Ubar", "S0_B_U_Ubar"]),
        ],
    );
    let mut names = honest(&py, &recs);
    let fewer = names.get_mut("left_out").unwrap();
    assert!(fewer.remove("GC_314") && !fewer.is_empty());
    names.get_mut("parameters").unwrap().extend(["m2".to_owned(), "dh".to_owned()]);
    (own, py, recs, names)
}

/// The whole Python model (`a774...`) is a superset of the loop's own model of order 2 (`0b72...`): admitted for
/// records that use only rules of the loop's model, the extra groups named (`deltaS1` 150, `bd_DeltaS1` 185,
/// `bd_deltaS1` 33, 593 rules), the loop's groups equal by value (297 groups, 961 canonical terms). Plant: one record
/// whose first vertex is moved onto the `deltaS1 [B B]` rule is refused by name.
#[test]
fn made_up_records_are_admitted_with_the_whole_superset_model() {
    let (own, py, recs, names) = whole_models_and_made_up_records();
    let adm = admit_records_model(&own, &py, &recs, &names).unwrap();
    assert_eq!(adm.mode, AdmissionMode::Superset);
    assert!(adm.equivalence.own_sha256.starts_with("0b72189c"));
    assert!(
        adm.equivalence
            .records_sha256
            .starts_with("a774043481419fbe")
    );
    assert_eq!((adm.equivalence.groups, adm.equivalence.terms), (297, 961));
    let extra: BTreeMap<&str, (usize, usize)> = adm
        .extra_by_operator
        .iter()
        .map(|(k, v)| (k.as_str(), *v))
        .collect();
    assert_eq!(
        extra.keys().copied().collect::<Vec<_>>(),
        ["bd_DeltaS1", "bd_deltaS1", "deltaS1"]
    );
    assert_eq!(
        (
            extra["deltaS1"].0,
            extra["bd_DeltaS1"].0,
            extra["bd_deltaS1"].0
        ),
        (150, 185, 33)
    );
    // The extra list names the 368 extra groups and, beside them, the 3 operators only in the records' model, with
    // their bookkeeping
    let (ops, groups): (Vec<&String>, Vec<&String>) = adm
        .extra_groups
        .iter()
        .partition(|g| g.starts_with("operator "));
    assert_eq!(groups.len(), 368);
    assert_eq!(
        ops,
        [
            "operator bd_DeltaS1: only in the records' model's operators (bookkeeping \"A\"; read by the generation's selection)",
            "operator bd_deltaS1: only in the records' model's operators (bookkeeping \"A\"; read by the generation's selection)",
            "operator deltaS1: only in the records' model's operators (bookkeeping absent; read by the generation's selection)",
        ]
    );
    assert_eq!(extra.values().map(|v| v.1).sum::<usize>(), 593);
    assert_eq!((adm.records_checked, adm.vertices_checked), (5, 12));
    assert_eq!(
        adm.vertices_by_operator,
        BTreeMap::from([("Delta1".to_owned(), 1), ("DeltaS1".to_owned(), 2), ("S0".to_owned(), 9)])
    );
    // plant: one record moved onto an extra rule
    let mut planted = recs.clone();
    let id = "leptons";
    if let Some(Ok(list)) = planted.get_mut(id) {
        list[0].rule = "deltaS1_B_B".into();
        list[0].index = Some(position(&py, "deltaS1_B_B"));
    }
    let err = admit_records_model(&own, &py, &planted, &names)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!("record {id}: vertex"))
            && err.contains(
                "uses the rule deltaS1_B_B of deltaS1 [B B], which is not in the loop's model"
            ),
        "{err}"
    );
}

/// Condition (ii) ties a vertex's label to its legs and a record's value to the
/// rules it names. A label changed (an `S0_B_U_Ubar` vertex labelled
/// `S0_B_D_Dbar`, its position updated): refused, the record, the vertex, the
/// rule and the legs named. A name exchanged (the value of a record with a
/// `Delta1_gh_B_U_Ubar` vertex uses `GC_489` of the extra rule
/// `bd_DeltaS1_gh_B_U_Ubar_1` in place of its own `GC_56`): refused, the
/// coupling and its rules named. A name added (a coupling of a loop rule the
/// graph does not name): refused. A record whose value couplings were not
/// read: refused. Names left out are no fault (the test above).
#[test]
fn a_vertex_must_carry_its_rules_legs_and_a_value_its_rules_couplings() {
    let (own, py, recs, names) = whole_models_and_made_up_records();
    // a label changed
    let id = "ghost";
    let mut relabelled = recs.clone();
    if let Some(Ok(list)) = relabelled.get_mut(id) {
        let k = list.iter().position(|v| v.rule == "S0_B_U_Ubar").unwrap();
        list[k].rule = "S0_B_D_Dbar".into();
        list[k].index = Some(position(&py, "S0_B_D_Dbar"));
    }
    let err = admit_records_model(&own, &py, &relabelled, &names)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!("record {id}: vertex"))
            && err.contains("is labelled with the rule S0_B_D_Dbar [B D D~], but its legs carry")
            && err.contains("(condition (ii))"),
        "{err}"
    );
    // a name exchanged
    assert!(names[id].contains("GC_56"), "{:?}", names[id]);
    let mut exchanged = names.clone();
    let set = exchanged.get_mut(id).unwrap();
    set.remove("GC_56");
    set.insert("GC_489".into());
    let err = admit_records_model(&own, &py, &recs, &exchanged)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!(
            "record {id}: its value uses the coupling GC_489, which no rule its graph names uses"
        )) && err.contains("bd_DeltaS1_gh_B_U_Ubar_1"),
        "{err}"
    );
    // a name added: GC_30 of S0_B_U_Ubar on a record without that rule
    let bb = "leptons";
    assert!(names["quarks"].contains("GC_30") && !names[bb].contains("GC_30"));
    let mut extra = names.clone();
    extra.get_mut(bb).unwrap().insert("GC_30".into());
    let err = admit_records_model(&own, &py, &recs, &extra)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!("record {bb}: its value uses the coupling GC_30")),
        "{err}"
    );
    // the value couplings not read
    let mut missing = names.clone();
    missing.remove(bb);
    let err = admit_records_model(&own, &py, &recs, &missing)
        .unwrap_err()
        .to_string();
    assert!(
        err.contains(&format!(
            "record {bb}: the couplings of its value were not read"
        )),
        "{err}"
    );
}

/// The legs of a vertex read from its graph, slot by slot: a slot used twice,
/// a slot left empty and a wrong particle are each refused by name.
#[test]
fn the_legs_of_a_vertex_are_checked_slot_by_slot() {
    let own = fixture("loop_order2_cut.json");
    let py = fixture("python_order2_cut.json");
    let good = records(&py, &[("g", &["S0_G_G_G"])]);
    assert!(admit(&own, &py, &good).is_ok());
    let base = dot(&py, &["S0_G_G_G"]);
    for (edit, want) in [
        (("target_slot=2", "target_slot=1"), "use the slot 1 twice"),
        (
            (
                "particle=\"G\", source_slot=0, target_slot=2",
                "particle=\"B\", source_slot=0, target_slot=2",
            ),
            "carry B at the slot 2 where the rule has G",
        ),
    ] {
        let d = base.replacen(edit.0, edit.1, 1);
        assert_ne!(d, base);
        let mut recs = BTreeMap::new();
        recs.insert("g".to_owned(), vertex_rules(&d));
        let err = admit(&own, &py, &recs).unwrap_err().to_string();
        assert!(err.contains(want), "{want}: {err}");
    }
    // a slot left empty (one line removed)
    let d: String = base
        .lines()
        .filter(|l| !l.contains("target_slot=2"))
        .map(|l| format!("{l}\n"))
        .collect();
    let mut recs = BTreeMap::new();
    recs.insert("g".to_owned(), vertex_rules(&d));
    let err = admit(&own, &py, &recs).unwrap_err().to_string();
    assert!(err.contains("leave the slot 2 (G) empty"), "{err}");
    // a line end without its slot: the graph does not show its legs
    let d = base.replacen(", target_slot=0", "", 1);
    assert!(vertex_rules(&d).is_err_and(|e| e.contains("without its target_slot")));
}
