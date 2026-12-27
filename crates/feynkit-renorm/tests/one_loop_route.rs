//! Route 4 of the proofs of vanishing, `one-loop-cycle` (`feynkit_renorm::one_loop_route`), on the run's multiplet
//! model (the fixture `multiplet/sm1f_multiplet_exact_rank.json.gz`): the route's counts equal the generator's counts
//! of the order-1 plan on classes with graphs (`B B` 7, `gh_G src_G` 1, `gh_G gh_G src_gh_G` 1), it finds none on
//! classes without a graph (two of the 25 classes no other route decides, and a class route 1 proves empty), a rule
//! removed from a copy of the model empties a class with graphs (the record names the copy's digest), and the
//! refusals by name (another order, an unknown particle, a two-point propagating rule).

use std::io::Read;

use feynkit_renorm::one_loop_route::{CycleRules, ROUTE, record, search};

fn model_text() -> String {
    let p = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(p).unwrap())
        .read_to_string(&mut s)
        .unwrap();
    s
}

fn legs(t: &[&str]) -> Vec<String> {
    t.iter().map(|x| (*x).to_owned()).collect()
}

#[test]
fn the_route_counts_as_the_generator_and_finds_none_where_there_is_no_graph() {
    let text = model_text();
    let rules = CycleRules::from_text(&text).unwrap();
    assert!(
        rules.model_sha256.starts_with("829a8ed517ee"),
        "{}",
        rules.model_sha256
    );
    // the order-1 plan's counts (generator, plan3_order1.json of the run's model)
    for (t, g, want) in [
        (&["B", "B"][..], 0, 7),
        (&["gh_G", "src_G"][..], 0, 1),
        (&["gh_G", "gh_G", "src_gh_G"][..], 0, 1),
    ] {
        let s = search(&rules, &legs(t), 1, g).unwrap();
        assert_eq!(s.graphs.len(), want, "{t:?}: {:?}", s.graphs);
    }
    // two of the 25 classes without a graph and without a proof of routes 1 to 3: none here either
    for (t, g) in [
        (&["gh_G", "B", "src_G"][..], 0),
        (&["G", "gh_G", "L", "L~"][..], 1),
    ] {
        let s = search(&rules, &legs(t), 1, g).unwrap();
        assert!(s.graphs.is_empty(), "{t:?}: {:?}", s.graphs);
        let r = record(&rules, &legs(t), g, &s, "test");
        assert_eq!(r["route"], ROUTE);
        assert_eq!(r["proof"]["graphs"], 0);
        assert_eq!(r["proof"]["model_sha256"], rules.model_sha256.as_str());
    }
    // a class route 1 proves empty (src_B stands in two-leg rules only): none
    assert!(
        search(&rules, &legs(&["gh_B", "src_B"]), 1, 0)
            .unwrap()
            .graphs
            .is_empty()
    );
}

#[test]
fn a_rule_removed_from_a_copy_of_the_model_empties_a_class_and_the_refusals_are_named() {
    let text = model_text();
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    let rules_arr = doc["vertex_rules"].as_array_mut().unwrap();
    let k = rules_arr
        .iter()
        .position(|r| r["name"] == "S0_G_gh_G_src_G")
        .unwrap();
    rules_arr.remove(k);
    let planted = serde_json::to_string(&doc).unwrap();
    let pr = CycleRules::from_text(&planted).unwrap();
    let s = search(&pr, &legs(&["gh_G", "src_G"]), 1, 0).unwrap();
    assert!(
        s.graphs.is_empty(),
        "the planted copy still has {:?}",
        s.graphs
    );
    let r = record(&pr, &legs(&["gh_G", "src_G"]), 0, &s, "planted");
    assert_ne!(
        r["proof"]["model_sha256"].as_str().unwrap(),
        CycleRules::from_text(&text).unwrap().model_sha256
    );
    // refusals by name
    let mark = |mark: &str| {
        let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
        doc["extensions"]["hepkit_renorm"]["operators"]["S0"]["bookkeeping"] = mark.into();
        CycleRules::from_text(&doc.to_string())
    };
    let e = mark("a").unwrap_err();
    assert!(e.contains("operator S0: unknown bookkeeping"), "{e}");
    // a misspelt key is no missing mark
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    doc["extensions"]["hepkit_renorm"]["operators"]["S0"]["bookeeping"] = "A".into();
    let e = CycleRules::from_text(&doc.to_string()).unwrap_err();
    assert!(e.contains("operator S0: unknown name \"bookeeping\""), "{e}");
    let vetoed = |rules: &CycleRules| rules.rules.iter().filter(|r| r.bookkeeping_a).count();
    let rules = CycleRules::from_text(&text).unwrap();
    assert_eq!(vetoed(&mark("ordinary").unwrap()), vetoed(&rules));
    assert!(vetoed(&mark("A").unwrap()) > vetoed(&rules));
    let e = search(&rules, &legs(&["B", "B"]), 2, 0).unwrap_err();
    assert!(e.starts_with("OrderNotOne"), "{e}");
    let e = search(&rules, &legs(&["B", "X_unknown"]), 1, 0).unwrap_err();
    assert!(e.starts_with("UnknownParticle"), "{e}");
    let mut doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    doc["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .push(serde_json::json!(
        {"name": "planted_two_point", "particles": ["B", "B"], "loop_order": 0, "role": "tree"}));
    let two = CycleRules::from_text(&serde_json::to_string(&doc).unwrap()).unwrap();
    let e = search(&two, &legs(&["B", "B"]), 1, 0).unwrap_err();
    assert!(
        e.starts_with("IneligibleModel")
            && e.contains("TwoPointInsertion")
            && e.contains("planted_two_point"),
        "{e}"
    );
}
