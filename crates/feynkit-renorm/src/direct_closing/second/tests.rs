//! The reading of a step with two campaigns as far as it needs no run: which cut each verdict must state, and where the
//! first refusal stands. The sums of real records are tested in `forest_keys::class_records::join_tests`.

use std::path::Path;

use serde_json::{Value, json};

use super::*;
use crate::direct::DirectOptionLabel::A;
use crate::direct_closing::step::erased_key;
use crate::direct_closing::step::tests::{evidence, inputs, model, pinned, refused};
use crate::mu_ladder::binding::test_direct_verdict;

#[path = "../../../tests/class_verdict_support/mod.rs"]
mod support;
use support::{Class, World, erased, second_form, write};

const CUT_A: VertexCut = VertexCut::LoopOrderZero;
const CUT_B: VertexCut = VertexCut::Counterterms;

fn nowhere() -> &'static Path {
    Path::new("/nonexistent/second_unit")
}

fn verdict(cut: VertexCut) -> (Vec<u8>, String) {
    let mut v: Value = test_direct_verdict(&evidence());
    cut.stamp(&mut v);
    pinned(&v)
}

fn campaign<'a>((bytes, pin): &'a (Vec<u8>, String)) -> JoinedCampaign<'a> {
    JoinedCampaign {
        binding: BindingInput { bytes, pin },
        plan_file: nowhere(),
        model_file: nowhere(),
        classes_dir: nowhere(),
        class_bases: nowhere(),
        proof: PinnedFile { path: nowhere(), pin: "p" },
    }
}

/// The main verdict is campaign B's exactly when campaign A comes beside it.
#[test]
fn the_main_verdict_states_the_campaign_it_is_given_for() {
    let m = model();
    let a = verdict(CUT_A);
    for (cut, joined, name) in [
        (VertexCut::Uncut, false, "PlanUnreadable"),
        (CUT_A, false, "VertexCutAlone"),
        (CUT_B, false, "ComplementAlone"),
        (CUT_B, true, "PlanUnreadable"),
        (CUT_A, true, "WrongCampaign"),
        (VertexCut::Uncut, true, "WrongCampaign"),
    ] {
        let (b, p) = verdict(cut);
        let mut inp = inputs(&m, &b, &p, 2, 2, A);
        inp.joined = joined.then(|| campaign(&a));
        assert_eq!(main_cut(&inp), if joined { CUT_B } else { VertexCut::Uncut });
        let r = refused(&inp);
        assert!(r.refusal.to_string().contains(name), "{cut:?}, joined {joined}: {}", r.refusal);
        let want = joined.then(|| json!({"campaign_a_verdict_sha256": a.1, "campaign_b_verdict_sha256": p, "proof_sha256": "p"}));
        assert_eq!(digests(&inp), want);
    }
}

/// Every graph of a campaign's evidence has the loops of its cut: the fixture has one graph of one loop and one of two.
#[test]
fn the_evidence_of_a_campaign_lies_inside_its_cut() {
    let both = evidence();
    assert_eq!(in_campaign(&both, VertexCut::Uncut, 2), Ok(()));
    for (cut, keep, outside) in [(CUT_A, 2, "g1 in class"), (CUT_B, 1, "g2 in class")] {
        let e = in_campaign(&both, cut, 2).unwrap_err().to_string();
        assert!(e.contains("ForeignSource") && e.contains("1 graphs outside") && e.contains(outside), "{e}");
        let mut own = both.clone();
        own.eligibility.as_mut().unwrap().retain(|g| g.loops == keep);
        assert_eq!(in_campaign(&own, cut, 2), Ok(()), "{cut:?}");
    }
}

/// The rule: with a check of campaign B missing, only a provisional step may be made, and it says so.
#[test]
fn a_step_without_all_checks_of_campaign_b_is_a_trial() {
    let missing = BTreeSet::from(["graph-check".to_owned()]);
    assert_eq!((trial(&BTreeSet::new(), false), trial(&BTreeSet::new(), true)), (Ok(None), Ok(None)));
    let limit = trial(&missing, true).unwrap().unwrap();
    assert!(limit.starts_with("a trial") && limit.contains("graph-check"), "{limit}");
    assert_eq!(trial(&missing, false), Err(limit));
}

/// The two classes of a made-up campaign of packs, and its records as the step reads them.
fn packs() -> (Vec<Class>, RunGraphs) {
    let names = |class: &str, n: std::ops::Range<usize>| n.map(|k| format!("{class}-{k}")).collect::<Vec<_>>();
    let quark = Class { id: "Q_Qbar", clean: names("Q_Qbar", 2..5), own_constant: names("Q_Qbar", 0..1), in_elements: names("Q_Qbar", 1..2), ..Class::default() };
    let classes = vec![Class { id: "G_gh_G", ghost: 1, clean: names("G_gh_G", 0..2), ..Class::default() }, quark];
    let read = classes.iter().map(|c| (c.id.to_owned(), (c.ghost, c.graphs().into_iter().collect()))).collect();
    // one group in the graph's own constant, and one in an element of the graph that line 5 names
    let groups = [erased("Q_Qbar-0", "record"), erased("Q_Qbar-1", "element:3")];
    let graphs = RunGraphs(read, groups.iter().map(|g| (erased_key(&ErasedGroup::read(g, "a group").unwrap()), 1)).collect());
    (classes, graphs)
}

/// In the place of C1: the graphs that the class verdict names are those of the records, and the report says which.
#[test]
fn a_class_verdict_takes_the_place_of_the_evidence_of_a_run() {
    let dir = std::env::temp_dir().join(format!("second_class_verdict_{}", std::process::id()));
    let (classes, graphs) = packs();
    let text = "made up";
    let w = World { dir: &dir, order: 2, classes: &classes, model: text, settings: text, seal: text, chunk_table: text, plan: text };
    let admit = |change: &dyn Fn(&str, &mut Value), graphs: &RunGraphs| {
        admit_class_verdict(&ClassVerdict::admit(&write(&w, change)).unwrap(), graphs)
    };
    let report = admit(&|_, _| {}, &graphs).unwrap();
    assert_eq!(report["graphs"]["retained_in_elements_only (line 5)"], json!({"Q_Qbar": ["Q_Qbar-1"]}));
    assert_eq!((&report["graphs"]["clean"], &report["taken_over"][0][0]), (&json!(5), &json!("gate")));
    // the number of each class goes with it, and the form of the verdict: the first one has no such number, and is 0 here
    let of = |report: &Value| (report["schema"].clone(), report["equal_after_identities"].clone());
    assert_eq!(of(&report), (json!("gamma5.class-verdict/1"), json!({"G_gh_G": 0, "Q_Qbar": 0})));
    let report = admit(&|name, d| if name == "verdict" { second_form(d, "Q_Qbar", 3) }, &graphs).unwrap();
    assert_eq!(of(&report), (json!("gamma5.class-verdict/2"), json!({"G_gh_G": 0, "Q_Qbar": 3})));

    let refused = |change: &dyn Fn(&str, &mut Value), graphs: &RunGraphs, about: &[&str]| {
        let e = admit(change, graphs).unwrap_err().to_string();
        assert!(about.iter().all(|a| e.contains(a)), "{about:?}: {e}");
    };
    // the two numbers do not add up
    refused(&|name, d| if name == "gate" { d["clean"]["Q_Qbar"] = json!(2) }, &graphs, &["CleanGraphsNotAll", "Q_Qbar"]);
    // records of other graphs, another ghost number, or a class less than the verdict has
    let with = |change: &dyn Fn(&mut RunGraphs)| {
        let mut g = graphs.clone();
        change(&mut g);
        g
    };
    let nothing: &dyn Fn(&str, &mut Value) = &|_, _| {};
    let quark = "Q_Qbar";
    let other = |old: &'static str| with(&|g| {
        let ids = &mut g.0.get_mut(quark).unwrap().1;
        assert!(ids.remove(old) && ids.insert("Q_Qbar-9".into()));
    });
    refused(nothing, &other("Q_Qbar-1"), &["ForeignSource", "Q_Qbar-1"]);
    refused(nothing, &with(&|g| drop(g.0.get_mut(quark).unwrap().1.pop_last())), &["ForeignSource", quark, "5 graphs"]);
    refused(nothing, &with(&|g| g.0.get_mut("G_gh_G").unwrap().0 = 0), &["ForeignSource", "ghost number 1"]);
    refused(nothing, &with(&|g| drop(g.0.remove(quark))), &["ForeignSource", "not those of the records"]);
    // the groups that the records carry as erased
    let group = |g: Value| erased_key(&ErasedGroup::read(&g, "a group").unwrap());
    refused(nothing, &with(&|g| { g.1.remove(&group(erased("Q_Qbar-0", "record"))); }), &["ForeignSource", "Q_Qbar-0"]);
    refused(nothing, &with(&|g| { g.1.insert(group(erased("Q_Qbar-1", "record")), 1); }), &["ForeignSource", "Q_Qbar-1"]);
    refused(nothing, &with(&|g| { g.1.insert(group(erased("Q_Qbar-3", "element:0")), 1); }), &["ForeignSource", "Q_Qbar-3"]);
    // The groups of a graph in elements are held against the gate too, by their number
    let no_group = with(&|g| { g.1.remove(&group(erased("Q_Qbar-1", "element:3"))); });
    refused(nothing, &no_group, &["ForeignSource", "Q_Qbar-1: 1 retained groups by the gate, erased 0"]);
    let one_more = with(&|g| { g.1.insert(group(erased("Q_Qbar-1", "element:4")), 1); });
    refused(nothing, &one_more, &["ForeignSource", "Q_Qbar-1: 1 retained groups by the gate, erased 0 in the own constant and 2"]);
    let both = with(&|g| { g.1.insert(group(erased("Q_Qbar-0", "element:4")), 1); });
    refused(nothing, &both, &["ForeignSource", "Q_Qbar-0: 1 retained groups by the gate, erased 1 in the own constant and 1"]);
    // with that number in the gate's table the same records are right
    let two = |graph: &'static str| move |name: &str, d: &mut Value| {
        if name == "held_graphs.tsv" {
            let rows = d.as_str().unwrap().lines().map(|l| if l.contains(graph) { l.replace("\t1\t", "\t2\t") } else { l.to_owned() });
            *d = json!(rows.map(|l| l + "\n").collect::<String>());
        }
    };
    admit(&two("Q_Qbar-1"), &one_more).unwrap();
    admit(&two("Q_Qbar-0"), &both).unwrap();
    refused(nothing, &with(&|g| { g.1.insert(group(erased("Q_Qbar-1", "element:3")), 2); }), &["ForeignSource", "stated 2 times"]);
    let mut foreign = erased("Q_Qbar-1", "element:3");
    foreign["terms_sha256"] = json!("5".repeat(64));
    assert!(admit(nothing, &with(&|g| { g.1.insert(group(foreign.clone()), 1); })).unwrap_err().to_string().contains("terms_sha256"));
    let mut half = erased("Q_Qbar-0", "record");
    half["deciders"]["second_decider"] = json!("undecided");
    refused(nothing, &with(&|g| { g.1.insert(group(half.clone()), 1); }), &["FlaggedConstant", "undecided"]);
    std::fs::remove_dir_all(&dir).unwrap();
}
