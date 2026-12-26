//! The tests of `groups-gate` (`groups_gate.rs`): a first set of plants and, for every other refusal name, a clean
//! fixture that passes, the plant refused BY ITS NAME, the plant undone passing again.

use super::*;
use gammaloop_renorm::driver::BarrierRecord;

const E: &str = "engine-commit";
const T: &str = "tool-commit";

/// Every mismatch of a test, reported together at its end (a check taken out shows EVERY plant it no longer refuses,
/// not only the first: a run with mutants reads this list).
#[derive(Default)]
struct Soft(Vec<String>);

impl Soft {
    fn done(self) {
        assert!(self.0.is_empty(), "{} mismatch(es):\n{}", self.0.len(), self.0.join("\n"));
    }
}

macro_rules! soft_eq {
    ($s:ident, $left:expr, $right:expr) => {
        soft_eq!($s, $left, $right, "")
    };
    ($s:ident, $left:expr, $right:expr, $($arg:tt)+) => {{
        let (l, r) = (&$left, &$right);
        if l != r {
            $s.0.push(format!("line {}: {:?} != {:?} {}", line!(), l, r, format!($($arg)+)));
        }
    }};
}

macro_rules! soft_ok {
    ($s:ident, $cond:expr) => {
        soft_ok!($s, $cond, "")
    };
    ($s:ident, $cond:expr, $($arg:tt)+) => {{
        if !$cond {
            $s.0.push(format!("line {}: not {} {}", line!(), stringify!($cond), format!($($arg)+)));
        }
    }};
}

fn sealed() -> Sealed {
    Sealed { engine_commit: E.into(), tool_commit: T.into() }
}

fn raw(id: &str) -> RawFacts {
    RawFacts {
        id: id.into(),
        status: "ok".into(),
        state: "raw".into(),
        gammaloop_id: E.into(),
        c12_computed: Some(true),
        c12_clean: Some(true),
        c12_i: Some("pass".into()),
        c12_ii: Some("pass".into()),
        c12_failures: Some(0),
        c12_vacuous: Some(false),
        c12_examined: Some(1),
        c12_supports_empty: Some(true),
        flags_clear: Some(true),
    }
}

fn dec(g: &str, j: usize) -> String {
    decoration_id(&json!([]), &format!("{g}-{j}"))
}

fn decs(g: &str, n: usize) -> Vec<String> {
    (0..n).map(|j| dec(g, j)).collect()
}

fn con(id: &str, d: usize) -> ContractedFacts {
    ContractedFacts {
        id: id.into(),
        state: "contracted".into(),
        gammaloop_id: E.into(),
        tool_commit: T.into(),
        decorations: d,
        decoration_ids: decs(id, d),
        refused: None,
    }
}

fn receipt(slice: &[&str]) -> ChunkReceipt {
    ChunkReceipt {
        checks: UNIT_CHECKS.iter().map(|c| ((*c).to_owned(), true)).collect(),
        slice: slice.iter().map(|s| (*s).to_owned()).collect(),
        ..Default::default()
    }
}

/// A clean class of three graphs in two chunks (graphs a, b | c), decorations 2, 1, 1.
fn clean_class() -> ClassFacts {
    let ids = ["a", "b", "c"];
    let n = [("a", 2), ("b", 1), ("c", 1)];
    ClassFacts {
        id: "X_Y".into(),
        status: "generated".into(),
        total: Some(3),
        ghost_number: 0,
        chunks_planned: 2,
        chunks: vec![
            ChunkFound::Values {
                receipt: receipt(&["a", "b"]),
                raw: vec![raw("a"), raw("b")],
                contracted: vec![con("a", 2), con("b", 1)],
            },
            ChunkFound::Values { receipt: receipt(&["c"]), raw: vec![raw("c")], contracted: vec![con("c", 1)] },
        ],
        generated: Some(ids.iter().map(|s| (*s).to_owned()).collect()),
        listing_invalid: vec![],
        networks: Some(NetworkFacts {
            sequence: ids.iter().map(|s| (*s).to_owned()).collect(),
            decorations: n.iter().map(|(g, k)| ((*g).to_owned(), decs(g, *k))).collect(),
            invalid: vec![],
            ..Default::default()
        }),
        class_record: Some(ClassRecordFacts {
            sha256: "S".into(),
            engine_commit: E.into(),
            tool_commit: T.into(),
            graphs: n.iter().map(|(g, k)| ((*g).to_owned(), decs(g, *k))).collect(),
            decorations: 4,
            unclean: 0,
            keys: 2,
            witness: json!({"clean": true, "failing": [], "graphs": 3, "with_witness": 3, "vacuous": 0,
                            "ordinary_children_examined": 3}),
            header_problem: None,
        }),
        summary: Some(json!({"id": "X_Y", "state": "done", "sha256": "S", "graphs": 3, "decorations": 4, "keys": 2,
                             "unclean": 0})),
        status_entry: Some(json!({"id": "X_Y", "state": "done", "graphs_done": 3, "class_record": {"sha256": "S"},
                                  "decorations_done": 4, "chunks_done": 2})),
    }
}

fn names(r: &[Refusal]) -> Vec<&'static str> {
    let mut v: Vec<&str> = r.iter().map(|r| r.name).collect();
    v.sort();
    v.dedup();
    v
}

fn raw_mut(c: &mut ClassFacts, k: usize) -> &mut Vec<RawFacts> {
    match &mut c.chunks[k] {
        ChunkFound::Values { raw, .. } => raw,
        _ => panic!("not values"),
    }
}

fn con_mut(c: &mut ClassFacts, k: usize) -> &mut Vec<ContractedFacts> {
    match &mut c.chunks[k] {
        ChunkFound::Values { contracted, .. } => contracted,
        _ => panic!("not values"),
    }
}

fn rc_mut(c: &mut ClassFacts, k: usize) -> &mut ChunkReceipt {
    match &mut c.chunks[k] {
        ChunkFound::Values { receipt, .. } => receipt,
        _ => panic!("not values"),
    }
}

#[test]
fn a_clean_class_passes_with_its_counts() {
    let mut counts = Counts::default();
    let r = check_class(&clean_class(), &sealed(), &mut counts);
    assert!(r.is_empty(), "{r:?}");
    assert_eq!(
        counts,
        Counts {
            classes_with_graphs: 1,
            chunks: 2,
            graphs_planned: 3,
            chunks_computed: 2,
            graphs_counted: 3,
            raw_records: 3,
            contracted_lines: 3,
            decorations: 4,
            class_records: 1,
            witnesses_computed: 3,
            witnesses: [("ghost0 pass/pass".to_owned(), 3)].into(),
            ..Default::default()
        }
    );
}

type Plant = (&'static str, fn(&mut ClassFacts), &'static [&'static str]);

/// Plants every case of `plants` on the clean class: refused by exactly the names given; undone: passes again.
fn plant_all(plants: &[Plant]) {
    let mut s = Soft::default();
    for (what, plant, want) in plants {
        let mut c = clean_class();
        plant(&mut c);
        let got = check_class(&c, &sealed(), &mut Counts::default());
        let mut want = want.to_vec();
        want.sort();
        want.dedup();
        soft_eq!(s, names(&got), want, "{what}");
        // the plant undone (a fresh clean class) passes
        soft_ok!(s, check_class(&clean_class(), &sealed(), &mut Counts::default()).is_empty(), "{what}: undone");
    }
    s.done();
}

/// The first set of plants: every plant of one class is refused by its own name. Where a later check also sees
/// the plant, its name is added (marked `+`).
#[test]
fn every_planted_defect_of_a_class_is_refused_by_name() {
    let plants: &[Plant] = &[
        // + the class record's witness summary counts a witness the raw records do not have
        ("a record without a computed witness", |c| raw_mut(c, 0)[1].c12_computed = Some(false), &["WitnessNotComputed", "ClassWitnessSummary"]),
        ("a witness missing", |c| {
            let r = &mut raw_mut(c, 0)[1];
            r.c12_computed = None;
            r.c12_clean = None;
        }, &["WitnessNotComputed", "WitnessUnclean", "ClassWitnessSummary"]),
        // an unclean witness as the engine writes it: a support listed, clean false
        ("an unclean witness", |c| {
            let r = &mut raw_mut(c, 1)[0];
            r.c12_clean = Some(false);
            r.c12_supports_empty = Some(false);
        }, &["WitnessUnclean"]),
        ("not_applicable on a ghost-zero class", |c| raw_mut(c, 1)[0].c12_i = Some("not_applicable".into()), &["NotApplicableOnGhostZero"]),
        ("a record of another build", |c| raw_mut(c, 1)[0].gammaloop_id = "other".into(), &["ForeignBuild"]),
        ("a contracted line of another tool", |c| con_mut(c, 1)[0].tool_commit = "other".into(), &["ForeignBuild"]),
        ("a class record of another build", |c| c.class_record.as_mut().unwrap().engine_commit = "other".into(), &["ForeignBuild"]),
        ("a summed record among the raw ones", |c| raw_mut(c, 0)[0].state = "contracted".into(), &["RawRecordState"]),
        ("a failed record", |c| raw_mut(c, 0)[0].status = "failed".into(), &["RawRecordNotOk"]),
        // + the chunk is not its slice
        ("a raw record missing", |c| {
            raw_mut(c, 0).pop();
        }, &["RawRecordCount", "ChunkNotItsSlice", "ClassWitnessSummary", "SummaryDisagrees"]),
        ("a raw record twice", |c| {
            let r = raw_mut(c, 1)[0].clone();
            raw_mut(c, 1).push(r);
        }, &["RawRecordDuplicate", "ChunkNotItsSlice", "ClassWitnessSummary"]),
        ("a contracted line missing", |c| {
            con_mut(c, 0).pop();
        }, &["ContractedCount", "DecorationCount", "ChunkNotItsSlice", "SummaryDisagrees", "StatusDisagrees"]),
        ("a raw line among the contracted ones", |c| con_mut(c, 0)[0].state = "raw".into(), &["ContractedState"]),
        ("a decoration lost", |c| {
            let l = &mut con_mut(c, 0)[0];
            l.decorations = 1;
            l.decoration_ids.pop();
        }, &["DecorationCount", "SummaryDisagrees", "StatusDisagrees"]),
        ("a chunk without a result", |c| c.chunks[1] = ChunkFound::Missing,
            &["ChunkNotComputed", "RawRecordCount", "ContractedCount", "DecorationCount", "ClassWitnessSummary",
              "SummaryDisagrees", "StatusDisagrees"]),
        ("a refused chunk", |c| c.chunks[1] = ChunkFound::NotValues("refused: x".into()),
            &["ChunkNotComputed", "RawRecordCount", "ContractedCount", "DecorationCount", "ClassWitnessSummary",
              "SummaryDisagrees", "StatusDisagrees"]),
        ("one chunk fewer than planned", |c| c.chunks_planned = 3, &["ChunkNotComputed"]),
        ("the listing not the plan's", |c| c.total = Some(4), &["GeneratedNotThePlan", "RawRecordCount", "ContractedCount", "StatusDisagrees"]),
        ("no class record", |c| c.class_record = None, &["ClassRecordMissing", "SummaryDisagrees", "StatusDisagrees"]),
        ("a class record short of a graph", |c| {
            c.class_record.as_mut().unwrap().graphs.pop();
        }, &["ClassRecordGraphs", "DecorationCount"]),
        ("a barrier summary that disagrees", |c| {
            c.summary = Some(json!({"id": "X_Y", "state": "failed", "reason": "planted"}));
        }, &["SummaryDisagrees"]),
        ("a status that disagrees with the summary", |c| {
            c.status_entry.as_mut().unwrap()["class_record"]["sha256"] = json!("other");
        }, &["StatusDisagrees"]),
        ("a status that is not done", |c| {
            c.status_entry = Some(json!({"id": "X_Y", "state": "running", "graphs_done": 2}));
        }, &["StatusDisagrees"]),
        ("a refused class", |c| c.status = "refused".into(), &["ClassRefused"]),
    ];
    plant_all(plants);
    // not_applicable on a ghost-ONE class is the witness's rule, not a refusal
    let mut c = clean_class();
    c.ghost_number = 1;
    for k in 0..2 {
        for r in raw_mut(&mut c, k) {
            r.c12_i = Some("not_applicable".into());
        }
    }
    let mut counts = Counts::default();
    assert!(check_class(&c, &sealed(), &mut counts).is_empty());
    assert_eq!(counts.witnesses_not_applicable, 3);
    assert_eq!(counts.witnesses, BTreeMap::from([("ghost1 not_applicable/pass".to_owned(), 3)]));
}

/// (a) the unit's content: the receipt complete and of its slice, the files as the receipt hashed them, the
/// chunk's records exactly its slice (in any order), every contracted line admitted.
#[test]
fn the_units_content_is_refused_by_name() {
    let mut s = Soft::default();
    let plants: &[Plant] = &[
        ("a receipt without its records' sha256", |c| rc_mut(c, 0).incomplete.push("records_sha256 null".into()), &["ReceiptIncomplete"]),
        ("records.jsonl changed after the unit", |c| rc_mut(c, 0).changed.push(("RecordsChanged", "x".into())), &["RecordsChanged"]),
        ("contracted.jsonl changed after the unit", |c| rc_mut(c, 1).changed.push(("ContractedChanged", "x".into())), &["ContractedChanged"]),
        ("chunk_sum.json changed after the unit", |c| rc_mut(c, 1).changed.push(("ChunkSumChanged", "x".into())), &["ChunkSumChanged"]),
        ("a receipt of another slice", |c| rc_mut(c, 0).not_slice.push("first 1 (planned 0)".into()), &["ChunkNotItsSlice"]),
        // the cross-chunk swap: the class's union is unchanged, each chunk is not its slice
        ("a raw record swapped between chunks", |c| {
            let b = raw_mut(c, 0).pop().unwrap();
            let cc = raw_mut(c, 1).pop().unwrap();
            raw_mut(c, 0).push(cc);
            raw_mut(c, 1).push(b);
        }, &["ChunkNotItsSlice"]),
        ("a contracted line not admitted", |c| con_mut(c, 0)[1].refused = Some("[LabelHead] x".into()), &["ContractedNotAdmitted"]),
    ];
    plant_all(plants);
    // a resumed chunk whose rows are in another ORDER (its receipt made of that file) passes
    let mut c = clean_class();
    raw_mut(&mut c, 0).reverse();
    con_mut(&mut c, 0).reverse();
    soft_ok!(s, check_class(&c, &sealed(), &mut Counts::default()).is_empty());
    s.done();
}

/// (b) the witness by its schema.
#[test]
fn the_witness_is_read_by_its_schema() {
    let mut s = Soft::default();
    let plants: &[Plant] = &[
        ("case (i) absent (witness_i_absent)", |c| raw_mut(c, 0)[0].c12_i = None, &["WitnessCaseI"]),
        ("case (i) failed (witness_i_failed)", |c| {
            let r = &mut raw_mut(c, 0)[0];
            r.c12_i = Some("fail".into());
            r.c12_failures = Some(1);
        }, &["WitnessCaseI", "WitnessFailures"]),
        ("case (i) an unknown word", |c| raw_mut(c, 1)[0].c12_i = Some("maybe".into()), &["WitnessCaseI"]),
        ("case (ii) failed", |c| raw_mut(c, 0)[1].c12_ii = Some("fail".into()), &["WitnessCaseII"]),
        ("case (ii) absent (the ghost-zero plant: i null, ii fail)", |c| {
            let r = &mut raw_mut(c, 0)[1];
            r.c12_i = None;
            r.c12_ii = Some("fail".into());
        }, &["WitnessCaseI", "WitnessCaseII"]),
        ("failures not empty", |c| raw_mut(c, 1)[0].c12_failures = Some(1), &["WitnessFailures"]),
        ("failures not a list", |c| raw_mut(c, 1)[0].c12_failures = None, &["WitnessFailures"]),
        ("clean beside a listed support", |c| raw_mut(c, 0)[0].c12_supports_empty = Some(false), &["WitnessInconsistent"]),
        ("vacuous beside an examined child", |c| raw_mut(c, 0)[0].c12_vacuous = Some(true), &["WitnessInconsistent", "ClassWitnessSummary"]),
        ("ii vacuous beside an examined child", |c| raw_mut(c, 0)[0].c12_ii = Some("vacuous".into()), &["WitnessInconsistent"]),
        ("a witness without its counts", |c| raw_mut(c, 0)[0].c12_examined = None, &["WitnessInconsistent", "ClassWitnessSummary"]),
        ("a raw master-constant flag raised (flagged_raw)", |c| raw_mut(c, 1)[0].flags_clear = Some(false), &["RawRecordFlagged"]),
        ("no check flags", |c| raw_mut(c, 1)[0].flags_clear = None, &["RawRecordFlagged"]),
        ("the class record without its witness summary (remaining.py)", |c| c.class_record.as_mut().unwrap().witness = Value::Null, &["ClassWitnessSummary"]),
        ("the class record's witness summary not clean", |c| {
            c.class_record.as_mut().unwrap().witness["clean"] = json!(false);
        }, &["ClassWitnessSummary"]),
        ("the class record's witness summary of other counts", |c| {
            c.class_record.as_mut().unwrap().witness["vacuous"] = json!(1);
        }, &["ClassWitnessSummary"]),
    ];
    plant_all(plants);
    // case (i) pass on a ghost-ONE class: refused
    let mut c = clean_class();
    c.ghost_number = 1;
    let got = check_class(&c, &sealed(), &mut Counts::default());
    soft_eq!(s, names(&got), ["WitnessCaseI"]);
    // a vacuous witness, consistent: passes, counted by outcome
    let mut c = clean_class();
    for r in raw_mut(&mut c, 1) {
        r.c12_ii = Some("vacuous".into());
        r.c12_vacuous = Some(true);
        r.c12_examined = Some(0);
    }
    c.class_record.as_mut().unwrap().witness["vacuous"] = json!(1);
    c.class_record.as_mut().unwrap().witness["ordinary_children_examined"] = json!(2);
    let mut counts = Counts::default();
    soft_ok!(s, check_class(&c, &sealed(), &mut counts).is_empty());
    soft_eq!(s, counts.witnesses, BTreeMap::from([("ghost0 pass/pass".to_owned(), 2), ("ghost0 pass/vacuous".to_owned(), 1)]));
    s.done();
}

/// (c) the five named unit checks: a missing name and a false name each refused, the check's name in the detail.
#[test]
fn every_named_unit_check_is_required() {
    let mut s = Soft::default();
    for name in UNIT_CHECKS {
        let mut c = clean_class();
        rc_mut(&mut c, 0).checks.remove(name);
        let got = check_class(&c, &sealed(), &mut Counts::default());
        soft_eq!(s, names(&got), ["UnitCheckMissing"], "{name}");
        soft_ok!(s, got.first().is_some_and(|g| g.detail.starts_with(name) && g.unit.as_deref() == Some("X_Y#0")));
        let mut c = clean_class();
        rc_mut(&mut c, 1).checks.insert(name.into(), false);
        let got = check_class(&c, &sealed(), &mut Counts::default());
        soft_eq!(s, names(&got), ["UnitCheckFalse"], "{name}");
        soft_ok!(s, got.first().is_some_and(|g| g.detail.starts_with(name)));
    }
    // zero unit checks
    let mut c = clean_class();
    rc_mut(&mut c, 0).checks.clear();
    soft_eq!(s, check_class(&c, &sealed(), &mut Counts::default()).len(), 5);
    // another check false
    let mut c = clean_class();
    rc_mut(&mut c, 0).checks.insert("other".into(), false);
    soft_eq!(s, names(&check_class(&c, &sealed(), &mut Counts::default())), ["UnitCheckFalse"]);
    s.done();
}

/// (e) the graph set: the listing, the frozen networks, the decorations per graph.
#[test]
fn the_graph_set_is_the_frozen_one() {
    let plants: &[Plant] = &[
        ("a listing with a repeated id (listing_duplicate)", |c| c.listing_invalid.push("a (repeated)".into()), &["ListingInvalid"]),
        ("no listing", |c| c.generated = None,
            &["GeneratedNotThePlan", "ListingInvalid", "ListingNotTheNetworks", "RawRecordCount", "ContractedCount",
              "ClassRecordGraphs", "DecorationCount"]),
        // the wrong graph: an invented id in the listing, the records, the class record; the frozen networks keep
        // the real graph
        ("a graph replaced by an invented one", |c| {
            let x = "z".to_owned();
            c.generated.as_mut().unwrap()[2] = x.clone();
            rc_mut(c, 1).slice = vec![x.clone()];
            raw_mut(c, 1)[0].id = x.clone();
            con_mut(c, 1)[0] = con("z", 0);
            c.class_record.as_mut().unwrap().graphs[2] = (x, vec![]);
            c.class_record.as_mut().unwrap().decorations = 3;
            c.summary.as_mut().unwrap()["decorations"] = json!(3);
            c.status_entry.as_mut().unwrap()["decorations_done"] = json!(3);
        }, &["ListingNotTheNetworks"]),
        // (on a run the receipt's graph_ids_sha256 of chunk 0 is then not the listing's slice: ChunkNotItsSlice too)
        ("the listing in another order", |c| c.generated.as_mut().unwrap().swap(0, 1), &["ListingNotTheNetworks"]),
        ("a network line that is not valid (dot_extra_bad)", |c| c.networks.as_mut().unwrap().invalid.push("line 5: not JSON".into()), &["NetworkLineInvalid"]),
        ("no frozen networks", |c| c.networks = None, &["NetworkLineInvalid", "ListingNotTheNetworks", "DecorationCount"]),
        // the assignment of the decorations in a class: the class total kept, the decorations moved
        // between two graphs
        ("decorations moved between graphs", |c| {
            let l = &mut con_mut(c, 0)[0];
            l.decorations = 1;
            l.decoration_ids = decs("a", 1);
            let l = &mut con_mut(c, 0)[1];
            l.decorations = 2;
            l.decoration_ids = vec![dec("b", 0), dec("a", 1)];
        }, &["DecorationCount"]),
        // a decoration of another network (dot_same_count: same count, another network)
        ("a decoration of another network", |c| con_mut(c, 1)[0].decoration_ids = vec![dec("q", 0)], &["DecorationIdentity"]),
        ("a class record decoration of another network", |c| {
            c.class_record.as_mut().unwrap().graphs[1].1 = vec![dec("q", 0)];
        }, &["DecorationIdentity"]),
        ("a class record listing a graph twice (an extra zero-decoration row)", |c| {
            c.class_record.as_mut().unwrap().graphs.push(("a".into(), vec![]));
        }, &["ClassRecordGraphs"]),
        ("a class record header not the sealed one", |c| {
            c.class_record.as_mut().unwrap().header_problem = Some("ClassRecordHeader: order 3".into());
        }, &["ClassRecordHeader"]),
    ];
    plant_all(plants);
}

/// (d) the summary row and the status entry carry the counts the gate counted.
#[test]
fn the_summary_and_status_counts_are_the_counted_ones() {
    let plants: &[Plant] = &[
        ("a summary row of zero graphs", |c| c.summary.as_mut().unwrap()["graphs"] = json!(0), &["SummaryDisagrees"]),
        ("a summary row of other decorations", |c| c.summary.as_mut().unwrap()["decorations"] = json!(0), &["SummaryDisagrees"]),
        ("a summary row of other keys", |c| c.summary.as_mut().unwrap()["keys"] = json!(0), &["SummaryDisagrees"]),
        ("a summary row with unclean records", |c| c.summary.as_mut().unwrap()["unclean"] = json!(1), &["SummaryDisagrees"]),
        ("a status entry of other decorations", |c| c.status_entry.as_mut().unwrap()["decorations_done"] = json!(1), &["StatusDisagrees"]),
        ("a status entry of other chunks", |c| c.status_entry.as_mut().unwrap()["chunks_done"] = json!(1), &["StatusDisagrees"]),
    ];
    plant_all(plants);
}

#[test]
fn a_proved_empty_class_is_checked_against_the_summary_and_the_status() {
    let empty = |summary: &str, status: &str| ClassFacts {
        id: "E".into(),
        status: "proved empty".into(),
        total: None,
        ghost_number: 1,
        chunks_planned: 0,
        chunks: vec![],
        generated: None,
        listing_invalid: vec![],
        networks: None,
        class_record: None,
        summary: Some(json!({"state": summary})),
        status_entry: Some(json!({"state": status})),
    };
    let mut counts = Counts::default();
    assert!(check_class(&empty("proved_empty", "proved_empty"), &sealed(), &mut counts).is_empty());
    assert_eq!(counts.classes_proved_empty, 1);
    assert_eq!(names(&check_class(&empty("done", "proved_empty"), &sealed(), &mut counts)), ["SummaryDisagrees"]);
    assert_eq!(names(&check_class(&empty("proved_empty", "waiting"), &sealed(), &mut counts)), ["StatusDisagrees"]);
}

/// The run's checks: nothing to gate, no record, no passed barrier, a summary of other classes, a status that is
/// not finished or stale: each by name; a finished run passes.
#[test]
fn the_run_is_refused_on_nothing_and_by_name() {
    let ids: BTreeSet<String> = ["X_Y".to_owned()].into();
    let fin = json!({"state": "finished", "plan_sha256": "P", "groups": [{"id": "X_Y", "state": "done"}]});
    let ok = Counts { classes_with_graphs: 1, raw_records: 3, ..Default::default() };
    assert!(check_run(&ok, &BarrierState::Passed, &ids, &ids, Some(&fin), &fin, "P").is_empty());
    let r = check_run(&Counts::default(), &BarrierState::None, &BTreeSet::new(), &BTreeSet::new(), None, &json!({"state": "not_started"}), "P");
    assert_eq!(names(&r), ["BarrierNotPassed", "NoRecords", "NothingToGate", "StatusNotFinished"]);
    let r = check_run(&ok, &BarrierState::Failed(vec!["x".into()]), &ids, &ids, Some(&fin), &fin, "P");
    assert_eq!(names(&r), ["BarrierNotPassed"]);
    let r = check_run(&ok, &BarrierState::Passed, &BTreeSet::new(), &ids, Some(&fin), &fin, "P");
    assert_eq!(names(&r), ["SummaryDisagrees"]);
    let stale = json!({"state": "finished", "plan_sha256": "P", "groups": [{"id": "X_Y", "state": "running"}]});
    let r = check_run(&ok, &BarrierState::Passed, &ids, &ids, Some(&stale), &fin, "P");
    assert_eq!(names(&r), ["StatusDisagrees"]);
    let r = check_run(&ok, &BarrierState::Passed, &ids, &ids, Some(&fin), &fin, "Q");
    assert_eq!(names(&r), ["StatusDisagrees"]);
    // the status file written while the gate runs (`gate_pending`): the barrier passed, the gate goes on
    let gp = json!({"state": "gate_pending", "plan_sha256": "P", "groups": [{"id": "X_Y", "state": "done"}]});
    assert!(check_run(&ok, &BarrierState::Passed, &ids, &ids, Some(&gp), &fin, "P").is_empty());
    let pending = json!({"state": "barrier_pending", "plan_sha256": "P", "groups": [{"id": "X_Y", "state": "done"}]});
    let r = check_run(&ok, &BarrierState::Passed, &ids, &ids, Some(&pending), &pending, "P");
    assert_eq!(names(&r), ["StatusNotFinished"]);
}

/// (d) the summary's rows and totals, the status file's totals.
#[test]
fn the_summary_rows_and_the_totals_are_checked() {
    let mut s = Soft::default();
    let counts = Counts {
        classes_with_graphs: 1,
        classes_proved_empty: 1,
        graphs_planned: 3,
        graphs_counted: 3,
        decorations: 4,
        ..Default::default()
    };
    let run = ["X_Y".to_owned(), "E".to_owned()];
    let summary = json!({"groups": [{"id": "X_Y", "state": "done"}, {"id": "E", "state": "proved_empty"}],
                         "done": 1, "proved_empty": 1, "failed": 0, "partial": 0, "refused": 0});
    let status = json!({"totals": {"groups": {"done": 1, "proved_empty": 1, "failed": 0},
                                   "graphs": {"total": 3, "done": 3}, "decorations_done": 4}});
    soft_ok!(s, check_totals(Some(&summary), Some(&status), &run, &counts).is_empty());
    let with = |f: &dyn Fn(&mut Value)| {
        let mut s = summary.clone();
        f(&mut s);
        names(&check_totals(Some(&s), Some(&status), &run, &counts))
    };
    // summary_duplicate: a failed row before the good one
    soft_eq!(s, 
        with(&|s| s["groups"].as_array_mut().unwrap().insert(0, json!({"id": "X_Y", "state": "failed"}))),
        ["SummaryRows"]
    );
    soft_eq!(s, with(&|s| s["groups"].as_array_mut().unwrap().push(json!({"id": "W", "state": "done"}))), ["SummaryRows"]);
    soft_eq!(s, with(&|s| { s["groups"].as_array_mut().unwrap().pop(); }), ["SummaryRows"]);
    soft_eq!(s, with(&|s| s["done"] = json!(2)), ["SummaryDisagrees"]);
    soft_eq!(s, names(&check_totals(None, Some(&status), &run, &counts)), ["SummaryRows"]);
    // stale_status_totals: the status file's totals
    let mut st = status.clone();
    st["totals"]["graphs"]["done"] = json!(2);
    soft_eq!(s, names(&check_totals(Some(&summary), Some(&st), &run, &counts)), ["StatusDisagrees"]);
    let mut st = status.clone();
    st["totals"]["decorations_done"] = json!(5);
    soft_eq!(s, names(&check_totals(Some(&summary), Some(&st), &run, &counts)), ["StatusDisagrees"]);
    s.done();
}

/// (d) a class record outside the expected classes with graphs (extra_class, empty_claim).
#[test]
fn a_class_record_of_no_expected_class_is_refused() {
    let mut s = Soft::default();
    let generated: BTreeSet<String> = ["X_Y".to_owned()].into();
    soft_ok!(s, check_class_dirs(&["X_Y".into()], &generated).is_empty());
    let r = check_class_dirs(&["X_Y".into(), "E".into()], &generated);
    soft_eq!(s, names(&r), ["UnexpectedClassRecord"]);
    soft_eq!(s, r.first().and_then(|g| g.class.as_deref()), Some("E"));
    s.done();
}

/// (g) the sealed profile's totals, against the plan over the selection and against what was counted.
#[test]
fn the_sealed_totals_are_required() {
    let mut s = Soft::default();
    let c = Counts {
        classes_with_graphs: 18,
        classes_proved_empty: 2,
        graphs_planned: 20294,
        graphs_counted: 20294,
        chunks: 55,
        chunks_computed: 55,
        ..Default::default()
    };
    let a = Expect { generated: 18, empty: 2, graphs: 20294, chunks: 55 };
    soft_ok!(s, check_expected(&a, &c).is_empty());
    // a run of a smaller selection is not the full run
    let full = Expect { generated: 227, empty: 29, graphs: 289522, chunks: 727 };
    soft_eq!(s, names(&check_expected(&full, &c)), ["ExpectedTotals"]);
    for e in [
        Expect { generated: 17, ..a },
        Expect { empty: 3, ..a },
        Expect { graphs: 20293, ..a },
        Expect { chunks: 54, ..a },
    ] {
        soft_eq!(s, names(&check_expected(&e, &c)), ["ExpectedTotals"], "{e:?}");
    }
    // counted on disk short of the plan
    let short = Counts { chunks_computed: 54, ..c.clone() };
    soft_eq!(s, names(&check_expected(&a, &short)), ["ExpectedTotals"]);
    s.done();
}

/// (g) the selection: whole classes of the plan, each once, strings only.
#[test]
fn the_selection_is_checked() {
    let mut s = Soft::default();
    let plan: Vec<String> = ["A", "B", "C"].iter().map(|s| (*s).to_owned()).collect();
    let sel = |s: &str| -> toml::Value { toml::from_str::<toml::Table>(&format!("g = {s}")).unwrap()["g"].clone() };
    let (r, set) = check_selection(None, &plan);
    soft_ok!(s, r.is_empty() && set.is_none());
    let (r, set) = check_selection(Some(&sel("[\"A\", \"C\"]")), &plan);
    soft_ok!(s, r.is_empty());
    soft_eq!(s, set.map(|x| x.len()), Some(2));
    soft_eq!(s, names(&check_selection(Some(&sel("[\"A\", \"Z\"]")), &plan).0), ["SelectionInvalid"]);
    soft_eq!(s, names(&check_selection(Some(&sel("[\"A\", \"A\"]")), &plan).0), ["SelectionInvalid"]);
    soft_eq!(s, names(&check_selection(Some(&sel("[\"A\", 3]")), &plan).0), ["SelectionInvalid"]);
    soft_eq!(s, names(&check_selection(Some(&sel("\"A\"")), &plan).0), ["SelectionInvalid"]);
    soft_eq!(s, names(&check_selection(Some(&sel("[\"A#0\"]")), &plan).0), ["PartialSelection"]);
    s.done();
}

/// (g) the frozen identity: byte-equal to the sealed copy, the files' identifiers recomputed, the commits.
#[test]
fn the_frozen_identity_is_the_sealed_one() {
    let mut s = Soft::default();
    let sealed_doc = json!({"engine_commit": E, "contraction_tool_commit": T, "model_sha256": "m", "runner_sha256": "r"});
    let bytes = serde_json::to_vec_pretty(&sealed_doc).unwrap();
    let now: std::result::Result<Value, String> = Ok(sealed_doc.clone());
    soft_ok!(s, check_frozen_identity(Some(&bytes), &bytes, &now, &sealed()).is_empty());
    let mut other = bytes.clone();
    other.push(b'\n');
    soft_eq!(s, names(&check_frozen_identity(Some(&other), &bytes, &now, &sealed())), ["FrozenNotSealed"]);
    soft_eq!(s, names(&check_frozen_identity(None, &bytes, &now, &sealed())), ["FrozenNotSealed"]);
    let mut changed = sealed_doc.clone();
    changed["model_sha256"] = json!("m2");
    changed["runner_sha256"] = json!("r2");
    let r = check_frozen_identity(Some(&bytes), &bytes, &Ok(changed), &sealed());
    soft_eq!(s, names(&r), ["FrozenFileChanged"]);
    soft_eq!(s, r.len(), 2, "one refusal per identifier: {r:?}");
    let r = check_frozen_identity(Some(&bytes), &bytes, &Err("no model".into()), &sealed());
    soft_eq!(s, names(&r), ["FrozenFileChanged"]);
    let other_build = Sealed { engine_commit: "x".into(), tool_commit: T.into() };
    soft_eq!(s, names(&check_frozen_identity(Some(&bytes), &bytes, &now, &other_build)), ["ForeignBuild"]);
    s.done();
}

/// (e) the DOT-only directory is exactly the sealed inventory.
#[test]
fn the_dot_only_inventory_is_exact() {
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let d = dir.path();
    std::fs::create_dir_all(d.join("A")).unwrap();
    std::fs::write(d.join("class_bases.jsonl"), "x\n").unwrap();
    std::fs::write(d.join("A").join("networks.jsonl"), "n\n").unwrap();
    let list = |d: &Path| {
        format!(
            "{}  class_bases.jsonl\n{}  A/networks.jsonl\n",
            sha256_file(&d.join("class_bases.jsonl")).unwrap(),
            sha256_file(&d.join("A").join("networks.jsonl")).unwrap()
        )
    };
    let l = list(d);
    soft_ok!(s, check_dot_only_inventory(&l, d).is_empty());
    // dot_extra_bad / dot_same_count: a changed file
    std::fs::write(d.join("A").join("networks.jsonl"), "n\nbad\n").unwrap();
    soft_eq!(s, names(&check_dot_only_inventory(&l, d)), ["DotOnlyInventory"]);
    std::fs::write(d.join("A").join("networks.jsonl"), "n\n").unwrap();
    soft_ok!(s, check_dot_only_inventory(&l, d).is_empty());
    // an extra file, a missing file, a symlink, an empty directory
    std::fs::write(d.join("A").join("extra.jsonl"), "e\n").unwrap();
    soft_eq!(s, names(&check_dot_only_inventory(&l, d)), ["DotOnlyInventory"]);
    std::fs::remove_file(d.join("A").join("extra.jsonl")).unwrap();
    std::fs::remove_file(d.join("class_bases.jsonl")).unwrap();
    soft_eq!(s, names(&check_dot_only_inventory(&l, d)), ["DotOnlyInventory"]);
    std::os::unix::fs::symlink(d.join("A").join("networks.jsonl"), d.join("class_bases.jsonl")).unwrap();
    soft_eq!(s, names(&check_dot_only_inventory(&l, d)), ["DotOnlyInventory"]);
    std::fs::remove_file(d.join("class_bases.jsonl")).unwrap();
    std::fs::write(d.join("class_bases.jsonl"), "x\n").unwrap();
    std::fs::create_dir(d.join("B")).unwrap();
    soft_eq!(s, names(&check_dot_only_inventory(&l, d)), ["DotOnlyInventory"]);
    std::fs::remove_dir(d.join("B")).unwrap();
    soft_ok!(s, check_dot_only_inventory(&l, d).is_empty());
    soft_eq!(s, names(&check_dot_only_inventory("not a list\n", d)), ["DotOnlyInventory"]);
    s.done();
}

fn record(checks: &[(&str, bool)], state_hash: &str) -> BarrierRecord {
    BarrierRecord {
        phase: PHASE.into(),
        state_hash: state_hash.into(),
        outputs: Default::default(),
        checks: checks.iter().map(|(k, v)| ((*k).to_owned(), *v)).collect(),
        notes: Default::default(),
        model: None,
        incomplete: Default::default(),
        store: Default::default(),
        store_sha256: String::new(),
        sums_sha256: String::new(),
        input_shas: [("plan".to_owned(), "p".to_owned())].into(),
        output_files: Some(Default::default()),
        duplicate_deliveries: 0,
        side_files: None,
        record_sha256: String::new(),
    }
}

/// (c), (d), (f) the barrier record: of this plan, of the scan's state now, its two named checks, its files.
#[test]
fn the_barrier_record_is_checked_by_content() {
    let mut s = Soft::default();
    let both: Vec<(&str, bool)> = BARRIER_CHECKS.iter().map(|c| (*c, true)).collect();
    let shas: BTreeMap<String, String> = [("plan".to_owned(), "p".to_owned())].into();
    let ok = Ok(Some(record(&both, "S")));
    soft_ok!(s, check_barrier(&ok, true, Some(("S", &shas)), None).is_empty());
    soft_eq!(s, names(&check_barrier(&Ok(None), true, Some(("S", &shas)), None)), ["BarrierNotPassed"]);
    soft_eq!(s, names(&check_barrier(&Err("damaged".into()), true, Some(("S", &shas)), None)), ["BarrierNotPassed"]);
    soft_eq!(s, names(&check_barrier(&ok, false, Some(("S", &shas)), None)), ["BarrierNotPassed"]);
    // the scan's state now differs (stale_result, recent_result, a quarantine planted after the barrier)
    soft_eq!(s, names(&check_barrier(&ok, true, Some(("T", &shas)), None)), ["BarrierStateChanged"]);
    let other: BTreeMap<String, String> = [("plan".to_owned(), "q".to_owned())].into();
    soft_eq!(s, names(&check_barrier(&ok, true, Some(("S", &other)), None)), ["BarrierStateChanged"]);
    // zero barrier checks; one missing; one false
    let r = check_barrier(&Ok(Some(record(&[], "S"))), true, Some(("S", &shas)), None);
    soft_eq!(s, names(&r), ["BarrierCheckMissing"]);
    soft_eq!(s, r.len(), 2);
    for name in BARRIER_CHECKS {
        let mut c = both.clone();
        c.retain(|(k, _)| *k != name);
        let r = check_barrier(&Ok(Some(record(&c, "S"))), true, Some(("S", &shas)), None);
        soft_eq!(s, names(&r), ["BarrierCheckMissing"], "{name}");
        soft_ok!(s, r.first().is_some_and(|g| g.detail.starts_with(name)));
        let mut c = both.clone();
        c.iter_mut().filter(|(k, _)| *k == name).for_each(|x| x.1 = false);
        let r = check_barrier(&Ok(Some(record(&c, "S"))), true, Some(("S", &shas)), None);
        soft_eq!(s, names(&r), ["BarrierCheckFalse", "BarrierNotPassed"], "{name}");
    }
    // The outputs are not the files the record lists
    soft_eq!(s, names(&check_barrier(&ok, true, Some(("S", &shas)), Some("the output file x changed"))), ["BarrierOutputsChanged"]);
    s.done();
}

/// (f) the driver's scan: the build, completeness, corruption, quarantine, second deliveries.
#[test]
fn the_current_results_are_read_as_the_driver_reads_them() {
    let mut s = Soft::default();
    let clean = ScanFacts { build_recorded: true, complete: true, ..Default::default() };
    soft_ok!(s, check_scan(&clean).is_empty());
    let with = |f: &dyn Fn(&mut ScanFacts)| {
        let mut s = clean.clone();
        f(&mut s);
        names(&check_scan(&s))
    };
    soft_eq!(s, with(&|s| s.build_recorded = false), ["BuildRecordMissing"]);
    soft_eq!(s, with(&|s| s.build_problems.push("wrong_exe".into())), ["WorkerExecutableChanged"]);
    soft_eq!(s, with(&|s| { s.complete = false; s.remaining.push("unit:X_Y#0".into()) }), ["PhaseIncomplete"]);
    soft_eq!(s, with(&|s| s.corrupt.push("results/x".into())), ["ResultCorrupt"]);
    soft_eq!(s, with(&|s| s.quarantined.push(("X_Y#0".into(), "planted".into()))), ["UnitQuarantined"]);
    soft_eq!(s, with(&|s| s.second_deliveries.push("X_Y#0".into())), ["SecondDelivery"]);
    s.done();
}

fn gate_args(run: &Path, dir: &Path) -> GateArgs {
    let frozen = dir.join("frozen.json");
    let list = dir.join("dot_only.sha256");
    std::fs::write(&frozen, "{}").unwrap();
    std::fs::write(&list, "").unwrap();
    GateArgs {
        run: run.to_path_buf(),
        sealed: sealed(),
        frozen,
        dot_only_list: list,
        expect: Expect { generated: 1, empty: 0, graphs: 1, chunks: 1 },
        attempt: "A1".into(),
    }
}

/// An empty directory is refused by name, and the verdict says so (never an error, never a pass).
#[test]
fn an_empty_directory_is_refused_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let run = dir.path().join("run");
    std::fs::create_dir_all(&run).unwrap();
    let (doc, passed) = gate_run(&gate_args(&run, dir.path())).unwrap();
    assert!(!passed);
    assert_eq!(doc["verdict"], "refused");
    assert_eq!(doc["format"], GATE_SCHEMA);
    assert_eq!(doc["attempt"], "A1");
    assert_eq!(doc["refusals_by_name"], json!({"NoRun": 1, "NothingToGate": 1}));
    // a run of a plan that is not /3 (a component run)
    std::fs::write(run.join("config.toml"), "[inputs]\nplan = \"plan.json\"\n[backend]\nname = \"groups\"\nmax_graphs_per_chunk = 10\n").unwrap();
    std::fs::write(run.join("plan.json"), "{\"format\": \"gamma5-twoloop-plan/2\", \"groups\": []}").unwrap();
    let (doc, passed) = gate_run(&gate_args(&run, dir.path())).unwrap();
    assert!(!passed);
    assert_eq!(doc["refusals_by_name"], json!({"NotMultiplet": 1}));
}

/// The command line: the old verdict is removed FIRST, even when the arguments are bad; a missing, repeated,
/// valueless or unknown option is an error (exit 1, no verdict); `--help` lists the names.
#[test]
fn the_old_verdict_goes_first_and_the_arguments_are_strict() {
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("verdict.json");
    let sv = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_owned()).collect() };
    for bad in [
        sv(&["--out", "OUT"]),
        sv(&["--out", "OUT", "--bogus", "x"]),
        sv(&["--out", "OUT", "--run", "R", "--run", "R"]),
        sv(&["--out", "OUT", "--run"]),
    ] {
        std::fs::write(&out, "{\"verdict\": \"pass\"}").unwrap();
        let args: Vec<String> = bad.iter().map(|a| if a == "OUT" { out.display().to_string() } else { a.clone() }).collect();
        soft_ok!(s, gate_main(&args).is_err(), "{args:?}");
        soft_ok!(s, !out.exists(), "the old verdict survived {args:?}");
    }
    // a complete command line on an empty directory: refused (exit 2), a verdict of format /2
    let run = dir.path().join("run");
    std::fs::create_dir_all(&run).unwrap();
    let a = gate_args(&run, dir.path());
    let full: Vec<String> = [
        ("--run", run.display().to_string()),
        ("--out", out.display().to_string()),
        ("--engine-commit", E.into()),
        ("--tool-commit", T.into()),
        ("--frozen", a.frozen.display().to_string()),
        ("--dot-only-list", a.dot_only_list.display().to_string()),
        ("--expect-generated", "1".into()),
        ("--expect-empty", "0".into()),
        ("--expect-graphs", "1".into()),
        ("--expect-chunks", "1".into()),
        ("--attempt", "A1".into()),
    ]
    .into_iter()
    .flat_map(|(k, v)| [k.to_owned(), v])
    .collect();
    soft_eq!(s, gate_main(&full).unwrap_or(-1), 2);
    let v: Value = std::fs::read(&out).ok().and_then(|b| serde_json::from_slice(&b).ok()).unwrap_or(Value::Null);
    soft_eq!(s, v["format"], VERDICT_FORMAT);
    soft_eq!(s, v["verdict"], "refused");
    // a non-integer total
    let mut bad = full.clone();
    let i = bad.iter().position(|x| x == "--expect-graphs").unwrap();
    bad[i + 1] = "many".into();
    soft_ok!(s, gate_main(&bad).is_err());
    soft_ok!(s, !out.exists());
    soft_ok!(s, usage().contains("UnitQuarantined") && usage().contains(BARRIER_NOT_PASSED));
    s.done();
}

/// `groups-status --gate-verdict FILE --attempt ID`: `finished` only for a verdict that BINDS (format /2, the
/// attempt, the plan, the barrier record, the outputs) and says pass; a binding refused one is `gate_failed`; every
/// other case `gate_pending`, by name; a state other than `finished` is kept. No modification time is read.
#[test]
fn finished_is_shown_only_for_a_binding_verdict() {
    use crate::groups_status::gate_state;
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let v = dir.path().join("verdict.json");
    let binding = json!({"plan_sha256": "P", "barrier_sha256": "B", "outputs_digest": "O"});
    let good = json!({"format": VERDICT_FORMAT, "verdict": "pass", "attempt": "A1", "plan_sha256": "P",
                      "barrier_sha256": "B", "outputs_digest": "O", "refusals": [], "refusals_total": 0,
                      "refusals_by_name": {}});
    for st in ["running", "paused", "barrier_failed", "barrier_pending", "not_started"] {
        soft_eq!(s, gate_state(st, &v, "A1", &binding), (st.to_owned(), None));
    }
    let state = |doc: Option<&str>| {
        match doc {
            Some(d) => std::fs::write(&v, d).unwrap(),
            None => {
                let _ = std::fs::remove_file(&v);
            }
        }
        gate_state("finished", &v, "A1", &binding)
    };
    let with = |k: &str, x: Value| {
        let mut d = good.clone();
        d[k] = x;
        d.to_string()
    };
    soft_eq!(s, state(Some(&good.to_string())).0, "finished");
    // each way a verdict fails to bind: (what, the verdict file, a word of the note)
    let cases: Vec<(&str, Option<String>, &str)> = vec![
        ("no verdict", None, "no verdict"),
        ("a verdict cut half way", Some("{\"verdict\": \"pa".into()), "unreadable"),
        // the minimal foreign pass
        ("{\"verdict\":\"pass\"}", Some(json!({"verdict": "pass"}).to_string()), "format"),
        ("the format /1", Some(with("format", json!("gamma5.multiplet.run_gate/1"))), "format"),
        ("another attempt", Some(with("attempt", json!("A0"))), "another attempt"),
        ("another plan", Some(with("plan_sha256", json!("Q"))), "another plan"),
        ("another barrier record", Some(with("barrier_sha256", json!("C"))), "another barrier record"),
        // A class record removed after a real pass changes the outputs digest
        ("other outputs", Some(with("outputs_digest", json!("O2"))), "other outputs"),
        ("a pass with refusals", Some(with("refusals", json!([{"name": "NoRecords"}]))), "neither"),
        ("neither pass nor refused", Some(with("verdict", json!("maybe"))), "neither"),
    ];
    for (what, doc, word) in &cases {
        let (st, note) = state(doc.as_deref());
        soft_eq!(s, st, "gate_pending", "{what}");
        soft_ok!(s, note.as_deref().is_some_and(|n| n.contains(word)), "{what}: {note:?}");
    }
    // a refused verdict that binds: gate_failed, its names in the note
    let refused = json!({"format": VERDICT_FORMAT, "verdict": "refused", "attempt": "A1", "plan_sha256": "P",
                         "barrier_sha256": "B", "outputs_digest": "O", "refusals_by_name": {"NoRecords": 1}});
    let (st, note) = state(Some(&refused.to_string()));
    soft_eq!(s, st, "gate_failed");
    soft_ok!(s, note.as_deref().is_some_and(|n| n.contains("NoRecords")));
    // a status without a binding (it was not computed): never finished
    std::fs::write(&v, good.to_string()).unwrap();
    soft_eq!(s, gate_state("finished", &v, "A1", &Value::Null).0, "gate_pending");
    s.done();
}

/// A pass binds only with no refusal by ANY count. The verdict that the gate itself writes, of a run that it refuses,
/// made a pass here (no refusal, and digests of a barrier record and of outputs), is `finished` through the reader; each
/// planted variant of it (a total above 0, a name counted, each of the three fields missing, each mistyped) is
/// `gate_pending`, never a pass.
fn pass_arm_state(change: impl Fn(&mut Value)) -> (String, Option<String>) {
    use crate::groups_status::gate_state;
    let dir = tempfile::tempdir().unwrap();
    let (mut doc, passed) = early_run(dir.path(), "settings.toml", "[global.generation.uv]\ngenerate_integrated = true\n", None);
    assert!(!passed && doc["refusals_total"] == 1 && doc["format"] == VERDICT_FORMAT, "{doc}");
    let made = [("verdict", json!("pass")), ("refusals", json!([])), ("refusals_total", json!(0)), ("refusals_by_name", json!({})),
                ("barrier_sha256", json!(sha256_hex(b"a barrier record"))), ("outputs_digest", json!(sha256_hex(b"outputs")))];
    for (member, value) in made {
        *doc.get_mut(member).unwrap_or_else(|| panic!("the gate writes no {member}")) = value;
    }
    let binding = json!({"plan_sha256": doc["plan_sha256"], "barrier_sha256": doc["barrier_sha256"],
                         "outputs_digest": doc["outputs_digest"]});
    let attempt = doc["attempt"].as_str().unwrap().to_owned();
    change(&mut doc);
    let v = dir.path().join("verdict.json");
    std::fs::write(&v, doc.to_string()).unwrap();
    gate_state("finished", &v, &attempt, &binding)
}

fn assert_pending(change: impl Fn(&mut Value)) {
    let (st, note) = pass_arm_state(change);
    assert_eq!(st, "gate_pending", "{note:?}");
    assert!(note.is_some_and(|n| n.contains("neither a pass without refusals")));
}

#[test]
fn a_pass_verdict_is_finished_through_the_reader() {
    let (st, note) = pass_arm_state(|_| {});
    assert_eq!((st.as_str(), note.as_deref()), ("finished", Some("end gate passed")));
}

#[test]
fn a_pass_with_a_refusal_total_above_zero_is_pending() {
    assert_pending(|d| d["refusals_total"] = json!(1));
}

#[test]
fn a_pass_with_a_refusal_name_counted_is_pending() {
    assert_pending(|d| d["refusals_by_name"] = json!({"NoRecords": 1}));
}

#[test]
fn a_pass_without_its_refusal_list_is_pending() {
    assert_pending(|d| {
        d.as_object_mut().unwrap().remove("refusals");
    });
}

#[test]
fn a_pass_without_its_refusal_total_is_pending() {
    assert_pending(|d| {
        d.as_object_mut().unwrap().remove("refusals_total");
    });
}

#[test]
fn a_pass_without_its_refusal_names_is_pending() {
    assert_pending(|d| {
        d.as_object_mut().unwrap().remove("refusals_by_name");
    });
}

// The mistyped fields: one test per planted verdict file.
#[test]
fn a_pass_with_an_object_as_its_refusal_list_is_pending() {
    assert_pending(|d| d["refusals"] = json!({}));
}

#[test]
fn a_pass_with_a_string_as_its_refusal_list_is_pending() {
    assert_pending(|d| d["refusals"] = json!("none"));
}

#[test]
fn a_pass_with_a_string_refusal_total_is_pending() {
    assert_pending(|d| d["refusals_total"] = json!("0"));
}

#[test]
fn a_pass_with_a_float_refusal_total_is_pending() {
    assert_pending(|d| d["refusals_total"] = json!(0.0));
}

#[test]
fn a_pass_with_a_negative_refusal_total_is_pending() {
    assert_pending(|d| d["refusals_total"] = json!(-1));
}

#[test]
fn a_pass_with_a_null_refusal_total_is_pending() {
    assert_pending(|d| d["refusals_total"] = Value::Null);
}

#[test]
fn a_pass_with_a_list_as_its_refusal_names_is_pending() {
    assert_pending(|d| d["refusals_by_name"] = json!([]));
}

#[test]
fn a_pass_with_a_string_as_its_refusal_names_is_pending() {
    assert_pending(|d| d["refusals_by_name"] = json!("none"));
}

/// The plan's stage scope is read (absent: `full`; unreadable: `UnknownStageScope`, read as `full`), and each row is
/// placed by its stage or refused by name.
#[test]
fn the_plans_stage_scope_is_read_and_each_row_placed_by_name() {
    use feynkit_renorm::group_plan::StageScope;
    let mut r = Vec::new();
    assert_eq!(plan_stage_scope(&json!({"format": "x"}), &mut r), StageScope::Full);
    assert_eq!(plan_stage_scope(&json!({"stage_scope": "stages_1_2"}), &mut r), StageScope::Stages12);
    assert!(r.is_empty());
    assert_eq!(plan_stage_scope(&json!({"stage_scope": "stages_9"}), &mut r), StageScope::Full);
    assert_eq!(names(&r), ["UnknownStageScope"]);
    let s = StageScope::Stages12;
    assert!(stage_admits(s, "g1", &json!("2a"), true).unwrap());
    assert!(!stage_admits(s, "g4", &json!("4"), false).unwrap());
    let out = stage_admits(s, "g4", &json!("4"), true).unwrap_err();
    assert_eq!((out.name, out.class.as_deref()), ("StageOutOfScope", Some("g4")));
    assert_eq!(stage_admits(s, "g0", &Value::Null, false).unwrap_err().name, "UnlistedStageInScope");
    assert_eq!(stage_admits(s, "g9", &json!("9z"), false).unwrap_err().name, "UnknownStageScope");
    // `full` places every row, a row without a stage included
    assert!(stage_admits(StageScope::Full, "g0", &Value::Null, true).unwrap());
}

/// The plan's vertex cut is read, must be the config's, and an unreadable one of either is refused by name.
#[test]
fn the_plans_vertex_cut_is_read_and_must_be_the_configs() {
    let table = |t: &str| toml::from_str::<toml::Table>(t).unwrap();
    let (none, zero, one) = (table(""), table("max_vertex_loop_order = 0"), table("max_vertex_loop_order = 1"));
    let read = |plan: Value, backend: &toml::Table| {
        let mut r = Vec::new();
        let cut = plan_vertex_cut(&plan, backend, &mut r);
        (cut, names(&r).iter().map(|n| (*n).to_owned()).collect::<Vec<_>>())
    };
    let cut = VertexCut::LoopOrderZero;
    assert_eq!(read(json!({"order": 3}), &none), (VertexCut::Uncut, vec![]));
    assert_eq!(read(json!({"max_vertex_loop_order": 0}), &zero), (cut, vec![]));
    assert_eq!(read(json!({"max_vertex_loop_order": 0}), &none), (cut, vec!["VertexCutNotTheRuns".to_owned()]));
    assert_eq!(read(json!({}), &zero), (VertexCut::Uncut, vec!["VertexCutNotTheRuns".to_owned()]));
    assert_eq!(read(json!({"max_vertex_loop_order": 1}), &none).1, ["UnknownVertexCut"]);
    assert_eq!(read(json!({"max_vertex_loop_order": null}), &none).1, ["UnknownVertexCut"]);
    assert_eq!(read(json!({"max_vertex_loop_order": 0}), &one), (cut, vec!["UnknownVertexCut".to_owned()]));
    let rest = table("min_vertex_loop_order = 1");
    assert_eq!(read(json!({"min_vertex_loop_order": 1}), &rest), (VertexCut::Counterterms, vec![]));
    assert_eq!(read(json!({"max_vertex_loop_order": 0}), &rest), (cut, vec!["VertexCutNotTheRuns".to_owned()]));
}

/// Every graph of a class against the cut, from the frozen networks and the run model's loop orders: a graph with a
/// counterterm vertex smuggled in, a graph of fewer loops, a graph missing or added, lines that disagree, a rule the
/// model does not have, and evidence that is absent are each refused by name.
#[test]
fn every_graph_of_a_class_is_checked_against_the_vertex_cut() {
    let file = Path::new(env!("CARGO_MANIFEST_DIR")).join("../gammalooprs/tests/resources/uv_bmhv/chiral_qed/chiral_qed_model.json");
    let model = crate::direct_fill::eligibility_model(&file);
    let rules = model.as_ref().unwrap().vertex_rules();
    let of = |l: u32| rules.iter().find(|r| r.loop_order == l).unwrap().name.to_string();
    let (tree, counterterm) = (of(0), of(1));
    let dir = tempfile::tempdir().unwrap();
    let check_in = |model: &std::result::Result<_, String>, cut: VertexCut, graphs: &[(&str, u64, u64, &str)], total: usize| {
        let lines: Vec<String> = graphs
            .iter()
            .map(|(g, loops, label, rule)| {
                json!({"class": "G_G", "graph": g, "loops": loops, "labels": [[label, 0]],
                       "network": {"sha256": format!("{g}{label}")},
                       "occurrences": [{"vertex": 0, "rule": tree}, {"vertex": 1, "rule": rule}]})
                .to_string()
            })
            .collect();
        let path = dir.path().join("networks.jsonl");
        std::fs::write(&path, lines.join("\n")).unwrap();
        let n = read_networks(&path, "G_G").expect("read");
        let (passed, r) = check_vertex_cut(cut, 2, "G_G", 0, Some(total), Some(&n), model);
        (passed, r.iter().map(|x| x.name).collect::<Vec<_>>(), r.first().map(|x| x.detail.clone()).unwrap_or_default())
    };
    let check_cut = |cut: VertexCut, graphs: &[(&str, u64, u64, &str)], total: usize| check_in(&model, cut, graphs, total);
    let check = |graphs: &[(&str, u64, u64, &str)], total: usize| check_cut(VertexCut::LoopOrderZero, graphs, total);
    let t = tree.as_str();
    let clean = [("g1", 2, 1, t), ("g1", 2, 2, t), ("g2", 2, 1, t)];
    assert_eq!(check(&clean, 2), (2, vec![], String::new()));
    // the smuggled vertex: the first graph is named, the number of such graphs stated
    let (passed, names, detail) = check(&[clean[0], ("g2", 1, 1, &counterterm), ("g3", 1, 1, &counterterm)], 3);
    assert_eq!((passed, names), (1, vec!["VertexAboveCut"]));
    assert!(detail.contains("graph g2") && detail.contains(&counterterm) && detail.contains("2 such graph(s)"), "{detail}");
    // even with the loops of the order
    assert_eq!(check(&[clean[0], ("g2", 2, 1, &counterterm)], 2).1, ["VertexAboveCut"]);
    // no counterterm vertex, but a loop is missing
    assert_eq!(check(&[clean[0], ("g2", 1, 1, t)], 2).1, ["VertexAboveCut"]);
    // a graph missing on either side
    assert_eq!(check(&clean, 3), (2, vec!["VertexCutUnchecked"], "2 graphs in the frozen networks, the plan counts Some(3)".into()));
    assert_eq!(check(&clean, 1).1, ["VertexCutUnchecked"]);
    // the lines of one graph disagree; a rule the model does not have
    assert_eq!(check(&[("g1", 2, 1, t), ("g1", 1, 2, t)], 1).1, ["VertexCutUnchecked"]);
    assert_eq!(check(&[("g1", 2, 1, "NO_SUCH_RULE")], 1).1, ["VertexCutUnchecked"]);
    // the complementary run: the graphs with a counterterm vertex, and a graph of the other run smuggled in
    let c = counterterm.as_str();
    assert_eq!(check_cut(VertexCut::Counterterms, &[("g1", 1, 1, c), ("g2", 1, 1, c)], 2), (2, vec![], String::new()));
    let (passed, names, detail) = check_cut(VertexCut::Counterterms, &[("g1", 1, 1, c), clean[2]], 2);
    assert_eq!((passed, names), (1, vec!["VertexCutOverlap"]));
    assert!(detail.contains("graph g2"), "{detail}");
    // A breaking vertex at ghost number zero; the same counterterm, singular in another model
    let breaking = rules.iter().find(|r| r.role == feynkit_model::VertexRole::Breaking).unwrap().name.to_string();
    let (passed, names, detail) = check(&[clean[0], ("g2", 2, 1, &breaking)], 2);
    assert_eq!((passed, names), (1, vec!["VertexAboveCut"]));
    assert!(detail.starts_with("BreakingCount: the graph g2 at ghost number 0"), "{detail}");
    let singular = dir.path().join("singular.json");
    std::fs::write(&singular, std::fs::read_to_string(&file).unwrap().replace("\"ct_finite\"", "\"ct_singular\"")).unwrap();
    let singular = crate::direct_fill::eligibility_model(&singular);
    let (passed, names, detail) = check_in(&singular, VertexCut::Counterterms, &[("g1", 1, 1, c)], 1);
    assert_eq!((passed, names), (0, vec!["VertexCutOverlap"]));
    assert!(detail.contains("a singular counterterm"), "{detail}");
    // no evidence is no pass
    let names = |r: Vec<Refusal>| r.iter().map(|x| x.name).collect::<Vec<_>>();
    let cut = VertexCut::LoopOrderZero;
    assert_eq!(names(check_vertex_cut(cut, 2, "G_G", 0, Some(0), None, &model).1), ["VertexCutUnchecked"]);
    let none = NetworkFacts::default();
    let unread = Err("a version-1 model".to_owned());
    assert_eq!(names(check_vertex_cut(cut, 2, "G_G", 0, Some(0), Some(&none), &unread).1), ["VertexCutUnchecked"]);
}

/// Every refusal name the gate writes is in the closed list, and every name of the closed list is asserted by a
/// test of this file.
#[test]
fn every_refusal_name_is_in_the_closed_list() {
    let src = include_str!("groups_gate.rs");
    let listed: BTreeSet<&str> = GATE_REFUSALS.iter().copied().chain([BARRIER_NOT_PASSED]).collect();
    assert_eq!(listed.len(), GATE_REFUSALS.len() + 1, "a name listed twice");
    let mut seen = 0;
    for cap in src.split("Refusal::new(").skip(1) {
        // a literal name, on the same line or the next (a call split over lines)
        let Some(rest) = cap.trim_start().strip_prefix('"') else { continue };
        let name = &rest[..rest.find('"').unwrap()];
        if name.is_empty() || !name.chars().all(|c| c.is_ascii_alphanumeric()) {
            continue;
        }
        assert!(listed.contains(name), "{name} is not in GATE_REFUSALS");
        seen += 1;
    }
    assert!(seen > 60, "the scan found {seen} literal names");
    // the names written through a table of the gate are listed too
    for name in ["RecordsChanged", "ContractedChanged", "ChunkSumChanged", "RawRecordFlagged", "WitnessCaseI"] {
        assert!(listed.contains(name));
    }
    let tests = include_str!("groups_gate_tests.rs");
    for name in &listed {
        assert!(tests.contains(&format!("\"{name}\"")), "{name} is asserted by no test");
    }
}

/// (a) the chunk reader on files: the receipt complete and of the planned slice of the listing, each file the one
/// its receipt hashed, the raw and contracted lines read (a line that is not admitted is marked refused).
#[test]
fn a_chunk_is_read_against_its_receipt_and_its_slice() {
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let run = dir.path();
    let rel = "work/X_Y/c0-abcdef012345";
    let work = run.join(rel);
    std::fs::create_dir_all(&work).unwrap();
    let listing: Vec<String> = ["a", "b", "c"].iter().map(|x| (*x).to_owned()).collect();
    let raw_line = |id: &str| {
        json!({"id": id, "schema": feynkit_renorm::engine_sets::RECORD_SCHEMA, "status": "ok", "index_model": {"state": "raw"}, "gammaloop_id": E,
               "c12": {"computed": true, "clean": true, "i": "pass", "ii": "pass", "failures": [], "vacuous": false,
                       "ordinary_children_examined": 1, "tagged_ordinary": [], "hatted_ordinary_children": []},
               "checks": {"auxiliary_mass": false, "float": false, "logarithm": false, "master_constant": false}})
        .to_string()
    };
    let records = format!("{}\n{}\n", raw_line("b"), raw_line("a"));
    let contracted = "{\"id\": \"a\"}\n{\"id\": \"b\"}\n";
    std::fs::write(work.join("records.jsonl"), &records).unwrap();
    std::fs::write(work.join("contracted.jsonl"), contracted).unwrap();
    std::fs::write(work.join("chunk_sum.json"), "{}").unwrap();
    let receipt = json!({
        "formulation": "multiplet", "group": "X_Y", "chunk": 0, "chunks": 2, "first": 0, "end": 2, "graphs": 2,
        "graph_ids_sha256": sha256_hex(b"a\nb"), "work_dir": rel,
        "records_sha256": sha256_hex(records.as_bytes()), "contracted_sha256": sha256_hex(contracted.as_bytes()),
        "chunk_sum_sha256": sha256_hex(b"{}"),
    });
    let checks: BTreeMap<String, bool> = UNIT_CHECKS.iter().map(|c| ((*c).to_owned(), true)).collect();
    let read = |r: &Value| match read_chunk(run, "X_Y", 0, 2, (0, 2), Some(&listing), r, &checks, "I", ValueForm::Plain) {
        ChunkFound::Values { receipt, raw, contracted } => (receipt, raw, contracted),
        other => panic!("{other:?}"),
    };
    // clean: the receipt of the slice, the files as hashed; rows in another order than the slice are read as is
    let (rc, rows, con) = read(&receipt);
    soft_ok!(s, rc.incomplete.is_empty() && rc.not_slice.is_empty() && rc.changed.is_empty(), "{rc:?}");
    soft_eq!(s, rc.slice, vec!["a".to_owned(), "b".to_owned()]);
    soft_eq!(s, rows.iter().map(|r| r.id.as_str()).collect::<Vec<_>>(), ["b", "a"]);
    soft_eq!(s, rows[0], raw("b"));
    // THE admission refuses a line without the index model's stamp
    soft_ok!(s, con.len() == 2 && con.iter().all(|l| l.refused.is_some()), "{con:?}");
    // the receipt incomplete; of another slice; of another work directory
    let with = |k: &str, v: Value| {
        let mut r = receipt.clone();
        r[k] = v;
        r
    };
    soft_ok!(s, !read(&with("records_sha256", Value::Null)).0.incomplete.is_empty(), "incomplete");
    soft_ok!(s, !read(&with("first", json!(1))).0.not_slice.is_empty(), "first");
    soft_ok!(s, !read(&with("graph_ids_sha256", json!(sha256_hex(b"a\nc")))).0.not_slice.is_empty(), "ids");
    soft_ok!(s, !read(&with("group", json!("Z"))).0.not_slice.is_empty(), "group");
    soft_ok!(s, !read(&with("work_dir", json!("work/X_Y/c1-abcdef012345"))).0.not_slice.is_empty(), "work_dir");
    soft_ok!(s, !read(&with("work_dir", json!("work/X_Y/c0-a/../../W"))).0.not_slice.is_empty(), "work_dir ..");
    // a file changed after its unit: by name
    let changed = |f: &str| {
        let p = work.join(f);
        let old = std::fs::read(&p).unwrap();
        let mut b = old.clone();
        b.push(b' ');
        std::fs::write(&p, b).unwrap();
        let names: Vec<&str> = read(&receipt).0.changed.iter().map(|(n, _)| *n).collect();
        std::fs::write(&p, old).unwrap();
        names
    };
    soft_eq!(s, changed("records.jsonl"), ["RecordsChanged"]);
    soft_eq!(s, changed("contracted.jsonl"), ["ContractedChanged"]);
    soft_eq!(s, changed("chunk_sum.json"), ["ChunkSumChanged"]);
    std::fs::remove_file(work.join("chunk_sum.json")).unwrap();
    soft_eq!(s, read(&receipt).0.changed.iter().map(|(n, _)| *n).collect::<Vec<_>>(), ["ChunkSumChanged"]);
    s.done();
}

/// `groups-status --gate-verdict` without `--attempt`: refused (a verdict binds to an attempt).
#[test]
fn the_status_needs_the_attempt_with_a_verdict() {
    let s = |v: &[&str]| -> Vec<String> { v.iter().map(|x| (*x).to_owned()).collect() };
    let r = crate::groups_status::status_main(&s(&["--plan", "/nonexistent/plan.json", "--out", "/nonexistent/o.json", "--gate-verdict", "v.json"]));
    assert!(r.unwrap_err().to_string().contains("--attempt"));
}

/// The form of a class's files comes from the run's LOADED model; a class whose flavour reading the model refuses
/// (here: the class has no line in the DOT-only outputs) is refused `ClassWords`.
#[test]
fn a_class_without_its_flavour_reading_is_refused_class_words() {
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let text = feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap();
    let nets = NetModel::from_text(&text).unwrap();
    let dir = tempfile::tempdir().unwrap();
    std::fs::write(dir.path().join("class_bases.jsonl"), "").unwrap();
    let (words, refusal) = class_form(&nets, dir.path(), "X_Y");
    assert!(words.is_none());
    let r = refusal.expect("refused");
    assert_eq!((r.name, r.class.as_deref()), ("ClassWords", Some("X_Y")));
}

/// The reconstruction monitor. Outputs it cannot read refuse `ReconstructionMonitor` (fail closed). On read outputs:
/// every projection that used more than two primes is flagged and listed; the largest numerator and denominator of
/// the coordinates are reported with where they are; a basis call of a one-factor class within the first step's
/// bound is inferred two primes, one beyond it and every call of a class with several factors is counted as not
/// recorded (flag); a class without group factors makes no call.
#[test]
fn the_reconstruction_monitor_flags_reports_and_refuses_what_it_cannot_read() {
    use crate::recon_monitor::{BasisInput, ProjectionInput, first_step_bound, summarise};
    use feynkit_renorm::index_model::Qi;
    let q = |s: &str| Qi::parse(s).unwrap();
    // nothing to read: refused by name, the verdict's member says why
    let dir = tempfile::tempdir().unwrap();
    // the run's loaded model (the monitor reads the coordinates lines in its form)
    let gz = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz");
    let nets = NetModel::from_text(&feynkit_renorm::order_loop::read_input_text(&gz, "model").unwrap()).unwrap();
    let (m, r) = check_reconstruction(dir.path(), &nets);
    assert_eq!(names(&r), ["ReconstructionMonitor"]);
    assert!(m["error"].is_string(), "{m}");
    // the bound of the first step: isqrt(floor(p1 / 2)) for p1 = 2,146,435,201
    assert_eq!(first_step_bound(), 32_760);
    let (p1, p2, p3) = (2_146_435_201u64, 1_074_266_209u64, 1_107_296_257u64);
    let proj = |class: &str, graph: &str, primes: Vec<u64>, values: Vec<&str>| ProjectionInput {
        class: class.into(),
        graph: graph.into(),
        primes,
        values: values.into_iter().enumerate().map(|(j, v)| (j, q(v))).collect(),
    };
    let projections = vec![
        proj("A_B", "g1", vec![p1, p2], vec!["4", "-7/64"]),
        proj("A_B", "g2", vec![p1, p2], vec!["(1/2+36*i)"]),
        proj("C_D", "g3", vec![p1, p2, p3], vec!["123456/5"]),
    ];
    let basis = |class: &str, factors: usize, gram: Vec<Vec<&str>>| BasisInput {
        class: class.into(),
        factors,
        gram: gram.into_iter().map(|row| row.into_iter().map(q).collect()).collect(),
    };
    let bases = vec![
        basis("A_B", 0, vec![vec!["1"]]),
        basis("G_G", 1, vec![vec!["451/98", "3/98"], vec!["3/98", "1"]]),
        basis("G_W", 2, vec![vec!["8111/5000"]]),
        basis("X_X", 1, vec![vec!["40000/3"]]),
    ];
    let m = summarise(&bases, &projections);
    assert_eq!(m["projections"]["lines"], 3);
    assert_eq!(m["projections"]["by_primes"], json!({"2": 2, "3": 1}));
    assert_eq!(m["projections"]["more_than_two_primes"], 1);
    assert_eq!(m["projections"]["more_than_two_primes_listed"][0]["graph"], "g3");
    assert_eq!(m["projections"]["coordinate_values"], 4);
    assert_eq!(m["projections"]["largest"]["numerator"]["value"], "123456");
    assert_eq!(m["projections"]["largest"]["denominator"]["value"], "64");
    assert_eq!(m["projections"]["largest"]["denominator"]["at"]["graph"], "g1");
    assert_eq!(m["basis"]["calls"], 4);
    assert_eq!(m["basis"]["calls_two_primes_inferred"], 1);
    // X_X: 40000 > 32,760: a one-factor call proved beyond two primes (flagged); G_W: two calls of a product, not
    // recorded
    assert_eq!(m["basis"]["calls_beyond_two_primes_proved"], 1);
    assert_eq!(m["basis"]["calls_beyond_two_primes_proved_listed"][0]["class"], "X_X");
    assert_eq!(m["basis"]["calls_primes_not_recorded"], 2);
    // the flag fires on the basis call alone (no projection beyond two primes)
    let only_basis = summarise(&bases, &projections[..2]);
    assert_eq!(only_basis["projections"]["more_than_two_primes"], 0);
    assert_eq!(only_basis["flags"], json!(["ReconstructionBeyondTwoPrimes", "BasisPrimesNotRecorded"]));
    assert_eq!(m["basis"]["largest_one_group_factor"]["numerator"]["value"], "40000");
    assert_eq!(m["basis"]["largest_several_group_factors_products"]["numerator"]["value"], "8111");
    assert_eq!(m["flags"], json!(["ReconstructionBeyondTwoPrimes", "BasisPrimesNotRecorded"]));
    // the ordinary case: every projection two primes, every one-factor basis within the bound: no flag
    let clean = summarise(&bases[..2], &projections[..2]);
    assert_eq!(clean["flags"], json!([]));
    assert_eq!(clean["basis"]["largest_one_group_factor"]["numerator"]["value"], "451");
    assert_eq!(clean["basis"]["largest_one_group_factor"]["denominator"]["value"], "98");
}

/// The monitor reads a run's DOT-only outputs strictly. Every generated class has its `coordinates.jsonl` with
/// exactly its `counts.decorations` lines, a class that is not generated has none, and the primes of a line are the
/// first `k >= 2` of the standard sequence; each violation refuses (the gate: `ReconstructionMonitor`), by its
/// reason.
#[test]
fn the_reconstruction_monitor_refuses_missing_miscounted_or_foreign_coordinates() {
    use crate::recon_monitor::{check_primes, monitor};
    use feynkit_renorm::exact::PrimeSequence;
    use feynkit_renorm::index_model::Qi;
    use feynkit_renorm::networks::formats::{
        Basis, BasisElement, BasisFactor, BasisGroup, BasisTerm, ClassBasisLine, ClassCounts, ClassLeg, Coordinate,
        CoordinatesLine, HEADS_TEXT, LabelRef, Residual, SlotInfo,
    };
    let std_primes: Vec<u64> = PrimeSequence::standard().take(4).map(|f| f.p()).collect();
    let leg = |k: u32| ClassLeg {
        leg: k,
        particle: "W".into(),
        state: "incoming".into(),
        external_index: k - 1,
        slots: vec![SlotInfo { space: "W.A".into(), group: Some("W".into()), rep: Some("A".into()) }],
        graph: None,
        record: None,
    };
    let mut basis = Basis {
        id: String::new(),
        sha256: String::new(),
        groups: vec![BasisGroup {
            group: "W".into(),
            kind: "SU".into(),
            n: 2,
            slots: vec![(1, 0, "A".into()), (2, 0, "A".into())],
            spanning: 1,
            chosen: vec![0],
            rank: 1,
            null_space_dimension: 1,
            invariant_count: 1,
        }],
        elements: vec![BasisElement {
            j: 0,
            name: "W0".into(),
            per_group: vec![0],
            expression: vec![BasisTerm {
                coef: Qi::one(),
                factors: vec![
                    BasisFactor {
                        head: "T".into(),
                        group: "W".into(),
                        args: vec![LabelRef::Open { leg: 1, slot: 0 }, LabelRef::Sum(1), LabelRef::Sum(2)],
                    },
                    BasisFactor {
                        head: "T".into(),
                        group: "W".into(),
                        args: vec![LabelRef::Open { leg: 2, slot: 0 }, LabelRef::Sum(2), LabelRef::Sum(1)],
                    },
                ],
            }],
            normalisation: Qi::parse("3/4").unwrap(),
        }],
        gram: vec![vec![Qi::parse("3/4").unwrap()]],
    };
    basis.seal("W_W");
    let class_line = |class: &str, status: &str, decorations: u64, with_basis: bool| ClassBasisLine {
        class: class.into(),
        legs: vec![leg(1), leg(2)],
        model_fingerprint: "a".repeat(64),
        model_file_sha256: "e".repeat(64),
        index_model_sha256: "b".repeat(64),
        concrete_model: Some("sm_one_family".into()),
        conventions: json!({"matrix_slots": "(adjoint, row = barred leg, column = unbarred leg)"}),
        heads: json!({"text": HEADS_TEXT, "groups": [{"group": "W", "kind": "SU", "n": 2,
            "spaces": {"A": "W.A", "F": "W.F", "Fbar": "W.Fbar"},
            "T": {"tensor": "TW", "slots": ["W.A", "W.Fbar", "W.F"]},
            "epsf": [{"tensor": "epsF", "slots": ["W.F", "W.F"]}, {"tensor": "epsFb", "slots": ["W.Fbar", "W.Fbar"]}],
            "structure": "epsA", "dsym": null,
            "delta": {"tensor": "delta[W.F]", "slots": ["W.F", "W.Fbar"]}}]}),
        status: status.into(),
        refusal: None,
        networks_only: false,
        counts: ClassCounts {
            graphs: decorations,
            decorations,
            computed_zero_decorations: Some(0),
            computed_zero_graphs: Some(0),
        },
        basis: with_basis.then(|| basis.clone()),
    };
    let coords = |graph: &str, primes: Vec<u64>| -> String {
        CoordinatesLine {
            class: "W_W".into(),
            graph: graph.into(),
            labels: vec![(101, 3)],
            network_sha256: "c".repeat(64),
            index_model_sha256: "b".repeat(64),
            concrete_model: "sm_one_family".into(),
            basis_id: basis.id.clone(),
            basis_sha256: basis.sha256.clone(),
            coordinates: vec![Coordinate { j: 0, dimension_factor: Default::default(), flavour: None, value: Qi::int(-4) }],
            zero: false,
            residual: Residual { zero: true, components: 9, evaluations: 36 },
            primes,
            version: Default::default(),
        }
        .to_json()
        .to_string()
    };
    let two = std_primes[..2].to_vec();
    let fixture = |lines: &[String], no_graphs_coordinates: bool| -> tempfile::TempDir {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let bases = [class_line("W_W", "generated", 2, true), class_line("W_W_W", "no_graphs", 0, false)]
            .iter()
            .map(|l| l.to_json().to_string() + "\n")
            .collect::<String>();
        std::fs::write(d.join("class_bases.jsonl"), bases).unwrap();
        std::fs::create_dir(d.join("W_W")).unwrap();
        std::fs::write(d.join("W_W").join("coordinates.jsonl"), lines.iter().map(|l| format!("{l}\n")).collect::<String>())
            .unwrap();
        if no_graphs_coordinates {
            std::fs::create_dir(d.join("W_W_W")).unwrap();
            std::fs::write(d.join("W_W_W").join("coordinates.jsonl"), "").unwrap();
        }
        dir
    };
    let good = [coords("W_W-g1", two.clone()), coords("W_W-g2", two.clone())];
    // positive control: read, two projections of two primes
    let ok = fixture(&good, false);
    let m = monitor(ok.path()).unwrap();
    assert_eq!(m["projections"]["lines"], 2, "{m}");
    assert_eq!(m["projections"]["by_primes"], json!({"2": 2}));
    let refused = |dir: &tempfile::TempDir, want: &str| {
        let e = monitor(dir.path()).unwrap_err().to_string();
        assert!(e.contains(want), "{e}");
    };
    // a generated class without its coordinates.jsonl
    let missing = fixture(&good, false);
    std::fs::remove_file(missing.path().join("W_W").join("coordinates.jsonl")).unwrap();
    refused(&missing, "the generated class W_W has no coordinates.jsonl");
    // another number of lines than the class line's decorations
    refused(&fixture(&good[..1], false), "1 lines, the class line counts 2 decorations");
    // a coordinates.jsonl of a class that is not generated
    refused(&fixture(&good, true), "the class W_W_W is no_graphs and has a coordinates.jsonl");
    // fewer than two primes; primes that are not the first of the standard sequence
    refused(&fixture(&[good[0].clone(), coords("W_W-g2", vec![std_primes[0]])], false), "at least two");
    refused(
        &fixture(&[good[0].clone(), coords("W_W-g2", vec![std_primes[0], std_primes[2]])], false),
        "not the first 2 of the standard sequence",
    );
    refused(
        &fixture(&[good[0].clone(), coords("W_W-g2", vec![std_primes[1], std_primes[0]])], false),
        "not the first 2 of the standard sequence",
    );
    // the rule itself: the first k >= 2, in order
    assert!(check_primes(&std_primes[..3], &std_primes).is_ok());
    assert!(check_primes(&std_primes[..1], &std_primes).is_err());
    assert!(check_primes(&[std_primes[0], std_primes[0]], &std_primes).is_err());
    assert!(check_primes(&std_primes, &std_primes[..3]).is_err());
}

/// build.json is the record of this configuration only with its back-end's build, its science digest and its own
/// build string (the science digest is the proof's).
#[test]
fn build_json_is_refused_under_another_science() {
    let proof = gammaloop_renorm::chunkfile::Proof {
        build: "b".into(),
        exe_sha256: "e".into(),
        science_sha256: "s1".into(),
        inputs: Default::default(),
    };
    assert!(build_record_problems("b|exe:e", &proof, "b", "s1").is_empty());
    let p = build_record_problems("b|exe:e", &proof, "b", "s2");
    assert!(p.len() == 1 && p[0].contains("science digest"), "{p:?}");
    let p = build_record_problems("b|exe:e", &proof, "c", "s1");
    assert!(p.len() == 1 && p[0].contains("back-end"), "{p:?}");
    let p = build_record_problems("b|exe:x", &proof, "b", "s1");
    assert!(p.len() == 1 && p[0].contains("build string"), "{p:?}");
    let refusals = check_scan(&ScanFacts { build_recorded: true, build_problems: p, complete: true, ..Default::default() });
    assert!(refusals.iter().any(|r| r.name == "WorkerExecutableChanged"), "{refusals:?}");
}

/// The format check of the records on the TAGGED path (permanent): a record whose EXPLICIT format value is not the
/// base's tagged one is refused under ONE name, `UnknownRecordFormat`, in every reader of the gate: a raw record, a
/// contracted line and the chunk's class sum (one explicit foreign value at a time, so that no other file can supply
/// the name), the final class record; an absent value and the tagged values keep the base.
#[test]
fn a_record_of_another_format_is_refused_by_one_name() {
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let run = dir.path();
    let rel = "work/X_Y/c0-abcdef012345";
    let work = run.join(rel);
    std::fs::create_dir_all(&work).unwrap();
    let listing: Vec<String> = ["a", "b"].iter().map(|x| (*x).to_owned()).collect();
    let checks: BTreeMap<String, bool> = UNIT_CHECKS.iter().map(|c| ((*c).to_owned(), true)).collect();
    let raw_line = |id: &str| json!({"id": id, "schema": feynkit_renorm::engine_sets::RECORD_SCHEMA, "key_form": "bmhv_blocks/2", "status": "ok"});
    let con_line = |id: &str| {
        json!({"id": id, "schema": feynkit_renorm::engine_sets::RECORD_SCHEMA, "key_form": "gamma5_index/1",
               "value_form": "bmhv_blocks/2", "contraction": {"schema": "gamma5.multiplet.contracted/1"}})
    };
    let sum = json!({"schema": "gamma5.multiplet.class/1", "header": {"key_form": "gamma5_index/1", "value_form": "bmhv_blocks/2"}});
    // write the three files (as TEXT: a duplicated member exists only in bytes), a receipt that hashes them, and read
    // the chunk: its foreign details
    let read_text = |r: &str, c: &str, m: &str| -> Vec<String> {
        std::fs::write(work.join("records.jsonl"), r).unwrap();
        std::fs::write(work.join("contracted.jsonl"), &c).unwrap();
        std::fs::write(work.join("chunk_sum.json"), &m).unwrap();
        let receipt = json!({
            "formulation": "multiplet", "group": "X_Y", "chunk": 0, "chunks": 1, "first": 0, "end": 2, "graphs": 2,
            "graph_ids_sha256": sha256_hex(b"a\nb"), "work_dir": rel, "records_sha256": sha256_hex(r.as_bytes()),
            "contracted_sha256": sha256_hex(c.as_bytes()), "chunk_sum_sha256": sha256_hex(m.as_bytes()),
        });
        match read_chunk(run, "X_Y", 0, 1, (0, 2), Some(&listing), &receipt, &checks, "I", ValueForm::Plain) {
            ChunkFound::Values { receipt, .. } => receipt.foreign,
            other => panic!("{other:?}"),
        }
    };
    let text = |v: &[Value]| v.iter().map(|l| l.to_string() + "\n").collect::<String>();
    let read = |raw: &[Value], con: &[Value], sum: &Value| read_text(&text(raw), &text(con), &sum.to_string());
    let raws = [raw_line("a"), raw_line("b")];
    let cons = [con_line("a"), con_line("b")];
    // the tagged values, and absent values: nothing
    soft_ok!(s, read(&raws, &cons, &sum).is_empty(), "tagged values");
    soft_ok!(s, read(&[json!({"id": "a"}), json!({"id": "b"})], &[json!({"id": "a"}), json!({"id": "b"})], &json!({})).is_empty(), "absent values");
    // a PRESENT null is refused (strict decoding); only an absent member keeps the base
    let f = read(&raws, &cons, &json!({"schema": null, "header": {"key_form": "gamma5_index/1", "value_form": "bmhv_blocks/2"}}));
    soft_ok!(s, f.len() == 1 && f[0].starts_with("chunk_sum.json: schema null"), "null schema: {f:?}");
    let mut r = raws.clone();
    r[0]["key_form"] = Value::Null;
    let f = read(&r, &cons, &sum);
    soft_ok!(s, f.len() == 1 && f[0].contains("key_form null"), "null key_form: {f:?}");
    // a DUPLICATED member is refused before any map is built (a map keeps the last one: here the tagged one)
    let dup_raw = raw_line("a").to_string().replacen("\"key_form\":", "\"key_form\":\"bmhv_direct/1\",\"key_form\":", 1);
    let f = read_text(&format!("{dup_raw}\n{}\n", raw_line("b")), &text(&cons), &sum.to_string());
    soft_ok!(s, f.len() == 1 && f[0].contains("key_form: the member occurs more than once"), "duplicate key_form: {f:?}");
    let dup_con = con_line("b").to_string().replacen(
        "\"contraction\":{",
        "\"contraction\":{\"schema\":\"gamma5.multiplet.contracted/2\",",
        1,
    );
    let f = read_text(&text(&raws), &format!("{}\n{dup_con}\n", con_line("a")), &sum.to_string());
    soft_ok!(s, f.len() == 1 && f[0].contains("contraction.schema: the member occurs more than once"), "duplicate contraction.schema: {f:?}");
    let dup_sum = format!(
        "{{\"header\":{{\"key_form\":\"gamma5_index/1\",\"value_form\":\"bmhv_direct/1\"}},{}",
        &sum.to_string()[1..]
    );
    let f = read_text(&text(&raws), &text(&cons), &dup_sum);
    soft_ok!(s, f.len() == 1 && f[0].contains("header: the member occurs more than once"), "duplicate header: {f:?}");
    // one explicit foreign value at a time: exactly one detail, naming the field and the value
    let one = |what: &str, raw: &[Value], con: &[Value], sum: &Value, field: &str, value: &str, s: &mut Soft| {
        let f = read(raw, con, sum);
        soft_ok!(s, f.len() == 1 && f[0].contains(field) && f[0].contains(value), "{what}: {f:?}");
    };
    let mut r = raws.clone();
    r[1]["key_form"] = json!("bmhv_direct/1");
    one("raw key_form", &r, &cons, &sum, "key_form", "bmhv_direct/1", &mut s);
    let mut r = raws.clone();
    r[0]["schema"] = json!("planted.record/9");
    one("raw schema", &r, &cons, &sum, "schema", "planted.record/9", &mut s);
    let mut c = cons.clone();
    c[0]["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    one("contraction schema", &raws, &c, &sum, "contraction.schema", "contracted/2", &mut s);
    let mut c = cons.clone();
    c[1]["value_form"] = json!("bmhv_direct/1");
    one("contracted value_form", &raws, &c, &sum, "value_form", "bmhv_direct/1", &mut s);
    let mut c = cons.clone();
    c[1]["key_form"] = json!(7);
    one("contracted key_form, not a string", &raws, &c, &sum, "key_form", "7", &mut s);
    let mut m = sum.clone();
    m["schema"] = json!("gamma5.multiplet.class/2");
    one("chunk sum schema", &raws, &cons, &m, "schema", "class/2", &mut s);
    let mut m = sum.clone();
    m["header"]["value_form"] = json!("bmhv_direct/1");
    one("chunk sum value_form", &raws, &cons, &m, "header.value_form", "bmhv_direct/1", &mut s);
    // the class check names each detail by the one name; without one the clean class stays clean
    let mut cf = clean_class();
    rc_mut(&mut cf, 1).foreign = vec!["records.jsonl: raw record \"c\": key_form \"bmhv_direct/1\"".into()];
    let got = check_class(&cf, &sealed(), &mut Counts::default());
    soft_eq!(s, names(&got), ["UnknownRecordFormat"]);
    soft_ok!(s, got[0].unit.as_deref() == Some(unit_id("X_Y", 1).as_str()), "{got:?}");
    soft_ok!(s, check_class(&clean_class(), &sealed(), &mut Counts::default()).is_empty(), "clean");
    // the final class record: of another format, refused by the one name; absent: none, as the base
    let rec = dir.path().join("class_record.json");
    std::fs::write(&rec, json!({"schema": "gamma5.multiplet.class/2", "header": {}}).to_string()).unwrap();
    let got = read_class_record_facts(&rec, "X_Y", &json!({}), 2, ValueForm::Plain);
    soft_ok!(s, matches!(&got, Err(ClassRecordUnread::Foreign(d)) if d.contains("class/2")), "{got:?}");
    std::fs::write(&rec, json!({"schema": "gamma5.multiplet.class/1"}).to_string()).unwrap();
    let got = read_class_record_facts(&rec, "X_Y", &json!({}), 2, ValueForm::Plain);
    soft_ok!(s, matches!(&got, Err(ClassRecordUnread::Unreadable(_))), "{got:?}");
    std::fs::write(&rec, "{\"schema\":\"gamma5.multiplet.class/2\",\"schema\":\"gamma5.multiplet.class/1\"}").unwrap();
    let got = read_class_record_facts(&rec, "X_Y", &json!({}), 2, ValueForm::Plain);
    soft_ok!(s, matches!(&got, Err(ClassRecordUnread::Foreign(d)) if d.contains("occurs more than once")), "duplicate schema: {got:?}");
    std::fs::remove_file(&rec).unwrap();
    soft_ok!(s, matches!(read_class_record_facts(&rec, "X_Y", &json!({}), 2, ValueForm::Plain), Ok(None)), "absent");
    s.done();
}

// The direct verdict /3, written exactly for verified direct settings ----

const DIRECT_A: &str = "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\ndirect_option = \"A\"\n";

/// The gate's verdict on a run of a plan that is not `/3` (an early `NotMultiplet`) whose settings file `name`
/// holds `text`; the `--frozen` seal states `sealed` as `settings_sha256` (`None`: the file's own sha256).
fn early_run(dir: &Path, name: &str, text: &str, sealed: Option<&str>) -> (Value, bool) {
    let run = dir.join("run");
    std::fs::create_dir_all(&run).unwrap();
    std::fs::write(run.join(name), text).unwrap();
    std::fs::write(
        run.join("config.toml"),
        format!("[inputs]\nplan = \"plan.json\"\nsettings = \"{name}\"\n[backend]\nname = \"groups\"\nmax_graphs_per_chunk = 10\n"),
    )
    .unwrap();
    std::fs::write(run.join("plan.json"), "{\"format\": \"gamma5-twoloop-plan/2\", \"groups\": []}").unwrap();
    let a = gate_args(&run, dir);
    let sha = sealed.map(str::to_owned).unwrap_or_else(|| sha256_hex(text.as_bytes()));
    std::fs::write(&a.frozen, json!({"settings_sha256": sha}).to_string()).unwrap();
    gate_run(&a).unwrap()
}

/// `/3` EXACTLY for verified direct settings (the cut): the direct fields, the base refusal kept by name; every
/// other settings case keeps the base `/2` with its base names and no direct field.
#[test]
fn a_verified_direct_declaration_gets_the_direct_verdict() {
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let (doc, passed) = early_run(dir.path(), "settings.toml", DIRECT_A, None);
    soft_ok!(s, !passed);
    soft_eq!(s, doc["format"], json!(DIRECT_VERDICT_FORMAT));
    soft_eq!(s, doc["verdict"], json!("refused"));
    soft_eq!(s, doc["refusals_by_name"], json!({"NotMultiplet": 1}));
    soft_eq!(s, doc["scheme"], json!("bmhv_direct"));
    soft_eq!(s, doc["direct_option"], json!("A"));
    soft_eq!(s, doc["limits"], json!(DIRECT_LIMITS));
    soft_eq!(s, doc["not_computed"][0]["check"], json!("C12"));
    soft_eq!(s, doc["not_computed"][0]["not_computed"], json!("direct_scheme"));
    soft_eq!(s, doc["direct_records"], Value::Null);
    soft_eq!(s, doc["direct_run_evidence"], Value::Null);
    soft_eq!(s, doc["run_id"], json!("run"));
    soft_ok!(s, doc["plan_sha256"].is_string());
    soft_eq!(s, doc["barrier_sha256"], Value::Null);
    // option C, and an upper-case extension (the engine compares extensions without case)
    let dir = tempfile::tempdir().unwrap();
    let (doc, _) = early_run(dir.path(), "settings.TOML", &DIRECT_A.replace("\"A\"", "\"C\""), None);
    soft_eq!(s, doc["format"], json!(DIRECT_VERDICT_FORMAT));
    soft_eq!(s, doc["direct_option"], json!("C"));
    // the base /2 for everything else, the names unchanged
    let json_direct = serde_json::to_string(&toml::from_str::<toml::Value>(DIRECT_A).unwrap()).unwrap();
    let zero = "0".repeat(64);
    let cases: [(&str, String, Option<&str>); 7] = [
        ("settings.toml", DIRECT_A.into(), Some(&zero)),
        ("settings.toml", DIRECT_A.into(), Some("")),
        ("settings.json", json_direct, None),
        ("settings.toml", "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv\"\n".into(), None),
        ("settings.toml", "[global.generation.uv]\ngenerate_integrated = true\n".into(), None),
        ("settings.toml", format!("{DIRECT_A}bmhv = 7\n"), None),
        ("settings.toml", format!("{DIRECT_A}extra = 1\n"), None),
    ];
    for (name, text, sealed) in cases {
        let dir = tempfile::tempdir().unwrap();
        let (doc, passed) = early_run(dir.path(), name, &text, sealed);
        soft_ok!(s, !passed);
        soft_eq!(s, doc["format"], json!(GATE_SCHEMA), "{name} {sealed:?}: {text}");
        soft_eq!(s, doc["refusals_by_name"], json!({"NotMultiplet": 1}), "{name}: {text}");
        for k in ["scheme", "direct_option", "not_computed", "limits", "direct_records", "direct_run_evidence"] {
            soft_ok!(s, doc.get(k).is_none(), "{name}: {k} in a /2: {text}");
        }
    }
    s.done();
}

/// THE admission of a direct verdict, on the writer's own `/3` and on one change at a time of it: the caller's
/// option, the nested option, the pass conditions, the attestations, the typed C12, the limits (contained, extras
/// allowed), the names and total beyond the 2,000 cap, and strict decoding.
#[test]
fn the_direct_verdict_is_admitted_by_its_one_admission() {
    use feynkit_renorm::direct_admission::DirectOptionLabel::{A, C};
    use feynkit_renorm::direct_verdict::{
        DIRECT_ATTESTATION_MISSING, DIRECT_OPTION_MISMATCH, DIRECT_VERDICT_MALFORMED, DirectOutcome, DirectVerdict,
    };
    let dir = tempfile::tempdir().unwrap();
    let (doc, _) = early_run(dir.path(), "settings.toml", DIRECT_A, None);
    let bytes = |d: &Value| render_verdict(d).unwrap().into_bytes();
    let refused = |names: &[&str], total: u64| DirectOutcome::Refused {
        names: names.iter().map(|n| n.to_string()).collect(),
        total,
    };
    // the writer's early refusal admits as Refused, under the verified option and under the direct
    // closing's `None`
    let v = DirectVerdict::admit(&bytes(&doc), Some(A)).unwrap();
    assert_eq!(v.outcome, refused(&["NotMultiplet"], 1));
    assert_eq!((v.option, v.barrier_sha256.as_deref(), v.direct_records.is_none()), (A, None, true));
    assert_eq!(DirectVerdict::admit(&bytes(&doc), None).unwrap().outcome, refused(&["NotMultiplet"], 1));
    assert_eq!(DirectVerdict::admit(&bytes(&doc), Some(C)).unwrap_err().name, DIRECT_OPTION_MISMATCH);
    // above the cap: the names and total of refusals_by_name and refusals_total, a name only beyond the cap
    let mut big = doc.clone();
    big["refusals_by_name"] = json!({"NotMultiplet": 1, "RawRecordCount": 2499});
    big["refusals_total"] = json!(2500);
    big["refusals"] = json!(vec![doc["refusals"][0].clone(); 2000]);
    assert_eq!(DirectVerdict::admit(&bytes(&big), Some(A)).unwrap().outcome, refused(&["NotMultiplet", "RawRecordCount"], 2500));
    // a pass made from the writer's document (this build writes none: its direct arm fails closed)
    let sha = "a".repeat(64);
    let mut pass = doc.clone();
    pass["verdict"] = json!("pass");
    pass["refusals"] = json!([]);
    pass["refusals_total"] = json!(0);
    pass["refusals_by_name"] = json!({});
    pass["barrier_sha256"] = json!(sha);
    pass["outputs_digest"] = json!(sha);
    pass["direct_records"] = json!({"run_id": pass["run_id"], "plan_sha256": pass["plan_sha256"], "barrier_sha256": sha,
                                    "outputs_digest": sha, "direct_option": "A"});
    pass["direct_run_evidence"] = json!({"of": "DC"});
    let v = DirectVerdict::admit(&bytes(&pass), Some(A)).unwrap();
    assert_eq!(v.outcome, DirectOutcome::Pass);
    assert_eq!(v.direct_records.as_ref().map(|r| r.direct_option), Some(A));
    assert_eq!(v.direct_run_evidence, Some(json!({"of": "DC"})));
    let mut extra = pass.clone();
    extra["limits"].as_array_mut().unwrap().push(json!("One more sentence."));
    assert_eq!(DirectVerdict::admit(&bytes(&extra), Some(A)).unwrap().outcome, DirectOutcome::Pass);
    // one change at a time: (what, the change, the caller's option, the name)
    type Change = Box<dyn Fn(&mut Value)>;
    let changes: Vec<(&str, Change, Option<_>, &str)> = vec![
        ("pass with a name", Box::new(|d| d["refusals_by_name"] = json!({"X": 1})), Some(A), DIRECT_VERDICT_MALFORMED),
        ("pass with a total", Box::new(|d| d["refusals_total"] = json!(1)), Some(A), DIRECT_VERDICT_MALFORMED),
        ("pass with a listed refusal", Box::new(|d| d["refusals"] = json!([{"name": "X"}])), Some(A), DIRECT_VERDICT_MALFORMED),
        ("null outer binding on a pass", Box::new(|d| d["barrier_sha256"] = Value::Null), Some(A), DIRECT_VERDICT_MALFORMED),
        ("another outer binding", Box::new(|d| d["outputs_digest"] = json!("b".repeat(64))), Some(A), DIRECT_VERDICT_MALFORMED),
        ("the nested option alone", Box::new(|d| d["direct_records"]["direct_option"] = json!("C")), Some(A), DIRECT_OPTION_MISMATCH),
        ("the nested option alone, DC's None", Box::new(|d| d["direct_records"]["direct_option"] = json!("C")), None, DIRECT_OPTION_MISMATCH),
        ("the outer option alone", Box::new(|d| d["direct_option"] = json!("C")), Some(A), DIRECT_OPTION_MISMATCH),
        ("no evidence", Box::new(|d| d["direct_run_evidence"] = Value::Null), Some(A), DIRECT_ATTESTATION_MISSING),
        ("no records attestation", Box::new(|d| d["direct_records"] = Value::Null), Some(A), DIRECT_ATTESTATION_MISSING),
        ("a computed witness", Box::new(|d| d["counted"]["witnesses_computed"] = json!(1)), Some(A), DIRECT_VERDICT_MALFORMED),
        ("a witness outcome", Box::new(|d| d["counted"]["witnesses_by_outcome"] = json!({"ghost1 1/0": 1})), Some(A), DIRECT_VERDICT_MALFORMED),
        ("a class witness", Box::new(|d| d["classes"] = json!([{"witnesses_computed": 1}])), Some(A), DIRECT_VERDICT_MALFORMED),
        ("a limit missing", Box::new(|d| { d["limits"].as_array_mut().unwrap().pop(); }), Some(A), DIRECT_VERDICT_MALFORMED),
        ("no C12 entry", Box::new(|d| d["not_computed"] = json!([])), Some(A), DIRECT_VERDICT_MALFORMED),
        ("an untyped C12 reason", Box::new(|d| d["not_computed"][0]["not_computed"] = json!("skipped")), Some(A), DIRECT_VERDICT_MALFORMED),
        ("another scheme", Box::new(|d| d["scheme"] = json!("bmhv")), Some(A), DIRECT_VERDICT_MALFORMED),
        ("the /2 format", Box::new(|d| d["format"] = json!(GATE_SCHEMA)), Some(A), DIRECT_VERDICT_MALFORMED),
        ("an option that is not A or C", Box::new(|d| d["direct_option"] = json!("B")), None, DIRECT_VERDICT_MALFORMED),
        ("a verdict that is neither", Box::new(|d| d["verdict"] = json!("passed")), Some(A), DIRECT_VERDICT_MALFORMED),
    ];
    for (what, change, option, name) in changes {
        let mut d = pass.clone();
        change(&mut d);
        assert_eq!(DirectVerdict::admit(&bytes(&d), option).map(|v| v.outcome).unwrap_err().name, name, "{what}");
    }
    // a refusal without names or total
    let mut nameless = doc.clone();
    nameless["refusals_by_name"] = json!({});
    assert_eq!(DirectVerdict::admit(&bytes(&nameless), Some(A)).unwrap_err().name, DIRECT_VERDICT_MALFORMED);
    // strict decoding: the outer option written twice is refused before any value is used
    let text = render_verdict(&pass).unwrap();
    let twice = text.replacen("\n  \"direct_option\": \"A\",", "\n  \"direct_option\": \"C\",\n  \"direct_option\": \"A\",", 1);
    assert_ne!(twice, text);
    assert_eq!(DirectVerdict::admit(twice.as_bytes(), Some(A)).unwrap_err().name, DIRECT_VERDICT_MALFORMED);
}

/// The V2 model fixture of the eligibility rows (operators `S0` and `Delta1`; FeynKit's schema version 2).
const V2_MODEL: &str =
    concat!(env!("CARGO_MANIFEST_DIR"), "/../feynkit-renorm/tests/fixtures/index_model/sm_colour_sector.json");

/// A would-be direct pass carries BOTH attestations, filled from what the gate read; each missing source refuses it
/// `DirectEvidenceUnfilled`, naming its section. What the gate writes is admitted by the admission, by the direct
/// closing's validator, and by direct-step's `admit_evidence` (through `admit_run_evidence`): refused without
/// `provisional` (the erased group has no decider), admitted with it under the two documented limits.
#[test]
fn a_direct_pass_carries_both_attestations_and_a_missing_source_is_refused() {
    use crate::direct_fill::{DIRECT_EVIDENCE_UNFILLED, DirectTally, direct_fill, eligibility_model, graph_row};
    use feynkit_renorm::direct_admission::DirectOptionLabel::A;
    use feynkit_renorm::direct_closing::{LIMIT_ERASED_EXACT_ONLY, LIMIT_RECEIPTS_UNVERIFIED, admit_run_evidence};
    use feynkit_renorm::direct_verdict::{DirectOutcome, DirectVerdict};
    use feynkit_renorm::mu_ladder::binding::{DirectRunEvidence, RunBindings, Sha256Hex};
    assert_eq!(DIRECT_EVIDENCE_UNFILLED, "DirectEvidenceUnfilled");
    let dir = tempfile::tempdir().unwrap();
    let (doc, _) = early_run(dir.path(), "settings.toml", DIRECT_A, None);
    let run_id = doc["run_id"].as_str().unwrap().to_owned();
    let sha = |c: &str| c.repeat(64);
    let binding = (doc["plan_sha256"].as_str().map(str::to_owned), Some(sha("b")), Some(sha("d")));
    // one graph of a ghost-zero class, one clean line, one removal entry
    let model = eligibility_model(Path::new(V2_MODEL)).expect("a V2 model");
    let rules = ["S0_G_G_G".to_owned(), "S0_G_G_G".to_owned()];
    let mut tally = DirectTally { contracted_lines: 1, clean: 1, ..Default::default() };
    tally.raw_flagged.insert("no_flagged_group".into(), 1);
    tally.journal.insert("no_flagged_group".into(), 1);
    tally.erased.push(r#"g1|record|after_mass_identification|{"k":1,"r":0,"terms":3}"#.into());
    tally.eligibility.push(graph_row(&model, ("G_G", "g1", 0), 1, &rules, 1).unwrap());
    // the pass: both keys
    let mut r = vec![];
    let pass_sources = fill_sources(&run_id, &binding, Some(None));
    let (records, evidence) = direct_attest(&mut r, direct_fill(&pass_sources, &tally)).expect("both attestations");
    assert!(r.is_empty(), "{:?}", names(&r));
    assert_eq!(records["run_id"], json!(run_id));
    assert_eq!((&evidence["receipts"], &evidence["option_c"]), (&Value::Null, &Value::Null));
    assert_eq!(evidence["ghost_one_external_space"], json!("d_dimensional"));
    assert_eq!(evidence["erased_groups"][0]["deciders"], json!({}));
    // the admission and the direct closing's validator take it
    let mut pass = doc.clone();
    for (k, v) in [("verdict", json!("pass")), ("refusals", json!([])), ("refusals_total", json!(0))] {
        pass[k] = v;
    }
    pass["refusals_by_name"] = json!({});
    pass["barrier_sha256"] = json!(sha("b"));
    pass["outputs_digest"] = json!(sha("d"));
    pass["direct_records"] = records.clone();
    pass["direct_run_evidence"] = evidence.clone();
    let v = DirectVerdict::admit(render_verdict(&pass).unwrap().as_bytes(), Some(A)).unwrap();
    assert_eq!(v.outcome, DirectOutcome::Pass);
    let run = RunBindings {
        option: A,
        plan_sha256: Sha256Hex::parse(binding.0.as_deref().unwrap()).unwrap(),
        barrier_sha256: Sha256Hex::parse(&sha("b")).unwrap(),
        outputs_digest: Sha256Hex::parse(&sha("d")).unwrap(),
        run_id: run_id.clone(),
    };
    DirectRunEvidence::admit_typed(&evidence, &run).expect("DC's validator");
    // direct-step's admit_evidence on what the gate wrote: refused without the flag, admitted with it
    let graphs = BTreeMap::from([("G_G".to_owned(), (0u8, BTreeSet::from(["g1".to_owned()])))]);
    let step = |provisional| admit_run_evidence(&evidence, Some(&records), A, 1, None, graphs.clone(), &[], provisional);
    assert_eq!(step(false).unwrap_err().name(), "RunEvidenceMissing");
    assert_eq!(step(true).expect("a provisional admission"), vec![LIMIT_ERASED_EXACT_ONLY, LIMIT_RECEIPTS_UNVERIFIED]);
    // each missing source: DirectEvidenceUnfilled, naming its section
    let no_barrier = (binding.0.clone(), None, binding.2.clone());
    assert!(unfilled(&fill_sources(&run_id, &no_barrier, Some(None)), &tally).contains("barrier_sha256"));
    assert!(unfilled(&fill_sources(&run_id, &binding, None), &tally).contains("publication_manifest_sha256"));
    let mut t = DirectTally { journal: BTreeMap::new(), ..tally.clone() };
    assert!(unfilled(&pass_sources, &t).contains("constants"));
    t = tally.clone();
    t.add_rows("B_B", 0, None, &Err("the run model is of schema_version 1".into()), 1);
    assert!(unfilled(&pass_sources, &t).contains("eligibility: the run model is of schema_version 1"));
    t = tally.clone();
    t.external_spaces = BTreeSet::from(["d_dimensional".to_owned(), "four_dimensional".to_owned()]);
    assert!(unfilled(&pass_sources, &t).contains("ghost_one_external_space"));

    // the two halves of an order under the vertex cut: both declare the space of ghost number one, one from its
    // records and the other, without such a graph, from the plan's proofs that it has none
    use feynkit_renorm::campaign_join::{Engine, JOIN_SETTINGS_DIFFER, Run, compare_runs};
    let space_of = |records: &[&str], empty: Option<&[(&str, bool)]>| -> std::result::Result<Value, String> {
        let t = DirectTally {
            external_spaces: records.iter().map(|s| (*s).to_owned()).collect(),
            empty_ghost_one: empty.map(|e| e.iter().map(|(class, proved)| ((*class).to_owned(), *proved)).collect()),
            ..tally.clone()
        };
        direct_fill(&pass_sources, &t).map(|_| ()).map_err(|_| unfilled(&pass_sources, &t))?;
        Ok(direct_attest(&mut vec![], direct_fill(&pass_sources, &t)).unwrap().1["ghost_one_external_space"].clone())
    };
    let space = |records: &[&str], empty: &[(&str, bool)]| space_of(records, Some(empty));
    let (d, four) = ("d_dimensional", "four_dimensional");
    let proved = [("G_gh_G", true), ("W_gh_W", true)];
    assert_eq!(space(&[four], &[]), Ok(json!(four)));
    assert_eq!(space(&[], &proved), Ok(json!(four)));
    // no class of ghost number one in the stage scope: what the cut says of them; without a cut the settings' space
    assert_eq!(space(&[], &[]), Ok(json!(four)));
    assert_eq!(space_of(&[], None), Ok(json!(d)));
    let why = space(&[], &[("G_gh_G", true), ("W_gh_W", false)]).unwrap_err();
    assert!(why.contains("ghost_one_external_space") && why.contains("W_gh_W") && !why.contains("G_gh_G"), "{why}");
    // a record speaks before the plan
    assert_eq!(space(&[d], &proved), Ok(json!(d)));
    let run = |space: Value| {
        let names = ["settings_sha256", "row_form", "direct_option", "port_model", "order", "stage_scope"];
        let mut settings: BTreeMap<String, Value> = names.iter().map(|n| ((*n).to_owned(), json!("s"))).collect();
        settings.insert("external_space".into(), space);
        let engine = Engine {
            engine_commit: "a".repeat(40),
            engine_sha256: sha("a"),
            contraction_tool_commit: "c".repeat(40),
            contraction_tool_sha256: sha("c"),
        };
        Run { engine, settings }
    };
    let a = run(space(&[four], &[]).unwrap());
    compare_runs(&a, &run(space(&[], &proved).unwrap()), None).expect("the halves can be added");
    let e = compare_runs(&a, &run(space_of(&[], None).unwrap()), None).unwrap_err();
    assert!(e.starts_with(JOIN_SETTINGS_DIFFER) && e.contains("external_space"), "{e}");
}

/// The configured environment of the workers under a vertex cut: one more variable, by value or passed on, is refused by
/// its name. That the gate asks for it on an edited run: `under_a_vertex_cut_an_environment_edited_after_the_plan_*`.
#[test]
fn a_cut_runs_workers_have_no_other_variable() {
    let workers = |keys: &str| RunConfig::parse(&format!("[backend]\nname = \"groups\"\n[workers]\n{keys}\n")).unwrap().workers;
    let known = workers("pass_env = [\"SYMBOLICA_LICENSE\"]\nenv = { GAMMALOOP_FAST_RESTORE = \"on\" }");
    for (name, w) in [
        ("VAKINT_LOWERING", workers("pass_env = [\"VAKINT_LOWERING\"]")),
        ("GAMMALOOP_RSTAR_TERMS", workers("env = { GAMMALOOP_RSTAR_TERMS = \"bare\" }")),
    ] {
        for cut in [VertexCut::LoopOrderZero, VertexCut::Counterterms] {
            assert_eq!(check_worker_environment(cut, &known), None);
            let r = check_worker_environment(cut, &w).expect("refused");
            assert_eq!((r.name, r.class.as_deref()), ("WorkerEnvironment", None));
            assert!(r.detail.contains(name), "{}", r.detail);
        }
        assert_eq!(check_worker_environment(VertexCut::Uncut, &w), None);
    }
}

/// Under a vertex cut the raw records, the contracted lines and the class record of a class are of the external space
/// that its ghost number in the plan gives it, in the class of ghost number 0 as in the one of ghost number 1; one
/// document of the other space is refused by name.
#[test]
fn the_records_of_a_cut_runs_class_are_of_its_own_external_space() {
    let spaces = [ExternalSpace::DDimensional, ExternalSpace::FourDimensional];
    let cuts = [VertexCut::LoopOrderZero, VertexCut::Counterterms];
    for (ghost, space) in (0..).zip(spaces) {
        for cut in cuts {
            assert_eq!(space_of_class(cut, true, ghost).unwrap(), Some(space));
            assert_eq!(space_of_class(cut, false, ghost).unwrap(), None);
        }
        assert_eq!(space_of_class(VertexCut::Uncut, true, ghost).unwrap(), None);
    }
    assert!(cuts.iter().all(|cut| space_of_class(*cut, true, 2).is_err()));
    let chunk = |raw: &[ExternalSpace], lines: &[ExternalSpace]| {
        let names = |stated: &[ExternalSpace]| stated.iter().map(|s| s.name().to_owned()).collect();
        Some(DirectChunkFacts { external_spaces: names(raw), line_spaces: names(lines), ..Default::default() })
    };
    // a class record as the reader takes it, with the header's space as the contraction writes it
    let class_record = |header: Value| {
        let bytes = json!({"header": header}).to_string();
        read_class_record_document("G_gh_G", bytes.as_bytes(), &[], &Default::default(), ValueForm::Plain)
    };
    for (of_class, other) in [(spaces[0], spaces[1]), (spaces[1], spaces[0])] {
        let own = chunk(&[of_class], &[of_class]);
        let stated = |space: ExternalSpace| match space {
            ExternalSpace::DDimensional => class_record(json!({})),
            ExternalSpace::FourDimensional => class_record(json!({"external_space": "four_dimensional"})),
        };
        let (right, wrong) = (stated(of_class), stated(other));
        let check = |chunk: &Option<DirectChunkFacts>, record: Option<&DirectClassRecordFacts>| -> Vec<String> {
            let chunks = [own.clone(), None, chunk.clone()];
            let refusals = check_external_space(of_class, "G_gh_G", &chunks, record);
            refusals
                .into_iter()
                .map(|r| {
                    assert_eq!((r.name, r.class.as_deref()), ("ExternalSpaceNotTheClass", Some("G_gh_G")));
                    assert!(r.detail.ends_with(&format!("by its ghost number {}", of_class.name())), "{}", r.detail);
                    r.detail.split(':').next().unwrap().to_owned()
                })
                .collect()
        };
        assert!(check(&chunk(&[], &[]), None).is_empty() && check(&own, Some(&right)).is_empty());
        for raw in [&[other][..], &spaces[..]] {
            assert_eq!(check(&chunk(raw, &[of_class]), Some(&right)), ["stated by its raw records"]);
            assert_eq!(check(&chunk(&[of_class], raw), Some(&right)), ["stated by its contracted lines"]);
        }
        assert_eq!(check(&own, Some(&wrong)), ["stated by its class record"]);
        assert_eq!(check(&chunk(&[other], &[other]), Some(&wrong)).len(), 3);
    }
}

/// A ghost-zero `not_requested` record stamped `no_flagged_group` is not counted, as the engine does not count it, so
/// it does not break the cross-check with the journal. Counting it would.
#[test]
fn a_ghost_zero_not_requested_record_does_not_break_the_constants_cross_check() {
    use crate::direct_fill::{DirectTally, direct_fill};
    use crate::direct_readers::tally_constant;
    let stamp = |constant: &str| DirectStamp {
        option: "A".into(),
        constant: constant.into(),
        flagged: "no_flagged_group".into(),
        elements_clean: true,
        retained: vec![],
        insertion_roles: vec![],
        symbols: Value::Null,
        regularization_sha256: String::new(),
        loop_normalisation: Value::Null,
        erased: None,
    };
    let mut raw = BTreeMap::new();
    tally_constant(&mut raw, &stamp("not_requested"));
    assert!(raw.is_empty(), "{raw:?}");
    tally_constant(&mut raw, &stamp("complete"));
    assert_eq!(raw, BTreeMap::from([("no_flagged_group".to_owned(), 1)]));
    // the journal of the same two records, as the engine counts them: one complete record
    let journal = BTreeMap::from([("no_flagged_group".to_owned(), 1)]);
    let sha = |c: &str| c.repeat(64);
    let binding = (Some(sha("a")), Some(sha("b")), Some(sha("d")));
    let tally = DirectTally { raw_flagged: raw, journal: journal.clone(), ..Default::default() };
    let (_, evidence) = direct_fill(&fill_sources("run", &binding, Some(None)), &tally).expect("filled");
    assert_eq!(evidence["constants"], json!({"no_flagged_group": 1, "flagged_all_resolved": 0, "unresolved": 0}));
    // a tally that counts every record against the same journal: refused
    let both = BTreeMap::from([("no_flagged_group".to_owned(), 2)]);
    let every = DirectTally { raw_flagged: both, journal, ..Default::default() };
    assert!(unfilled(&fill_sources("run", &binding, Some(None)), &every).contains("constants"));
}

/// On option C the fill writes `option_c` from the ADMITTED raw records of option C, `fallbacks`
/// and the eight `root_channels` summed, the four orders as maxima. Two records give the counter below. Option A
/// still writes `null`, and a record of option A carrying one of C's fields is refused by the admission
/// (`OptionCFieldOnOptionA`), so it can never reach the tally.
#[test]
fn option_c_counters_are_summed_from_the_admitted_raw_records_and_option_a_writes_null() {
    use crate::direct_fill::{DirectTally, direct_fill};
    use crate::direct_readers::{DirectChunkFacts, tally_option_c};
    use feynkit_renorm::direct_admission::{DirectOptionLabel, admit_direct_member};
    use feynkit_renorm::mu_ladder::binding::OptionCCounters;
    use feynkit_renorm::networks::formats::DIRECT_VALUE_FORM;
    let record = |id: &str, option: &str| {
        json!({
            "id": id, "key_form": DIRECT_VALUE_FORM, "direct_option": option, "constant": "complete", "keys": [],
            "insertion_roles": ["breaking"], "symbols": null, "regularization_sha256": "0".repeat(64),
            "loop_normalisation": {"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"},
            "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [],
            "coloured_elements_clean": true, "record_level": "elements", "elements": [],
        })
    };
    let option_c = |id: &str, fallbacks: u64, channels: [u64; 7], orders: [Value; 4]| {
        let mut v = record(id, "C");
        let [certified, pole, constant, zero_constant, margin, empty, mixed] = channels;
        v["fallbacks"] = json!(fallbacks);
        v["root_channels"] = json!({
            "certified": certified, "pole": pole, "constant": constant, "zero_constant": zero_constant,
            "fallbacks": fallbacks, "margin": margin, "empty": empty, "mixed": mixed,
        });
        let names = ["scalar_order_max", "root_scalar_order_max", "master_order_max", "master_depth_max"];
        for (k, o) in names.into_iter().zip(orders) {
            v[k] = o;
        }
        v
    };
    let first = option_c("g1", 1, [3, 1, 2, 0, 0, 0, 1], [json!(2), json!(1), Value::Null, Value::Null]);
    let second = option_c("g2", 2, [1, 0, 4, 1, 1, 2, 0], [json!(1), json!(3), json!(4), json!(2)]);
    // both admitted, of option C; each counted once into the chunk's counter
    let mut chunk = DirectChunkFacts { journal_constants: Some(json!({})), ..Default::default() };
    for v in [&first, &second] {
        let stamp = admit_direct_member(v, "key_form").expect("admitted").expect("direct");
        assert_eq!(stamp.option, DirectOptionLabel::C.label());
        tally_option_c(&mut chunk.option_c, v).expect("C's fields read");
    }
    let expected = json!({
        "fallbacks": 3,
        "root_channels": {
            "certified": 4, "pole": 1, "constant": 6, "zero_constant": 1,
            "fallbacks": 3, "margin": 1, "empty": 2, "mixed": 1,
        },
        "scalar_order_max": 2, "root_scalar_order_max": 3, "master_order_max": 4, "master_depth_max": 2,
    });
    let channels = [("certified", 4), ("pole", 1), ("constant", 6), ("zero_constant", 1), ("fallbacks", 3)];
    let channels = channels.into_iter().chain([("margin", 1), ("empty", 2), ("mixed", 1)]);
    let counters = OptionCCounters {
        fallbacks: 3,
        root_channels: channels.map(|(k, n)| (k.to_owned(), n)).collect(),
        scalar_order_max: Some(2),
        root_scalar_order_max: Some(3),
        master_order_max: Some(4),
        master_depth_max: Some(2),
    };
    assert_eq!(chunk.option_c, Some(counters));
    // a record of option A carrying one of C's fields: refused by name, never tallied
    let mut a = record("g3", "A");
    a["fallbacks"] = json!(0);
    let refusal = admit_direct_member(&a, "key_form").expect_err("refused");
    assert!(refusal.starts_with("OptionCFieldOnOptionA: g3 "), "{refusal}");
    // the fill: option C writes the counter, option A writes null, option C without a counter is unfilled
    let sha = |c: &str| c.repeat(64);
    let binding = (Some(sha("a")), Some(sha("b")), Some(sha("d")));
    let mut tally = DirectTally::default();
    tally.add_chunks("G_G", 0, &[Some(chunk)]);
    assert!(tally.unread.is_empty(), "{:?}", tally.unread);
    let mut sources = fill_sources("run", &binding, Some(None));
    let (_, evidence_a) = direct_fill(&sources, &tally).expect("option A filled");
    assert_eq!(evidence_a["option_c"], Value::Null);
    sources.option = DirectOptionLabel::C;
    let (records, evidence_c) = direct_fill(&sources, &tally).expect("option C filled");
    assert_eq!((&records["direct_option"], &evidence_c["option_c"]), (&json!("C"), &expected));
    assert!(unfilled(&sources, &DirectTally::default()).contains("option_c: no admitted raw record of option C"));
}

/// A raw `unresolved` complete record (journal 0/0/1) and its contracted line carrying `erased_groups` that COVER the
/// raw record's retained group (a complete two-decider erasure of the run's pinned side file): the categories are
/// reconciled after the raw-vs-journal check (0/1/0), the record leaves `unresolved_groups`, and the evidence states
/// the entry with both deciders and its identity; a second raw unresolved record without such a line stays unresolved.
/// Controls, each unfilled `constants` by name: a line that does not cover the record (its entry another group's), an
/// entry of another side file than the pinned one, a run that pins none, and a line whose raw record is not an
/// unresolved complete one.
#[test]
fn a_two_decider_line_resolves_its_raw_unresolved_record_and_fills_the_deciders() {
    use crate::direct_fill::{DirectTally, direct_fill, reconcile_erasures};
    use crate::direct_readers::LineErasure;
    use feynkit_renorm::direct_admission::{RECORD_LOCATION, RetainedContent};
    use feynkit_renorm::mu_ladder::binding::{ConstantCategories, ERASED_GROUP_DECIDERS, ErasedGroup, ErasureIdentity};
    let sha = |c: &str| c.repeat(64);
    let binding = (Some(sha("a")), Some(sha("b")), Some(sha("d")));
    let group = |terms: &str| {
        json!({"graph": "g1", "r": 1, "k": 0, "mass_state": "identified", "factor": "1", "terms": terms})
    };
    let (content, _) = RetainedContent::of_group(&group("x - x"), RECORD_LOCATION).unwrap();
    let side = sha("e");
    let entry = |c: &RetainedContent, side: &str| ErasedGroup {
        group: c.name(),
        terms_sha256: Some(c.terms_sha256.clone()),
        deciders: ERASED_GROUP_DECIDERS.iter().map(|d| ((*d).to_owned(), "zero".to_owned())).collect(),
        identity: Some(ErasureIdentity {
            engine_commit: "5e4a93472690869e98360cbe48f5293acd7c7dff".into(),
            contraction_tool_commit: "3889d58e7c2f4edc5f21749c8b4d06528adc3f81".into(),
            second_decider_sha256: sha("c"),
            side_file_sha256: side.to_owned(),
        }),
        gate: None,
    };
    let key = "G_G: g1".to_owned();
    let unresolved = BTreeMap::from([("unresolved".to_owned(), 1)]);
    let line = |entries: Vec<ErasedGroup>| LineErasure { flagged: "flagged_all_resolved".into(), erased: Ok(entries) };
    let tally = DirectTally {
        raw_flagged: unresolved.clone(),
        journal: unresolved,
        unresolved: vec![key.clone()],
        raw_retained: BTreeMap::from([(key.clone(), Ok(BTreeSet::from([content.clone()])))]),
        line_erasures: BTreeMap::from([(key.clone(), line(vec![entry(&content, &side)]))]),
        second_verdicts_sha256: Some(side.clone()),
        ..Default::default()
    };
    // the reconciliation alone
    let raw = ConstantCategories { no_flagged_group: 0, flagged_all_resolved: 0, unresolved: 1 };
    let r = reconcile_erasures(&raw, &tally).unwrap();
    assert_eq!(r.constants, ConstantCategories { no_flagged_group: 0, flagged_all_resolved: 1, unresolved: 0 });
    assert!(r.unresolved_groups.is_empty(), "{:?}", r.unresolved_groups);
    assert_eq!((r.erased, r.resolved), (vec![entry(&content, &side)], BTreeSet::from([key.clone()])));
    // the fill: the reconciled categories, the deciders and the identity filled
    let (_, evidence) = direct_fill(&fill_sources("run", &binding, Some(None)), &tally).expect("filled");
    assert_eq!(evidence["constants"], json!({"no_flagged_group": 0, "flagged_all_resolved": 1, "unresolved": 0}));
    assert_eq!(evidence["unresolved_groups"], json!([]));
    let erased = &evidence["erased_groups"][0];
    assert_eq!(erased["group"], json!(content.name()));
    assert_eq!(erased["deciders"], json!({"exact_reduction": "zero", "second_decider": "zero"}));
    assert_eq!(erased["identity"]["side_file_sha256"], json!(side));
    // without a raw unresolved record, no line and no change: the raw categories as before
    let plain = DirectTally { raw_retained: BTreeMap::new(), line_erasures: BTreeMap::new(), ..tally.clone() };
    let (_, evidence) = direct_fill(&fill_sources("run", &binding, Some(None)), &plain).expect("filled");
    assert_eq!(evidence["constants"], json!({"no_flagged_group": 0, "flagged_all_resolved": 0, "unresolved": 1}));
    assert_eq!(evidence["unresolved_groups"], json!([key]));
    // CONTROLS: unfilled `constants`, each naming why
    let other = RetainedContent::of_group(&group("y - y"), RECORD_LOCATION).unwrap().0;
    let uncovered =
        DirectTally { line_erasures: BTreeMap::from([(key.clone(), line(vec![entry(&other, &side)]))]), ..tally.clone() };
    let why = unfilled(&fill_sources("run", &binding, Some(None)), &uncovered);
    assert!(why.contains("constants") && why.contains("does not cover"), "{why}");
    let foreign = DirectTally { second_verdicts_sha256: Some(sha("f")), ..tally.clone() };
    assert!(unfilled(&fill_sources("run", &binding, Some(None)), &foreign).contains("names the side file"));
    let unpinned = DirectTally { second_verdicts_sha256: None, ..tally.clone() };
    assert!(unfilled(&fill_sources("run", &binding, Some(None)), &unpinned).contains("names the side file"));
    let mut two = tally.clone();
    two.raw_flagged.insert("unresolved".into(), 2);
    two.journal.insert("unresolved".into(), 2);
    two.unresolved.push("G_G: g2".into());
    let (_, evidence) = direct_fill(&fill_sources("run", &binding, Some(None)), &two).expect("filled");
    assert_eq!(evidence["constants"], json!({"no_flagged_group": 0, "flagged_all_resolved": 1, "unresolved": 1}));
    assert_eq!(evidence["unresolved_groups"], json!(["G_G: g2"]));
    let stray = DirectTally { raw_retained: BTreeMap::new(), ..tally.clone() };
    assert!(unfilled(&fill_sources("run", &binding, Some(None)), &stray).contains("not an unresolved complete record"));
}

/// The fill's sources of the test run: option A, one planned and counted graph.
fn fill_sources<'a>(
    run_id: &'a str,
    binding: &'a (Option<String>, Option<String>, Option<String>),
    publication: Option<Option<String>>,
) -> crate::direct_fill::FillSources<'a> {
    crate::direct_fill::FillSources {
        option: feynkit_renorm::direct_admission::DirectOptionLabel::A,
        run_id: Some(run_id),
        binding,
        graphs_planned: 1,
        graphs_counted: 1,
        publication,
    }
}

/// The gate's refusal of a would-be direct pass whose evidence is not filled: exactly `DirectEvidenceUnfilled`, its
/// detail returned.
fn unfilled(sources: &crate::direct_fill::FillSources<'_>, t: &crate::direct_fill::DirectTally) -> String {
    let mut r = vec![];
    assert!(direct_attest(&mut r, crate::direct_fill::direct_fill(sources, t)).is_none());
    assert_eq!(names(&r), vec!["DirectEvidenceUnfilled"]);
    r[0].detail.clone()
}

/// The eligibility rows come from the frozen networks' `occurrences[].rule` through the run model's vertex rules
/// (operator, role, loop order), `eligible` by `graph_eligibility` (no second rule). A model whose schema version
/// is not 2 gives no row; the lines of one graph that disagree, an unknown rule, and an unread networks file leave
/// the section unfilled.
#[test]
fn the_eligibility_rows_come_from_the_networks_through_the_v2_model() {
    use crate::direct_fill::{DirectTally, eligibility_model, eligibility_schema, graph_row};
    let model = eligibility_model(Path::new(V2_MODEL)).expect("a V2 model");
    let s0 = "S0_G_G_G".to_owned();
    let row = graph_row(&model, ("G_G", "g1", 0), 1, &[s0.clone(), s0.clone()], 1).unwrap();
    assert!(row.eligible && row.refusal.is_none(), "{row:?}");
    let counts = (row.breaking, row.ct_singular, row.vertex_loop_orders);
    assert_eq!((row.operators.clone(), counts), (BTreeMap::from([("S0".to_owned(), 2)]), (0, 0, 0)));
    let breaking = "Delta1_gh_G_U_Ubar".to_owned();
    let row = graph_row(&model, ("B_gh_B", "g2", 1), 1, &[breaking.clone(), "S0_G_U_Ubar".to_owned()], 1).unwrap();
    assert!(row.eligible, "{row:?}");
    assert_eq!((row.operators.len(), row.breaking), (2, 1));
    // a breaking vertex in a ghost-zero class: a row, not eligible, with the rule's own reason
    let row = graph_row(&model, ("G_G", "g3", 0), 1, &[breaking.clone()], 1).unwrap();
    assert!(!row.eligible && row.refusal.as_deref().is_some_and(|w| w.contains("Breaking")), "{row:?}");
    assert!(graph_row(&model, ("G_G", "g4", 0), 1, &["no_such_rule".to_owned()], 1).is_err());
    // A version-1 model gives no row
    let v1 = feynkit_model::Model::standard_model();
    assert!(eligibility_schema(&v1).unwrap_err().contains("schema_version 1"));
    // the gate's reading of networks.jsonl: one occurrence set per graph over its decorations
    let dir = tempfile::tempdir().unwrap();
    let line = |g: &str, loops: u64, label: u64, rules: &[&str]| {
        let occurrences: Vec<Value> =
            rules.iter().map(|r| json!({"vertex": 0, "rule": r, "row": 0, "label": null})).collect();
        json!({"class": "G_G", "graph": g, "loops": loops, "labels": [[label, 0]],
               "network": {"sha256": format!("{g}{label}")}, "occurrences": occurrences})
        .to_string()
    };
    let text = [line("g1", 1, 1, &["S0_G_G_G", "S0_G_G_G"]), line("g1", 1, 2, &["S0_G_G_G", "S0_G_G_G"]),
                line("g5", 1, 1, &["S0_G_G_G"]), line("g5", 2, 2, &["S0_G_G_G"])].join("\n");
    let path = dir.path().join("networks.jsonl");
    std::fs::write(&path, text).unwrap();
    let n = read_networks(&path, "G_G").expect("read");
    assert_eq!((n.occurrences["g1"].len(), n.occurrences["g5"].len()), (1, 2));
    let mut t = DirectTally::default();
    t.add_rows("G_G", 0, Some(&n), &Ok(model.clone()), 1);
    t.add_rows("B_B", 0, None, &Ok(model), 1);
    assert_eq!(t.eligibility.iter().map(|r| r.graph.as_str()).collect::<Vec<_>>(), vec!["g1"]);
    assert_eq!(t.unread["eligibility"].len(), 2, "{:?}", t.unread);
}

// The status reads a direct verdict with the gate's own seal ----

/// `gate_state_in` (the status seal), on the writer's `/3` and on changes of it: a verified direct run binds a valid
/// pass (`finished`), a genuine refusal with all its names (beyond the cap), a pass without an attestation and
/// another option (`gate_failed`, the admission's names); the seal is the gate's own (a diverging local `frozen.json`
/// changes nothing); a foreign `/3` on a tagged run, a `/3` without run or seal, another attempt or barrier stay
/// `gate_pending`; a `/2` is read with no settings lookup.
#[test]
fn the_status_reads_a_direct_verdict_with_the_gates_own_seal() {
    use crate::groups_status::{gate_state, gate_state_in};
    let mut s = Soft::default();
    let dir = tempfile::tempdir().unwrap();
    let (doc, _) = early_run(dir.path(), "settings.toml", DIRECT_A, None);
    let (run, sealed) = (dir.path().join("run"), dir.path().join("frozen.json"));
    let sha = |c: &str| c.repeat(64);
    let binding = json!({"plan_sha256": doc["plan_sha256"], "barrier_sha256": sha("b"), "outputs_digest": sha("d")});
    let mut refused = doc.clone();
    refused["barrier_sha256"] = binding["barrier_sha256"].clone();
    refused["outputs_digest"] = binding["outputs_digest"].clone();
    let mut pass = refused.clone();
    pass["verdict"] = json!("pass");
    pass["refusals"] = json!([]);
    pass["refusals_total"] = json!(0);
    pass["refusals_by_name"] = json!({});
    pass["direct_records"] = json!({"run_id": pass["run_id"], "plan_sha256": pass["plan_sha256"],
                                    "barrier_sha256": sha("b"), "outputs_digest": sha("d"), "direct_option": "A"});
    pass["direct_run_evidence"] = json!({"of": "DC"});
    let v = dir.path().join("verdict.json");
    let state = |d: &Value, attempt: &str, run: Option<&Path>, sealed: Option<&Path>| {
        std::fs::write(&v, render_verdict(d).unwrap()).unwrap();
        gate_state_in("finished", &v, attempt, &binding, run, sealed)
    };
    let with_seal = |d: &Value| state(d, "A1", Some(&run), Some(&sealed));
    let note = |r: &(String, Option<String>)| r.1.clone().unwrap_or_default();
    // a valid pass, a genuine refusal
    soft_eq!(s, with_seal(&pass).0, "finished");
    let r = with_seal(&refused);
    soft_eq!(s, r.0, "gate_failed");
    soft_ok!(s, note(&r).contains("NotMultiplet"), "{r:?}");
    // a genuine refusal above the 2,000 cap: a name only beyond the cap is named
    let mut big = refused.clone();
    big["refusals_by_name"] = json!({"NotMultiplet": 1, "RawRecordCount": 2499});
    big["refusals_total"] = json!(2500);
    big["refusals"] = json!(vec![refused["refusals"][0].clone(); 2000]);
    let r = with_seal(&big);
    soft_ok!(s, r.0 == "gate_failed" && note(&r).contains("RawRecordCount"), "{r:?}");
    // a pass without its evidence, a pass of the other option: the admission's names
    let mut no_evidence = pass.clone();
    no_evidence["direct_run_evidence"] = Value::Null;
    let r = with_seal(&no_evidence);
    soft_ok!(s, r.0 == "gate_failed" && note(&r).contains("DirectAttestationMissing"), "{r:?}");
    let mut other = pass.clone();
    other["direct_option"] = json!("C");
    other["direct_records"]["direct_option"] = json!("C");
    let r = with_seal(&other);
    soft_ok!(s, r.0 == "gate_failed" && note(&r).contains("DirectOptionMismatch"), "{r:?}");
    // the gate's own seal decides: a local frozen.json with another settings digest changes nothing
    std::fs::write(run.join("frozen.json"), json!({"settings_sha256": sha("0")}).to_string()).unwrap();
    soft_eq!(s, with_seal(&pass).0, "finished");
    let r = with_seal(&refused);
    soft_ok!(s, r.0 == "gate_failed" && note(&r).contains("NotMultiplet"), "{r:?}");
    // another attempt, another barrier record: pending, as in the base
    soft_eq!(s, state(&pass, "A2", Some(&run), Some(&sealed)).0, "gate_pending");
    let mut moved = pass.clone();
    moved["barrier_sha256"] = json!(sha("c"));
    moved["direct_records"]["barrier_sha256"] = json!(sha("c"));
    soft_eq!(s, with_seal(&moved).0, "gate_pending");
    // without the run or the seal, or with a seal of other settings: the base "not of the format"
    for (what, run_given, sealed_given) in [("no run", None, Some(sealed.as_path())), ("no seal", Some(run.as_path()), None)] {
        let r = state(&pass, "A1", run_given, sealed_given);
        soft_ok!(s, r.0 == "gate_pending" && note(&r).contains("not of the format"), "{what}: {r:?}");
    }
    let other_seal = dir.path().join("other_seal.json");
    std::fs::write(&other_seal, json!({"settings_sha256": sha("0")}).to_string()).unwrap();
    let r = state(&pass, "A1", Some(&run), Some(&other_seal));
    soft_ok!(s, r.0 == "gate_pending" && note(&r).contains("not of the format"), "{r:?}");
    // a foreign /3 on a genuinely tagged run (its settings verified, tagged)
    let tagged = tempfile::tempdir().unwrap();
    let _ = early_run(tagged.path(), "settings.toml", "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv\"\n", None);
    let r = state(&pass, "A1", Some(&tagged.path().join("run")), Some(&tagged.path().join("frozen.json")));
    soft_ok!(s, r.0 == "gate_pending" && note(&r).contains("not of the format"), "{r:?}");
    // a /2 pass: the base, with no settings lookup (the run's settings removed changes nothing)
    let mut two = pass.clone();
    two["format"] = json!(GATE_SCHEMA);
    std::fs::remove_file(run.join("settings.toml")).unwrap();
    soft_eq!(s, with_seal(&two), gate_state("finished", &v, "A1", &binding));
    soft_eq!(s, with_seal(&two).0, "finished");
    // a state other than finished is kept
    soft_eq!(s, gate_state_in("running", &v, "A1", &binding, Some(&run), Some(&sealed)), ("running".to_owned(), None));
    s.done();
}

/// The `/3` gate on the pair of `tests/fixtures/erased_twin`, read by the gate's own chunk reader on the files its receipt hashes: the raw record's raised flags are not refused (`RawRecordFlagged`)
/// when THE shared decision resolves them through the admitted twin with the run's frozen side pin; every negative
/// (no pin, a wrong pin, a missing before-identification entry, a dirty contracted flag, an absent raw flag) and the
/// tagged path keep the refusal. The other refusals of this one-graph chunk (its journal, the chunk sum, the engine
/// of the test's seal) are not this test's.
#[test]
fn the_gate_refuses_a_raised_raw_flag_unless_the_twin_resolves_it() {
    const ID: &str = "B_gh_B_E_Ebar-916b30fbf2e31d6b";
    const RAW: &str = include_str!("../../zside/tests/vectors/record_zero.json");
    const LINE: &str = include_str!("../tests/fixtures/erased_twin/contracted.jsonl");
    const PIN: &str = "6839a08a3d930aa211b55a3e14aca83891c6439fd1b6298fe7e34dfd4df7e231";
    let class = "B_gh_B_E_Ebar";
    let gate = |raw: &str, line: &str, direct: bool, pin: Option<&str>| -> (Vec<&'static str>, Option<BTreeSet<String>>) {
        let dir = tempfile::tempdir().unwrap();
        let rel = format!("work/{class}/c0-twin");
        let work = dir.path().join(&rel);
        std::fs::create_dir_all(&work).unwrap();
        std::fs::write(work.join("records.jsonl"), raw).unwrap();
        std::fs::write(work.join("contracted.jsonl"), line).unwrap();
        std::fs::write(work.join("chunk_sum.json"), "{}").unwrap();
        let sha = |f: &str| sha256_hex(&std::fs::read(work.join(f)).unwrap());
        let ids = vec![ID.to_owned()];
        let record = json!({"formulation": crate::multiplet::FORMULATION, "group": class, "work_dir": rel,
            "graph_ids_sha256": sha256_hex(ID.as_bytes()), "records_sha256": sha("records.jsonl"),
            "contracted_sha256": sha("contracted.jsonl"), "chunk_sum_sha256": sha("chunk_sum.json"),
            "chunk": 0, "chunks": 1, "first": 0, "end": 1, "graphs": 1});
        let checks: BTreeMap<String, bool> = UNIT_CHECKS.iter().map(|c| ((*c).to_owned(), true)).collect();
        let unit = unit_id(class, 0);
        let (found, facts) = read_chunk_with(
            dir.path(),
            class,
            0,
            1,
            (0, 1),
            Some(&ids),
            &record,
            &checks,
            "",
            ValueForm::Plain,
            direct.then_some((1, unit.as_str(), pin)),
        );
        let c = ClassFacts {
            id: class.into(),
            status: "generated".into(),
            total: Some(1),
            ghost_number: 1,
            chunks_planned: 1,
            chunks: vec![found],
            generated: Some(ids.clone()),
            listing_invalid: vec![],
            networks: None,
            class_record: None,
            summary: None,
            status_entry: None,
        };
        let resolved = facts.as_ref().map(|f| f.raw_flags_resolved.clone());
        let d = facts.map(|f| DirectClassFacts { chunks: vec![Some(f)], class_record: None });
        let mut counts = Counts::default();
        (names(&check_class_with(&c, &sealed(), &mut counts, d.as_ref())), resolved)
    };
    let line_of = |v: &Value| serde_json::to_string(v).unwrap() + "\n";
    let (raw, line): (Value, Value) = (serde_json::from_str(RAW.trim()).unwrap(), serde_json::from_str(LINE.trim()).unwrap());
    // the pair with the run's pin: resolved, not refused
    let (n, resolved) = gate(RAW, LINE, true, Some(PIN));
    assert!(!n.contains(&"RawRecordFlagged"), "{n:?}");
    assert_eq!(resolved, Some(BTreeSet::from([ID.to_owned()])));
    // no pin, a wrong pin
    for pin in [None, Some("0".repeat(64))] {
        let (n, resolved) = gate(RAW, LINE, true, pin.as_deref());
        assert!(n.contains(&"RawRecordFlagged"), "pin {pin:?}: {n:?}");
        assert_eq!(resolved, Some(BTreeSet::new()));
    }
    // a missing before-identification entry
    let mut l = line.clone();
    let list = l["erased_groups"].as_array_mut().unwrap();
    let at = list.iter().position(|e| e["group"].as_str().is_some_and(|g| g.contains("/before_mass_identification/")));
    list.remove(at.unwrap());
    let (n, _) = gate(RAW, &line_of(&l), true, Some(PIN));
    assert!(n.contains(&"RawRecordFlagged"), "a missing before-identification entry: {n:?}");
    // a dirty contracted flag
    let mut l = line.clone();
    l["checks"]["auxiliary_mass"] = json!(true);
    let (n, _) = gate(RAW, &line_of(&l), true, Some(PIN));
    assert!(n.contains(&"RawRecordFlagged"), "a dirty contracted flag: {n:?}");
    // an absent raw flag
    let mut r = raw.clone();
    r["checks"].as_object_mut().unwrap().remove("master_constant");
    let (n, _) = gate(&line_of(&r), LINE, true, Some(PIN));
    assert!(n.contains(&"RawRecordFlagged"), "an absent raw flag: {n:?}");
    // the tagged path (no direct reader): refused as before
    let (n, resolved) = gate(RAW, LINE, false, Some(PIN));
    assert!(n.contains(&"RawRecordFlagged"), "the tagged path: {n:?}");
    assert_eq!(resolved, None);
}

// ---- exact integers ----

/// The config's `[backend] order` and a plan group's ghost number are read by name, never defaulted: the gate's and
/// `groups-dots`' ONE order reader (`config_order`; a missing or mistyped order was read as 2, an oversized one
/// narrowed by `as u32`), the runner's config (no serde default), the gate's plan ghost number (`PlanGhostNumber`; it
/// was read as 0) and the driver's plan reader (`groups::read_plan`; it was read as 0).
#[test]
fn the_config_order_and_the_plan_ghost_number_are_read_by_name() {
    use gammaloop_renorm::backend::BackendFactory;
    let order = |text: &str| {
        let table: toml::Table = toml::from_str(text).unwrap();
        config_order(&table, "groups_gate::gate_run").map_err(|e| format!("{e:#}"))
    };
    let at = "REFUSED [NotExactInteger] at groups_gate::gate_run";
    assert_eq!(order("order = 3\n"), Ok(3));
    assert_eq!(order("name = \"groups\"\n"), Err(format!("{at}: the config names no order: [backend] order")));
    assert_eq!(order("order = \"2\"\n"), Err(format!("{at}: the config's order is not an integer: \"2\"")));
    assert_eq!(order("order = 2.0\n"), Err(format!("{at}: the config's order is not an integer: 2.0")));
    for n in [-1_i64, (1_i64 << 32) + 2] {
        assert_eq!(
            order(&format!("order = {n}\n")),
            Err(format!("{at}: the config's order does not fit u32: {n}"))
        );
    }

    // the runner's config: a config without an order is refused by the field's name (the serde default read it as 2)
    let dir = tempfile::tempdir().unwrap();
    let config: toml::Table = toml::from_str("name = \"groups\"\nmax_graphs_per_chunk = 10\n").unwrap();
    let e = crate::groups::GroupsFactory
        .create(&config, dir.path())
        .map(|_| ())
        .map_err(|e| format!("{e:#}"))
        .expect_err("a config without an order was admitted (read as 2)");
    assert!(e.contains("missing field `order`"), "{e}");
    let config: toml::Table = toml::from_str("name = \"groups\"\norder = 2\nmax_graphs_per_chunk = 10\n").unwrap();
    assert!(crate::groups::GroupsFactory.create(&config, dir.path()).is_ok());

    // the gate's plan ghost number
    let mut refusals = Vec::new();
    assert_eq!(plan_ghost_number(&json!({"ghost_number": 1}), "g1", &mut refusals), 1);
    assert!(refusals.is_empty());
    for (ghost, shown) in [(None, "null"), (Some(json!(-1)), "-1"), (Some(json!("1")), "\"1\""), (Some(json!(1.5)), "1.5")] {
        let mut g = json!({"id": "g1"});
        if let Some(ghost) = ghost {
            g["ghost_number"] = ghost;
        }
        let mut refusals = Vec::new();
        assert_eq!(plan_ghost_number(&g, "g1", &mut refusals), 0);
        assert_eq!(refusals.len(), 1, "{g}");
        assert_eq!(refusals[0].name, "PlanGhostNumber");
        assert_eq!(refusals[0].class.as_deref(), Some("g1"));
        assert_eq!(
            refusals[0].detail,
            format!(
                "REFUSED [NotExactInteger] at groups_gate::plan_ghost_number: a plan group without a non-negative \
                 integer ghost number: {shown}"
            )
        );
    }
    assert!(GATE_REFUSALS.contains(&"PlanGhostNumber"));

    // the driver's plan reader
    let path = dir.path().join("plan.json");
    let read = |ghost: Option<Value>| {
        let mut group = json!({"id": "g1", "legs": [], "n_point": 2, "graphs": {"total": 1}, "stage": "1"});
        if let Some(ghost) = ghost {
            group["ghost_number"] = ghost;
        }
        let plan = json!({
            "format": feynkit_renorm::group_plan::PLAN_FORMAT, "order": 2, "model": {"sha256": "m"},
            "chunk_rule": {"max_graphs_per_chunk": 50}, "groups": [group],
        });
        std::fs::write(&path, plan.to_string()).unwrap();
        crate::groups::read_plan(&path, 2, "m", 50).map_err(|e| format!("{e:#}"))
    };
    assert_eq!(read(Some(json!(-1))).unwrap()[0].ghost_number, -1);
    assert_eq!(read(Some(json!(1))).unwrap()[0].ghost_number, 1);
    for (ghost, shown) in [(None, "null"), (Some(json!("1")), "\"1\""), (Some(json!(1.5)), "1.5")] {
        assert_eq!(
            read(ghost).map(|_| ()),
            Err(format!(
                "REFUSED [NotExactInteger] at groups::read_plan: a plan group without an integer ghost number: {shown}"
            ))
        );
    }
}
