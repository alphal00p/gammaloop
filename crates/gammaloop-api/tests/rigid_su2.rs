//! `gammaloop_api::commands::rigid_su2`: the rigid-SU(2) CHECK on group records of the engine at one loop, by value,
//! with controls that must fail.
//!
//! The records (`tests/fixtures/rigid_su2/records/*.json.gz`, see `PROVENANCE.md` there) are the engine's group records
//! of complete classes, read through the plan's entries of those classes (`tests/fixtures/rigid_su2/plan_subset.json.gz`)
//! exactly as the command reads a run: tuples identified by their legs, tuples without generated graph taken as the
//! zero record.
//!
//! - every class passes: `W W` (all nine ordered tuples: the diagonal equal, the off-diagonal zero), `H Hdag` (a
//!   doublet and its conjugate), `Lbar E H`, `gh_W src_W`, `gh_W L src_L` (adjoint ghost, doublet, conjugate-doublet
//!   source), the ghost-number-1 classes `W gh_W` and `W W gh_B`, and `W W W` on its tuples;
//! - controls: one tuple's record multiplied by -1 fails; two tuples' records exchanged fail; one tuple dropped is
//!   `incomplete`, never `pass`; a premise refusal refuses.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::{Path, PathBuf};

use feynkit_renorm::group_graphs::Scheme;
use feynkit_renorm::rigid_su2::Su2Table;
use gammaloop_api::commands::compare_records::{bmhv_settings, values_equal};
use gammaloop_api::commands::rigid_su2::{
    check_class, read_classes, read_plan, ClassInput, ClassOutcome, TupleState,
};
use gammalooprs::initialisation::test_initialise;
use gammalooprs::model::Model;
use symbolica::atom::{Atom, AtomCore};

fn manifest() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
}

fn gunzip(path: &Path) -> String {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut text = String::new();
    flate2::read::GzDecoder::new(bytes.as_slice())
        .read_to_string(&mut text)
        .unwrap();
    text
}

struct Setup {
    model: Model,
    table: Su2Table,
    classes: BTreeMap<String, ClassInput>,
}

fn setup(tag: &str) -> Setup {
    test_initialise().unwrap();
    let model_text = gunzip(
        &manifest().join("../feynkit-renorm/tests/fixtures/rigid_su2/model_order2_minimal.json.gz"),
    );
    let model = gammalooprs::uv::bmhv_order1::model(&model_text).unwrap();
    let table = Su2Table::from_model_text(&model_text).unwrap();
    let scheme = Scheme::from_text(&model_text).unwrap();
    let fixtures = manifest().join("tests/fixtures/rigid_su2");
    let tmp =
        std::env::temp_dir().join(format!("gammaloop_rigid_su2_{tag}_{}", std::process::id()));
    let records = tmp.join("records");
    std::fs::create_dir_all(&records).unwrap();
    for entry in std::fs::read_dir(fixtures.join("records")).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().to_string();
        if let Some(stem) = name.strip_suffix(".json.gz") {
            std::fs::write(records.join(format!("{stem}.json")), gunzip(&path)).unwrap();
        }
    }
    let plan = tmp.join("plan.json");
    std::fs::write(&plan, gunzip(&fixtures.join("plan_subset.json.gz"))).unwrap();
    let (_, entries) = read_plan(&plan).unwrap();
    let (classes, summary) = read_classes(
        &table,
        &scheme,
        &entries,
        &[records],
        None,
        &BTreeSet::new(),
    )
    .unwrap();
    assert_eq!(summary["group_records_not_in_plan"], 0, "{summary}");
    let _ = std::fs::remove_dir_all(&tmp);
    Setup {
        model,
        table,
        classes: classes
            .into_iter()
            .map(|c| (c.class_id.clone(), c))
            .collect(),
    }
}

fn check(s: &Setup, class: &ClassInput) -> ClassOutcome {
    check_class(&bmhv_settings(), &s.model, &s.table, class, None).unwrap()
}

fn tuple(t: &str) -> Vec<String> {
    t.split(' ').map(str::to_owned).collect()
}

fn computed<'a>(c: &'a ClassInput, t: &str) -> &'a gammaloop_api::commands::rigid_su2::GroupRecord {
    match &c.states[&tuple(t)] {
        TupleState::Computed(r) => r,
        other => panic!("{t}: {other:?}"),
    }
}

#[test]
fn the_engines_records_pass_the_check() {
    let s = setup("pass");
    let expect = [
        ("W W", 9, 5),
        ("H Hdag", 4, 2),
        ("Lbar E H", 4, 2),
        ("gh_W src_W", 9, 3),
        ("gh_W L src_L", 12, 6),
        ("W gh_W", 9, 5),
        ("W W gh_B", 9, 5),
        ("W W W", 27, 13),
    ];
    for (class, total, with_graphs) in expect {
        let c = s
            .classes
            .get(class)
            .unwrap_or_else(|| panic!("class {class} not in the fixtures"));
        let o = check(&s, c);
        println!("{}", o.line());
        assert_eq!(o.tuples["total"], total, "{class}");
        assert_eq!(o.tuples["computed"], with_graphs, "{class}");
        assert_eq!(o.tuples["unavailable"], 0, "{class}");
        assert_eq!(o.status, "pass", "{class}: {:?}", o.failures.first());
        assert!(
            o.relations_tested > 0 && o.relations_untested == 0,
            "{class}"
        );
    }
    // the classes with non-zero records test non-zero relations
    for class in [
        "W W",
        "H Hdag",
        "Lbar E H",
        "gh_W src_W",
        "gh_W L src_L",
        "W gh_W",
    ] {
        let o = check(&s, &s.classes[class]);
        assert!(o.keys > 0 && o.relations_with_nonzero_terms > 0, "{class}");
    }
}

#[test]
fn w_w_diagonal_equal_off_diagonal_zero_by_value() {
    let s = setup("ww");
    let c = &s.classes["W W"];
    let settings = bmhv_settings();
    let g11 = &computed(c, "W1 W1").keys;
    for t in ["W2 W2", "W3 W3"] {
        let g = &computed(c, t).keys;
        assert_eq!(g.keys().collect::<Vec<_>>(), g11.keys().collect::<Vec<_>>());
        for (k, v) in g11 {
            assert!(
                values_equal(&settings, &s.model, v, &g[k])
                    .unwrap()
                    .is_equal(),
                "{t} {k:?}"
            );
        }
    }
    for t in ["W1 W2", "W2 W1"] {
        for (k, v) in &computed(c, t).keys {
            assert!(
                values_equal(&settings, &s.model, v, &Atom::Zero)
                    .unwrap()
                    .is_equal(),
                "{t} {k:?}"
            );
        }
    }
    assert!(g11.values().any(|v| !v.is_zero()));
}

fn negate(c: &mut ClassInput, t: &str) {
    let TupleState::Computed(r) = c.states.get_mut(&tuple(t)).unwrap() else {
        panic!("{t} not computed")
    };
    for v in r.keys.values_mut() {
        *v = (Atom::num(-1) * &*v).expand();
    }
}

#[test]
fn control_one_record_times_minus_one_fails() {
    let s = setup("neg");
    for (class, t) in [
        ("W W", "W2 W2"),
        ("H Hdag", "H2 H2~"),
        ("gh_W src_W", "gh_W3 src_W3"),
        ("W gh_W", "W1 gh_W1"),
    ] {
        let mut c = s.classes[class].clone();
        negate(&mut c, t);
        let o = check(&s, &c);
        assert_eq!(o.status, "fail", "{class}: the control did not fire");
        let f = &o.failures[0];
        assert!(
            f["lhs"].is_string()
                && f["rhs"].is_string()
                && f["key"].is_array()
                && f["generator"].is_u64()
        );
    }
}

#[test]
fn control_two_records_exchanged_fail() {
    let s = setup("swap");
    // pairs whose invariant entries differ (W W: delta_11 = 1, delta_12 = 0; gh_W L src_L: (sigma^3)_11 = 1,
    // (sigma^3)_22 = -1); an exchange of equal entries, e.g. (sigma^1)_21 = (sigma^3)_11, is invisible by design
    for (class, a, b) in [
        ("W W", "W1 W1", "W1 W2"),
        ("gh_W L src_L", "gh_W3 L1 src_Lbar1~", "gh_W3 L2 src_Lbar2~"),
    ] {
        let mut c = s.classes[class].clone();
        let (x, y) = (c.states[&tuple(a)].clone(), c.states[&tuple(b)].clone());
        c.states.insert(tuple(a), y);
        c.states.insert(tuple(b), x);
        assert_eq!(
            check(&s, &c).status,
            "fail",
            "{class}: the exchange of {a} and {b} was not seen"
        );
    }
}

#[test]
fn control_one_tuple_dropped_is_incomplete_never_pass() {
    let s = setup("drop");
    for (class, t) in [
        ("W W", "W3 W3"),
        ("H Hdag", "H1 H1~"),
        ("W W W", "W1 W2 W3"),
    ] {
        let mut c = s.classes[class].clone();
        c.states.insert(tuple(t), TupleState::Missing);
        let o = check(&s, &c);
        assert_eq!(o.status, "incomplete", "{class}");
        assert!(o.relations_untested > 0);
        assert!(o.reason.is_some());
    }
    // a premise refusal refuses the class without looking at its records
    let o = check_class(
        &bmhv_settings(),
        &s.model,
        &s.table,
        &s.classes["W W"],
        Some("premise".into()),
    )
    .unwrap();
    assert_eq!(o.status, "refused");
}
