//! Every subcommand of `feynkit-group-graphs` honours or REFUSES every option it is given. An option no
//! subcommand reads (`--max-vertices 2`, `--coupling-orders TAD=0`) exits non-zero and is named.
//!

use std::path::Path;
use std::process::Command;

/// Every subcommand of this build.
const SUBCOMMANDS: &[&str] = &[
    "generate",
    "compare",
    "plan",
    "orbits",
    "relabel-map",
    "label-probe",
    "check-labels",
    "content-order",
    "same-graphs",
    "pair-content",
    "select-rule",
    "dropped-classes",
    "class-list-equality",
    "empty-proofs",
    "count-classes",
    "count-summary",
    "rung-z",
    "tree-side",
    "compare-class-data",
    "read-class-record",
    "plan3-check",
    "networks",
    "networks-verify",
];

/// The subcommands of `bin` that do NOT refuse the option `opt` by name (exit 2, the option named, "REFUSED").
fn not_refusing(bin: &Path, subs: &[&str], opt: &[&str]) -> Vec<String> {
    let mut bad = Vec::new();
    for s in subs {
        let o = Command::new(bin)
            .arg(s)
            .args(opt)
            .output()
            .expect("the binary runs");
        let err = String::from_utf8_lossy(&o.stderr);
        let named = err.contains(opt[0]) && err.contains("REFUSED");
        if o.status.code() != Some(2) || !named {
            bad.push(format!(
                "{s}: exit {:?}, stderr {:?}",
                o.status.code(),
                err.lines().last().unwrap_or("")
            ));
        }
    }
    bad
}

#[test]
fn every_subcommand_refuses_an_option_it_does_not_read() {
    let bin = Path::new(env!("CARGO_BIN_EXE_feynkit-group-graphs"));
    for opt in [
        &["--max-vertices", "2"][..],
        &["--coupling-orders", "TAD=0"][..],
    ] {
        let bad = not_refusing(bin, SUBCOMMANDS, opt);
        assert!(bad.is_empty(), "{opt:?} not refused by: {bad:#?}");
    }
    // the option is refused BEFORE any work: given together with valid options of `orbits`
    let dir = std::env::temp_dir().join(format!("mu_reader_options_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let plan = dir.join("plan.json");
    std::fs::write(
        &plan,
        r#"{"format": "gamma5-twoloop-plan/2", "groups": []}"#,
    )
    .unwrap();
    let o = Command::new(bin)
        .args([
            "orbits",
            "--plan",
            plan.to_str().unwrap(),
            "--max-vertices",
            "2",
        ])
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
    assert!(o.stdout.is_empty(), "nothing is done before the refusal");
    // and with its own options only, it runs (every given option read)
    let o = Command::new(bin)
        .args(["orbits", "--plan", plan.to_str().unwrap()])
        .output()
        .unwrap();
    assert_eq!(
        o.status.code(),
        Some(0),
        "{}",
        String::from_utf8_lossy(&o.stderr)
    );
    // a /3 plan is refused by `orbits` (no orbit in a /3 plan)
    std::fs::write(
        &plan,
        r#"{"format": "gamma5-twoloop-plan/3", "groups": []}"#,
    )
    .unwrap();
    let o = Command::new(bin)
        .args(["orbits", "--plan", plan.to_str().unwrap()])
        .output()
        .unwrap();
    assert_eq!(o.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&o.stderr).contains("REFUSED"));
    std::fs::remove_dir_all(&dir).ok();
}

// ------------------------------------------------------------------------------------------ the parser itself

use feynkit_renorm::cli_args::{Args, unread_options};
use std::sync::Mutex;

/// The option record is process-global: the tests that parse run one at a time.
static LOCK: Mutex<()> = Mutex::new(());

fn v(x: &[&str]) -> Vec<String> {
    x.iter().map(|s| (*s).to_owned()).collect()
}

#[test]
fn an_undeclared_option_is_refused_by_name_and_a_declared_one_is_read() {
    let _g = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let e = Args::parse(&v(&["--plan", "p", "--max-vertices", "2"]), &[], &["plan"]).unwrap_err();
    assert!(e.contains("--max-vertices") && e.contains("REFUSED"), "{e}");
    let e = Args::parse(
        &v(&["--coupling-orders", "TAD=0"]),
        &["no-count"],
        &["plan"],
    )
    .unwrap_err();
    assert!(e.contains("--coupling-orders"), "{e}");
    let a = Args::parse(
        &v(&["--plan", "p", "--no-count"]),
        &["no-count"],
        &["plan", "jobs"],
    )
    .unwrap();
    assert_eq!(a.one("plan").unwrap(), "p");
    assert_eq!(a.opt("jobs").unwrap(), None);
    assert!(a.flag("no-count").unwrap());
    assert!(unread_options().is_empty());
}

#[test]
fn planted_a_given_option_never_read_is_reported() {
    let _g = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let a = Args::parse(
        &v(&["--plan", "p", "--jobs", "3", "--no-count"]),
        &["no-count"],
        &["plan", "jobs"],
    )
    .unwrap();
    assert_eq!(a.one("plan").unwrap(), "p");
    // the plant: --jobs and --no-count are given and declared, but this code path never reads them
    assert_eq!(unread_options(), v(&["--jobs", "--no-count"]));
    assert_eq!(a.opt("jobs").unwrap(), Some("3"));
    assert!(a.flag("no-count").unwrap());
    assert!(unread_options().is_empty());
}

#[test]
fn planted_a_read_of_an_undeclared_key_is_an_error() {
    let _g = LOCK.lock().unwrap_or_else(|e| e.into_inner());
    let a = Args::parse(&v(&["--plan", "p"]), &[], &["plan"]).unwrap();
    assert!(
        a.opt("max-vertices")
            .unwrap_err()
            .contains("does not declare")
    );
    assert!(a.flag("no-count").unwrap_err().contains("does not declare"));
    assert!(a.one("plan").is_ok());
    assert!(
        Args::parse(&v(&[]), &["x"], &["x"])
            .unwrap_err()
            .contains("both")
    );
    assert!(
        Args::parse(&v(&["plan"]), &[], &["plan"])
            .unwrap_err()
            .contains("unexpected")
    );
    assert!(
        Args::parse(&v(&["--plan"]), &[], &["plan"])
            .unwrap_err()
            .contains("needs a value")
    );
    let a = Args::parse(&v(&["--plan", "a", "--plan", "b"]), &[], &["plan"]).unwrap();
    assert!(a.one("plan").unwrap_err().contains("more than once"));
    assert_eq!(a.many("plan").unwrap(), v(&["a", "b"]));
}
