//! The two join commands around the library's checks: options, files, exit codes. The checks themselves are tested in
//! `feynkit-renorm/tests/campaign_join.rs`.

use std::path::Path;

use super::*;
use feynkit_renorm::campaign_join::graphs::ClassGraphs;

fn args(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| (*s).to_owned()).collect()
}

/// A run directory with all inputs, whose verdict and frozen identity are the texts given.
fn run_dir(dir: &Path, verdict: &str, frozen: &str) {
    let w = |name: &str, text: &str| std::fs::write(dir.join(name), text).unwrap();
    std::fs::create_dir_all(dir.join("dot_only/W_W")).unwrap();
    w(
        "config.toml",
        "[inputs]\nplan = \"plan.json\"\nrules = \"model.json\"\nrank_table = \"ranks.json\"\nsettings = \"settings.toml\"\n\
         dot_only = \"dot_only/class_bases.jsonl\"\n[backend]\nname = \"groups\"\n",
    );
    for name in ["plan.json", "model.json", "ranks.json", "settings.toml", "dot_only/class_bases.jsonl"] {
        w(name, "{}");
    }
    w("dot_only/W_W/networks.jsonl", "{\"class\":\"W_W\",\"graph\":\"g1\",\"occurrences\":[{\"rule\":\"r\"}]}\n");
    w("verdict.json", verdict);
    w("frozen.json", frozen);
}

#[test]
fn the_options_are_strict() {
    let names = ["--a", "--b"];
    let ok = options(&args(&["--b", "2", "--a", "1", "--c", "3"]), names, &["--c"]).unwrap();
    assert_eq!((ok["--a"].as_str(), ok["--b"].as_str(), ok["--c"].as_str()), ("1", "2", "3"));
    for (bad, about) in [
        (&["--a", "1"][..], "--b is required"),
        (&["--a", "1", "--b"][..], "--b has no value"),
        (&["--a", "1", "--a", "1", "--b", "2"][..], "--a is given twice"),
        (&["--a", "1", "--b", "2", "--d", "3"][..], "unknown option --d"),
    ] {
        assert_eq!(options(&args(bad), names, &["--c"]).unwrap_err().to_string(), about);
    }
}

#[test]
fn a_result_is_written_once_and_a_refusal_writes_nothing() {
    let d = tempfile::tempdir().unwrap();
    let out = d.path().join("join.json");
    assert_eq!(finish(&out, Err("JoinSettingsDiffer: x (refused)".into())).unwrap(), 2);
    assert!(!out.exists());
    assert_eq!(finish(&out, Ok("one\n".into())).unwrap(), 0);
    assert!(finish(&out, Ok("two\n".into())).is_err());
    assert_eq!(std::fs::read_to_string(&out).unwrap(), "one\n");
}

/// Both commands name a run that its verdict does not lead to (exit 2), and write nothing.
#[test]
fn a_run_without_its_verdict_is_refused_by_both_commands() {
    let d = tempfile::tempdir().unwrap();
    let (run, out) = (d.path().join("run"), d.path().join("out"));
    run_dir(&run, "{}", "{}");
    let path = |p: &Path| p.to_str().unwrap().to_owned();
    let (r, v, o) = (path(&run), path(&run.join("verdict.json")), path(&out));
    let m = path(&run.join("model.json"));
    let draw = args(&["--run-a", &r, "--verdict-a", &v, "--model-final", &m, "--jobs", "1", "--out", &o]);
    let join = args(&[
        "--run-a", &r, "--verdict-a", &v, "--run-b", &r, "--verdict-b", &v, "--class-verdict-b", &v, "--sample", &m, "--jobs", "1", "--out", &o,
        "--class-verdict-b-sha256", "0", "--sample-sha256", "0", "--sample-tool-commit", "0", "--sample-program-sha256", "0",
    ]);
    // the caller has to say what was accepted
    for n in 0..4 {
        let mut without = join.clone();
        let name = without.drain(16 + 2 * n..18 + 2 * n).next().unwrap();
        assert_eq!(join_main(&without).unwrap_err().to_string(), format!("{name} is required"));
    }
    assert_eq!(draw_main(&draw).unwrap(), 2);
    assert_eq!(join_main(&join).unwrap(), 2);
    assert!(!out.exists());
    // campaign A is one run or one of packs, and never half of each
    for (option, more) in [("--class-verdict-a", None), ("--class-verdict-a", Some("--run-a"))] {
        let mut half: Vec<String> = draw.iter().skip(4).cloned().collect();
        half.extend([option].into_iter().chain(more).flat_map(|name| [name.to_owned(), m.clone()]));
        assert!(draw_main(&half).unwrap_err().to_string().starts_with("campaign A is given by "));
    }
    let of_packs = ["--class-verdict-a", "--model-a", "--settings-a", "--class-bases-a", "--sealed-graphs-a"].map(|name| [name, m.as_str()]).concat();
    assert_eq!(draw_main(&[&args(&of_packs)[..], &draw[4..]].concat()).unwrap(), 2);
    // the refusal is the binding's
    let c = Campaign::load("campaign A", &run, &run.join("verdict.json")).unwrap();
    assert!(c.bind().unwrap_err().starts_with("JoinInputNotBound: campaign A: "));
    // nothing is written over: said before anything is read
    let there = args(&["--dots", path(d.path()).as_str()]);
    assert_eq!(draw_main(&[&draw[..], &there].concat()).unwrap_err().to_string(), format!("{} exists", d.path().display()));
    // a file that is not there is an error, not a refusal
    std::fs::remove_file(run.join("ranks.json")).unwrap();
    assert!(draw_main(&draw).is_err());
}

/// `--dots`: one file for every drawn graph and the table of their digests; never into a folder that is there.
#[test]
fn the_drawn_graphs_are_written_with_their_digests() {
    let d = tempfile::tempdir().unwrap();
    let dir = d.path().join("dots");
    let class = |class: &str, graphs: &[(&str, &str)]| {
        let partner: BTreeMap<_, _> = graphs.iter().map(|(a, b)| ((*a).to_owned(), (*b).to_owned())).collect();
        let dots = partner.values().map(|id| (id.clone(), format!("digraph {id}"))).collect();
        (class.to_owned(), ClassGraphs { class: class.to_owned(), graphs: graphs.len(), partner, dots })
    };
    let classes = [class("W_W", &[("W_W-1", "W_W-a"), ("W_W-2", "W_W-b")]), class("B_B", &[("B_B-1", "B_B-a")])].into();
    let matched = Matched { classes, rules: BTreeSet::new() };
    let pair = |(c, a, b): (&str, &str, &str)| Pair { class: c.to_owned(), a: a.to_owned(), final_model: b.to_owned() };
    let pairs = [("B_B", "B_B-1", "B_B-a"), ("W_W", "W_W-2", "W_W-b")].map(pair);
    write_dots(&dir, &matched, &pairs).unwrap();
    let text = |name: &str| std::fs::read_to_string(dir.join(name)).unwrap();
    // these texts have no list, so both digests are the same
    let row = |c: &str, id: &str| format!("{c}\t{id}\t{0}\t{0}\n", sha256_hex(format!("digraph {id}").as_bytes()));
    assert_eq!(text("dots.tsv"), [row("B_B", "B_B-a"), row("W_W", "W_W-b")].concat());
    assert_eq!((text("B_B/B_B-a.dot").as_str(), text("W_W/W_W-b.dot").as_str()), ("digraph B_B-a", "digraph W_W-b"));
    assert!(!dir.join("W_W/W_W-a.dot").exists(), "not drawn");
    assert!(write_dots(&dir, &matched, &pairs).is_err());
    // a drawn graph without its text is an error, and then there is no table
    let other = d.path().join("other");
    let foreign = [pair(("B_B", "B_B-1", "B_B-c"))];
    assert_eq!(write_dots(&other, &matched, &foreign).unwrap_err().to_string(), "no DOT of B_B-c");
    assert!(!other.join("dots.tsv").exists());
}

/// The two commands around the computation; what they refuse is tested in `feynkit-renorm/tests/campaign_join.rs`.
#[test]
fn the_document_of_a_computation_is_written_by_the_second_command() {
    let d = tempfile::tempdir().unwrap();
    let path = |name: &str| d.path().join(name).to_str().unwrap().to_owned();
    let w = |name: &str, text: &str| {
        std::fs::create_dir_all(d.path().join(name).parent().unwrap()).unwrap();
        std::fs::write(path(name), text).unwrap();
    };
    w("PAIRS.tsv", "W_W\tW_W-1\tW_W-a\n");
    w("dots/W_W/W_W-a.dot", "digraph W_W-a");
    w("dots/dots.tsv", &GraphFile::of("W_W", "W_W-a", "digraph W_W-a").line());
    std::fs::create_dir(path("out")).unwrap();
    let engine = "a".repeat(40);
    let of = args(&[
        "--pairs", &path("PAIRS.tsv"), "--dots", &path("dots"), "--model-final", &path("PAIRS.tsv"), "--settings", &path("PAIRS.tsv"),
        "--engine", &path("PAIRS.tsv"), "--engine-commit", &engine, "--folder", &path("out"),
    ]);
    // the second without the first is an error; the first writes once
    assert!(sample_main(&of, true).is_err());
    assert_eq!(sample_main(&of, false).unwrap(), 0);
    assert_eq!(sample_main(&of, false).unwrap(), 2);
    // no call, then one
    assert_eq!(sample_main(&of, true).unwrap(), 2);
    assert!(!d.path().join("out/COMPUTATION.json").exists());
    let line = format!("{{\"id\":\"W_W-a\",\"gammaloop_id\":\"{engine}\",\"lorentz_scheme\":\"bmhv_direct\"}}\n");
    let journal = format!(
        "{{\"event\":\"begin\",\"graphs\":1,\"lorentz_scheme\":\"bmhv_direct\",\"resume\":false}}\n{{\"event\":\"finished\",\"ok\":1,\"failed\":0,\"records_sha256\":\"{}\",\"records_bytes\":{}}}\n",
        sha256_hex(line.as_bytes()),
        line.len()
    );
    w("out/work/W_W-a/rc", "0\n");
    for folder in ["work", "final"] {
        w(&format!("out/{folder}/W_W-a/records.jsonl"), &line);
        w(&format!("out/{folder}/W_W-a/records.jsonl.journal"), &journal);
    }
    assert_eq!(sample_main(&of, true).unwrap(), 0);
    let c = computation::Computation::read(&std::fs::read(path("out/COMPUTATION.json")).unwrap()).unwrap();
    assert_eq!((c.tool_commit.as_str(), c.program_sha256, c.graphs.len()), (build_commit(), program_sha256().unwrap(), 1));
    assert_eq!(c.graphs[0].records_sha256, sha256_hex(line.as_bytes()));
    // so that the folder can be taken away
    for name in ["out/dots", "out/dots/W_W-a"] {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(path(name), std::fs::Permissions::from_mode(0o755)).unwrap();
    }
}

/// The verdict itself is tested in `feynkit-renorm/tests/run_class_verdict.rs`.
#[test]
fn a_class_verdict_is_made_of_the_list_that_is_named() {
    let d = tempfile::tempdir().unwrap();
    let (list, out) = (d.path().join("list.json"), d.path().join("out"));
    std::fs::write(&list, "{}").unwrap();
    let [l, o] = [&list, &out].map(|p| p.to_str().unwrap().to_owned());
    for digest in ["0".repeat(64), sha256_hex(b"{}")] {
        let gate = ["--gate-verdict-sha256", &digest, "--gate-receipt-sha256", &digest];
        let of = [&["--list", &l, "--list-sha256", &digest, "--out", &o][..], &gate].concat();
        assert_eq!(class_verdict_main(&args(&of)).unwrap(), 2);
        assert!(!out.exists());
        // the caller has to name the gate
        assert!(class_verdict_main(&args(&of[..6])).is_err());
    }
}

/// The frozen networks on disk are those of the frozen identity; a changed or added file is refused, and the class is
/// read from the same directory.
#[test]
fn the_frozen_networks_are_bound_by_their_manifest() {
    let d = tempfile::tempdir().unwrap();
    run_dir(d.path(), "{}", "{}");
    let c = Campaign::load("campaign A", d.path(), &d.path().join("verdict.json")).unwrap();
    let manifest = crate::multiplet::dot_only_manifest_sha256(&d.path().join("dot_only")).unwrap();
    assert_eq!(c.check_networks_are(&manifest).unwrap(), Ok(()));
    let f = c.class("W_W").unwrap();
    assert_eq!((f.graphs.len(), f.rules.len()), (1, 1));
    assert!(c.class("B_B").unwrap_err().starts_with(JOIN_GRAPH_LIST_NOT_AS));

    std::fs::write(d.path().join("dot_only/W_W/coordinates.jsonl"), "{}\n").unwrap();
    let e = c.check_networks_are(&manifest).unwrap().unwrap_err();
    assert!(e.starts_with(JOIN_INPUT_NOT_BOUND) && e.contains(&manifest), "{e}");
}
