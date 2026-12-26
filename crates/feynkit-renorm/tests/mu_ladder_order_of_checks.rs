//! THREE RULES OF ORDER of `feynkit-mu-ladder`.
//!
//! 1. The options first: `cli_args::Args::reads` refuses every given option this invocation does not read, before
//!    any file is opened or written.
//! 2. Every input before the first output; the report last: `publish` writes the store, then the report, LAST, and the
//!    exit status is the report's `pass`; `write_file` is the one function that writes a file (and `write_new_file`,
//!    the exclusive writer of a step's side file, written first by `publish`, and beside a side file of the store and
//!    the report too; committed by its hard link, its last fallible step, the staging name's removal after it cleanup
//!    only).
//! 3. A reason is a fact of the same report: `order_l::lower_store_note`.
//!
//! The source inventory is here, extended by the rules: it reads the source text of the binary and runs nothing.

use std::collections::BTreeMap;

const BIN_SOURCE: &str = include_str!("../src/bin/feynkit-mu-ladder.rs");
/// The binary's output helpers (`feynkit_renorm::cli_io`): the one writer, the sealed report and the report's
/// text are read from there.
const CLI_IO_SOURCE: &str = include_str!("../src/cli_io.rs");

/// The top-level functions of the binary and of its output helpers (`cli_io`): name -> its lines (from `fn NAME(` or
/// `pub fn NAME(` at column 0 to the `}` at column 0). A name in both is refused (the move left no copy).
fn functions() -> BTreeMap<String, Vec<&'static str>> {
    let mut out = BTreeMap::new();
    let mut current: Option<(String, Vec<&'static str>)> = None;
    for l in BIN_SOURCE.lines().chain(CLI_IO_SOURCE.lines()) {
        if let Some(rest) = l.strip_prefix("fn ").or_else(|| l.strip_prefix("pub fn ")) {
            current = Some((rest.split(['(', '<']).next().unwrap().to_owned(), vec![l]));
            continue;
        }
        if let Some((_, body)) = current.as_mut() {
            body.push(l);
            if l == "}" {
                let (n, b) = current.take().unwrap();
                assert!(out.insert(n.clone(), b).is_none(), "{n}: defined twice (binary and cli_io)");
            }
        }
    }
    out
}

/// A line of code (not a comment).
fn code(l: &str) -> Option<&str> {
    let t = l.trim_start();
    (!t.starts_with("//")).then_some(t)
}

const OUTPUT_CALLS: [&str; 3] = ["publish(", "write_report(", "write_file("];
const FILE_ACCESS: [&str; 8] = [
    "std::fs",
    "Side::load",
    "read(",
    "binding_options",
    "order_step(",
    "partial_step(",
    "Ctx::new",
    "run_step(",
];

/// EVERY path of `feynkit-mu-ladder` that writes a file, read from the binary's source, against the table and the
/// three rules: each subcommand of `main` is in the table; RULE 1: each command decides the options it reads
/// (`a.reads(..)` / `a.reads_all()`) right after parsing them, before any file is opened; RULE 2: its last output is
/// `publish` (a report) or `write_file` (a store or a fixture), nothing that can fail follows its first output but
/// further outputs, and a report command ends with `publish`, which returns the report's `pass`; only `write_file`
/// writes, renames or makes directories; the binary sets no `final` flag itself.
#[test]
fn every_path_of_the_binary_follows_the_three_rules_of_order() {
    // (subcommand, function, its outputs in the order written: (call, outcome))
    let table: [(&str, &str, &[(&str, &str)]); 24] = [
        ("order-step", "order_step_cmd", &[]),
        ("order1-step", "order1_step", &[]),
        (
            "partial-step",
            "partial_step_cmd",
            &[("publish(", "Outcome::Partial")],
        ),
        (
            "compare-stores",
            "compare_stores_cmd",
            &[("publish(", "Outcome::Comparison")],
        ),
        (
            "cycle-route",
            "cycle_route_cmd",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "key-census",
            "key_census",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "key-zero-test",
            "key_zero_test",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "graph-rules",
            "graph_rules",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "transverse",
            "transverse",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "rung-g",
            "rung_g",
            &[
                ("write_report(", "Outcome::Diagnostic"),
                ("publish(", "Outcome::Diagnostic"),
            ],
        ),
        (
            "same-records",
            "same_records",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "map-keys",
            "map_keys",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "record-zeros",
            "record_zeros",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        (
            "transverse-coefficient",
            "transverse_coefficient",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        ("plant-plan", "plant_plan_cmd", &[("write_file(", "")]),
        ("plant-model", "plant_model", &[("write_file(", "")]),
        ("plant-json", "plant_json", &[("write_file(", "")]),
        ("convert-store", "convert_store_cmd", &[("write_file(", "")]),
        // The direct sources' report and store (plant-direct-run deleted under ORDER rule 9)
        (
            "direct-sources",
            "direct_sources_cmd",
            &[("write_file(", ""), ("publish(", "Outcome::Diagnostic")],
        ),
        // The model admission on given files (direct-models deleted under ORDER rule 9)
        (
            "direct-admission",
            "direct_admission_cmd",
            &[("publish(", "Outcome::Diagnostic")],
        ),
        // The two entries; their outputs are written by the direct writers below (as order-step's by run_step),
        // after their rule-1 decision
        ("direct-step", "direct_step_cmd", &[]),
        ("direct-composition", "direct_composition_cmd", &[]),
        // The post-solve stage-4 check; it and direct-step are one call of direct_cmd, checked below
        ("direct-stage4-check", "direct_stage4_check_cmd", &[]),
        // The comparison, one more call of direct_cmd
        ("direct-f1-compare", "direct_f1_compare_cmd", &[]),
    ];
    // the dispatch: the table COMMANDS of main (`("name", Scope::.., function),`)
    let dispatch: Vec<(String, String)> = BIN_SOURCE
        .lines()
        .filter_map(|l| {
            let l = l.trim();
            if !l.contains(", Scope::") {
                return None;
            }
            let cmd = l.strip_prefix("(\"")?.split('"').next()?.to_owned();
            let f = l.rsplit(", ").next()?.trim_end_matches([')', ',']).to_owned();
            Some((cmd, f))
        })
        .collect();
    let mut want: Vec<(String, String)> = table
        .iter()
        .map(|(c, f, _)| ((*c).to_owned(), (*f).to_owned()))
        .collect();
    let mut got = dispatch;
    want.sort();
    got.sort();
    assert_eq!(got, want, "the subcommands of main are the table's");
    let fns = functions();
    // the full step's writer, reached by order-step and order1-step (after their rule-1 decision)
    let mut table: Vec<(&str, &[(&str, &str)])> = table.iter().map(|(_, f, o)| (*f, *o)).collect();
    // The side file of --breaking-out is written by publish (first, exclusively, after the seal), the report last
    table.push(("run_step", &[("publish(", "outcome")]));
    // the direct entries' writers: certificates.jsonl, then publish; a refusal's report
    table.push(("publish_direct", &[("write_file(", ""), ("publish(", "outcome")]));
    table.push(("refused_direct", &[("write_report(", "outcome")]));
    // The one body of direct-step, direct-stage4-check and direct-f1-compare
    table.push(("direct_cmd", &[]));
    for (f, outputs) in table {
        let body = fns.get(f).unwrap_or_else(|| panic!("no fn {f}"));
        let lines: Vec<&str> = body.iter().filter_map(|l| code(l)).collect();
        // RULE 1: the decision right after the parse, nothing opened before it
        if let Some(p) = lines.iter().position(|l| l.contains("Args::parse(")) {
            let r = lines
                .iter()
                .position(|l| l.contains("a.reads(") || l.contains("a.reads_all()"))
                .unwrap_or_else(|| panic!("{f}: no rule-1 decision"));
            assert!(r > p, "{f}");
            for l in &lines[p..r] {
                assert!(
                    !FILE_ACCESS.iter().any(|x| l.contains(x)),
                    "{f}: `{l}` before the rule-1 decision"
                );
            }
        } else {
            // Direct-step, direct-stage4-check and direct-f1-compare are ONE call of direct_cmd (its body a row above)
            let wrapper = lines.len() == 3 && lines[1].starts_with("direct_cmd(args, ") && lines[2] == "}";
            assert!(
                ["run_step", "publish_direct", "refused_direct"].contains(&f) || wrapper,
                "{f}: every command parses its options"
            );
        }
        // RULE 2: the outputs in their order; after the first, only outputs and infallible lines
        let outs: Vec<(usize, &str)> = lines
            .iter()
            .enumerate()
            .filter(|(_, l)| OUTPUT_CALLS.iter().any(|c| l.contains(c)) && !l.starts_with("fn "))
            .map(|(i, l)| (i, *l))
            .collect();
        let named: Vec<(&str, String)> = outs
            .iter()
            .map(|(_, l)| {
                let call = OUTPUT_CALLS.iter().find(|c| l.contains(**c)).unwrap();
                let outcome = if *call == "write_file(" {
                    String::new()
                } else {
                    l.rsplit(", ")
                        .next()
                        .unwrap()
                        .trim_end_matches([';', '?', ')'])
                        .to_owned()
                };
                (*call, outcome)
            })
            .collect();
        let want: Vec<(&str, String)> =
            outputs.iter().map(|(c, o)| (*c, (*o).to_owned())).collect();
        assert_eq!(named, want, "{f}: its outputs");
        if let Some((first, _)) = outs.first() {
            for l in &lines[*first..] {
                if OUTPUT_CALLS.iter().any(|c| l.contains(c)) {
                    continue;
                }
                assert!(
                    !l.contains('?')
                        && !l.contains("return Err")
                        && !FILE_ACCESS.iter().any(|x| l.contains(x)),
                    "{f}: `{l}` after its first output"
                );
            }
            // a report command ends with publish (its value, the report's pass, is the command's)
            let last = outs.last().unwrap().1;
            if last.contains("publish(") {
                let after: Vec<&&str> = lines[outs.last().unwrap().0 + 1..].iter().collect();
                assert!(
                    after.iter().all(|l| **l == "}"),
                    "{f}: after publish: {after:?}"
                );
                assert!(!last.ends_with(';'), "{f}: publish is the command's value");
            }
        }
    }
    // the one writer and the one place of rule 2
    let wf = fns["write_file"].join("\n");
    let unread = wf.find("unread_options()").unwrap();
    assert!(
        unread < wf.find("std::fs::write").unwrap(),
        "rule 1's assertion before any output"
    );
    for (n, b) in &fns {
        let b = b.join("\n");
        if n != "write_file" {
            for x in [
                "std::fs::write",
                "std::fs::rename",
                "create_dir_all",
                "File::create",
            ] {
                // The exclusive writer makes the directory of a step output written beside a side file (`bound`
                // None), as write_file makes it
                if !(n == "write_new_file" && x == "create_dir_all") {
                    assert!(!b.contains(x), "{n} uses {x}");
                }
            }
        }
    }
    // The EXCLUSIVE writer of a side file is the one other function that makes a file (a new staging file, a hard
    // link that never replaces), and it and its withdrawal the only ones that remove one; rule 1's assertion before
    // its first output too
    for (n, b) in &fns {
        let code_lines: Vec<&str> = b.iter().filter_map(|l| code(l)).collect();
        for x in ["OpenOptions", "create_new", "hard_link", "remove_file", "remove_dir"] {
            if code_lines.iter().any(|l| l.contains(x)) {
                assert!(["write_new_file", "withdraw_new_file"].contains(&n.as_str()), "{n} uses {x}");
            }
        }
    }
    let wn = fns["write_new_file"].join("\n");
    assert!(
        wn.find("unread_options()").unwrap() < wn.find("OpenOptions").unwrap(),
        "write_new_file: rule 1's assertion before any output"
    );
    let publish = fns["publish"].join("\n");
    let sealed = publish.find("sealed_report_text(").unwrap();
    let written = publish.find("cli_io::write_outputs(side, store, (report_path, &text))?").unwrap();
    assert!(sealed < written, "publish: sealed first, then its outputs");
    // the outputs in their order (cli_io::write_outputs): the side file, exclusively, the store, then the report LAST
    let wo = fns["write_outputs"].join("\n");
    let side = wo.find("Some((p, t, d)) => Some((p, write_new_file(p, t, Some(d))?)),").unwrap();
    // Beside a side file the store and the report are written exclusively as well
    let write = wo
        .find("let write = |p: &Path, t: &str| if own.is_some() { write_new_file(p, t, None).map(drop) } else { write_file(p, t) };")
        .unwrap();
    let store = wo.find("Some((p, t)) => write(p, t),").unwrap();
    let report = wo.find(".and_then(|()| write(report.0, report.1));").unwrap();
    assert!(
        side < write && write < store && store < report,
        "write_outputs: the side file, the store, then the report last"
    );
    // INSIDE the shared publisher nothing that can fail follows the report's write (only the exit from the
    // report's own pass), and inside the one writer nothing follows the rename
    let tail = |f: &str, after: &str| -> Vec<&'static str> {
        let lines: Vec<&'static str> = fns[f].iter().filter_map(|l| code(l)).collect();
        let i = lines.iter().position(|l| l.contains(after)).unwrap_or_else(|| panic!("{f}: no `{after}`"));
        lines[i + 1..].to_vec()
    };
    for l in tail("publish", "cli_io::write_outputs(") {
        assert!(
            !l.contains('?') && !OUTPUT_CALLS.iter().any(|c| l.contains(c)) && !FILE_ACCESS.iter().any(|x| l.contains(x)),
            "publish: `{l}` after the report's write"
        );
    }
    assert_eq!(
        tail("publish", "cli_io::write_outputs("),
        ["if pass {", "Ok(())", "} else {", "Err(format!(\"the report says pass false (see {})\", report_path.display()))", "}", "}"],
        "publish: after the report's write only the exit from its pass"
    );
    // After the report's write, write_outputs only removes the side file when a write failed
    assert_eq!(
        tail("write_outputs", ".and_then(|()| write(report.0, report.1));"),
        [
            "match (written, own) {",
            "(Err(e), Some((p, own))) => Err(match withdraw_new_file(p, own) {",
            "Ok(()) => format!(\"{e}; the side file {} of this invocation is removed\", p.display()),",
            "Err(w) => format!(\"{e}; {w}\"),",
            "} + staging_withdrawn(p, own).as_str()),",
            "(written, _) => written,",
            "}",
            "}"
        ],
        "write_outputs: after the report's write only the withdrawal of the side file on a failed write"
    );
    // An exclusive write is COMMITTED by its hard link, its last fallible step; after the link only the cleanup of the
    // staging name, which never fails the write (so a linked report is never followed by an Err of write_outputs, and
    // the exit is the report's pass)
    assert_eq!(
        tail("write_new_file", "if let Err(e) = published {"),
        [
            "return Err(match withdraw_new_file(&tmp, own) {",
            "Ok(()) => e,",
            "Err(c) => format!(\"{e}; its staging file: {c}\"),",
            "});",
            "}",
            "let left = !staging_removed(&tmp, own);",
            "Ok(NewFile { staging_left: left, ..own })",
            "}"
        ],
        "write_new_file: after the hard link only the staging name's cleanup, never an Err"
    );
    let commit = |l: &&str| l.contains("std::fs::hard_link(&tmp, path)");
    let wn_code: Vec<&str> = fns["write_new_file"].iter().filter_map(|l| code(l)).collect();
    assert_eq!(wn_code.iter().filter(|l| commit(*l)).count(), 1, "write_new_file: one hard link, the commit");
    assert!(
        wn_code.iter().position(commit) < wn_code.iter().position(|l| *l == "if let Err(e) = published {"),
        "write_new_file: the published result is the hard link's"
    );
    // the cleanup, and the fault planted by the commit boundary's unit test ONLY under cfg(test): named once outside
    // the unit-test module of cli_io (here, right after its `#[cfg(test)]`), never by the binary
    assert_eq!(
        fns["staging_removed"].iter().filter_map(|l| code(l)).collect::<Vec<_>>(),
        [
            "fn staging_removed(tmp: &Path, own: NewFile) -> bool {",
            "#[cfg(test)]",
            "if tests::CLEANUP_FAILS.with(std::cell::Cell::get) {",
            "return false;",
            "}",
            "withdraw_new_file(tmp, own).is_ok()",
            "}"
        ],
        "staging_removed: the staging name's removal; the plant only in the unit-test build"
    );
    let unit_tests = CLI_IO_SOURCE.find("\n#[cfg(test)]\nmod tests {\n").expect("cli_io: its unit-test module");
    assert_eq!(
        CLI_IO_SOURCE[..unit_tests].matches("CLEANUP_FAILS").count(),
        1,
        "the plant outside cli_io's unit-test module: in staging_removed only"
    );
    assert!(
        CLI_IO_SOURCE[unit_tests..].ends_with("\n}\n") && !CLI_IO_SOURCE[unit_tests + 1..].contains("\n}\n\n"),
        "cli_io: its unit-test module is its last item"
    );
    assert!(
        !BIN_SOURCE.contains("CLEANUP_FAILS") && !BIN_SOURCE.contains("staging_removed"),
        "the binary never names the cleanup or its plant"
    );
    assert_eq!(tail("write_file", "std::fs::rename(&tmp, path)"), ["}"], "write_file: the rename is last");
    // the binary and its output helpers together (defined in cli_io, called by the binary)
    let both = |x: &str| BIN_SOURCE.matches(x).count() + CLI_IO_SOURCE.matches(x).count();
    let sealed_calls = both("sealed_report_text(");
    assert_eq!(
        sealed_calls, 3,
        "sealed_report_text: defined, called by publish and write_report"
    );
    assert_eq!(
        both("report_text(") - sealed_calls,
        2,
        "report_text: defined, called by sealed_report_text only"
    );
    assert!(
        !BIN_SOURCE.contains("\"final\"") && !CLI_IO_SOURCE.contains("\"final\""),
        "the binary sets no final flag itself"
    );
}
