//! Errors planted in made-up inputs, programs and lists: each must give its verdict.
//!
//! The program is a shell script that adds signed weights: one line `NAME SIGN WEIGHT` for
//! each term, and a second file with the lines of lower order.
#![cfg(unix)]

use std::{
    fs,
    os::unix::fs::{PermissionsExt, symlink},
    path::{Path, PathBuf},
    process::{Command, Output},
    thread,
    time::{Duration, Instant},
};

use crosscheck::{
    LIMIT, Refusal, Verdict, compare, digest,
    list::{ButFor, List},
    run::{Options, Report, run},
};
use tempfile::TempDir;

const COMMIT: &str = "0123456789abcdef0123456789abcdef01234567";
const TERMS: &str = "a + 3\nb - 5\nc + 7\nd + 11\n";
const LOWER: &str = "a + 2\nc - 1\n";
/// 3 - 5 + 7 + 11 = 16 and 2 - 1 = 1.
const ACCEPTED: &str = "{\"made_by\": {\"commit\": \"an older one\"}, \"terms\": 4, \
    \"sum\": {\"order_1\": 16, \"order_0\": 1}, \"seconds\": 7}\n";

/// The made-up program. A term `?` is refused by name.
const SUM: &str = r#"#!/bin/sh
# built from 0123456789abcdef0123456789abcdef01234567
if grep -q '?' "$1"; then echo "UnknownTerm: $(grep -m 1 '?' "$1")" >&2; exit 4; fi
total() { t=0; while read -r name sign weight; do t=$((t $sign weight)); done < "$1"; echo $t; }
printf '{"made_by": {"commit": "%s"}, "terms": %s, "sum": {"order_1": %s, "order_0": %s}, "seconds": 9}\n' \
  0123456789abcdef0123456789abcdef01234567 "$(grep -c . "$1")" "$(total "$1")" "$(total "$2")" > "$3"
echo done
"#;

struct Case {
    folder: TempDir,
    options: Options,
}

impl Case {
    fn new() -> Self {
        let folder = tempfile::tempdir().unwrap();
        let options = Options {
            programs: folder.path().join("programs"),
            commit: COMMIT.to_owned(),
            inputs: vec![folder.path().join("inputs")],
            out: folder.path().join("out"),
            ..Options::default()
        };
        fs::create_dir(&options.programs).unwrap();
        fs::create_dir(&options.inputs[0]).unwrap();
        let case = Self { folder, options };
        case.program(SUM);
        for (name, text) in [("terms", TERMS), ("lower", LOWER), ("accepted", ACCEPTED)] {
            case.input(name, text);
        }
        case
    }

    fn program(&self, text: &str) {
        self.program_named("sum", text);
    }

    fn program_named(&self, name: &str, text: &str) {
        let path = self.options.programs.join(name);
        fs::write(&path, text).unwrap();
        fs::set_permissions(path, fs::Permissions::from_mode(0o755)).unwrap();
    }

    fn input(&self, name: &str, text: &str) {
        fs::write(self.options.inputs[0].join(name), text).unwrap();
    }

    fn run(&self, list: &str) -> Result<Report, Refusal> {
        run(&List::parse(list).unwrap(), &self.options, |_| {})
    }

    /// The program itself, with `list` and more arguments.
    fn start(&self, list: &str, more: &[&str]) -> Output {
        self.command(list, more).output().unwrap()
    }

    fn command(&self, list: &str, more: &[&str]) -> Command {
        let path = self.folder.path().join("list.toml");
        fs::write(&path, list).unwrap();
        let mut command = Command::new(env!("CARGO_BIN_EXE_crosscheck"));
        command.arg("run").arg(&path).args(["--commit", COMMIT]);
        for (option, folder) in [
            ("--programs", &self.options.programs),
            ("--inputs", &self.options.inputs[0]),
            ("--out", &self.options.out),
        ] {
            command.arg(option).arg(folder);
        }
        command.args(more);
        command
    }

    /// The folder of the last start of an entry that did not end well.
    fn folder_of(&self, entry: &str) -> PathBuf {
        let folders = fs::read_dir(self.options.out.join("runs").join(entry)).unwrap();
        let folders = folders
            .map(|folder| folder.unwrap().path())
            .collect::<Vec<_>>();
        assert_eq!(folders.len(), 1, "{folders:?}");
        folders[0].clone()
    }

    /// The verdict of a list with one entry, and the return code.
    fn verdict(&self, list: &str) -> (Verdict, u8) {
        let report = self.run(list).unwrap();
        assert_eq!(report.results.len(), 1);
        (report.results[0].outcome.clone(), report.code())
    }
}

/// An input, wherever the file with this text is.
fn input(name: &str, text: &str) -> String {
    format!(
        "[[entry.input]]\nname = {name:?}\nsha256 = \"{}\"\nbytes = {}\n\
         made = {{ program = \"by hand\", commit = \"none\", call = \"none\", date = \"2026-01-31\" }}\n",
        digest::sha256_of(text.as_bytes()),
        text.len()
    )
}

/// The entry `name` with the three inputs and one call. `end` says what is expected: outputs,
/// or the refusal of the call.
fn entry(name: &str, inputs: [&str; 3], end: &str) -> String {
    let (expected, refused) = if end == REFUSED { ("", end) } else { (end, "") };
    format!(
        "[[entry]]\nname = {name:?}\nfinds = \"a wrong sum\"\n\
         cost = {{ core_hours = 0.5, memory_gib = 1.0, licence = false }}\n{expected}{}{}{}\
         [[entry.call]]\nprogram = \"sum\"\n\
         arguments = [\"terms.txt\", \"lower.txt\", \"sum.json\"]\n{refused}",
        input("terms.txt", inputs[0]),
        input("lower.txt", inputs[1]),
        input("accepted.json", inputs[2]),
    )
}

const LIKE: &str = "expected = [{ file = \"sum.json\", like = \"accepted.json\", but_for = [\
    { field = \"/made_by/commit\", why = \"the commit of the program\" }, \
    { field = \"/seconds\", why = \"the time that it took\" }] }]\n";
const REFUSED: &str =
    "code = 4\nrefused = { name = \"UnknownTerm\", line = \"UnknownTerm: ? + 11\" }\n";

fn list(entries: &[String]) -> String {
    format!("format = 1\n{}", entries.concat())
}

fn plain() -> String {
    list(&[entry("sum", [TERMS, LOWER, ACCEPTED], LIKE)])
}

fn field(field: &str, new: bool, value: Option<&str>) -> ButFor {
    ButFor {
        field: field.to_owned().try_into().unwrap(),
        why: "made by the run".to_owned(),
        new,
        value: value.map(str::to_owned),
    }
}

/// The comparison of two texts.
fn compared(reference: &str, found: &str, by: &[ButFor], lines: bool) -> compare::Compared {
    let folder = tempfile::tempdir().unwrap();
    let paths = ["reference", "found"].map(|name| folder.path().join(name));
    fs::write(&paths[0], reference).unwrap();
    fs::write(&paths[1], found).unwrap();
    compare::paths(&paths[0], &paths[1], "found", by, lines).unwrap()
}

#[track_caller]
fn differs(compared: compare::Compared, place: &str) {
    let found = compared.different.unwrap();
    assert!(found.contains(place), "{found:?}, not {place:?}");
}

#[track_caller]
fn different(verdict: (Verdict, u8), place: &str) {
    match verdict {
        (Verdict::Different(found), 1) => {
            assert!(found.contains(place), "{found:?}, not {place:?}")
        }
        other => panic!("{other:?}"),
    }
}

#[track_caller]
fn not_run(verdict: (Verdict, u8), reason: &str) {
    match verdict {
        (Verdict::NotRun(found), 3) => assert!(found.contains(reason), "{found:?}, not {reason:?}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_unchanged_output_is_equal_and_what_is_left_out_is_shown_with_its_reason() {
    let case = Case::new();
    let report = case.run(&plain()).unwrap();
    assert_eq!((report.code(), report.counts()), (0, [1, 0, 0, 0, 0]));
    let [commit, seconds] = report.results[0].left_out.as_slice() else {
        panic!("{:?}", report.results[0].left_out);
    };
    assert_eq!(
        (commit.field.as_str(), commit.places),
        ("/made_by/commit", 1)
    );
    assert_eq!(commit.why, "the commit of the program");
    assert_eq!(
        (seconds.file.as_str(), seconds.field.as_str()),
        ("sum.json", "/seconds")
    );
    let pair = &seconds.values[0];
    assert_eq!(
        (pair.reference.as_str(), pair.found.as_str(), pair.places),
        ("7", "9", 1)
    );
    assert_eq!(report.last_lines().last().unwrap(), LIMIT);
}

/// The output of the program itself: both values of every field that is left out, then what
/// was not run, then what a crosscheck does not show.
#[test]
fn the_output_shows_what_was_left_out_and_ends_with_what_was_not_run() {
    let case = Case::new();
    let list = list(&[
        entry("first", [TERMS, LOWER, ACCEPTED], LIKE),
        entry("second", ["e + 1\n", LOWER, ACCEPTED], LIKE),
        entry("third", [TERMS, LOWER, ACCEPTED], LIKE),
    ]);
    let output = case.start(&list, &["--entry", "first", "--entry", "second"]);
    assert_eq!(output.status.code(), Some(3), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    for line in [
        "    left out in sum.json: /seconds, 1 place, because: the time that it took",
        "        7 in the reference, 9 now, 1 place, first /seconds",
    ] {
        assert!(
            text.lines().any(|found| found == line),
            "{line:?} is not in {text}"
        );
    }
    let last = text.lines().rev().take(4).collect::<Vec<_>>();
    assert_eq!(last[0], LIMIT);
    assert_eq!(
        last[1],
        "Not run: third, because the call did not ask for it"
    );
    let missing = "Not run: second, because the input \"terms.txt\" is missing";
    assert!(last[2].starts_with(missing), "{}", last[2]);
    let counts = "2 of 3 entries asked for: \
        1 equal, 0 different, 0 refused as expected, 0 refused, 1 not run";
    assert_eq!(last[3], counts);

    // A call that is refused as a whole says the same.
    let output = case.start(&list, &["--entry", "fourth"]);
    assert_eq!(output.status.code(), Some(2), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    let last = text.lines().rev().take(2).collect::<Vec<_>>();
    assert_eq!(
        last,
        [
            LIMIT,
            "The call ended here. Not run: every entry without a line above."
        ]
    );
}

#[test]
fn an_input_with_one_changed_byte_is_not_run() {
    let case = Case::new();
    case.input("terms", &TERMS.replace('5', "6"));
    not_run(case.verdict(&plain()), "\"terms.txt\" is missing");
}

#[test]
fn a_missing_input_is_not_run() {
    let case = Case::new();
    fs::remove_file(case.options.inputs[0].join("lower")).unwrap();
    not_run(case.verdict(&plain()), "\"lower.txt\" is missing");
    for name in ["terms", "accepted"] {
        fs::remove_file(case.options.inputs[0].join(name)).unwrap();
    }
    not_run(case.verdict(&plain()), "\"terms.txt\" is missing");
}

#[test]
fn one_changed_coefficient_of_the_reference_is_different() {
    let case = Case::new();
    let changed = ACCEPTED.replace("\"order_1\": 16", "\"order_1\": 17");
    case.input("accepted", &changed);
    let list = list(&[entry("sum", [TERMS, LOWER, &changed], LIKE)]);
    different(case.verdict(&list), "sum.json: /sum/order_1: 16, not 17");
}

#[test]
fn a_term_left_out_or_counted_twice_is_different() {
    let total = "done < \"$1\"; echo";
    for (change, sum) in [
        ("grep -v '^b' \"$1\"", 21),
        ("cat \"$1\"; grep '^b' \"$1\"", 11),
    ] {
        let case = Case::new();
        let changed = SUM.replace(total, &format!("done <<E\n$({change})\nE\necho"));
        assert_ne!(changed, SUM);
        case.program(&changed);
        different(
            case.verdict(&plain()),
            &format!("/sum/order_1: {sum}, not 16"),
        );
    }
}

#[test]
fn a_changed_sign_one_order_below_is_different() {
    let case = Case::new();
    let changed = SUM.replace(
        "$(total \"$2\")",
        "$(sed 's/^c -/c +/' \"$2\" > l; total l)",
    );
    assert_ne!(changed, SUM);
    case.program(&changed);
    different(case.verdict(&plain()), "/sum/order_0: 3, not 1");
}

#[test]
fn a_long_value_is_shown_where_it_differs() {
    let [reference, found] = ["+", "-"].map(|sign| {
        let value = format!("{}{sign}y", "x*".repeat(100));
        format!("{{\"by\": 1, \"value\": \"{value}\"}}")
    });
    let compared = compared(&reference, &found, &[field("/by", false, None)], false);
    let start = "x*".repeat(10);
    assert_eq!(
        compared.different.unwrap(),
        format!("/value: ...{start}-y\" (from character 182), not ...{start}+y\"")
    );
}

/// The output shows where two makers differ that agree in their first 200 characters, and the
/// result has both in full. In two places such values are two pairs.
#[test]
fn a_long_value_that_is_left_out_is_kept_in_full() {
    let start = "x".repeat(200);
    let lines = |ends: [&str; 2]| ends.map(|end| format!("{{\"by\": \"{start}{end}\"}}\n"));
    let [reference, found] = [lines(["a", "a"]), lines(["b", "c"])].map(|lines| lines.concat());
    let two = compared(&reference, &found, &[field("/by", false, None)], true);
    assert_eq!((two.different, two.left_out[0].places), (None, 2));
    let pairs = &two.left_out[0].values;
    let firsts = pairs.iter().map(|pair| (pair.first.as_str(), pair.places));
    assert!(firsts.eq([("line 1: /by", 1), ("line 2: /by", 1)]));

    let made_by =
        |commit: &str| format!("\"made_by\": {{\"on\": \"{start}\", \"commit\": \"{commit}\"}}");
    let accepted = ACCEPTED.replace(
        "\"made_by\": {\"commit\": \"an older one\"}",
        &made_by("an older one"),
    );
    let case = Case::new();
    case.input("accepted", &accepted);
    case.program(&SUM.replace("{\"commit\"", &format!("{{\"on\": \"{start}\", \"commit\"")));
    let like = LIKE.replace("/made_by/commit", "/made_by");
    let list = list(&[entry("sum", [TERMS, LOWER, &accepted], &like)]);
    let output = case.start(&list, &[]);
    assert_eq!(output.status.code(), Some(0), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    let line = text.lines().find(|line| line.contains("first /made_by"));
    let (reference, found) = line.unwrap().split_once(" in the reference, ").unwrap();
    assert!(reference.contains("an older one"), "{text}");
    assert!(found.contains(COMMIT), "{text}");
    let result = fs::read_to_string(case.options.out.join("results/sum.json")).unwrap();
    let result: serde_json::Value = serde_json::from_str(&result).unwrap();
    let pair = &result["left_out"][0]["values"][0];
    for (side, commit) in [("reference", "an older one"), ("found", COMMIT)] {
        let value = made_by(commit).replacen("\"made_by\": ", "", 1);
        assert_eq!(pair[side], value.as_str());
    }
}

/// A field that is left out can still have a value that it must have now.
#[test]
fn a_value_that_the_list_states_must_come() {
    let stated = |value: &str| {
        let value = format!("the time that it took\", value = {value:?}");
        plain().replace("the time that it took\"", &value)
    };
    assert_eq!(Case::new().verdict(&stated("9")), (Verdict::Equal, 0));
    for value in ["7", "9.0", "\"9\""] {
        different(
            Case::new().verdict(&stated(value)),
            &format!("sum.json: /seconds: 9, and the list says {value}"),
        );
    }
    // A value inside another field that is left out would not be looked at.
    different(
        Case::new().verdict(&stated("9").replace("\"/made_by/commit\"", "\"/*\"")),
        "/seconds has a value in the list, and is left out with another field",
    );

    // Nor would one inside a new member.
    let fields = [field("/a", true, None), field("/*/x", false, Some("3"))];
    let (reference, found) = (
        "{\"b\": {\"x\": 3}}",
        "{\"a\": {\"x\": 4}, \"b\": {\"x\": 3}}",
    );
    differs(
        compared(reference, found, &fields, false),
        "/a/x has a value in the list, and is left out with another field",
    );

    // A new member with a value of several lines.
    let found = "{\"a\": 1, \"n\": {\n  \"b\": 2,\n  \"c\": 3\n}}";
    let compared = |value: &str| {
        let by = [field("/n", true, Some(value))];
        compared("{\"a\": 1}", found, &by, false)
    };
    let good = compared("{ \"b\": 2, \"c\": 3 }");
    assert_eq!(good.different, None);
    let shown = "{ \"b\": 2, \"c\": 3 }".to_owned();
    assert_eq!(
        good.left_out[0].values[0].shown(),
        ("nothing".to_owned(), shown)
    );
    let place = compared("{ \"b\": 2, \"c\": 4 }").different.unwrap();
    assert!(place.contains("and the list says"), "{place}");
}

/// The inputs lie where the calls run: a program that writes its own sum over the accepted one,
/// removes it, or changes an input that it has read.
#[test]
fn a_call_that_changes_an_input_is_different() {
    let wrong = SUM.replace("\"order_1\": %s", "\"order_1\": 1%s");
    for (program, end, input) in [
        (wrong.as_str(), "cp \"$3\" accepted.json", "accepted.json"),
        (&wrong, "rm accepted.json", "accepted.json"),
        (SUM, "echo 'e + 0' >> \"$1\"", "terms.txt"),
    ] {
        let case = Case::new();
        case.program(&program.replace("echo done", end));
        different(
            case.verdict(&plain()),
            &format!("a call changed the input {input:?}"),
        );
    }

    // The accepted sum is not the reference of an output here: the second call compares.
    let case = Case::new();
    case.program(&wrong.replace("echo done", "cp \"$3\" accepted.json"));
    let check = format!("#!/bin/sh\n# {COMMIT}\ncmp \"$1\" \"$2\" && echo same\n");
    case.program_named("check", &check);
    let same = digest::sha256_of(b"same\n");
    let expected = format!("expected = [{{ file = \"stdout.2\", sha256 = \"{same}\" }}]\n");
    let entry = entry("sum", [TERMS, LOWER, ACCEPTED], &expected);
    let list = list(&[format!(
        "{entry}[[entry.call]]\nprogram = \"check\"\narguments = [\"accepted.json\", \"sum.json\"]\n"
    )]);
    different(
        case.verdict(&list),
        "a call changed the input \"accepted.json\"",
    );
    let text = fs::read_to_string(case.folder_of("sum").join("stdout.2")).unwrap();
    assert_eq!(text, "same\n");
}

#[test]
fn an_output_that_is_a_link_to_its_reference_is_different() {
    for link in ["ln -s accepted.json", "ln accepted.json"] {
        let case = Case::new();
        case.program(&SUM.replace("echo done", &format!("rm \"$3\"; {link} \"$3\"")));
        different(
            case.verdict(&plain()),
            "sum.json: it is a link to the reference",
        );
    }
}

/// The digest of an input as the expected one would take a link to that input for an output.
#[test]
fn an_output_with_the_digest_of_an_input_needs_like() {
    let digest = digest::sha256_of(ACCEPTED.as_bytes());
    let by_digest = format!("expected = [{{ file = \"sum.json\", sha256 = \"{digest}\" }}]\n");
    let list = list(&[entry("sum", [TERMS, LOWER, ACCEPTED], &by_digest)]);
    let error = List::parse(&list).unwrap_err().to_string();
    assert!(
        error.contains("`sha256` is that of the input \"accepted.json\": use `like`"),
        "{error}"
    );
}

/// So would the digest of a file or a folder in an input, which the list does not know.
#[test]
fn an_output_with_the_digest_of_a_part_of_an_input_is_not_run() {
    for part in ["below/sum.json", "below"] {
        let case = Case::new();
        let store = case.options.inputs[0].join("store");
        fs::create_dir_all(store.join("below")).unwrap();
        fs::write(store.join("below/sum.json"), "1\n").unwrap();
        let (sha256, bytes, files) = digest::folder(&store).unwrap();
        let store_input = input("store", "")
            .replace(&digest::sha256_of(b""), &sha256)
            .replace("bytes = 0", &format!("bytes = {bytes}\nfiles = {files}"));
        let digest = match part {
            "below" => digest::folder(&store.join(part)).unwrap().0,
            _ => digest::sha256_of(b"1\n"),
        };
        let by_digest = format!("expected = [{{ file = \"sum.json\", sha256 = \"{digest}\" }}]\n");
        let entry = entry("sum", [TERMS, LOWER, ACCEPTED], &by_digest);
        let reason = format!("`sha256` is that of {part} in the input \"store\": make it an input");
        not_run(case.verdict(&list(&[entry + &store_input])), &reason);
    }
}

#[test]
fn a_program_that_ends_well_and_writes_nothing_is_different() {
    let case = Case::new();
    case.program(&format!("#!/bin/sh\n# {COMMIT}\n"));
    different(case.verdict(&plain()), "sum.json: it was not written");
}

#[test]
fn the_right_output_with_a_wrong_return_code_is_refused() {
    let case = Case::new();
    case.program(&SUM.replace("echo done", "echo done; exit 3"));
    let message = "call 1 ended with return code 3: done".to_owned();
    assert_eq!(case.verdict(&plain()), (Verdict::Refused(message), 1));
    let case = Case::new();
    case.program(&SUM.replace("echo done", "echo done; kill -9 $$"));
    let message = "call 1 ended with signal 9: done".to_owned();
    assert_eq!(case.verdict(&plain()), (Verdict::Refused(message), 1));
}

/// The program writes the right output and starts another one that does not end. Both hold a
/// pipe open, which is at its end only when both are gone.
#[test]
fn a_call_that_does_not_end_is_stopped_with_all_that_it_started() {
    let mut case = Case::new();
    case.options.call_seconds = Some(5);
    let pipe = case.folder.path().join("pipe");
    assert!(
        Command::new("mkfifo")
            .arg(&pipe)
            .status()
            .unwrap()
            .success()
    );
    // The pipe is opened first, or the reader would wait for ever if the limit came before it.
    let first = format!("exec 3> '{}'\nif grep", pipe.display());
    let text = SUM.replacen("if grep", &first, 1);
    case.program(&text.replace("echo done", "sleep 60 & wait"));
    let start = Instant::now();
    let reader = thread::spawn(move || fs::read(pipe).unwrap());
    let report = case.run(&plain()).unwrap();
    let result = &report.results[0];
    let message = "call 1 was stopped after 5 s".to_owned();
    assert_eq!(
        (&result.outcome, report.code()),
        (&Verdict::Refused(message), 1)
    );
    assert_eq!(result.core_hours, None);
    assert!(reader.join().unwrap().is_empty());
    assert!(start.elapsed() < Duration::from_secs(30));

    let mut case = Case::new();
    case.options.call_seconds = Some(60);
    assert_eq!(case.verdict(&plain()), (Verdict::Equal, 0));
}

/// What the calls leave beside the outputs of the list is named, in the output and in the
/// result; a text that a call printed counts unless it is empty.
#[test]
fn files_that_the_list_does_not_name_are_named() {
    let case = Case::new();
    let more = "echo done; mkdir more; echo 1 > more/a; ln -s nothing more/link; echo 2 > b";
    case.program(&SUM.replace("echo done", more));
    let output = case.start(&plain(), &[]);
    assert_eq!(output.status.code(), Some(0), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    let line = "    left by the calls and not in the list, so not compared: \
        4 files, first b, more/a, more/link, stdout.1";
    assert!(text.lines().any(|found| found == line), "{text}");

    let case = Case::new();
    case.program(&SUM.replace("echo done", ""));
    assert!(case.run(&plain()).unwrap().results[0].not_named.is_empty());
}

/// A name that is no text ends neither the comparison nor the run.
#[cfg(target_os = "linux")]
#[test]
fn a_file_whose_name_is_no_text_is_named() {
    let case = Case::new();
    case.program(&SUM.replace("echo done", r#"echo 1 > "$(printf 'a\377')""#));
    let report = case.run(&plain()).unwrap();
    assert_eq!(report.results[0].outcome, Verdict::Equal);
    assert_eq!(report.results[0].not_named, ["a\u{fffd}"]);
}

/// An output that cannot be read does not hide a difference in the one before it.
#[test]
fn an_output_that_cannot_be_read_is_different() {
    let digest = digest::sha256_of(b"");
    let two = LIKE.replace(
        "] }]\n",
        &format!("] }}, {{ file = \"store\", sha256 = \"{digest}\" }}]\n"),
    );
    let list = list(&[entry("sum", [TERMS, LOWER, ACCEPTED], &two)]);
    let link = SUM.replace("echo done", "mkdir store; ln -s nothing store/link");
    let case = Case::new();
    case.program(&link);
    different(
        case.verdict(&list),
        "1 of 2 outputs, first store: it cannot",
    );
    let case = Case::new();
    case.program(&link.replace("\"terms\": %s", "\"terms\": 1%s"));
    different(
        case.verdict(&list),
        "2 of 2 outputs, first sum.json: /terms: 14, not 4",
    );
}

#[test]
fn the_outputs_that_differ_are_counted() {
    let done = digest::sha256_of(b"done\n");
    let two = LIKE.replace(
        "] }]\n",
        &format!("] }}, {{ file = \"stdout.1\", sha256 = \"{done}\" }}]\n"),
    );
    assert_ne!(two, LIKE);
    let list = list(&[entry("sum", [TERMS, LOWER, ACCEPTED], &two)]);
    let case = Case::new();
    case.program(&SUM.replace("\"terms\": %s", "\"terms\": 1%s"));
    different(
        case.verdict(&list),
        "1 of 2 outputs, first sum.json: /terms: 14, not 4",
    );
    let case = Case::new();
    case.program(&SUM.replace("echo done", "echo Done"));
    different(
        case.verdict(&list),
        "1 of 2 outputs, first stdout.1: it has",
    );
}

#[test]
fn only_a_field_that_the_entry_names_may_differ() {
    let entry = |fields: &str| {
        let fields = fields
            .split(' ')
            .map(|field| format!("{{ field = {field:?}, why = \"made by the run\" }}"))
            .collect::<Vec<_>>()
            .join(", ");
        let end = format!(
            "expected = [{{ file = \"sum.json\", like = \"accepted.json\", but_for = [{fields}] }}]\n"
        );
        list(&[entry("sum", [TERMS, LOWER, ACCEPTED], &end)])
    };
    different(
        Case::new().verdict(&entry("/made_by/commit")),
        "sum.json: /seconds: 9, not 7",
    );
    different(
        Case::new().verdict(&entry("/made_by/commit /seconds /second")),
        "the field /second is nowhere in the reference",
    );
    assert_eq!(
        Case::new().verdict(&entry("/made_by /seconds")),
        (Verdict::Equal, 0)
    );
}

/// A member that came after the reference was written is left out only under its name and only
/// where the reference has none; everything around it is compared by bytes.
#[test]
fn a_new_member_is_left_out_only_where_the_list_names_it() {
    let compared = |reference: &str, found: &str, fields: &str, lines: bool| {
        let by = fields.split(' ').map(|name| field(name, true, None));
        compared(reference, found, &by.collect::<Vec<_>>(), lines)
    };
    let old = "{\n  \"a\": {\"x\": 1},\n  \"b\": 2.50\n}\n";
    for found in [
        "{\n  \"a\": {\"x\": 1},\n  \"b\": 2.50,\n  \"n\": [3, 4]\n}\n",
        "{\n  \"a\": {\"x\": 1},\n  \"n\": [3, 4],\n  \"b\": 2.50\n}\n",
        "{\n  \"n\": [3, 4],\n  \"a\": {\"x\": 1},\n  \"b\": 2.50\n}\n",
    ] {
        let good = compared(old, found, "/n", false);
        assert_eq!(good.different, None, "{found}");
        let pair = &good.left_out[0].values[0];
        assert_eq!(
            (pair.reference.as_str(), pair.found.as_str()),
            ("nothing", "[3, 4]")
        );
        for (planted, place) in [
            (found.replace("\"x\": 1", "\"x\": 2"), "/a/x: 2, not 1"),
            (
                found.replace("2.50", "2.5"),
                "read as JSON the two are equal",
            ),
            (
                found.replace("\"n\"", "\"m\": 0, \"n\""),
                "/m is not in the reference",
            ),
            (
                found.replace("\"n\"", "\"m\""),
                "/n is missing, and the list calls it new",
            ),
        ] {
            let different = compared(old, &planted, "/n", false).different.unwrap();
            assert!(different.contains(place), "{different:?}, not {place:?}");
        }
    }
    let two = "{\n  \"n\": 3,\n  \"q\\\"\": 4,\n  \"a\": {\"x\": 1, \"n\": 5},\n  \"b\": 2.50\n}\n";
    assert_eq!(compared(old, two, "/n /q\" /a/n", false).different, None);
    assert_eq!(
        compared(two, two, "/n", false).different.unwrap(),
        "/n is no new member, the reference has it"
    );
    assert_eq!(
        compared(old, old, "/n", false).different.unwrap(),
        "/n is missing, and the list calls it new"
    );
    let lines = compared(
        "{\"a\": 1}\n{\"a\": 2}\n",
        "{\"a\": 1, \"n\": 7}\n{\"a\": 2, \"n\": 8}\n",
        "/n",
        true,
    );
    assert_eq!((lines.different, lines.left_out[0].places), (None, 2));

    let list = plain().replace("the time that it took\"", "it came later\", new = true");
    different(
        Case::new().verdict(&list),
        "sum.json: /seconds is no new member, the reference has it",
    );
    let error = List::parse(&list.replace("\"/seconds\"", "\"/sum/*\"")).unwrap_err();
    assert!(error.to_string().contains("has no name"), "{error}");
}

/// A new member that some lines or some elements lack.
#[test]
fn a_new_member_must_be_wherever_it_can_be() {
    let new = |name: &str| [field(name, true, Some("7"))];
    let lines = |second: &str| {
        let found = format!("{{\"a\": 1, \"n\": 7}}\n{{\"a\": 2{second}}}\n");
        compared("{\"a\": 1}\n{\"a\": 2}\n", &found, &new("/n"), true)
    };
    assert_eq!(lines(", \"n\": 7").different, None);
    differs(
        lines(""),
        "line 2: /n is missing, and the list calls it new",
    );
    let elements = |second: &str| {
        let found = format!("[{{\"a\": 1, \"n\": 7}}, {{\"a\": 2{second}}}, 3]");
        let reference = "[{\"a\": 1}, {\"a\": 2}, 3]";
        compared(reference, &found, &new("/*/n"), false)
    };
    assert_eq!(elements(", \"n\": 7").different, None);
    differs(elements(""), "/1/n is missing, and the list calls it new");
}

/// The step `*` leaves out the values of all members, and not which members there are.
#[test]
fn a_field_for_all_members_leaves_out_their_values_only() {
    let reference = "{\"times\": {\"a\": 1, \"b\": 2}, \"sum\": 3}";
    let compared = |found: &str| {
        let by = [field("/times/*", false, None)];
        compared(reference, found, &by, false)
    };
    let good = compared("{\"times\": {\"a\": 5, \"b\": [6]}, \"sum\": 3}");
    assert_eq!((good.different, good.left_out[0].places), (None, 2));
    let pair = &good.left_out[0].values[1];
    assert_eq!((pair.reference.as_str(), pair.found.as_str()), ("2", "[6]"));
    for (found, place) in [
        (
            "{\"times\": {\"a\": 5, \"b\": 6}, \"sum\": 4}",
            "/sum: 4, not 3",
        ),
        ("{\"times\": {\"a\": 5}, \"sum\": 3}", "/times/b is missing"),
        (
            "{\"times\": {\"a\": 5, \"b\": 6, \"c\": 7}, \"sum\": 3}",
            "/times/c is not in the reference",
        ),
    ] {
        differs(compared(found), place);
    }
}

/// With a field that is left out both sides are read as JSON; what cannot be read, or can be
/// read in two ways, is different.
#[test]
fn a_text_that_is_no_json_or_has_a_member_twice_is_different() {
    let by = [field("/t", false, None)];
    let good = "{\"a\": 1, \"t\": 2}";
    for (text, place) in [
        ("{\"a\": 1, \"t\": 2", "EOF"),
        ("{\"a\": 1, \"t\": 2} 3", "trailing"),
        ("", "EOF"),
        ("{\"a\": 1, \"a\": 1, \"t\": 2}", "occurs twice"),
        ("{\"a\": 1, \"t\": 2, \"t\": 2}", "occurs twice"),
    ] {
        for (reference, found, side) in [
            (good, text, "the output: "),
            (text, good, "the reference: "),
            (text, text, "the reference: "),
        ] {
            differs(compared(reference, found, &by, false), side);
            differs(compared(reference, found, &by, false), place);
        }
        // Without such a field they are compared by bytes.
        assert_eq!(compared(text, text, &[], false).different, None);
    }
}

#[test]
fn an_expected_refusal_must_come_with_its_name_its_line_and_its_code() {
    let unknown = TERMS.replace("d +", "? +");
    let list = |terms: &str| list(&[entry("refusal", [terms, LOWER, ACCEPTED], REFUSED)]);

    let case = Case::new();
    case.input("terms", &unknown);
    let as_expected = Verdict::RefusedAsExpected("UnknownTerm: ? + 11".to_owned());
    assert_eq!(case.verdict(&list(&unknown)), (as_expected, 0));

    different(
        Case::new().verdict(&list(TERMS)),
        "the refusal UnknownTerm did not come",
    );

    // A longer name that begins with the expected one is another name.
    let case = Case::new();
    case.input("terms", &unknown);
    case.program(&SUM.replace("UnknownTerm:", "UnknownTermOfOrderTwo:"));
    different(
        case.verdict(&list(&unknown)),
        "not the refusal UnknownTerm: call 1",
    );

    // The right name for another term, and the right line with another return code.
    let another = TERMS.replace("d +", "? -");
    let case = Case::new();
    case.input("terms", &another);
    different(
        case.verdict(&list(&another)),
        "the refusal UnknownTerm says \"UnknownTerm: ? - 11\", not \"UnknownTerm: ? + 11\"",
    );
    let case = Case::new();
    case.input("terms", &unknown);
    case.program(&SUM.replace("exit 4", "exit 1"));
    different(
        case.verdict(&list(&unknown)),
        "not the refusal UnknownTerm with return code 4",
    );
}

/// A program that refuses and still writes: its output is compared as well.
#[test]
fn the_output_of_a_call_that_is_refused_is_compared() {
    let partial = SUM.replace("echo done", "echo 'Partial: d is left out'; exit 3");
    let list = |accepted: &str| {
        let entry = entry("partial", [TERMS, LOWER, accepted], LIKE);
        let refused = "refused = { name = \"Partial\", line = \"Partial: d is left out\" }\n";
        list(&[format!("{entry}code = 3\n{refused}")])
    };
    let case = Case::new();
    case.program(&partial);
    let as_expected = Verdict::RefusedAsExpected("Partial: d is left out".to_owned());
    assert_eq!(case.verdict(&list(ACCEPTED)), (as_expected, 0));

    let case = Case::new();
    case.program(&partial);
    let changed = ACCEPTED.replace("\"terms\": 4", "\"terms\": 5");
    case.input("accepted", &changed);
    different(case.verdict(&list(&changed)), "sum.json: /terms: 4, not 5");
}

#[test]
fn an_argument_can_name_the_commit_and_the_digest_of_an_earlier_output() {
    let case = Case::new();
    case.program(&format!(
        "#!/bin/sh\n# {COMMIT}\nif [ $# = 1 ]; then echo first > \"$1\"; exit; fi\n\
         echo \"$1 $2 $LEVEL\" > second\n"
    ));
    let text = format!("{COMMIT} x={}/y 3\n", digest::sha256_of(b"first\n"));
    let list = |argument: &str| {
        format!(
            "format = 1\n[[entry]]\nname = \"two\"\nfinds = \"nothing\"\n\
             cost = {{ core_hours = 0.0, memory_gib = 0.1, licence = false }}\n\
             expected = [{{ file = \"second\", sha256 = \"{}\" }}]\n\
             [[entry.call]]\nprogram = \"sum\"\narguments = [\"first\"]\n\
             [[entry.call]]\nprogram = \"sum\"\nenvironment = {{ LEVEL = \"3\" }}\n\
             arguments = [\"{{commit}}\", {argument:?}]\n",
            digest::sha256_of(text.as_bytes())
        )
    };
    assert_eq!(
        case.verdict(&list("x={sha256 first}/y")),
        (Verdict::Equal, 0)
    );
    let refusal = List::parse(&list("{sha512 first}"))
        .unwrap_err()
        .to_string();
    assert!(
        refusal.contains("only {commit}, {folder} and {sha256 FILE} are known"),
        "{refusal}"
    );
    let case = Case::new();
    case.program(&format!("#!/bin/sh\n# {COMMIT}\n"));
    different(
        case.verdict(&list("{sha256 first}")),
        "call 2 needs the digest of first",
    );
}

/// A program that starts others in folders of their own needs the whole path.
#[test]
fn an_argument_can_name_the_folder_of_the_calls() {
    let case = Case::new();
    case.program(&format!(
        "#!/bin/sh\n# {COMMIT}\ncase \"$1\" in /*) ;; *) exit 1; esac\n\
         cd / && cp \"$1/terms.txt\" \"$1/copy\"\n"
    ));
    let list = list(&[entry(
        "sum",
        [TERMS, LOWER, ACCEPTED],
        "expected = [{ file = \"copy\", like = \"terms.txt\" }]\n",
    )])
    .replace(
        "[\"terms.txt\", \"lower.txt\", \"sum.json\"]",
        "[\"{folder}\"]",
    );
    assert_eq!(case.verdict(&list), (Verdict::Equal, 0));
}

#[test]
fn a_refusal_that_no_entry_expects_is_refused() {
    let unknown = TERMS.replace("d +", "? +");
    let case = Case::new();
    case.input("terms", &unknown);
    let (verdict, code) = case.verdict(&list(&[entry("sum", [&unknown, LOWER, ACCEPTED], LIKE)]));
    let message = "call 1 ended with return code 4: UnknownTerm: ? + 11".to_owned();
    assert_eq!((verdict, code), (Verdict::Refused(message), 1));
}

#[test]
fn a_program_of_another_commit_is_refused_before_any_entry() {
    let case = Case::new();
    case.program(&SUM.replace("0123456789abcdef", "123456789abcdef0"));
    let refusal = case.run(&plain()).unwrap_err();
    assert!(
        matches!(&refusal, Refusal::Program { program, .. } if program == "sum"),
        "{refusal}"
    );
    assert!(!case.options.out.exists());
}

/// A program that starts another one finds it beside the inputs. Such a program is held to the
/// commit as one that is called, and no input takes its place.
#[test]
fn a_program_that_a_call_starts_itself_lies_beside_the_inputs() {
    let case = Case::new();
    let outer =
        |commit: &str| format!("#!/bin/sh\n# built from {commit}\nexec programs/sum \"$@\"\n");
    case.program_named("outer", &outer(COMMIT));
    let list = plain()
        .replace("program = \"sum\"", "program = \"outer\"")
        .replacen("finds =", "programs = [\"sum\"]\nfinds =", 1);
    let report = case.run(&list).unwrap();
    assert_eq!(report.results[0].outcome, Verdict::Equal);
    assert_eq!(report.results[0].programs.len(), 2);

    let without = list.replacen("programs = [\"sum\"]\n", "", 1);
    fs::remove_dir_all(&case.options.out).unwrap();
    let (verdict, code) = case.verdict(&without);
    assert!(matches!(verdict, Verdict::Refused(_)), "{verdict:?}");
    assert_eq!(code, 1);

    let error = List::parse(&list.replace("terms.txt", "programs/sum")).unwrap_err();
    assert!(
        error.to_string().contains("the place of a program"),
        "{error}"
    );

    // An output there would be the program itself, before any call.
    let error = List::parse(&list.replace("\"sum.json\", like", "\"programs/sum\", like"));
    let error = error.unwrap_err().to_string();
    assert!(error.contains("the place of a program"), "{error}");

    case.program(&SUM.replace(COMMIT, "another commit"));
    let refusal = case.run(&list).unwrap_err();
    assert!(
        matches!(&refusal, Refusal::Program { program, .. } if program == "sum"),
        "{refusal}"
    );
}

/// A call puts another program in the place of one that a later call starts.
#[test]
fn a_call_that_changes_a_program_beside_the_inputs_is_different() {
    let list = plain().replacen("finds =", "programs = [\"helper\"]\nfinds =", 1);
    let helper = format!("#!/bin/sh\n# built from {COMMIT}\n");
    let swap = "echo '#!/bin/sh' > new; mv new programs/helper";
    for (end, equal) in [
        ("echo done", true),
        (swap, false),
        ("rm programs/helper", false),
    ] {
        let case = Case::new();
        case.program_named("helper", &helper);
        case.program(&SUM.replace("echo done", end));
        let verdict = case.verdict(&list);
        if equal {
            assert_eq!(verdict, (Verdict::Equal, 0));
        } else {
            different(verdict, "a call changed the program \"helper\"");
        }
    }
}

#[test]
fn a_list_with_a_missing_or_repeated_member_is_refused() {
    let good = plain();
    let without = |line: &str| {
        let shorter = good.replace(line, "");
        assert_ne!(shorter, good);
        shorter
    };
    let refused = list(&[entry("refusal", [TERMS, LOWER, ACCEPTED], REFUSED)]);
    let twice = list(&[1, 2].map(|_| entry("sum", [TERMS, LOWER, ACCEPTED], LIKE)));
    for (list, reason) in [
        (
            without("finds = \"a wrong sum\"\n"),
            "missing field `finds`",
        ),
        (
            without("cost = { core_hours = 0.5, memory_gib = 1.0, licence = false }\n"),
            "missing field `cost`",
        ),
        (
            without(LIKE),
            "neither `expected` nor a call with `refused`",
        ),
        (twice, "two entries have the name \"sum\""),
        (
            good.replace("name = \"sum\"\n", "name = \"sum\"\nname = \"sum\"\n"),
            "duplicate key",
        ),
        (good.replace("finds =", "find ="), "unknown field `find`"),
        (
            good.replace(", why = \"the time that it took\"", ""),
            "missing field `why`",
        ),
        (
            good.replace("the time that it took", " "),
            "/seconds is left out without a reason",
        ),
        (refused.replace("code = 4\n", ""), "needs its return code"),
        (
            format!("{good}code = 2\n"),
            "the return code 2 needs `refused`",
        ),
        (
            good.replace("file = \"sum.json\"", "file = \"terms.txt/sum.json\""),
            "the input \"terms.txt\" are in one place",
        ),
        (
            good.replace("\"terms.txt\"\nsha", "\"sum.json/terms.txt\"\nsha"),
            "the input \"sum.json/terms.txt\" are in one place",
        ),
        (
            good.replace(
                "format = 1\n",
                "format = 1\nforbidden_variables = [\"A B\"]\n",
            ),
            "is no name of a variable",
        ),
        (
            refused.replace("name = \"UnknownTerm\"", "name = \"Unknown\""),
            "is no word of `line`",
        ),
        (
            refused.replace(", line = \"UnknownTerm: ? + 11\"", ""),
            "missing field `line`",
        ),
        (
            good.replace("\"lower.txt\"\nsha", "\"terms.txt\"\nsha"),
            "are in one place",
        ),
        (good.replace("format = 1", "format = 2"), "only 1 is known"),
    ] {
        let refusal = List::parse(&list).unwrap_err().to_string();
        assert!(refusal.contains(reason), "{refusal:?}, not {reason:?}");
    }
}

#[test]
fn a_run_that_is_killed_repeats_the_entry_that_was_not_finished() {
    let case = Case::new();
    let (calls, killed) = (
        case.folder.path().join("calls"),
        case.folder.path().join("killed"),
    );
    // At its second call the program leaves half an output and kills the run, once.
    case.program(&SUM.replace(
        "total()",
        &format!(
            "echo call >> '{0}'\nif [ $(grep -c . '{0}') = 2 ] && [ ! -e '{1}' ]; then\n  \
             touch '{1}'; echo half > \"$3\"; kill -9 $PPID; exit 1\nfi\ntotal()",
            calls.display(),
            killed.display()
        ),
    ));
    let names = ["first", "second", "third"];
    let list = list(&names.map(|name| entry(name, [TERMS, LOWER, ACCEPTED], LIKE)));
    let start = || case.start(&list, &[]);
    let result = |name: &str| case.options.out.join(format!("results/{name}.json"));
    let count = |path: &Path| fs::read_to_string(path).unwrap().lines().count();

    assert_eq!(start().status.code(), None);
    assert_eq!(
        names.map(|name| result(name).exists()),
        [true, false, false]
    );
    assert!(case.options.out.join("runs/second").exists());

    let second = start();
    assert_eq!(second.status.code(), Some(0), "{second:?}");
    let text = String::from_utf8(second.stdout).unwrap();
    let last = "3 of 3 entries asked for: \
        3 equal, 0 different, 0 refused as expected, 0 refused, 0 not run";
    let end = text.lines().rev().take(4).collect::<Vec<_>>();
    assert_eq!(end[..2], [LIMIT, "Not run: no entry of the list"]);
    let taken_over = "1 of these taken over from an earlier run: first of 20";
    assert!(end[2].starts_with(taken_over), "{}", end[2]);
    assert_eq!(end[3], last);
    // The first entry is not run again: two calls before the kill, two after it.
    assert_eq!(count(&calls), 4);
}

/// A call that outlives the run that started it writes the right output while the next run is
/// there. The program of the next run writes nothing.
#[test]
fn a_call_of_a_run_that_was_killed_does_not_write_into_the_next_one() {
    let case = Case::new();
    let marks = case.folder.path().display();
    let wait = |name: &str| {
        format!(
            "n=0; while [ ! -e '{marks}/{name}' ] && [ $n -lt 1000 ]; do sleep 0.01; n=$((n + 1)); done"
        )
    };
    let sum = |target: &str| {
        let lines = SUM.lines().skip(3).collect::<Vec<_>>().join("\n");
        lines.replace("\"$3\"", target).replace("echo done", "")
    };
    case.program(&format!(
        "#!/bin/sh\n# {COMMIT}\nif [ ! -e '{marks}/first' ]; then\n  touch '{marks}/first'\n  \
         folder=$PWD; cp \"$1\" '{marks}/1'; cp \"$2\" '{marks}/2'; cd /; set -- '{marks}/1' '{marks}/2'\n  \
         ({}; mkdir -p \"$folder\"; {}\n  touch '{marks}/written') &\n  kill -9 $PPID; exit\nfi\n\
         touch '{marks}/second'; {}\n",
        wait("second"),
        sum("\"$folder/sum.json\""),
        wait("written"),
    ));
    assert_eq!(case.start(&plain(), &[]).status.code(), None);
    let first = case.folder_of("sum");
    let second = case.start(&plain(), &[]);
    assert_eq!(second.status.code(), Some(1), "{second:?}");
    let text = String::from_utf8(second.stdout).unwrap();
    assert!(text.contains("sum.json: it was not written"), "{text}");
    // The right output is there, in the folder of the first start.
    let late = fs::read_to_string(first.join("sum.json")).unwrap();
    assert!(late.contains("\"order_1\": 16"), "{late}");
}

#[test]
fn a_result_of_another_program_is_not_taken_over() {
    let case = Case::new();
    case.run(&plain()).unwrap();
    case.program(&SUM.replace("echo done", "echo ready"));
    let refusal = case.run(&plain()).unwrap_err().to_string();
    assert!(
        refusal.contains("another list, commit, program or crosscheck"),
        "{refusal}"
    );
}

/// Without its inputs the second run starts nothing: it says from when each result is, and does
/// not take over the result of another crosscheck.
#[test]
fn a_result_of_an_earlier_run_is_named_as_one() {
    let case = Case::new();
    let first = case.start(&plain(), &[]);
    let text = String::from_utf8(first.stdout).unwrap();
    assert!(text.lines().any(|line| line == "sum: equal"), "{text}");
    fs::remove_dir_all(&case.options.inputs[0]).unwrap();

    let path = case.options.out.join("results/sum.json");
    let result = fs::read_to_string(&path).unwrap();
    let value: serde_json::Value = serde_json::from_str(&result).unwrap();
    let began = value["began"].as_str().unwrap();
    let second = case.start(&plain(), &[]);
    assert_eq!(second.status.code(), Some(0), "{second:?}");
    let text = String::from_utf8(second.stdout).unwrap();
    for line in [
        format!("sum: equal, from an earlier run of {began}"),
        format!("1 of these taken over from an earlier run: sum of {began}"),
    ] {
        assert!(text.lines().any(|found| found == line), "{line:?}: {text}");
    }

    let sha256 = value["crosscheck"].as_str().unwrap();
    fs::write(
        &path,
        result.replace(sha256, &digest::sha256_of(b"another")),
    )
    .unwrap();
    let third = case.start(&plain(), &[]);
    assert_eq!(third.status.code(), Some(2), "{third:?}");

    // A result of an older form, which lacks a member.
    let mut older = value;
    older.as_object_mut().unwrap().remove("not_named").unwrap();
    fs::write(&path, older.to_string()).unwrap();
    let refusal = case.run(&plain()).unwrap_err().to_string();
    assert!(refusal.contains("no result of an entry"), "{refusal}");
}

/// A link to a file counts as the file, a link to a folder is not followed, and of two files of
/// one name and length the one with the digest is taken.
#[test]
fn an_input_is_found_by_its_digest_wherever_it_lies() {
    let case = Case::new();
    let (terms, away) = (
        case.options.inputs[0].join("terms"),
        case.folder.path().join("away"),
    );
    fs::create_dir(&away).unwrap();
    fs::rename(&terms, away.join("terms")).unwrap();
    symlink(&away, case.options.inputs[0].join("link")).unwrap();
    not_run(case.verdict(&plain()), "\"terms.txt\" is missing");
    symlink(away.join("terms"), &terms).unwrap();
    assert_eq!(case.verdict(&plain()), (Verdict::Equal, 0));

    for right in ["1", "2"] {
        let case = Case::new();
        fs::remove_file(case.options.inputs[0].join("terms")).unwrap();
        for folder in ["1", "2"] {
            fs::create_dir(case.options.inputs[0].join(folder)).unwrap();
            let text = if folder == right {
                TERMS.to_owned()
            } else {
                TERMS.replace('5', "6")
            };
            case.input(&format!("{folder}/terms"), &text);
        }
        assert_eq!(case.verdict(&plain()), (Verdict::Equal, 0));
    }
}

/// The first entry changes the file from which the second one takes its input.
#[test]
fn an_input_that_changes_during_the_run_is_not_run() {
    let case = Case::new();
    let terms = case.options.inputs[0].join("terms");
    let change = format!("sed -i 's/^a/e/' '{}'", terms.display());
    case.program(&SUM.replace("echo done", &change));
    let two = ["first", "second"].map(|name| entry(name, [TERMS, LOWER, ACCEPTED], LIKE));
    let report = case.run(&list(&two)).unwrap();
    assert_eq!((report.code(), report.counts()), (3, [1, 0, 0, 0, 1]));
    let second = report.results[1].outcome.detail().unwrap();
    assert!(second.contains("\"terms.txt\" changed"), "{second}");
}

#[test]
fn a_program_that_changes_during_the_run_ends_it() {
    let case = Case::new();
    case.program(&SUM.replace("echo done", "echo '# later' >> \"$0\""));
    let refusal = case.run(&plain()).unwrap_err();
    assert!(
        matches!(&refusal, Refusal::Program { program, .. } if program == "sum"),
        "{refusal}"
    );
    assert!(!case.options.out.join("results/sum.json").exists());
}

#[test]
fn a_variable_that_the_list_forbids_refuses_the_call() {
    let case = Case::new();
    let forbidden = "format = 1\nforbidden_variables = [\"PLANTED_LEVEL\"]\n";
    let list = plain().replace("format = 1\n", forbidden);
    let mut command = case.command(&list, &[]);
    let output = command.env("PLANTED_LEVEL", "").output().unwrap();
    assert_eq!(output.status.code(), Some(2), "{output:?}");
    let text = String::from_utf8(output.stderr).unwrap();
    assert!(text.contains("PLANTED_LEVEL is set"), "{text}");
    assert!(!case.options.out.exists());
    assert_eq!(case.start(&list, &[]).status.code(), Some(0));
}

#[test]
fn a_limit_a_flag_and_a_missing_wrapper_leave_an_entry_not_run() {
    let mut case = Case::new();
    let names = ["first", "second"];
    let two = list(&names.map(|name| entry(name, [TERMS, LOWER, ACCEPTED], LIKE)));
    case.options.core_hours = Some(0.7);
    let report = case.run(&two).unwrap();
    assert_eq!((report.code(), report.counts()), (3, [1, 0, 0, 0, 1]));

    // The rest without the limit; what was equal stays.
    case.options.core_hours = None;
    let flag = case.folder.path().join("PAUSE");
    fs::write(&flag, "").unwrap();
    case.options.flags = vec![flag.clone()];
    assert_eq!(case.run(&two).unwrap().counts(), [1, 0, 0, 0, 1]);
    fs::remove_file(flag).unwrap();
    assert_eq!(case.run(&two).unwrap().counts(), [2, 0, 0, 0, 0]);

    let case = Case::new();
    not_run(
        case.verdict(&plain().replace("licence = false", "licence = true")),
        "no wrapper",
    );
}

#[test]
fn only_a_program_that_needs_a_licence_is_started_by_the_wrapper() {
    let mut case = Case::new();
    let (wrapper, log) = (
        case.options.programs.join("wrapper"),
        case.folder.path().join("log"),
    );
    let text = format!(
        "#!/bin/sh\necho \"$*\" >> '{}'\nshift; exec \"$@\"\n",
        log.display()
    );
    case.program_named("wrapper", &text);
    case.options.licence_wrapper = vec![wrapper.display().to_string(), "word".to_owned()];
    assert_eq!(case.verdict(&plain()), (Verdict::Equal, 0));
    assert!(!log.exists());

    fs::remove_dir_all(&case.options.out).unwrap();
    let with = plain().replace("licence = false", "licence = true");
    assert_eq!(case.verdict(&with), (Verdict::Equal, 0));
    let program = fs::canonicalize(case.options.programs.join("sum")).unwrap();
    assert_eq!(
        fs::read_to_string(log).unwrap(),
        format!("word {} terms.txt lower.txt sum.json\n", program.display())
    );
}

#[test]
fn a_folder_is_found_by_its_digest_and_compared_file_by_file() {
    let mut case = Case::new();
    let store = case.options.inputs[0].join("store");
    fs::create_dir_all(store.join("below")).unwrap();
    fs::write(
        store.join("a.jsonl"),
        "{\"n\": 1, \"t\": 5}\n{\"n\": 2, \"t\": 6}\n",
    )
    .unwrap();
    fs::write(store.join("below/b.jsonl"), "{\"n\": 3, \"t\": 7}\n").unwrap();
    let (sha256, bytes, files) = digest::folder(&store).unwrap();
    let list = |but_for: &str| {
        format!(
            "format = 1\n[[entry]]\nname = \"store\"\nfinds = \"a lost line\"\n\
             cost = {{ core_hours = 0.0, memory_gib = 0.1, licence = false }}\n\
             expected = [{{ file = \"new\", like = \"old\", lines = true, but_for = [{but_for}] }}]\n\
             [[entry.input]]\nname = \"old\"\nsha256 = \"{sha256}\"\nbytes = {bytes}\nfiles = {files}\n\
             made = {{ program = \"p\", commit = \"c\", call = \"p\", date = \"d\" }}\n\
             [[entry.call]]\nprogram = \"sum\"\narguments = [\"old\", \"new\"]\n"
        )
    };
    let mut after_copy = |change: &str, but_for: &str| {
        case.options.out = PathBuf::from(format!("{}_", case.options.out.display()));
        case.program(&format!(
            "#!/bin/sh\n# {COMMIT}\ncp -r \"$1\" \"$2\"\n{change}\n"
        ));
        case.verdict(&list(&format!(
            "{{ field = {but_for:?}, why = \"a time\" }}"
        )))
    };
    for (change, place) in [
        ("rm \"$2\"/below/b.jsonl", "new: below/b.jsonl is missing"),
        (
            "echo > \"$2\"/c.jsonl",
            "new: c.jsonl is not in the reference",
        ),
        (
            "rm \"$2\"/a.jsonl; ln -s ../old/a.jsonl \"$2\"/a.jsonl",
            "new: a.jsonl: it is a link to the reference",
        ),
        (
            "rm -r \"$2\"; ln -s \"$1\" \"$2\"",
            "new: a.jsonl: it is a link to the reference",
        ),
        (
            "echo >> \"$1\"/below/b.jsonl",
            "a call changed the input \"old\"",
        ),
    ] {
        different(after_copy(change, "/t"), place);
    }
    let mut verdict = |change: &str, but_for: &str| {
        let change = format!("sed -i '{change}' \"$2\"/*.jsonl \"$2\"/*/*.jsonl");
        after_copy(&change, but_for)
    };
    assert_eq!(verdict("s/\"t\": ./\"t\": 0/", "/t"), (Verdict::Equal, 0));
    different(
        verdict("s/\"n\": 2/\"n\": 4/", "/t"),
        "new: a.jsonl: line 2: /n: 4, not 2",
    );
    different(
        verdict("/\"n\": 3/d", "/t"),
        "new: below/b.jsonl: line 1: missing",
    );
}
