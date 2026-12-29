//! `compare OLD OLD_DECIDER NEW NEW_DECIDER`: two verdict files over the same inputs, made with two texts of the decider.
//! Each file is followed by the sha256 of the decider that is expected to have made it (`zside decide` prints it, and it
//! is the sha256 of `src/second_decider.rs`): a file that names another one is refused. Every group that OLD decides (zero or nonzero) must have the same outcome and the same witness in NEW. A group that
//! OLD refuses may be decided in NEW; it is counted. Exit 0: so it is; 1: it is not, or the files do not belong
//! together; 2: usage.

use std::{collections::BTreeMap, process::ExitCode};

use serde_json::Value;

/// The lines of a verdict file, the first one its header.
fn lines(path: &str) -> Result<Vec<Value>, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let all: Vec<Value> =
        text.lines().map(serde_json::from_str).collect::<Result<_, _>>().map_err(|e| format!("{path}: {e}"))?;
    match all.first() {
        Some(h) if h["header"] == true => Ok(all),
        _ => Err(format!("{path}: no header")),
    }
}

/// Takes a text field out of a line; what stays must be equal in both files.
fn take(line: &mut Value, name: &str) -> Result<String, String> {
    match line.as_object_mut().and_then(|o| o.remove(name)) {
        Some(Value::String(s)) => Ok(s),
        _ => Err(format!("a line without the text field {name}")),
    }
}

/// The two files, each with the sha256 of the decider that is expected to have made it.
fn compare(old: (&str, &str), new: (&str, &str)) -> Result<bool, String> {
    let (mut a, mut b) = (lines(old.0)?, lines(new.0)?);
    if a.len() != b.len() {
        return Err(format!("{} and {} lines", a.len(), b.len()));
    }
    let digests = (take(&mut a[0], "decider_sha256")?, take(&mut b[0], "decider_sha256")?);
    for ((path, expected), found) in [(old, &digests.0), (new, &digests.1)] {
        if found != expected {
            return Err(format!(
                "{path}: made by the decider {found}, not by {expected}"
            ));
        }
    }
    if a[0] != b[0] {
        return Err("the headers name different inputs".into());
    }
    let mut table: BTreeMap<(String, String), usize> = BTreeMap::new();
    let (mut decided, mut changed, mut other_reason) = (0, 0, 0);
    for (n, (a, b)) in a.iter_mut().zip(&mut b).enumerate().skip(1) {
        if (take(a, "decider_sha256")?, take(b, "decider_sha256")?) != digests {
            return Err(format!("line {}: not the decider of the header", n + 1));
        }
        let was = (take(a, "outcome")?, take(a, "detail")?);
        let is = (take(b, "outcome")?, take(b, "detail")?);
        if a != b {
            return Err(format!("line {}: two different groups", n + 1));
        }
        match was.0.as_str() {
            "zero" | "nonzero" => {
                decided += 1;
                if was != is {
                    changed += 1;
                    println!("CHANGED line {}: {was:?} -> {is:?}: {a}", n + 1);
                }
            }
            "refused" => other_reason += usize::from(is.0 == "refused" && was.1 != is.1),
            o => return Err(format!("line {}: outcome {o}", n + 1)),
        }
        *table.entry((was.0, is.0)).or_default() += 1;
    }
    let table: Vec<String> = table.iter().map(|((x, y), n)| format!("{x}->{y} {n}")).collect();
    println!(
        "{:.12} -> {:.12}: groups {}; {}; decided before {decided}, changed {changed}; refused by both for another reason {other_reason}",
        digests.0, digests.1, b.len() - 1, table.join(", ")
    );
    Ok(changed == 0)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [old, old_decider, new, new_decider] = args.as_slice() else {
        eprintln!("usage: compare OLD OLD_DECIDER_SHA256 NEW NEW_DECIDER_SHA256");
        return ExitCode::from(2);
    };
    match compare((old, old_decider), (new, new_decider)) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            println!("REFUSED: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file counts only with the digest that the caller gives for it: the word of the file alone is not enough, and
    /// the two digests are not exchanged.
    #[test]
    fn a_file_of_another_decider_is_refused() {
        let folder = std::env::temp_dir().join(format!("zside_compare_{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let (one, two) = ("1".repeat(64), "2".repeat(64));
        let write = |name: &str, digest: &str| {
            let text = format!(
                "{{\"header\":true,\"inputs\":[],\"decider_sha256\":\"{digest}\"}}\n\
                 {{\"id\":\"G\",\"decider_sha256\":\"{digest}\",\"outcome\":\"zero\",\"detail\":\"\"}}\n"
            );
            let path = folder.join(name);
            std::fs::write(&path, text).unwrap();
            path.to_str().unwrap().to_owned()
        };
        let (old, new) = (write("old.jsonl", &one), write("new.jsonl", &two));
        assert_eq!(compare((&old, &one), (&new, &two)), Ok(true));
        for (first, second, named) in [(&two, &two, &old), (&one, &one, &new), (&two, &one, &old)] {
            let refused = compare((&old, first), (&new, second)).unwrap_err();
            assert!(
                refused.starts_with(named.as_str()) && refused.contains("not by"),
                "{refused}"
            );
        }
        std::fs::remove_dir_all(&folder).unwrap();
    }
}
