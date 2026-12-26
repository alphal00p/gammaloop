//! `compare OLD NEW`: two verdict files over the same inputs, made with two texts of the decider.
//! Every group that OLD decides (zero or nonzero) must have the same outcome and the same witness in NEW. A group that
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

fn compare(old: &str, new: &str) -> Result<bool, String> {
    let (mut a, mut b) = (lines(old)?, lines(new)?);
    if a.len() != b.len() {
        return Err(format!("{} and {} lines", a.len(), b.len()));
    }
    let digests = (take(&mut a[0], "decider_sha256")?, take(&mut b[0], "decider_sha256")?);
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
    let [old, new] = args.as_slice() else {
        eprintln!("usage: compare OLD NEW");
        return ExitCode::from(2);
    };
    match compare(old, new) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            println!("REFUSED: {e}");
            ExitCode::FAILURE
        }
    }
}
