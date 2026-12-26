//! `feynkit-direct-completion <records>`: the command-line entry of THE completion check of a direct run,
//! [`feynkit_renorm::direct_completion::verify_direct_completion`]. A thin wrapper, not a second
//! check: it calls the check and nothing else, and prints its verdict.
//!
//! - Exit 0, ONE stdout line: `complete records_sha256=<hex> records_bytes=<n> group_sha256=<hex>`, the values of the
//!   bound `finished` line (`group_sha256=none` for a run that wrote no group file).
//! - Exit 1, ONE stderr line: `refused <RefusalName>: <reason>`, the name of the check's refusal variant
//!   (`DirectRunNotFinished`).
//! - Exit 2, ONE stderr line: usage (not exactly one argument), or I/O (a file of the run exists but cannot be read,
//!   `unreadable DirectCompletionUnreadable: <reason>`; the verdict line cannot be written).
//!
//! It reads no environment variable and starts no Symbolica. A control character in the line (from a path or from
//! the journal) is written as a space, so the verdict is one line.

use std::io::Write;
use std::path::Path;
use std::process::ExitCode;

use feynkit_renorm::direct_completion::{CompletionError, verify_direct_completion};

fn main() -> ExitCode {
    let mut arguments = std::env::args_os().skip(1);
    let (Some(records), None) = (arguments.next(), arguments.next()) else {
        return emit(&mut std::io::stderr(), "usage: feynkit-direct-completion <records>", 2);
    };
    match verify_direct_completion(Path::new(&records)) {
        Ok(completion) => {
            let group = completion.group.as_ref().map_or("none", |(_, sha256)| sha256.as_str());
            let line = format!(
                "complete records_sha256={} records_bytes={} group_sha256={group}",
                completion.records_sha256, completion.records_bytes
            );
            emit(&mut std::io::stdout(), &line, 0)
        }
        Err(refusal @ CompletionError::DirectRunNotFinished { .. }) => {
            emit(&mut std::io::stderr(), &format!("refused {refusal}"), 1)
        }
        Err(unreadable @ CompletionError::DirectCompletionUnreadable { .. }) => {
            emit(&mut std::io::stderr(), &format!("unreadable {unreadable}"), 2)
        }
    }
}

/// Writes `line` as ONE line and exits with `code`; 2 when it cannot be written.
fn emit(stream: &mut impl Write, line: &str, code: u8) -> ExitCode {
    let line: String = line.chars().map(|c| if c.is_control() { ' ' } else { c }).collect();
    match writeln!(stream, "{line}").and_then(|()| stream.flush()) {
        Ok(()) => ExitCode::from(code),
        Err(_) => ExitCode::from(2),
    }
}
