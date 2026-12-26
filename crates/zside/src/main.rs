//! `zside decide --out <verdicts.jsonl> <record.json|records.jsonl>...`
//!
//! Writes the header line, then one verdict line per retained group of every record of every input, in input order
//! ([`zside::decide_files`]: the inputs are streamed record by record, the verdict lines go to `<out>.body.partial` as
//! they come, and `<out>.partial`, the header then the body, is published as the hard link `<out>` only when
//! complete); an existing `<out>` (a dangling symlink too) is refused, by `decide_files`' own up-front check and by
//! the link (never overwritten). Exit 0 when the file is written (whatever the verdicts), 2 for a usage
//! error, 3 for an input or output error (no file then). The summary on stdout gives the counts and the file's sha256.

use std::process::ExitCode;

use zside::decide_files;

fn usage() -> ExitCode {
    eprintln!("usage: zside decide --out <verdicts.jsonl> <record.json|records.jsonl>...");
    ExitCode::from(2)
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 4 || args[0] != "decide" || args[1] != "--out" {
        return usage();
    }
    let out = &args[2];
    match decide_files(out, &args[3..]) {
        Ok(s) => {
            println!(
                "zside: records {}, groups {}, zero {}, nonzero {}, refused {}; decider_sha256 {}; {out} sha256 {}",
                s.records, s.groups, s.zero, s.nonzero, s.refused, s.decider_sha256, s.out_sha256
            );
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("zside: REFUSED: {e}");
            ExitCode::from(3)
        }
    }
}
