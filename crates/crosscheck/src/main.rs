//! `crosscheck`: see the library.

use std::{path::PathBuf, process::ExitCode};

use clap::{Args, Parser, Subcommand};
use crosscheck::{
    LIMIT, Refusal, Verdict, digest,
    list::List,
    run::{EntryResult, Options, run},
};

/// Runs the programs of one commit on a list of real files and compares what they write.
///
/// Return codes: 0, every entry asked for is equal or refused as expected; 1, one is
/// different or refused; 2, the list or the call is refused; 3, nothing is different, but
/// one was not run.
///
/// The calls inherit all variables of the shell. The output does not name these; a list can
/// name variables that must not be set.
///
/// A crosscheck finds changes against the reference files that the list names. It is no
/// independent check that these files are right.
#[derive(Parser)]
#[command(name = "crosscheck", version)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Run the entries of a list.
    Run(Box<Run>),
    /// Read and check a list, and name its entries and their costs.
    Read {
        /// The list.
        list: PathBuf,
    },
    /// Print the digest, the number of bytes and, for a folder, the number of files.
    Digest {
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
}

#[derive(Args)]
struct Run {
    /// The list.
    list: PathBuf,
    /// The folder of the programs. A program that a call starts itself is held to the commit only
    /// if the list names it.
    #[arg(long)]
    programs: PathBuf,
    /// The full commit from which the programs were built. Its 40 digits must stand in the file
    /// of every program. This does not show that the program was built from it: a file can hold
    /// other commits too, and the sources can have been changed before the build.
    #[arg(long)]
    commit: String,
    /// A folder in which the inputs are looked for by their digests; may be repeated.
    #[arg(long, required = true)]
    inputs: Vec<PathBuf>,
    /// The folder of the results; a run that was stopped goes on from it. The file
    /// `results/ENTRY.json` has the values that are left out in full.
    #[arg(long)]
    out: PathBuf,
    /// Only the entry of this name; may be repeated.
    #[arg(long = "entry")]
    entries: Vec<String>,
    /// The most core-hours that the entries may cost together, by the list.
    #[arg(long)]
    core_hours: Option<f64>,
    /// The most GiB of memory that an entry may need, by the list.
    #[arg(long)]
    memory_gib: Option<f64>,
    /// The most seconds that a call may take; then it is stopped, with all that it started in its
    /// process group, and the entry is refused. Such an entry is not run again with a larger limit
    /// as long as its result is there: remove `results/ENTRY.json` first. With this option an
    /// interrupt from the keyboard ends only this program, and a call that runs goes on; and the
    /// end of a program that a call puts into another group (`setsid`) is not waited for.
    #[arg(long)]
    call_seconds: Option<u64>,
    /// A word before a program that needs a licence; may be repeated.
    #[arg(long, allow_hyphen_values = true)]
    licence_wrapper: Vec<String>,
    /// While this file exists nothing is started; may be repeated.
    #[arg(long = "flag")]
    flags: Vec<PathBuf>,
}

fn main() -> ExitCode {
    let done = match Cli::parse().command {
        Command::Run(call) => run_list(*call).inspect_err(|_| {
            println!("The call ended here. Not run: every entry without a line above.");
            println!("{LIMIT}");
        }),
        Command::Read { list } => read_list(&list),
        Command::Digest { paths } => print_digests(&paths),
    };
    done.unwrap_or_else(|refusal| {
        eprintln!("{refusal}");
        ExitCode::from(2)
    })
}

/// The most pairs of values of one field, and the most names of files, that are printed; the file
/// of the result has all.
const PRINTED: usize = 5;

fn places(count: usize) -> String {
    format!("{count} place{}", if count == 1 { "" } else { "s" })
}

fn print_result(result: &EntryResult) {
    let word = Verdict::WORDS[result.outcome.index()];
    let earlier = if result.taken_over {
        format!(", from an earlier run of {}", result.began)
    } else {
        String::new()
    };
    let detail = result
        .outcome
        .detail()
        .map(|detail| format!(": {detail}"))
        .unwrap_or_default();
    println!("{}: {word}{earlier}{detail}", result.entry);
    for field in &result.left_out {
        println!(
            "    left out in {}: {}, {}, because: {}",
            field.file,
            field.field,
            places(field.places),
            field.why
        );
        for pair in field.values.iter().take(PRINTED) {
            let (reference, found) = pair.shown();
            println!(
                "        {reference} in the reference, {found} now, {}, first {}",
                places(pair.places),
                pair.first
            );
        }
        if field.values.len() > PRINTED {
            println!(
                "        and {} more pairs of values in results/{}.json",
                field.values.len() - PRINTED,
                result.entry
            );
        }
    }
}

fn print_not_named(result: &EntryResult) {
    let names = &result.not_named;
    if names.is_empty() {
        return;
    }
    let files = if names.len() == 1 { "file" } else { "files" };
    let first = names.iter().take(PRINTED).cloned().collect::<Vec<_>>();
    println!(
        "    left by the calls and not in the list, so not compared: {} {files}, first {}",
        names.len(),
        first.join(", ")
    );
}

fn run_list(call: Run) -> Result<ExitCode, Refusal> {
    let list = List::read(&call.list)?;
    let options = Options {
        programs: call.programs,
        commit: call.commit,
        inputs: call.inputs,
        out: call.out,
        entries: call.entries,
        core_hours: call.core_hours,
        memory_gib: call.memory_gib,
        call_seconds: call.call_seconds,
        licence_wrapper: call.licence_wrapper,
        flags: call.flags,
    };
    println!("list {}, commit {}", list.sha256, options.commit);
    let report = run(&list, &options, |result| {
        print_result(result);
        print_not_named(result);
    })?;
    for line in report.last_lines() {
        println!("{line}");
    }
    Ok(ExitCode::from(report.code()))
}

fn read_list(path: &std::path::Path) -> Result<ExitCode, Refusal> {
    let list = List::read(path)?;
    for entry in &list.entries {
        let cost = &entry.cost;
        let licence = if cost.licence { ", with a licence" } else { "" };
        println!(
            "{}: {} core-hours, {} GiB{licence}; finds {}",
            entry.name, cost.core_hours, cost.memory_gib, entry.finds
        );
    }
    println!("list {}, {} entries", list.sha256, list.entries.len());
    Ok(ExitCode::SUCCESS)
}

fn print_digests(paths: &[PathBuf]) -> Result<ExitCode, Refusal> {
    for path in paths {
        if path.is_dir() {
            let (sha256, bytes, files) = digest::folder(path)?;
            println!(
                "{sha256}  bytes = {bytes}, files = {files}  {}",
                path.display()
            );
        } else {
            let packed = path.extension().is_some_and(|end| end == "gz");
            let (sha256, bytes) = if packed {
                digest::unpacked(path)?
            } else {
                digest::file(path)?
            };
            println!("{sha256}  bytes = {bytes}  {}", path.display());
        }
    }
    Ok(ExitCode::SUCCESS)
}
