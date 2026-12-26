//! `gammaloop-compare-records`: the records of a group made by two builds of the engine, or on two models, compared by
//! value (`gammaloop_api::commands::compare_records`).
//!
//! ```text
//! gammaloop-compare-records --new-records R --new-group G --new-dots D --new-model M
//!                           --old-records R --old-dots D --old-model M --mapping MAP
//!                           --out DIR --tool-commit HASH
//! gammaloop-compare-records --new-group G --new-model M --old-group G2 --out DIR --tool-commit HASH
//!                           (two group records key by key, by value, and their legs: e.g. a relabelled orbit member
//!                           against the member computed directly)
//! gammaloop-compare-records ... --old-model M --same-form   (both sides in the engine's key form of the same model:
//!                           no conversion, no --mapping; new against new, e.g. chunks summed against one process)
//! gammaloop-compare-records ... --old-model M --labels-to-one   (rung P: the OLD records carry occurrence labels; label
//!                           check, labels set to 1 before anything is summed; models of other bytes; rules by name)
//! ```
//!
//! `gammaloop-compare-records external-space --full R --four R --model M --out DIR --tool-commit HASH`: a
//! `four_dimensional` run against `P_ext` of a full run of the same graphs
//! (`gammaloop_api::commands::compare_records::external_space`): writes `DIR/external_space.json`. Exit 0: every graph
//! paired, its barred parts equal by value and its constant `(0, 0)` equal by bytes; 1: otherwise; 2: an error.
//!
//! `gammaloop-compare-records join-sample --pairs TSV --dots DIR --computation FILE --records-a R --records-final R
//! --model-final M --out FILE --tool-commit HASH`: the drawn sample of two campaigns (class, ID, ID per line), direct
//! records of two model files compared by value (`gammaloop_api::commands::compare_records::join_sample`). DIR has the
//! graph files of the draw; FILE of `--computation` is what was computed of them (`gammaloop-renorm-forest
//! groups-join-sample-end`). A pair without a complete record on both sides is `undecided`. Exit 0: every pair equal;
//! 1: a pair that differs or is undecided; 2: an error, and no new file.
//!
//! `gammaloop-compare-records same-graph --reference R --own R --planned IDS --model M --out FILE --tool-commit HASH`:
//! two direct runs of the same graphs on one model file, by bytes and, where the values of the elements are written
//! differently, by value (`gammaloop_api::commands::compare_records::same_graph`): writes the new file FILE. IDS has
//! one graph id in each line; the graphs of the two sides together must be exactly these. `--new-field NAME` leaves out
//! a top-level field (of a fixed list) that only the build of `--own` writes. Exit 0: every graph paired, equal and
//! `ok`; 1: otherwise; 2: an error.
//!
//! `gammaloop-compare-records acceptance --reference DIR --run RUN --index FILE --model M [--meant FILE] --out DIR
//! --tool-commit HASH`: a packed run over a sample against the single runs of the accepted engine
//! (`gammaloop_api::commands::compare_records::acceptance`): writes DIR/verdict.json and DIR/table.tsv. Exit 0: every
//! graph ran and is equal, or differs as the list says; 1: otherwise; 2: an error.
//!
//! `gammaloop-compare-records --decide-flagged-records R --model M --out FILE`: the engine's hook A
//! (`gammalooprs::uv::exact_zero::remove_zero_remainders_in`) on the pole keys of every flagged `ok` record of R;
//! one JSON line per such record into FILE; exit 0 when every one is clean afterwards, 1 otherwise.
//!
//! `--same-form`: both sides are runs of the engine (its key form `bmhv_blocks/2`, one model of equal bytes): no
//! conversion, no rule mapping (`--mapping` is then not read and may be omitted).
//!
//! Writes `DIR/comparison.json`, `DIR/campaign_records_in_new_form.jsonl` (the old records in the engine's key form)
//! and `DIR/campaign_group_in_new_form.json` (their weighted sum by the engine's group sum). Exit 0: every graph
//! matched one to one and equal, the group equal; exit 1: any difference, unmatched graph, one-to-one break or
//! record not compared; exit 2: an error (nothing is decided); exit 3: every key equal by value, but the check flags
//! differ in some graphs (`equal_keys_flags_differ`).
//!
//! ```text
//! gammaloop-compare-records rigid-su2 --model M [--port-model sm_one_family] --plan PLAN --records DIR...
//!                           [--status STATUS] [--class "W W"]... [--premise-only] --out DIR --tool-commit HASH
//! ```
//!
//! The rigid-SU(2) CHECK of group records (`gammaloop_api::commands::rigid_su2`): writes `DIR/rigid_su2.json`
//! (`gamma5-twoloop-rigid-su2/1`) and `DIR/rigid_su2.txt`. Exit 0: the premise holds and no checked class fails or
//! is refused (incomplete classes are listed); exit 1: a premise failure, a failing or refused class; exit 2: an
//! error.

use std::path::PathBuf;

use clap::Parser;
use gammaloop_api::commands::compare_records::{compare, write_outcome, Inputs};

/// The rigid-SU(2) check's command line (`gammaloop-compare-records rigid-su2 ...`).
#[derive(Parser)]
#[command(
    name = "gammaloop-compare-records rigid-su2",
    about = "The rigid-SU(2) CHECK of group records (relations between component tuples; never a reduction)"
)]
struct RigidCli {
    /// The model file the records were made with.
    #[arg(long)]
    model: PathBuf,
    /// The port's field description the representation table is compared with.
    #[arg(long, default_value = "sm_one_family")]
    port_model: String,
    /// The plan (`gamma5-twoloop-plan/1`); required unless --premise-only.
    #[arg(long, required_unless_present = "premise_only")]
    plan: Option<PathBuf>,
    /// Directories searched (recursively) for group records.
    #[arg(long)]
    records: Vec<PathBuf>,
    /// The run status (`gamma5-twoloop-run/1`): failed and not-run groups.
    #[arg(long)]
    status: Option<PathBuf>,
    /// Only these classes (as the plan writes them, e.g. "W W").
    #[arg(long)]
    class: Vec<String>,
    #[arg(long, default_value_t = false)]
    premise_only: bool,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    tool_commit: String,
}

fn rigid_su2_main() -> i32 {
    use gammaloop_api::commands::rigid_su2;
    let cli = RigidCli::parse_from(std::env::args().skip(1));
    let run = || -> eyre::Result<bool> {
        let outcome = rigid_su2::run(&rigid_su2::Inputs {
            model: cli.model.clone(),
            port_model: cli.port_model.clone(),
            plan: cli.plan.clone().unwrap_or_default(),
            records: cli.records.clone(),
            status: cli.status.clone(),
            classes: cli.class.iter().cloned().collect(),
            premise_only: cli.premise_only,
            tool_commit: cli.tool_commit.clone(),
        })?;
        std::fs::create_dir_all(&cli.out)?;
        std::fs::write(
            cli.out.join("rigid_su2.json"),
            serde_json::to_string_pretty(&outcome.document)? + "\n",
        )?;
        std::fs::write(cli.out.join("rigid_su2.txt"), &outcome.table)?;
        print!("{}", outcome.table);
        Ok(outcome.clean)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records rigid-su2: {error:#}");
            2
        }
    }
}

/// The external-space parity's command line (`gammaloop-compare-records external-space ...`).
#[derive(Parser)]
#[command(
    name = "gammaloop-compare-records external-space",
    about = "A four_dimensional run against P_ext of a full run of the same graphs, key by key, by value; the \
             element decisions of both, apart"
)]
struct SpaceCli {
    /// The full run's records (a records file or a directory of them).
    #[arg(long)]
    full: PathBuf,
    /// The four-dimensional run's records (`renormalize --external-space four-dimensional`).
    #[arg(long)]
    four: PathBuf,
    /// The model both runs were made with.
    #[arg(long)]
    model: PathBuf,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    tool_commit: String,
}

/// The sample's command line (`gammaloop-compare-records join-sample ...`).
#[derive(Parser)]
#[command(name = "gammaloop-compare-records join-sample", about = "The drawn sample of two campaigns, by value")]
struct SampleCli {
    /// The drawn pairs: class, ID on campaign A's model, ID on the final model, separated by tabs.
    #[arg(long)]
    pairs: PathBuf,
    /// The folder of the graph files that the draw wrote.
    #[arg(long)]
    dots: PathBuf,
    /// The document of the computation on the final model.
    #[arg(long)]
    computation: PathBuf,
    /// Campaign A's records.
    #[arg(long)]
    records_a: PathBuf,
    /// The records of the drawn graphs on the final model.
    #[arg(long)]
    records_final: PathBuf,
    /// The final model.
    #[arg(long)]
    model_final: PathBuf,
    /// The new file the comparison is written to.
    #[arg(long)]
    out: PathBuf,
    /// The build's commit.
    #[arg(long)]
    tool_commit: String,
}

fn join_sample_main() -> i32 {
    use feynkit_renorm::campaign_join::sample::PairOutcome;
    use gammaloop_api::commands::compare_records::join_sample::{compare_sample, Inputs};
    use std::io::Write;
    let cli = SampleCli::parse_from(std::env::args().skip(1));
    let run = || -> eyre::Result<bool> {
        if cli.out.symlink_metadata().is_ok() {
            eyre::bail!("OutputExists: {}", cli.out.display());
        }
        gammalooprs::initialisation::initialise().map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
        let doc = compare_sample(&Inputs {
            pairs: cli.pairs.clone(),
            dots: cli.dots.clone(),
            computation: cli.computation.clone(),
            records_a: cli.records_a.clone(),
            records_final: cli.records_final.clone(),
            model_final: cli.model_final.clone(),
            tool_commit: cli.tool_commit.clone(),
        })?;
        let text = serde_json::to_string_pretty(&doc)? + "\n";
        let mut file = std::fs::File::create_new(&cli.out)?;
        file.write_all(text.as_bytes())?;
        file.sync_all()?;
        // the file is written: a line that cannot be printed changes nothing, the exit code says the result
        let mut out = std::io::stdout();
        let count = |o: PairOutcome| doc.pairs.iter().filter(|p| p.outcome == o).count();
        let (equal, zero) = (count(PairOutcome::Equal), count(PairOutcome::EqualZero));
        let other = count(PairOutcome::EqualOtherCount);
        for c in &doc.other_counts {
            let _ = writeln!(out, "join sample: another count: {} {} {}: {} and {}", c.class, c.a, c.final_model, c.harmless_a, c.harmless_final);
        }
        // last, so that the last line has the number
        let _ = writeln!(
            out,
            "join sample: {} pairs: {equal} equal, {zero} equal and zero, {other} equal by value with another count of harmless open contractions, {} different, {} undecided",
            doc.pairs.len(),
            count(PairOutcome::Different),
            count(PairOutcome::Undecided)
        );
        Ok(equal + zero + other == doc.pairs.len())
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            let _ = writeln!(std::io::stderr(), "gammaloop-compare-records join-sample: {error:#}");
            2
        }
    }
}

fn external_space_main() -> i32 {
    use gammaloop_api::commands::compare_records::external_space;
    let cli = SpaceCli::parse_from(std::env::args().skip(1));
    let run = || -> eyre::Result<bool> {
        gammalooprs::initialisation::initialise().map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
        let outcome = external_space::compare_spaces(&external_space::Inputs {
            full: cli.full.clone(),
            four: cli.four.clone(),
            model: cli.model.clone(),
            tool_commit: cli.tool_commit.clone(),
        })?;
        std::fs::create_dir_all(&cli.out)?;
        std::fs::write(
            cli.out.join("external_space.json"),
            serde_json::to_string_pretty(&outcome.document)? + "\n",
        )?;
        let d = &outcome.document;
        println!("external-space parity: {}", d["status"]);
        println!("  graph keys: {} {}", d["graph_keys"]["status"], d["graph_keys"]["counts"]);
        println!("  element checks: {} {}", d["element_checks"]["status"], d["element_checks"]["counts"]);
        for graph in d["graphs"].as_array().into_iter().flatten() {
            for difference in graph["element_checks"]["differences"].as_array().into_iter().flatten() {
                println!("  element-check difference: graph {}: {}", graph["id"], difference.as_str().unwrap_or("?"));
            }
        }
        Ok(outcome.pass)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records external-space: {error:#}");
            2
        }
    }
}

/// The command line of `gammaloop-compare-records same-graph ...`.
#[derive(Parser)]
#[command(
    name = "gammaloop-compare-records same-graph",
    about = "Two direct runs of the same graphs on one model file, by bytes, else the elements' values by value"
)]
struct SameGraphCli {
    /// The records of one run (a records file or a directory of them).
    #[arg(long)]
    reference: PathBuf,
    /// The records of the other run.
    #[arg(long)]
    own: PathBuf,
    /// The planned graphs, one id in each line: the graphs of the two sides together must be exactly these.
    #[arg(long)]
    planned: PathBuf,
    /// The model both runs were made with.
    #[arg(long)]
    model: PathBuf,
    /// The document, a new file.
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    tool_commit: String,
    /// A top-level field that the build of `own` writes and that of `reference` does not know (may be given again).
    #[arg(long = "new-field")]
    new_fields: Vec<String>,
}

fn same_graph_main() -> i32 {
    use gammaloop_api::commands::compare_records::same_graph;
    let cli = SameGraphCli::parse_from(std::env::args().skip(1));
    let run = || -> eyre::Result<bool> {
        gammalooprs::initialisation::initialise().map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
        let inputs = same_graph::Inputs {
            reference: cli.reference.clone(),
            own: cli.own.clone(),
            planned: cli.planned.clone(),
            model: cli.model.clone(),
            tool_commit: cli.tool_commit.clone(),
            new_fields: cli.new_fields.clone(),
        };
        let outcome = same_graph::compare_into(&inputs, &cli.out)?;
        let d = &outcome.document;
        let listed = |name: &str| d[name].as_array().map_or(0, Vec::len);
        println!(
            "same graphs: pass {}, compared {}, {}, account {}, not ok on one side at least {}, keys on one side only {}, new fields {}",
            outcome.pass,
            d["compared"],
            d["counts"],
            d["account"],
            listed("not_ok"),
            listed("keys_on_one_side"),
            d["new_fields"].as_object().map_or_else(String::new, |f| f.iter().map(|(n, v)| format!("{n} in {} ", v["graphs"])).collect())
        );
        for graph in outcome.document["graphs"].as_array().into_iter().flatten() {
            if graph["result"] != "equal_bytes" {
                println!("  {} {} account {} undecided {} differences {}", graph["id"], graph["result"], graph["account"], graph["undecided"], graph["differences"]);
            }
        }
        Ok(outcome.pass)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records same-graph: {error:#}");
            2
        }
    }
}

/// The command line of `gammaloop-compare-records acceptance ...`.
#[derive(Parser)]
#[command(
    name = "gammaloop-compare-records acceptance",
    about = "A packed run over a sample against the single runs of the accepted engine: one verdict, one table"
)]
struct AcceptanceCli {
    /// The accepted runs: <graph>/records.jsonl with its journal and eng.log.
    #[arg(long)]
    reference: PathBuf,
    /// The packed run.
    #[arg(long)]
    run: PathBuf,
    /// The run's packed index.
    #[arg(long)]
    index: PathBuf,
    #[arg(long)]
    model: PathBuf,
    /// The differences that are meant: lines graph TAB field TAB reason.
    #[arg(long)]
    meant: Option<PathBuf>,
    /// The new folder of the verdict.
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    tool_commit: String,
}

fn acceptance_main() -> i32 {
    use gammaloop_api::commands::compare_records::acceptance;
    let cli = AcceptanceCli::parse_from(std::env::args().skip(1));
    let run = || -> eyre::Result<bool> {
        gammalooprs::initialisation::initialise().map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
        std::fs::create_dir(&cli.out).map_err(|e| eyre::eyre!("the new folder {}: {e}", cli.out.display()))?;
        let outcome = acceptance::accept(&acceptance::Inputs {
            reference: cli.reference.clone(),
            run: cli.run.clone(),
            index: cli.index.clone(),
            model: cli.model.clone(),
            meant: cli.meant.clone(),
            tool_commit: cli.tool_commit.clone(),
        })?;
        std::fs::write(cli.out.join("verdict.json"), serde_json::to_string_pretty(&outcome.document)? + "\n")?;
        std::fs::write(cli.out.join("table.tsv"), &outcome.table)?;
        println!("acceptance: pass {}, {}; against: {}", outcome.pass, outcome.document["counts"], outcome.document["against"]);
        Ok(outcome.pass)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records acceptance: {error:#}");
            2
        }
    }
}

/// The file names the tool writes into `--out`.
const COMPARISON: &str = "comparison.json";
const RECORDS: &str = "campaign_records_in_new_form.jsonl";
const GROUP: &str = "campaign_group_in_new_form.json";

#[derive(Parser)]
#[command(
    about = "Compare the BMHV forest's records with older records by value, graphs matched by content"
)]
struct Cli {
    /// Group-only mode: compare --new-group with this group record (no graph matching; --new-model is the model).
    #[arg(long)]
    old_group: Option<PathBuf>,
    #[arg(long, required_unless_present = "old_group")]
    new_records: Option<PathBuf>,
    #[arg(long)]
    new_group: PathBuf,
    #[arg(long, required_unless_present = "old_group")]
    new_dots: Option<PathBuf>,
    #[arg(long)]
    new_model: PathBuf,
    #[arg(long, required_unless_present = "old_group")]
    old_records: Option<PathBuf>,
    #[arg(long, required_unless_present = "old_group")]
    old_dots: Option<PathBuf>,
    #[arg(long, required_unless_present = "old_group")]
    old_model: Option<PathBuf>,
    /// The rule mapping old -> new (required unless --same-form).
    #[arg(long, required_unless_present_any = ["same_form", "old_group", "labels_to_one"])]
    mapping: Option<PathBuf>,
    /// Both sides in the engine's key form of the same model: no conversion, no mapping (new against new).
    #[arg(long, default_value_t = false)]
    same_form: bool,
    /// The old records carry occurrence labels (rung P): label check, labels set to 1 and `occurrence_labels`
    /// removed before anything is summed; models of different bytes; rules paired by name (no --mapping).
    #[arg(long, default_value_t = false)]
    labels_to_one: bool,
    #[arg(long)]
    out: PathBuf,
    #[arg(long)]
    tool_commit: String,
}

fn decide_flagged(args: &[String]) -> eyre::Result<bool> {
    let value = |flag: &str| -> eyre::Result<PathBuf> {
        let at = args
            .iter()
            .position(|a| a == flag)
            .ok_or_else(|| eyre::eyre!("{flag} is required"))?;
        args.get(at + 1)
            .map(PathBuf::from)
            .ok_or_else(|| eyre::eyre!("{flag} needs a value"))
    };
    let (records, model, out) = (
        value("--decide-flagged-records")?,
        value("--model")?,
        value("--out")?,
    );
    gammalooprs::initialisation::initialise()
        .map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
    let model = gammaloop_api::commands::compare_records::load_model(&model)?;
    let records = gammaloop_api::commands::compare_records::read_records(&records)?;
    let settings = gammaloop_api::commands::compare_records::bmhv_settings();
    let decided = gammaloop_api::commands::compare_records::decide_flagged_records(
        &settings, &model, &records,
    )?;
    let mut text = String::new();
    for line in &decided {
        text.push_str(&serde_json::to_string(line)?);
        text.push('\n');
    }
    std::fs::write(&out, text)?;
    let clean = decided.iter().filter(|d| d["clean_after"] == true).count();
    println!(
        "flagged records: {}, clean after the exact reduction: {clean}",
        decided.len()
    );
    Ok(clean == decided.len())
}

/// `gammaloop-compare-records trace-counts --arm NAME:TRACE:DOTS:MODEL[:RECORDS] ... --reference NAME
/// [--equal NAME ...] --rule RULE ... --out FILE`: rung P's cost test
/// (`gammaloop_api::commands::compare_records::trace_counts`). Exit 0: every `--equal` arm has the reference's counts
/// on every labelled graph; 1: a difference; 2: an error.
fn trace_counts_main(args: &[String]) -> i32 {
    use gammaloop_api::commands::compare_records::{trace_counts, TraceArm};
    let run = || -> eyre::Result<bool> {
        let mut arms = Vec::new();
        let (mut reference, mut out) = (None, None);
        let (mut equal, mut rules) = (Vec::new(), Vec::new());
        let mut i = 0;
        while i < args.len() {
            let v = args
                .get(i + 1)
                .ok_or_else(|| eyre::eyre!("{} needs a value", args[i]))?
                .clone();
            match args[i].as_str() {
                "--arm" => {
                    let p: Vec<&str> = v.split(':').collect();
                    if !(4..=5).contains(&p.len()) {
                        return Err(eyre::eyre!("--arm NAME:TRACE:DOTS:MODEL[:RECORDS], not {v}"));
                    }
                    arms.push(TraceArm {
                        name: p[0].into(),
                        trace: p[1].into(),
                        dots: p[2].into(),
                        model: p[3].into(),
                        records: p.get(4).map(PathBuf::from),
                    });
                }
                "--reference" => reference = Some(v),
                "--equal" => equal.push(v),
                "--rule" => rules.push(v),
                "--out" => out = Some(PathBuf::from(v)),
                other => return Err(eyre::eyre!("unknown argument {other}")),
            }
            i += 2;
        }
        let reference = reference.ok_or_else(|| eyre::eyre!("--reference is required"))?;
        let out = out.ok_or_else(|| eyre::eyre!("--out is required"))?;
        let (doc, pass) = trace_counts(&arms, &reference, &equal, &rules)?;
        std::fs::write(&out, serde_json::to_string_pretty(&doc)? + "\n")?;
        println!(
            "trace-counts: {} labelled graphs, {} with differences in the equal arms, pass {pass}; totals {}",
            doc["labelled_graphs"], doc["graphs_with_differences_in_equal_arms"], doc["totals"]
        );
        Ok(pass)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records trace-counts: {error:#}");
            2
        }
    }
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("rigid-su2") {
        std::process::exit(rigid_su2_main());
    }
    if std::env::args().nth(1).as_deref() == Some("external-space") {
        std::process::exit(external_space_main());
    }
    if std::env::args().nth(1).as_deref() == Some("join-sample") {
        std::process::exit(join_sample_main());
    }
    if std::env::args().nth(1).as_deref() == Some("same-graph") {
        std::process::exit(same_graph_main());
    }
    if std::env::args().nth(1).as_deref() == Some("acceptance") {
        std::process::exit(acceptance_main());
    }
    if std::env::args().nth(1).as_deref() == Some("run-check") {
        let args: Vec<String> = std::env::args().skip(2).collect();
        std::process::exit(run_check_main(&args));
    }
    if std::env::args().nth(1).as_deref() == Some("trace-counts") {
        let args: Vec<String> = std::env::args().skip(2).collect();
        std::process::exit(trace_counts_main(&args));
    }
    let args: Vec<String> = std::env::args().collect();
    if args.iter().any(|a| a == "--decide-flagged-records") {
        std::process::exit(match decide_flagged(&args) {
            Ok(true) => 0,
            Ok(false) => 1,
            Err(error) => {
                eprintln!("gammaloop-compare-records: {error:#}");
                2
            }
        });
    }
    let cli = Cli::parse();
    let run = || -> eyre::Result<(bool, bool)> {
        gammalooprs::initialisation::initialise()
            .map_err(|e| eyre::eyre!("initialising GammaLoop: {e}"))?;
        if let Some(old) = &cli.old_group {
            let read = |p: &PathBuf| -> eyre::Result<serde_json::Value> {
                Ok(serde_json::from_str(&std::fs::read_to_string(p)?)?)
            };
            let (doc, clean) = gammaloop_api::commands::compare_records::compare_group_records(
                &cli.new_model,
                &read(&cli.new_group)?,
                &read(old)?,
                &cli.tool_commit,
            )?;
            std::fs::create_dir_all(&cli.out)?;
            std::fs::write(
                cli.out.join(COMPARISON),
                serde_json::to_string_pretty(&doc)? + "\n",
            )?;
            println!(
                "group: {} (legs equal {}, new keys {}, new is zero {})",
                doc["status"], doc["legs_equal"], doc["new_keys"], doc["new_is_zero"]
            );
            return Ok((clean, clean));
        }
        let outcome = compare(&Inputs {
            new_records: cli.new_records.clone().unwrap_or_default(),
            new_group: cli.new_group.clone(),
            new_dots: cli.new_dots.clone().unwrap_or_default(),
            new_model: cli.new_model.clone(),
            old_records: cli.old_records.clone().unwrap_or_default(),
            old_dots: cli.old_dots.clone().unwrap_or_default(),
            old_model: cli.old_model.clone().unwrap_or_default(),
            mapping: cli.mapping.clone().unwrap_or_default(),
            same_form: cli.same_form,
            labels_to_one: cli.labels_to_one,
            tool_commit: cli.tool_commit.clone(),
        })?;
        write_outcome(&outcome, &cli.out, COMPARISON, RECORDS, GROUP)?;
        println!("{}", serde_json::to_string(&outcome.comparison["counts"])?);
        println!("group: {}", outcome.comparison["group"]["status"]);
        println!("status: {}", outcome.comparison["status"]);
        Ok((outcome.clean, outcome.equal_by_value))
    };
    std::process::exit(match run() {
        Ok((true, _)) => 0,
        Ok((false, true)) => 3,
        Ok((false, false)) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records: {error:#}");
            2
        }
    });
}

/// `gammaloop-compare-records run-check --records R --log L [--reference-log L0] --out FILE`: the check of one
/// engine run (`gammaloop_api::commands::compare_records::run_check`). Exit 0 pass, 1 fail, 2 error.
fn run_check_main(args: &[String]) -> i32 {
    let value = |flag: &str| -> Option<PathBuf> {
        args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).map(PathBuf::from)
    };
    let run = || -> eyre::Result<bool> {
        let records = value("--records").ok_or_else(|| eyre::eyre!("--records is required"))?;
        let log = value("--log").ok_or_else(|| eyre::eyre!("--log is required"))?;
        let out = value("--out").ok_or_else(|| eyre::eyre!("--out is required"))?;
        let reference = value("--reference-log");
        let (doc, pass) = gammaloop_api::commands::compare_records::run_check(&records, &log, reference.as_deref())?;
        std::fs::write(&out, serde_json::to_string_pretty(&doc)? + "\n")?;
        println!(
            "run-check: {} records, not ok {}, failed {}, refused {}, warning kinds {} ({} absent from the reference), pass {pass}",
            doc["records"],
            doc["not_ok"].as_array().map_or(0, |a| a.len()),
            doc["failed"],
            doc["refused"],
            doc["warning_kinds"].as_object().map_or(0, |o| o.len()),
            doc["warning_kinds_absent_from_reference"].as_array().map_or(0, |a| a.len())
        );
        Ok(pass)
    };
    match run() {
        Ok(true) => 0,
        Ok(false) => 1,
        Err(error) => {
            eprintln!("gammaloop-compare-records run-check: {error:#}");
            2
        }
    }
}
