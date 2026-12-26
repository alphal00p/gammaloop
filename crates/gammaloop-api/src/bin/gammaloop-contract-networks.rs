//! `gammaloop-contract-networks`: step (2) of the multiplet class sum (`gammaloop_api::commands::contract_networks`).
//!
//! ```text
//! gammaloop-contract-networks contract --model M --class C --dots DIR --records R --networks DIR --out contracted.jsonl
//!                                      --tool-commit HASH [--second-verdicts PATH --second-verdicts-sha256 HEX
//!                                      --engine-model-sha256 HEX | --gate-verdict verdict.json --gate-verdict-sha256 HEX]
//! gammaloop-contract-networks class-sum --model M --class C --order N --contracted F [--contracted F]...
//!                                       --networks DIR --engine-commit HASH --tool-commit HASH [--row-form X]
//!                                       (--graphs FILE [--chunk] | GATE) --out class_record.json
//! gammaloop-contract-networks check --model M --class C --records R --networks DIR --contracted F
//!                                   [--flavour-values FILE --flavour-values-sha256 HEX] [--plant contracted-sign|raw-term]
//! gammaloop-contract-networks check-class --model M --class C --order N --networks DIR --contracted F [--contracted F]...
//!                                         --class-record class_record.json GATE
//!                                         [--flavour-values FILE --flavour-values-sha256 HEX]... --out contraction_check.json
//! GATE: --gate-verdict verdict.json --gate-verdict-sha256 HEX --reconciliation reconciliation.json
//!       --reconciliation-sha256 HEX
//! ```
//!
//! With GATE, `class-sum` sums a class of a campaign: the lines of exactly the raw records in the packs that the end
//! gate let pass, one for every graph of the class; the header states the verdict, the lists and the records, and no
//! value depends on them. `check-class`, after it, compares the same lines with those raw records as `check` does and
//! writes the outcome; exit 0, 1 and 2 as `check`, and exit 1 writes it too
//! (`gammaloop_api::commands::contract_networks::gated`).
//!
//! `check` compares contracted lines with their raw records at every component, with numbers for the generation
//! dimension (`gammaloop_api::commands::contract_networks::check`). Exit 0: no mismatch; 1: a mismatch, or a raw record
//! without its contracted line; 2: an error.
//!
//! `contract` exit 0: every graph of the DOTs contracted; 1: a graph refused (each named on stderr) or without an `ok`
//! record; 2: an error. Exit 1 writes the lines of the graphs contracted, an empty file when there is none; a DIRECT
//! chunk names the others, with their reasons, in `<out without .jsonl>.refused.jsonl` beside it, a file that is empty
//! when there is none, and removes the files of an earlier call; a TAGGED chunk writes no list; the scheme is the one
//! the records files' journals declare in their `begin` lines, read before any record: a journal without a readable
//! `begin` line (`REFUSED SchemeUndeclared`), files of two methods (`REFUSED MixedSchemeLoad`), a direct run not proven
//! complete (`REFUSED DirectRunNotFinished`) and a record that contradicts its journal (`REFUSED SchemeContradiction`)
//! exit 2. `class-sum` exit 0: the class record written (strict format read back); 2: an error. A direct class's
//! `class-sum` sums the class's whole step-1 roster; `--chunk` sums one chunk and writes the constant `partial`, which
//! no final reader takes. Either sum takes the graphs that `--graphs` names, one id a line, or GATE, each exactly once,
//! and refuses a contracted file without its list of refusals and a refused graph that no other file holds
//! (`gammaloop_api::commands::contract_networks::members`, exit 2).
//!
//! The tool commit written (contracted lines, the class header) is this binary's BUILD identity
//! (`feynkit_renorm::build_identity`); `--tool-commit` must be it (or a prefix of at least 7 characters), else
//! `REFUSED [ToolCommitNotTheBuild]`, exit 2. `class-sum` refuses a contracted line whose engine build
//! (`gammaloop_id`) is not `--engine-commit` (`REFUSED [ForeignEngineBuild]`, exit 2).
//!
//! `contract` refuses a direct record with a logarithm or an auxiliary mass in a pole key (`flagged_pole_key`, always),
//! with another raised flag that no retained group of the record explains (`flag_without_retained_group`) and with
//! flags that do not read (`own_flags_malformed`): `gammaloop_api::commands::contract_networks::own_flags`.
//!
//! `contract --second-verdicts PATH --second-verdicts-sha256 HEX` (always both or neither, else exit
//! 2) reads the second decider's side file once (its sha256, its header, the decider's sha256 compiled into this build;
//! `REFUSED [second_verdicts]`, exit 2) and contracts a graph whose direct constant is unresolved on THE erasure's copy
//! of its record when both deciders erase every retained group, the record's own and its coloured elements', the latter
//! also where the record has none of its own (`gammaloop_api::commands::contract_networks::erasure`); otherwise the
//! refusal `direct_flagged_constant` as before, the erasure's reason appended. Without them every byte of behaviour is
//! unchanged. With them, `--engine-model-sha256 HEX` too (all three or none, else exit 2): the sha256 of the model file
//! the run's ENGINE loaded (run control's frozen `model_sha256`); the model of the record-level rule is loaded as the
//! engine loads it and bound by it (`erasure::engine_model`; `REFUSED [engine_model]`, exit 2).
//!
//! `contract --gate-verdict verdict.json --gate-verdict-sha256 HEX` takes both programs' words on the retained groups
//! of a class of a campaign from the table of the gate that let it pass
//! (`gammaloop_api::commands::contract_networks::held`), at a coloured element also the zero by its momentum
//! conservation; the verdict names the engine's model file. `class-sum` and `check-class` under a gate take no line
//! whose groups were erased by other words (`REFUSED [OtherGate]`, exit 2).

use std::path::PathBuf;

use clap::{Parser, Subcommand};
use gammaloop_api::commands::contract_networks::check::{
    CheckInputs, CheckOutcome, ClassCheckInputs, Plant, check, check_class,
};
use gammaloop_api::commands::contract_networks::closed::Counts;
use gammaloop_api::commands::contract_networks::erasure::{SecondVerdicts, Source};
use gammaloop_api::commands::contract_networks::gated::GateFiles;
use gammaloop_api::commands::contract_networks::held::HeldGroups;
use gammaloop_api::commands::contract_networks::{
    ClassSumInputs, ContractInputs, ContractOutcome, Expected, class_sum, contract_with,
};

#[derive(Parser)]
#[command(name = "gammaloop-contract-networks", about = "Step (2) of the multiplet class sum")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

/// What the end gate of a campaign and its reconciliation said, each by its digest: all four or none.
#[derive(clap::Args)]
#[group(requires_all = ["gate_verdict", "gate_verdict_sha256", "reconciliation", "reconciliation_sha256"])]
struct Gate {
    /// The gate's verdict.json, in its folder.
    #[arg(long, required = false, value_name = "FILE")]
    gate_verdict: PathBuf,
    #[arg(long, required = false, value_name = "HEX")]
    gate_verdict_sha256: String,
    /// The reconciliation.json of that verdict.
    #[arg(long, required = false, value_name = "FILE")]
    reconciliation: PathBuf,
    #[arg(long, required = false, value_name = "HEX")]
    reconciliation_sha256: String,
}

impl From<Gate> for GateFiles {
    fn from(gate: Gate) -> Self {
        GateFiles {
            verdict: (gate.gate_verdict, gate.gate_verdict_sha256),
            reconciliation: (gate.reconciliation, gate.reconciliation_sha256),
        }
    }
}

#[derive(Subcommand)]
enum Command {
    /// Raw records of a chunk -> contracted records, after the integrity check.
    Contract {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        dots: PathBuf,
        #[arg(long)]
        records: PathBuf,
        #[arg(long)]
        networks: PathBuf,
        #[arg(long)]
        out: PathBuf,
        #[arg(long)]
        tool_commit: String,
        /// The second decider's side file (with --second-verdicts-sha256).
        #[arg(long, requires = "second_verdicts_sha256")]
        second_verdicts: Option<PathBuf>,
        /// The sha256 of the side file (with --second-verdicts).
        #[arg(long, requires = "second_verdicts")]
        second_verdicts_sha256: Option<String>,
        /// The sha256 of the model file the run's engine loaded (with --second-verdicts).
        #[arg(long, requires = "second_verdicts")]
        engine_model_sha256: Option<String>,
        /// The verdict.json, in its folder, of the gate that let the class pass (with --gate-verdict-sha256).
        #[arg(long, requires = "gate_verdict_sha256", conflicts_with = "second_verdicts")]
        gate_verdict: Option<PathBuf>,
        #[arg(long, requires = "gate_verdict", value_name = "HEX")]
        gate_verdict_sha256: Option<String>,
    },
    /// Contracted records of a class -> the class record (group_sum per invariant).
    ClassSum {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        order: i64,
        #[arg(long, required = true)]
        contracted: Vec<PathBuf>,
        #[arg(long)]
        networks: PathBuf,
        #[arg(long)]
        engine_commit: String,
        #[arg(long)]
        tool_commit: String,
        #[arg(long)]
        row_form: Option<String>,
        /// The graphs to sum, one id a line: those of the class, or with --chunk those of the chunk.
        #[arg(long, value_name = "FILE")]
        graphs: Option<PathBuf>,
        /// A sum over one chunk's contracted lines (a direct class only): no roster check, the constant `partial`.
        #[arg(long, conflicts_with = "Gate")]
        chunk: bool,
        #[command(flatten)]
        gate: Option<Gate>,
        #[arg(long)]
        out: PathBuf,
    },
    /// The numeric check of the contraction: raw records against contracted lines at every component.
    Check {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        records: PathBuf,
        #[arg(long)]
        networks: PathBuf,
        #[arg(long)]
        contracted: PathBuf,
        /// The value set of a model with a flavour group: a generation dimension and the Yukawa tables.
        #[arg(long, requires = "flavour_values_sha256")]
        flavour_values: Option<PathBuf>,
        #[arg(long, requires = "flavour_values")]
        flavour_values_sha256: Option<String>,
        /// A planted difference: the check must find it.
        #[arg(long)]
        plant: Option<Plant>,
    },
    /// The numeric check of a whole class that passed the gate, against the raw records in its packs.
    CheckClass {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        order: i64,
        #[arg(long)]
        networks: PathBuf,
        /// All contracted files of the class, those of the class sum.
        #[arg(long, required = true)]
        contracted: Vec<PathBuf>,
        /// The class record that class-sum wrote from them.
        #[arg(long)]
        class_record: PathBuf,
        #[command(flatten)]
        gate: Gate,
        /// A value set, as for `check`; more than one: each is compared in full.
        #[arg(long)]
        flavour_values: Vec<PathBuf>,
        /// The sha256 of each value set, in the same order.
        #[arg(long)]
        flavour_values_sha256: Vec<String>,
        /// The document of the outcome, contraction_check.json.
        #[arg(long)]
        out: PathBuf,
    },
}

/// The outcome of a check, in one line and what follows it.
fn say(class: &str, o: &CheckOutcome) {
    println!(
        "class {class}: contraction check under {}: {} graphs, {} keys, {} identities, {} mismatches, \
         {} component evaluations in the primes {:?}, tables sha256 {}{}",
        o.numeric,
        o.graphs,
        o.keys,
        o.identities,
        o.mismatches,
        o.evaluations,
        o.primes,
        o.tables_sha256,
        o.first_mismatch.as_ref().map(|d| format!("; first: {d}")).unwrap_or_default()
    );
    if !o.reach.is_empty() {
        println!("the highest powers of the generation dimension: {}", o.reach);
    }
    if o.erased_groups > 0 {
        println!("{} groups of the records themselves, erased by both deciders, taken from the raw side", o.erased_groups);
    }
    for g in &o.not_contracted {
        println!("graph {g}: a raw record without a contracted line (not compared)");
    }
}

/// The contraction with the words on retained groups from the second decider's side file `side` (its path and sha256,
/// and the sha256 of the engine's model file), from the gate `gate` of the class, or from nowhere.
fn contracted(
    inputs: &ContractInputs,
    side: (Option<PathBuf>, Option<String>, Option<String>),
    gate: Option<(PathBuf, String)>,
) -> eyre::Result<ContractOutcome> {
    match (side, gate) {
        ((None, None, None), None) => contract_with(inputs, None),
        ((None, None, None), Some(verdict)) => {
            let held = HeldGroups::read(&verdict, &inputs.class)?;
            contract_with(inputs, Some(Source::Gate(&held)))
        }
        ((Some(path), Some(sha256), Some(model_sha256)), None) => {
            let verdicts = SecondVerdicts::read(&path, &sha256)?;
            contract_with(inputs, Some(Source::Side(&verdicts, &model_sha256)))
        }
        _ => Err(eyre::eyre!(
            "--second-verdicts, --second-verdicts-sha256 and --engine-model-sha256 go together (all or none), and not with \
             --gate-verdict"
        )),
    }
}

fn main() {
    let cli = Cli::parse();
    let code = match cli.command {
        Command::Contract {
            model,
            class,
            dots,
            records,
            networks,
            out,
            tool_commit,
            second_verdicts,
            second_verdicts_sha256,
            engine_model_sha256,
            gate_verdict,
            gate_verdict_sha256,
        } => {
            let inputs = ContractInputs { model, class, dots, records, networks, out, tool_commit };
            let side = (second_verdicts, second_verdicts_sha256, engine_model_sha256);
            match contracted(&inputs, side, gate_verdict.zip(gate_verdict_sha256)) {
                Ok(o) => {
                    for r in &o.refused {
                        eprintln!("{r}");
                    }
                    for g in &o.not_ok {
                        eprintln!("graph {g}: no ok record (not contracted)");
                    }
                    println!("{}", Counts::of(&o.closed));
                    println!(
                        "contracted {} graphs, {} refused, {} without an ok record",
                        o.contracted,
                        o.refused.len(),
                        o.not_ok.len()
                    );
                    i32::from(!(o.refused.is_empty() && o.not_ok.is_empty()))
                }
                Err(e) => {
                    eprintln!("gammaloop-contract-networks: {e:#}");
                    2
                }
            }
        }
        Command::ClassSum {
            model,
            class,
            order,
            contracted,
            networks,
            engine_commit,
            tool_commit,
            row_form,
            graphs,
            chunk,
            gate,
            out,
        } => {
            let expected = match (graphs, gate) {
                (Some(list), None) => Ok(Expected::List(list)),
                (None, Some(gate)) => Ok(Expected::Gate(gate.into())),
                _ => Err(eyre::eyre!("the graphs to sum are named by --graphs or by the verdict of a gate, one of the two")),
            };
            let sum = expected.and_then(|expected| {
                class_sum(&ClassSumInputs {
                    model,
                    class,
                    order,
                    contracted,
                    networks,
                    engine_commit,
                    tool_commit,
                    row_form,
                    out: out.clone(),
                    chunk,
                    expected,
                })
            });
            match sum {
                Ok(r) => {
                    println!("{}", r.closed());
                    println!(
                        "class record {}: {} graphs, {} keys, basis {} ({} elements) -> {}",
                        r.header.class,
                        r.graphs.len(),
                        r.keys.len(),
                        r.basis.id,
                        r.basis.elements.len(),
                        out.display()
                    );
                    0
                }
                Err(e) => {
                    eprintln!("gammaloop-contract-networks: {e:#}");
                    2
                }
            }
        }
        Command::Check {
            model,
            class,
            records,
            networks,
            contracted,
            flavour_values,
            flavour_values_sha256,
            plant,
        } => {
            let values = flavour_values.zip(flavour_values_sha256);
            match check(&CheckInputs { model, class: class.clone(), records, networks, contracted, values, plant }) {
                Ok(o) => {
                    if let Some(plant) = plant {
                        println!("PLANT {plant:?} (a test of the check)");
                    }
                    say(&class, &o);
                    i32::from(o.mismatches > 0 || !o.not_contracted.is_empty())
                }
                Err(e) => {
                    eprintln!("gammaloop-contract-networks: {e:#}");
                    2
                }
            }
        }
        Command::CheckClass {
            model,
            class,
            order,
            networks,
            contracted,
            class_record,
            gate,
            flavour_values,
            flavour_values_sha256,
            out,
        } => {
            let result = if flavour_values.len() == flavour_values_sha256.len() {
                let values = flavour_values.into_iter().zip(flavour_values_sha256).collect();
                let gate = gate.into();
                check_class(&ClassCheckInputs {
                    model,
                    class: class.clone(),
                    order,
                    networks,
                    contracted,
                    gate,
                    class_record,
                    values,
                    out: out.clone(),
                })
            } else {
                Err(eyre::eyre!("one --flavour-values-sha256 for every --flavour-values"))
            };
            match result {
                Ok((document, outcomes)) => {
                    for outcome in &outcomes {
                        say(&class, outcome);
                    }
                    println!("{} packs, {} mismatches in all -> {}", document.packs, document.mismatches, out.display());
                    i32::from(document.mismatches > 0 || !document.not_contracted.is_empty())
                }
                Err(e) => {
                    eprintln!("gammaloop-contract-networks: {e:#}");
                    2
                }
            }
        }
    };
    std::process::exit(code);
}
