//! `gammaloop-mu-compare`: the multiplet formulation against the component route, by value
//! (`gammaloop_api::commands::mu_compare`).
//!
//! ```text
//! gammaloop-mu-compare compare --class-record F --model M --component-model MJ --component-dots DIR --component-eng DIR
//!                              [--native-colour G] [--contracted F].. [--multiplet-dots DIR] [--members] [--pair-content]
//!                              [--plant remap_eliminated] --out REPORT
//! gammaloop-mu-compare bose    --class-record F --model M [--plant remap_eliminated] --out REPORT
//! gammaloop-mu-compare d3      --model M --class C --dots DIR --networks DIR [--contracted F]..
//!                              [--plant self_summed|tensor_removed|legs_exchanged --plant-graph ID [--plant-legs 1,2]]
//!                              --out REPORT
//! gammaloop-mu-compare plant-sign   --contracted F --graph ID --out F2
//! gammaloop-mu-compare plant-swap   --class-record F --a J --b K --out F2
//! gammaloop-mu-compare plant-splice --networks DIR --planted DIR --class C --out DIR2
//! ```
//!
//! Exit status: 0 equal (compare), symmetric (bose), equal (d3), written (plants); 1 a difference (its location in the
//! report and on stdout); 2 an error or a refusal by name (`REFUSED [<name>] ...` on stderr).

use std::path::PathBuf;

use clap::{Parser, Subcommand};
use gammaloop_api::commands::mu_compare::{
    CompareInputs, D3Plant, Plant, bose, compare, d3, plant_sign, plant_splice, plant_swap,
};

#[derive(Parser)]
#[command(name = "gammaloop-mu-compare", about = "The multiplet formulation against the component route, by value")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// A class record against the component route: per tuple, per graph, located.
    Compare {
        #[arg(long)]
        class_record: PathBuf,
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        component_model: PathBuf,
        #[arg(long)]
        component_dots: PathBuf,
        #[arg(long)]
        component_eng: PathBuf,
        #[arg(long)]
        native_colour: Option<String>,
        #[arg(long)]
        contracted: Vec<PathBuf>,
        #[arg(long)]
        multiplet_dots: Option<PathBuf>,
        #[arg(long)]
        members: bool,
        #[arg(long)]
        pair_content: bool,
        #[arg(long, default_value = "none")]
        plant: String,
        #[arg(long)]
        out: PathBuf,
    },
    /// The Bose symmetry of a class record (keys relabelled, coordinates through the permuted basis).
    Bose {
        #[arg(long)]
        class_record: PathBuf,
        #[arg(long)]
        model: PathBuf,
        #[arg(long, default_value = "none")]
        plant: String,
        #[arg(long)]
        out: PathBuf,
    },
    /// The networks of the DOT-only output and of contracted records against the graphs and the model.
    D3 {
        #[arg(long)]
        model: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        dots: PathBuf,
        #[arg(long)]
        networks: PathBuf,
        #[arg(long)]
        contracted: Vec<PathBuf>,
        #[arg(long)]
        plant: Option<String>,
        #[arg(long)]
        plant_graph: Option<String>,
        #[arg(long, default_value = "1,2")]
        plant_legs: String,
        #[arg(long)]
        out: PathBuf,
    },
    /// PLANT: one graph's contracted values negated.
    PlantSign {
        #[arg(long)]
        contracted: PathBuf,
        #[arg(long)]
        graph: String,
        #[arg(long)]
        out: PathBuf,
    },
    /// PLANT: two basis elements' values exchanged in a class record.
    PlantSwap {
        #[arg(long)]
        class_record: PathBuf,
        #[arg(long)]
        a: usize,
        #[arg(long)]
        b: usize,
        #[arg(long)]
        out: PathBuf,
    },
    /// PLANT: production's transposition plant's coordinates spliced into a copy of production's DOT-only directory.
    PlantSplice {
        #[arg(long)]
        networks: PathBuf,
        #[arg(long)]
        planted: PathBuf,
        #[arg(long)]
        class: String,
        #[arg(long)]
        out: PathBuf,
    },
}

fn report(e: eyre::Report) -> i32 {
    eprintln!("gammaloop-mu-compare: {e:#}");
    2
}

fn main() {
    let cli = Cli::parse();
    let code = match cli.command {
        Command::Compare {
            class_record,
            model,
            component_model,
            component_dots,
            component_eng,
            native_colour,
            contracted,
            multiplet_dots,
            members,
            pair_content,
            plant,
            out,
        } => match Plant::from_name(&plant).and_then(|plant| {
            compare(&CompareInputs {
                class_record,
                model,
                component_model,
                component_dots,
                component_eng,
                native: native_colour,
                contracted,
                multiplet_dots,
                members,
                pair_content,
                plant,
                out: out.clone(),
            })
        }) {
            Ok(o) => {
                println!(
                    "compare: class level {} values, {} different; graph level {} values, {} different -> {}",
                    o.class_values,
                    o.class_different,
                    o.graph_values,
                    o.graph_different,
                    out.display()
                );
                for l in o.located.iter().take(20) {
                    println!("LOCATED {l}");
                }
                i32::from(o.class_different + o.graph_different > 0)
            }
            Err(e) => report(e),
        },
        Command::Bose { class_record, model, plant, out } => {
            match Plant::from_name(&plant).and_then(|p| bose(&class_record, &model, p, &out)) {
                Ok(o) => {
                    println!(
                        "bose: {} permutations, {} values, {} different -> {}",
                        o.permutations,
                        o.values,
                        o.different,
                        out.display()
                    );
                    i32::from(o.different > 0)
                }
                Err(e) => report(e),
            }
        }
        Command::D3 { model, class, dots, networks, contracted, plant, plant_graph, plant_legs, out } => {
            let p = match (plant, plant_graph) {
                (None, None) => Ok(None),
                (Some(p), Some(g)) => D3Plant::from_name(&p).and_then(|p| {
                    let l: Vec<u32> = plant_legs.split(',').filter_map(|x| x.trim().parse().ok()).collect();
                    if l.len() != 2 {
                        return Err(eyre::eyre!("--plant-legs a,b"));
                    }
                    Ok(Some((p, g, (l[0], l[1]))))
                }),
                _ => Err(eyre::eyre!("--plant and --plant-graph go together")),
            };
            match p.and_then(|p| d3(&model, &class, &dots, &networks, &contracted, p, &out)) {
                Ok(o) => {
                    println!(
                        "d3: {} lines, {} different; {} contracted decorations, {} different -> {}",
                        o.lines,
                        o.different,
                        o.decorations,
                        o.decorations_different,
                        out.display()
                    );
                    i32::from(o.different + o.decorations_different > 0)
                }
                Err(e) => report(e),
            }
        }
        Command::PlantSign { contracted, graph, out } => match plant_sign(&contracted, &graph, &out) {
            Ok(()) => {
                println!("PLANT sign: graph {graph} negated -> {}", out.display());
                0
            }
            Err(e) => report(e),
        },
        Command::PlantSwap { class_record, a, b, out } => match plant_swap(&class_record, a, b, &out) {
            Ok(()) => {
                println!("PLANT swap: elements {a} and {b} exchanged -> {}", out.display());
                0
            }
            Err(e) => report(e),
        },
        Command::PlantSplice { networks, planted, class, out } => {
            match plant_splice(&networks, &planted, &class, &out) {
                Ok(n) => {
                    println!("PLANT splice: {n} coordinates lines differ from production's -> {}", out.display());
                    0
                }
                Err(e) => report(e),
            }
        }
    };
    std::process::exit(code);
}
