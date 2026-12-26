//! `feynkit-multiplet-writer`: the models of the multiplet design written by the port's writer from the store of the
//! run's component model (`--as-is`), and their checks.
//!
//! ```text
//! feynkit-multiplet-writer write --store <store.json> [--as-is] --layout <layout> --out <file>
//!     layouts: component (the run's component model, MJ's route), multiplet (SU(2) and colour
//!     declared), component_colour (SU(2) in components, colour declared), fallback (SU(2) declared,
//!     colour native)
//! feynkit-multiplet-writer write --store <store.json> [--as-is] --layout multiplet --generations symbolic
//!                                [--max-loop-order 0] --out <file>
//!     the N_g model `sm_ng` (crate::writer::generations): the port at one generation, the generations as
//!     declared spaces and tensors; only the rules of loop order 0: a store with entries of a higher loop order
//!     is refused unless `--max-loop-order 0` states it (those entries are then named and not written); the
//!     exact-rank form, written to <file> itself
//! feynkit-multiplet-writer write --generations symbolic --max-loop-order <k> --loops tagged|direct --store <store.json>
//!                                --store-sha256 <hex> --producer <report.json> --producer-sha256 <hex>
//!                                --base <ng_o0.json> --base-sha256 <hex> --layout multiplet --out <file>
//!                                [--base-rank-table <ng_o0 table> --base-rank-table-sha256 <hex> --rank-table <out>]
//!     For every k >= 1, the N_g model of loop orders 1 to k
//!     (crate::writer::flavour_rows::write_loops) on the pinned sm_ng store (tagged: the store, completed by
//!     full_store, k its highest deltaS<l> order; direct: the pinned direct composition of order c, k = c - 1; any
//!     other k refused ng_rules_loop_order), merged into the pinned loop-order-0 N_g document; the producers bound as
//!     every write binds them; with the three rank-table options (together or none) the run's rank table
//!     of the written document (crate::writer::flavour_rows::rank_table): the pinned base document's table, its lines
//!     kept, plus one line per inserted entry of loop order 1 to k, written after the document
//! An option of `write` or `ng-check` given without its value (last, or followed by another option) or twice is
//! refused (exit 2) before anything is read or written.
//! feynkit-multiplet-writer ng-check --model <sm_ng.json> --one-family <sm1f.json>
//!     the N_g model at N_g = 1 against the one-family model (crate::multiplet_check::n_g_at_one): the SM
//!     artifact against the interface, admission with sm_ng_n1, every rule EXACTLY over Q(i), and a
//!     modular cross-check, at the two independent exact Yukawa points ng_check_points
//! feynkit-multiplet-writer values <a.json> <b.json>
//!     the two files compared rule group by rule group by vertex value (crate::model_values)
//! feynkit-multiplet-writer m1 --mj <MJ> --model <file> [--pairing <out>]
//!     rung M1 (crate::multiplet_check::m1) and the pairing file
//! feynkit-multiplet-writer enumerate ...  every graph of every class in memory: label monomials
//! feynkit-multiplet-writer rank-table ... the rank table of the three layouts
//! feynkit-multiplet-writer admission-record ... the RETROSPECTIVE model admission record of one sealed model file from its
//!     regeneration evidence, every file by pin (`multiplet_writer/admission_record.rs`);
//!     with `--kind pre_use`, the PRE-USE record of a new run model (its second write, its c-composition and M13-ng's
//!     unbound pre-launch stages)
//! `--as-is`: the store is complete (the verified store of the run's component model);
//! without it the order loop's store is completed by `writer::full_store` (every loop order
//! it holds)
//!
//! The PHYSICAL renormalised model of an order store of any loop order L:
//! `write --model physical` calls `writer::write_model` on the store's
//! physical composition (`model2::physical_store`: the bookkeeping-B* entries left out, S0,
//! Delta1 and the b_d images of every deltaS<l>, DeltaS<l> added); it takes the store BY
//! PIN (`--store-sha256`, checked before anything else is read) and writes a provenance
//! block (`extensions.hepkit_renorm.provenance`):
//! feynkit-multiplet-writer write --model physical --store <store.json> --store-sha256 <hex>
//!     --producer <step report> --producer-sha256 <hex> --layout component
//!     [--form parameters --all-order-basis <export g0 .json.gz> --all-order-basis-sha256 <hex>]
//!     [--provenance <stated data .json>] [--conventions <stated texts .json>] --out <file>
//!     --form parameters: the internal-parameter form (MODEL_REPRESENTATION 2; component layout
//!     only); --form couplings (the default): the coupling form
//!     --conventions: stated texts (an object) that become `extensions.hepkit_renorm.conventions`
//!     next to the writer's own sentence (`vertex_rules`); physical model only. A physical model's
//!     texts that describe the insertion model are replaced by the physical file's
//!     (`model2::physical_texts`); values are never touched.
//! Without `--model` (or `--model insertion`) and without `--form`, `write` is unchanged.
//! feynkit-multiplet-writer readback --model <file> --store <store.json> --store-sha256 <hex> [--report <out>]
//!     the written file read back against the store, entry by entry, key by key, monomial by monomial
//! feynkit-multiplet-writer usable --model <file>
//!     schema, run admission, FeynKit's loader, the generator's scheme, the minimal form
//! feynkit-multiplet-writer vetting --model <file> --out <SHEET>
//!     the hand-vetting sheet, from the file only
//! feynkit-multiplet-writer leaves --a <old.json> --b <new.json> [--allow-texts <texts.json>] [--allow-file <list>] [--report <out.json>]
//!     (the allow-list: every changed leaf must lie in a member it names)
//! feynkit-multiplet-writer members --model <file> --texts <texts.json> [--report <out.json>]
//!     every member a texts file names compared exactly with the file's ("<n> of <m> equal")
//!     two files leaf by leaf: the bytes before `extensions`, every leaf outside
//!     `extensions.hepkit_renorm` and its value members identical; the changed leaves listed
//! `values <a> <b> [--operators o1,o2,...] [--groups-of-a]`: the comparison restricted
//! ```
//! `write` publishes through `writer::receipt::Publication`: every file it writes (the one file, or each row form and
//! its rank table) is checked to change no member the writer's gate verified, written, read back and hashed; LAST, only
//! when every check passed, `<out stem>.receipt.json`: the gate's invocation record bound to each FINAL byte stream
//! (form, sha256, length, the text it was made from, the steps after the gate). An admission reads a published file
//! with its receipt (`writer::receipt::check_receipt`). Exit 0 on success, 1 on a refusal or a failed comparison, 2 on
//! a usage error.

use std::process::ExitCode;

use feynkit_renorm::{
    index_model::{admit_for_run, validate},
    model_values::{Scope, compare},
    spec::Model,
    store::{OrderStore, json::Json},
    writer::{
        index_rules::{RowForm, finish},
        insertion_model,
        receipt::{Base, Publication},
        write_model,
    },
};

#[path = "multiplet_writer/model2.rs"]
mod model2;

#[path = "multiplet_writer/admission_record.rs"]
mod admission_record;

const USAGE: &str = "usage: feynkit-multiplet-writer write --store <store.json> --store-sha256 <hex> --producer <report.json> --producer-sha256 <hex> [--as-is] [--model insertion|physical] [--form couplings|parameters] [--all-order-basis <export.json.gz> --all-order-basis-sha256 <hex>] [--provenance <data.json>] [--conventions <texts.json>] [--path-root <dir>] --layout component|multiplet|component_colour|fallback [--generations symbolic [--max-loop-order 0] [--rank-table <file>]] --out <file>\n       feynkit-multiplet-writer ng-check --model <sm_ng.json> --one-family <sm1f.json> [--max-loop-order 0|1|2]\n       feynkit-multiplet-writer values <a.json> <b.json> [--operators o1,o2,...] [--groups-of-a]\n       feynkit-multiplet-writer readback --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]\n       feynkit-multiplet-writer usable --model <file>\n       feynkit-multiplet-writer vetting --model <file> --out <VETTING.md>\n       feynkit-multiplet-writer table --model <file> --out <COUNTERTERMS_complete.md>\n       feynkit-multiplet-writer store-values --model <file> --store <store.json> --store-sha256 <hex> [--report <out.json>]\n       feynkit-multiplet-writer leaves --a <old.json> --b <new.json> [--allow-texts <texts.json>] [--allow-file <list>] [--report <out.json>]\n       feynkit-multiplet-writer members --model <file> --texts <texts.json> [--report <out.json>]\n       feynkit-multiplet-writer m1 --mj <MJ> --model <file> [--pairing <out>]\n       feynkit-multiplet-writer enumerate --model <file> --tables <basis> <exact_rank> <default> --order N --jobs J --out <file>\n       feynkit-multiplet-writer rank-table --dir <dir> --out <file> [--enumeration <layout>=<file> ...]\n       feynkit-multiplet-writer admission-record --model <sealed model> --model-sha256 <hex> --port-model <name> --order <l> [--sealed-plan-sha256 <hex>] --writer <binary> --writer-sha256 <hex> --writer-commit <40 hex> --writer-commit-file <file> --arguments <argv.txt> --arguments-sha256 <hex> --receipt <rc.txt> --receipt-sha256 <hex> --write-log <file> --write-log-sha256 <hex> --script <file> --script-sha256 <hex> [--input <file>=<hex> ...] --document <file> [--rank-table <file> --rank-table-original <file> --rank-table-original-sha256 <hex>] [--limit <text> ...] [--kind retrospective|pre_use] [--composition-store <file> --composition-store-sha256 <hex> --composition-producer <file> --composition-producer-sha256 <hex>] --out <record.json>";

fn arg(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|k| args.get(k + 1).cloned())
}

fn main() -> ExitCode {
    // This process declares NO producers' fields: `write` binds its store's from the store's producer report
    // (`order_l::producer_offsets`) and refuses a store without one; no other subcommand decides in a field
    let args: Vec<String> = std::env::args().skip(1).collect();
    match args.first().map(String::as_str) {
        Some("write") => write(&args[1..]),
        Some("values") => values(&args[1..]),
        Some("ng-check") => ng_check(&args[1..]),
        Some("readback") => model2::readback(&args[1..]),
        Some("usable") => model2::usable(&args[1..]),
        Some("vetting") => model2::vetting(&args[1..]),
        Some("table") => model2::table(&args[1..]),
        Some("store-values") => model2::store_values(&args[1..]),
        Some("leaves") => model2::leaves(&args[1..]),
        Some("members") => model2::members(&args[1..]),
        Some("m1") => m1_cmd(&args[1..]),
        Some("enumerate") => enumerate(&args[1..]),
        Some("rank-table") => rank_table(&args[1..]),
        Some("m4") => m4_cmd(&args[1..]),
        Some("premise") => premise_cmd(&args[1..]),
        Some("admission-record") => admission_record::run(&args[1..]),
        _ => {
            eprintln!("{USAGE}");
            ExitCode::from(2)
        }
    }
}

/// The value of option `name` of `write` and `ng-check`: `None` when absent; an error when present without a value
/// (the last argument, or followed by another option) or given twice.
fn opt(args: &[String], name: &str) -> Result<Option<String>, String> {
    let at: Vec<usize> = args
        .iter()
        .enumerate()
        .filter(|(_, a)| *a == name)
        .map(|(k, _)| k)
        .collect();
    match at.as_slice() {
        [] => Ok(None),
        [k] => match args.get(k + 1) {
            Some(v) if !v.starts_with("--") => Ok(Some(v.clone())),
            _ => Err(format!("option {name} without its value")),
        },
        _ => Err(format!("option {name} given {} times", at.len())),
    }
}

/// The values of `names` (see [`opt`]); a malformed one is refused (exit 2).
fn opts<const K: usize>(
    args: &[String],
    names: [&str; K],
) -> Result<[Option<String>; K], ExitCode> {
    let mut out: [Option<String>; K] = std::array::from_fn(|_| None);
    for (k, n) in names.iter().enumerate() {
        match opt(args, n) {
            Ok(v) => out[k] = v,
            Err(e) => {
                eprintln!("REFUSE option_value: {e}\n{USAGE}");
                return Err(ExitCode::from(2));
            }
        }
    }
    Ok(out)
}

fn write(args: &[String]) -> ExitCode {
    // The N_g model of loop orders 1 to k, every k >= 1, is its own path (no other write reaches it)
    let loops = arg(args, "--max-loop-order").and_then(|v| v.parse::<u32>().ok()).is_some_and(|k| k >= 1);
    if arg(args, "--generations").as_deref() == Some("symbolic") && loops {
        return write_loops(args);
    }
    let [store, layout, out, generations, max_loop_order, rank_table_out] = match opts(
        args,
        [
            "--store",
            "--layout",
            "--out",
            "--generations",
            "--max-loop-order",
            "--rank-table",
        ],
    ) {
        Ok(v) => v,
        Err(code) => return code,
    };
    let (Some(store), Some(layout), Some(out)) = (store, layout, out) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    // which model and which form (the defaults: the insertion model in the coupling form, as before)
    let physical = match arg(args, "--model").as_deref() {
        None | Some("insertion") => false,
        Some("physical") => true,
        Some(other) => {
            eprintln!("--model {other}: insertion or physical\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    let parameters = match arg(args, "--form").as_deref() {
        None | Some("couplings") => false,
        Some("parameters") => true,
        Some(other) => {
            eprintln!("--form {other}: couplings or parameters\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    // the store by pin: its bytes checked BEFORE anything else is read (a physical model is written
    // from a pinned store only)
    let pin = arg(args, "--store-sha256");
    let pinned_bytes = match &pin {
        Some(sha) => match model2::read_pinned(&store, sha, "--store") {
            Ok(b) => Some(b),
            Err(e) => {
                eprintln!("REFUSE store: {e}");
                return ExitCode::from(1);
            }
        },
        None if physical => {
            eprintln!(
                "REFUSE store: a physical model is written from a store taken by pin (--store-sha256)"
            );
            return ExitCode::from(1);
        }
        None => None,
    };
    // the producer's report by pin: it must state the store's sha256; the store's producers' fields are its
    // producers'. The symbolic-generation writer reads no producer (its branch below refuses --producer and
    // --store-sha256 by option_value); every other write takes the producer block below unchanged
    let (producer, _producers) = if generations.is_some() {
        (None, None)
    } else {
        let producer = match (
            arg(args, "--producer"),
            arg(args, "--producer-sha256"),
            &pin,
        ) {
            (None, None, _) => {
                eprintln!(
                    "REFUSE producer: ProducerFieldsMissing: the store's producers' fields are stated by its producer report; give --producer, --producer-sha256 and the store's pin --store-sha256 (refused)\n{USAGE}"
                );
                return ExitCode::from(2);
            }
            (Some(p), Some(sha), Some(store_sha)) => {
                let rep: serde_json::Value =
                    match model2::read_pinned(&p, &sha, "--producer").and_then(|b| {
                        serde_json::from_slice(&b).map_err(|e| format!("--producer {p}: {e}"))
                    }) {
                        Ok(v) => v,
                        Err(e) => {
                            eprintln!("REFUSE producer: {e}");
                            return ExitCode::from(1);
                        }
                    };
                if rep["store"]["sha256"].as_str() != Some(store_sha.to_ascii_lowercase().as_str()) {
                    eprintln!(
                        "REFUSE producer: {p} states the store sha256 {}, the store's pin is {store_sha}",
                        rep["store"]["sha256"]
                    );
                    return ExitCode::from(1);
                }
                let offsets = match feynkit_renorm::mu_ladder::order_l::producer_offsets(&rep) {
                    Ok(o) => o,
                    Err(e) => {
                        eprintln!("REFUSE producer: {p}: {e}");
                        return ExitCode::from(1);
                    }
                };
                (Json::Object(vec![
                    ("path".into(), Json::str(&p)),
                    ("sha256".into(), Json::str(sha.to_ascii_lowercase())),
                    ("tool".into(), Json::from_serde(&rep["header"]["tool"])),
                    (
                        "build_commit".into(),
                        Json::from_serde(&rep["header"]["build_commit"]),
                    ),
                    ("order".into(), Json::from_serde(&rep["order"])),
                    ("target".into(), Json::from_serde(&rep["target"])),
                    ("pass".into(), Json::from_serde(&rep["pass"])),
                    ("store".into(), Json::from_serde(&rep["store"])),
                    ("provenance".into(), Json::from_serde(&rep["provenance"])),
                ]), offsets)
            }
            _ => {
                eprintln!(
                    "REFUSE producer: --producer needs --producer-sha256 and the store's pin --store-sha256\n{USAGE}"
                );
                return ExitCode::from(2);
            }
        };
        // Bound to this call for every certified decision below (the store's completion, the writing); the
        // offsets are admitted before their windows are built
        let union = match feynkit_renorm::mu_ladder::order_l::producer_union(&producer.1) {
            Ok(u) => u,
            Err(e) => {
                eprintln!("REFUSE producer: {e}");
                return ExitCode::from(1);
            }
        };
        let bound = feynkit_renorm::certificate::bind_producers(&union);
        (Some(producer.0), Some(bound))
    };
    if out.rsplit('/').next().is_some_and(|n| n.contains('-')) {
        eprintln!("REFUSE file_name: a model file name holds no '-': {out}");
        return ExitCode::from(1);
    }
    if let Some(g) = &generations
        && let Err(e) = feynkit_renorm::writer::generations::option(g, &layout)
    {
        eprintln!("REFUSE {e}\n{USAGE}");
        return ExitCode::from(2);
    }
    if generations.is_none() && rank_table_out.is_some() {
        eprintln!("REFUSE option_value: --rank-table is an option of --generations symbolic\n{USAGE}");
        return ExitCode::from(2);
    }
    let max_loop_order = match (&generations, max_loop_order) {
        (_, None) => None,
        (None, Some(_)) => {
            eprintln!(
                "REFUSE option_value: --max-loop-order is an option of --generations symbolic\n{USAGE}"
            );
            return ExitCode::from(2);
        }
        (Some(_), Some(v)) => match v.parse::<u32>() {
            Ok(k) => Some(k),
            Err(_) => {
                eprintln!("REFUSE option_value: --max-loop-order {v:?} (a loop order)\n{USAGE}");
                return ExitCode::from(2);
            }
        },
    };
    let m = match Model::builtin("sm_one_family") {
        Ok(m) => m,
        Err(e) => {
            eprintln!("REFUSE model: {e}");
            return ExitCode::from(1);
        }
    };
    let text = match pinned_bytes {
        Some(b) => match String::from_utf8(b) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("REFUSE store: {store}: {e}");
                return ExitCode::from(1);
            }
        },
        None => match std::fs::read_to_string(&store) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("REFUSE store: {store}: {e}");
                return ExitCode::from(1);
            }
        },
    };
    let lower = match OrderStore::from_json(&m, &text) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("REFUSE store: {e}");
            return ExitCode::from(1);
        }
    };
    let mut left_out: Vec<String> = Vec::new();
    let sub = if args.iter().any(|a| a == "--as-is") {
        Ok(lower)
    } else if physical {
        model2::physical_store(&m, &lower).map(|(s, l)| {
            left_out = l;
            s
        })
    } else {
        feynkit_renorm::writer::full_store(&m, &lower)
    };
    let sub = match sub {
        Ok(x) => x,
        Err(e) => {
            eprintln!("REFUSE store: {e}");
            return ExitCode::from(1);
        }
    };
    let mut o = match feynkit_renorm::writer::index_rules::layout_options(&m, &layout) {
        Ok(o) => o,
        Err(e) => {
            eprintln!("{e}\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    if generations.is_some() {
        // the symbolic-generation writer reads none of the options of the physical model file:
        // refused by name, never ignored
        for o2 in [
            "--model",
            "--form",
            "--store-sha256",
            "--producer",
            "--all-order-basis",
            "--provenance",
            "--conventions",
            "--path-root",
        ] {
            if args.iter().any(|a| a == o2) {
                eprintln!("REFUSE option_value: {o2} is not an option of --generations symbolic\n{USAGE}");
                return ExitCode::from(2);
            }
        }
        let t0 = std::time::Instant::now();
        return write_generations(&m, &sub, &o, max_loop_order, &out, rank_table_out.as_deref(), t0);
    }
    // the antighost rule of the direct method (WriterOptions::antighost = Some(RemainderImages:: default())), as M13
    // regenerates the publication (direct_closing::compose). On the `--as-is` publishing path only; the `full_store`
    // path keeps its options.
    if args.iter().any(|a| a == "--as-is") {
        o.antighost = Some(std::sync::Arc::new(feynkit_renorm::antighost::RemainderImages::default()));
    }
    let mut basis_record = Json::Null;
    if parameters {
        o.coefficient_parameters = true;
        match (
            arg(args, "--all-order-basis"),
            arg(args, "--all-order-basis-sha256"),
        ) {
            (None, None) => {}
            (Some(p), Some(sha)) => {
                let t = std::time::Instant::now();
                match model2::pinned_basis(&m, &p, &sha) {
                    Ok((g, b)) => {
                        eprintln!(
                            "the native all-order basis of ghost number {g} ({} elements) pinned to {p} by value in {:.1} s",
                            b.len(),
                            t.elapsed().as_secs_f64()
                        );
                        basis_record = Json::Object(vec![
                            ("ghost_number".into(), Json::Int(g.into())),
                            ("elements".into(), Json::Int(b.len() as i64)),
                            ("export".into(), Json::str(&p)),
                            ("export_sha256".into(), Json::str(sha.to_ascii_lowercase())),
                            (
                                "how".into(),
                                Json::str(
                                    "the basis is this crate's native all-order basis (bases::all_order_basis); every element identified with one element of the export by exact fingerprints at sample points (AllOrderBasis::pin: D = 6, 8, 10, two primes), whose name and digest it takes, so that the names are stable",
                                ),
                            ),
                        ]);
                        o.bases = Some(std::collections::BTreeMap::from([(
                            g,
                            std::sync::Arc::new(b),
                        )]));
                    }
                    Err(e) => {
                        eprintln!("REFUSE basis: {e}");
                        return ExitCode::from(1);
                    }
                }
            }
            _ => {
                eprintln!("--all-order-basis needs --all-order-basis-sha256\n{USAGE}");
                return ExitCode::from(2);
            }
        }
    } else if arg(args, "--all-order-basis").is_some() {
        eprintln!("--all-order-basis is read by --form parameters only\n{USAGE}");
        return ExitCode::from(2);
    }
    // the stated provenance data (copied into the file as data)
    let stated = match arg(args, "--provenance") {
        None => None,
        Some(p) => match std::fs::read(&p).map_err(|e| e.to_string()).and_then(|b| {
            serde_json::from_slice::<serde_json::Value>(&b)
                .map(|v| (v, feynkit_renorm::group_graphs::sha256_hex(&b)))
                .map_err(|e| e.to_string())
        }) {
            Ok((v, sha)) => Some((p, v, sha)),
            Err(e) => {
                eprintln!("REFUSE provenance: {p}: {e}");
                return ExitCode::from(1);
            }
        },
    };
    // the stated convention texts (an object of texts; a physical model only)
    let conventions = match arg(args, "--conventions") {
        None => None,
        Some(_) if !physical => {
            eprintln!("--conventions is read by --model physical only\n{USAGE}");
            return ExitCode::from(2);
        }
        Some(p) => match std::fs::read(&p).map_err(|e| e.to_string()).and_then(|b| {
            serde_json::from_slice::<serde_json::Value>(&b)
                .map(|v| (v, feynkit_renorm::group_graphs::sha256_hex(&b)))
                .map_err(|e| e.to_string())
        }) {
            Ok((v, sha)) => Some((p, v, sha)),
            Err(e) => {
                eprintln!("REFUSE conventions: {p}: {e}");
                return ExitCode::from(1);
            }
        },
    };
    // the root that every recorded path is made relative to (the published file holds no host path)
    let path_root = arg(args, "--path-root").map(|r| r.trim_end_matches('/').to_owned());
    let t0 = std::time::Instant::now();
    let written = match if physical {
        write_model(&m, &sub, &o)
    } else {
        insertion_model(&m, &sub, &o)
    } {
        Ok(w) => {
            // the writer's decisions, verified by its gate: the invocation's digests on stderr. The text it binds
            // is the GATED text; the receipt (written last) binds each final byte stream to it
            let i = &w.certificate.invocation;
            eprintln!(
                "writer certificate: {} obligations, {} kept, {} records (sha256 {}), composition {}, gated text {} (not the published bytes: see the receipt)",
                w.certificate.report.obligations,
                w.certificate.report.kept,
                i.records,
                i.records_sha256,
                i.input_sha256,
                i.result_sha256
            );
            w
        }
        Err(e) => {
            eprintln!("REFUSE writer: {e}");
            return ExitCode::from(1);
        }
    };
    // the provenance block (a physical model always carries one)
    let provenance = if physical || stated.is_some() || pin.is_some() {
        let store_header = serde_json::from_str::<serde_json::Value>(&text)
            .map(|v| Json::from_serde(&v["header"]))
            .unwrap_or(Json::Null);
        let why = "needed only by the computation of the next loop order (E<l>, hatDelta<l>, deltaS<l>_eta, Lambda<l>): never in the physical renormalised file; they stay in the store and belong to the model of insertions that the next order reads";
        Some(Json::Object(vec![
            ("tool".into(), Json::str("feynkit-multiplet-writer write")),
            (
                "build_commit".into(),
                Json::str(feynkit_renorm::build_identity::build_commit()),
            ),
            (
                "arguments".into(),
                Json::Array(args.iter().map(Json::str).collect()),
            ),
            (
                "model".into(),
                Json::str(if physical {
                    "physical renormalised model (writer::write_model)"
                } else {
                    "insertion model (writer::insertion_model)"
                }),
            ),
            (
                "form".into(),
                Json::str(if parameters && physical {
                    // the physical file's text, the verified string
                    "Internal-parameter form. The couplings of the counterterm rules and of their b_d images are written in the named counterterm parameters (extensions.hepkit_renorm.parameters), with explicit external factors in some b_d couplings. The couplings of S0 and Delta1 are written directly in the external parameters (GC_7 is the number -1)."
                } else if parameters {
                    "internal parameters: every coupling is an expression in the named counterterm parameters (extensions.hepkit_renorm.parameters)"
                } else {
                    "couplings"
                }),
            ),
            ("layout".into(), Json::str(&layout)),
            (
                "store".into(),
                Json::Object(vec![
                    ("path".into(), Json::str(&store)),
                    (
                        "sha256".into(),
                        pin.as_ref()
                            .map_or(Json::Null, |s| Json::str(s.to_ascii_lowercase())),
                    ),
                    ("header".into(), store_header),
                ]),
            ),
            ("producer".into(), producer.clone().unwrap_or(Json::Null)),
            ("all_order_basis".into(), basis_record.clone()),
            (
                "entries_written".into(),
                Json::Array(written.written.iter().map(|e| Json::str(&e.name)).collect()),
            ),
            (
                "entries_left_out".into(),
                Json::Array(
                    left_out
                        .iter()
                        .map(|n| {
                            Json::Object(vec![
                                ("name".into(), Json::str(n)),
                                ("why".into(), Json::str(why)),
                            ])
                        })
                        .collect(),
                ),
            ),
            (
                "stated".into(),
                stated
                    .as_ref()
                    .map_or(Json::Null, |(_, v, _)| Json::from_serde(v)),
            ),
            (
                "stated_from".into(),
                stated.as_ref().map_or(Json::Null, |(p, _, sha)| {
                    Json::Object(vec![
                        ("path".into(), Json::str(p)),
                        ("sha256".into(), Json::str(sha)),
                    ])
                }),
            ),
            (
                "conventions_from".into(),
                conventions.as_ref().map_or(Json::Null, |(p, _, sha)| {
                    Json::Object(vec![
                        ("path".into(), Json::str(p)),
                        ("sha256".into(), Json::str(sha)),
                    ])
                }),
            ),
            (
                "paths".into(),
                Json::str(if path_root.is_some() {
                    "every path is relative to the path root given on the command line (--path-root; the root itself is not recorded)"
                } else {
                    "as given on the command line"
                }),
            ),
        ]))
    } else {
        None
    };
    // the publication form: every recorded path relative to the path root
    let provenance = provenance.map(|mut block| {
        if let Some(r) = &path_root {
            model2::relativise(&mut block, r);
        }
        block
    });
    // The publication of this writing: every final byte stream bound to the verified invocation; the receipt
    // `<stem>.receipt.json` written LAST, only when every check passed
    let gated_text = written.json_text();
    let stem = out.trim_end_matches(".json").to_owned();
    let receipt_path = format!("{stem}.receipt.json");
    let mut publication = Publication::new(&written.certificate.invocation);
    let receipt = |publication: &Publication| -> ExitCode {
        match publication.write_receipt(std::path::Path::new(&receipt_path)) {
            Ok(sha) => {
                println!(
                    "RECEIPT {receipt_path}: sha256 {sha}; {} files bound to the writer's verified invocation (records sha256 {}, gated text {})",
                    publication.files().len(),
                    written.certificate.invocation.records_sha256,
                    written.certificate.invocation.result_sha256
                );
                ExitCode::SUCCESS
            }
            Err(e) => {
                eprintln!("REFUSE receipt: {e}");
                ExitCode::from(1)
            }
        }
    };
    if o.index_layout.is_none() {
        // the steps after the gate, each text kept (the publication checks each against the gated text)
        let mut steps: Vec<(&str, String)> = Vec::new();
        if let Some(block) = &provenance {
            let mut doc = written.document.clone();
            if let Err(e) = model2::set_provenance(&mut doc, block.clone()) {
                eprintln!("REFUSE provenance: {e}");
                return ExitCode::from(1);
            }
            steps.push(("provenance", doc.dumps(Some(1), false)));
            // the physical file's own texts (texts only; every value stays the writer's)
            if physical {
                let stated = conventions
                    .as_ref()
                    .map_or(Json::Null, |(_, v, _)| Json::from_serde(v));
                if let Err(e) = model2::physical_texts(&mut doc, stated) {
                    eprintln!("REFUSE texts: {e}");
                    return ExitCode::from(1);
                }
                steps.push(("physical_texts", doc.dumps(Some(1), false)));
            }
        }
        let doc_text = steps
            .last()
            .map_or_else(|| gated_text.clone(), |(_, t)| t.clone());
        // a physical model is published: no host path may remain in it
        if physical {
            let bad = model2::host_paths(&doc_text);
            if !bad.is_empty() {
                eprintln!(
                    "REFUSE out: the file would hold {} host paths (give --path-root): {:?}",
                    bad.len(),
                    bad.iter().take(5).collect::<Vec<_>>()
                );
                return ExitCode::from(1);
            }
        }
        let step_texts: Vec<(&str, &str)> = steps.iter().map(|(n, t)| (*n, t.as_str())).collect();
        if let Err(e) = publication.publish(
            if physical { "physical" } else { "component" },
            std::path::Path::new(&out),
            Base::Gated(&gated_text),
            &step_texts,
        ) {
            eprintln!("REFUSE out: {out}: {e}");
            return ExitCode::from(1);
        }
        eprintln!(
            "written {out} ({} bytes) in {:.1} s",
            doc_text.len(),
            t0.elapsed().as_secs_f64()
        );
        if physical {
            println!(
                "PHYSICAL {out}: sha256 {}, {} bytes; entries written {:?}; left out (bookkeeping B*) {:?}",
                feynkit_renorm::group_graphs::sha256_hex(doc_text.as_bytes()),
                doc_text.len(),
                written
                    .written
                    .iter()
                    .map(|e| e.name.as_str())
                    .collect::<Vec<_>>(),
                left_out
            );
            match written.check_hatted() {
                Ok(n) => println!(
                    "MINIMAL {out}: the rules are their own minimal form; evanescent rules hatted ({n} structures)"
                ),
                Err(e) => {
                    println!("NOT MINIMAL {out}: {e}");
                    return ExitCode::from(1);
                }
            }
        }
        return receipt(&publication);
    }
    let Some(pending) = written.index.clone() else {
        eprintln!("REFUSE writer: no index data");
        return ExitCode::from(1);
    };
    eprintln!(
        "written (directions: {}) in {:.1} s",
        pending.directions.len(),
        t0.elapsed().as_secs_f64()
    );
    let prefix = stem.clone();
    let mut status = ExitCode::SUCCESS;
    let mut checks_passed = true;
    for form in [RowForm::Basis, RowForm::ExactRank, RowForm::Default] {
        let fin = match finish(&m, &written.document, &pending, form) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("REFUSE finish ({}): {e}", form.name());
                return ExitCode::from(1);
            }
        };
        let path = format!("{prefix}_{}.json", form.name());
        // The row form made from the gated document by `finish`, then the provenance block; published as made
        let finished = fin.document.dumps(Some(1), false);
        let mut steps: Vec<(&str, String)> = Vec::new();
        if let Some(block) = &provenance {
            let mut doc = fin.document.clone();
            if let Err(e) = model2::set_provenance(&mut doc, block.clone()) {
                eprintln!("REFUSE provenance: {e}");
                return ExitCode::from(1);
            }
            steps.push(("provenance", doc.dumps(Some(1), false)));
        }
        let text = steps
            .last()
            .map_or_else(|| finished.clone(), |(_, t)| t.clone());
        let made_by = format!("finish({})", form.name());
        let step_texts: Vec<(&str, &str)> = steps.iter().map(|(n, t)| (*n, t.as_str())).collect();
        if let Err(e) = publication.publish(
            form.name(),
            std::path::Path::new(&path),
            Base::MadeBy(&finished, &made_by),
            &step_texts,
        ) {
            eprintln!("REFUSE out: {path}: {e}");
            return ExitCode::from(1);
        }
        let value: serde_json::Value = serde_json::from_str(&text).expect("own JSON");
        let evanescent: std::collections::BTreeSet<String> = written
            .written
            .iter()
            .filter(|e| {
                e.role == feynkit_renorm::store::Role::Breaking
                    || e.bookkeeping == feynkit_renorm::store::Bookkeeping::B
            })
            .map(|e| e.name.clone())
            .collect();
        match feynkit_renorm::writer::index_rules::check_minimal(&fin.document, &evanescent) {
            Ok((n, fewer)) => println!(
                "MINIMAL {path}: no rule takes fewer Lorentz structures, evanescent rules hatted ({n} structures); fewer couplings or terms on the same structures: {fewer:?}"
            ),
            Err(e) => {
                println!("NOT MINIMAL {path}: {e}");
                status = ExitCode::from(1);
                checks_passed = false;
            }
        }
        for (level, res) in [
            ("schema", validate(&value).map(|_| ())),
            ("run", admit_for_run(&value).map(|_| ())),
        ] {
            match res {
                Ok(()) => println!("ACCEPT {path} --level {level}"),
                Err(e) => {
                    println!("REFUSE {path} --level {level}: {e}");
                    status = ExitCode::from(1);
                    checks_passed = false;
                }
            }
        }
        let table: Vec<serde_json::Value> = fin
            .table
            .iter()
            .map(|l| {
                serde_json::json!({
                    "rule": l.rule, "operator": l.operator, "particles": l.particles,
                    "kinds": l.kinds, "rank": l.rank, "directions": l.directions,
                    "rows_basis": l.rows_basis, "rows_exact_rank": l.rows_rank,
                    "lorentz_monomials_basis": l.monomials_basis,
                    "lorentz_monomials_exact_rank": l.monomials_rank,
                    "lorentz_monomials_rule": l.monomials_rule, "labels": l.labels,
                })
            })
            .collect();
        let tpath = format!("{prefix}_{}_rank_table.json", form.name());
        let ttext = serde_json::to_string_pretty(&table).expect("table");
        let tmade_by = format!("rank_table({})", form.name());
        if let Err(e) = publication.publish(
            &format!("{}_rank_table", form.name()),
            std::path::Path::new(&tpath),
            Base::MadeBy(&ttext, &tmade_by),
            &[],
        ) {
            eprintln!("REFUSE out: {tpath}: {e}");
            return ExitCode::from(1);
        }
        let above: Vec<String> = fin
            .table
            .iter()
            .filter(|l| l.rank > 1)
            .map(|l| {
                format!(
                    "{} (rank {}, rows {}/{})",
                    l.rule, l.rank, l.rows_basis, l.rows_rank
                )
            })
            .collect();
        println!(
            "{path}: {} bytes, {} rules with declared slots, rank above 1: {} {:?}",
            text.len(),
            fin.table.len(),
            above.len(),
            above
        );
    }
    // the receipt only of a publication whose every check passed
    if !checks_passed {
        println!("NO RECEIPT {receipt_path}: a check of the publication failed");
        return status;
    }
    receipt(&publication)
}

/// `write --generations symbolic --max-loop-order <k>`, every k >= 1 (k the mode's maximal loop order,
/// `flavour_rows::write_loops`): every input by pin; the store's producer report bound as every write binds it;
/// `sm_ng` sampled as the model admission reads it (`m13_ng::port_model`); the pieces written by `sm_one_family`;
/// the document written to `out`, its sha256 printed, then the admissions.
fn write_loops(args: &[String]) -> ExitCode {
    use feynkit_renorm::writer::flavour_rows::{LoopsMode, write_loops};
    use sha2::{Digest, Sha256};
    let t0 = std::time::Instant::now();
    let names = [
        "--store", "--store-sha256", "--producer", "--producer-sha256", "--base", "--base-sha256", "--layout",
        "--loops", "--out", "--generations", "--max-loop-order", "--base-rank-table", "--base-rank-table-sha256",
        "--rank-table",
    ];
    let v = match opts(args, names) {
        Ok(v) => v,
        Err(code) => return code,
    };
    for a in args.iter().filter(|a| a.starts_with("--")) {
        if !names.contains(&a.as_str()) {
            eprintln!("REFUSE option_value: {a} is not an option of --max-loop-order <k> (k >= 1)\n{USAGE}");
            return ExitCode::from(2);
        }
    }
    let [Some(store), Some(store_sha), Some(producer), Some(producer_sha), Some(base), Some(base_sha), Some(layout), Some(loops), Some(out), _, max_text, base_table, base_table_sha, table_out] = v
    else {
        eprintln!("REFUSE option_value: --max-loop-order <k> (k >= 1) needs --store, --store-sha256, --producer, --producer-sha256, --base, --base-sha256, --layout, --loops and --out\n{USAGE}");
        return ExitCode::from(2);
    };
    // The maximal loop order k >= 1 (the writer checks it against the store's mode)
    let max_loop_order = match max_text.as_deref().map(str::parse::<u32>) {
        Some(Ok(k)) if k >= 1 => k,
        _ => {
            eprintln!("REFUSE option_value: --max-loop-order {max_text:?} (a loop order k >= 1)\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    // The rank table of the written document, from the base document's table; the three options together or none
    let table_opts = match (base_table, base_table_sha, table_out) {
        (None, None, None) => None,
        (Some(t), Some(s), Some(o)) => Some((t, s, o)),
        _ => {
            eprintln!("REFUSE option_value: --base-rank-table, --base-rank-table-sha256 and --rank-table are given together or not at all\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    // the base table by its pin (its sha256 checked before it is parsed), read before anything is written
    let base_table_doc: Option<(serde_json::Value, String)> = match &table_opts {
        None => None,
        Some((t, s, o)) => match model2::read_pinned(t, s, "--base-rank-table")
            .and_then(|b| serde_json::from_slice::<serde_json::Value>(&b).map_err(|e| format!("--base-rank-table {t}: {e}")))
        {
            Ok(v) => Some((v, o.clone())),
            Err(e) => {
                eprintln!("REFUSE base_rank_table: {e}");
                return ExitCode::from(1);
            }
        },
    };
    let mode = match loops.as_str() {
        "tagged" => LoopsMode::Tagged,
        "direct" => LoopsMode::Direct,
        other => {
            eprintln!("REFUSE option_value: --loops {other:?} (tagged or direct)\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    if layout != "multiplet" {
        eprintln!("REFUSE option_value: --layout {layout:?}: the N_g model is written in the multiplet layout\n{USAGE}");
        return ExitCode::from(2);
    }
    if out.rsplit('/').next().is_some_and(|n| n.contains('-')) {
        eprintln!("REFUSE file_name: a model file name holds no '-': {out}");
        return ExitCode::from(1);
    }
    let text = match model2::read_pinned(&store, &store_sha, "--store").and_then(|b| String::from_utf8(b).map_err(|e| format!("--store {store}: {e}"))) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("REFUSE store: {e}");
            return ExitCode::from(1);
        }
    };
    // the producer's report by pin, stating the store's sha256; its offsets bound for the writing
    let rep: serde_json::Value = match model2::read_pinned(&producer, &producer_sha, "--producer")
        .and_then(|b| serde_json::from_slice(&b).map_err(|e| format!("--producer {producer}: {e}")))
    {
        Ok(v) => v,
        Err(e) => {
            eprintln!("REFUSE producer: {e}");
            return ExitCode::from(1);
        }
    };
    if rep["store"]["sha256"].as_str() != Some(store_sha.to_ascii_lowercase().as_str()) {
        eprintln!("REFUSE producer: {producer} states the store sha256 {}, the store's pin is {store_sha}", rep["store"]["sha256"]);
        return ExitCode::from(1);
    }
    let union = match feynkit_renorm::mu_ladder::order_l::producer_offsets(&rep)
        .and_then(|o| feynkit_renorm::mu_ladder::order_l::producer_union(&o))
    {
        Ok(u) => u,
        Err(e) => {
            eprintln!("REFUSE producer: {producer}: {e}");
            return ExitCode::from(1);
        }
    };
    let _bound = feynkit_renorm::certificate::bind_producers(&union);
    let base_doc: serde_json::Value = match model2::read_pinned(&base, &base_sha, "--base")
        .and_then(|b| serde_json::from_slice(&b).map_err(|e| format!("--base {base}: {e}")))
    {
        Ok(v) => v,
        Err(e) => {
            eprintln!("REFUSE base: {e}");
            return ExitCode::from(1);
        }
    };
    let ng = match feynkit_renorm::m13_ng::port_model(&text) {
        Ok(m) if m.is_symbolic() => m,
        Ok(m) => {
            eprintln!("REFUSE model: the store's model {} has no symbolic multiplicity", m.name());
            return ExitCode::from(1);
        }
        Err(e) => {
            eprintln!("REFUSE model: [{}] {}", e.name, e.detail);
            return ExitCode::from(1);
        }
    };
    let one = match Model::builtin("sm_one_family") {
        Ok(m) => m,
        Err(e) => {
            eprintln!("REFUSE model: {e}");
            return ExitCode::from(1);
        }
    };
    let st = match OrderStore::from_json(&ng, &text) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("REFUSE store: {e}");
            return ExitCode::from(1);
        }
    };
    let o = match feynkit_renorm::writer::index_rules::layout_options(&one, "multiplet") {
        Ok(o) => o,
        Err(e) => {
            eprintln!("{e}\n{USAGE}");
            return ExitCode::from(2);
        }
    };
    let w = match write_loops(&one, &ng, &st, mode, max_loop_order, &o, &base_doc) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("REFUSE writer: [{}] {}", e.name, e.detail);
            return ExitCode::from(1);
        }
    };
    // the table formed before anything is written (a refusal writes nothing); written after the document
    let table = match &base_table_doc {
        None => None,
        Some((bt, o)) => match feynkit_renorm::writer::flavour_rows::rank_table(bt, &w) {
            Ok(t) => Some((serde_json::to_string_pretty(&t).expect("table"), t, o.clone())),
            Err(e) => {
                eprintln!("REFUSE rank_table: [{}] {}", e.name, e.detail);
                return ExitCode::from(1);
            }
        },
    };
    let text = serde_json::to_string_pretty(&w.document).expect("own JSON");
    if let Err(e) = std::fs::write(&out, text.as_bytes()) {
        eprintln!("REFUSE out: {out}: {e}");
        return ExitCode::from(1);
    }
    let sha: String = Sha256::digest(text.as_bytes()).iter().map(|b| format!("{b:02x}")).collect();
    println!(
        "written {out} ({} bytes, sha256 {sha}; --loops {loops}; {} rules of loop orders 1 to {max_loop_order}, {} flavour factors) in {:.1} s",
        text.len(),
        w.rules.len(),
        w.factors.len(),
        t0.elapsed().as_secs_f64()
    );
    if let Some((ttext, t, tp)) = &table {
        if let Err(e) = std::fs::write(tp, ttext.as_bytes()) {
            eprintln!("REFUSE out: {tp}: {e}");
            return ExitCode::from(1);
        }
        let tsha: String = Sha256::digest(ttext.as_bytes()).iter().map(|b| format!("{b:02x}")).collect();
        println!(
            "rank table {tp} ({} rules, {} appended by flavour_rows, sha256 {tsha})",
            t["layouts"]["multiplet"]["rules"].as_array().map_or(0, Vec::len),
            t["layouts"]["multiplet"]["entries_made_by_flavour_rows"].as_array().map_or(0, Vec::len)
        );
    }
    let mut status = ExitCode::SUCCESS;
    for (level, res) in [("schema", validate(&w.document).map(|_| ())), ("run", admit_for_run(&w.document).map(|_| ()))] {
        match res {
            Ok(()) => println!("ACCEPT {out} --level {level}"),
            Err(e) => {
                println!("REFUSE {out} --level {level}: {e}");
                status = ExitCode::from(1);
            }
        }
    }
    status
}

/// `write --generations symbolic`: the N_g model (crate::writer::generations::write) written to `out`, the store's
/// entries of a higher loop order named as refused, then the minimal-form check and both admission levels.
fn write_generations(
    m: &Model,
    store: &OrderStore,
    o: &feynkit_renorm::writer::WriterOptions,
    max_loop_order: Option<u32>,
    out: &str,
    rank_table_out: Option<&str>,
    t0: std::time::Instant,
) -> ExitCode {
    use sha2::{Digest, Sha256};
    let w = match feynkit_renorm::writer::generations::write(m, store, o, max_loop_order) {
        Ok(w) => w,
        Err(e) => {
            eprintln!("REFUSE writer: {e}");
            return ExitCode::from(1);
        }
    };
    let text = w.document.dumps(Some(1), false);
    if let Err(e) = std::fs::write(out, text.as_bytes()) {
        eprintln!("REFUSE out: {out}: {e}");
        return ExitCode::from(1);
    }
    let sha: String = Sha256::digest(text.as_bytes())
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    println!(
        "written {out} ({} bytes, sha256 {sha}) in {:.1} s",
        text.len(),
        t0.elapsed().as_secs_f64()
    );
    for (name, order) in &w.refused_entries {
        println!(
            "NOT WRITTEN store entry {name} (loop order {order}; --max-loop-order 0 stated): the N_g model's rules of loop order {order} are written by --max-loop-order k >= {order} (flavour_rows::write_loops)"
        );
    }
    let r = &w.report;
    println!(
        "N_g model: {} rules (loop order 0), {} with delta[gen.X], {} with a Yukawa tensor, {} new rule entries, {} couplings divided by their Yukawa, {} particles with a generation slot, scalar parameters removed {:?}",
        r.rules,
        r.delta.len(),
        r.yukawa.len(),
        r.new_entries.len(),
        r.couplings.len(),
        r.particles.len(),
        r.parameters
    );
    for (rule, t) in &r.yukawa {
        println!("  yukawa {rule}: {t}");
    }
    for (c, old, new) in &r.couplings {
        println!("  coupling {c}: {old} -> {new}");
    }
    if let Some(tp) = rank_table_out {
        let table = match feynkit_renorm::writer::generations::rank_table(&w) {
            Ok(t) => t,
            Err(e) => {
                eprintln!("REFUSE {e}");
                return ExitCode::from(1);
            }
        };
        let ttext = serde_json::to_string_pretty(&table).expect("table");
        if let Err(e) = std::fs::write(tp, ttext.as_bytes()) {
            eprintln!("REFUSE out: {tp}: {e}");
            return ExitCode::from(1);
        }
        let tsha: String = Sha256::digest(ttext.as_bytes())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        println!(
            "rank table {tp} ({} rules, sha256 {tsha})",
            table["layouts"]["multiplet"]["rules"].as_array().map_or(0, Vec::len)
        );
    }
    let mut status = ExitCode::SUCCESS;
    match feynkit_renorm::writer::index_rules::check_minimal(&w.document, &w.evanescent) {
        Ok((n, fewer)) => println!(
            "MINIMAL {out}: no rule takes fewer Lorentz structures, evanescent rules hatted ({n} structures); fewer couplings or terms on the same structures: {fewer:?}"
        ),
        Err(e) => {
            println!("NOT MINIMAL {out}: {e}");
            status = ExitCode::from(1);
        }
    }
    let value: serde_json::Value = serde_json::from_str(&text).expect("own JSON");
    for (level, res) in [
        ("schema", validate(&value).map(|_| ())),
        ("run", admit_for_run(&value).map(|_| ())),
    ] {
        match res {
            Ok(()) => println!("ACCEPT {out} --level {level}"),
            Err(e) => {
                println!("REFUSE {out} --level {level}: {e}");
                status = ExitCode::from(1);
            }
        }
    }
    status
}

fn ng_check(args: &[String]) -> ExitCode {
    let [model, one_family, scope] = match opts(args, ["--model", "--one-family", "--max-loop-order"]) {
        Ok(v) => v,
        Err(code) => return code,
    };
    let (Some(model), Some(one_family)) = (model, one_family) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let read = |p: &str| -> Result<serde_json::Value, String> {
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        serde_json::from_str(&t).map_err(|e| format!("{p}: {e}"))
    };
    let (ng, one) = match (read(&model), read(&one_family)) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(e), _) | (_, Err(e)) => {
            eprintln!("REFUSE read: {e}");
            return ExitCode::from(1);
        }
    };
    let scope = match scope.map(|s| s.parse::<i64>()).transpose() {
        Ok(s) => s,
        Err(e) => {
            eprintln!("REFUSE ng-check: --max-loop-order: {e}");
            return ExitCode::from(2);
        }
    };
    // At two independent exact Yukawa points
    let check = match feynkit_renorm::multiplet_check::ng_check(&ng, &one, scope) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("REFUSE ng-check: {e}");
            return ExitCode::from(1);
        }
    };
    for (ys, r) in &check.points {
        println!(
            "ng-check {model} against {one_family} at N_g = 1: {} rules; artifact and admission checked; {} cells compared exactly over Q(i) (the verdict, under the one-family map y, y_dag -> y); modular cross-check at {}: {} values ({} non-zero) over two primes",
            r.rules,
            r.exact,
            ys.iter()
                .map(|(y, a)| format!("{y} = {a}"))
                .collect::<Vec<_>>()
                .join(", "),
            r.values,
            r.nonzero
        );
        println!(
            "  scope: loop orders 0 to {}; {} groups of loop order >= 1 compared as sums at N_g = 1 ({} values, fields {})",
            r.scope,
            r.groups,
            r.group_values,
            feynkit_renorm::exact::decision_fields_text()
        );
        for x in &r.excluded {
            println!("  not compared (stated scope): {x}");
        }
        for c in &r.conjugations {
            println!("  conjugation {c}");
        }
        println!("  values digest {}", r.digest);
    }
    let failures = check.failures();
    for f in &failures {
        println!("FAIL {f}");
    }
    println!("  digest of both points {}", check.digest());
    if failures.is_empty() {
        println!("PASS ng-check: every rule equal by value at both Yukawa points");
        ExitCode::SUCCESS
    } else {
        println!("FAIL ng-check: {} failures", failures.len());
        ExitCode::from(1)
    }
}

fn values(args: &[String]) -> ExitCode {
    let (Some(a), Some(b)) = (args.first(), args.get(1)) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let read = |p: &str| -> Result<serde_json::Value, String> {
        serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
            .map_err(|e| format!("{p}: {e}"))
    };
    let (da, db) = match (read(a), read(b)) {
        (Ok(x), Ok(y)) => (x, y),
        (Err(e), _) | (_, Err(e)) => {
            eprintln!("REFUSE input: {e}");
            return ExitCode::from(1);
        }
    };
    // optional: the operators compared (all if absent) and only the groups of `a`
    let ops_text = arg(args, "--operators");
    let ops: Option<Vec<&str>> = ops_text.as_deref().map(|t| t.split(',').collect());
    let scope = Scope {
        dims: &[4, 6, 8],
        seeds: &[1, 2],
        operators: ops.as_deref(),
        groups_of_a: args.iter().any(|a| a == "--groups-of-a"),
    };
    match compare(&da, &db, &scope) {
        Ok(c) => {
            println!(
                "{} comparisons, {} non-zero, {} failures; groups {} / {}; per operator {:?}",
                c.compared(),
                c.nonzero(),
                c.failures.len(),
                c.groups_a,
                c.groups_b,
                c.per_operator
            );
            // The statement of a comparison that read a named indeterminate, verbatim
            if let Some(s) = c.statement {
                println!("STATEMENT {s}");
            }
            for f in c.failures.iter().take(40) {
                println!("FAIL {f}");
            }
            if c.failures.is_empty() {
                ExitCode::SUCCESS
            } else {
                ExitCode::from(1)
            }
        }
        Err(e) => {
            eprintln!("REFUSE compare: {e}");
            ExitCode::from(1)
        }
    }
}

/// `m1 --mj <MJ> --model <file> [--pairing <out.json>]`: rung M1
/// ([`feynkit_renorm::multiplet_check::m1`]).
fn m1_cmd(args: &[String]) -> ExitCode {
    let (Some(mj), Some(model)) = (arg(args, "--mj"), arg(args, "--model")) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let read = |p: &str| -> Result<serde_json::Value, String> {
        serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
            .map_err(|e| format!("{p}: {e}"))
    };
    let (dm, dx) = match (read(&mj), read(&model)) {
        (Ok(x), Ok(y)) => (x, y),
        (Err(e), _) | (_, Err(e)) => {
            eprintln!("REFUSE input: {e}");
            return ExitCode::from(1);
        }
    };
    let spec = Model::builtin("sm_one_family").expect("builtin model");
    let t0 = std::time::Instant::now();
    let rep = match feynkit_renorm::multiplet_check::m1(&spec, &dm, &dx) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("REFUSE m1: {e}");
            return ExitCode::from(1);
        }
    };
    println!(
        "M1 {model}: model rules {}, MJ rules {}, MJ rules paired and compared {} of {}, (rule, SU(2) tuple) comparisons {} ({} non-zero), values compared {}, failures {}, derived colour signs (f, d) {:?}, {:.1} s",
        rep.model_rules,
        rep.mj_rules,
        rep.mj_covered,
        rep.mj_rules,
        rep.comparisons,
        rep.nonzero,
        rep.values,
        rep.failures.len(),
        rep.colour_signs,
        t0.elapsed().as_secs_f64()
    );
    println!("zero rules: {:?}", rep.zero_rules);
    println!(
        "MJ rules unpaired and zero by value: {} {:?}",
        rep.mj_zero_unpaired.len(),
        rep.mj_zero_unpaired
    );
    for f in rep.failures.iter().take(30) {
        println!("FAIL {f}");
    }
    if let Some(p) = arg(args, "--pairing") {
        let v = serde_json::json!({
            "format": "gamma5-multiplet-pairing/1",
            "key": "(operator, role, loop_order, coupling-orders map, component particles in leg order; multiset of multiplet.name)",
            "model": model,
            "component_model": mj,
            "pairing": rep.pairing,
            "component_rules_zero_by_value_unpaired": rep.mj_zero_unpaired,
        });
        if let Err(e) = std::fs::write(&p, serde_json::to_string_pretty(&v).expect("json")) {
            eprintln!("REFUSE out: {p}: {e}");
            return ExitCode::from(1);
        }
    }
    if rep.failures.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

/// `enumerate --model <file> --tables <basis table> <exact table> <default table> --order N
/// --jobs J --out <file>`: every graph of every class of the plan, orders 1 to N,
/// generated in memory from the model (no graph file written), and per class the
/// largest number of label monomials of a graph (the product over its labelled
/// occurrences of the rows of the rule, in each row form) and the labelled rules
/// that occur, per loop count. The classes and groups are the plan's
/// (`group_plan::plan_classes`, `plan_groups`), the legs read through
/// `Scheme::process` by the generator itself.
fn enumerate(args: &[String]) -> ExitCode {
    use feynkit_renorm::group_graphs::{GroupRequest, Legs, Scheme, for_each_graph};
    use feynkit_renorm::group_plan::{particle_extras, plan_classes, plan_groups};
    use rayon::prelude::*;
    use std::collections::{BTreeMap, BTreeSet};
    use std::sync::{Arc, Mutex};
    let (Some(model_path), Some(out), Some(order), Some(jobs)) = (
        arg(args, "--model"),
        arg(args, "--out"),
        arg(args, "--order"),
        arg(args, "--jobs"),
    ) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let order: usize = order.parse().unwrap_or(0);
    let jobs: usize = jobs.parse().unwrap_or(1);
    let Some(k) = args.iter().position(|a| a == "--tables") else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let forms = ["basis", "exact_rank", "default"];
    // rule -> rows per form
    let mut rows: BTreeMap<String, [usize; 3]> = BTreeMap::new();
    for (f, path) in args[k + 1..k + 4].iter().enumerate() {
        let t: Vec<serde_json::Value> = match std::fs::read_to_string(path)
            .map_err(|e| e.to_string())
            .and_then(|s| serde_json::from_str(&s).map_err(|e| e.to_string()))
        {
            Ok(t) => t,
            Err(e) => {
                eprintln!("REFUSE tables: {path}: {e}");
                return ExitCode::from(1);
            }
        };
        for l in t {
            let n = l["labels"].as_array().map_or(0, Vec::len);
            if n > 1 {
                rows.entry(l["rule"].as_str().unwrap_or_default().to_owned())
                    .or_insert([1, 1, 1])[f] = n;
            }
        }
    }
    let text = match std::fs::read_to_string(&model_path) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("REFUSE model: {e}");
            return ExitCode::from(1);
        }
    };
    let scheme = match Scheme::from_text(&text) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("REFUSE scheme: {e}");
            return ExitCode::from(1);
        }
    };
    let model = match feynkit_model::Model::from_json(&text) {
        Ok(m) => Arc::new(m),
        Err(e) => {
            eprintln!("REFUSE FeynKit does not load the model: {e}");
            return ExitCode::from(1);
        }
    };
    if let Err(e) = scheme.check_model(&model) {
        eprintln!("REFUSE scheme check: {e}");
        return ExitCode::from(1);
    }
    let port = Model::builtin("sm_one_family").expect("builtin");
    let classes = match plan_classes(&port) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("REFUSE classes: {e}");
            return ExitCode::from(1);
        }
    };
    let extras = match particle_extras(&text) {
        Ok(x) => x,
        Err(e) => {
            eprintln!("REFUSE extras: {e}");
            return ExitCode::from(1);
        }
    };
    let groups = plan_groups(&port, &scheme, &extras, &classes);
    let results: Mutex<Vec<serde_json::Value>> = Mutex::new(Vec::new());
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build()
        .expect("pool");
    let t0 = std::time::Instant::now();
    pool.install(|| {
        groups.par_iter().with_max_len(1).for_each(|g| {
            let mut rec = serde_json::json!({"class": g.class_id, "group": g.id, "tuple": g.tuple});
            if let Some(r) = &g.refusal {
                rec["refused"] = serde_json::json!(r);
                results.lock().expect("lock").push(rec);
                return;
            }
            // per loops: graphs, largest label monomials per form, labelled rules met
            type PerLoops = BTreeMap<usize, (usize, [usize; 3], BTreeMap<String, usize>)>;
            let mut per: PerLoops = BTreeMap::new();
            let request = GroupRequest {
                order,
                legs: Legs::ClassTuple {
                    fields: g.class_fields.clone(),
                    particles: g.tuple.clone(),
                },
                empty_reason: Some("enumerated for the rank table".into()),
                one_particle_irreducible: true,
            };
            let res = for_each_graph(&model, &scheme, &request, &mut |gg| {
                let e = per.entry(gg.loops).or_insert((0, [1, 1, 1], BTreeMap::new()));
                e.0 += 1;
                let mut prod = [1usize; 3];
                let mut met: BTreeSet<String> = BTreeSet::new();
                for part in gg.dot.split("interaction=\"").skip(1) {
                    let rule = part.split('"').next().unwrap_or_default();
                    if let Some(r) = rows.get(rule) {
                        for (p, x) in prod.iter_mut().zip(r) {
                            *p *= x;
                        }
                        met.insert(rule.to_owned());
                    }
                }
                for (m, p) in e.1.iter_mut().zip(prod) {
                    *m = (*m).max(p);
                }
                for r in met {
                    *e.2.entry(r).or_default() += 1;
                }
                Ok(())
            });
            match res {
                Ok(_) => {
                    let mut by = serde_json::Map::new();
                    for (l, (n, m, met)) in &per {
                        by.insert(
                            l.to_string(),
                            serde_json::json!({
                                "graphs": n,
                                "largest_label_monomials": {forms[0]: m[0], forms[1]: m[1], forms[2]: m[2]},
                                "graphs_with_labelled_rule": met,
                            }),
                        );
                    }
                    rec["loops"] = serde_json::Value::Object(by);
                }
                Err(e) => rec["error"] = serde_json::json!(e.to_string()),
            }
            eprintln!("{:.0} s {}", t0.elapsed().as_secs_f64(), g.id);
            results.lock().expect("lock").push(rec);
        });
    });
    let mut v = results.into_inner().expect("lock");
    v.sort_by(|a, b| a["group"].as_str().cmp(&b["group"].as_str()));
    let errors = v.iter().filter(|r| r.get("error").is_some()).count();
    if let Err(e) = std::fs::write(
        &out,
        serde_json::to_string_pretty(&serde_json::json!({
            "model": model_path, "model_sha256": scheme.model_sha256, "order": order,
            "groups": v,
        }))
        .expect("json"),
    ) {
        eprintln!("REFUSE out: {e}");
        return ExitCode::from(1);
    }
    eprintln!(
        "enumerated in {:.0} s, {errors} groups with an error",
        t0.elapsed().as_secs_f64()
    );
    if errors == 0 {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

/// `rank-table --dir <dir> --out <file> [--enumeration <layout>=<file> ...]`:
/// the rank table of the three layouts: per rule with
/// declared slots and per layout its exact rank, its directions, its rows and
/// distinct (row, Lorentz monomial) pairs in each form, its labels in the
/// default form; every rule of rank above 1 by its field content; and, from the
/// enumeration of a layout, whether a labelled rule occurs in a generated graph
/// at each loop order, and per class the largest number of label monomials of a
/// graph in each form.
fn rank_table(args: &[String]) -> ExitCode {
    use std::collections::BTreeMap;
    let (Some(dir), Some(out)) = (arg(args, "--dir"), arg(args, "--out")) else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let read = |p: &str| -> Result<serde_json::Value, String> {
        serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
            .map_err(|e| format!("{p}: {e}"))
    };
    let mut enumerations: BTreeMap<String, serde_json::Value> = BTreeMap::new();
    for (k, a) in args.iter().enumerate() {
        if a == "--enumeration"
            && let Some((l, p)) = args.get(k + 1).and_then(|x| x.split_once('='))
        {
            match read(p) {
                Ok(v) => {
                    enumerations.insert(l.to_owned(), v);
                }
                Err(e) => {
                    eprintln!("REFUSE {e}");
                    return ExitCode::from(1);
                }
            }
        }
    }
    let mut layouts = serde_json::Map::new();
    for layout in ["multiplet", "component_colour", "fallback"] {
        let mut by_form: BTreeMap<&str, Vec<serde_json::Value>> = BTreeMap::new();
        for form in ["basis", "exact_rank", "default"] {
            match read(&format!("{dir}/sm1f_{layout}_{form}_rank_table.json")) {
                Ok(serde_json::Value::Array(t)) => {
                    by_form.insert(form, t);
                }
                Ok(_) => {
                    eprintln!("REFUSE {layout} {form}: not a table");
                    return ExitCode::from(1);
                }
                Err(e) => {
                    eprintln!("REFUSE {e}");
                    return ExitCode::from(1);
                }
            }
        }
        // occurrence of each labelled rule per loop order, from the enumeration
        let mut occurs: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
        let mut classes = Vec::new();
        if let Some(en) = enumerations.get(layout) {
            for g in en["groups"].as_array().into_iter().flatten() {
                let mut c = serde_json::json!({"class": g["class"], "group": g["group"]});
                if let Some(r) = g.get("refused") {
                    c["refused"] = r.clone();
                }
                if let Some(e) = g.get("error") {
                    c["error"] = e.clone();
                }
                if let Some(ls) = g["loops"].as_object() {
                    let mut lm = serde_json::Map::new();
                    for (l, d) in ls {
                        lm.insert(
                            l.clone(),
                            serde_json::json!({"graphs": d["graphs"], "largest_label_monomials": d["largest_label_monomials"]}),
                        );
                        for (rule, n) in d["graphs_with_labelled_rule"]
                            .as_object()
                            .into_iter()
                            .flatten()
                        {
                            *occurs
                                .entry(rule.clone())
                                .or_default()
                                .entry(l.clone())
                                .or_default() += n.as_u64().unwrap_or(0);
                        }
                    }
                    c["loops"] = serde_json::Value::Object(lm);
                }
                classes.push(c);
            }
        }
        let mut rules = Vec::new();
        for (i, ((b, e), d)) in by_form["basis"]
            .iter()
            .zip(&by_form["exact_rank"])
            .zip(&by_form["default"])
            .enumerate()
        {
            let name = b["rule"].as_str().unwrap_or_default().to_owned();
            if e["rule"] != b["rule"] || d["rule"] != b["rule"] {
                eprintln!("REFUSE the three forms list other rules at line {i}");
                return ExitCode::from(1);
            }
            let rank = b["rank"].as_u64().unwrap_or(0);
            let mut r = serde_json::json!({
                "rule": name, "operator": b["operator"], "particles": b["particles"],
                "leg_kinds": b["kinds"], "rank": rank, "directions": b["directions"],
                "rows": {"basis": b["rows_basis"], "exact_rank": b["rows_exact_rank"],
                         "default": d["labels"].as_array().map_or(1, |l| l.len().max(1))},
                "lorentz_monomial_row_pairs": {"basis": b["lorentz_monomials_basis"],
                         "exact_rank": b["lorentz_monomials_exact_rank"]},
                "distinct_lorentz_monomials": b["lorentz_monomials_rule"],
                "labels_default_form": d["labels"],
            });
            if rank > 1 && enumerations.contains_key(layout) {
                let o = occurs.get(&name).cloned().unwrap_or_default();
                r["graphs_with_the_rule_by_loops"] = serde_json::json!(o);
                r["exercised_by_a_run"] = serde_json::json!(!o.is_empty());
            }
            rules.push(r);
        }
        let above: Vec<serde_json::Value> = rules
            .iter()
            .filter(|r| r["rank"].as_u64().unwrap_or(0) > 1)
            .cloned()
            .collect();
        layouts.insert(
            layout.to_owned(),
            serde_json::json!({
                "rules_with_declared_slots": rules.len(),
                "rank_above_one": above,
                "rules": rules,
                "classes": classes,
                "enumerated": enumerations.contains_key(layout),
            }),
        );
    }
    // a table written again is compared byte for byte with the accepted one: another text needs a new format
    let v = serde_json::json!({
        "format": "gamma5-multiplet-rank-table/1",
        "forms": {"basis": "one row per (direction, Lorentz column), DESIGN 14.36 (d), 14.38 N2",
                  "exact_rank": "one row per pivot direction, DESIGN 14.3",
                  "default": "DESIGN 14.29: the basis form where it has at most four rows, else the exact-rank form"},
        "rank": "exact, over Q(i), on (canonical Lorentz monomial of the full split, coupling monomial)",
        "lorentz_monomial_row_pairs": "the sum over the rows of the form of the number of distinct canonical Lorentz monomials of the row",
        "largest_label_monomials": "per class and loop order, the largest product over a graph's labelled occurrences of the rows of the rule",
        "layouts": layouts,
    });
    if let Err(e) = std::fs::write(&out, serde_json::to_string_pretty(&v).expect("json")) {
        eprintln!("REFUSE out: {e}");
        return ExitCode::from(1);
    }
    ExitCode::SUCCESS
}

/// `m4 --model <file> [--fermion-sign 1|-1]`: rung M4
/// ([`feynkit_renorm::multiplet_check::m4`]).
fn m4_cmd(args: &[String]) -> ExitCode {
    let Some(model) = arg(args, "--model") else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let eta = arg(args, "--fermion-sign").and_then(|x| x.parse::<i64>().ok());
    let dx: serde_json::Value = match std::fs::read_to_string(&model)
        .map_err(|e| e.to_string())
        .and_then(|t| serde_json::from_str(&t).map_err(|e| e.to_string()))
    {
        Ok(v) => v,
        Err(e) => {
            eprintln!("REFUSE input: {model}: {e}");
            return ExitCode::from(1);
        }
    };
    let spec = Model::builtin("sm_one_family").expect("builtin model");
    let rep = match feynkit_renorm::multiplet_check::m4(&spec, &dx, eta) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("REFUSE m4: {e}");
            return ExitCode::from(1);
        }
    };
    println!(
        "M4 {model}: rules checked {}, comparisons {}, excluded {}, failures {}, fermion sign {}",
        rep.checked,
        rep.comparisons,
        rep.excluded.len(),
        rep.failures.len(),
        rep.fermion_sign
    );
    let mut why: std::collections::BTreeMap<&str, usize> = std::collections::BTreeMap::new();
    for (_, w) in &rep.excluded {
        let key = w.split(" of kind ").nth(1).unwrap_or(w.as_str());
        *why.entry(key).or_default() += 1;
    }
    println!("excluded by reason: {why:?}");
    for (r, w) in &rep.excluded {
        println!("EXCLUDED {r}: {w}");
    }
    for f in rep.failures.iter().take(30) {
        println!("FAIL {f}");
    }
    if rep.failures.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}

/// `premise --model <file> [--mj <MJ>]`: rungs M2 and M3 and, with MJ, O4
/// ([`feynkit_renorm::multiplet_check::m2_m3`], [`feynkit_renorm::multiplet_check::o4`]).
fn premise_cmd(args: &[String]) -> ExitCode {
    let Some(model) = arg(args, "--model") else {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    };
    let read = |p: &str| -> Result<serde_json::Value, String> {
        serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
            .map_err(|e| format!("{p}: {e}"))
    };
    let dx = match read(&model) {
        Ok(v) => v,
        Err(e) => {
            eprintln!("REFUSE input: {e}");
            return ExitCode::from(1);
        }
    };
    let spec = Model::builtin("sm_one_family").expect("builtin model");
    let mut fail = false;
    match feynkit_renorm::multiplet_check::m2_m3(&spec, &dx) {
        Ok(r) => {
            println!(
                "M2 {model}: rows {}, variations {} (the decision fields: {}), failures {}",
                r.rows,
                r.variations,
                feynkit_renorm::exact::decision_fields_text(),
                r.failures.iter().filter(|f| f.starts_with("M2")).count()
            );
            println!(
                "M3 {model}: identities {} (the decision fields: {}), failures {}; {:?}",
                r.identities,
                feynkit_renorm::exact::decision_fields_text(),
                r.failures.iter().filter(|f| f.starts_with("M3")).count(),
                r.normalisation
            );
            for f in r.failures.iter().take(20) {
                println!("FAIL {f}");
            }
            fail |= !r.failures.is_empty();
        }
        Err(e) => {
            eprintln!("REFUSE m2_m3: {e}");
            return ExitCode::from(1);
        }
    }
    if let Some(mj) = arg(args, "--mj") {
        let dm = match read(&mj) {
            Ok(v) => v,
            Err(e) => {
                eprintln!("REFUSE input: {e}");
                return ExitCode::from(1);
            }
        };
        match feynkit_renorm::multiplet_check::o4(&spec, &dx, &dm) {
            Ok((n, f)) => {
                println!("O4 {model}: charges compared {n}, failures {}", f.len());
                for x in f.iter().take(20) {
                    println!("FAIL {x}");
                }
                fail |= !f.is_empty();
            }
            Err(e) => {
                eprintln!("REFUSE o4: {e}");
                return ExitCode::from(1);
            }
        }
    }
    if fail {
        ExitCode::from(1)
    } else {
        ExitCode::SUCCESS
    }
}
