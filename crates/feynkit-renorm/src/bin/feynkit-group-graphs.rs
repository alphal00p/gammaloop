//! `feynkit-group-graphs`: the graphs of a group from a format-2 model
//! (`feynkit_renorm::group_graphs`), and their content comparison with a set
//! of DOT files written earlier.
//!
//! ```text
//! feynkit-group-graphs generate --model M --order L (--fields "B gh_B" | --particles "a b") --out DIR
//!                               [--allow-empty REASON] [--no-1pi] [--threads N]
//!                               [--max-vertex-loop-order 0 | --min-vertex-loop-order 1]
//! feynkit-group-graphs compare  --model NEW --old-model OLD --mapping MAP --order L --out DIR
//!                               --campaign ROOT [--campaign ROOT ...] [--class PREFIX ...] [--jobs N]
//! feynkit-group-graphs relabel-map --model M --plan PLAN.json --group ID --member "P1 P2 .." --rep-dots DIR --out DIR
//!     (the native graphs of an orbit member matched one to one, by content, to the representative's graphs with
//!     their external indices relabelled: DIR/map.json and DIR/dots/<native id>.dot)
//! feynkit-group-graphs orbits --plan PLAN.json (prints the orbit counts of feynkit_renorm::group_plan::orbit_summary)
//! feynkit-group-graphs generate ... --label-rewrite-off   (DIAGNOSTIC: a labelled model's labels not rewritten, ids
//!     stamped NOREWRITE, refused by the checker)
//! feynkit-group-graphs label-probe   --model M --out DIR   (the probe models of feynkit_renorm::label_probe)
//! feynkit-group-graphs check-labels  --model M --dots DIR [--allow-no-rewrite] [--out FILE]   (the DOT checker)
//! feynkit-group-graphs content-order --model M --dots DIR --out DIR2   (DOTs linked as <content rank>_<id>.dot)
//! feynkit-group-graphs same-graphs   --a DIR --b DIR   (DOTs byte-identical, graphs.json equal but `seconds`)
//!                               [--any-interface-order]   (the entries of a `num_interface` list may stand in another
//!                               order, feynkit_renorm::same_dot; such files are counted)
//! feynkit-group-graphs pair-content  --a DIR --b DIR   (graphs one to one by content, symmetry factor, Wick sign)
//! feynkit-group-graphs plan --model M --port-model NAME --order L --out PLAN.json --counts DIR
//!                               --tool-commit HASH --stages TSV [--model-name NAME] [--jobs N] [--chunk-graphs N]
//!                               [--copy-to FILE ...] [--no-count] [--refresh-seconds S]
//! feynkit-group-graphs plan     ... [--class-bases FILE]   (a model with an index-model block in the multiplet
//!                               formulation: the plan /3, feynkit_renorm::group_plan::plan3; --class-bases is
//!                               the class_bases.jsonl of the DOT-only mode; refused for a /2 plan, --no-orbits refused for /3)
//! feynkit-group-graphs dropped-classes --port-model NAME --out DIR [--model M --order L]   (feynkit_renorm::class_proofs:
//!                               the classes the enumeration drops, kinds i-a / i-b / ii / grading, with no-graph proofs)
//! feynkit-group-graphs plan | dropped-classes ... [--model-admission RECORD --model-admission-sha256 PIN]   (a
//!                               symbolic port at an order above the sealed ones needs the pre-use record, checked
//!                               on the model's very bytes before they are parsed; the plan /3 states the pin as
//!                               `model_admission_sha256`; feynkit_renorm::pre_use_route; there the port is
//!                               loaded by the consuming step's resolver classes::step_model(port, order, None),
//!                               feynkit_renorm::pre_use_route::plan_port)
//! feynkit-group-graphs plan | dropped-classes | plan3-check ... --composition-producer-sha256 HEX   (REQUIRED with a
//!                               record on the route: the TRUSTED composition, the sha256 of the composition's
//!                               producer report, stated outside the record; the record must name it, and its
//!                               report and store are read at the record's paths and checked;
//!                               ModelAdmissionCompositionAnchorOwed without it, ModelAdmissionCompositionNotAnchored
//!                               for another composition)
//! feynkit-group-graphs plan     ... --max-vertex-loop-order 0   (a plan /3 at order >= 2: the graphs whose vertices all
//!                               have loop order 0, feynkit_renorm::group_plan::vertex_cut; the header states the cut;
//!                               no pre-use record is needed and none may be stated; only the run of the plan and
//!                               plan3-check read such a plan, every other reader refuses it: VertexCutAlone; under
//!                               --stage-scope the classes outside the scope are not counted and stay pending)
//! feynkit-group-graphs class-list-equality --component-plan P2 --component-model MJ (--plan3 P3 | --multiplet-plan2 P)
//!                               --out FILE   (the multiplet class list = the component plan collapsed onto multiplets)
//! feynkit-group-graphs count-classes --model M --order L --dropped FILE --kind KIND --out FILE [--limit N] [--jobs J]
//!                               (graphs and generation time of the dropped classes of a kind without a no-graph proof)
//! feynkit-group-graphs empty-proofs --model M --port-model NAME --plan PLAN --out FILE (the classes of a multiplet
//!                               plan without a graph, decided by the routes of a /3 plan, each with its planted control)
//! feynkit-group-graphs plan-graphs --a PLAN --b PLAN --out FILE (two plans /3 of one order: the same classes, graph
//!                               counts, proof routes and refusals, class by class; the status pairs counted)
//! feynkit-group-graphs check-sealed-graphs --model M --seal TSV --seal-sha256 HEX --chunks TSV --chunks-sha256 HEX
//!                               --tree DIR --counts NEWDIR --out FILE [--jobs N]   (every graph of the seal once
//!                               against the vertex cut, feynkit_renorm::group_plan::sealed; a passed verdict writes the
//!                               count file of every class with graphs into the new directory; exit 2 on any refusal)
//! feynkit-group-graphs plan-seal --plan PLAN --model M --port-model NAME --stages TSV --class-bases FILE --seal TSV
//!                               --seal-sha256 HEX --chunks TSV --chunks-sha256 HEX --graphs VERDICT --roster TSV --out FILE
//!                               (a complete plan /3 of order three with the cut against the seal, class by class, against the
//!                               verdict on the sealed graphs with its roster, and against itself made anew from these
//!                               inputs, its proofs of emptiness included; the labels of the stages are not compared;
//!                               exit 2 on any difference)
//! feynkit-group-graphs joined-class --port-model NAME --model-a M --plan-a PLAN --classes-a DIR --model-b M --plan-b PLAN
//!                               --classes-b DIR --out NEWDIR [--class ID ...] (an order computed in two campaigns: the
//!                               sum of the two records of each class as the closing reads it, NEWDIR/ID.json,
//!                               feynkit_renorm::forest_keys::class_records::JOINED_CLASS_SCHEMA; without --class every
//!                               class that has a record; exit 2 on any refusal, and that class is not written)
//! ```
//!
//! EVERY subcommand reads its options through the one parser `feynkit_renorm::cli_args`: an option it does not declare
//! is REFUSED by name before any work (exit 2), and an option given and never read is refused after the run (exit 2).
//!
//! `--tool-commit` (plan, rung-z) is CHECKED, never trusted: the header states the BUILD's commit
//! (`feynkit_renorm::build_identity`, `GAMMALOOP_ID` at build time), and a caller's commit that is not the build's (or a
//! prefix of at least 7 characters of it) is refused `ToolCommitNotTheBuild`.
//!
//! `plan` writes the plan of ALL groups of the order step (`feynkit_renorm::group_plan`, format
//! `gamma5-twoloop-plan/1`): first with the cheap fields (counts `null`, `counts_complete: false`), then refreshed
//! (atomic replace, every `--refresh-seconds`, default 30) as the counts arrive; each count is kept in
//! `DIR/<group id>.json` (resumable: an existing count is read, not recomputed). `--copy-to` writes the same bytes
//! to further files (atomic replace each).
//!
//! `generate` writes `DIR/<id>.dot` and `DIR/graphs.json` (per graph: id, tuple, loops, symmetry factor, sign,
//! sha256 of the content keys); exit 2 on a refusal (`GroupError`, printed by name). The graphs are streamed: each is
//! written and listed as it arrives (`group_graphs::graph_content`, read from the diagram, not from its DOT) and
//! dropped; the listing is the one of the generation in memory byte for byte (`seconds` aside), and a refusal leaves
//! no DOT of the run behind. `--threads N` (default 1) runs the generator on N threads, the work on each diagram
//! (labels, DOT, checker, content keys, writing `<id>.dot`) in its workers; no DOT is held after it is written,
//! only the listing entries; the graphs, their ids, their DOT files and the listing do not depend on N.
//!
//! `compare` reads every `*.dot` below the campaign roots (each a `sets` directory of one run: the run is the
//! campaign root's label), groups them by class prefix (`<class>-<hex>.dot`), regenerates each class from NEW and
//! compares by content (vertex rules mapped old -> new by MAP, whose `old_sha256` / `new_sha256` must be those of
//! OLD and NEW, and whose rules must keep their roles), writing `DIR/<run>__<class>.json` (resumable: an existing
//! file is kept) and `DIR/summary.json`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::group_graphs::{
    Content, GraphContent, GroupError, GroupRequest, Legs, Scheme, content_key, dot,
    for_each_graph, for_each_graph_streamed_cut, generate_group, graph_content, rule_mapping,
    sha256_hex, split_class,
};
use rayon::prelude::*;
use feynkit_renorm::cli_args::Args;
use feynkit_renorm::group_plan::plan3::{Plan3Class, Plan3Header};
use feynkit_renorm::group_plan::vertex_cut::{VertexCut, whole_order_plan};
use serde_json::{Value, json};

type Res<T> = Result<T, String>;

fn main() {
    // The producers' fields of this process's OWN inputs, the engine's and the fits' window (prime offset 0); a STORE
    // a subcommand reads (tree-side) is bound from its producer report instead, never from this declaration; see
    // certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let code = match args.first().map(String::as_str) {
        Some("generate") => run(generate(&args[1..])),
        Some("compare") => run(compare(&args[1..])),
        Some("plan") => run(plan(&args[1..])),
        Some("orbits") => run(orbits(&args[1..])),
        Some("relabel-map") => run(relabel_map(&args[1..])),
        Some("label-probe") => run(label_probe_models(&args[1..])),
        Some("check-labels") => run(check_labels(&args[1..])),
        Some("content-order") => run(content_order(&args[1..])),
        Some("same-graphs") => run(same_graphs(&args[1..])),
        Some("pair-content") => run(pair_content(&args[1..])),
        Some("select-rule") => run(select_rule(&args[1..])),
        Some("dropped-classes") => run(dropped_classes_cmd(&args[1..])),
        Some("class-list-equality") => run(class_list_equality_cmd(&args[1..])),
        Some("empty-proofs") => run(empty_proofs_cmd(&args[1..])),
        Some("count-classes") => run(count_classes_cmd(&args[1..])),
        Some("count-summary") => run(count_summary_cmd(&args[1..])),
        Some("rung-z") => run(rung_z_cmd(&args[1..])),
        Some("tree-side") => run(tree_side_cmd(&args[1..])),
        Some("compare-class-data") => run(compare_class_data_cmd(&args[1..])),
        Some("read-class-record") => run(read_class_record_cmd(&args[1..])),
        Some("joined-class") => run(joined_class_cmd(&args[1..])),
        Some("plan3-check") => run(plan3_check_cmd(&args[1..])),
        Some("plan-graphs") => run(plan_graphs_cmd(&args[1..])),
        Some("check-sealed-graphs") => run(check_sealed_graphs_cmd(&args[1..])),
        Some("plan-seal") => run(plan_seal_cmd(&args[1..])),
        Some("networks") => run(networks(&args[1..])),
        Some("networks-verify") => run(networks_verify(&args[1..])),
        Some("ng-decode-check") => run(ng_decode_check_cmd(&args[1..])),
        Some("forms") => run(forms(&args[1..])),
        _ => {
            eprintln!(
                "usage: feynkit-group-graphs <generate|compare|plan> ... (see the module documentation)"
            );
            1
        }
    };
    std::process::exit(code);
}

/// Exit code of a subcommand: 0 on success, 2 on an error (printed) and 2 when an option was given and never
/// read (refused by name: `feynkit_renorm::cli_args`).
fn run(r: Res<()>) -> i32 {
    match r {
        Ok(()) => {
            let unread = feynkit_renorm::cli_args::unread_options();
            if unread.is_empty() {
                0
            } else {
                eprintln!(
                    "feynkit-group-graphs: option(s) {} given and never read by this subcommand: REFUSED (an accepted and ignored option is a defect)",
                    unread.join(", ")
                );
                2
            }
        }
        Err(e) => {
            eprintln!("feynkit-group-graphs: {e}");
            2
        }
    }
}


/// The keys of `generate` (its flags are passed at the call).
const GENERATE_KEYS: &[&str] = &[
    "model",
    "order",
    "fields",
    "particles",
    "out",
    "allow-empty",
    "threads",
    VERTEX_CUT_KEYS[0],
    VERTEX_CUT_KEYS[1],
];
/// The keys of `compare`.
const COMPARE_KEYS: &[&str] = &["model", "old-model", "mapping", "order", "out", "class", "jobs", "campaign"];
/// The keys of `plan`.
const PLAN_KEYS: &[&str] = &[
    "model", "order", "port-model", "out", "counts", "copy-to", "jobs", "chunk-graphs",
    "refresh-seconds", "model-name", "tool-commit", "stages", "class-bases", "stage-scope",
    "model-admission", "model-admission-sha256", "composition-producer-sha256",
    VERTEX_CUT_KEYS[0], VERTEX_CUT_KEYS[1],
];
/// The options of the vertex cut of a `/3` plan (`feynkit_renorm::group_plan::vertex_cut`): `0` for the first, or `1`
/// for the second (the complementary run).
const VERTEX_CUT_KEYS: [&str; 2] = ["max-vertex-loop-order", "min-vertex-loop-order"];

/// The vertex cut a command line states (absent: none).
fn stated_cut(a: &Args) -> Res<VertexCut> {
    VertexCut::parse(a.opt(VERTEX_CUT_KEYS[0])?, a.opt(VERTEX_CUT_KEYS[1])?).map_err(|e| format!("--{}: {e}", VERTEX_CUT_KEYS.join(", --")))
}

fn load(path: &str) -> Res<(String, Scheme, Arc<Model>)> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    load_text(path, text)
}

/// [`load`] on the text already read from `path` (the very bytes the pre-use check saw).
fn load_text(path: &str, text: String) -> Res<(String, Scheme, Arc<Model>)> {
    let scheme = Scheme::from_text(&text).map_err(|e| format!("{path}: {e}"))?;
    let model =
        Model::from_json(&text).map_err(|e| format!("{path}: FeynKit does not load it: {e}"))?;
    scheme
        .check_model(&model)
        .map_err(|e| format!("{path}: {e}"))?;
    Ok((text, scheme, Arc::new(model)))
}

/// The options of the pre-use route: the record file, its pin, and the trusted composition's producer report's sha256.
const PRE_USE_KEYS: [&str; 3] = ["model-admission", "model-admission-sha256", "composition-producer-sha256"];

/// The model of a subcommand that opens it for work (`plan`, `dropped-classes` with a model), loaded on the pre-use
/// route of `feynkit_renorm::pre_use_route`. At a sealed order the model is read as before (a stated pin or record
/// refused); at a higher order its bytes are read ONCE, the route decided by `order` and `port_name` and, on a symbolic
/// port, the record `--model-admission` checked with its pin `--model-admission-sha256` against those very bytes BEFORE
/// they are parsed; the model is then loaded from the same bytes. Returns the loaded model and the admitted pin. Under a
/// vertex cut (`cut`) no record is needed and none may be stated.
fn load_admitted(
    a: &Args,
    model_path: &str,
    port_name: &str,
    order: usize,
    cut: VertexCut,
) -> Res<((String, Scheme, Arc<Model>), Option<String>)> {
    use feynkit_renorm::pre_use_route::{Stated, admit, on_route};
    let order = u32::try_from(order).map_err(|e| format!("--order: {e}"))?;
    let stated = Stated {
        pin: a.opt(PRE_USE_KEYS[1])?,
        record: a.opt(PRE_USE_KEYS[0])?.map(Path::new),
        // The trusted composition, before any seal (the composition's files are read)
        composition_producer: a.opt(PRE_USE_KEYS[2])?,
        sealed: false,
        vertex_cut: cut,
    };
    if !on_route(order) {
        // a sealed order: nothing read by the route (a statement refused), the model loaded as before
        admit(order, port_name, &[], None, stated).map_err(|r| r.to_string())?;
        return Ok((load(model_path)?, None));
    }
    let bytes = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    // the plan writer holds no rank table: the record's own is compared by the runner
    let admitted = admit(order, port_name, &bytes, None, stated).map_err(|r| r.to_string())?;
    let text = String::from_utf8(bytes).map_err(|e| format!("{model_path}: {e}"))?;
    Ok((load_text(model_path, text)?, admitted.map(|x| x.pin)))
}

fn generate(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["no-1pi", "label-rewrite-off"], GENERATE_KEYS)?;
    let (_, mut scheme, model) = load(a.one("model")?)?;
    if a.flag("label-rewrite-off")? {
        // DIAGNOSTIC ONLY: the labels are left as the generator writes them, every graph id stamped
        eprintln!(
            "feynkit-group-graphs: --label-rewrite-off: a DIAGNOSTIC run, every graph stamped {} (refused by the checker)",
            feynkit_renorm::label_probe::NO_REWRITE_STAMP
        );
        scheme.label_rewrite_off = true;
    }
    let order: usize = a
        .one("order")?
        .parse()
        .map_err(|e| format!("--order: {e}"))?;
    let legs = match (a.opt("fields")?, a.opt("particles")?) {
        (Some(f), None) => Legs::Fields(f.split_whitespace().map(str::to_owned).collect()),
        (None, Some(p)) => Legs::Particles(p.split_whitespace().map(str::to_owned).collect()),
        _ => return Err("exactly one of --fields and --particles".into()),
    };
    let out = PathBuf::from(a.one("out")?);
    let threads = match a.opt("threads")? {
        None => 1,
        Some(t) => match t.parse::<usize>() {
            Ok(n) if n >= 1 => n,
            _ => return Err(format!("--threads: {t:?} is not a thread count >= 1")),
        },
    };
    let request = GroupRequest {
        order,
        legs,
        empty_reason: a.opt("allow-empty")?.map(str::to_owned),
        one_particle_irreducible: !a.flag("no-1pi")?,
    };
    let cut = stated_cut(&a)?;
    // streamed: every graph's DOT is written and its content read (from the diagram, not from the DOT) where the
    // generator builds it, in its workers when there are several, and the DOT is dropped there; only the listing
    // entries are held, listed in the generator's order. A refusal leaves no DOT of this run behind.
    let created = !out.exists();
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let t = std::time::Instant::now();
    let mut list = Vec::new();
    // the DOTs of this run (removed on a refusal) and the first write error, shared with the workers
    let written: Arc<std::sync::Mutex<Vec<PathBuf>>> = Arc::default();
    let failed: Arc<std::sync::Mutex<Option<String>>> = Arc::default();
    let (dir, wrote, fail) = (out.clone(), Arc::clone(&written), Arc::clone(&failed));
    let content_scheme = scheme.clone();
    let streamed = for_each_graph_streamed_cut(
        &model,
        &scheme,
        &request,
        cut,
        threads,
        move |diagram, id, dot| {
            let content = graph_content(diagram, &dot, &content_scheme)?;
            if let Err(e) = write_dot(&dir, id, &dot, &wrote) {
                let mut first = fail
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                if first.is_none() {
                    *first = Some(e.to_string());
                }
                return Err(GroupError::Dot("the listing stopped".into()));
            }
            Ok(content)
        },
        &mut |g, c: GraphContent| {
            list.push(json!({
                "id": g.id, "tuple": g.tuple, "loops": g.loops, "position": g.position,
                "symmetry_factor": g.symmetry_factor, "sign": g.sign,
                "content_sha256": c.content_sha256,
                "slot_content_sha256": c.slot_content_sha256,
                "vertex_rules": c.vertex_rules,
            }));
            Ok(())
        },
    );
    let failed = failed
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .take();
    let group = match (streamed, failed) {
        (Ok(group), None) => group,
        (streamed, failed) => {
            // the workers are done: `for_each_graph_streamed_cut` returns after the generator, which joins them
            for p in written
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .iter()
            {
                let _ = std::fs::remove_file(p);
            }
            if created {
                let _ = std::fs::remove_dir(&out);
            }
            return Err(match (failed, streamed) {
                (Some(e), _) => e,
                (None, Err(e)) => format!("REFUSED {e}"),
                (None, Ok(_)) => unreachable!("handled above"),
            });
        }
    };
    let seconds = t.elapsed().as_secs_f64();
    let mut listing = json!({
        "version": "feynkit-group-graphs/1",
        "group": group.name, "order": group.order, "ghost_number": group.ghost,
        "model_sha256": scheme.model_sha256, "tuples": group.tuples,
        "graphs_per_loop_count": group.per_loops, "graphs": list,
        "vetoed_bookkeeping_a_rules": group.vetoed_rules.len(),
        "empty_reason": group.empty_reason,
        "selection": "loops L=1..order separately; 1PI; self loops; no self-energy/tadpole/snail filter; total loop order = order; breaking = ghost number; ct_singular = 0; bookkeeping-A rules vetoed; split Lorentz spaces; Wick sign in class leg order; projector 1; numerator prefactor 1",
        "seconds": seconds,
    });
    // a cut only: which graphs of the order these are
    if let Some(words) = cut.selection() {
        listing["selection"] = json!(words);
        cut.stamp(&mut listing);
    }
    // a labelled model only (a model without labels keeps its listing byte for byte)
    if let Some(t) = &scheme.labels {
        listing["occurrence_labels"] = json!({
            "carrier": t.carrier.number(),
            "rewrite": if scheme.label_rewrite_off { "OFF (diagnostic: stamped, refused by the checker)" } else { "lab(<id>, <DOT vertex id>) before the DOT and its id; the DOT checker on every graph" },
            "rules": t.rules.iter().map(|(n, r)| (n.clone(), json!({"ids": r.ids}))).collect::<serde_json::Map<_, _>>(),
        });
    }
    std::fs::write(
        out.join("graphs.json"),
        serde_json::to_string_pretty(&listing).expect("json"),
    )
    .map_err(|e| e.to_string())?;
    println!(
        "group {}: {} graphs {:?} in {seconds:.1} s -> {}",
        group.name,
        list.len(),
        group.per_loops,
        out.display()
    );
    Ok(())
}

/// Writes `dot` to `DIR/<id>.dot` (the bytes of `std::fs::write`), the path recorded in `written` as soon as the
/// file is created: a file of this run, even one written in part, is removed with the others on a refusal.
fn write_dot(
    dir: &Path,
    id: &str,
    dot: &str,
    written: &std::sync::Mutex<Vec<PathBuf>>,
) -> std::io::Result<()> {
    use std::io::Write as _;
    let path = dir.join(format!("{id}.dot"));
    let mut file = std::fs::File::create(&path)?;
    written
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .push(path);
    file.write_all(dot.as_bytes())
}

fn content_of(
    text: &str,
    scheme: &Scheme,
    rename: &dyn Fn(&str) -> Result<String, GroupError>,
) -> Res<Content> {
    let g = dot::parse(text).map_err(|e| e.to_string())?;
    content_key(&g, scheme, rename).map_err(|e| e.to_string())
}

fn find_dots(root: &Path, out: &mut Vec<PathBuf>) -> Res<()> {
    for entry in std::fs::read_dir(root).map_err(|e| format!("{}: {e}", root.display()))? {
        let entry = entry.map_err(|e| e.to_string())?;
        let path = entry.path();
        let kind = entry.file_type().map_err(|e| e.to_string())?;
        if kind.is_dir() {
            find_dots(&path, out)?;
        } else if path.extension().is_some_and(|x| x == "dot") {
            out.push(path);
        }
    }
    Ok(())
}

fn compare(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], COMPARE_KEYS)?;
    let (_, new, model) = load(a.one("model")?)?;
    let old_text = std::fs::read_to_string(a.one("old-model")?).map_err(|e| e.to_string())?;
    let old = Scheme::from_text(&old_text).map_err(|e| format!("old model: {e}"))?;
    let mapping: Value = serde_json::from_str(
        &std::fs::read_to_string(a.one("mapping")?).map_err(|e| e.to_string())?,
    )
    .map_err(|e| format!("mapping: {e}"))?;
    let (rename_map, renamed) = rule_mapping(&mapping, &old, &new).map_err(|e| e.to_string())?;
    let order: usize = a
        .one("order")?
        .parse()
        .map_err(|e| format!("--order: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
    let only: BTreeSet<String> = a.many("class")?.into_iter().collect();
    let jobs: usize = a
        .opt("jobs")?
        .unwrap_or("1")
        .parse()
        .map_err(|e| format!("--jobs: {e}"))?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build()
        .map_err(|e| e.to_string())?;
    // (run, class) -> files
    let mut units: BTreeMap<(String, String), Vec<PathBuf>> = BTreeMap::new();
    for root in a.many("campaign")? {
        let root = PathBuf::from(root);
        let label = root
            .ancestors()
            .nth(2)
            .and_then(|p| p.file_name())
            .map(|s| s.to_string_lossy().into_owned())
            .unwrap_or_else(|| root.display().to_string());
        let mut files = Vec::new();
        find_dots(&root, &mut files)?;
        for f in files {
            let stem = f
                .file_stem()
                .expect("a file")
                .to_string_lossy()
                .into_owned();
            let class = stem
                .rsplit_once('-')
                .map(|(c, _)| c.to_owned())
                .ok_or(format!("{}: no <class>-<hex> name", f.display()))?;
            if only.is_empty() || only.contains(&class) {
                units.entry((label.clone(), class)).or_default().push(f);
            }
        }
    }
    eprintln!("compare: {} (run, class) units", units.len());
    let fields = new.fields();
    let rename = |r: &str| -> Result<String, GroupError> {
        rename_map
            .get(r)
            .cloned()
            .ok_or_else(|| GroupError::Dot(format!("rule {r} not in the mapping")))
    };
    let results: Vec<Value> = pool.install(|| {
        units
            .par_iter()
            .map(|((run, class), files)| {
                let path = out.join(format!("{run}__{class}.json"));
                if let Ok(text) = std::fs::read_to_string(&path)
                    && let Ok(v) = serde_json::from_str::<Value>(&text)
                {
                    return v;
                }
                let t = std::time::Instant::now();
                let v = compare_unit(run, class, files, &fields, &new, &model, order, &rename)
                    .unwrap_or_else(
                        |e| json!({"run": run, "class": class, "status": "error", "error": e}),
                    );
                let mut v = v;
                v["seconds"] = json!(t.elapsed().as_secs_f64());
                let _ = std::fs::write(&path, serde_json::to_string_pretty(&v).expect("json"));
                eprintln!("compare: {run} {class}: {}", v["status"]);
                v
            })
            .collect()
    });
    let mut by_status: BTreeMap<String, usize> = BTreeMap::new();
    for r in &results {
        *by_status
            .entry(r["status"].as_str().unwrap_or("?").to_owned())
            .or_default() += 1;
    }
    let summary = json!({
        "version": "feynkit-group-graphs-compare/1",
        "new_model_sha256": new.model_sha256, "old_model_sha256": old.model_sha256,
        "rules_renamed_by_mapping": renamed, "order": order,
        "units": results.len(), "by_status": by_status,
        "rows": results.iter().map(|r| json!({
            "run": r["run"], "class": r["class"], "status": r["status"],
            "campaign": r["campaign_graphs"], "generated": r["generated_graphs"],
            "slot_keys_equal": r["slot_keys_equal"], "error": r.get("error"),
        })).collect::<Vec<_>>(),
    });
    std::fs::write(
        out.join("summary.json"),
        serde_json::to_string_pretty(&summary).expect("json"),
    )
    .map_err(|e| e.to_string())?;
    println!("{}", serde_json::to_string(&by_status).expect("json"));
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn compare_unit(
    run: &str,
    class: &str,
    files: &[PathBuf],
    fields: &BTreeSet<String>,
    new: &Scheme,
    model: &Arc<Model>,
    order: usize,
    rename: &(dyn Fn(&str) -> Result<String, GroupError> + Sync),
) -> Res<Value> {
    let class_fields = split_class(class, fields).map_err(|e| e.to_string())?;
    // the campaign's graphs, by content
    let mut campaign: BTreeMap<(String, u64, Option<i64>), Vec<String>> = BTreeMap::new();
    let mut campaign_slots: BTreeMap<String, usize> = BTreeMap::new();
    let mut campaign_loops: BTreeMap<usize, usize> = BTreeMap::new();
    for f in files {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{}: {e}", f.display()))?;
        let c = content_of(&text, new, rename).map_err(|e| format!("{}: {e}", f.display()))?;
        *campaign_slots.entry(c.slot_key.clone()).or_default() += 1;
        *campaign_loops.entry(c.loops).or_default() += 1;
        campaign
            .entry((c.key, c.symmetry_factor, c.sign))
            .or_default()
            .push(
                f.file_name()
                    .expect("a file")
                    .to_string_lossy()
                    .into_owned(),
            );
    }
    let request = GroupRequest {
        order,
        legs: Legs::Fields(class_fields.clone()),
        empty_reason: None,
        one_particle_irreducible: true,
    };
    let mut generated: BTreeMap<(String, u64, Option<i64>), Vec<String>> = BTreeMap::new();
    let mut generated_slots: BTreeMap<String, usize> = BTreeMap::new();
    let identity = |r: &str| -> Result<String, GroupError> { Ok(r.to_owned()) };
    let result = for_each_graph(model, new, &request, &mut |g| {
        let parsed = dot::parse(&g.dot)?;
        let c = content_key(&parsed, new, &identity)?;
        *generated_slots.entry(c.slot_key.clone()).or_default() += 1;
        generated
            .entry((c.key, c.symmetry_factor, c.sign))
            .or_default()
            .push(g.id);
        Ok(())
    });
    let group = match result {
        Ok(g) => g,
        Err(e) => {
            return Ok(
                json!({"run": run, "class": class, "fields": class_fields, "status": "refused",
                "error": e.to_string(), "campaign_graphs": files.len(), "generated_graphs": 0,
                "campaign_per_loops": campaign_loops}),
            );
        }
    };
    let mut only_campaign = Vec::new();
    let mut only_generated = Vec::new();
    let keys: BTreeSet<_> = campaign.keys().chain(generated.keys()).cloned().collect();
    for k in keys {
        let (c, g) = (
            campaign.get(&k).cloned().unwrap_or_default(),
            generated.get(&k).cloned().unwrap_or_default(),
        );
        if c.len() > g.len() {
            only_campaign.push(json!({"key": k.0, "symmetry_factor": k.1, "sign": k.2,
                "campaign": c, "generated": g}));
        } else if g.len() > c.len() {
            only_generated.push(json!({"key": k.0, "symmetry_factor": k.1, "sign": k.2,
                "campaign": c, "generated": g}));
        }
    }
    let slot_diff = campaign_slots
        .iter()
        .filter(|(k, n)| generated_slots.get(*k) != Some::<&usize>(n))
        .count()
        + generated_slots
            .keys()
            .filter(|k| !campaign_slots.contains_key(*k))
            .count();
    let equal = only_campaign.is_empty() && only_generated.is_empty();
    Ok(json!({
        "run": run, "class": class, "fields": class_fields,
        "status": if equal { "equal" } else { "different" },
        "campaign_graphs": files.len(), "generated_graphs": group.per_loops.values().sum::<usize>(),
        "campaign_per_loops": campaign_loops, "generated_per_loops": group.per_loops,
        "ghost_number": group.ghost, "tuples": group.tuples.len(),
        "only_campaign": only_campaign, "only_generated": only_generated,
        "slot_keys_equal": slot_diff == 0, "slot_key_differences": slot_diff,
    }))
}

/// Writes `bytes` to `path` through a temporary file in the same directory and a rename.
fn write_atomic(path: &Path, bytes: &[u8]) -> Res<()> {
    let dir = path
        .parent()
        .filter(|d| !d.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let tmp = dir.join(format!(
        ".{}.tmp{}",
        path.file_name().and_then(|n| n.to_str()).unwrap_or("plan"),
        std::process::id()
    ));
    std::fs::write(&tmp, bytes).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

fn plan(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::{
        GroupCount, PlanHeader, count_group, plan_classes, plan_document, plan_groups, utc_now,
    };
    use std::sync::Mutex;
    let a = Args::parse(args, &["no-count", "no-orbits"], PLAN_KEYS)?;
    let model_path = a.one("model")?;
    // the pre-use route, decided by the run's order and port model and checked on the very bytes loaded, before
    // the model is parsed for work or a plan written
    let run_order: usize = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let cut = stated_cut(&a)?;
    cut.check_order(run_order)?;
    let ((model_text, scheme, model), admission) = load_admitted(&a, model_path, a.one("port-model")?, run_order, cut)?;
    let model_value: Value =
        serde_json::from_str(&model_text).map_err(|e| format!("{model_path}: {e}"))?;
    if feynkit_renorm::group_plan::plan3::is_multiplet_formulation(&model_value) {
        return plan3_run(&a, model_path, &model_text, &model_value, scheme, model, admission, cut);
    }
    if cut.is_cut() {
        return Err(format!("--{} are options of a /3 plan: REFUSED for this /2 plan", VERTEX_CUT_KEYS.join(" and --")));
    }
    if admission.is_some() {
        return Err(format!(
            "{}: a /2 plan has no place for the pre-use pin (a symbolic run at this order is planned in /3): REFUSED",
            feynkit_renorm::pre_use_route::PLAN_HAS_NO_PIN
        ));
    }
    if a.opt("class-bases")?.is_some() {
        return Err(
            "--class-bases is an option of a /3 plan (a model with an index-model block in the multiplet formulation): REFUSED for this /2 plan"
                .into(),
        );
    }
    if a.opt("stage-scope")?.is_some() {
        return Err("--stage-scope is an option of a /3 plan: REFUSED for this /2 plan".into());
    }
    let order: usize = a
        .one("order")?
        .parse()
        .map_err(|e| format!("--order: {e}"))?;
    let port_name = a.one("port-model")?;
    let port = feynkit_renorm::spec::Model::builtin(port_name)
        .map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let counts_dir = PathBuf::from(a.one("counts")?);
    let copies: Vec<PathBuf> = a.many("copy-to")?.into_iter().map(PathBuf::from).collect();
    let jobs: usize = a
        .opt("jobs")?
        .unwrap_or("1")
        .parse()
        .map_err(|e| format!("--jobs: {e}"))?;
    let max_chunk: usize = a
        .opt("chunk-graphs")?
        .unwrap_or("5000")
        .parse()
        .map_err(|e| format!("--chunk-graphs: {e}"))?;
    let refresh: f64 = a
        .opt("refresh-seconds")?
        .unwrap_or("30")
        .parse()
        .map_err(|e| format!("--refresh-seconds: {e}"))?;
    let model_name = a.opt("model-name")?.map(str::to_owned).unwrap_or_else(|| {
        Path::new(model_path)
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("model")
            .to_owned()
    });
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let mut header = PlanHeader {
        generated_utc: utc_now(),
        order,
        model_name,
        model_sha256: scheme.model_sha256.clone(),
        port_model: port_name.to_owned(),
        // the header states the BUILD's commit; the caller's --tool-commit is checked against it (mu_join 1 (c))
        tool_commit: feynkit_renorm::build_identity::checked_tool_commit(a.one("tool-commit")?)?.to_owned(),
        tool_binary_sha256: sha256_hex(&std::fs::read(&exe).map_err(|e| e.to_string())?),
        max_graphs_per_chunk: max_chunk,
        stages: Value::Null,
    };
    let classes = plan_classes(&port)?;
    let model_text =
        std::fs::read_to_string(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let extras = feynkit_renorm::group_plan::particle_extras(&model_text)?;
    let mut groups = plan_groups(&port, &scheme, &extras, &classes);
    if a.flag("no-orbits")? {
        // validation only: every member of an orbit its own group (orbit of size 1), so that a run computes
        // the members directly
        groups = groups
            .into_iter()
            .flat_map(|g| {
                if g.orbit.len() <= 1 {
                    return vec![g];
                }
                g.orbit
                    .iter()
                    .map(|m| {
                        let mut x = g.clone();
                        x.id = feynkit_renorm::group_plan::group_id(&g.class_fields, &m.components);
                        x.tuple = m.components.clone();
                        x.legs = g
                            .class_fields
                            .iter()
                            .zip(&m.components)
                            .map(|(f, p)| {
                                (
                                    f.clone(),
                                    p.clone(),
                                    scheme.particles.get(p).is_some_and(|i| i.pdg < 0),
                                )
                            })
                            .collect();
                        x.leg_extras = m
                            .components
                            .iter()
                            .map(|p| {
                                extras
                                    .get(p)
                                    .map(|e| (e.component.clone(), e.representation.clone()))
                                    .unwrap_or((Value::Null, Value::Null))
                            })
                            .collect();
                        x.orbit = vec![feynkit_renorm::group_plan::OrbitMember {
                            components: m.components.clone(),
                            permutation: (0..m.components.len()).collect(),
                            sign: 1,
                        }];
                        x
                    })
                    .collect()
            })
            .collect();
    }
    let (stages, stages_header) = stage_table(a.one("stages")?, &classes)?;
    for g in &mut groups {
        g.stage = stages.get(&sorted_fields(&g.class_fields)).cloned();
    }
    header.stages = stages_header;
    for ghost in [0, 1] {
        let c: Vec<_> = classes.iter().filter(|(g, _)| *g == ghost).collect();
        let gs: Vec<_> = groups.iter().filter(|g| g.ghost_number == ghost).collect();
        eprintln!(
            "ghost number {ghost}: {} classes ({} with a source leg), {} groups, {} classes refused before generation",
            c.len(),
            gs.iter()
                .filter(|g| g.has_source())
                .map(|g| &g.class_id)
                .collect::<BTreeSet<_>>()
                .len(),
            gs.iter().filter(|g| g.refusal.is_none()).count(),
            gs.iter().filter(|g| g.refusal.is_some()).count()
        );
    }
    for g in groups.iter().filter(|g| g.refusal.is_some()) {
        eprintln!(
            "refused before generation: {}: {}",
            g.class_id,
            g.refusal.as_deref().unwrap_or("")
        );
    }
    std::fs::create_dir_all(&counts_dir).map_err(|e| format!("{}: {e}", counts_dir.display()))?;
    let count_file = |id: &str| counts_dir.join(format!("{id}.json"));
    let mut counts: BTreeMap<String, GroupCount> = BTreeMap::new();
    for g in &groups {
        if let Ok(text) = std::fs::read_to_string(count_file(&g.id))
            && let Ok(v) = serde_json::from_str::<Value>(&text)
            && v["id"].as_str() == Some(g.id.as_str())
            && v["model_sha256"].as_str() == Some(scheme.model_sha256.as_str())
            && v["order"].as_u64() == Some(order as u64)
            && let Some(c) = GroupCount::from_json(&v)
        {
            counts.insert(g.id.clone(), c);
        }
    }
    let write_plan = |counts: &BTreeMap<String, GroupCount>, header: &PlanHeader| -> Res<()> {
        let mut h = header.clone();
        h.generated_utc = utc_now();
        let doc = plan_document(&h, &classes, &groups, counts);
        let bytes = serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n";
        write_atomic(&out, bytes.as_bytes())?;
        for c in &copies {
            write_atomic(c, bytes.as_bytes())?;
        }
        Ok(())
    };
    write_plan(&counts, &header)?;
    eprintln!(
        "{} plan v1 written ({} of {} groups counted from {})",
        utc_now(),
        counts.len(),
        groups.len(),
        counts_dir.display()
    );
    if a.flag("no-count")? {
        return Ok(());
    }
    let mut todo: Vec<&feynkit_renorm::group_plan::PlanGroup> = groups
        .iter()
        .filter(|g| g.refusal.is_none() && !counts.contains_key(&g.id))
        .collect();
    todo.sort_by_key(|g| (g.class_fields.len(), g.id.clone()));
    let state = Mutex::new((counts, std::time::Instant::now()));
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(jobs)
        .build()
        .map_err(|e| e.to_string())?;
    let failures: Mutex<Vec<String>> = Mutex::new(Vec::new());
    pool.install(|| {
        todo.par_iter().with_max_len(1).for_each(|g| {
            let c = count_group(&model, &scheme, order, g);
            let mut v = c.to_json(&g.id);
            v["model_sha256"] = json!(scheme.model_sha256);
            v["order"] = json!(order);
            let r = serde_json::to_string(&v)
                .map_err(|e| e.to_string())
                .and_then(|t| write_atomic(&count_file(&g.id), (t + "\n").as_bytes()));
            if let Err(e) = r {
                failures
                    .lock()
                    .expect("lock")
                    .push(format!("{}: {e}", g.id));
            }
            eprintln!(
                "{} counted {}: {}",
                utc_now(),
                g.id,
                match &c {
                    GroupCount::Counted { per_loops, seconds } =>
                        format!("{per_loops:?} in {seconds:.1} s"),
                    GroupCount::Error { message, .. } => format!("ERROR {message}"),
                }
            );
            let mut st = state.lock().expect("lock");
            st.0.insert(g.id.clone(), c);
            if st.1.elapsed().as_secs_f64() >= refresh {
                if let Err(e) = write_plan(&st.0, &header) {
                    failures.lock().expect("lock").push(format!("plan: {e}"));
                }
                st.1 = std::time::Instant::now();
            }
        });
    });
    let st = state.into_inner().expect("lock");
    write_plan(&st.0, &header)?;
    let f = failures.into_inner().expect("lock");
    if !f.is_empty() {
        return Err(format!("{} write failures: {}", f.len(), f.join("; ")));
    }
    eprintln!("{} plan final: {} groups counted", utc_now(), st.0.len());
    Ok(())
}

/// The class fields sorted (the key of the stage table).
fn sorted_fields(c: &[String]) -> Vec<String> {
    let mut v = c.to_vec();
    v.sort();
    v
}

/// The stage table of a plan (`--stages`): the stage of every class and the header record (`/2` and `/3`).
fn stage_table(stages_path: &str, classes: &[(i32, Vec<String>)]) -> Res<(BTreeMap<Vec<String>, String>, Value)> {
    let stages_text =
        std::fs::read_to_string(stages_path).map_err(|e| format!("{stages_path}: {e}"))?;
    let stages = feynkit_renorm::group_plan::read_stages(&stages_text)?;
    let sorted = sorted_fields;
    let plan_classes_sorted: BTreeSet<Vec<String>> =
        classes.iter().map(|(_, c)| sorted(c)).collect();
    let missing: Vec<String> = classes
        .iter()
        .filter(|(_, c)| !stages.contains_key(&sorted(c)))
        .map(|(_, c)| c.join(" "))
        .collect();
    let extra: Vec<String> = stages
        .keys()
        .filter(|c| !plan_classes_sorted.contains(*c))
        .map(|c| c.join(" "))
        .collect();
    eprintln!(
        "stages: {} classes of the plan not in the table {missing:?}; {} table classes not in the plan {extra:?}",
        missing.len(),
        extra.len()
    );
    let stages_header = json!({
        "file_sha256": sha256_hex(stages_text.as_bytes()),
        "order": feynkit_renorm::group_plan::STAGE_ORDER,
        "rule": "every group of a class inherits the class's stage; the runner takes the stages in this order, then increasing estimated cost; a class missing from the table is 'unlisted' and scheduled last; a stage never skips a group",
        "labels": {
            "1": "ghost number 0",
            "2a": "ghost number 1, first part",
            "2b": "ghost number 1, second part",
            "2c": "ghost number 1, third part",
            "4": "ghost number 1, fourth part",
            "5": "ghost number 1, last part",
        },
        "plan_classes_missing_from_table": missing,
        "table_classes_not_in_plan": extra,
    });
    Ok((stages, stages_header))
}

/// What the classes of a plan `/3` are decided from: the model, the class authority `--port-model`, the stage table
/// `--stages` and the class bases `--class-bases`, each read once.
struct Plan3Inputs {
    port_name: String,
    port: feynkit_renorm::spec::Model,
    scheme: Scheme,
    model_fingerprint: String,
    index_model_sha256: String,
    rules: feynkit_renorm::empty_groups::RuleSet,
    /// Route 4 of the proofs (`one-loop-cycle`): the model file read by the route's own reader.
    cycle: feynkit_renorm::one_loop_route::CycleRules,
    /// The header's record of the stage table.
    stages: Value,
    /// Every class of the port model, before any count.
    classes: Vec<Plan3Class>,
    /// The sha256 of the class bases and their lines by class.
    bases: Option<(String, BTreeMap<String, feynkit_renorm::networks::formats::ClassBasisLine>)>,
}

impl Plan3Inputs {
    fn read(a: &Args, model_path: &str, model_text: &str, model_value: &Value, scheme: Scheme, model: &Model, order: usize) -> Res<Self> {
        use feynkit_renorm::networks::formats::ClassBasisLine;
        let port_name = a.one("port-model")?;
        // on the pre-use route the consuming step's own resolver (classes::step_model(port, order, None)); off it
        // Model::builtin as before (feynkit_renorm::pre_use_route::plan_port)
        let port = feynkit_renorm::pre_use_route::plan_port(
            port_name,
            u32::try_from(order).map_err(|e| format!("--order: {e}"))?,
        )?;
        let validated = feynkit_renorm::index_model::admit_for_run(model_value)
            .map_err(|e| format!("{model_path}: the index model is not admitted for a run: {} ({e})", e.name()))?;
        let index_model_sha256 = validated
            .fingerprint
            .clone()
            .ok_or("a /3 plan needs the index-model block")?;
        let classes = feynkit_renorm::group_plan::plan_classes(&port)?;
        let (table, stages) = stage_table(a.one("stages")?, &classes)?;
        let classes = feynkit_renorm::group_plan::plan3::plan3_classes(&port, &scheme, &validated, &classes, &table);
        let ids: BTreeSet<&str> = classes.iter().map(|c| c.id.as_str()).collect();
        let bases = match a.opt("class-bases")? {
            None => None,
            Some(p) => {
                let text = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
                let mut m = BTreeMap::new();
                for (i, l) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
                    let v: Value = serde_json::from_str(l).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
                    let line = ClassBasisLine::read(&v).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
                    if !ids.contains(line.class.as_str()) {
                        return Err(format!("{p}:{}: class {} is not a class of the plan", i + 1, line.class));
                    }
                    if m.insert(line.class.clone(), line).is_some() {
                        return Err(format!("{p}:{}: a second line for one class", i + 1));
                    }
                }
                Some((sha256_hex(text.as_bytes()), m))
            }
        };
        Ok(Self {
            port_name: port_name.to_owned(),
            port,
            model_fingerprint: model.fingerprint().to_string(),
            index_model_sha256,
            rules: feynkit_renorm::empty_groups::RuleSet::from_text(model_text)?,
            cycle: feynkit_renorm::one_loop_route::CycleRules::from_text(model_text)?,
            scheme,
            stages,
            classes,
            bases,
        })
    }

    /// `h` with every statement that follows from these inputs.
    fn header(&self, h: Plan3Header) -> Plan3Header {
        Plan3Header {
            model_sha256: self.scheme.model_sha256.clone(),
            model_fingerprint: self.model_fingerprint.clone(),
            index_model_sha256: self.index_model_sha256.clone(),
            port_model: self.port_name.clone(),
            stages: self.stages.clone(),
            class_bases_sha256: self.bases.as_ref().map(|(s, _)| s.clone()),
            ..h
        }
    }

    /// The status of the class `c` of a plan with the header `h` from its count.
    fn decide(
        &self,
        c: &mut Plan3Class,
        h: &Plan3Header,
        count: Option<&feynkit_renorm::group_plan::GroupCount>,
    ) {
        use feynkit_renorm::group_plan::plan3::{ProofContext, decide};
        let ctx = ProofContext { port: &self.port, scheme: &self.scheme, rules: &self.rules, cycle: Some(&self.cycle) };
        let line = self.bases.as_ref().map(|(_, m)| m.get(&c.id));
        decide(c, h, count, line, &ctx);
    }
}

/// `plan` for a model in the multiplet formulation: the plan `/3` (`feynkit_renorm::group_plan::plan3`), one group per
/// class, the three-valued class status; `--class-bases FILE` (the `class_bases.jsonl` of the DOT-only mode, read with
/// its strict reader) decides the generated classes, without it they stay pending. Counts are kept per class in
/// `DIR/<class id>.json` (resumable). `admission`: the pre-use pin [`load_admitted`] checked, stamped as the header's
/// `model_admission_sha256` (`None`: no key, the plan's bytes as before). `cut`: the vertex cut
/// (`--max-vertex-loop-order 0`): only the graphs without a counterterm vertex are generated, counted and planned,
/// each checked.
#[allow(clippy::too_many_arguments)]
fn plan3_run(
    a: &Args,
    model_path: &str,
    model_text: &str,
    model_value: &Value,
    scheme: Scheme,
    model: Arc<Model>,
    admission: Option<String>,
    cut: VertexCut,
) -> Res<()> {
    use feynkit_renorm::group_plan::plan3::{Plan3, count_class};
    use feynkit_renorm::group_plan::{GroupCount, StageScope, utc_now};
    use std::sync::Mutex;
    if a.flag("no-orbits")? {
        return Err("--no-orbits: a /3 plan has no orbit (one group per class): REFUSED".into());
    }
    let order: usize = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let counts_dir = PathBuf::from(a.one("counts")?);
    let copies: Vec<PathBuf> = a.many("copy-to")?.into_iter().map(PathBuf::from).collect();
    let jobs: usize = a.opt("jobs")?.unwrap_or("1").parse().map_err(|e| format!("--jobs: {e}"))?;
    let max_chunk: usize = a
        .opt("chunk-graphs")?
        .unwrap_or("5000")
        .parse()
        .map_err(|e| format!("--chunk-graphs: {e}"))?;
    let refresh: f64 = a
        .opt("refresh-seconds")?
        .unwrap_or("30")
        .parse()
        .map_err(|e| format!("--refresh-seconds: {e}"))?;
    let model_name = a.opt("model-name")?.map(str::to_owned).unwrap_or_else(|| {
        Path::new(model_path).file_stem().and_then(|s| s.to_str()).unwrap_or("model").to_owned()
    });
    // the header states the BUILD's commit; the caller's --tool-commit is checked against it (mu_join 1 (c))
    let tool_commit = feynkit_renorm::build_identity::checked_tool_commit(a.one("tool-commit")?)?.to_owned();
    let no_count = a.flag("no-count")?;
    let inputs = Plan3Inputs::read(a, model_path, model_text, model_value, scheme, &model, order)?;
    let mut cls = inputs.classes.clone();
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let header = inputs.header(Plan3Header {
        generated_utc: utc_now(),
        order,
        model_name,
        model_sha256: String::new(),
        model_fingerprint: String::new(),
        index_model_sha256: String::new(),
        port_model: String::new(),
        tool_commit,
        tool_binary_sha256: sha256_hex(&std::fs::read(&exe).map_err(|e| e.to_string())?),
        max_graphs_per_chunk: max_chunk,
        stages: Value::Null,
        class_bases_sha256: None,
        // The run's stage scope (`--stage-scope`, default full: no stamp; the plan lists every class)
        stage_scope: a.opt("stage-scope")?.map_or(Ok(StageScope::Full), StageScope::parse)?,
        // the pin checked against the loaded bytes before this header existed
        model_admission_sha256: admission,
        vertex_cut: cut,
    });
    let model_sha256 = &header.model_sha256;
    std::fs::create_dir_all(&counts_dir).map_err(|e| format!("{}: {e}", counts_dir.display()))?;
    let count_file = |id: &str| counts_dir.join(format!("{id}.json"));
    let mut counts: BTreeMap<String, GroupCount> = BTreeMap::new();
    // a class the plan does not need (under a cut: outside the stage scope) stays pending, whatever a count file says
    for c in cls.iter().filter(|c| header.needs(c)) {
        if let Ok(text) = std::fs::read_to_string(count_file(&c.id))
            && let Ok(v) = serde_json::from_str::<Value>(&text)
            && v["id"].as_str() == Some(c.id.as_str())
            && v["model_sha256"].as_str() == Some(model_sha256.as_str())
            && v["order"].as_u64() == Some(order as u64)
            && VertexCut::read_stamp(&v) == Ok(cut)
            && let Some(x) = GroupCount::from_json(&v)
        {
            counts.insert(c.id.clone(), x);
        }
    }
    for c in cls.iter_mut().filter(|c| header.needs(c)) {
        inputs.decide(c, &header, counts.get(&c.id));
    }
    let write_plan = |cls: &[feynkit_renorm::group_plan::plan3::Plan3Class]| -> Res<()> {
        let mut h = header.clone();
        h.generated_utc = utc_now();
        let doc = Plan3 { header: h, classes: cls.to_vec() }.to_json();
        let bytes = serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n";
        write_atomic(&out, bytes.as_bytes())?;
        for c in &copies {
            write_atomic(c, bytes.as_bytes())?;
        }
        Ok(())
    };
    write_plan(&cls)?;
    eprintln!("{} plan /3 written ({} of {} classes counted)", utc_now(), counts.len(), cls.len());
    if no_count {
        return Ok(());
    }
    let todo: Vec<usize> = cls
        .iter()
        .enumerate()
        .filter(|(_, c)| c.before.is_none() && !counts.contains_key(&c.id) && header.needs(c))
        .map(|(i, _)| i)
        .collect();
    let state = Mutex::new((cls, std::time::Instant::now()));
    let failures: Mutex<Vec<String>> = Mutex::new(Vec::new());
    let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build().map_err(|e| e.to_string())?;
    pool.install(|| {
        todo.par_iter().with_max_len(1).for_each(|i| {
            let c0 = state.lock().expect("lock").0[*i].clone();
            let x = count_class(&model, &inputs.scheme, order, &c0, cut);
            let mut v = x.to_json(&c0.id);
            v["model_sha256"] = json!(model_sha256);
            v["order"] = json!(order);
            cut.stamp(&mut v);
            if let Err(e) = serde_json::to_string(&v)
                .map_err(|e| e.to_string())
                .and_then(|t| write_atomic(&count_file(&c0.id), (t + "\n").as_bytes()))
            {
                failures.lock().expect("lock").push(format!("{}: {e}", c0.id));
            }
            eprintln!("{} counted {}: {:?}", utc_now(), c0.id, x.total());
            let mut st = state.lock().expect("lock");
            inputs.decide(&mut st.0[*i], &header, Some(&x));
            if st.1.elapsed().as_secs_f64() >= refresh {
                if let Err(e) = write_plan(&st.0) {
                    failures.lock().expect("lock").push(format!("plan: {e}"));
                }
                st.1 = std::time::Instant::now();
            }
        });
    });
    let (cls, _) = state.into_inner().expect("lock");
    write_plan(&cls)?;
    let f = failures.into_inner().expect("lock");
    if !f.is_empty() {
        return Err(format!("{} write failures: {}", f.len(), f.join("; ")));
    }
    let doc = Plan3 { header: header.clone(), classes: cls }.to_json();
    eprintln!("{} plan /3 final: {}", utc_now(), doc["totals"]);
    Ok(())
}

/// `dropped-classes --port-model NAME --out DIR [--model M --order L]`: every candidate class the port's enumeration
/// drops, per ghost number 0 and 1, in its kind (`feynkit_renorm::class_proofs`: i-a, i-b, ii, grading):
/// `DIR/dropped_classes.jsonl` and `DIR/dropped_classes_summary.json`. With a model file (format 2 with the block,
/// admitted for a run): per class its tuple and the proof that no graph exists (declared gradings, else the charge
/// route at order L); exit 2 if a class of a kind that requires no graph has no proof (the files are written).
fn dropped_classes_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::class_proofs::{dropped_classes, dropped_summary, with_model_proofs};
    let mut keys = vec!["port-model", "out", "model", "order"];
    keys.extend(PRE_USE_KEYS);
    let a = Args::parse(args, &[], &keys)?;
    let port_name = a.one("port-model")?;
    let out = PathBuf::from(a.one("out")?);
    // the supplied model's pre-use route first, before the port model or the model is loaded for work
    let on_model = match (a.opt("model")?, a.opt("order")?) {
        (Some(m), Some(o)) => {
            let order: usize = o.parse().map_err(|e| format!("--order: {e}"))?;
            // the supplied model on the pre-use route, checked on the very bytes loaded before it is parsed
            let ((text, scheme, _), admission) = load_admitted(&a, m, port_name, order, VertexCut::Uncut)?;
            let v: Value = serde_json::from_str(&text).map_err(|e| format!("{m}: {e}"))?;
            let validated = feynkit_renorm::index_model::admit_for_run(&v)
                .map_err(|e| format!("{m}: not admitted for a run: {} ({e})", e.name()))?;
            let block = validated.block.clone().ok_or_else(|| format!("{m}: no index-model block"))?;
            let rules = feynkit_renorm::empty_groups::RuleSet::from_text(&text)?;
            Some((scheme, rules, block, order, sha256_hex(text.as_bytes()), admission))
        }
        (None, None) => {
            let mut stated = false;
            for k in PRE_USE_KEYS {
                stated |= a.opt(k)?.is_some();
            }
            if stated {
                return Err(format!(
                    "{}: --{} go with --model and --order (no model is opened): REFUSED",
                    feynkit_renorm::pre_use_route::STATED_NOT_REQUIRED,
                    PRE_USE_KEYS.join(", --"),
                ));
            }
            None
        }
        _ => return Err("--model and --order go together".into()),
    };
    let port = match &on_model {
        // with a model at its order, the plan's port (feynkit_renorm::pre_use_route::plan_port: the consuming
        // step's resolver on the route, Model::builtin off it)
        Some((_, _, _, order, _, _)) => feynkit_renorm::pre_use_route::plan_port(
            port_name,
            u32::try_from(*order).map_err(|e| format!("--order: {e}"))?,
        )?,
        // without a model: as before
        None => feynkit_renorm::spec::Model::builtin(port_name)
            .map_err(|e| format!("--port-model {port_name:?}: {e}"))?,
    };
    let mut per = Vec::new();
    let mut lines = String::new();
    for ghost in [0, 1] {
        let kept = feynkit_renorm::orders::model_fit_classes(&port, ghost).map_err(|e| e.to_string())?.len();
        let (mut d, candidates) = dropped_classes(&port, ghost)?;
        if let Some((scheme, rules, block, order, _, _)) = &on_model {
            with_model_proofs(&mut d, &port, scheme, rules, block, *order)?;
        }
        for x in &d {
            lines.push_str(&serde_json::to_string(&x.to_json()).map_err(|e| e.to_string())?);
            lines.push('\n');
        }
        per.push((ghost, candidates, kept, d));
    }
    let mut summary = dropped_summary(&per);
    summary["port_model"] = json!(port_name);
    summary["model_sha256"] = json!(on_model.as_ref().map(|m| m.4.clone()));
    // the checked pre-use pin, only when the route admitted one (a summary without it as before)
    if let Some(pin) = on_model.as_ref().and_then(|m| m.5.clone()) {
        summary[feynkit_renorm::group_plan::plan3::MODEL_ADMISSION_FIELD] = json!(pin);
    }
    summary["dropped_classes_jsonl_sha256"] = json!(sha256_hex(lines.as_bytes()));
    write_atomic(&out.join("dropped_classes.jsonl"), lines.as_bytes())?;
    write_atomic(
        &out.join("dropped_classes_summary.json"),
        (serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())? + "\n").as_bytes(),
    )?;
    println!("{}", serde_json::to_string_pretty(&summary["by_ghost_number"]).map_err(|e| e.to_string())?);
    let unproved: Vec<&Value> = summary["by_ghost_number"]
        .as_object()
        .into_iter()
        .flat_map(|m| m.values())
        .filter_map(|g| g["no_graph_required_and_NOT_proved"].as_array())
        .flatten()
        .collect();
    if on_model.is_some() && !unproved.is_empty() {
        return Err(format!("{} classes that require no graph have no proof: {unproved:?}", unproved.len()));
    }
    Ok(())
}

/// `class-list-equality --component-plan P2 --component-model MJ (--plan3 P3 | --multiplet-plan2 P) --out FILE`:
/// the multiplet class list against the component plan collapsed onto multiplets
/// (`feynkit_renorm::class_proofs::class_list_equality`); exit 2 on a difference (the record is written).
fn class_list_equality_cmd(args: &[String]) -> Res<()> {
    let a = Args::parse(
        args,
        &[],
        &["component-plan", "component-model", "plan3", "multiplet-plan2", "out"],
    )?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let comp_plan = whole_order_plan(&read(a.one("component-plan")?)?, "--component-plan")?;
    let comp_model = read(a.one("component-model")?)?;
    let (classes, source) = match (a.opt("plan3")?, a.opt("multiplet-plan2")?) {
        (Some(p), None) => {
            let text = read(p)?;
            let plan = feynkit_renorm::group_plan::plan3::Plan3::read(&text).map_err(|e| format!("{p}: {e}"))?;
            (
                plan.classes.iter().map(|c| (c.ghost_number, c.class_fields.clone())).collect::<Vec<_>>(),
                format!("plan /3 sha256 {}", sha256_hex(text.as_bytes())),
            )
        }
        (None, Some(p)) => {
            let text = read(p)?;
            let v: Value = serde_json::from_str(&text).map_err(|e| format!("{p}: {e}"))?;
            (
                feynkit_renorm::class_proofs::classes_of_multiplet_plan2(&v)?,
                format!("a /2 plan of a model in the multiplet formulation, sha256 {}", sha256_hex(text.as_bytes())),
            )
        }
        _ => return Err("exactly one of --plan3 and --multiplet-plan2".into()),
    };
    let out = PathBuf::from(a.one("out")?);
    let r = feynkit_renorm::class_proofs::class_list_equality(&classes, &source, &comp_plan, &comp_model);
    let record = match &r {
        Ok(v) => v.clone(),
        Err(e) => json!({"refused": e}),
    };
    write_atomic(&out, (serde_json::to_string_pretty(&record).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    match r {
        Ok(v) => {
            println!("class-list equality: EQUAL ({} classes)", v["multiplet_classes"]);
            Ok(())
        }
        Err(e) => Err(e),
    }
}

/// Orbits and relabelling belong to a component plan: a `/3` plan (one group per class, no orbit) is refused.
fn refuse_plan3(plan: &Value) -> Res<()> {
    if plan["format"] == feynkit_renorm::group_plan::plan3::PLAN3_FORMAT {
        return Err(format!(
            "a {} plan has no orbit (one group per class): REFUSED by this subcommand",
            feynkit_renorm::group_plan::plan3::PLAN3_FORMAT
        ));
    }
    Ok(())
}

/// `empty-proofs --model M --port-model NAME --plan PLAN --out FILE`: every class of PLAN (a `/2` plan of a model
/// in the multiplet formulation) without a graph or refused before generation, decided by the routes of a `/3`
/// plan on M, each with its planted control (`feynkit_renorm::class_proofs::empty_class_proofs`); one JSON line
/// per class. Exit 2 if a class stays undecided or a control does not fire (the lines are written).
fn empty_proofs_cmd(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["model", "port-model", "plan", "out"])?;
    let model_path = a.one("model")?;
    let (model_text, scheme, _) = load(model_path)?;
    let port_name = a.one("port-model")?;
    let port = feynkit_renorm::spec::Model::builtin(port_name)
        .map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let p = a.one("plan")?;
    let plan: Value = serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
        .map_err(|e| format!("{p}: {e}"))?;
    feynkit_renorm::class_proofs::classes_of_multiplet_plan2(&plan)?;
    let out = PathBuf::from(a.one("out")?);
    let rules = feynkit_renorm::empty_groups::RuleSet::from_text(&model_text)?;
    let ctx = feynkit_renorm::group_plan::plan3::ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: None };
    let lines = feynkit_renorm::class_proofs::empty_class_proofs(&ctx, &plan)?;
    let mut text = String::new();
    let mut routes: BTreeMap<String, usize> = BTreeMap::new();
    let mut undecided = Vec::new();
    for l in &lines {
        text.push_str(&serde_json::to_string(l).map_err(|e| e.to_string())?);
        text.push('\n');
        match l["proof"]["route"].as_str() {
            Some(r) => *routes.entry(r.to_owned()).or_default() += 1,
            None => undecided.push(l["class"].as_str().unwrap_or_default().to_owned()),
        }
    }
    write_atomic(&out, text.as_bytes())?;
    let fired = lines.iter().filter(|l| l["planted_control"]["fired"] == true).count();
    println!(
        "{} classes without a graph: proofs by route {routes:?}; undecided {undecided:?}; planted controls fired {fired}",
        lines.len()
    );
    if undecided.is_empty() { Ok(()) } else { Err(format!("{} classes undecided: {undecided:?}", undecided.len())) }
}

/// `rung-z --model M --order L --dropped FILE --class-bases FILE --tool-commit HASH --out DIR`: rung Z
/// (`feynkit_renorm::class_proofs::rung_z`) for the classes of kind (i-a) of FILE (`dropped_classes.jsonl` written
/// with M) at order L, read from the DOT-only mode's `class_bases.jsonl` (strict reader): `DIR/rigid_zero_classes.jsonl`
/// (each line read back by its strict reader) and `DIR/rigid_zero_summary.json` (this binary's sha256 and the commit,
/// the inputs' sha256, the results). Exit 2 if a class is not `zero` or `no_graph`.
fn rung_z_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::class_proofs::{RigidZeroLine, rung_z};
    use feynkit_renorm::networks::formats::ClassBasisLine;
    let a = Args::parse(args, &[], &["model", "order", "dropped", "class-bases", "tool-commit", "out"])?;
    let model_path = a.one("model")?;
    let (model_text, scheme, net_model) = load(model_path)?;
    let fingerprint = net_model.fingerprint().to_string();
    let order: u64 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let port = feynkit_renorm::spec::Model::builtin("sm_one_family").map_err(|e| e.to_string())?;
    let rules = feynkit_renorm::empty_groups::RuleSet::from_text(&model_text)?;
    let ctx = feynkit_renorm::group_plan::plan3::ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: None };
    let dp = a.one("dropped")?;
    let dtext = std::fs::read_to_string(dp).map_err(|e| format!("{dp}: {e}"))?;
    let dropped: Vec<Value> = dtext
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).map_err(|e| format!("{dp}: {e}")))
        .collect::<Result<_, _>>()?;
    let bp = a.one("class-bases")?;
    let btext = std::fs::read_to_string(bp).map_err(|e| format!("{bp}: {e}"))?;
    let mut bases = BTreeMap::new();
    for (i, l) in btext.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let v: Value = serde_json::from_str(l).map_err(|e| format!("{bp}:{}: {e}", i + 1))?;
        let line = ClassBasisLine::read(&v).map_err(|e| format!("{bp}:{}: {e}", i + 1))?;
        if line.model_fingerprint != fingerprint || line.model_file_sha256 != scheme.model_sha256 {
            return Err(format!("{bp}:{}: class {} of the model {} (file {}), not {model_path}", i + 1, line.class, line.model_fingerprint, line.model_file_sha256));
        }
        if bases.insert(line.class.clone(), (line, sha256_hex(l.as_bytes()))).is_some() {
            return Err(format!("{bp}:{}: a class twice", i + 1));
        }
    }
    let lines = rung_z(&dropped, &bases, order, &ctx)?;
    let out = PathBuf::from(a.one("out")?);
    let mut text = String::new();
    for l in &lines {
        let v = l.to_json();
        RigidZeroLine::read(&v).map_err(|e| format!("a written line does not read back: {e}"))?;
        text.push_str(&serde_json::to_string(&v).map_err(|e| e.to_string())?);
        text.push('\n');
    }
    write_atomic(&out.join("rigid_zero_classes.jsonl"), text.as_bytes())?;
    let mut by: BTreeMap<String, (usize, u64, u64)> = BTreeMap::new();
    for l in &lines {
        let e = by.entry(l.result.clone()).or_default();
        e.0 += 1;
        e.1 += l.graphs;
        e.2 += l.decorations;
    }
    let bad: Vec<String> = lines
        .iter()
        .filter(|l| !["zero", "no_graph", "no_graph_generated"].contains(&l.result.as_str()))
        .map(|l| format!("{}: {} ({})", l.class, l.result, l.refusal.clone().unwrap_or_default()))
        .collect();
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let summary = json!({
        "schema": "gamma5.multiplet.rigid_zero_summary/1", "order": order,
        "binary_sha256": sha256_hex(&std::fs::read(&exe).map_err(|e| e.to_string())?),
        "tool_commit": feynkit_renorm::build_identity::checked_tool_commit(a.one("tool-commit")?)?,
        "model_sha256": scheme.model_sha256, "model_fingerprint": fingerprint, "dropped_sha256": sha256_hex(dtext.as_bytes()),
        "class_bases_sha256": sha256_hex(btext.as_bytes()),
        "rigid_zero_classes_sha256": sha256_hex(text.as_bytes()),
        "classes": lines.len(),
        "by_result": by.iter().map(|(r, (n, g, d))| (r.clone(), json!({"classes": n, "graphs": g, "decorations": d}))).collect::<serde_json::Map<_, _>>(),
        "not_passing": bad,
    });
    write_atomic(
        &out.join("rigid_zero_summary.json"),
        (serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())? + "\n").as_bytes(),
    )?;
    println!("{}", summary["by_result"]);
    if bad.is_empty() { Ok(()) } else { Err(format!("{} classes not passing rung Z: {bad:?}", bad.len())) }
}

/// `tree-side --port-model NAME --store FILE --order L --target T --out FILE`: C10's `T_L` computed with the port's own
/// functions (`tree_side::tree_series` from the store: the singular counterterm `deltaS<L>` read off the store, the
/// restoring `DeltaS<L>` of the store without its loop factor; `tree_side::tree_side_on_class` per class of the FULL
/// ghost-1 list at every `eps^n`, `0 <= n <= T - L`): per class zero or not, whether the old candidate set
/// (`leg_classes(model, 1, physical=false)`) held it, and whether the store's `hatDelta<L>` list holds it.
fn tree_side_cmd(args: &[String]) -> Res<()> {
    feynkit_renorm::certificate::bd_prunes_not_carried(
        "feynkit-group-graphs.rs:tree_side_cmd",
        || tree_side_cmd_body(args),
    )
}

/// The body of `tree_side_cmd`, inside its not-carried scope (a non-closing entry).
fn tree_side_cmd_body(args: &[String]) -> Res<()> {
    use feynkit_renorm::tree_side::{tree_series, tree_side_classes, tree_side_on_class};
    let a = Args::parse(
        args,
        &[],
        &["port-model", "store", "store-sha256", "producer", "producer-sha256", "order", "target", "out"],
    )?;
    let port_name = a.one("port-model")?;
    let model = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let sp = a.one("store")?;
    // The store BY PIN with its producer report BY PIN (stating the store's sha256): its producers' fields are the
    // report's chain's, bound to this call; a store without them is refused (never this process's declaration)
    let (store_pin, pp, producer_pin) = (a.one("store-sha256")?, a.one("producer")?, a.one("producer-sha256")?);
    let bytes = std::fs::read(sp).map_err(|e| format!("{sp}: {e}"))?;
    let sha = feynkit_renorm::certificate::sha256_hex(&bytes);
    if sha != store_pin.to_ascii_lowercase() {
        return Err(format!("{sp}: sha256 {sha} is not the pin --store-sha256 (refused)"));
    }
    let report = std::fs::read(pp).map_err(|e| format!("{pp}: {e}"))?;
    if feynkit_renorm::certificate::sha256_hex(&report) != producer_pin.to_ascii_lowercase() {
        return Err(format!("{pp}: not the pin --producer-sha256 (refused)"));
    }
    let report: Value = serde_json::from_slice(&report).map_err(|e| format!("{pp}: {e}"))?;
    if report["store"]["sha256"].as_str() != Some(sha.as_str()) {
        return Err(format!("{pp}: states the store sha256 {}, the store read is {sha} (refused)", report["store"]["sha256"]));
    }
    let offsets = feynkit_renorm::mu_ladder::order_l::producer_offsets(&report).map_err(|e| format!("{pp}: {e}"))?;
    let union = feynkit_renorm::mu_ladder::order_l::producer_union(&offsets).map_err(|e| format!("{pp}: {e}"))?;
    let _producers = feynkit_renorm::certificate::bind_producers(&union);
    let text = String::from_utf8(bytes).map_err(|e| format!("{sp}: {e}"))?;
    let store = feynkit_renorm::store::OrderStore::from_json(&model, &text).map_err(|e| format!("{sp}: {e}"))?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let target: u32 = a.one("target")?.parse().map_err(|e| format!("--target: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let brst = feynkit_renorm::brst::Brst::new(&model);
    let entry = store.entry(&format!("DeltaS{order}")).ok_or_else(|| format!("{sp}: no DeltaS{order}"))?;
    let restoring = feynkit_renorm::brst::without_loop_factor(model.fields(), &entry.coefficient((0, 0)), order)
        .map_err(|e| format!("DeltaS{order} without its loop factor: {e}"))?;
    let t = std::time::Instant::now();
    let tree = tree_series(&model, &brst, order, &store, None, Some(&restoring), (target - order) as i32)
        .map_err(|e| format!("tree_series: {e}"))?;
    let old: BTreeSet<Vec<String>> = feynkit_renorm::classes::leg_classes(&model, 1, None, false, None)
        .map_err(|e| e.to_string())?
        .into_iter()
        .map(|c| feynkit_renorm::classes::canonical(&model, &c.fields))
        .collect();
    let stored: BTreeSet<Vec<String>> = store
        .remainder_classes()
        .get(&format!("hatDelta{order}"))
        .map(|l| l.iter().map(|c| feynkit_renorm::classes::canonical(&model, c)).collect())
        .unwrap_or_default();
    let mut counts = Default::default();
    let mut lines = Vec::new();
    for c in tree_side_classes(&model).map_err(|e| e.to_string())? {
        let parts = tree_side_on_class(&model, &tree, order, target, &c, false, &mut counts).map_err(|e| e.to_string())?;
        lines.push(json!({
            "class": c.join(" "), "in_old_set": old.contains(&c), "in_stored_hatDelta": stored.contains(&c),
            "tree_side_zero_by_eps_power": parts.iter().map(|(n, z)| json!({"n": n, "zero": z})).collect::<Vec<_>>(),
            "in_t_l": parts.iter().any(|(_, z)| !z),
        }));
    }
    let only_new: Vec<&Value> = lines.iter().filter(|l| l["in_old_set"] == false).collect();
    let t_full: Vec<&str> = lines.iter().filter(|l| l["in_t_l"] == true).filter_map(|l| l["class"].as_str()).collect();
    let t_old: Vec<&str> = lines
        .iter()
        .filter(|l| l["in_t_l"] == true && l["in_old_set"] == true)
        .filter_map(|l| l["class"].as_str())
        .collect();
    let doc = json!({
        "schema": "gamma5.mu_reader.tree_side/1", "port_model": port_name, "store_sha256": sha256_hex(text.as_bytes()),
        "order": order, "target": target, "seconds": t.elapsed().as_secs_f64(),
        "t_l_full": t_full, "t_l_old_set": t_old, "classes_only_in_the_full_list": only_new, "classes": lines,
    });
    write_atomic(&out, (serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!("T_{order} (target {target}): full list {} classes, old set {}; the classes only in the full list: {}", t_full.len(), t_old.len(),
        serde_json::to_string(&only_new).map_err(|e| e.to_string())?);
    Ok(())
}

/// `compare-class-data --port-model NAME --model M --class-record FILE --component-model MJ --component-records FILE
/// [--component-records FILE ...] --component-dots DIR --order L --out FILE`: the class data of a multiplet CLASS
/// RECORD read by the port's reader (`forest_keys::class_records::ClassRecordSource`) against the component route's
/// records of the same class read by the port's engine-record reader (`engine_sets::read_engine_set`), both evaluated
/// by the port's fingerprints on the same samples (D = 6 and 8, three samples each) and compared by value. Two
/// controls in the same run, each must DIFFER: the component class negated (`EngineSets::control_negated`), and a copy
/// of the class record with the sign of one value flipped. An ALL-ZERO class (no key) is compared too: zero against
/// zero is equal, zero against a value a difference; its planted copy gets one non-zero key, which must differ, and
/// the negated control (zero again) is not applicable (`forest_keys::class_records::{planted_control_copy,
/// class_data_passes}`). Exit 2 if the data differ or a control does not fire.
fn compare_class_data_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::exact::PrimeField;
    use feynkit_renorm::fingerprint::Fingerprinter;
    use feynkit_renorm::forest_keys::class_records::ClassRecordSource;
    use feynkit_renorm::laurent_data::LaurentSource;
    let a = Args::parse(
        args,
        &[],
        &["port-model", "model", "class-record", "component-model", "component-records", "component-dots", "order", "out"],
    )?;
    let port_name = a.one("port-model")?;
    let port = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let model_text = read(a.one("model")?)?;
    let record_text = read(a.one("class-record")?)?;
    let order: u32 = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    // the multiplet side, and its planted copy (one value's sign flipped)
    let mut multiplet = ClassRecordSource::new(&port, &model_text).map_err(|e| format!("reader: {e}"))?;
    let class = multiplet.add(&record_text).map_err(|e| format!("class record: {e}"))?;
    let record_doc: Value = serde_json::from_str(&record_text).map_err(|e| e.to_string())?;
    // the planted copy: a class with a key gets one value's sign flipped; an ALL-ZERO class (no key, a legitimate
    // record) is compared too (zero against zero is equal, zero against a value is a difference): its planted copy
    // gets one non-zero key, which the comparison must see
    let (planted_doc, all_zero) =
        feynkit_renorm::forest_keys::class_records::planted_control_copy(&record_doc)?;
    let mut planted = ClassRecordSource::new(&port, &model_text).map_err(|e| format!("reader: {e}"))?;
    planted.add(&planted_doc.to_string()).map_err(|e| format!("planted class record: {e}"))?;
    // the component side: the records in the layout of the engine-record reader
    let dir = std::env::temp_dir().join(format!("mu_reader_cmp_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("sets/run")).map_err(|e| e.to_string())?;
    std::fs::copy(a.one("component-model")?, dir.join("model_component.json")).map_err(|e| e.to_string())?;
    // Every component records file is read through its journal's scheme (its `begin` line), ALL of them decided
    // before any is read; a direct input is refused by name (`DirectOnComponentRoute`, the component route's one
    // name: the route is tagged), so the concatenation is a tagged file, written with a tagged `begin` line in
    // its journal
    use feynkit_renorm::direct_completion::{RecordsScheme, write_derived_tagged_journal};
    use feynkit_renorm::records_read::{read_records_text, scheme_of_files};
    let inputs: Vec<PathBuf> = a.many("component-records")?.into_iter().map(PathBuf::from).collect();
    if scheme_of_files(&inputs).map_err(|refusal| format!("component records: REFUSED {refusal}"))? == RecordsScheme::Direct {
        let what = format!(
            "'{}' ({} run's records; compare-class-data reads the component route's tagged records only)",
            inputs[0].display(),
            RecordsScheme::Direct.name()
        );
        return Err(format!(
            "component records: REFUSED {}",
            feynkit_renorm::direct::DirectError::DirectOnComponentRoute { what }
        ));
    }
    let mut records = String::new();
    for p in &inputs {
        let (scheme, text) =
            read_records_text(p).map_err(|refusal| format!("component records: REFUSED {refusal}"))?;
        if scheme != RecordsScheme::Tagged {
            let what = format!("'{}'", p.display());
            return Err(format!(
                "component records: REFUSED {}",
                feynkit_renorm::direct::DirectError::DirectOnComponentRoute { what }
            ));
        }
        records.push_str(&text);
        if !records.ends_with('\n') {
            records.push('\n');
        }
    }
    let written = dir.join("sets/run/records.jsonl");
    std::fs::write(&written, &records).map_err(|e| e.to_string())?;
    write_derived_tagged_journal(&written, "feynkit-group-graphs compare-class-data").map_err(|e| e.to_string())?;
    std::os::unix::fs::symlink(a.one("component-dots")?, dir.join("sets/run/dots")).map_err(|e| e.to_string())?;
    let sets = feynkit_renorm::engine_sets::read_engine_set(&dir, order).map_err(|e| format!("component records: {e}"))?;
    let mut sorted = class.clone();
    sorted.sort();
    let comp_class = sets
        .classes
        .keys()
        .find(|c| {
            let mut s = (*c).clone();
            s.sort();
            s == sorted
        })
        .cloned()
        .ok_or_else(|| format!("the component records hold no class {class:?}: {:?}", sets.classes.keys().collect::<Vec<_>>()))?;
    if comp_class != class {
        return Err(format!("leg order: the class record's {class:?}, the component records' {comp_class:?} (refused)"));
    }
    let component = sets.source_without_completeness(&port, &sets.model_json).map_err(|e| format!("component source: {e}"))?;
    let negated_sets = sets.control_negated(&class).map_err(|e| e.to_string())?;
    let negated = negated_sets
        .source_without_completeness(&port, &negated_sets.model_json)
        .map_err(|e| e.to_string())?;
    let names: Vec<String> = port.parameter_dimensions().iter().map(|(n, _)| n.clone()).collect();
    let mut report = json!({
        "schema": "gamma5.mu_reader.class_data_compare/1", "class": class, "order": order,
        "class_record_sha256": sha256_hex(record_text.as_bytes()), "model_sha256": sha256_hex(model_text.as_bytes()),
        "component_records_sha256": sha256_hex(records.as_bytes()), "component_records": sets.records(),
        "names": names,
    });
    let mut ok = true;
    for (d, salt) in [(6usize, 3u64), (8, 11)] {
        let fp = Fingerprinter::new(&port, PrimeField::standard(), d).map_err(|e| e.to_string())?;
        let samples = fp.samples(&class, 3, salt).map_err(|e| e.to_string())?;
        let t = std::time::Instant::now();
        let c = component.laurent(&class, &fp, &names, &samples).map_err(|e| format!("component: {e}"))?;
        let tc = t.elapsed().as_secs_f64();
        let n = negated.laurent(&class, &fp, &names, &samples).map_err(|e| format!("negated control: {e}"))?;
        // the class records' values are compared inside the reader (outcomes only)
        let t = std::time::Instant::now();
        let m = multiplet.compare_with(&class, &fp, &names, &samples, &c).map_err(|e| format!("multiplet: {e}"))?;
        let tm = t.elapsed().as_secs_f64();
        let mn = multiplet.compare_with(&class, &fp, &names, &samples, &n).map_err(|e| format!("multiplet: {e}"))?;
        let p = planted.compare_with(&class, &fp, &names, &samples, &c).map_err(|e| format!("planted control: {e}"))?;
        let equal = m.equal;
        let neg_fires = !mn.equal;
        let plant_fires = !p.equal;
        ok &= feynkit_renorm::forest_keys::class_records::class_data_passes(all_zero, equal, m.zero, neg_fires, plant_fires);
        report[format!("D{d}")] = json!({
            "monomials_multiplet": m.monomials, "monomials_component": c.terms().len(), "zero": m.zero,
            "equal": equal,
            "control_component_negated_differs": if all_zero { Value::Null } else { json!(neg_fires) },
            "control_planted_differs": plant_fires, "seconds": [tm, tc],
        });
        if all_zero {
            println!("D = {d}: equal {equal}; zero {} (an all-zero class); control: the planted non-zero key differs {plant_fires} (the negated control: not applicable to zero)", m.zero);
        } else {
            println!("D = {d}: equal {equal}; zero {}; controls: negated differs {neg_fires}, planted sign differs {plant_fires}", m.zero);
        }
    }
    report["all_zero_class"] = json!(all_zero);
    report["planted_control"] = json!(if all_zero { "one non-zero key planted into the all-zero class record" } else { "the sign of the first value flipped" });
    let _ = std::fs::remove_dir_all(&dir);
    report["pass"] = json!(ok);
    write_atomic(&out, (serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    if ok { Ok(()) } else { Err(format!("class data of {class:?}: not equal, zero, or a control did not fire (see {})", out.display())) }
}

/// `read-class-record --port-model NAME --model M --class-record FILE [--contracted FILE ...] --out FILE`: the port's
/// reader on a real class record (`forest_keys::class_records`): every contracted line through THE admission and
/// `ContractedLine::read`; the class record through `ClassRecord::read` and the header admission; per key the class
/// datum `sum_j value_j B_j` on the port's standard legs (written as text). PLANTED copies, each of which must be
/// refused by its name, run every time: another model fingerprint, another model file, another index model, a
/// loop ratio 1, the loop ratio removed, a heads group of another n, an unbound dimension; contracted lines in
/// state raw, unstamped, and with a label head. Exit 2 if a planted copy is admitted or the real one refused.
fn read_class_record_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::forest_keys::class_records::{ClassRecordSource, admit_record};
    use feynkit_renorm::networks::formats::ContractedLine;
    let a = Args::parse(args, &[], &["port-model", "model", "class-record", "contracted", "out"])?;
    let port_name = a.one("port-model")?;
    let port = feynkit_renorm::spec::Model::builtin(port_name).map_err(|e| format!("--port-model {port_name:?}: {e}"))?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let model_text = read(a.one("model")?)?;
    let model_value: Value = serde_json::from_str(&model_text).map_err(|e| e.to_string())?;
    let record_text = read(a.one("class-record")?)?;
    let out = PathBuf::from(a.one("out")?);
    let mut src = ClassRecordSource::new(&port, &model_text).map_err(|e| format!("reader: {e}"))?;
    let class = src.add(&record_text).map_err(|e| format!("the class record is refused: {e}"))?;
    let legs = feynkit_renorm::functional::standard_legs(port.fields(), &class).map_err(|e| e.to_string())?;
    let (order, atoms) = src.class_atoms(&class, &legs).map_err(|e| format!("translation: {e}"))?;
    let mut lines_ok = 0usize;
    let mut first_line: Option<Value> = None;
    for p in a.many("contracted")? {
        for (i, l) in read(&p)?.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
            let v: Value = serde_json::from_str(l).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
            admit_record(&v, &model_value).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
            // the form of the loaded model: the port's reader admitted it, so it has no flavour group (schema /1)
            ContractedLine::read(&v, feynkit_renorm::networks::formats::ValueForm::Plain)
                .map_err(|e| format!("{p}:{}: {e}", i + 1))?;
            lines_ok += 1;
            first_line.get_or_insert(v);
        }
    }
    // the planted copies of the class record
    let doc: Value = serde_json::from_str(&record_text).map_err(|e| e.to_string())?;
    let mut plants: Vec<(&str, Value)> = Vec::new();
    let mut x = doc.clone();
    x["header"]["model_fingerprint"] = json!("0".repeat(64));
    plants.push(("ForeignModel", x));
    let mut x = doc.clone();
    x["header"]["model_file_sha256"] = json!("0".repeat(64));
    plants.push(("ForeignModel", x));
    let mut x = doc.clone();
    x["header"]["index_model_sha256"] = json!("0".repeat(64));
    plants.push(("ForeignIndexModel", x));
    let mut x = doc.clone();
    x["header"]["loop_ratio"] = json!("1");
    plants.push(("loop_ratio", x));
    let mut x = doc.clone();
    x["header"].as_object_mut().ok_or("header")?.remove("loop_ratio");
    plants.push(("loop_ratio", x));
    let mut x = doc.clone();
    if let Some(n) = x["header"]["heads"]["groups"][0]["n"].as_u64() {
        x["header"]["heads"]["groups"][0]["n"] = json!(n + 1);
        plants.push(("HeadsDisagree", x));
    }
    // the plants on the class's first value need a key: a class whose every key is zero has none (an all-zero
    // class, a legitimate record); those plants are then NOT APPLICABLE, named in the report (never an index into
    // an absent key)
    let mut not_applicable: Vec<&str> = Vec::new();
    fn first_value(x: &mut Value) -> Option<&mut serde_json::Map<String, Value>> {
        x.get_mut("keys")?.get_mut(0)?.get_mut("by_invariant")?.get_mut(0)?.as_object_mut()
    }
    let mut x = doc.clone();
    match first_value(&mut x) {
        Some(iv) => {
            // a symbol of no model
            iv.insert("dimension_factor".into(), json!({"N_x": 1}));
            plants.push(("imension", x));
        }
        None => not_applicable.push("imension"),
    }
    let mut x = doc.clone();
    match first_value(&mut x) {
        Some(iv) if iv.get("value").and_then(Value::as_str).is_some() => {
            let v = iv["value"].as_str().unwrap_or_default().to_owned();
            iv.insert(
                "value".into(),
                json!(format!("({v})*spenso::{{spenso::representation}}::coad(8,gammalooprs::{{spenso::index}}::hedge(0,1))")),
            );
            plants.push(("GroupSlotInValue", x));
        }
        _ => not_applicable.push("GroupSlotInValue"),
    }
    let mut controls = Vec::new();
    let mut all_fire = true;
    for (want, x) in &plants {
        let mut s = ClassRecordSource::new(&port, &model_text).map_err(|e| e.to_string())?;
        let r = s.add(&x.to_string()).and_then(|cls| s.class_atoms(&cls, &legs).map(|_| cls));
        let fired = r.as_ref().is_err_and(|e| e.to_string().contains(want));
        all_fire &= fired;
        controls.push(json!({"plant": want, "fired": fired, "refusal": r.err().map(|e| e.to_string().chars().take(300).collect::<String>())}));
    }
    // the planted contracted lines (through THE admission)
    if let Some(l) = &first_line {
        let fp = feynkit_renorm::index_model::model_fingerprint(&model_value).unwrap_or_default();
        let mut raw = l.clone();
        raw["index_model"] = feynkit_renorm::record_admission::stamp(&fp, "raw");
        let mut unstamped = l.clone();
        unstamped.as_object_mut().ok_or("line")?.remove("index_model");
        let mut labelled = l.clone();
        labelled["planted_field"] = json!("UFO::lab(101,3)*x");
        for (want, v) in [("RawRecord", raw), ("UnstampedRecordOfIndexModel", unstamped), ("LabelHead", labelled)] {
            let r = admit_record(&v, &model_value);
            let fired = r.as_ref().is_err_and(|e| e.starts_with(want));
            all_fire &= fired;
            controls.push(json!({"plant": want, "fired": fired, "refusal": r.err()}));
        }
    }
    let report = json!({
        "schema": "gamma5.mu_reader.read_class_record/1", "class": class, "order": order,
        "class_record_sha256": sha256_hex(record_text.as_bytes()), "model_sha256": sha256_hex(model_text.as_bytes()),
        "contracted_lines_admitted": lines_ok,
        "keys": atoms.iter().map(|((r, k), a)| json!({"r": r, "k": k, "sum_j_value_j_B_j": symbolica::atom::AtomCore::to_canonical_string(a)})).collect::<Vec<_>>(),
        "all_zero_class": atoms.is_empty(),
        "controls": controls, "every_control_fired": all_fire,
        "controls_not_applicable": not_applicable,
    });
    write_atomic(&out, (serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!(
        "class {class:?} order {order}: {} keys read{}, {lines_ok} contracted lines admitted; controls fired: {all_fire}{}",
        atoms.len(),
        if atoms.is_empty() { " (an all-zero class)" } else { "" },
        if not_applicable.is_empty() { String::new() } else { format!(" (not applicable without a key: {})", not_applicable.join(", ")) }
    );
    if all_fire { Ok(()) } else { Err("a planted copy was not refused by its name".into()) }
}

/// `joined-class`: the documents of the classes of two campaigns of one order (module documentation). A record is
/// `DIR/<class>/class_record.json`. That a class has none in one directory is no proof that it has no graph there: the plan
/// of that campaign must have one ([`feynkit_renorm::forest_keys::class_records::Half`]). Nothing here is the admission of
/// a campaign: the closing holds the digests that the documents state against both verdicts.
fn joined_class_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::forest_keys::class_records::{ClassRecordSource, Half};
    use feynkit_renorm::group_plan::plan3::Plan3;
    let keys = ["port-model", "model-a", "plan-a", "classes-a", "model-b", "plan-b", "classes-b", "class", "out"];
    let a = Args::parse(args, &[], &keys)?;
    let read = |p: &Path| std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()));
    let side = |model: &str, plan: &str, classes: &str, cut: VertexCut| {
        let plan_text = read(Path::new(a.one(plan)?))?;
        let read_plan = Plan3::read_with_cut(&plan_text).map_err(|e| e.to_string())?;
        if read_plan.header.vertex_cut != cut {
            return Err(format!("--{plan}: a plan with {}, not {} (refused)", read_plan.header.vertex_cut.describe(), cut.describe()));
        }
        Ok((read(Path::new(a.one(model)?))?, read_plan, sha256_hex(plan_text.as_bytes()), PathBuf::from(a.one(classes)?)))
    };
    let sides = [
        side("model-a", "plan-a", "classes-a", VertexCut::LoopOrderZero)?,
        side("model-b", "plan-b", "classes-b", VertexCut::Counterterms)?,
    ];
    let order = u32::try_from(sides[1].1.header.order).map_err(|e| e.to_string())?;
    let (port, _) = feynkit_renorm::classes::step_model(a.one("port-model")?, order, None)?;
    let record = |dir: &Path, class: &str| dir.join(class).join("class_record.json");
    let named = a.many("class")?;
    let classes: BTreeSet<String> = if named.is_empty() {
        let ids = sides[1].1.classes.iter().map(|c| c.id.clone());
        ids.filter(|id| sides.iter().any(|(.., dir)| record(dir, id).exists())).collect()
    } else {
        named.into_iter().collect()
    };
    let out = PathBuf::from(a.one("out")?);
    std::fs::create_dir(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let mut models = Vec::new();
    for (model, ..) in &sides {
        models.push(ClassRecordSource::new(&port, model).map_err(|e| format!("reader: {e}"))?);
    }
    let one = |id: &str| -> Res<String> {
        let mut sources = Vec::new();
        let mut class = None;
        for ((.., dir), model) in sides.iter().zip(&models) {
            let (mut source, path) = (model.without_records(), record(dir, id));
            if path.exists() {
                class = Some(source.add(&read(&path)?).map_err(|e| format!("{}: {e}", path.display()))?);
            }
            sources.push(source);
        }
        let class = class.ok_or("no record of either campaign")?;
        let half = |k: usize| Half::of_plan(&sources[k], (&sides[k].1, &sides[k].2), id).map_err(|e| e.to_string());
        let mut sums = sources[1].without_records();
        sums.add_joined(&class, [half(0)?, half(1)?]).map_err(|e| e.to_string())
    };
    let mut refused = Vec::new();
    for id in &classes {
        match one(id) {
            Ok(text) => {
                write_atomic(&out.join(format!("{id}.json")), text.as_bytes())?;
                println!("{id}\t{}", sha256_hex(text.as_bytes()));
            }
            Err(e) => refused.push(format!("{id}: {e}")),
        }
    }
    if classes.is_empty() || !refused.is_empty() {
        return Err(format!("joined-class: {} of {} classes refused: {}", refused.len(), classes.len(), refused.join("; ")));
    }
    Ok(())
}

/// `plan3-check --plan P --model M --port-model NAME [--model-admission RECORD] [--compare P2] --out FILE`: a `/3` plan
/// read STRICTLY (`Plan3::read`), required complete, every embedded proof RE-RUN on the model M
/// (`Plan3::verify_proofs`), the generated classes' basis references summarised (a plan with a vertex cut is checked
/// too, and the report states the cut); with `--compare`, class by class
/// against another `/3` plan (status, graphs per loop count, proof route, refusal name): every difference listed.
///
/// The port is loaded at the PLAN'S order by the plan writer's resolver (`feynkit_renorm::pre_use_route::plan_port`:
/// the consuming step's `classes::step_model(port, order, None)` on the pre-use route, `spec::Model::builtin` off it,
/// so a lower historical plan replays exactly as before). On the route a symbolic `--port-model` must be the plan's
/// port model (`PreUseStepPortNotThePlans`), and the plan's pin `model_admission_sha256` is checked with the record
/// `--model-admission` on the model's very bytes before they are parsed (`pre_use_route::admit`, the check); the report
/// then states the admitted pin. Off the route, or on a numeric port, nothing is stated or read, as before.
fn plan3_check_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, ProofContext};
    use feynkit_renorm::pre_use_route::{Stated, admit, on_route, plan_port};
    let a = Args::parse(
        args,
        &[],
        &["plan", "model", "port-model", "model-admission", "composition-producer-sha256", "compare", "out"],
    )?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let plan = Plan3::read_with_cut(&read(a.one("plan")?)?).map_err(|e| e.to_string())?;
    plan.require_complete()?;
    let model_path = a.one("model")?;
    let port_name = a.one("port-model")?;
    let order = u32::try_from(plan.header.order).map_err(|e| format!("the plan's order: {e}"))?;
    let record = a.opt("model-admission")?;
    if on_route(order)
        && feynkit_renorm::model_admission::port_is_symbolic(port_name).map_err(|r| r.to_string())?
        && plan.header.port_model != port_name
    {
        return Err(format!(
            "{}: --port-model {port_name:?} is not the plan's port model {:?} at order {order} (REFUSED)",
            feynkit_renorm::model_admission::PRE_USE_PORT_MISMATCH,
            plan.header.port_model
        ));
    }
    // the model's bytes read ONCE: the record checked on them before they are parsed, then loaded from them
    let bytes = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let stated = Stated {
        pin: plan.header.model_admission_sha256.as_deref(),
        record: record.map(Path::new),
        // The trusted composition, the composition's files read (a planning check, never a sealed run's reader)
        composition_producer: a.opt("composition-producer-sha256")?,
        sealed: false,
        vertex_cut: plan.header.vertex_cut,
    };
    let admitted = admit(order, port_name, &bytes, None, stated).map_err(|r| r.to_string())?;
    let text = String::from_utf8(bytes).map_err(|e| format!("{model_path}: {e}"))?;
    let (model_text, scheme, _) = load_text(model_path, text)?;
    let port = plan_port(port_name, order)?;
    let rules = feynkit_renorm::empty_groups::RuleSet::from_text(&model_text)?;
    let cycle = feynkit_renorm::one_loop_route::CycleRules::from_text(&model_text)?;
    let ctx = ProofContext { port: &port, scheme: &scheme, rules: &rules, cycle: Some(&cycle) };
    let reproved = plan.verify_proofs(&ctx)?;
    let generated: Vec<&feynkit_renorm::group_plan::plan3::Plan3Class> =
        plan.classes.iter().filter(|c| c.status == Some(ClassStatus::Generated)).collect();
    let with_basis = generated.iter().filter(|c| c.basis.is_some()).count();
    let mut dims: BTreeMap<usize, usize> = BTreeMap::new();
    for c in &generated {
        if let Some(b) = &c.basis {
            *dims.entry(b.dimension).or_default() += 1;
        }
    }
    let mut report = json!({
        "schema": "gamma5.mu_reader.plan3_check/1", "plan_model": plan.header.model_sha256,
        "plan_model_fingerprint": plan.header.model_fingerprint, "complete": true, "proofs_re_run": reproved,
        "generated": generated.len(), "generated_with_basis": with_basis,
        "basis_dimension_histogram": dims.iter().map(|(d, n)| (d.to_string(), json!(n))).collect::<serde_json::Map<_, _>>(),
    });
    // only under a cut: every other report keeps its keys
    plan.header.vertex_cut.stamp(&mut report);
    if let Some(admitted) = &admitted {
        // only on the pre-use route: every other report keeps its keys
        report["model_admission_sha256"] = json!(admitted.pin);
        report["port_model"] = json!(port_name);
        report["order"] = json!(order);
        // What the trusted composition bound (its digest, the files read)
        report["composition_anchor"] = admitted.report["composition_anchor"].clone();
    }
    if let Some(p2) = a.opt("compare")? {
        let other = Plan3::read_with_cut(&read(p2)?).map_err(|e| e.to_string())?;
        if other.header.vertex_cut != plan.header.vertex_cut {
            return Err("--compare: the two plans have different vertex cuts: their graph counts are not comparable (REFUSED)".into());
        }
        let by: BTreeMap<&str, &feynkit_renorm::group_plan::plan3::Plan3Class> =
            other.classes.iter().map(|c| (c.id.as_str(), c)).collect();
        let mut diffs = Vec::new();
        for c in &plan.classes {
            let Some(o) = by.get(c.id.as_str()) else {
                diffs.push(json!({"class": c.id, "difference": "absent from the other plan"}));
                continue;
            };
            let route = |x: &feynkit_renorm::group_plan::plan3::Plan3Class| x.proof.as_ref().map(|p| p["route"].clone());
            let refusal = |x: &feynkit_renorm::group_plan::plan3::Plan3Class| x.refusal.as_ref().map(|r| r.name.clone());
            let st = |x: &feynkit_renorm::group_plan::plan3::Plan3Class| x.status.map(ClassStatus::as_str);
            if st(c) != st(o) || c.graphs != o.graphs || route(c) != route(o) || refusal(c) != refusal(o) {
                diffs.push(json!({"class": c.id, "this": {"status": st(c), "graphs": c.graphs, "route": route(c), "refusal": refusal(c)},
                                  "other": {"status": st(o), "graphs": o.graphs, "route": route(o), "refusal": refusal(o)}}));
            }
        }
        report["compared_with"] = json!({"model": other.header.model_sha256, "model_fingerprint": other.header.model_fingerprint,
                                         "classes": other.classes.len(), "differences": diffs});
    }
    let out = PathBuf::from(a.one("out")?);
    write_atomic(&out, (serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!("{}", serde_json::to_string(&report).map_err(|e| e.to_string())?.chars().take(2000).collect::<String>());
    Ok(())
}

/// `plan-graphs --a PLAN --b PLAN --out FILE`: two plans /3 of one order compared class by class (as the plan of the N_g
/// model against the plan of the one-family model): the same class ids; per class the same graph counts per loop count, the
/// same proof route of a proved-empty class, the same refusal name. The status pairs are counted, not compared (a
/// plan written without class bases has no class `generated`). The report goes to FILE; an error (exit 1) when
/// anything differs.
fn plan_graphs_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::plan3::{ClassStatus, Plan3, Plan3Class};
    let a = Args::parse(args, &[], &["a", "b", "out"])?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let (pa_path, pb_path) = (a.one("a")?, a.one("b")?);
    let pa = Plan3::read(&read(pa_path)?).map_err(|e| e.to_string())?;
    let pb = Plan3::read(&read(pb_path)?).map_err(|e| e.to_string())?;
    let mut diffs = Vec::new();
    if pa.header.order != pb.header.order {
        diffs.push(json!({"header": "order", "a": pa.header.order, "b": pb.header.order}));
    }
    let by = |p: &Plan3| -> BTreeMap<String, Plan3Class> {
        p.classes.iter().map(|c| (c.id.clone(), c.clone())).collect()
    };
    let (ca, cb) = (by(&pa), by(&pb));
    let route = |x: &Plan3Class| x.proof.as_ref().map(|p| p["route"].clone());
    let refusal = |x: &Plan3Class| x.refusal.as_ref().map(|r| r.name.clone());
    let st = |x: &Plan3Class| x.status.map(ClassStatus::as_str).unwrap_or("pending");
    let mut statuses: BTreeMap<String, usize> = BTreeMap::new();
    let (mut graphs_a, mut graphs_b) = (0usize, 0usize);
    for id in ca.keys().chain(cb.keys()).collect::<BTreeSet<_>>() {
        let (Some(x), Some(y)) = (ca.get(id), cb.get(id)) else {
            diffs.push(json!({"class": id, "difference": if ca.contains_key(id) { "absent from b" } else { "absent from a" }}));
            continue;
        };
        graphs_a += x.graphs.as_ref().map_or(0, |g| g.values().sum());
        graphs_b += y.graphs.as_ref().map_or(0, |g| g.values().sum());
        *statuses.entry(format!("{} | {}", st(x), st(y))).or_default() += 1;
        if x.graphs != y.graphs || route(x) != route(y) || refusal(x) != refusal(y) {
            diffs.push(json!({"class": id,
                "a": {"graphs": x.graphs, "route": route(x), "refusal": refusal(x)},
                "b": {"graphs": y.graphs, "route": route(y), "refusal": refusal(y)}}));
        }
    }
    let report = json!({
        "schema": "gamma5.ng_model.plan_graphs/1",
        "a": {"file": pa_path, "model_sha256": pa.header.model_sha256, "classes": pa.classes.len(), "graphs": graphs_a},
        "b": {"file": pb_path, "model_sha256": pb.header.model_sha256, "classes": pb.classes.len(), "graphs": graphs_b},
        "status_pairs": statuses, "differences": diffs,
    });
    let out = PathBuf::from(a.one("out")?);
    write_atomic(&out, (serde_json::to_string_pretty(&report).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!("{}", serde_json::to_string(&report).map_err(|e| e.to_string())?.chars().take(2000).collect::<String>());
    if diffs.is_empty() {
        println!("SAME classes, graph counts, proof routes and refusals: {} classes, {graphs_a} graphs", ca.len());
        Ok(())
    } else {
        Err(format!("plan-graphs: {} differences (see {})", diffs.len(), out.display()))
    }
}

/// The seal and the chunk table of `--seal --seal-sha256 --chunks --chunks-sha256`.
#[allow(clippy::type_complexity)]
fn read_seal(a: &Args) -> Res<(feynkit_renorm::group_plan::sealed::Seal, BTreeMap<String, Vec<feynkit_renorm::group_plan::sealed::Chunk>>)> {
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let seal = feynkit_renorm::group_plan::sealed::Seal::read(&read(a.one("seal")?)?, a.one("seal-sha256")?)?;
    let table = seal.chunks(&read(a.one("chunks")?)?, a.one("chunks-sha256")?)?;
    Ok((seal, table))
}

/// `check-sealed-graphs`: the graphs of a seal against the vertex cut, each once
/// (`feynkit_renorm::group_plan::sealed::check_sealed_graphs`). The verdict is written in any case; only a passed one
/// writes the roster `roster.tsv` beside it, which it names and pins, and the count files that `plan` reads, into a
/// directory that must not exist (a class without graphs gets none: the planner counts it itself). Exit 2 on any refusal.
fn check_sealed_graphs_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::{GroupCount, sealed};
    let a = Args::parse(args, &[], &["model", "seal", "seal-sha256", "chunks", "chunks-sha256", "tree", "counts", "out", "jobs"])?;
    let start = std::time::Instant::now();
    let (seal, table) = read_seal(&a)?;
    let chunks_sha256 = a.one("chunks-sha256")?;
    let (tree, counts, out) = (a.one("tree")?, PathBuf::from(a.one("counts")?), PathBuf::from(a.one("out")?));
    let jobs: usize = a.opt("jobs")?.unwrap_or("16").parse().map_err(|e| format!("--jobs: {e}"))?;
    let roster = out.with_file_name("roster.tsv");
    if counts.exists() || roster.exists() {
        return Err(format!("{}: the counts go into a new directory, and the roster into a new file (refused)", counts.display()));
    }
    let (_, scheme, model) = load(a.one("model")?)?;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build().map_err(|e| e.to_string())?;
    let (mut v, text) = pool.install(|| sealed::check_sealed_graphs(&seal, &table, Path::new(tree), &scheme, &model))?;
    v["chunks_sha256"] = json!(chunks_sha256);
    if let Some(text) = text {
        v["roster"]["file"] = json!("roster.tsv");
        write_atomic(&roster, text.as_bytes())?;
    }
    write_atomic(&out, (serde_json::to_string_pretty(&v).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!(
        "{}: {} graphs in {} chunks of {} classes, {} refusals",
        v["verdict"], v["graphs"], v["chunks"], seal.classes.len(), v["refusals_total"]
    );
    if v["verdict"] != "pass" {
        return Err(format!("the sealed graphs are refused, first {} (see {})", v["refusals"][0], out.display()));
    }
    std::fs::create_dir_all(&counts).map_err(|e| format!("{}: {e}", counts.display()))?;
    for (class, s) in seal.classes.iter().filter(|(_, s)| s.graphs > 0) {
        let n = GroupCount::Counted {
            per_loops: BTreeMap::from([(sealed::ORDER, s.graphs)]),
            seconds: start.elapsed().as_secs_f64(),
        };
        let mut c = n.to_json(class);
        c["model_sha256"] = json!(scheme.model_sha256);
        c["order"] = json!(sealed::ORDER);
        VertexCut::LoopOrderZero.stamp(&mut c);
        write_atomic(&counts.join(format!("{class}.json")), format!("{c}\n").as_bytes())?;
    }
    Ok(())
}

/// `plan-seal`: a complete plan `/3` of order three with the cut against the seal of its graphs and against its own inputs
/// (`feynkit_renorm::group_plan::sealed::against_seal`). The plan is made anew here from the model, the port model, the
/// stage table, the class bases and the seal's counts, every proof of emptiness included; only its time, its tool, its
/// model's name, its stage scope, its chunk size and the labels of its stages are taken from the plan itself. The verdict
/// is written in any case; exit 2 on any difference.
fn plan_seal_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_plan::plan3::Plan3;
    use feynkit_renorm::group_plan::{GroupCount, sealed};
    let a = Args::parse(
        args,
        &[],
        &["plan", "model", "port-model", "stages", "class-bases", "seal", "seal-sha256", "chunks", "chunks-sha256", "graphs", "roster", "out"],
    )?;
    let read = |p: &str| std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"));
    let (text, graphs_text, roster) = (read(a.one("plan")?)?, read(a.one("graphs")?)?, read(a.one("roster")?)?);
    let plan = Plan3::read_with_cut(&text).map_err(|e| e.to_string())?;
    let (seal, table) = read_seal(&a)?;
    let graphs: Value = serde_json::from_str(&graphs_text).map_err(|e| format!("--graphs: {e}"))?;
    let model_path = a.one("model")?;
    let (model_text, scheme, model) = load(model_path)?;
    let model_value: Value = serde_json::from_str(&model_text).map_err(|e| format!("{model_path}: {e}"))?;
    let inputs = Plan3Inputs::read(&a, model_path, &model_text, &model_value, scheme, &model, sealed::ORDER)?;
    let mut again = Plan3 { header: inputs.header(plan.header.clone()), classes: inputs.classes.clone() };
    // a plan of the cut states no admission record (`plan`), and none is checked here
    again.header.model_admission_sha256 = None;
    let header = &again.header;
    for c in again.classes.iter_mut().filter(|c| header.needs(c)) {
        let count = seal.classes.get(&c.id).map(|s| GroupCount::Counted {
            per_loops: BTreeMap::from([(sealed::ORDER, s.graphs)]),
            seconds: 0.0,
        });
        inputs.decide(c, header, count.as_ref());
    }
    let mut v = sealed::against_seal(&plan, &again, &seal, (&table, a.one("chunks-sha256")?), (&graphs, &roster))?;
    v["tool_commit"] = json!(feynkit_renorm::build_identity::build_commit());
    v["plan_sha256"] = json!(sha256_hex(text.as_bytes()));
    v["sealed_graphs_sha256"] = json!(sha256_hex(graphs_text.as_bytes()));
    let labels = v["not_checked"].as_str().unwrap_or_default();
    v["not_checked"] = json!(format!("generated_utc, model.name, tool_commit and tool_binary_sha256 of the plan, and {labels}"));
    let out = PathBuf::from(a.one("out")?);
    write_atomic(&out, (serde_json::to_string_pretty(&v).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    println!("{}: {} of {} classes, {} graphs, {} chunks", v["verdict"], v["classes"], v["sealed_classes"], v["graphs"], v["chunks"]);
    match v["differences"].as_array().map_or(0, Vec::len) {
        0 => Ok(()),
        n => Err(format!("plan-seal: {n} differences (see {})", out.display())),
    }
}

/// `count-summary --counts FILE [--counts FILE ...] --out FILE`: the lines of `count-classes` summed per (order,
/// ghost number, number of legs): classes, classes with graphs, graphs, generation seconds, the largest class.
fn count_summary_cmd(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["counts", "out"])?;
    let mut by: BTreeMap<(u64, i64, u64), (u64, u64, u64, f64, (u64, String))> = BTreeMap::new();
    for p in a.many("counts")? {
        let text = std::fs::read_to_string(&p).map_err(|e| format!("{p}: {e}"))?;
        for (i, l) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
            let v: Value = serde_json::from_str(l).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
            if !v["error"].is_null() {
                return Err(format!("{p}:{}: a class whose count failed: {}", i + 1, v["error"]));
            }
            let key = (
                v["order"].as_u64().ok_or("order")?,
                v["ghost_number"].as_i64().ok_or("ghost_number")?,
                v["n_legs"].as_u64().ok_or("n_legs")?,
            );
            let n = v["graphs"].as_u64().ok_or("graphs")?;
            let e = by.entry(key).or_insert((0, 0, 0, 0.0, (0, String::new())));
            e.0 += 1;
            e.1 += u64::from(n > 0);
            e.2 += n;
            e.3 += v["seconds"].as_f64().unwrap_or(0.0);
            if n > e.4.0 {
                e.4 = (n, v["class"].as_str().unwrap_or_default().to_owned());
            }
        }
    }
    let rows: Vec<Value> = by
        .iter()
        .map(|((o, g, n), (c, w, gr, s, (mx, mc)))| {
            json!({"order": o, "ghost_number": g, "n_legs": n, "classes": c, "with_graphs": w, "graphs": gr,
                   "generation_seconds": (s * 10.0).round() / 10.0, "largest": {"class": mc, "graphs": mx}})
        })
        .collect();
    let out = PathBuf::from(a.one("out")?);
    write_atomic(&out, (serde_json::to_string_pretty(&json!({"rows": rows})).map_err(|e| e.to_string())? + "\n").as_bytes())?;
    for r in &rows {
        println!("{r}");
    }
    Ok(())
}

/// `count-classes --model M --order L --dropped FILE --kind KIND --out FILE [--limit N] [--jobs J]`: the graphs (per
/// loop count, streaming, nothing kept) and the generation time of the dropped classes of FILE (`dropped_classes.jsonl`
/// written WITH a model) of kind KIND that have no no-graph proof (for i-a: the classes rung Z must contract), the
/// first N of them in file order when `--limit` is given; one JSON line per class. For the measurement before rung Z.
fn count_classes_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_graphs::{GroupRequest, Legs, for_each_graph_streamed};
    use std::sync::Mutex;
    let a = Args::parse(args, &[], &["model", "order", "dropped", "kind", "out", "limit", "jobs"])?;
    let model_path = a.one("model")?;
    let (_, scheme, model) = load(model_path)?;
    let order: usize = a.one("order")?.parse().map_err(|e| format!("--order: {e}"))?;
    let kind = a.one("kind")?.to_owned();
    let p = a.one("dropped")?;
    let limit: Option<usize> = a.opt("limit")?.map(str::parse).transpose().map_err(|e| format!("--limit: {e}"))?;
    let jobs: usize = a.opt("jobs")?.unwrap_or("1").parse().map_err(|e| format!("--jobs: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let text = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
    let mut todo = Vec::new();
    let mut no_tuple: Vec<String> = Vec::new();
    for (i, l) in text.lines().enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let v: Value = serde_json::from_str(l).map_err(|e| format!("{p}:{}: {e}", i + 1))?;
        if v["schema"] != feynkit_renorm::class_proofs::DROPPED_SCHEMA {
            return Err(format!("{p}:{}: not a dropped-class line", i + 1));
        }
        if v["kind"] != kind.as_str() || !v["no_graph_proof"].is_null() {
            continue;
        }
        let Some(tuple) = v["tuple"].as_array() else {
            if v["no_graph_refusal"].is_null() {
                return Err(format!("{p}:{}: no tuple (the file must be written with --model)", i + 1));
            }
            no_tuple.push(format!("{} ({})", v["class"].as_str().unwrap_or_default(), v["no_graph_refusal"]));
            continue;
        };
        let strs = |x: &[Value]| x.iter().map(|y| y.as_str().unwrap_or_default().to_owned()).collect::<Vec<_>>();
        todo.push((v["ghost_number"].clone(), strs(v["fields"].as_array().map_or(&[][..], Vec::as_slice)), strs(tuple)));
    }
    let selected = todo.len();
    if let Some(n) = limit {
        todo.truncate(n);
    }
    let lines = Mutex::new(Vec::new());
    let pool = rayon::ThreadPoolBuilder::new().num_threads(jobs).build().map_err(|e| e.to_string())?;
    pool.install(|| {
        todo.par_iter().with_max_len(1).for_each(|(g, fields, tuple)| {
            let t = std::time::Instant::now();
            let request = GroupRequest {
                order,
                legs: Legs::ClassTuple { fields: fields.clone(), particles: tuple.clone() },
                empty_reason: Some("counted for the rung Z measurement".into()),
                one_particle_irreducible: true,
            };
            // nothing of the graphs is held (the DOTs are made for the ids and dropped where they are built)
            let r = for_each_graph_streamed(
                &model,
                &scheme,
                &request,
                1,
                |_, _, _| Ok(()),
                &mut |_, ()| Ok(()),
            );
            let line = match r {
                Ok(group) => json!({"class": fields.join(" "), "ghost_number": g, "n_legs": fields.len(), "order": order,
                    "per_loops": group.per_loops, "graphs": group.per_loops.values().sum::<usize>(),
                    "seconds": t.elapsed().as_secs_f64()}),
                Err(e) => json!({"class": fields.join(" "), "ghost_number": g, "n_legs": fields.len(), "order": order,
                    "error": e.to_string(), "seconds": t.elapsed().as_secs_f64()}),
            };
            lines.lock().expect("lock").push(line);
        });
    });
    let mut lines = lines.into_inner().expect("lock");
    lines.sort_by(|x, y| x["class"].as_str().cmp(&y["class"].as_str()));
    let mut text = String::new();
    for l in &lines {
        text.push_str(&serde_json::to_string(l).map_err(|e| e.to_string())?);
        text.push('\n');
    }
    write_atomic(&out, text.as_bytes())?;
    let with: usize = lines.iter().filter(|l| l["graphs"].as_u64().is_some_and(|n| n > 0)).count();
    let errors: usize = lines.iter().filter(|l| !l["error"].is_null()).count();
    let graphs: u64 = lines.iter().filter_map(|l| l["graphs"].as_u64()).sum();
    let secs: f64 = lines.iter().filter_map(|l| l["seconds"].as_f64()).sum();
    println!(
        "{kind} at order {order}: {selected} selected, {} counted, {with} with graphs, {graphs} graphs, {errors} errors, {secs:.1} s generation in total; {} without a tuple (refused, not counted): {no_tuple:?}",
        lines.len(),
        no_tuple.len()
    );
    Ok(())
}


fn orbits(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["plan"])?;
    let p = a.one("plan")?;
    let v: Value =
        serde_json::from_str(&std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?)
            .map_err(|e| format!("{p}: {e}"))?;
    refuse_plan3(&v)?;
    let s = feynkit_renorm::group_plan::orbit_summary(&v);
    println!(
        "{}",
        serde_json::to_string_pretty(&s).map_err(|e| e.to_string())?
    );
    Ok(())
}

fn relabel_map(args: &[String]) -> Res<()> {
    use feynkit_renorm::group_graphs::{member_index_map, relabel_external_indices};
    let a = Args::parse(args, &[], &["model", "plan", "group", "member", "rep-dots", "out"])?;
    let (_, scheme, model) = load(a.one("model")?)?;
    let plan: Value =
        serde_json::from_str(&std::fs::read_to_string(a.one("plan")?).map_err(|e| e.to_string())?)
            .map_err(|e| e.to_string())?;
    refuse_plan3(&plan)?;
    let gid = a.one("group")?;
    let g = plan["groups"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|g| g["id"].as_str() == Some(gid))
        .ok_or_else(|| format!("the plan has no group {gid}"))?;
    let strs = |v: &Value, k: &str| -> Vec<String> {
        v.as_array()
            .into_iter()
            .flatten()
            .map(|l| l[k].as_str().unwrap_or("").to_owned())
            .collect()
    };
    let class = strs(&g["legs"], "field");
    let rep = strs(&g["legs"], "particle");
    let member: Vec<String> = a
        .one("member")?
        .split_whitespace()
        .map(str::to_owned)
        .collect();
    let m = g["orbit"]["members"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|m| {
            m["components"].as_array().is_some_and(|c| {
                c.iter()
                    .map(|x| x.as_str().unwrap_or(""))
                    .eq(member.iter().map(String::as_str))
            })
        })
        .ok_or_else(|| format!("{gid} has no member {member:?}"))?;
    let perm: Vec<usize> = m["permutation"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| x.as_u64().map(|v| v as usize))
        .collect();
    let rule_sign = m["sign"].as_i64().ok_or("no sign")?;
    let order: usize = plan["order"].as_u64().ok_or("no order")? as usize;
    let map = member_index_map(&scheme, &rep, &member, &perm).map_err(|e| e.to_string())?;
    let out = PathBuf::from(a.one("out")?);
    std::fs::create_dir_all(out.join("dots")).map_err(|e| e.to_string())?;
    // the member's native graphs by content
    let request = GroupRequest {
        order,
        legs: Legs::ClassTuple {
            fields: class.clone(),
            particles: member.clone(),
        },
        empty_reason: Some("relabel-map".into()),
        one_particle_irreducible: true,
    };
    let mut native: BTreeMap<String, Vec<(String, String, Option<i64>, u64)>> = BTreeMap::new();
    let group = generate_group(&model, &scheme, &request).map_err(|e| e.to_string())?;
    for gr in &group.graphs {
        let c = content_of(&gr.dot, &scheme, &|r: &str| Ok(r.to_owned()))?;
        native.entry(c.key).or_default().push((
            gr.id.clone(),
            gr.dot.clone(),
            gr.sign,
            gr.symmetry_factor,
        ));
    }
    let mut pairs = Vec::new();
    let mut unmatched_rep = Vec::new();
    let mut used = BTreeSet::new();
    let mut sign_rule_holds = 0usize;
    let mut sign_rule_fails = Vec::new();
    let mut rep_files: Vec<PathBuf> = Vec::new();
    find_dots(Path::new(a.one("rep-dots")?), &mut rep_files)?;
    rep_files.sort();
    for f in &rep_files {
        let text = std::fs::read_to_string(f).map_err(|e| e.to_string())?;
        let parsed = dot::parse(&text).map_err(|e| e.to_string())?;
        let rep_id = parsed
            .graph
            .get("feynkit_name")
            .cloned()
            .unwrap_or_default();
        let rep_c = content_key(&parsed, &scheme, &|r: &str| Ok(r.to_owned()))
            .map_err(|e| e.to_string())?;
        let relabelled = relabel_external_indices(&parsed, &map).map_err(|e| e.to_string())?;
        let c = content_key(&relabelled, &scheme, &|r: &str| Ok(r.to_owned()))
            .map_err(|e| e.to_string())?;
        match native.get(&c.key).map(Vec::as_slice) {
            Some([(nid, ndot, nsign, nsf)]) => {
                if !used.insert(nid.clone()) {
                    return Err(format!(
                        "native graph {nid} matched twice (one-to-one break)"
                    ));
                }
                std::fs::write(out.join("dots").join(format!("{nid}.dot")), ndot)
                    .map_err(|e| e.to_string())?;
                let holds = match (rep_c.sign, nsign) {
                    (Some(a), Some(b)) => b * 1 == a * rule_sign,
                    _ => false,
                };
                if holds {
                    sign_rule_holds += 1;
                } else {
                    sign_rule_fails.push(json!({"rep": rep_id, "native": nid, "rep_sign": rep_c.sign, "native_sign": nsign}));
                }
                pairs.push(json!({"rep": rep_id, "native": nid, "rep_sign": rep_c.sign, "native_sign": nsign,
                    "symmetry_factor_equal": *nsf == rep_c.symmetry_factor}));
            }
            Some(many) => {
                return Err(format!(
                    "{rep_id}: {} native graphs of one content (one-to-one break)",
                    many.len()
                ));
            }
            None => unmatched_rep.push(rep_id),
        }
    }
    let unmatched_native: Vec<&String> = native
        .values()
        .flatten()
        .map(|x| &x.0)
        .filter(|id| !used.contains(*id))
        .collect();
    let clean =
        unmatched_rep.is_empty() && unmatched_native.is_empty() && sign_rule_fails.is_empty();
    let doc = json!({
        "group": gid, "member": member, "permutation": perm, "rule_sign": rule_sign,
        "external_index_map": map.iter().map(|(a, b)| json!([a, b])).collect::<Vec<_>>(),
        "rep_graphs": rep_files.len(), "native_graphs": group.graphs.len(), "matched": pairs.len(),
        "unmatched_rep": unmatched_rep, "unmatched_native": unmatched_native,
        "wick_sign_rule": "native Wick sign = representative's Wick sign x the orbit sign",
        "wick_sign_rule_holds": sign_rule_holds, "wick_sign_rule_fails": sign_rule_fails,
        "pairs": pairs, "clean": clean,
    });
    std::fs::write(
        out.join("map.json"),
        serde_json::to_string_pretty(&doc).map_err(|e| e.to_string())? + "\n",
    )
    .map_err(|e| e.to_string())?;
    println!(
        "{gid} -> {member:?}: {} rep graphs, {} native, {} matched, wick sign rule {} holds / {} fails, clean {clean}",
        rep_files.len(),
        group.graphs.len(),
        doc["matched"],
        sign_rule_holds,
        doc["wick_sign_rule_fails"]
            .as_array()
            .map_or(0, |v| v.len())
    );
    if clean {
        Ok(())
    } else {
        Err("not one to one or the sign rule fails (see map.json)".into())
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// The occurrence-label probe (`feynkit_renorm::label_probe`)
// ---------------------------------------------------------------------------------------------------------------------

/// `label-probe --model M --out DIR`: the probe models of `M` (module `label_probe`): `B.json` (factorised rows, no
/// label), `L2-F.json`, `L2-W.json` (factorised / rows as written), with labels on `S0_G_G_G_G` (ids 101..),
/// `DeltaS1_G_G_G_G` (201..) and `Delta1_gh_G_Q1_Q1bar` (301); each checked (FeynKit's model load, the scheme's
/// reader, `check_model`, per labelled rule rows x couplings with every label set to 1 equal to `M`'s matrix, the
/// label table read back); `DIR/probe.json` lists the sha256 of `M` and of every model, the rows and the checks. Exit
/// 2 on any refusal (nothing is written then).
fn label_probe_models(args: &[String]) -> Res<()> {
    use feynkit_renorm::label_probe::{
        Carrier, Form, ProbeRule, ProbeSpec, check_rule_matrix, label_table, probe_model,
    };
    let a = Args::parse(args, &[], &["model", "out"])?;
    let source_path = a.one("model")?;
    let source_text = std::fs::read_to_string(source_path).map_err(|e| format!("{source_path}: {e}"))?;
    let source: Value = serde_json::from_str(&source_text).map_err(|e| format!("{source_path}: {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    let rules = vec![
        ProbeRule { rule: "S0_G_G_G_G".into(), first_id: 101 },
        ProbeRule { rule: "DeltaS1_G_G_G_G".into(), first_id: 201 },
        ProbeRule { rule: "Delta1_gh_G_Q1_Q1bar".into(), first_id: 301 },
    ];
    let arms = [
        ("B", None, Form::Factorised),
        ("L2-F", Some(Carrier::Bare), Form::Factorised),
        ("L2-W", Some(Carrier::Bare), Form::Written),
    ];
    let mut built = Vec::new();
    let mut listing = serde_json::Map::new();
    for (arm, carrier, form) in arms {
        let spec = ProbeSpec { carrier, form, rules: rules.clone() };
        let m = probe_model(&source_text, &spec).map_err(|e| format!("REFUSED {arm}: {e}"))?;
        let probe: Value = serde_json::from_str(&m.text).map_err(|e| format!("{arm}: {e}"))?;
        let scheme = Scheme::from_text(&m.text).map_err(|e| format!("REFUSED {arm}: scheme: {e}"))?;
        let model = Model::from_json(&m.text).map_err(|e| format!("REFUSED {arm}: FeynKit does not load it: {e}"))?;
        scheme.check_model(&model).map_err(|e| format!("REFUSED {arm}: {e}"))?;
        for r in &rules {
            check_rule_matrix(&source, &probe, &r.rule).map_err(|e| format!("REFUSED {arm}: {e}"))?;
        }
        let table = label_table(&probe).map_err(|e| format!("REFUSED {arm}: {e}"))?;
        if table.is_some() != carrier.is_some() {
            return Err(format!("REFUSED {arm}: the label table read back does not match the carrier"));
        }
        listing.insert(arm.into(), json!({
            "file": format!("{arm}.json"),
            "sha256": sha256_hex(m.text.as_bytes()),
            "carrier": carrier.map(Carrier::number),
            "form": match form { Form::Written => "written", Form::Factorised => "factorised" },
            "rules": m.report,
            "label_table": table.as_ref().map(|t| json!({
                "carrier": t.carrier.number(),
                "rules": t.rules.iter().map(|(n, r)| (n.clone(), json!({"ids": r.ids}))).collect::<serde_json::Map<_, _>>(),
            })),
            "checks": ["feynkit_model::Model::from_json", "group_graphs::Scheme::from_text", "Scheme::check_model",
                       "label_probe::check_rule_matrix (every labelled rule)", "label_probe::label_table"],
        }));
        built.push((arm, m.text));
    }
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    for (arm, text) in &built {
        std::fs::write(out.join(format!("{arm}.json")), text).map_err(|e| e.to_string())?;
    }
    let doc = json!({
        "version": "mu_probe-label-probe/1",
        "source": {"file": Path::new(source_path).file_name().map(|n| n.to_string_lossy().into_owned()),
                   "sha256": sha256_hex(source_text.as_bytes())},
        "labelled_rules": rules.iter().map(|r| json!({"rule": r.rule, "first_id": r.first_id})).collect::<Vec<_>>(),
        "models": listing,
    });
    std::fs::write(out.join("probe.json"), serde_json::to_string_pretty(&doc).expect("json"))
        .map_err(|e| e.to_string())?;
    println!("probe models -> {}: {}", out.display(), built.iter().map(|(a, _)| *a).collect::<Vec<_>>().join(" "));
    Ok(())
}

fn dot_files(dir: &Path) -> Res<Vec<PathBuf>> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().is_some_and(|x| x == "dot"))
        .collect();
    files.sort();
    Ok(files)
}

/// `check-labels --model M --dots DIR [--allow-no-rewrite] [--out FILE]`: the DOT checker
/// (`label_probe::check_dot`) on every DOT of DIR; prints one line per refusal; exit 2 if any.
fn check_labels(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["allow-no-rewrite"], &["model", "dots", "out"])?;
    let (_, scheme, model) = load(a.one("model")?)?;
    let dir = PathBuf::from(a.one("dots")?);
    let allow = a.flag("allow-no-rewrite")?;
    let mut refused = Vec::new();
    let mut graphs = Vec::new();
    let files = dot_files(&dir)?;
    for f in &files {
        let text = std::fs::read_to_string(f).map_err(|e| format!("{}: {e}", f.display()))?;
        match feynkit_renorm::label_probe::check_dot(&text, &model, scheme.labels.as_ref(), allow) {
            Ok(found) => graphs.push(json!({"file": f.file_name().map(|n| n.to_string_lossy().into_owned()), "occurrences": found.to_json()})),
            Err(e) => {
                println!("REFUSED {}: {e}", f.display());
                refused.push(json!({"file": f.file_name().map(|n| n.to_string_lossy().into_owned()), "refusal": e.to_string()}));
            }
        }
    }
    if let Some(out) = a.opt("out")? {
        let doc = json!({"version": "mu_probe-check-labels/1", "model_sha256": scheme.model_sha256,
            "carrier": scheme.labels.as_ref().map(|t| t.carrier.number()), "dots": files.len(),
            "refused": refused, "graphs": graphs});
        std::fs::write(out, serde_json::to_string_pretty(&doc).expect("json")).map_err(|e| e.to_string())?;
    }
    println!("check-labels: {} DOTs, {} refused", files.len(), refused.len());
    if refused.is_empty() { Ok(()) } else { Err(format!("{} DOTs refused", refused.len())) }
}

/// The content of a DOT file: (content key, slot key, symmetry factor, sign).
fn content_tuple(path: &Path, scheme: &Scheme) -> Res<(String, String, u64, Option<i64>)> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let c = content_of(&text, scheme, &|r: &str| Ok(r.to_owned()))?;
    Ok((c.key, c.slot_key, c.symmetry_factor, c.sign))
}

/// `content-order --model M --dots DIR --out DIR2`: every DOT of DIR hard-linked (copied if that fails) into DIR2
/// as `<rank>_<id>.dot`, the rank of its (content key, slot key, symmetry factor, sign) among the group's: one
/// content order in every arm, so the engine (which imports a directory in file-name order) runs the graphs of
/// every arm in the same order. Two graphs of one content are refused.
fn content_order(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["model", "dots", "out"])?;
    let (_, scheme, _) = load(a.one("model")?)?;
    let dir = PathBuf::from(a.one("dots")?);
    let out = PathBuf::from(a.one("out")?);
    let mut keyed = Vec::new();
    for f in dot_files(&dir)? {
        keyed.push((content_tuple(&f, &scheme)?, f));
    }
    keyed.sort();
    for w in keyed.windows(2) {
        if w[0].0 == w[1].0 {
            return Err(format!("two graphs of one content: {} and {}", w[0].1.display(), w[1].1.display()));
        }
    }
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let mut order = Vec::new();
    for (rank, (key, f)) in keyed.iter().enumerate() {
        let name = format!("{rank:05}_{}", f.file_name().expect("file").to_string_lossy());
        let target = out.join(&name);
        if std::fs::hard_link(f, &target).is_err() {
            std::fs::copy(f, &target).map_err(|e| format!("{}: {e}", target.display()))?;
        }
        order.push(json!({"rank": rank, "file": name, "content_sha256": sha256_hex(key.0.as_bytes())}));
    }
    std::fs::write(out.join("content_order.json"), serde_json::to_string_pretty(&json!({
        "version": "mu_probe-content-order/1", "model_sha256": scheme.model_sha256, "graphs": order})).expect("json"))
        .map_err(|e| e.to_string())?;
    println!("content order: {} graphs -> {}", keyed.len(), out.display());
    Ok(())
}

/// `same-graphs --a DIR --b DIR [--any-interface-order]`: every DOT of the two directories byte-identical (the same file
/// names) and their `graphs.json` equal but for `seconds`; exit 2 otherwise (each difference printed). With the option a
/// DOT may differ in the order inside its `num_interface` lists ([`feynkit_renorm::same_dot`]) and is counted; a list in
/// another order with an axis that no index names, or with one entry twice, is a difference.
fn same_graphs(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["any-interface-order"], &["a", "b"])?;
    let (da, db) = (PathBuf::from(a.one("a")?), PathBuf::from(a.one("b")?));
    let any_order = a.flag("any-interface-order")?;
    let names = |d: &Path| -> Res<BTreeSet<String>> {
        Ok(dot_files(d)?.iter().map(|p| p.file_name().expect("file").to_string_lossy().into_owned()).collect())
    };
    let (na, nb) = (names(&da)?, names(&db)?);
    let mut problems = Vec::new();
    for n in na.symmetric_difference(&nb) {
        problems.push(format!("{n} only on one side"));
    }
    let (mut bytes, mut reordered, mut lists, mut unnamed) = (0_usize, 0_usize, 0_usize, 0_usize);
    for n in na.intersection(&nb) {
        let x = std::fs::read(da.join(n)).map_err(|e| e.to_string())?;
        let y = std::fs::read(db.join(n)).map_err(|e| e.to_string())?;
        if !any_order {
            if x == y { bytes += 1 } else { problems.push(format!("{n} differs")) }
            continue;
        }
        let text = |t: Vec<u8>| String::from_utf8(t).map_err(|e| e.to_string());
        match text(x).and_then(|x| feynkit_renorm::same_dot::compare(&x, &text(y)?)) {
            Ok(s) if s.reordered == 0 => bytes += 1,
            Ok(s) => {
                (reordered, lists, unnamed) = (reordered + 1, lists + s.reordered, unnamed + s.unnamed);
                if s.unnamed > 0 {
                    problems.push(format!("{n}: {} lists in another order with an entry without an index, or one twice", s.unnamed));
                }
            }
            Err(e) => problems.push(format!("{n}: {e}")),
        }
    }
    let listing = |d: &Path| -> Res<Value> {
        let mut v: Value = serde_json::from_str(
            &std::fs::read_to_string(d.join("graphs.json")).map_err(|e| format!("{}: {e}", d.display()))?,
        )
        .map_err(|e| e.to_string())?;
        v.as_object_mut().ok_or("graphs.json is not an object")?.remove("seconds");
        Ok(v)
    };
    if listing(&da)? != listing(&db)? {
        problems.push("graphs.json differs (seconds removed)".into());
    }
    for p in &problems {
        println!("DIFFERENT {p}");
    }
    if any_order {
        println!(
            "same-graphs: {bytes} DOTs equal by bytes, {reordered} with another order inside num_interface only ({lists} lists, {unnamed} of them with an entry without an index or one twice), anything else: {}",
            problems.len()
        );
    }
    println!("same-graphs: {} DOTs on each side, {} differences", na.len().max(nb.len()), problems.len());
    if problems.is_empty() { Ok(()) } else { Err(format!("{} differences", problems.len())) }
}

/// `pair-content --a DIR --b DIR`: the graphs of the two directories (their `graphs.json`) one to one by (content
/// sha256, symmetry factor, Wick sign), each content once per side; exit 2 otherwise.
fn pair_content(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["a", "b"])?;
    let read = |d: &str| -> Res<BTreeMap<(String, String, String), Vec<String>>> {
        let v: Value = serde_json::from_str(
            &std::fs::read_to_string(Path::new(d).join("graphs.json")).map_err(|e| format!("{d}: {e}"))?,
        )
        .map_err(|e| e.to_string())?;
        let mut m: BTreeMap<(String, String, String), Vec<String>> = BTreeMap::new();
        for g in v["graphs"].as_array().ok_or("no graphs")? {
            let key = (
                g["content_sha256"].as_str().unwrap_or_default().to_owned(),
                g["symmetry_factor"].to_string(),
                g["sign"].to_string(),
            );
            m.entry(key).or_default().push(g["id"].as_str().unwrap_or_default().to_owned());
        }
        Ok(m)
    };
    let (ma, mb) = (read(a.one("a")?)?, read(a.one("b")?)?);
    let mut problems = Vec::new();
    for (k, ids) in ma.iter().chain(mb.iter()) {
        if ids.len() != 1 {
            problems.push(format!("content {} held by {ids:?} on one side", k.0));
        }
    }
    let ka: BTreeSet<_> = ma.keys().collect();
    let kb: BTreeSet<_> = mb.keys().collect();
    for k in ka.symmetric_difference(&kb) {
        problems.push(format!("content {} (symmetry factor {}, sign {}) on one side only", k.0, k.1, k.2));
    }
    for p in &problems {
        println!("UNPAIRED {p}");
    }
    println!("pair-content: {} / {} graphs, {} problems", ma.len(), mb.len(), problems.len());
    if problems.is_empty() { Ok(()) } else { Err(format!("{} problems", problems.len())) }
}

/// `select-rule --dots DIR --rule NAME --out DIR2`: the DOTs of DIR holding a vertex of rule NAME, hard-linked (copied
/// if that fails) into DIR2 with the matching entries of DIR's `graphs.json` (its other fields kept, `selected_rule`
/// added): a sub-group of the same graphs in every arm.
fn select_rule(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &[], &["dots", "rule", "out"])?;
    let dir = PathBuf::from(a.one("dots")?);
    let rule = a.one("rule")?;
    let out = PathBuf::from(a.one("out")?);
    std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
    let mut kept = BTreeSet::new();
    for f in dot_files(&dir)? {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("{}: {e}", f.display()))?;
        let g = dot::parse(&text).map_err(|e| e.to_string())?;
        if g.nodes.iter().any(|(_, at)| at.get("interaction").map(String::as_str) == Some(rule)) {
            let name = f.file_name().expect("file");
            let target = out.join(name);
            if std::fs::hard_link(&f, &target).is_err() {
                std::fs::copy(&f, &target).map_err(|e| format!("{}: {e}", target.display()))?;
            }
            kept.insert(f.file_stem().expect("stem").to_string_lossy().into_owned());
        }
    }
    let mut listing: Value = serde_json::from_str(
        &std::fs::read_to_string(dir.join("graphs.json")).map_err(|e| format!("{}: {e}", dir.display()))?,
    )
    .map_err(|e| e.to_string())?;
    let graphs: Vec<Value> = listing["graphs"]
        .as_array()
        .ok_or("graphs.json: no graphs")?
        .iter()
        .filter(|g| g["id"].as_str().is_some_and(|id| kept.contains(id)))
        .cloned()
        .collect();
    if graphs.len() != kept.len() {
        return Err(format!("{} DOTs selected, {} in graphs.json", kept.len(), graphs.len()));
    }
    listing["graphs"] = json!(graphs);
    listing["selected_rule"] = json!(rule);
    std::fs::write(out.join("graphs.json"), serde_json::to_string_pretty(&listing).expect("json"))
        .map_err(|e| e.to_string())?;
    println!("select-rule {rule}: {} graphs -> {}", kept.len(), out.display());
    Ok(())
}

/// `networks --model M (--dots DIR | --seal TSV --seal-sha256 HEX --chunks TSV --chunks-sha256 HEX --tree DIR) --out
/// OUT [--class C]... [--concrete-model NAME] [--threads N]`: THE DOT-ONLY MODE, from DOT files or from the
/// chunks of a seal (`feynkit_renorm::group_plan::sealed::networks`): per class `networks.jsonl` and, with values,
/// `coordinates.jsonl`, and `class_bases.jsonl` (formats: `feynkit_renorm::networks::formats`). A hidden `--plant
/// <name>` (tests of rung C only: `source_slot_off_by_one`, `swap_two_decorations`) is announced on stderr and recorded
/// in the output directory's `PLANT` file. Every other option is refused.
fn networks(args: &[String]) -> Res<()> {
    let a = Args::parse(args, &["record-primes"], &["model", "dots", "out", "class", "concrete-model", "threads", "plant", "expect",
        "seal", "seal-sha256", "chunks", "chunks-sha256", "tree"])?;
    let sealed = ["seal", "seal-sha256", "chunks", "chunks-sha256", "tree"].map(|k| a.opt(k)).into_iter().collect::<Res<Vec<_>>>()?;
    let sealed = match (a.opt("dots")?, sealed.iter().flatten().count()) {
        (Some(_), 0) => None,
        (None, 5) => Some(read_seal(&a)?),
        _ => return Err("networks: --dots, or all of --seal --seal-sha256 --chunks --chunks-sha256 --tree".into()),
    };
    let threads: usize = a.opt("threads")?.unwrap_or("16").parse().map_err(|e| format!("--threads: {e}"))?;
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .map_err(|e| e.to_string())?;
    let path = a.one("model")?;
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let mut m = feynkit_renorm::networks::build::NetModel::from_text(&text).map_err(|e| format!("REFUSED {e}"))?;
    let out = PathBuf::from(a.one("out")?);
    if let Some(p) = a.opt("plant")? {
        let (name, rule) = match p.split_once(':') {
            Some((n, r)) => (n, Some(r.to_owned())),
            None => (p, None),
        };
        m.plant = feynkit_renorm::networks::build::Plant::from_name(name).ok_or_else(|| format!("--plant {p}: unknown"))?;
        m.plant_rule = rule;
        if m.plant == feynkit_renorm::networks::build::Plant::TransposeGenerator && m.plant_rule.is_none() {
            return Err("--plant transpose_generator:<rule> needs its rule".into());
        }
        eprintln!("feynkit-group-graphs networks: PLANT {p} (a test of rung C; never a production output)");
        std::fs::create_dir_all(&out).map_err(|e| e.to_string())?;
        std::fs::write(out.join("PLANT"), format!("{p}\n")).map_err(|e| e.to_string())?;
    }
    let opts = feynkit_renorm::networks::dotonly::Options {
        dots: PathBuf::from(a.opt("dots")?.unwrap_or_default()),
        out: out.clone(),
        classes: a.many("class")?,
        concrete_model: a.opt("concrete-model")?.map(str::to_owned),
        record_primes: a.flag("record-primes")?,
    };
    let t = std::time::Instant::now();
    // A model without values runs NETWORKS ONLY, said here and in every class line
    if feynkit_renorm::networks::dotonly::concrete_model(&m, opts.concrete_model.as_deref())
        .map_err(|e| format!("REFUSED {e}"))?
        .is_none()
    {
        println!(
            "networks only: the model's index block has no values (no concrete model), so coordinates.jsonl and the \
             class bases are NOT written, by design; every class line says \"mode\": \"networks_only\" and its fixed \
             texts arithmetic and heads.text are null"
        );
    }
    let lines = match &sealed {
        None => feynkit_renorm::networks::dotonly::run(&m, &opts),
        Some((seal, table)) => {
            feynkit_renorm::group_plan::sealed::networks(&m, &opts, seal, table, Path::new(a.one("tree")?))
        }
    }
    .map_err(|e| format!("REFUSED {e}"))?;
    let mut refused = 0;
    for l in &lines {
        if opts.classes.is_empty() || opts.classes.contains(&l.class) {
            println!(
                "class {}: {} graphs, {} decorations, status {}{}",
                l.class,
                l.counts.graphs,
                l.counts.decorations,
                l.status,
                l.refusal.as_ref().map(|r| format!(" [{}] {}: {}", r.name, r.graph.clone().unwrap_or_default(), r.detail)).unwrap_or_default()
            );
            if l.status == "refused" {
                refused += 1;
            }
            // a model with a flavour group: the distinct flavour factors of the class's non-zero coordinates, read
            // back from its coordinates.jsonl (no line for a class without flavour factors)
            if l.status == "generated" && l.concrete_model.is_some() {
                let path = out.join(&l.class).join("coordinates.jsonl");
                let text = std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
                let mut fl: BTreeSet<String> = BTreeSet::new();
                // the form of the loaded model: the file never chooses its schema
                let words = feynkit_renorm::networks::flavour::FlavourCtx::new(&m, &l.legs, &l.class).map_err(|e| e.to_string())?;
                let form = feynkit_renorm::networks::flavour::value_form(&words);
                for row in text.lines().filter(|r| !r.trim().is_empty()) {
                    let v: Value = serde_json::from_str(row).map_err(|e| format!("{}: {e}", path.display()))?;
                    let c = feynkit_renorm::networks::formats::CoordinatesLine::read(&v, form).map_err(|e| e.to_string())?;
                    fl.extend(c.coordinates.iter().filter(|x| !x.value.is_zero()).filter_map(|x| x.flavour.clone()));
                }
                if !fl.is_empty() {
                    println!("class {}: {} flavour factors: {}", l.class, fl.len(), fl.into_iter().collect::<Vec<_>>().join(" | "));
                }
            }
        }
    }
    println!("networks: {} classes in {:.1} s -> {}", lines.len(), t.elapsed().as_secs_f64(), out.display());
    // --expect TSV: the graph count per class compared with a counting run's (header column `multiplet_graphs`,
    // classes written with spaces): every class of the file and of this run, a difference named
    let mut differ = 0;
    if let Some(path) = a.opt("expect")? {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let mut rows = text.lines();
        let header: Vec<&str> = rows.next().unwrap_or("").split('\t').collect();
        let col = header
            .iter()
            .position(|h| *h == "multiplet_graphs")
            .ok_or_else(|| format!("{path}: no column multiplet_graphs"))?;
        let mut want: BTreeMap<String, u64> = BTreeMap::new();
        for r in rows.filter(|r| !r.trim().is_empty()) {
            let f: Vec<&str> = r.split('\t').collect();
            let n = f.get(col).and_then(|x| x.parse::<u64>().ok()).ok_or_else(|| format!("{path}: row {r}"))?;
            want.insert(f[0].replace(' ', "_"), n);
        }
        let have: BTreeMap<String, (u64, String)> =
            lines.iter().map(|l| (l.class.clone(), (l.counts.graphs, l.status.clone()))).collect();
        let (mut equal, mut total_want, mut total_have) = (0, 0u64, 0u64);
        for (c, n) in &want {
            total_want += n;
            match have.get(c) {
                Some((m, st)) => {
                    total_have += m;
                    if m == n {
                        equal += 1;
                    } else {
                        differ += 1;
                        println!("COUNT DIFFERS class {c}: {m} graphs here ({st}), {n} in {path}");
                    }
                }
                None => {
                    if *n != 0 {
                        differ += 1;
                    }
                    println!("COUNT class {c}: not in this run ({n} in {path})");
                }
            }
        }
        for c in have.keys().filter(|c| !want.contains_key(*c)) {
            differ += 1;
            println!("COUNT class {c}: not in {path}");
        }
        println!(
            "counts: {equal} classes equal, {differ} differ; total {total_have} graphs here, {total_want} in {path}"
        );
    }
    if refused > 0 {
        return Err(format!("{refused} classes refused"));
    }
    if differ > 0 {
        return Err(format!("{differ} classes differ in their graph count"));
    }
    Ok(())
}

/// `networks-verify --model M --out DIR [--class C]... [--flavour-values FILE --flavour-values-sha256 HEX]`: the
/// READ-BACK check of the DOT-only outputs in DIR (`feynkit_renorm::networks::verify`): per class with a basis, the
/// written basis expressions evaluated (Gram matrix = the written one) and every coordinates line's residual against
/// its networks line zero. A class of a MODEL with a flavour group (decided by the loaded model, never by the files) is
/// checked instead by THE NUMERIC FLAVOUR CHECK (`verify::verify_flavour`) under the value set of the file
/// `--flavour-values` (a numeric generation dimension and exact Yukawa tables; a separate file bound by its sha256
/// `--flavour-values-sha256`, never in the model: `verify::model_with_values`), and refused `written_flavour` without
/// that option. Every class line must name the model's index-model fingerprint (`written_model`); every file is read in
/// the form of the loaded model; networks and coordinates must be a bijection with the class line's counts, a generated
/// class without lines is refused (`written_empty`). Only a class without graphs is passed over: one with the status
/// `refused`, or `generated` without a basis, is refused (`not_verifiable`), and it is an error when a class of
/// `--class` has no line or when no class at all was verified. A hidden `--plant-drop-sign J` (a test of the check)
/// flips the sign of written element J first. Every other option refused.
fn networks_verify(args: &[String]) -> Res<()> {
    use feynkit_renorm::networks::formats::{ClassBasisLine, CoordinatesLine, NetworksLine};
    let a = Args::parse(
        args,
        &[],
        &["model", "out", "class", "plant-drop-sign", "flavour-values", "flavour-values-sha256"],
    )?;
    let (mut fl_classes, mut fl_terms, mut fl_mismatches) = (0u64, 0u64, 0u64);
    let mut tables: BTreeSet<String> = BTreeSet::new();
    let path = a.one("model")?;
    let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
    let m = feynkit_renorm::networks::build::NetModel::from_text(&text).map_err(|e| format!("REFUSED {e}"))?;
    // the N = 3 tables: a separate file bound by its digest, installed in memory in a copy of the model
    let check_model = match (a.opt("flavour-values")?, a.opt("flavour-values-sha256")?) {
        (Some(f), Some(sha)) => {
            let bytes = std::fs::read(f).map_err(|e| format!("{f}: {e}"))?;
            let (mc, name) = feynkit_renorm::networks::verify::model_with_values(&text, &bytes, sha)
                .map_err(|e| format!("REFUSED {e}"))?;
            println!("networks-verify: flavour values {f} (sha256 {sha}) installed as {name}");
            Some((mc, name))
        }
        (None, None) => None,
        _ => return Err("--flavour-values and --flavour-values-sha256 go together".into()),
    };
    let out = PathBuf::from(a.one("out")?);
    let plant: Option<usize> = match a.opt("plant-drop-sign")? {
        Some(j) => {
            eprintln!("feynkit-group-graphs networks-verify: PLANT drop-sign {j} (a test of the check)");
            Some(j.parse().map_err(|e| format!("--plant-drop-sign: {e}"))?)
        }
        None => None,
    };
    let wanted = a.many("class")?;
    let read = |p: &Path| -> Res<Vec<Value>> {
        let t = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
        t.lines()
            .filter(|l| !l.trim().is_empty())
            .map(|l| serde_json::from_str(l).map_err(|e| format!("{}: {e}", p.display())))
            .collect()
    };
    let (mut ok, mut failed, mut no_graphs) = (0, 0, 0);
    let mut unseen: BTreeSet<&str> = wanted.iter().map(String::as_str).collect();
    let mut stated = BTreeSet::new();
    for v in read(&out.join("class_bases.jsonl"))? {
        let line = ClassBasisLine::read(&v).map_err(|e| e.to_string())?;
        if !stated.insert(line.class.clone()) {
            return Err(format!("REFUSED [two_class_lines] class {}: two lines in class_bases.jsonl", line.class));
        }
        if !wanted.is_empty() && !wanted.contains(&line.class) {
            continue;
        }
        unseen.remove(line.class.as_str());
        if line.index_model_sha256 != m.fingerprint {
            failed += 1;
            println!(
                "class {}: REFUSED [written_model] index model {}, the model's is {}",
                line.class, line.index_model_sha256, m.fingerprint
            );
            continue;
        }
        let dir = out.join(&line.class);
        if line.status == "no_graphs" {
            match ["networks.jsonl", "coordinates.jsonl"].map(|name| dir.join(name)).iter().find(|file| file.exists()) {
                Some(file) => {
                    failed += 1;
                    println!("class {}: REFUSED [written_join] no graphs, and there is '{}'", line.class, file.display());
                }
                None => no_graphs += 1,
            }
            continue;
        }
        if line.basis.is_none() || line.status != "generated" {
            failed += 1;
            let why = line.refusal.as_ref().map_or("no basis".to_owned(), |r| format!("{}: {}", r.name, r.detail));
            println!("class {}: REFUSED [not_verifiable] the status {}, {why}", line.class, line.status);
            continue;
        }
        let nets = read(&dir.join("networks.jsonl"))?
            .iter()
            .map(|v| NetworksLine::read(v).map_err(|e| e.to_string()))
            .collect::<Res<Vec<_>>>()?;
        // the form of the loaded model: the file never chooses its schema
        let words = match feynkit_renorm::networks::flavour::FlavourCtx::new(&m, &line.legs, &line.class) {
            Ok(w) => w,
            Err(e) => {
                failed += 1;
                println!("class {}: REFUSED {e}", line.class);
                continue;
            }
        };
        let form = feynkit_renorm::networks::flavour::value_form(&words);
        let coords = match read(&dir.join("coordinates.jsonl"))?
            .iter()
            .map(|v| CoordinatesLine::read(v, form).map_err(|e| e.to_string()))
            .collect::<Res<Vec<_>>>()
        {
            Ok(c) => c,
            Err(e) => {
                failed += 1;
                println!("class {}: REFUSED {e}", line.class);
                continue;
            }
        };
        if words.is_some() {
            // THE NUMERIC FLAVOUR CHECK: counts per class, mismatches must be 0
            let Some((mc, numeric)) = &check_model else {
                failed += 1;
                println!(
                    "class {}: REFUSED [written_flavour] a model with a flavour group: the numeric check needs --flavour-values FILE --flavour-values-sha256 HEX",
                    line.class
                );
                continue;
            };
            match feynkit_renorm::networks::verify::verify_flavour(mc, &line, &nets, &coords, numeric, plant) {
                Ok(c) => {
                    fl_classes += 1;
                    fl_terms += c.terms;
                    fl_mismatches += c.mismatches();
                    tables.insert(c.tables_sha256.clone());
                    println!(
                        "class {}: flavour check under {numeric}: {} lines, {} terms, {} mismatches (terms {}, lines {}), \
                         {} component evaluations in the primes {:?}, tables sha256 {}{}",
                        line.class,
                        c.lines,
                        c.terms,
                        c.mismatches(),
                        c.term_mismatches,
                        c.line_mismatches,
                        c.evaluations,
                        c.primes,
                        c.tables_sha256,
                        c.first_mismatch.as_ref().map(|d| format!("; first: {d}")).unwrap_or_default()
                    );
                    if c.mismatches() == 0 {
                        ok += 1;
                    } else {
                        failed += 1;
                        println!("class {}: REFUSED [flavour_numeric] {} mismatches", line.class, c.mismatches());
                    }
                }
                Err(e) => {
                    failed += 1;
                    println!("class {}: REFUSED {e}", line.class);
                }
            }
            continue;
        }
        match feynkit_renorm::networks::verify::verify_class(&m, &line, &nets, &coords, plant) {
            Ok(o) => {
                ok += 1;
                println!(
                    "class {}: verified ({} elements, {} lines, {} component evaluations)",
                    line.class, o.elements, o.lines, o.evaluations
                );
            }
            Err(e) => {
                failed += 1;
                println!("class {}: REFUSED {e}", line.class);
            }
        }
    }
    if fl_classes > 0 {
        println!(
            "networks-verify: flavour check: {fl_classes} classes checked, {fl_terms} terms, {fl_mismatches} mismatches, tables sha256 {}",
            tables.into_iter().collect::<Vec<_>>().join(",")
        );
    }
    println!("networks-verify: {ok} classes verified, {failed} refused, {no_graphs} without graphs");
    if failed > 0 {
        return Err(format!("{failed} classes refused"));
    }
    if let Some(class) = unseen.first() {
        return Err(format!("class {class} has no line in class_bases.jsonl: not verified"));
    }
    if ok == 0 {
        return Err("no class was verified".into());
    }
    Ok(())
}

/// `forms --model-a A --model-b B --dots DIR --concrete-model NAME [--class C]... [--threads N]`: THE
/// FORM-INDEPENDENCE CHECK (`feynkit_renorm::networks::forms`) on every DOT of DIR (written from form A), class by
/// class: per graph and basis element the sum over decorations of the coordinate times the product of the row
/// expansions of the rules with more than one row in either form must be the same in both forms. Every graph that
/// differs is named; exit non-zero then. Every other option refused.
fn forms(args: &[String]) -> Res<()> {
    use feynkit_renorm::networks::build::NetModel;
    use feynkit_renorm::networks::forms::FormCheck;
    // The one parser refuses an undeclared option or flag by name.
    let a = Args::parse(args, &[], &["model-a", "model-b", "dots", "concrete-model", "class", "threads"])?;
    let threads: usize = a.opt("threads")?.unwrap_or("16").parse().map_err(|e| format!("--threads: {e}"))?;
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().map_err(|e| e.to_string())?;
    let load = |k: &str| -> Res<NetModel> {
        let p = a.one(k)?;
        let t = std::fs::read_to_string(p).map_err(|e| format!("{p}: {e}"))?;
        NetModel::from_text(&t).map_err(|e| format!("REFUSED {p}: {e}"))
    };
    let (ma, mb) = (load("model-a")?, load("model-b")?);
    let concrete = a.one("concrete-model")?.to_owned();
    let dots = PathBuf::from(a.one("dots")?);
    let mut classes = a.many("class")?;
    if classes.is_empty() {
        for e in std::fs::read_dir(&dots).map_err(|e| e.to_string())? {
            let p = e.map_err(|e| e.to_string())?.path();
            if p.is_dir() {
                classes.push(p.file_name().unwrap().to_string_lossy().into_owned());
            }
        }
    }
    classes.sort();
    let (mut graphs, mut equal, mut differ, mut decs_a, mut decs_b) = (0usize, 0usize, 0usize, 0usize, 0usize);
    for class in &classes {
        let fields = ma.class_fields(class).map_err(|e| e.to_string())?;
        let mut files = Vec::new();
        let mut stack = vec![dots.join(class)];
        while let Some(d) = stack.pop() {
            for e in std::fs::read_dir(&d).map_err(|e| e.to_string())? {
                let p = e.map_err(|e| e.to_string())?.path();
                if p.is_dir() {
                    stack.push(p);
                } else if p.extension().is_some_and(|x| x == "dot") {
                    files.push(p);
                }
            }
        }
        files.sort();
        if files.is_empty() {
            continue;
        }
        let texts: Vec<String> = files.iter().map(|p| std::fs::read_to_string(p).map_err(|e| e.to_string())).collect::<Res<_>>()?;
        let first = ma.build_graph(class, &fields, &texts[0]).map_err(|e| format!("REFUSED {e}"))?;
        let gs = vec![first];
        let legs = feynkit_renorm::networks::dotonly::class_legs(&fields, &gs).map_err(|e| e.to_string())?;
        let fc = FormCheck::new(&ma, &mb, class, &legs, &concrete).map_err(|e| format!("REFUSED class {class}: {e}"))?;
        let results: Vec<_> = texts.par_iter().map(|t| fc.check(class, &fields, t)).collect();
        let (mut e_, mut d_) = (0, 0);
        for r in results {
            graphs += 1;
            match r {
                Ok((na, nb)) => {
                    e_ += 1;
                    decs_a += na;
                    decs_b += nb;
                }
                Err(err) => {
                    d_ += 1;
                    println!("class {class}: {err}");
                }
            }
        }
        equal += e_;
        differ += d_;
        println!("class {class}: {} graphs, {e_} form-independent, {d_} differ", texts.len());
    }
    println!(
        "forms: {graphs} graphs, {equal} equal in both forms, {differ} differ; decorations {decs_a} (form A), {decs_b} (form B)"
    );
    if differ > 0 {
        return Err(format!("{differ} graphs differ between the forms"));
    }
    Ok(())
}

/// `ng-decode-check --store STORE --step RECORD --step-sha256 HEX --model-file M --classes DIR --plan PLAN --verdict
/// VERDICT --verdict-sha256 HEX --flavour-values FILE --flavour-values-sha256 HEX [--class C ...] [--plant
/// swap_traces|erase_assembled]`: THE DECODING CHECK of the tagged class-record reader on a run of a model with a
/// flavour group (`forest_keys::ng_decode::check_run`): the records read only through the fit's binding (the run's
/// gate verdict by its pin, the plan, each record by its class's digest), each class's ASSEMBLED coefficients (what
/// the fit consumes) against a witness assembled from the written record, with the values file bound by its sha256 (N
/// = 3 and N = 4). The port model is the one the store's STEP RECORD names (`ng_result::bind_tool`: the record by its
/// pin and the project's ledger, the store and the run's model file `M` by the record's digests, the store header's
/// model and target, the model file's name; `--model` and a `declared:` statement do not bind), as the step built it:
/// at the step's sampling minimum of the record's order; `--verdict-sha256` must be the record's `inputs.binding.pin`
/// and the plan's bytes its `inputs.plan.sha256` (`ng_result::bind_run_records`). A `binding: ` line and the two limit
/// lines precede the classes. Per class one line; exit 2 when the binding or a class is refused or a mismatch is
/// counted. `--plant`: the reader's controls, which the check must catch. The store of `ng-decode-check` bound to its
/// step record and the run's model file (`ng_result::bind_tool`); each file parsed here with `serde_json`. Returns the
/// bound model and the model file's text: the bytes the binding hashed (not read again).
fn ng_bound_store(a: &Args) -> Res<(feynkit_renorm::ng_result::BoundModel, String)> {
    use feynkit_renorm::ng_result::{INPUT, ResultRefusal, ToolBinding, bind_tool, tool_options};
    let refused = |r: ResultRefusal| format!("REFUSED {r}");
    let (step_path, pin, model_path) =
        tool_options(a.opt("step")?, a.opt("step-sha256")?, a.opt("model-file")?, a.opt("model")?).map_err(refused)?;
    let store_path = a.one("store")?;
    let step = std::fs::read(step_path).map_err(|e| format!("{step_path}: {e}"))?;
    let store = std::fs::read(store_path).map_err(|e| format!("{store_path}: {e}"))?;
    let model_file = std::fs::read(model_path).map_err(|e| format!("{model_path}: {e}"))?;
    let parse = |what: &str, path: &str, bytes: &[u8]| -> Res<serde_json::Value> {
        serde_json::from_slice(bytes)
            .map_err(|e| refused(ResultRefusal { name: INPUT, detail: format!("{what} {path} is not JSON: {e}") }))
    };
    let record = parse("the step record", step_path, &step)?;
    let store_doc = parse("the store", store_path, &store)?;
    let model_doc = parse("the model file", model_path, &model_file)?;
    let bound = bind_tool(&ToolBinding {
        step_record: &step,
        step_record_sha256: pin,
        record: &record,
        store: &store,
        store_doc: &store_doc,
        model_file: &model_file,
        model_doc: &model_doc,
    })
    .map_err(refused)?;
    // bind_tool admitted the model file as UTF-8 (its Input)
    let model_text = String::from_utf8(model_file).map_err(|e| format!("{model_path}: {e}"))?;
    Ok((bound, model_text))
}

fn ng_decode_check_cmd(args: &[String]) -> Res<()> {
    use feynkit_renorm::forest_keys::class_records::ReaderPlant;
    use feynkit_renorm::forest_keys::ng_decode::{RunInput, check_run, read_values};
    let a = Args::parse(
        args,
        &[],
        &[
            "store", "step", "step-sha256", "model-file", "model", "classes", "plan", "verdict", "verdict-sha256",
            "flavour-values", "flavour-values-sha256", "class", "plant",
        ],
    )?;
    // the model the store's STEP RECORD names
    let (bound, model_text) = ng_bound_store(&a)?;
    // the run's gate verdict (by its pin) and plan tied to the store's step record, before anything else is read
    // (ng_result::bind_run_records)
    let verdict_pin = a.one("verdict-sha256")?;
    let plan_path = a.one("plan")?;
    let plan_bytes = std::fs::read(plan_path).map_err(|e| format!("{plan_path}: {e}"))?;
    feynkit_renorm::ng_result::bind_run_records(&bound, verdict_pin, &plan_bytes).map_err(|r| format!("REFUSED {r}"))?;
    let plan_text = String::from_utf8(plan_bytes).map_err(|e| format!("{plan_path}: {e}"))?;
    let verdict_path = a.one("verdict")?;
    let verdict = std::fs::read(verdict_path).map_err(|e| format!("{verdict_path}: {e}"))?;
    let dir = PathBuf::from(a.one("classes")?);
    let values_path = a.one("flavour-values")?;
    let sha = a.one("flavour-values-sha256")?;
    let wanted = a.many("class")?;
    let plant = match a.opt("plant")? {
        None => ReaderPlant::None,
        Some("swap_traces") => ReaderPlant::SwapTraces,
        Some("erase_assembled") => ReaderPlant::EraseAssembled,
        Some(p) => return Err(format!("--plant {p:?}: swap_traces or erase_assembled")),
    };
    if plant != ReaderPlant::None {
        eprintln!("feynkit-group-graphs ng-decode-check: PLANT {plant:?} in the READER (a test of the check)");
    }
    let port = &bound.model;
    let minimum = port.generations();
    let multiplicity = port
        .multiplicity()
        .symbol()
        .ok_or_else(|| format!("the port model {} has no symbolic multiplicity", port.name()))?
        .to_owned();
    let bytes = std::fs::read(values_path).map_err(|e| format!("{values_path}: {e}"))?;
    let values = read_values(&model_text, &bytes, sha, &multiplicity).map_err(|e| format!("REFUSED {e}"))?;
    println!(
        "ng-decode-check: port model {} (the step record {}, sha256 {}) at sampling minimum {minimum}; values {values_path} (sha256 {sha}) installed as {}, {multiplicity} = {}",
        port.name(), a.one("step")?, bound.bound.step_record_sha256, values.set, values.n
    );
    // the binding, one line, before any class line: the members of feynkit-ng-compare's binding block,
    // and the run's verdict pin and plan digest
    println!(
        "binding: step record {} sha256 {}; store {} sha256 {}; model file {} sha256 {}; port model {}; order {}; target {}; verdict pin {}; plan {} sha256 {}",
        a.one("step")?,
        bound.bound.step_record_sha256,
        a.one("store")?,
        bound.bound.store_sha256,
        a.one("model-file")?,
        bound.bound.model_file_sha256,
        bound.port_model,
        bound.order,
        bound.target,
        verdict_pin,
        plan_path,
        bound.plan_sha256
    );
    // the limits of the model's binding and of the record's admission, each a line of its own in this text verdict
    println!("{}", feynkit_renorm::ng_result::MODEL_BINDING_LIMIT);
    println!("{}", feynkit_renorm::ng_result::RECORD_ADMISSION_LIMIT);
    let ids = if wanted.is_empty() { None } else { Some(wanted.as_slice()) };
    let run = check_run(
        &RunInput {
            port,
            model_text: &model_text,
            verdict: &verdict,
            verdict_pin,
            plan_text: &plan_text,
            classes_dir: &dir,
            ids,
            plant,
        },
        &values,
    )
    .map_err(|e| format!("REFUSED {e}"))?;
    let mut refused = 0usize;
    for (id, r) in &run.per_class {
        match r {
            Ok(d) => println!(
                "class {id}: {} keys, {} parts, {} evaluations, {} mismatches{}",
                d.keys,
                d.parts,
                d.evaluations,
                d.mismatches,
                d.first_mismatch.as_deref().map(|m| format!(" (first: {m})")).unwrap_or_default()
            ),
            Err(e) => {
                refused += 1;
                println!("class {id}: REFUSED {e}");
            }
        }
    }
    let t = &run.total;
    println!(
        "decode check: {} distinct plan classes checked of {} generated in the plan, {refused} refused, {} keys, {} parts, {} evaluations, {} mismatches; values sha256 {sha}, {multiplicity} = {}",
        t.classes, run.plan_generated, t.keys, t.parts, t.evaluations, t.mismatches, values.n
    );
    if let Some(m) = &t.first_mismatch {
        println!("first mismatch: {m}");
    }
    if refused > 0 || t.mismatches > 0 || t.classes == 0 {
        return Err(format!(
            "the decoding check FAILED: {refused} classes refused, {} mismatches, {} classes",
            t.mismatches, t.classes
        ));
    }
    Ok(())
}

#[cfg(test)]
mod generate_tests {
    //! `generate` streams its graphs: its DOTs and its listing are those of the generation in memory with the
    //! listing read from the DOTs (two parses per graph, the code before streaming), compared by `same-graphs`, on
    //! one generator thread and on three.
    use super::*;

    const FIXTURE: &str =
        include_str!("../../../feynkit-model/tests/fixtures/schema_v2_example.json");

    /// FeynKit's schema-v2 example with explicit roles, the operators' bookkeeping and a reverse map (the fixture
    /// of `tests/group_graphs.rs` without its bookkeeping-A rule).
    fn model_text() -> String {
        let mut d: Value = serde_json::from_str(FIXTURE).expect("fixture");
        for r in d["vertex_rules"].as_array_mut().expect("rules") {
            if r.get("role").is_none_or(Value::is_null) {
                r["role"] = json!("tree");
            }
            if r.get("loop_order").is_none_or(Value::is_null) {
                r["loop_order"] = json!(0);
            }
        }
        d["extensions"]["hepkit_renorm"] = json!({
            "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}},
            "reverse_map": {"particles": {
                "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"},
                "ghG": {"field": "ghG"}, "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"},
                "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
            }}
        });
        serde_json::to_string(&d).expect("json")
    }

    /// `generate` as it was before streaming: the group generated in memory, each graph's content keys and vertex
    /// rules read from its DOT, the listing written once (`seconds` 0: `same-graphs` ignores it).
    fn generate_in_memory(model: &str, order: usize, legs: Legs, out: &Path) {
        let (_, scheme, model) = load(model).expect("model");
        let request = GroupRequest {
            order,
            legs,
            empty_reason: None,
            one_particle_irreducible: true,
        };
        let group = generate_group(&model, &scheme, &request).expect("group");
        std::fs::create_dir_all(out).expect("dir");
        let mut list = Vec::new();
        for g in &group.graphs {
            std::fs::write(out.join(format!("{}.dot", g.id)), &g.dot).expect("write");
            let c = content_of(&g.dot, &scheme, &|r: &str| Ok(r.to_owned())).expect("content");
            let mut rules: Vec<String> = dot::parse(&g.dot)
                .expect("parse")
                .nodes
                .iter()
                .filter_map(|(_, a)| a.get("interaction").cloned())
                .collect();
            rules.sort();
            list.push(json!({
                "id": g.id, "tuple": g.tuple, "loops": g.loops, "position": g.position,
                "symmetry_factor": g.symmetry_factor, "sign": g.sign,
                "content_sha256": sha256_hex(c.key.as_bytes()),
                "slot_content_sha256": sha256_hex(c.slot_key.as_bytes()),
                "vertex_rules": rules,
            }));
        }
        let listing = json!({
            "version": "feynkit-group-graphs/1",
            "group": group.name, "order": group.order, "ghost_number": group.ghost,
            "model_sha256": scheme.model_sha256, "tuples": group.tuples,
            "graphs_per_loop_count": group.per_loops, "graphs": list,
            "vetoed_bookkeeping_a_rules": group.vetoed_rules.len(),
            "empty_reason": group.empty_reason,
            "selection": SELECTION,
            "seconds": 0.0,
        });
        std::fs::write(
            out.join("graphs.json"),
            serde_json::to_string_pretty(&listing).expect("json"),
        )
        .expect("write");
    }

    #[test]
    fn streamed_generate_is_the_generation_in_memory() {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or_default();
        let root = std::env::temp_dir().join(format!(
            "feynkit-group-graphs-generate-{}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&root).expect("dir");
        let model = root.join("model.json");
        std::fs::write(&model, model_text()).expect("model");
        let m = model.display().to_string();
        let args = |order: usize, flag: &str, value: &str, out: &Path| -> Vec<String> {
            vec![
                "--model".into(),
                m.clone(),
                "--order".into(),
                order.to_string(),
                format!("--{flag}"),
                value.into(),
                "--out".into(),
                out.display().to_string(),
            ]
        };
        let words = |v: &str| v.split_whitespace().map(str::to_owned).collect::<Vec<_>>();
        // two legs, three legs (ghost number 1), one leg (the one-leg route)
        for (flag, value) in [
            ("fields", "G G"),
            ("fields", "Q Qbar"),
            ("particles", "ghG Q Q~"),
            ("fields", "ghG"),
        ] {
            let legs = if flag == "fields" {
                Legs::Fields(words(value))
            } else {
                Legs::Particles(words(value))
            };
            let name = value.replace(' ', "_");
            let a = root.join(format!("{name}.memory"));
            generate_in_memory(&m, 2, legs, &a);
            for threads in [None, Some("3")] {
                let b = root.join(format!("{name}.streamed{}", threads.unwrap_or("")));
                let mut given = args(2, flag, value, &b);
                if let Some(n) = threads {
                    given.extend(["--threads".to_owned(), n.to_owned()]);
                }
                generate(&given).expect("generate");
                assert!(
                    !dot_files(&b).expect("dots").is_empty(),
                    "{value}: no graph"
                );
                same_graphs(&[
                    "--a".into(),
                    a.display().to_string(),
                    "--b".into(),
                    b.display().to_string(),
                ])
                .expect("same graphs");
            }
        }
        // a thread count below 1 is refused before any work
        let mut zero = args(2, "fields", "G G", &root.join("zero"));
        zero.extend(["--threads".to_owned(), "0".to_owned()]);
        let e = generate(&zero).expect_err("zero threads");
        assert!(e.contains("--threads"), "{e}");
        assert!(!root.join("zero").exists());
        // a refusal leaves nothing of the run behind
        let refused = root.join("refused");
        let e = generate(&args(1, "fields", "Q", &refused)).expect_err("an empty group");
        assert!(e.starts_with("REFUSED"), "{e}");
        assert!(!refused.exists());
        let _ = std::fs::remove_dir_all(&root);
    }

    /// `graphs.json` as written, every line but the top-level `seconds` (the only field that depends on the run).
    fn listing_bytes(dir: &Path) -> Vec<String> {
        std::fs::read_to_string(dir.join("graphs.json"))
            .expect("graphs.json")
            .lines()
            .filter(|l| !l.starts_with("  \"seconds\": "))
            .map(str::to_owned)
            .collect()
    }

    /// `same-graphs --any-interface-order` on a generated class: an unchanged copy and one with a list turned round pass
    /// (the second only with the option); every other change is refused, with the option too.
    #[test]
    fn another_order_of_an_interface_is_all_that_the_option_allows() {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or_default();
        let root = std::env::temp_dir()
            .join(format!("feynkit-group-graphs-order-{}-{nanos}", std::process::id()));
        std::fs::create_dir_all(&root).expect("dir");
        let (model, a) = (root.join("model.json"), root.join("a"));
        std::fs::write(&model, model_text()).expect("model");
        let given = ["--model", &model.display().to_string(), "--order", "2", "--fields", "Q Qbar", "--out", &a.display().to_string()];
        generate(&given.map(str::to_owned)).expect("generate");
        // a file with a list of two entries or more, and the text with that list turned round
        let turned = |text: &str| {
            text.match_indices("num_interface=\"").find_map(|(at, key)| {
                let (value, used) = dot::read_quoted_body(&text[at + key.len()..]);
                let mut list: Vec<String> = serde_json::from_str(&value).expect("list");
                list.reverse();
                let (before, after) = (&text[..at + key.len()], &text[at + key.len() + used - 1..]);
                (list.len() > 1).then(|| format!("{before}{}{after}", dot::escape(&serde_json::to_string(&list).expect("json"))))
            })
        };
        let (file, text, other) = dot_files(&a)
            .expect("dots")
            .into_iter()
            .find_map(|p| {
                let text = std::fs::read_to_string(&p).expect("dot");
                let other = turned(&text)?;
                Some((p.file_name().expect("file").to_owned(), text, other))
            })
            .expect("a list of two entries");
        let listing = std::fs::read_to_string(a.join("graphs.json")).expect("listing");
        let id = file.to_string_lossy().trim_end_matches(".dot").to_owned();
        let changed = |change: &dyn Fn(&mut Value)| {
            let mut v: Value = serde_json::from_str(&listing).expect("json");
            let g = v["graphs"].as_array_mut().expect("graphs").iter_mut().find(|g| g["id"] == json!(id)).expect("graph");
            change(g);
            serde_json::to_string(&v).expect("json")
        };
        let mut fewer: Value = serde_json::from_str(&listing).expect("json");
        fewer["graphs"].as_array_mut().expect("graphs").pop();
        // name, the text of the file (`None`: no file), graphs.json, passes without and with the option
        let cases = [
            ("unchanged", Some(text.clone()), listing.clone(), [true, true]),
            ("turned", Some(other.clone()), listing.clone(), [false, true]),
            ("byte", Some(other.replace("digraph", "Digraph")), listing.clone(), [false, false]),
            ("file", None, listing.clone(), [false, false]),
            ("factor", Some(other.clone()), changed(&|g| g["symmetry_factor"] = json!(97)), [false, false]),
            ("sign", Some(other.clone()), changed(&|g| g["sign"] = json!(0)), [false, false]),
            ("id", Some(other.clone()), changed(&|g| g["id"] = json!("Q_Qbar-x")), [false, false]),
            ("graph", Some(other), fewer.to_string(), [false, false]),
        ];
        for (name, dot, list, passes) in cases {
            let b = root.join(name);
            std::fs::create_dir_all(&b).expect("dir");
            for p in dot_files(&a).expect("dots") {
                let to = b.join(p.file_name().expect("file"));
                match &dot {
                    _ if p.file_name() != Some(file.as_os_str()) => drop(std::fs::copy(&p, to).expect("copy")),
                    Some(t) => std::fs::write(to, t).expect("dot"),
                    None => {}
                }
            }
            std::fs::write(b.join("graphs.json"), list).expect("listing");
            let mut given = ["--a", &a.display().to_string(), "--b", &b.display().to_string()].map(str::to_owned).to_vec();
            assert_eq!(same_graphs(&given).is_ok(), passes[0], "{name}, by bytes");
            given.push("--any-interface-order".into());
            assert_eq!(same_graphs(&given).is_ok(), passes[1], "{name}, any order");
        }
        std::fs::remove_dir_all(&root).expect("clean");
    }

    /// The names and bytes of the DOT files of a directory.
    fn dot_bytes(dir: &Path) -> Vec<(PathBuf, Vec<u8>)> {
        dot_files(dir)
            .expect("dots")
            .into_iter()
            .map(|p| {
                let bytes = std::fs::read(&p).expect("dot");
                (PathBuf::from(p.file_name().expect("file")), bytes)
            })
            .collect()
    }

    /// `generate --threads 4` writes what `--threads 1` writes, byte for byte: the same DOT files with the same
    /// bytes, and the same `graphs.json` but for its `seconds` line. A write that fails in a worker (`<id>.dot` is a
    /// directory) stops the run with the write error and removes every DOT the run wrote, on one thread and on four,
    /// leaving what the directory held before.
    #[test]
    fn four_threads_write_the_bytes_of_one_and_a_failed_write_rolls_back() {
        let nanos = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or_default();
        let root = std::env::temp_dir().join(format!(
            "feynkit-group-graphs-threads-{}-{nanos}",
            std::process::id()
        ));
        std::fs::create_dir_all(&root).expect("dir");
        let model = root.join("model.json");
        std::fs::write(&model, model_text()).expect("model");
        let m = model.display().to_string();
        let args = |flag: &str, value: &str, out: &Path, threads: &str| -> Vec<String> {
            vec![
                "--model".to_owned(),
                m.clone(),
                "--order".to_owned(),
                "2".to_owned(),
                format!("--{flag}"),
                value.to_owned(),
                "--out".to_owned(),
                out.display().to_string(),
                "--threads".to_owned(),
                threads.to_owned(),
            ]
        };
        for (flag, value) in [
            ("fields", "G G"),
            ("fields", "Q Qbar"),
            ("particles", "ghG Q Q~"),
            ("fields", "ghG"),
        ] {
            let name = value.replace(' ', "_");
            let one = root.join(format!("{name}.1"));
            let four = root.join(format!("{name}.4"));
            generate(&args(flag, value, &one, "1")).expect("one thread");
            generate(&args(flag, value, &four, "4")).expect("four threads");
            let dots = dot_bytes(&one);
            assert!(!dots.is_empty(), "{value}: no graph");
            assert_eq!(dots, dot_bytes(&four), "{value}: the DOT files");
            assert_eq!(
                listing_bytes(&one),
                listing_bytes(&four),
                "{value}: graphs.json"
            );
            same_graphs(&[
                "--a".into(),
                one.display().to_string(),
                "--b".into(),
                four.display().to_string(),
            ])
            .expect("same graphs");
        }
        // the ids of `Q Qbar` in the listing's order: block the first and the last
        let listing: Value = serde_json::from_str(
            &std::fs::read_to_string(root.join("Q_Qbar.1").join("graphs.json")).expect("listing"),
        )
        .expect("json");
        let ids: Vec<String> = listing["graphs"]
            .as_array()
            .expect("graphs")
            .iter()
            .map(|g| g["id"].as_str().expect("id").to_owned())
            .collect();
        assert!(ids.len() >= 2, "{ids:?}");
        for threads in ["1", "4"] {
            for blocked in [&ids[0], &ids[ids.len() - 1]] {
                let out = root.join(format!("blocked.{threads}.{blocked}"));
                std::fs::create_dir_all(out.join(format!("{blocked}.dot"))).expect("blocker");
                std::fs::write(out.join("before.txt"), "kept").expect("before");
                let e = generate(&args("fields", "Q Qbar", &out, threads))
                    .expect_err("a write into a directory");
                assert!(!e.is_empty() && !e.starts_with("REFUSED"), "{e}");
                let mut left: Vec<String> = std::fs::read_dir(&out)
                    .expect("dir")
                    .map(|x| x.expect("entry").file_name().to_string_lossy().into_owned())
                    .collect();
                left.sort();
                let mut want = vec![format!("{blocked}.dot"), "before.txt".to_owned()];
                want.sort();
                assert_eq!(left, want, "{threads} threads, {blocked} blocked");
                assert!(out.join(format!("{blocked}.dot")).is_dir());
                assert_eq!(
                    std::fs::read_to_string(out.join("before.txt")).expect("kept"),
                    "kept"
                );
            }
        }
        let _ = std::fs::remove_dir_all(&root);
    }

    const SELECTION: &str = "loops L=1..order separately; 1PI; self loops; no self-energy/tadpole/snail filter; total loop order = order; breaking = ghost number; ct_singular = 0; bookkeeping-A rules vetoed; split Lorentz spaces; Wick sign in class leg order; projector 1; numerator prefactor 1";
}
