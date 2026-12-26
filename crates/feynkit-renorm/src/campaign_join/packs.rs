//! Campaign A as a campaign of packs: bound to its class verdict, as [`super::bind`] binds a run to the verdict of its
//! gate.
//!
//! The class verdict states the seal, the chunk table, the plan, the model, the engine and the contraction program; its
//! list leads to the plan and to the gate's verdict, which states the settings file and the frozen files of every run.
//! What a run's frozen identity says beside that is read from the headers of the class records, which every class must
//! say alike: the row form, the direct option, the commit of the contraction program, and the external space of the
//! classes of ghost number one. The classes are those of the plan and of the seal, with as many graphs as the seal has.
//! The graphs of a class are those of its record, and its rules those of its sealed graph files, which must hold the same
//! graphs; the record must be summed under this verdict's gate, seal, plan and programs.
//!
//! A run of packs computes without the rank table. The proof may say so ([`NOT_AN_INPUT`]) only if nothing that fixes a
//! run names one: the settings; the inputs, frozen identity, configuration and build of every run that the gate judged;
//! the commands and the environment in the kit of the cluster, whose attempts such a run read; what closure-join states
//! of each class and of its reading; and the header of each class record.

use std::collections::{BTreeMap, BTreeSet};
use std::io::BufReader;
use std::path::Path;

use gammaloop_renorm::packed::take::{Kit, Where};
use serde::Deserialize;
use serde_json::{Value, json};

use super::assemble::FrozenClass;
use super::bind::{Bound, JOIN_INPUT_NOT_BOUND};
use super::{Engine, NOT_AN_INPUT, Run};
use crate::campaign::{Campaign, records_sha256};
use crate::class_verdict::{CLASS_VERDICT_CHAIN, ClassVerdict, Document, FileRef, Gate, List, Refusal};
use crate::group_graphs::sha256_hex;
use crate::group_plan::plan3::Plan3;
use crate::group_plan::sealed::{Seal, graphs_of_class};
use crate::group_plan::vertex_cut::VertexCut;

/// The refusal of a run of campaign A that names a rank table.
pub const RANK_TABLE_NAMED: &str = "RankTableNamed";

/// The files of the campaign that the class verdict states by digest and the caller finds.
#[derive(Clone, Copy, Debug)]
pub struct Files<'a> {
    pub class_verdict: &'a [u8],
    pub model: &'a [u8],
    pub settings: &'a [u8],
    pub class_bases: &'a [u8],
    /// The folder of the sealed graph files, `<class>/L3.tar.zst`.
    pub sealed_graphs: &'a Path,
    /// The digest of the rank table of the closing. `None`: only the names are looked for.
    pub rank_table: Option<&'a str>,
}

/// A bound campaign of packs with its classes that have graphs.
#[derive(Clone, Debug)]
pub struct Packs {
    pub bound: Bound,
    pub classes: BTreeMap<String, FrozenClass>,
    /// By class: the list of its dropped texts, beside which its records are listed, and the digest over them that its
    /// class record states ([`records_sha256`]).
    records: BTreeMap<String, (Option<FileRef>, String)>,
}

impl Packs {
    /// The digests of the records of the graphs `of` of a class ([`super::assemble::RecordsOf`]).
    ///
    /// # Errors
    ///
    /// [`JOIN_INPUT_NOT_BOUND`]: the class verdict names no list, or the list is not of the records of the class record.
    pub fn records(&self, class: &str, of: &BTreeSet<String>) -> Result<BTreeMap<String, String>, String> {
        let no = |t: String| format!("{JOIN_INPUT_NOT_BOUND}: campaign A: the records of {class}: {t} (refused)");
        let read = |file: &FileRef, what: &str| file.read(what, "the class verdict").map_err(|(name, why)| no(format!("{name}: {why}")));
        let Some((Some(dropped), want)) = self.records.get(class) else { return Err(no("no list is named".into())) };
        let doc: Value = serde_json::from_slice(&read(dropped, "the list of the dropped texts")?).map_err(|e| no(e.to_string()))?;
        let sha256 = doc["files"][RECORDS].as_str().ok_or_else(|| no(format!("no {RECORDS} is named")))?.to_owned();
        let table = read(&FileRef { path: dropped.path.with_file_name(RECORDS), sha256 }, RECORDS)?;
        let mut all = BTreeMap::new();
        for line in String::from_utf8(table).map_err(|e| no(e.to_string()))?.lines().skip(1) {
            let mut cells = line.split('\t');
            let (Some(graph), Some(sha256)) = (cells.next(), cells.next()) else { return Err(no(format!("{RECORDS}: {line:?}"))) };
            all.insert(graph.to_owned(), sha256.to_owned());
        }
        let have = records_sha256(&all);
        if have != *want {
            return Err(no(format!("{RECORDS} has the digest {have} over all records, the class record {want}")));
        }
        all.retain(|graph, _| of.contains(graph));
        Ok(all)
    }
}

/// The table of the records of a class beside the list of its dropped texts: graph and digest first.
const RECORDS: &str = "graphs.tsv";

/// The parts of a class record that are read here.
#[derive(Deserialize)]
struct Record {
    header: Value,
    graphs: Vec<Graph>,
}

#[derive(Deserialize)]
struct Header {
    class: String,
    contraction_tool_commit: String,
    row_form: Option<String>,
    direct_option: String,
    external_space: Option<String>,
    campaign: Campaign,
}

#[derive(Deserialize)]
struct Graph {
    id: String,
}

/// Binds the files of campaign A (module documentation).
///
/// # Errors
///
/// [`JOIN_INPUT_NOT_BOUND`] with the names of [`crate::class_verdict`] behind it; [`RANK_TABLE_NAMED`].
pub fn bind(f: &Files) -> Result<Packs, String> {
    let no = |t: String| format!("{JOIN_INPUT_NOT_BOUND}: campaign A: {t} (refused)");
    let of = |(name, why): Refusal| no(format!("{name}: {why}"));
    let verdict = ClassVerdict::admit(f.class_verdict).map_err(of)?;
    let list = List::read(&verdict).map_err(of)?;
    let gate = Gate::read(&verdict, &list).map_err(of)?;
    let (d, scope) = (verdict.document(), &verdict.document().scope);

    let plan_text = String::from_utf8(list.plan.read("the plan", "the class verdict").map_err(of)?).map_err(|e| no(format!("the plan: {e}")))?;
    let plan = Plan3::read_with_cut(&plan_text).map_err(|e| no(format!("the plan: {}", e.0)))?;
    let settings_sha256 = one("settings", gate.runs.iter().map(|r| r.inputs.get("settings").cloned())).map_err(&no)?;
    let class_bases = plan.header.class_bases_sha256.clone().ok_or_else(|| no("the plan states no class_bases_sha256".into()))?;
    let mut sha256 = BTreeMap::from([("verdict", sha256_hex(f.class_verdict)), ("plan", scope.plan_sha256.clone())]);
    for (name, bytes, want) in [("model", f.model, &scope.model_sha256), ("settings", f.settings, &settings_sha256), ("class_bases", f.class_bases, &class_bases)] {
        let have = sha256_hex(bytes);
        if have != *want {
            return Err(no(format!("the file given as {name} has sha256 {have}, the campaign states {want}")));
        }
        sha256.insert(name, have);
    }
    if (plan.header.order, plan.header.stage_scope, plan.header.vertex_cut) != (scope.order as usize, verdict.stage_scope(), VertexCut::LoopOrderZero) {
        return Err(no("the plan is of another order, stage scope or vertex cut than the class verdict".into()));
    }
    no_run_names_a_rank_table(f, &gate, &list, d)?;
    sha256.insert("rank_table", NOT_AN_INPUT.to_owned());
    sha256.insert("graphs", scope.chunk_table_sha256.clone());

    let text = |file: &FileRef, what: &str| {
        String::from_utf8(file.read(what, "the class verdict").map_err(of)?).map_err(|e| no(format!("{what}: {e}")))
    };
    let seal = Seal::read(&text(&list.seal, "the seal")?, &scope.seal_sha256).map_err(&no)?;
    if [&plan.header.model_sha256, &seal.model_sha256] != [&scope.model_sha256; 2] {
        return Err(no("the plan or the seal is of another model than the class verdict".into()));
    }
    // a class that the class verdict leaves out is no empty one
    let judged: BTreeMap<&String, usize> = d.classes.iter().map(|(id, c)| (id, c.graphs)).collect();
    let sealed: BTreeMap<&String, usize> = seal.classes.iter().map(|(id, c)| (id, c.graphs)).collect();
    // no tuple of particles, no count: no graph
    let planned: BTreeMap<&String, usize> = plan.classes.iter().filter(|c| plan.header.needs(c)).map(|c| (&c.id, c.total().unwrap_or(0))).collect();
    let every: BTreeSet<&String> = judged.keys().chain(sealed.keys()).chain(planned.keys()).copied().collect();
    let differ = |id: &&String| judged.get(id).is_none_or(|n| [sealed.get(id), planned.get(id)] != [Some(n); 2]);
    let differing: Vec<&String> = every.into_iter().filter(differ).collect();
    if !differing.is_empty() {
        return Err(no(format!("the class verdict, the plan and the seal have not the same classes with the same graphs: {:?}", &differing[..differing.len().min(10)])));
    }
    let table = seal.chunks(&text(&list.chunk_table, "the chunk table")?, &scope.chunk_table_sha256).map_err(&no)?;
    let records: Vec<(&String, &FileRef)> = d.classes.iter().filter_map(|(id, c)| Some((id, c.class_record.as_ref()?))).collect();
    let read = |(id, file): &(&String, &FileRef)| -> Result<(Header, FrozenClass), String> {
        let bytes = file.read(id, "the class verdict").map_err(of)?;
        let r: Record = serde_json::from_reader(BufReader::new(&bytes[..])).map_err(|e| no(format!("the class record of {id}: {e}")))?;
        no_rank_table(&format!("the class record of {id}"), &r.header.to_string(), f.rank_table)?;
        let header: Header = serde_json::from_value(r.header).map_err(|e| no(format!("the class record of {id}: {e}")))?;
        let (s, c) = (&header.campaign, &d.classes[*id]);
        let stated = [&s.gate_verdict_sha256, &s.seal_sha256, &s.plan_sha256, &s.engine_sha256, &s.contract_sha256].map(String::as_str);
        let want: [&str; 5] = [&gate.sha256, &scope.seal_sha256, &scope.plan_sha256, &scope.engine_sha256, verdict.contraction_tool_sha256()];
        if (stated, s.graphs, s.packs) != (want, c.graphs, c.packs) {
            return Err(no(format!("the class record of {id} was summed under {s:?}, the class verdict has the gate, seal, plan, engine and contraction {want:?}, {} graphs and {} packs", c.graphs, c.packs)));
        }
        let n = r.graphs.len();
        let graphs: BTreeSet<String> = r.graphs.into_iter().map(|g| g.id).collect();
        let (sealed, rules) = graphs_of_class(id, table.get(*id).map_or(&[][..], Vec::as_slice), f.sealed_graphs).map_err(&no)?;
        if header.class != **id || graphs.len() != n || graphs != sealed {
            let first: Vec<&String> = graphs.symmetric_difference(&sealed).take(3).collect();
            return Err(no(format!("the class record of {id} is of {} and has {n} graphs, the sealed files {}; on one side only: {first:?}", header.class, sealed.len())));
        }
        Ok((header, FrozenClass { graphs, rules }))
    };
    // the largest classes hold a million graphs: one after the other, their files side by side
    let mut headers = BTreeMap::new();
    let mut classes = BTreeMap::new();
    for r in &records {
        let (header, class) = read(r)?;
        headers.insert(r.0.clone(), header);
        classes.insert(r.0.clone(), class);
    }

    let same = |what: &str, value: fn(&Header) -> Option<String>| one(what, headers.values().map(value)).map_err(&no);
    let ghost_one = headers.iter().filter(|(id, _)| d.classes[*id].ghost_number == 1).map(|(_, h)| h.external_space.clone());
    let settings = [
        ("settings_sha256", json!(settings_sha256)),
        ("row_form", json!(same("row_form", |h| h.row_form.clone())?)),
        ("external_space", json!(one("external_space", ghost_one).map_err(&no)?)),
        ("direct_option", json!(same("direct_option", |h| Some(h.direct_option.clone()))?)),
        ("port_model", json!(plan.header.port_model)),
        ("order", json!(plan.header.order)),
        ("stage_scope", json!(plan.header.stage_scope.label())),
    ];
    let engine = Engine {
        engine_commit: scope.engine_commit.clone(),
        engine_sha256: scope.engine_sha256.clone(),
        contraction_tool_commit: same("contraction_tool_commit", |h| Some(h.contraction_tool_commit.clone()))?,
        contraction_tool_sha256: verdict.contraction_tool_sha256().to_owned(),
    };
    let dropped = |id: &str| list.classes.get(id).and_then(|c| c.dropped.clone());
    let records = headers.into_iter().map(|(id, h)| (id.clone(), (dropped(&id), h.campaign.records_sha256))).collect();
    let settings = settings.into_iter().map(|(k, v)| (k.to_owned(), v)).collect();
    let class_records = d.classes.iter().filter_map(|(id, c)| Some((id.clone(), c.class_record.as_ref()?.sha256.clone()))).collect();
    Ok(Packs { bound: Bound { run: Run { engine, settings }, plan, sha256, class_records }, classes, records })
}

/// The one value that every one of them states.
fn one(what: &str, stated: impl Iterator<Item = Option<String>>) -> Result<String, String> {
    let all: BTreeSet<Option<String>> = stated.collect();
    match all.iter().collect::<Vec<_>>()[..] {
        [Some(value)] => Ok(value.clone()),
        _ => Err(format!("{what} is not stated alike by all: {all:?}")),
    }
}

/// Refuses `text`, by which `what` is fixed, if it names a rank table: as such, as an option, or the closing's by digest.
fn no_rank_table(what: &str, text: &str, closing: Option<&str>) -> Result<(), String> {
    let small = text.to_ascii_lowercase();
    let plain: String = small.chars().filter(char::is_ascii_alphanumeric).collect();
    if plain.contains("ranktable") || small.contains("--rank") || closing.is_some_and(|digest| text.contains(digest)) {
        return Err(format!("{RANK_TABLE_NAMED}: campaign A computes without the rank table, but one is named in {what} (refused)"));
    }
    Ok(())
}

/// Refuses a campaign of which a run names a rank table (module documentation), and one that does not show how it ran.
fn no_run_names_a_rank_table(f: &Files, gate: &Gate, list: &List, d: &Document) -> Result<(), String> {
    let broken = |why: String| format!("{JOIN_INPUT_NOT_BOUND}: campaign A: {CLASS_VERDICT_CHAIN}: {why} (refused)");
    let read = |file: &FileRef, what: &str, by: &str| -> Result<String, String> {
        let bytes = file.read(what, by).map_err(|(name, why)| format!("{JOIN_INPUT_NOT_BOUND}: campaign A: {name}: {why} (refused)"))?;
        String::from_utf8(bytes).map_err(|e| broken(format!("{what}: {e}")))
    };
    let free = |what: &str, text: &str| no_rank_table(what, text, f.rank_table);
    free("the settings", &String::from_utf8_lossy(f.settings))?;
    let mut kits = BTreeSet::new();
    for run in &gate.runs {
        let at = run.run.display();
        free(&format!("the inputs of {at}"), &json!(run.inputs).to_string())?;
        let of_the_run = |name: &str| -> Result<String, String> {
            let sha256 = run.files.get(name).ok_or_else(|| broken(format!("the gate states no {name} of {at}")))?.clone();
            let text = read(&FileRef { path: run.run.join(name), sha256 }, name, "the gate's verdict")?;
            free(&format!("{name} of {at}"), &text).map(|()| text)
        };
        for name in ["frozen.json", "build.json"] {
            of_the_run(name)?;
        }
        let config: toml::Table = of_the_run("config.toml")?.parse().map_err(|e| broken(format!("config.toml of {at}: {e}")))?;
        let attempts = config.get("inputs").and_then(|i| i.get("attempts")).and_then(toml::Value::as_str);
        let (path, sha256) = match (attempts, run.inputs.get("attempts")) {
            // it computed its graphs itself, by what was read above
            (None, None) => continue,
            (Some(path), Some(sha256)) => (path.into(), sha256.clone()),
            _ => return Err(broken(format!("the attempts of {at} are not both in its configuration and its inputs"))),
        };
        let from: Where = serde_json::from_str(&read(&FileRef { path, sha256 }, "the attempts", "the gate's verdict")?)
            .map_err(|e| broken(format!("the attempts of {at}: {e}")))?;
        let kit = Kit::open(&from.kit, &from.sealed_sha256).map_err(|e| broken(format!("the kit of {at}: {e:#}")))?;
        let env = kit.env.iter().map(|(name, value)| format!("{name}={value}"));
        // the kit is all that a process on the cluster had: none of its words is about ranks
        if let Some(word) = kit.options.iter().chain(kit.files.keys()).cloned().chain(env).find(|w| w.to_ascii_lowercase().contains("rank")) {
            return Err(format!("{RANK_TABLE_NAMED}: campaign A computes without the rank table, but the kit of {at} has {word:?} (refused)"));
        }
        kits.insert(from.sealed_sha256);
    }
    for (class, _) in d.classes.iter().filter(|(_, c)| c.graphs > 0) {
        let json_of = |file: &FileRef, what: &str, by: &str| -> Result<Value, String> {
            serde_json::from_str(&read(file, what, by)?).map_err(|e| broken(format!("{what} of {class}: {e}")))
        };
        let named = |v: &Value, what: &str| -> Result<FileRef, String> {
            serde_json::from_value(json!({"path": v["path"], "sha256": v["sha256"]})).map_err(|e| broken(format!("{what} of {class}: {e}")))
        };
        let pointer = list.classes.get(class).and_then(|c| c.closure.as_ref()).ok_or_else(|| broken(format!("no closure-join of {class} is listed")))?;
        let result = named(&json_of(pointer, "closure-join's pointer", "the class verdict's list")?, "closure-join's pointer")?;
        let result = json_of(&result, "closure-join's result", "its pointer")?;
        let common = &result["common"];
        if !common.is_object() || !common["kit_sha256"].as_str().is_some_and(|kit| kits.contains(kit)) {
            return Err(broken(format!("closure-join of {class} does not say how its records were made, or by the kit {}, none of the gate's runs", common["kit_sha256"])));
        }
        free(&format!("closure-join of {class}"), &common.to_string())?;
        let reading = named(&result["entry"]["reading"], "closure-join's reading")?;
        free(&format!("the reading of {class}"), &read(&reading, "closure-join's reading", "closure-join's result")?)?;
    }
    Ok(())
}
