//! `feynkit-second-contraction`: the second, independent contraction of rung C (`feynkit_renorm::second_contraction`).
//!
//! ```text
//! feynkit-second-contraction tables    --mj MJ --out FILE.json [--plant lambda|sigma|flipf] [--reading transposed] [--f-reading literal]
//! feynkit-second-contraction vertices  --mj MJ --model MM --out DIR [--rules R1,R2,..] [--reading transposed]
//! feynkit-second-contraction pairing   --mj MJ --model MM --out FILE.json
//! feynkit-second-contraction contract  --mj MJ --model MM --dots DIR_OR_FILE --out FILE.jsonl
//! feynkit-second-contraction compare   --mj MJ --model MM --production DIR --class CLASS --dots DIR_OR_FILE
//!                                      --out VERDICT.json [--no-vertex-invariance]
//! feynkit-second-contraction join      (--mj MJ | --mj MJ --model MM) --class F1,F2,.. --dots DIR_OR_FILE --out FILE.json
//! feynkit-second-contraction rungc     --mj MJ --model MM --production DIR --dots-root DIR --out VERDICT_DIR [--jobs J]
//!                                      [--classes C1,C2] [--no-vertex-invariance] [--locate-rule RULE] [--reference REAL_DIR]
//! feynkit-second-contraction rungn     --mj MJ --model MM --production DIR --dots-root DIR --out VERDICT_DIR [--jobs J]
//!                                      [--classes C1,C2] [--reference REAL_DIR]
//!                                      [--tie REAL_DIR --tie-map MAP.json --dim-values s=n,..]
//! feynkit-second-contraction netcompare --model MM --production DIR --class CLASS --modified NETWORKS.jsonl --out FILE.json
//! feynkit-second-contraction graphset  --a DOTS_ROOT --b DOTS_ROOT --out FILE.json
//! feynkit-second-contraction cost --mj MJ --model MM --dots-root DIR --out FILE.tsv [--sample N] [--jobs J]
//!                                      [--counts generation_counts.tsv] [--plan plan_collapsed.json] [--classes C1,C2]
//! ```
//!
//! `--reading` and `--f-reading` (how MJ's colour strings are read) act in `tables`, `vertices`, `pairing`, `contract`,
//! `compare`, `rungc`, `rungn` and `cost`.
//!
//! `tables`: (exact algebra of both groups, every MJ colour structure invariant). `vertices`: (the vertex tensors of
//! the multiplet rules from MJ, `vertex_tensors.jsonl`, and `vertices.json` with its sha256, the coverage of MJ and the
//! invariance of every row).
//! `pairing`: per multiplet rule its key and the MJ rules on it. `contract`: (per graph and decoration, counters).
//! `compare`: (one class; `DIR` holds production's `class_bases.jsonl` and `<class>/networks.jsonl`,
//! `<class>/coordinates.jsonl`, the frozen formats of `networks::formats`). `join`: the leg join of graph files to a
//! class (component model alone: class fields are `multiplet.name`s). `rungc`: `compare` for every class of `DIR`; it takes
//! over every verdict file that it finds in `--out` without looking at its inputs, so give it an empty folder. `rungn`:
//! production's networks against networks built here, as networks of opaque tensors
//! (`feynkit_renorm::second_contraction::network`); `--tie` also compares every network of a run with symbolic dimensions,
//! at the numbers of `--dim-values`, with the network of the same graph in a run with numbers (`--tie-map` names the graph
//! per class). `netcompare`: the lines of a modified file of networks against production's, as networks and by
//! values. `graphset`: whether two roots of graph files hold the same graphs per class. `cost`: per class the counts and
//! the measured cost of the brute force. `--no-vertex-invariance` is a TEST-ONLY flag: the
//! vertex invariance refusal switched off so that the comparison must locate a planted sign. Exit code 0 only when
//! everything passed; 1 on a failure or refusal (written to the output); 2 on a usage error.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use feynkit_renorm::second_contraction::{
    self as sc,
    atoms::AtomPool,
    colour::{FReading, MjReading, TReading},
    compare::{compare_class, read_class_line, read_lines},
    contract::{bind, bind_class, contract, decorations},
    dot::DotGraph,
    join::leg_join,
    tables::{TablePlant, Tables, check_algebra},
    vertex::{MjIndex, ModelData, VertexOptions, VertexTensors, vertex_tensors},
};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

type Res<T> = Result<T, String>;

struct Args {
    cmd: String,
    kv: BTreeMap<String, String>,
    flags: Vec<String>,
}

fn args() -> Res<Args> {
    let mut it = std::env::args().skip(1);
    let cmd = it.next().ok_or("no subcommand")?;
    let mut kv = BTreeMap::new();
    let mut flags = Vec::new();
    let rest: Vec<String> = it.collect();
    let mut i = 0;
    while i < rest.len() {
        let a = &rest[i];
        let Some(k) = a.strip_prefix("--") else {
            return Err(format!("unexpected argument {a}"));
        };
        if matches!(k, "no-vertex-invariance") {
            flags.push(k.to_owned());
            i += 1;
            continue;
        }
        let v = rest.get(i + 1).ok_or(format!("--{k} needs a value"))?;
        kv.insert(k.to_owned(), v.clone());
        i += 2;
    }
    Ok(Args { cmd, kv, flags })
}

impl Args {
    fn get(&self, k: &str) -> Res<&str> {
        self.kv
            .get(k)
            .map(String::as_str)
            .ok_or(format!("--{k} is required"))
    }
    fn reading(&self) -> Res<MjReading> {
        let t = match self.kv.get("reading").map(String::as_str) {
            None | Some("row-on-barred") => TReading::RowOnBarred,
            Some("transposed") => TReading::Transposed,
            Some(o) => return Err(format!("--reading {o}")),
        };
        let f = match self.kv.get("f-reading").map(String::as_str) {
            None | Some("engine") => FReading::EngineEquivalent,
            Some("literal") => FReading::Literal,
            Some(o) => return Err(format!("--f-reading {o}")),
        };
        Ok(MjReading { t, f })
    }
    fn plant(&self) -> Res<TablePlant> {
        match self.kv.get("plant").map(String::as_str) {
            None => Ok(TablePlant::None),
            Some("lambda") => Ok(TablePlant::LambdaForHalfLambda),
            Some("sigma") => Ok(TablePlant::SigmaForHalfSigma),
            Some("flipf") => Ok(TablePlant::FlipF),
            Some(o) => Err(format!("--plant {o}")),
        }
    }
}

fn read(path: &str) -> Res<String> {
    std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))
}

fn write(path: &Path, text: &str) -> Res<()> {
    if let Some(d) = path.parent() {
        std::fs::create_dir_all(d).map_err(|e| format!("{}: {e}", d.display()))?;
    }
    std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
}

fn dots_of(path: &str) -> Res<Vec<DotGraph>> {
    let p = PathBuf::from(path);
    let mut files: Vec<PathBuf> = if p.is_dir() {
        std::fs::read_dir(&p)
            .map_err(|e| format!("{path}: {e}"))?
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|f| f.extension().is_some_and(|x| x == "dot"))
            .collect()
    } else {
        vec![p]
    };
    files.sort();
    files
        .iter()
        .map(|f| {
            let t = std::fs::read_to_string(f).map_err(|e| format!("{}: {e}", f.display()))?;
            DotGraph::parse(&t, &f.display().to_string()).map_err(|e| e.to_string())
        })
        .collect()
}

/// The vertex tensors of `rules` (refusals collected by rule).
fn tensors_for(
    mm: &ModelData,
    mj: &ModelData,
    rules: &[String],
    tables: &Tables,
    opts: VertexOptions,
    check_inv: bool,
) -> Res<(BTreeMap<String, VertexTensors>, Vec<String>, usize)> {
    let index = MjIndex::new(mj).map_err(|e| e.to_string())?;
    let mut pool = AtomPool::default();
    let mut out = BTreeMap::new();
    let mut refusals = Vec::new();
    let mut relations = 0;
    for r in rules {
        match vertex_tensors(mm, r, mj, &index, tables, &mut pool, opts) {
            Ok(t) => {
                if check_inv {
                    match t.check_invariance(tables).map_err(|e| e.to_string())? {
                        Ok(n) => relations += n,
                        Err(why) => refusals.push(why),
                    }
                }
                out.insert(r.clone(), t);
            }
            Err(e) => refusals.push(format!("multiplet rule {r}: {e}")),
        }
    }
    Ok((out, refusals, relations))
}

fn rules_of_dots(dots: &[DotGraph]) -> Vec<String> {
    let mut v: Vec<String> = dots
        .iter()
        .flat_map(|d| d.vertices.iter().map(|x| x.rule.clone()))
        .collect();
    v.sort();
    v.dedup();
    v
}

fn run() -> Res<bool> {
    let a = args()?;
    let t0 = std::time::Instant::now();
    match a.cmd.as_str() {
        "tables" => {
            let plant = a.plant()?;
            let tables = Tables::new(plant).map_err(|e| e.to_string())?;
            let mut ok = true;
            let mut groups = Vec::new();
            for gt in [&tables.su2, &tables.su3] {
                let r = check_algebra(gt).map_err(|e| e.to_string())?;
                ok &= r.failure.is_none();
                groups.push(json!({
                    "group": gt.group.as_str(), "commutator_entries": r.commutator_entries,
                    "trace_entries": r.trace_entries, "C_F": r.casimir_f.map(|x| x.text()),
                    "C_A": r.casimir_a.map(|x| x.text()),
                    "dd_coefficient_and_total": r.dd.map(|(x, y)| [x.text(), y.text()]),
                    "failure": r.failure,
                }));
            }
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let (structures, relations, failures) =
                sc::check_mj_colour(&mj, &tables, a.reading()?).map_err(|e| e.to_string())?;
            ok &= failures.is_empty();
            let out = json!({
                "format": "gamma5.mu_second.tables/1", "plant": format!("{plant:?}"), "reading": format!("{:?}", a.reading()?),
                "mj_sha256": mj.sha256, "groups": groups,
                "mj_colour": {"structures": structures, "relations": relations, "failures_total": failures.len(),
                              "failures": failures},
                "verdict": if ok { "pass" } else { "fail" }, "cpu_seconds": t0.elapsed().as_secs_f64(),
            });
            write(
                Path::new(a.get("out")?),
                &serde_json::to_string_pretty(&out).expect("json"),
            )?;
            Ok(ok)
        }
        "vertices" | "pairing" => {
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let rules: Vec<String> = match a.kv.get("rules") {
                Some(r) => r.split(',').map(str::to_owned).collect(),
                None => mm.rules.keys().cloned().collect(),
            };
            if a.cmd == "pairing" {
                let index = MjIndex::new(&mj).map_err(|e| e.to_string())?;
                let mut pool = AtomPool::default();
                let (mut doc, ok) =
                    sc::pairing::pairing(&mm, &mj, &index, &tables, &mut pool, a.reading()?)
                        .map_err(|e| e.to_string())?;
                doc["cpu_seconds"] = json!(t0.elapsed().as_secs_f64());
                write(
                    Path::new(a.get("out")?),
                    &serde_json::to_string_pretty(&doc).expect("json"),
                )?;
                return Ok(ok);
            }
            let opts = VertexOptions {
                reading: a.reading()?,
            };
            let (tensors, refusals, relations) =
                tensors_for(&mm, &mj, &rules, &tables, opts, true)?;
            let dir = PathBuf::from(a.get("out")?);
            let mut jsonl = String::new();
            for t in tensors.values() {
                for line in t.to_json_lines() {
                    jsonl.push_str(&line.to_string());
                    jsonl.push('\n');
                }
            }
            write(&dir.join("vertex_tensors.jsonl"), &jsonl)?;
            let sha = format!("{:x}", Sha256::digest(jsonl.as_bytes()));
            let index = MjIndex::new(&mj).map_err(|e| e.to_string())?;
            let cov = sc::coverage(&index, &tensors);
            let ok = refusals.is_empty();
            let out = json!({
                "format": "gamma5.mu_second.vertices/1", "mj_sha256": mj.sha256, "model_sha256": mm.sha256,
                "reading": format!("{:?}", opts.reading), "rules_asked": rules.len(), "rules_done": tensors.len(),
                "invariance_relations": relations, "refusals": refusals, "vertex_tensors_sha256": sha,
                "coverage": cov, "verdict": if ok { "pass" } else { "fail" }, "cpu_seconds": t0.elapsed().as_secs_f64(),
            });
            write(
                &dir.join("vertices.json"),
                &serde_json::to_string_pretty(&out).expect("json"),
            )?;
            Ok(ok)
        }
        "contract" => {
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let dots = dots_of(a.get("dots")?)?;
            let rules = rules_of_dots(&dots);
            let (tensors, refusals, _) = tensors_for(
                &mm,
                &mj,
                &rules,
                &tables,
                VertexOptions {
                    reading: a.reading()?,
                },
                true,
            )?;
            let mut out = String::new();
            let mut ok = refusals.is_empty();
            for r in &refusals {
                out.push_str(&json!({"refusal": r}).to_string());
                out.push('\n');
            }
            for d in &dots {
                let g0 = std::time::Instant::now();
                let bound = match bind(d, &mm, &tensors) {
                    Ok(b) => b,
                    Err(e) => {
                        ok = false;
                        out.push_str(
                            &json!({"graph": d.name, "refusal": e.to_string()}).to_string(),
                        );
                        out.push('\n');
                        continue;
                    }
                };
                for (dec, mono) in decorations(&bound, &tensors) {
                    match contract(&bound, &tensors, &dec) {
                        Ok(c) => {
                            let nz: Vec<Value> = c
                                .dense
                                .iter()
                                .enumerate()
                                .filter(|(_, x)| !x.is_zero())
                                .map(|(f, x)| json!([f, x.text()]))
                                .collect();
                            out.push_str(
                                &json!({"graph": d.name, "labels": mono, "external": bound.externals.iter().map(|x| &x.1).collect::<Vec<_>>(),
                                        "assignments": c.assignments, "nonzero": nz, "cpu_seconds": g0.elapsed().as_secs_f64()})
                                .to_string(),
                            );
                            out.push('\n');
                        }
                        Err(e) => {
                            ok = false;
                            out.push_str(
                                &json!({"graph": d.name, "labels": mono, "refusal": e.to_string()})
                                    .to_string(),
                            );
                            out.push('\n');
                        }
                    }
                }
            }
            write(Path::new(a.get("out")?), &out)?;
            Ok(ok)
        }
        "compare" => {
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let dir = PathBuf::from(a.get("production")?);
            let class = a.get("class")?;
            let line = read_class_line(
                &read(&dir.join("class_bases.jsonl").display().to_string())?,
                class,
                &mm,
            )
            .map_err(|e| e.to_string())?;
            let opt = |p: PathBuf| std::fs::read_to_string(&p).unwrap_or_default();
            let networks = read_lines(
                &opt(dir.join(class).join("networks.jsonl")),
                "gamma5.multiplet.networks/1",
                class,
            )
            .map_err(|e| e.to_string())?;
            let coords = read_lines(
                &opt(dir.join(class).join("coordinates.jsonl")),
                "gamma5.multiplet.coordinates/1",
                class,
            )
            .map_err(|e| e.to_string())?;
            let dots = match a.kv.get("dots") {
                Some(d) if Path::new(d).exists() => dots_of(d)?,
                _ => Vec::new(),
            };
            let rules = rules_of_dots(&dots);
            let check_inv = !a.flags.iter().any(|f| f == "no-vertex-invariance");
            let (tensors, refusals, _) = tensors_for(
                &mm,
                &mj,
                &rules,
                &tables,
                VertexOptions {
                    reading: a.reading()?,
                },
                check_inv,
            )?;
            let mut v = compare_class(&line, &networks, &coords, &dots, &mm, &tensors, &tables)
                .map_err(|e| e.to_string())?;
            let mut all = refusals;
            all.append(&mut v.failures);
            v.failures = all;
            let mut j = v.to_json();
            j["vertex_invariance_checked"] = json!(check_inv);
            j["mj_sha256"] = json!(mj.sha256);
            j["model_sha256"] = json!(mm.sha256);
            j["basis_id"] = line.raw["basis"]["id"].clone();
            j["basis_sha256"] = line.raw["basis"]["sha256"].clone();
            write(
                Path::new(a.get("out")?),
                &serde_json::to_string_pretty(&j).expect("json"),
            )?;
            Ok(v.passed())
        }
        "join" => {
            // the leg join of graph files of the COMPONENT model (MJ) or of a multiplet model, against a class
            let component = !a.kv.contains_key("model");
            let m = if component {
                ModelData::read(&read(a.get("mj")?)?, true)
            } else {
                ModelData::read(&read(a.get("model")?)?, false)
            }
            .map_err(|e| e.to_string())?;
            let fields: Vec<String> = a.get("class")?.split(',').map(str::to_owned).collect();
            let mut out = Vec::new();
            let mut ok = true;
            for d in dots_of(a.get("dots")?)? {
                let r = leg_join(
                    &d,
                    &fields,
                    &|rule: &str, slot: usize| {
                        let r = m.rule(rule)?;
                        m.rule_particles(r).get(slot).cloned().ok_or_else(|| {
                            sc::SecondError::Model(format!("rule {rule} has no leg {slot}"))
                        })
                    },
                    &|p: &str| m.particle(p).map(|x| x.antiname.clone()),
                    &|p: &str| {
                        m.particle(p).map(|x| {
                            if component {
                                x.field.clone()
                            } else {
                                x.name.clone()
                            }
                        })
                    },
                );
                match r {
                    Ok(j) => out.push(json!({"graph": d.name, "legs": j.iter().map(|x| json!({
                        "leg": x.leg, "field": x.field, "particle": x.particle, "state": x.state,
                        "external_index": x.external_index, "edge": x.edge, "edge_particle": x.edge_particle,
                        "vertex": x.vertex, "vertex_slot": x.vertex_slot})).collect::<Vec<_>>()})),
                    Err(e) => {
                        ok = false;
                        out.push(json!({"graph": d.name, "refusal": e.to_string()}));
                    }
                }
            }
            write(
                Path::new(a.get("out")?),
                &serde_json::to_string_pretty(&Value::Array(out)).expect("json"),
            )?;
            Ok(ok)
        }
        "rungc" => {
            // every class of production's directory against the brute force; one verdict file per class,
            // resumable (a class whose verdict file exists is not recomputed)
            use rayon::prelude::*;
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let dir = PathBuf::from(a.get("production")?);
            let dots_root = PathBuf::from(a.get("dots-root")?);
            let out = PathBuf::from(a.get("out")?);
            std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
            let jobs: usize =
                a.kv.get("jobs")
                    .map_or(Ok(1), |s| s.parse())
                    .map_err(|_| "--jobs")?;
            let only: Option<Vec<String>> =
                a.kv.get("classes")
                    .map(|c| c.split(',').map(str::to_owned).collect());
            let locate: Option<String> = a.kv.get("locate-rule").cloned();
            let reference: Option<PathBuf> = a.kv.get("reference").map(PathBuf::from);
            let check_inv = !a.flags.iter().any(|f| f == "no-vertex-invariance");
            let rules: Vec<String> = mm.rules.keys().cloned().collect();
            let (tensors, vrefusals, _) = tensors_for(
                &mm,
                &mj,
                &rules,
                &tables,
                VertexOptions {
                    reading: a.reading()?,
                },
                check_inv,
            )?;
            let bases = read(&dir.join("class_bases.jsonl").display().to_string())?;
            let mut classes: Vec<String> = Vec::new();
            for l in bases.lines().filter(|l| !l.trim().is_empty()) {
                let v: Value =
                    serde_json::from_str(l).map_err(|e| format!("class_bases.jsonl: {e}"))?;
                classes.push(v["class"].as_str().unwrap_or_default().to_owned());
            }
            // graph directories without a class line
            let mut orphans: Vec<String> = Vec::new();
            for e in std::fs::read_dir(&dots_root)
                .map_err(|e| format!("{}: {e}", dots_root.display()))?
                .flatten()
            {
                let p = e.path();
                let name = p
                    .file_name()
                    .map(|f| f.to_string_lossy().to_string())
                    .unwrap_or_default();
                let has_dots = p.is_dir()
                    && std::fs::read_dir(&p)
                        .into_iter()
                        .flatten()
                        .flatten()
                        .any(|f| f.path().extension().is_some_and(|x| x == "dot"));
                // with --classes, only the listed classes are in scope (a partial directory, e.g. a plant)
                let in_scope = only.as_ref().is_none_or(|o| o.contains(&name));
                if has_dots && in_scope && !classes.contains(&name) {
                    orphans.push(name);
                }
            }
            classes.retain(|c| only.as_ref().is_none_or(|o| o.contains(c)));
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(jobs)
                .build()
                .map_err(|e| e.to_string())?;
            let verdicts: Vec<Value> = pool.install(|| {
                classes
                    .par_iter()
                    .map(|class| {
                        let vf = out.join(format!("{class}.json"));
                        if let Ok(t) = std::fs::read_to_string(&vf)
                            && let Ok(v) = serde_json::from_str::<Value>(&t)
                        {
                            return v;
                        }
                        let run = || -> Result<Value, String> {
                            let line = read_class_line(&bases, class, &mm).map_err(|e| e.to_string())?;
                            let opt = |p: PathBuf| std::fs::read_to_string(&p).unwrap_or_default();
                            let networks =
                                read_lines(&opt(dir.join(class).join("networks.jsonl")), "gamma5.multiplet.networks/1", class)
                                    .map_err(|e| e.to_string())?;
                            let coords = read_lines(
                                &opt(dir.join(class).join("coordinates.jsonl")),
                                "gamma5.multiplet.coordinates/1",
                                class,
                            )
                            .map_err(|e| e.to_string())?;
                            let cdir = dots_root.join(class);
                            let dots = if cdir.is_dir() { dots_of(&cdir.display().to_string())? } else { Vec::new() };
                            let mut v = compare_class(&line, &networks, &coords, &dots, &mm, &tensors, &tables)
                                .map_err(|e| e.to_string())?;
                            let mut all: Vec<String> = vrefusals.clone();
                            all.append(&mut v.failures);
                            v.failures = all;
                            let with_rule: Vec<&str> = locate.as_ref().map_or_else(Vec::new, |r| {
                                dots.iter().filter(|d| d.vertices.iter().any(|x| &x.rule == r)).map(|d| d.name.as_str()).collect()
                            });
                            let mut j = v.to_json();
                            j["basis_id"] = line.raw["basis"]["id"].clone();
                            if let Some(rdir) = &reference {
                                // the lines of this directory that differ from the reference (real) outputs, against
                                // the decorations the comparison finds different
                                let lines = |p: PathBuf| -> BTreeMap<String, (String, Value)> {
                                    std::fs::read_to_string(&p)
                                        .unwrap_or_default()
                                        .lines()
                                        .filter(|l| !l.trim().is_empty())
                                        .filter_map(|l| {
                                            let v: Value = serde_json::from_str(l).ok()?;
                                            let key = format!(
                                                "{}|{:?}",
                                                v["graph"].as_str().unwrap_or_default(),
                                                feynkit_renorm::second_contraction::compare::labels_of(&v["labels"])
                                            );
                                            Some((key, (l.to_owned(), v)))
                                        })
                                        .collect()
                                };
                                let mine_c = lines(dir.join(class).join("coordinates.jsonl"));
                                let ref_c = lines(rdir.join(class).join("coordinates.jsonl"));
                                let mine_n = lines(dir.join(class).join("networks.jsonl"));
                                let ref_n = lines(rdir.join(class).join("networks.jsonl"));
                                let keys: std::collections::BTreeSet<&String> = mine_c.keys().chain(ref_c.keys()).collect();
                                let mut bytes = std::collections::BTreeSet::new();
                                let mut values = std::collections::BTreeSet::new();
                                for k in keys {
                                    match (mine_c.get(k), ref_c.get(k)) {
                                        (Some(a), Some(b)) => {
                                            if a.0 != b.0 {
                                                bytes.insert(k.clone());
                                            }
                                            if a.1["coordinates"] != b.1["coordinates"] {
                                                values.insert(k.clone());
                                            }
                                        }
                                        _ => {
                                            bytes.insert(k.clone());
                                            values.insert(k.clone());
                                        }
                                    }
                                }
                                let nbytes = mine_n
                                    .keys()
                                    .chain(ref_n.keys())
                                    .collect::<std::collections::BTreeSet<_>>()
                                    .into_iter()
                                    .filter(|k| mine_n.get(*k).map(|x| &x.0) != ref_n.get(*k).map(|x| &x.0))
                                    .count();
                                let found: std::collections::BTreeSet<String> = v.failing_pairs.clone();
                                let missed: Vec<&String> = values.difference(&found).collect();
                                let extra: Vec<&String> = found.difference(&values).collect();
                                let graphs_of = |s: &std::collections::BTreeSet<String>| -> std::collections::BTreeSet<String> {
                                    s.iter().map(|k| k.split('|').next().unwrap_or_default().to_owned()).collect()
                                };
                                j["reference"] = json!({
                                    "reference_dir": rdir.display().to_string(),
                                    "coordinates_lines_differing_bytes": bytes.len(),
                                    "coordinates_lines_differing_values": values.len(),
                                    "networks_lines_differing_bytes": nbytes,
                                    "pairs_found_different": found.len(),
                                    "graphs_found_different": graphs_of(&found).len(),
                                    "graphs_with_differing_values": graphs_of(&values).len(),
                                    "differing_value_lines_not_found": missed,
                                    "found_without_a_differing_value_line": extra,
                                    "found_equals_differing": missed.is_empty() && extra.is_empty(),
                                });
                            }
                            if locate.is_some() {
                                j["graphs_with_rule"] = json!(with_rule);
                            }
                            j["basis_sha256"] = line.raw["basis"]["sha256"].clone();
                            Ok(j)
                        };
                        let mut j = run().unwrap_or_else(|e| {
                            json!({"format": "gamma5.mu_second.rungC.verdict/1", "class": class, "verdict": "fail",
                                   "failures": [format!("refused: {e}")], "failures_total": 1})
                        });
                        j["vertex_invariance_checked"] = json!(check_inv);
                        j["mj_sha256"] = json!(mj.sha256);
                        j["model_sha256"] = json!(mm.sha256);
                        let _ = std::fs::write(&vf, serde_json::to_string_pretty(&j).expect("json"));
                        j
                    })
                    .collect()
            });
            let failed: Vec<&str> = verdicts
                .iter()
                .filter(|v| v["verdict"] != "pass")
                .filter_map(|v| v["class"].as_str())
                .collect();
            let sum = |k: &str| {
                verdicts
                    .iter()
                    .map(|v| v[k].as_f64().unwrap_or(0.0))
                    .sum::<f64>()
            };
            // the planted-rule locator: failing graphs against the graphs that contain the rule
            let strs = |v: &Value, k: &str| -> std::collections::BTreeSet<String> {
                v[k].as_array()
                    .into_iter()
                    .flatten()
                    .filter_map(|x| x.as_str().map(str::to_owned))
                    .collect()
            };
            let mut failing_all = std::collections::BTreeSet::new();
            let mut with_rule_all = std::collections::BTreeSet::new();
            for v in &verdicts {
                failing_all.extend(strs(v, "failing_graphs"));
                with_rule_all.extend(strs(v, "graphs_with_rule"));
            }
            let locate_json = locate.as_ref().map(|r| {
                let outside: Vec<&String> = failing_all.difference(&with_rule_all).collect();
                let not_failing: Vec<&String> = with_rule_all.difference(&failing_all).collect();
                json!({"rule": r, "graphs_with_rule": with_rule_all.len(), "failing_graphs": failing_all.len(),
                       "failing_graphs_without_the_rule": outside, "graphs_with_the_rule_not_failing": not_failing.len(),
                       "graphs_with_the_rule_not_failing_first": not_failing.iter().take(50).collect::<Vec<_>>()})
            });
            let summary = json!({
                "format": "gamma5.mu_second.rungC.summary/1", "production": dir.display().to_string(), "locate": locate_json, "failing_graphs_total": failing_all.len(),
                "classes_with_format_findings": verdicts.iter().filter(|v| v["format_findings"].as_array().is_some_and(|a| !a.is_empty())).map(|v| v["class"].clone()).collect::<Vec<_>>(),
                "reference": verdicts.iter().filter(|v| v.get("reference").is_some()).map(|v| json!({"class": v["class"], "coordinates_lines_differing_values": v["reference"]["coordinates_lines_differing_values"], "coordinates_lines_differing_bytes": v["reference"]["coordinates_lines_differing_bytes"], "networks_lines_differing_bytes": v["reference"]["networks_lines_differing_bytes"], "pairs_found_different": v["reference"]["pairs_found_different"], "graphs_found_different": v["reference"]["graphs_found_different"], "found_equals_differing": v["reference"]["found_equals_differing"]})).collect::<Vec<_>>(),
                "dots_root": dots_root.display().to_string(), "classes": verdicts.len(), "failed_classes": failed,
                "classes_with_graph_files_but_no_class_line": orphans, "pairs": sum("pairs"),
                "tuples_compared": sum("tuples_compared"), "assignments": sum("assignments"),
                "leg_joins_compared": sum("leg_joins_compared"), "cpu_seconds_in_classes": sum("cpu_seconds"),
                "wall_seconds": t0.elapsed().as_secs_f64(), "vertex_invariance_checked": check_inv, "jobs": jobs,
                "verdict": if failed.is_empty() && orphans.is_empty() { "pass" } else { "fail" },
            });
            write(
                &out.join("SUMMARY.json"),
                &serde_json::to_string_pretty(&summary).expect("json"),
            )?;
            Ok(failed.is_empty() && orphans.is_empty())
        }
        "rungn" => {
            // production's network text against this module's network, as networks of opaque
            // tensors
            use feynkit_renorm::second_contraction::network::{
                Block, bind_dims, canonical_anomalies, located_difference, my_network,
                production_network,
            };
            use rayon::prelude::*;
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let block = Block::read(&mm).map_err(|e| e.to_string())?;
            let dir = PathBuf::from(a.get("production")?);
            let dots_root = PathBuf::from(a.get("dots-root")?);
            let out = PathBuf::from(a.get("out")?);
            std::fs::create_dir_all(&out).map_err(|e| format!("{}: {e}", out.display()))?;
            let jobs: usize =
                a.kv.get("jobs")
                    .map_or(Ok(1), |s| s.parse())
                    .map_err(|_| "--jobs")?;
            let only: Option<Vec<String>> =
                a.kv.get("classes")
                    .map(|c| c.split(',').map(str::to_owned).collect());
            let reference: Option<PathBuf> = a.kv.get("reference").map(PathBuf::from);
            // the tie of a symbolic-dimension run to the numeric one: --tie REAL_DIR --tie-map MAP --dim-values s=n,..
            type TieMap = BTreeMap<String, BTreeMap<String, String>>;
            let tie: Option<(PathBuf, TieMap, BTreeMap<String, i128>)> = match a.kv.get("tie") {
                None => None,
                Some(t) => {
                    let map: TieMap = serde_json::from_str(&read(a.get("tie-map")?)?)
                        .map_err(|e| format!("--tie-map: {e}"))?;
                    let mut values = BTreeMap::new();
                    for kv in a.get("dim-values")?.split(',') {
                        let (k, v) = kv.split_once('=').ok_or("--dim-values s=n,..")?;
                        values.insert(k.to_owned(), v.parse::<i128>().map_err(|_| "--dim-values")?);
                    }
                    Some((PathBuf::from(t), map, values))
                }
            };
            let rules: Vec<String> = mm.rules.keys().cloned().collect();
            let (tensors, vrefusals, _) = tensors_for(
                &mm,
                &mj,
                &rules,
                &tables,
                VertexOptions {
                    reading: a.reading()?,
                },
                true,
            )?;
            if !vrefusals.is_empty() {
                return Err(format!("vertex tensors refused: {vrefusals:?}"));
            }
            let bases = read(&dir.join("class_bases.jsonl").display().to_string())?;
            let mut classes: Vec<String> = Vec::new();
            for l in bases.lines().filter(|l| !l.trim().is_empty()) {
                let v: Value =
                    serde_json::from_str(l).map_err(|e| format!("class_bases.jsonl: {e}"))?;
                classes.push(v["class"].as_str().unwrap_or_default().to_owned());
            }
            classes.retain(|c| only.as_ref().is_none_or(|o| o.contains(c)));
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(jobs)
                .build()
                .map_err(|e| e.to_string())?;
            let verdicts: Vec<Value> = pool.install(|| {
                classes
                    .par_iter()
                    .map(|class| {
                        let t0c = std::time::Instant::now();
                        let run = || -> Result<Value, String> {
                            let line = read_class_line(&bases, class, &mm).map_err(|e| e.to_string())?;
                            let opt = |p: PathBuf| std::fs::read_to_string(&p).unwrap_or_default();
                            let networks =
                                read_lines(&opt(dir.join(class).join("networks.jsonl")), "gamma5.multiplet.networks/1", class)
                                    .map_err(|e| e.to_string())?;
                            let cdir = dots_root.join(class);
                            let dots = if cdir.is_dir() { dots_of(&cdir.display().to_string())? } else { Vec::new() };
                            let (mut pairs, mut equal, mut terms_mine, mut terms_prod) = (0u64, 0u64, 0u64, 0u64);
                            let mut differences: Vec<(usize, Value)> = Vec::new();
                            let mut refusals: Vec<String> = Vec::new();
                            let (mut zero_terms, mut unmerged) = (Vec::<String>::new(), Vec::<String>::new());
                            let mut mine_keys = std::collections::BTreeSet::new();
                            type Key = (String, Vec<(i64, i64)>);
                            let mut my_nets: BTreeMap<Key, Vec<feynkit_renorm::second_contraction::network::Term>> =
                                BTreeMap::new();
                            // the tie: the real run's networks of this class, by the real graph id
                            let tie_real = match &tie {
                                Some((rdir, _, _)) => Some(
                                    read_lines(
                                        &opt(rdir.join(class).join("networks.jsonl")),
                                        "gamma5.multiplet.networks/1",
                                        class,
                                    )
                                    .map_err(|e| e.to_string())?,
                                ),
                                None => None,
                            };
                            let (mut tie_equal, mut tie_missing) = (0u64, 0u64);
                            let mut tie_diff: Vec<Value> = Vec::new();
                            for dot in &dots {
                                let (bound, _) = match bind_class(dot, &mm, &tensors, &line.fields) {
                                    Ok(b) => b,
                                    Err(e) => {
                                        refusals.push(e.to_string());
                                        continue;
                                    }
                                };
                                for (dec, mono) in decorations(&bound, &tensors) {
                                    let key = (dot.name.clone(), mono.clone());
                                    mine_keys.insert(key.clone());
                                    let mine = match my_network(&block, &mm, &bound, &dec) {
                                        Ok(m) => m,
                                        Err(e) => {
                                            refusals.push(format!("graph {} {mono:?}: {e}", dot.name));
                                            continue;
                                        }
                                    };
                                    let Some(net) = networks.get(&key) else { continue };
                                    pairs += 1;
                                    let theirs = match production_network(&block, net) {
                                        Ok(t) => t,
                                        Err(e) => {
                                            refusals.push(format!("graph {} {mono:?}: production's text: {e}", dot.name));
                                            continue;
                                        }
                                    };
                                    terms_mine += mine.len() as u64;
                                    terms_prod += theirs.len() as u64;
                                    let (z, u) = canonical_anomalies(&block, &theirs);
                                    zero_terms.extend(z.into_iter().map(|t| format!("{} {mono:?}: {t}", dot.name)));
                                    unmerged.extend(u.into_iter().map(|t| format!("{} {mono:?}: {t}", dot.name)));
                                    let d = located_difference(&block, &mine, &theirs).map_err(|e| e.to_string())?;
                                    if d.is_null() {
                                        equal += 1;
                                    } else {
                                        differences.push((
                                            bound.vertices.len(),
                                            json!({"graph": dot.name, "labels": mono, "vertices": bound.vertices.len(), "difference": d}),
                                        ));
                                    }
                                    if let (Some((_, map, values)), Some(real)) = (&tie, &tie_real) {
                                        let rid = map.get(class.as_str()).and_then(|m| m.get(&dot.name));
                                        match rid.and_then(|r| real.get(&(r.clone(), mono.clone()))) {
                                            None => tie_missing += 1,
                                            Some(rl) => {
                                                let rt = production_network(&block, rl).map_err(|e| e.to_string())?;
                                                let bt = bind_dims(&theirs, values).map_err(|e| e.to_string())?;
                                                let d = located_difference(&block, &bt, &rt).map_err(|e| e.to_string())?;
                                                if d.is_null() {
                                                    tie_equal += 1;
                                                } else if tie_diff.len() < 10 {
                                                    tie_diff.push(json!({"graph": dot.name, "real_graph": rid, "labels": mono, "difference": d}));
                                                } else {
                                                    tie_diff.push(Value::Null);
                                                }
                                            }
                                        }
                                    }
                                    if reference.is_some() {
                                        my_nets.insert(key, mine);
                                    }
                                }
                            }
                            let theirs_keys: std::collections::BTreeSet<_> = networks.keys().cloned().collect();
                            let missing: Vec<String> =
                                mine_keys.difference(&theirs_keys).map(|k| format!("{}|{:?}", k.0, k.1)).collect();
                            let extra: Vec<String> =
                                theirs_keys.difference(&mine_keys).map(|k| format!("{}|{:?}", k.0, k.1)).collect();
                            differences.sort_by_key(|x| x.0);
                            let mut j = json!({
                                "format": "gamma5.mu_second.rungN.verdict/1", "class": class, "status": line.status,
                                "graphs": dots.len(), "pairs": pairs, "equal": equal, "terms_mine": terms_mine,
                                "terms_production": terms_prod, "differences_total": differences.len(),
                                "differences_smallest_first": differences.iter().take(20).map(|x| x.1.clone()).collect::<Vec<_>>(),
                                "production_structural_zero_terms": zero_terms.len(),
                                "production_structural_zero_first": zero_terms.iter().take(5).collect::<Vec<_>>(),
                                "production_unmerged_pairs": unmerged.len(),
                                "production_unmerged_first": unmerged.iter().take(5).collect::<Vec<_>>(),
                                "missing_from_networks": missing, "not_given_by_the_graph_files": extra,
                                "refusals": refusals.iter().take(20).collect::<Vec<_>>(), "refusals_total": refusals.len(),
                            });
                            if tie.is_some() {
                                j["tie"] = json!({"equal": tie_equal, "different": tie_diff.len(), "missing": tie_missing,
                                                  "different_first": tie_diff.iter().filter(|x| !x.is_null()).collect::<Vec<_>>()});
                            }
                            if let Some(rdir) = &reference {
                                let rnet = read_lines(
                                    &opt(rdir.join(class).join("networks.jsonl")),
                                    "gamma5.multiplet.networks/1",
                                    class,
                                )
                                .map_err(|e| e.to_string())?;
                                let (mut byte_lines, mut different_net, mut same_net, mut differs_from_mine) = (0u64, 0u64, Vec::new(), 0u64);
                                for (k, l) in &networks {
                                    let Some(r) = rnet.get(k) else { continue };
                                    // byte lines: the serialised texts, not the parsed values
                                    let (lt, rt_text) = (l.to_string(), r.to_string());
                                    if lt == rt_text {
                                        continue;
                                    }
                                    byte_lines += 1;
                                    let pt = production_network(&block, l).map_err(|e| e.to_string())?;
                                    let rt = production_network(&block, r).map_err(|e| e.to_string())?;
                                    if located_difference(&block, &pt, &rt).map_err(|e| e.to_string())?.is_null() {
                                        same_net.push(format!("{}|{:?}", k.0, k.1));
                                    } else {
                                        different_net += 1;
                                    }
                                    if let Some(m) = my_nets.get(k)
                                        && !located_difference(&block, m, &pt).map_err(|e| e.to_string())?.is_null()
                                    {
                                        differs_from_mine += 1;
                                    }
                                }
                                j["reference"] = json!({
                                    "reference_dir": rdir.display().to_string(), "byte_different_lines": byte_lines,
                                    "different_network": different_net, "same_network_different_text": same_net.len(),
                                    "same_network_different_text_first": same_net.iter().take(5).collect::<Vec<_>>(),
                                    "byte_different_lines_whose_network_differs_from_mine": differs_from_mine,
                                });
                            }
                            Ok(j)
                        };
                        let mut j = run().unwrap_or_else(|e| json!({"format": "gamma5.mu_second.rungN.verdict/1", "class": class, "refused": e}));
                        let pass = j.get("refused").is_none()
                            && j["differences_total"] == json!(0)
                            && j["refusals_total"] == json!(0)
                            && j.get("tie").is_none_or(|t| t["different"] == json!(0) && t["missing"] == json!(0))
                            && j["missing_from_networks"].as_array().is_some_and(Vec::is_empty)
                            && j["not_given_by_the_graph_files"].as_array().is_some_and(Vec::is_empty);
                        j["verdict"] = json!(if pass { "pass" } else { "fail" });
                        j["cpu_seconds"] = json!(t0c.elapsed().as_secs_f64());
                        j["model_sha256"] = json!(mm.sha256);
                        let _ = std::fs::write(out.join(format!("{class}.json")), serde_json::to_string_pretty(&j).expect("json"));
                        j
                    })
                    .collect()
            });
            let failed: Vec<&str> = verdicts
                .iter()
                .filter(|v| v["verdict"] != "pass")
                .filter_map(|v| v["class"].as_str())
                .collect();
            let sum = |k: &str| {
                verdicts
                    .iter()
                    .map(|v| v[k].as_f64().unwrap_or(0.0))
                    .sum::<f64>()
            };
            let summary = json!({
                "format": "gamma5.mu_second.rungN.summary/1", "production": dir.display().to_string(),
                "classes": verdicts.len(), "failed_classes": failed, "graphs": sum("graphs"), "pairs": sum("pairs"),
                "equal": sum("equal"), "differences": sum("differences_total"), "terms_mine": sum("terms_mine"),
                "terms_production": sum("terms_production"),
                "production_structural_zero_terms": sum("production_structural_zero_terms"),
                "production_unmerged_pairs": sum("production_unmerged_pairs"),
                "tie_equal": verdicts.iter().map(|v| v["tie"]["equal"].as_u64().unwrap_or(0)).sum::<u64>(),
                "tie_different": verdicts.iter().map(|v| v["tie"]["different"].as_u64().unwrap_or(0)).sum::<u64>(),
                "tie_missing": verdicts.iter().map(|v| v["tie"]["missing"].as_u64().unwrap_or(0)).sum::<u64>(),
                "reference": verdicts.iter().filter(|v| v.get("reference").is_some()).map(|v| json!({"class": v["class"], "byte_different_lines": v["reference"]["byte_different_lines"], "different_network": v["reference"]["different_network"], "same_network_different_text": v["reference"]["same_network_different_text"], "differs_from_mine": v["reference"]["byte_different_lines_whose_network_differs_from_mine"]})).collect::<Vec<_>>(),
                "cpu_seconds_in_classes": sum("cpu_seconds"), "wall_seconds": t0.elapsed().as_secs_f64(), "jobs": jobs,
                "verdict": if failed.is_empty() { "pass" } else { "fail" },
            });
            write(
                &out.join("SUMMARY.json"),
                &serde_json::to_string_pretty(&summary).expect("json"),
            )?;
            Ok(failed.is_empty())
        }
        "netcompare" => {
            // rung-N controls: lines of a modified networks file against production's, as networks (rung N) and by
            // values at the SM's tables (what rung C sees)
            use feynkit_renorm::second_contraction::network::{
                Block, located_difference, production_network, values,
            };
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let block = Block::read(&mm).map_err(|e| e.to_string())?;
            let dir = PathBuf::from(a.get("production")?);
            let class = a.get("class")?;
            let bases = read(&dir.join("class_bases.jsonl").display().to_string())?;
            let line = read_class_line(&bases, class, &mm).map_err(|e| e.to_string())?;
            let orig = read_lines(
                &read(&dir.join(class).join("networks.jsonl").display().to_string())?,
                "gamma5.multiplet.networks/1",
                class,
            )
            .map_err(|e| e.to_string())?;
            let modi = read_lines(
                &read(a.get("modified")?)?,
                "gamma5.multiplet.networks/1",
                class,
            )
            .map_err(|e| e.to_string())?;
            let mut rows = Vec::new();
            for (k, m) in &modi {
                let Some(o) = orig.get(k) else { continue };
                if o == m {
                    continue;
                }
                let to = production_network(&block, o).map_err(|e| e.to_string())?;
                let tm = production_network(&block, m).map_err(|e| e.to_string())?;
                let d = located_difference(&block, &tm, &to).map_err(|e| e.to_string())?;
                let vo = values(&block, &to, &tables, &line.raw, &line.spaces, &line.slots)
                    .map_err(|e| e.to_string())?;
                let vm = values(&block, &tm, &tables, &line.raw, &line.spaces, &line.slots)
                    .map_err(|e| e.to_string())?;
                rows.push(json!({"graph": k.0, "labels": k.1, "rung_n_equal": d.is_null(), "values_equal": vo == vm,
                                 "difference": d}));
            }
            let out =
                json!({"format": "gamma5.mu_second.netcompare/1", "class": class, "lines": rows});
            write(
                Path::new(a.get("out")?),
                &serde_json::to_string_pretty(&out).expect("json"),
            )?;
            Ok(true)
        }
        "graphset" => {
            // two graph-file roots: per class the same graphs, matched by the DOT text with the graph's id
            // (`feynkit_name` of the graph statement) and `model_fingerprint` removed, and every
            // `num_interface` list read as a set (its order follows the model, not the graph);
            // writes the id map b -> a
            fn sort_interfaces(line: &str) -> String {
                const KEY: &str = "num_interface=\"[";
                let mut out = String::with_capacity(line.len());
                let mut rest = line;
                while let Some(p) = rest.find(KEY) {
                    out.push_str(&rest[..p + KEY.len()]);
                    let tail = &rest[p + KEY.len()..];
                    match tail.find("]\"") {
                        Some(q) => {
                            let inner = &tail[..q];
                            match inner
                                .strip_prefix("\\\"")
                                .and_then(|s| s.strip_suffix("\\\""))
                            {
                                Some(body) => {
                                    let mut items: Vec<&str> = body.split("\\\",\\\"").collect();
                                    items.sort_unstable();
                                    out.push_str("\\\"");
                                    out.push_str(&items.join("\\\",\\\""));
                                    out.push_str("\\\"");
                                }
                                None => out.push_str(inner),
                            }
                            rest = &tail[q..];
                        }
                        None => {
                            rest = tail;
                        }
                    }
                }
                out.push_str(rest);
                out
            }
            fn norm(text: &str, sorted: bool) -> String {
                let mut out = String::with_capacity(text.len());
                for line in text.lines() {
                    let line = if sorted {
                        sort_interfaces(line)
                    } else {
                        line.to_owned()
                    };
                    let line = line.as_str();
                    let t = line.trim_start();
                    if t.starts_with("graph [") {
                        let mut l = line.to_owned();
                        for key in ["feynkit_name=\"", "model_fingerprint=\""] {
                            if let Some(p) = l.find(key) {
                                let rest = &l[p + key.len()..];
                                if let Some(q) = rest.find('"') {
                                    l = format!("{}{}", &l[..p], &rest[q + 1..]);
                                }
                            }
                        }
                        out.push_str(&l);
                    } else {
                        out.push_str(line);
                    }
                    out.push('\n');
                }
                out
            }
            let ra = PathBuf::from(a.get("a")?);
            let rb = PathBuf::from(a.get("b")?);
            let class_dirs = |r: &Path| -> Vec<String> {
                let mut v: Vec<String> = std::fs::read_dir(r)
                    .into_iter()
                    .flatten()
                    .flatten()
                    .filter(|e| e.path().is_dir())
                    .map(|e| e.file_name().to_string_lossy().to_string())
                    .collect();
                v.sort();
                v
            };
            let (ca, cb) = (class_dirs(&ra), class_dirs(&rb));
            let dec_table = |key: &str| -> Result<BTreeMap<String, u64>, String> {
                let mut m = BTreeMap::new();
                if let Some(f) = a.kv.get(key) {
                    let t = read(f)?;
                    let mut lines = t.lines();
                    let head: Vec<&str> = lines.next().unwrap_or("").split('\t').collect();
                    let (ic, id) = (
                        head.iter()
                            .position(|h| *h == "class")
                            .ok_or(format!("{f}: no class column"))?,
                        head.iter()
                            .position(|h| *h == "decorations")
                            .ok_or(format!("{f}: no decorations column"))?,
                    );
                    for l in lines {
                        let v: Vec<&str> = l.split('\t').collect();
                        let n = v
                            .get(id)
                            .and_then(|s| s.parse().ok())
                            .ok_or(format!("{f}: bad row {l}"))?;
                        m.insert(v.get(ic).copied().unwrap_or("").to_owned(), n);
                    }
                }
                Ok(m)
            };
            let (dec_a, dec_b) = (dec_table("decorations-a")?, dec_table("decorations-b")?);
            let mut map: BTreeMap<String, BTreeMap<String, String>> = BTreeMap::new();
            let mut rows = Vec::new();
            let mut ok = ca == cb;
            for c in ca.iter().filter(|c| cb.contains(c)) {
                // per graph: the sorted-interface text (the match key), the unsorted text and the file bytes (as hashes), and the
                // generator's own record in graphs.json (content hash, position, tuple, rules, sign,
                // loops, symmetry factor); the class record without model_sha256 and seconds
                type ClassRead = (
                    BTreeMap<String, Vec<String>>,
                    BTreeMap<String, (String, String)>,
                    BTreeMap<String, String>,
                    Value,
                );
                let read_class = |r: &Path| -> ClassRead {
                    let mut m: BTreeMap<String, Vec<String>> = BTreeMap::new();
                    let mut raw: BTreeMap<String, (String, String)> = BTreeMap::new();
                    for e in std::fs::read_dir(r.join(c)).into_iter().flatten().flatten() {
                        let p = e.path();
                        if p.extension().is_some_and(|x| x == "dot") {
                            let id = p
                                .file_stem()
                                .map(|s| s.to_string_lossy().to_string())
                                .unwrap_or_default();
                            let t = std::fs::read_to_string(&p).unwrap_or_default();
                            let h = |s: &str| format!("{:x}", Sha256::digest(s.as_bytes()));
                            raw.insert(id.clone(), (h(&norm(&t, false)), h(&t)));
                            m.entry(norm(&t, true)).or_default().push(id);
                        }
                    }
                    let mut rec: BTreeMap<String, String> = BTreeMap::new();
                    let mut meta = Value::Null;
                    if let Ok(t) = std::fs::read_to_string(r.join(c).join("graphs.json"))
                        && let Ok(mut v) = serde_json::from_str::<Value>(&t)
                    {
                        for g in v["graphs"].as_array().into_iter().flatten() {
                            let key = json!([
                                g["content_sha256"],
                                g["slot_content_sha256"],
                                g["position"],
                                g["tuple"],
                                g["vertex_rules"],
                                g["sign"],
                                g["loops"],
                                g["symmetry_factor"]
                            ]);
                            rec.insert(g["id"].as_str().unwrap_or("").to_owned(), key.to_string());
                        }
                        if let Some(o) = v.as_object_mut() {
                            o.remove("graphs");
                            o.remove("model_sha256");
                            o.remove("seconds");
                        }
                        meta = v;
                    }
                    (m, raw, rec, meta)
                };
                let ((ma, raw_a, rec_a, meta_a), (mb, raw_b, rec_b, meta_b)) =
                    (read_class(&ra), read_class(&rb));
                let na: usize = ma.values().map(Vec::len).sum();
                let nb: usize = mb.values().map(Vec::len).sum();
                let mut unmatched_a = 0usize;
                let mut unmatched_b = 0usize;
                let mut m = BTreeMap::new();
                for (k, ids_b) in &mb {
                    match ma.get(k) {
                        Some(ids_a) if ids_a.len() == ids_b.len() => {
                            for (x, y) in ids_b.iter().zip(ids_a) {
                                m.insert(x.clone(), y.clone());
                            }
                        }
                        Some(ids_a) => {
                            unmatched_b += ids_b.len().saturating_sub(ids_a.len());
                            unmatched_a += ids_a.len().saturating_sub(ids_b.len());
                        }
                        None => unmatched_b += ids_b.len(),
                    }
                }
                for (k, ids_a) in &ma {
                    if !mb.contains_key(k) {
                        unmatched_a += ids_a.len();
                    }
                }
                // the matched pairs whose texts differ only by the order of a num_interface list, and
                // the matched pairs whose generator records disagree (must be none)
                let interface_order_only = m
                    .iter()
                    .filter(|(x, y)| raw_b.get(*x).map(|h| &h.0) != raw_a.get(*y).map(|h| &h.0))
                    .count();
                // within one model: the matched pairs with the same id, and with the same file bytes
                let same_id = m.iter().filter(|(x, y)| x == y).count();
                let same_bytes = m
                    .iter()
                    .filter(|(x, y)| raw_b.get(*x).map(|h| &h.1) == raw_a.get(*y).map(|h| &h.1))
                    .count();
                let record_disagree = m
                    .iter()
                    .filter(|(x, y)| rec_b.get(*x) != rec_a.get(*y))
                    .count();
                let mut ra_multi: Vec<&String> = rec_a.values().collect();
                let mut rb_multi: Vec<&String> = rec_b.values().collect();
                ra_multi.sort();
                rb_multi.sort();
                let records_same = ra_multi == rb_multi && rec_a.len() == na && rec_b.len() == nb;
                let meta_same = meta_a == meta_b && !meta_a.is_null();
                // the decorations per class, from the two `cost` tables when given (each enumerated from its
                // own model's label rows and its own DOTs)
                let (da, db) = (dec_a.get(c).copied(), dec_b.get(c).copied());
                let decorations_same =
                    (dec_a.is_empty() && dec_b.is_empty()) || (da.is_some() && da == db);
                let same = na == nb
                    && unmatched_a == 0
                    && unmatched_b == 0
                    && record_disagree == 0
                    && records_same
                    && meta_same
                    && decorations_same;
                ok &= same;
                rows.push(json!({"class": c, "graphs_a": na, "graphs_b": nb, "matched": m.len(),
                                 "only_a": unmatched_a, "only_b": unmatched_b,
                                 "interface_order_only": interface_order_only, "record_disagree": record_disagree,
                                 "same_id": same_id, "same_bytes": same_bytes,
                                 "records_same": records_same, "class_record_same": meta_same,
                                 "decorations_a": da, "decorations_b": db, "same": same}));
                map.insert(c.clone(), m);
            }
            let out = PathBuf::from(a.get("out")?);
            let summary = json!({
                "format": "gamma5.mu_second.graphset/1", "a": ra.display().to_string(), "b": rb.display().to_string(),
                "classes_a": ca.len(), "classes_b": cb.len(),
                "classes_only_a": ca.iter().filter(|c| !cb.contains(c)).collect::<Vec<_>>(),
                "classes_only_b": cb.iter().filter(|c| !ca.contains(c)).collect::<Vec<_>>(),
                "graphs_a": rows.iter().map(|r| r["graphs_a"].as_u64().unwrap_or(0)).sum::<u64>(),
                "graphs_b": rows.iter().map(|r| r["graphs_b"].as_u64().unwrap_or(0)).sum::<u64>(),
                "classes_differing": rows.iter().filter(|r| r["same"] != json!(true)).map(|r| r["class"].clone()).collect::<Vec<_>>(),
                "matched": rows.iter().map(|r| r["matched"].as_u64().unwrap_or(0)).sum::<u64>(),
                "interface_order_only": rows.iter().map(|r| r["interface_order_only"].as_u64().unwrap_or(0)).sum::<u64>(),
                "classes_with_interface_order_only": rows.iter().filter(|r| r["interface_order_only"].as_u64().unwrap_or(0) > 0).count(),
                "record_disagree": rows.iter().map(|r| r["record_disagree"].as_u64().unwrap_or(0)).sum::<u64>(),
                "same_id": rows.iter().map(|r| r["same_id"].as_u64().unwrap_or(0)).sum::<u64>(),
                "same_bytes": rows.iter().map(|r| r["same_bytes"].as_u64().unwrap_or(0)).sum::<u64>(),
                "decorations_a": rows.iter().map(|r| r["decorations_a"].as_u64().unwrap_or(0)).sum::<u64>(),
                "decorations_b": rows.iter().map(|r| r["decorations_b"].as_u64().unwrap_or(0)).sum::<u64>(),
                "match_rule": "ids depend on the model (the fingerprint enters them): a graph of b is matched to a graph of a by its DOT text with the graph statement's feynkit_name and model_fingerprint removed and every num_interface list read as a set; every matched pair also has the same generator record in graphs.json (content_sha256, slot_content_sha256, position, tuple, vertex_rules, sign, loops, symmetry_factor), and the class record of graphs.json is the same without model_sha256 and seconds",
                "verdict": if ok { "same" } else { "different" }, "rows": rows,
            });
            write(&out, &serde_json::to_string_pretty(&summary).expect("json"))?;
            write(
                &out.with_extension("map.json"),
                &serde_json::to_string(&map).expect("json"),
            )?;
            Ok(ok)
        }
        "cost" => {
            // per class of a graph-file root, the counts and the measured cost of the brute force
            use rayon::prelude::*;
            let tables = Tables::new(TablePlant::None).map_err(|e| e.to_string())?;
            let mj = ModelData::read(&read(a.get("mj")?)?, true).map_err(|e| e.to_string())?;
            let mm = ModelData::read(&read(a.get("model")?)?, false).map_err(|e| e.to_string())?;
            let root = PathBuf::from(a.get("dots-root")?);
            let sample: usize =
                a.kv.get("sample")
                    .map_or(Ok(20), |s| s.parse())
                    .map_err(|_| "--sample")?;
            let jobs: usize =
                a.kv.get("jobs")
                    .map_or(Ok(1), |s| s.parse())
                    .map_err(|_| "--jobs")?;
            let only: Option<Vec<String>> =
                a.kv.get("classes")
                    .map(|c| c.split(',').map(str::to_owned).collect());
            let rules: Vec<String> = mm.rules.keys().cloned().collect();
            let (tensors, refusals, _) = tensors_for(
                &mm,
                &mj,
                &rules,
                &tables,
                VertexOptions {
                    reading: a.reading()?,
                },
                true,
            )?;
            if !refusals.is_empty() {
                return Err(format!("vertex tensors refused: {refusals:?}"));
            }
            // reference counts: the generation counts tsv and the counting plan (class -> graphs)
            let mut gen_counts: BTreeMap<String, u64> = BTreeMap::new();
            if let Some(f) = a.kv.get("counts") {
                for l in read(f)?.lines().skip(1) {
                    let mut it = l.split('\t');
                    if let (Some(c), Some(n)) = (it.next(), it.next())
                        && let Ok(n) = n.parse()
                    {
                        gen_counts.insert(c.to_owned(), n);
                    }
                }
            }
            let mut plan_counts: BTreeMap<String, u64> = BTreeMap::new();
            if let Some(f) = a.kv.get("plan") {
                let p = feynkit_renorm::group_plan::vertex_cut::whole_order_plan(&read(f)?, "--plan")?;
                for g in p["groups"].as_array().into_iter().flatten() {
                    if let (Some(c), Some(n)) =
                        (g["class_id"].as_str(), g["graphs"]["total"].as_u64())
                    {
                        plan_counts.insert(c.replace(' ', "_"), n);
                    }
                }
            }
            let mut classes: Vec<PathBuf> = std::fs::read_dir(&root)
                .map_err(|e| format!("{}: {e}", root.display()))?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|p| p.is_dir())
                .filter(|p| {
                    only.as_ref().is_none_or(|o| {
                        o.iter()
                            .any(|c| p.file_name().is_some_and(|f| f == c.as_str()))
                    })
                })
                .collect();
            classes.sort();
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(jobs)
                .build()
                .map_err(|e| e.to_string())?;
            let rows: Vec<Value> = pool.install(|| {
                classes
                    .par_iter()
                    .map(|dir| {
                        let class = dir.file_name().map(|f| f.to_string_lossy().to_string()).unwrap_or_default();
                        let gj: Value = std::fs::read_to_string(dir.join("graphs.json"))
                            .ok()
                            .and_then(|t| serde_json::from_str(&t).ok())
                            .unwrap_or(Value::Null);
                        let fields: Vec<String> = gj["tuples"][0]
                            .as_array()
                            .into_iter()
                            .flatten()
                            .map(|x| x.as_str().unwrap_or_default().to_owned())
                            .collect();
                        let json_graphs = gj["graphs"].as_array().map_or(0, Vec::len) as u64;
                        let mut files: Vec<PathBuf> = std::fs::read_dir(dir)
                            .into_iter()
                            .flatten()
                            .filter_map(|e| e.ok().map(|e| e.path()))
                            .filter(|f| f.extension().is_some_and(|x| x == "dot"))
                            .collect();
                        files.sort();
                        let t_all = std::time::Instant::now();
                        let (mut decorations_total, mut refused, mut label_mismatch) = (0u64, Vec::new(), 0u64);
                        let mut max_decorations = 0usize;
                        let mut bound_sample = Vec::new();
                        let mut legs_spaces = None;
                        for (i, f) in files.iter().enumerate() {
                            let text = match std::fs::read_to_string(f) {
                                Ok(t) => t,
                                Err(e) => {
                                    refused.push(format!("{}: {e}", f.display()));
                                    continue;
                                }
                            };
                            let dot = match DotGraph::parse(&text, &f.display().to_string()) {
                                Ok(d) => d,
                                Err(e) => {
                                    refused.push(e.to_string());
                                    continue;
                                }
                            };
                            for v in &dot.vertices {
                                if let Some(t) = tensors.get(&v.rule) {
                                    let want: std::collections::BTreeSet<(i64, i64)> =
                                        t.labels.iter().flatten().map(|l| (*l, v.id)).collect();
                                    let got: std::collections::BTreeSet<(i64, i64)> = v.labels.iter().copied().collect();
                                    if want != got {
                                        label_mismatch += 1;
                                    }
                                }
                            }
                            match bind_class(&dot, &mm, &tensors, &fields) {
                                Ok((b, _)) => {
                                    let n = decorations(&b, &tensors).len();
                                    decorations_total += n as u64;
                                    max_decorations = max_decorations.max(n);
                                    if legs_spaces.is_none() {
                                        legs_spaces = Some(b.externals.iter().map(|x| x.2).collect::<Vec<_>>());
                                    }
                                    if i < sample {
                                        bound_sample.push(b);
                                    }
                                }
                                Err(e) => refused.push(e.to_string()),
                            }
                        }
                        let parse_bind_s = t_all.elapsed().as_secs_f64();
                        let t_c = std::time::Instant::now();
                        let (mut assign_max, mut assign_sum, mut sample_decs) = (0u64, 0u64, 0u64);
                        for b in &bound_sample {
                            for (d, _) in decorations(b, &tensors) {
                                match contract(b, &tensors, &d) {
                                    Ok(c) => {
                                        assign_max = assign_max.max(c.assignments);
                                        assign_sum += c.assignments;
                                        sample_decs += 1;
                                    }
                                    Err(e) => refused.push(format!("graph {}: {e}", b.name)),
                                }
                            }
                        }
                        let contract_s = t_c.elapsed().as_secs_f64();
                        let n = files.len() as u64;
                        let per_graph_contract = if bound_sample.is_empty() { 0.0 } else { contract_s / bound_sample.len() as f64 };
                        let predicted = parse_bind_s + per_graph_contract * n as f64;
                        let (su2_tuples, colour_tuples) = legs_spaces.as_ref().map_or((0, 0), |l| {
                            (l.iter().map(|s| s.su2_dim()).product::<usize>(), l.iter().map(|s| s.colour_dim()).product::<usize>())
                        });
                        json!({
                            "class": class, "graphs": n, "graphs_json": json_graphs,
                            "graphs_generation_counts": gen_counts.get(&class), "graphs_plan": plan_counts.get(&class),
                            "decorations": decorations_total, "max_decorations_per_graph": max_decorations,
                            "sample_graphs": bound_sample.len(), "sample_decorations": sample_decs,
                            "max_assignments": assign_max,
                            "mean_assignments": if sample_decs == 0 { 0.0 } else { assign_sum as f64 / sample_decs as f64 },
                            "external_su2_tuples": su2_tuples, "external_colour_tuples": colour_tuples,
                            "colour_mode": "every external colour tuple (exact)",
                            "parse_bind_s_all_graphs": parse_bind_s, "contract_s_per_graph": per_graph_contract,
                            "predicted_cpu_s": predicted, "label_mismatches": label_mismatch,
                            "refusals": refused.len(), "first_refusals": refused.iter().take(3).collect::<Vec<_>>(),
                        })
                    })
                    .collect()
            });
            let mut tsv = String::from(
                "class\tgraphs\tgraphs_json\tgraphs_generation_counts\tgraphs_plan\tdecorations\tmax_decorations_per_graph\tsample_graphs\tsample_decorations\tmax_assignments\tmean_assignments\texternal_su2_tuples\texternal_colour_tuples\tcolour_mode\tparse_bind_s\tcontract_s_per_graph\tpredicted_cpu_s\tlabel_mismatches\trefusals\n",
            );
            let (mut total_s, mut graphs, mut mism) = (0.0f64, 0u64, Vec::new());
            for r in &rows {
                let g = r["graphs"].as_u64().unwrap_or(0);
                graphs += g;
                total_s += r["predicted_cpu_s"].as_f64().unwrap_or(0.0);
                let c = r["class"].as_str().unwrap_or_default();
                for k in ["graphs_json", "graphs_generation_counts", "graphs_plan"] {
                    if let Some(x) = r[k].as_u64()
                        && x != g
                    {
                        mism.push(format!("class {c}: {g} graph files, {k} {x}"));
                    }
                }
                tsv.push_str(&format!(
                    "{c}\t{g}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}\t{}\t{:.3}\t{:.6}\t{:.3}\t{}\t{}\n",
                    r["graphs_json"], r["graphs_generation_counts"], r["graphs_plan"], r["decorations"],
                    r["max_decorations_per_graph"], r["sample_graphs"], r["sample_decorations"], r["max_assignments"],
                    r["mean_assignments"].as_f64().unwrap_or(0.0), r["external_su2_tuples"], r["external_colour_tuples"],
                    r["colour_mode"].as_str().unwrap_or_default(), r["parse_bind_s_all_graphs"].as_f64().unwrap_or(0.0),
                    r["contract_s_per_graph"].as_f64().unwrap_or(0.0), r["predicted_cpu_s"].as_f64().unwrap_or(0.0),
                    r["label_mismatches"], r["refusals"]
                ));
            }
            for (c, n) in &plan_counts {
                if !rows.iter().any(|r| r["class"].as_str() == Some(c.as_str())) && *n > 0 {
                    mism.push(format!(
                        "class {c}: in the plan with {n} graphs, no class directory"
                    ));
                }
            }
            let out = PathBuf::from(a.get("out")?);
            write(&out, &tsv)?;
            let refusals_total: u64 = rows
                .iter()
                .map(|r| r["refusals"].as_u64().unwrap_or(0))
                .sum();
            let labels_total: u64 = rows
                .iter()
                .map(|r| r["label_mismatches"].as_u64().unwrap_or(0))
                .sum();
            let summary = json!({
                "format": "gamma5.mu_second.cost/1", "root": root.display().to_string(), "classes": rows.len(),
                "graphs": graphs, "predicted_cpu_s": total_s, "predicted_core_hours": total_s / 3600.0,
                "count_mismatches": mism, "refusals": refusals_total, "label_mismatches": labels_total,
                "jobs": jobs, "sample_per_class": sample, "wall_s": t0.elapsed().as_secs_f64(), "rows": rows,
            });
            write(
                &out.with_extension("json"),
                &serde_json::to_string_pretty(&summary).expect("json"),
            )?;
            Ok(refusals_total == 0 && labels_total == 0)
        }
        other => Err(format!("unknown subcommand {other}")),
    }
}

fn main() {
    // The producers' fields of this process's inputs, the engine's and the fits' window (prime offset 0, the only
    // admitted one); see certificate::engine_and_fit_window
    match feynkit_renorm::certificate::engine_and_fit_window(0) {
        Ok(window) => feynkit_renorm::certificate::set_producer_fields(&window),
        Err(e) => {
            eprintln!("REFUSE: {e}");
            std::process::exit(2);
        }
    }
    match run() {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        Err(e) => {
            eprintln!("feynkit-second-contraction: {e}");
            std::process::exit(2);
        }
    }
}
