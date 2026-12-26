//! `groups-join-draw` and `groups-join`: the proof that joins two campaigns of one order
//! (`feynkit_renorm::campaign_join`), and `groups-class-verdict`: the class verdict of campaign B, which the proof
//! needs (`feynkit_renorm::run_class_verdict`).
//!
//! ```text
//! gammaloop-renorm-forest groups-class-verdict --list LIST.json --list-sha256 HEX \
//!     --gate-verdict-sha256 HEX --gate-receipt-sha256 HEX --out NEWDIR
//! gammaloop-renorm-forest groups-join-draw --run-a RUN --verdict-a FILE --model-final FILE --jobs N [--dots NEWDIR] \
//!     --out PAIRS.tsv
//! gammaloop-renorm-forest groups-join-sample-begin --pairs PAIRS.tsv --dots DIR --model-final FILE --settings FILE \
//!     --engine PROGRAM --engine-commit HEX --folder DIR
//! gammaloop-renorm-forest groups-join-sample-end (the same options)
//! gammaloop-renorm-forest groups-join --run-a RUN --verdict-a FILE --run-b RUN --verdict-b FILE \
//!     --class-verdict-b CLASS_VERDICT.json --class-verdict-b-sha256 HEX --sample COMPARISON.json --sample-sha256 HEX \
//!     --sample-tool-commit HEX --sample-program-sha256 HEX [--engine-decision FILE] --jobs N --out JOIN.json
//! ```
//!
//! A campaign A of packs has no run directory with a verdict of its own. In the place of `--run-a RUN --verdict-a FILE`
//! draw and join take its class verdict and the files that it states by digest:
//!
//! ```text
//!     --class-verdict-a FILE --model-a FILE --settings-a FILE --class-bases-a FILE --sealed-graphs-a DIR
//! ```
//!
//! The first names the graphs to compute on the final model: class, ID in campaign A, ID on the final model, by tabs.
//! With `--dots` it also writes the graphs to compute, `CLASS/ID.dot`, and `dots.tsv`: class, ID on the final model,
//! sha256 of the file and sha256 of its text in canonical form (`feynkit_renorm::campaign_join::computation`).
//!
//! The next two stand around the computation of these graphs in the folder `--folder`: the first makes there the file
//! that each engine call reads and writes `BEGUN.json`, the second writes `COMPUTATION.json`, if every graph has the
//! records of a call that ended with 0 and no input has changed. `gammaloop-compare-records join-sample` compares the
//! pairs by value and holds what it reads against that document; its own document is `--sample` of the join. The four
//! digests of the join are those that the caller accepted: of campaign B's class verdict, of the comparison, and commit
//! and sha256 of the program that made the comparison.
//!
//! A run directory only says where the files are (its `config.toml`). What they must be is said by the gate's verdict, and
//! a file that differs is refused (`JoinInputNotBound`), the frozen networks included. Exit 0: written; 1: an error; 2:
//! refused by name, nothing written. An existing `--out` is never overwritten.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufReader, Write};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::build_identity::{build_commit, program_sha256};
use feynkit_renorm::campaign_join::assemble::{
    Accepted, CampaignA, Contents, FrozenClass, Matched, RecordsOf, Statements, assemble, classes_of_a, match_classes,
};
use feynkit_renorm::campaign_join::computation::{self, Begun, DOTS_TABLE, GraphFile, Pair, pairs_text};
use feynkit_renorm::campaign_join::bind::{Bound, Files, JOIN_INPUT_NOT_BOUND, bind};
use feynkit_renorm::campaign_join::graphs::JOIN_GRAPH_LIST_NOT_AS;
use feynkit_renorm::campaign_join::packs::{self, Packs};
use feynkit_renorm::class_verdict::FileRef;
use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::run_class_verdict;
use gammaloop_renorm::config::RunConfig;

/// The files of one campaign in memory.
struct Campaign {
    side: &'static str,
    verdict: Vec<u8>,
    frozen: Vec<u8>,
    plan: Vec<u8>,
    model: Vec<u8>,
    rank_table: Vec<u8>,
    settings: Vec<u8>,
    class_bases: Vec<u8>,
    /// The directory of the frozen networks.
    networks: PathBuf,
}

fn read(path: &Path) -> Result<Vec<u8>> {
    std::fs::read(path).wrap_err_with(|| format!("{}", path.display()))
}

impl Campaign {
    fn load(side: &'static str, run: &Path, verdict: &Path) -> Result<Self> {
        let inputs = RunConfig::load(run)?.resolved_inputs(run);
        let input = |name: &str| {
            read(inputs.get(name).ok_or_else(|| eyre!("the run {} has no input {name:?}", run.display()))?)
        };
        Ok(Self {
            side,
            verdict: read(verdict)?,
            frozen: read(&run.join("frozen.json"))?,
            plan: input("plan")?,
            model: input("rules")?,
            rank_table: input("rank_table")?,
            settings: input("settings")?,
            class_bases: input("dot_only")?,
            networks: crate::multiplet::dot_only_dir(&inputs)?,
        })
    }

    fn bind(&self) -> std::result::Result<Bound, String> {
        bind(
            self.side,
            &Files {
                verdict: &self.verdict,
                frozen: &self.frozen,
                plan: &self.plan,
                model: &self.model,
                rank_table: &self.rank_table,
                settings: &self.settings,
                class_bases: &self.class_bases,
            },
        )
    }

    fn contents(&self) -> Contents<'_> {
        Contents { model: &self.model, rank_table: Some(&self.rank_table), class_bases: &self.class_bases }
    }

    /// The frozen networks on disk are those of the run's frozen identity.
    fn check_networks(&self, bound: &Bound) -> Result<std::result::Result<(), String>> {
        self.check_networks_are(&bound.sha256["graphs"])
    }

    fn check_networks_are(&self, want: &str) -> Result<std::result::Result<(), String>> {
        let have = crate::multiplet::dot_only_manifest_sha256(&self.networks)?;
        Ok(if have == want {
            Ok(())
        } else {
            Err(format!(
                "{JOIN_INPUT_NOT_BOUND}: {}: the frozen networks have the manifest {have}, the run states {want} (refused)",
                self.side
            ))
        })
    }

    /// The frozen networks of one class.
    fn class(&self, class: &str) -> std::result::Result<FrozenClass, String> {
        let path = self.networks.join(class).join("networks.jsonl");
        let file = std::fs::File::open(&path)
            .map_err(|e| format!("{JOIN_GRAPH_LIST_NOT_AS}: the networks of {class}: {e} (refused)"))?;
        FrozenClass::read(class, BufReader::with_capacity(1 << 20, file))
    }
}

/// The options of a campaign A that is one run, and of one of packs.
const RUN_A: [&str; 2] = ["--run-a", "--verdict-a"];
const PACKS_A: [&str; 5] = ["--class-verdict-a", "--model-a", "--settings-a", "--class-bases-a", "--sealed-graphs-a"];

/// Campaign A, bound.
enum BoundA {
    Run(Campaign, Bound),
    Packs { model: Vec<u8>, class_bases: Vec<u8>, packs: Packs },
}

impl BoundA {
    /// By its options `o`, which are those of one kind. `rank_table`: the digest of the closing's.
    fn load(o: &BTreeMap<String, String>, rank_table: Option<&str>) -> Result<std::result::Result<Self, String>> {
        let given = |names: &[&str]| names.iter().filter(|n| o.contains_key(**n)).count();
        let of = |name: &str| Path::new(&o[name]);
        if (given(&RUN_A), given(&PACKS_A)) == (RUN_A.len(), 0) {
            let a = Campaign::load("campaign A", of("--run-a"), of("--verdict-a"))?;
            let bound = match a.bind() {
                Ok(bound) => bound,
                Err(e) => return Ok(Err(e)),
            };
            return Ok(a.check_networks(&bound)?.map(|()| Self::Run(a, bound)));
        }
        if (given(&RUN_A), given(&PACKS_A)) != (0, PACKS_A.len()) {
            return Err(eyre!("campaign A is given by {RUN_A:?} or by {PACKS_A:?}"));
        }
        let (class_verdict, settings) = (read(of("--class-verdict-a"))?, read(of("--settings-a"))?);
        let (model, class_bases) = (read(of("--model-a"))?, read(of("--class-bases-a"))?);
        let packs = packs::bind(&packs::Files {
            class_verdict: &class_verdict,
            model: &model,
            settings: &settings,
            class_bases: &class_bases,
            sealed_graphs: of("--sealed-graphs-a"),
            rank_table,
        });
        Ok(packs.map(|packs| Self::Packs { model, class_bases, packs }))
    }

    fn bound(&self) -> &Bound {
        match self {
            Self::Run(_, bound) => bound,
            Self::Packs { packs, .. } => &packs.bound,
        }
    }

    fn contents(&self) -> Contents<'_> {
        match self {
            Self::Run(a, _) => a.contents(),
            Self::Packs { model, class_bases, .. } => Contents { model, rank_table: None, class_bases },
        }
    }

    /// The graphs of a class.
    fn class(&self, class: &str) -> std::result::Result<FrozenClass, String> {
        match self {
            Self::Run(a, _) => a.class(class),
            Self::Packs { packs, .. } => {
                let of = packs.classes.get(class).cloned();
                of.ok_or_else(|| format!("{JOIN_GRAPH_LIST_NOT_AS}: campaign A has no class record of {class} (refused)"))
            }
        }
    }
}

/// The options of a command, each given once: `--name value`.
fn options<const N: usize>(args: &[String], names: [&str; N], optional: &[&str]) -> Result<BTreeMap<String, String>> {
    let mut out = BTreeMap::new();
    for pair in args.chunks(2) {
        let [key, value] = pair else { return Err(eyre!("{} has no value", pair[0])) };
        if !(names.contains(&key.as_str()) || optional.contains(&key.as_str())) {
            return Err(eyre!("unknown option {key}"));
        }
        if out.insert(key.clone(), value.clone()).is_some() {
            return Err(eyre!("{key} is given twice"));
        }
    }
    match names.iter().find(|n| !out.contains_key(**n)) {
        Some(n) => Err(eyre!("{n} is required")),
        None => Ok(out),
    }
}

/// Writes a new file; an existing one is an error.
fn write_new(path: &Path, text: &str) -> Result<()> {
    let mut f = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .wrap_err_with(|| format!("{}", path.display()))?;
    f.write_all(text.as_bytes())?;
    Ok(f.sync_all()?)
}

/// Writes the text of a check that held (exit 0), or names its refusal and writes nothing (exit 2).
fn finish(out: &Path, result: std::result::Result<String, String>) -> Result<i32> {
    match result {
        Ok(text) => {
            write_new(out, &text)?;
            Ok(0)
        }
        Err(refusal) => {
            say(std::io::stderr(), &format!("REFUSED {refusal}"));
            Ok(2)
        }
    }
}

/// Writes a line for a reader. That it cannot be written changes nothing: the file and the exit code are the result.
fn say(mut to: impl Write, line: &str) {
    let _ = writeln!(to, "{line}");
}

/// `groups-class-verdict` (module documentation): the new folder `--out` with the table of the files that were read, the
/// list with the pointers to the closed paths of each class and, written last, `verdict.json`. Refused: one line for every class with a reason against it, and no folder.
///
/// # Errors
///
/// As [`draw_main`].
pub fn class_verdict_main(args: &[String]) -> Result<i32> {
    let o = options(args, ["--list", "--list-sha256", "--gate-verdict-sha256", "--gate-receipt-sha256", "--out"], &[])?;
    let list = FileRef { path: PathBuf::from(&o["--list"]), sha256: o["--list-sha256"].clone() };
    let gate = run_class_verdict::Gate { verdict_sha256: o["--gate-verdict-sha256"].clone(), receipt_sha256: o["--gate-receipt-sha256"].clone() };
    let own = program_sha256().map_err(|e| eyre!(e))?;
    // the files of the folder name each other by their absolute paths
    let out = &std::path::absolute(&o["--out"])?;
    match run_class_verdict::judge(&list, &gate, out, &own) {
        Ok((verdict, beside)) => {
            std::fs::create_dir(out).wrap_err_with(|| format!("{}", out.display()))?;
            for (name, text) in beside {
                let path = out.join(name);
                std::fs::create_dir_all(path.parent().unwrap_or(out))?;
                write_new(&path, &text)?;
            }
            finish(&out.join("verdict.json"), Ok(serde_json::to_string_pretty(&verdict)? + "\n"))
        }
        Err(against) => finish(out, Err(against.join("\nREFUSED "))),
    }
}

/// Writes the new folder of the drawn graphs on the final model; its table is written last.
fn write_dots(dir: &Path, matched: &Matched, pairs: &[Pair]) -> Result<()> {
    std::fs::create_dir(dir).wrap_err_with(|| format!("{}", dir.display()))?;
    let mut table = String::new();
    for Pair { class, final_model: id, .. } in pairs {
        let dot = matched.dot(class, id).ok_or_else(|| eyre!("no DOT of {id}"))?;
        std::fs::create_dir_all(dir.join(class))?;
        write_new(&dir.join(class).join(format!("{id}.dot")), dot)?;
        table += &GraphFile::of(class, id, dot).line();
    }
    write_new(&dir.join(DOTS_TABLE), &table)
}

/// `groups-join-draw` (module documentation).
///
/// # Errors
///
/// A usage error, a file that cannot be read or written. A refusal is exit 2.
pub fn draw_main(args: &[String]) -> Result<i32> {
    let o = options(args, ["--model-final", "--jobs", "--out"], &[&RUN_A[..], &PACKS_A, &["--dots"]].concat())?;
    let (out, dots) = (Path::new(&o["--out"]), o.get("--dots").map(Path::new));
    if let Some(there) = [Some(out), dots].into_iter().flatten().find(|p| p.exists()) {
        return Err(eyre!("{} exists", there.display()));
    }
    let model_final = read(Path::new(&o["--model-final"]))?;
    let jobs: usize = o["--jobs"].parse()?;
    let a = match BoundA::load(&o, None)? {
        Ok(a) => a,
        Err(e) => return finish(out, Err(e)),
    };
    let bound = a.bound();
    let plan = &bound.sha256["plan"];
    let models = [a.contents().model, &model_final[..]];
    let matched = classes_of_a(&bound.plan).and_then(|c| {
        match_classes(&c, bound.plan.header.order, models, jobs, &|class| a.class(class), dots.map(|_| plan.as_str()))
    });
    let matched = match matched {
        Ok(m) => m,
        Err(e) => return finish(out, Err(e)),
    };
    let pairs = matched.drawn(plan);
    if let Some(dir) = dots {
        write_dots(dir, &matched, &pairs)?;
    }
    finish(out, Ok(pairs_text(&pairs)))
}

/// `groups-join-sample-begin` and `groups-join-sample-end` (module documentation), before and after the engine's calls.
///
/// # Errors
///
/// As [`draw_main`].
pub fn sample_main(args: &[String], end: bool) -> Result<i32> {
    let o = options(args, ["--pairs", "--dots", "--model-final", "--settings", "--engine", "--engine-commit", "--folder"], &[])?;
    let of = |name: &str| Path::new(&o[name]);
    let files = computation::Files {
        pairs: of("--pairs"),
        dots: of("--dots"),
        model_final: of("--model-final"),
        settings: of("--settings"),
        engine: of("--engine"),
        engine_commit: &o["--engine-commit"],
    };
    let folder = of("--folder");
    let begun = folder.join("BEGUN.json");
    if !end {
        let result = computation::begin(&files, folder);
        return finish(&begun, result.and_then(|b| serde_json::to_string_pretty(&b).map_err(|e| e.to_string())).map(|t| t + "\n"));
    }
    let begun: Begun = serde_json::from_slice(&read(&begun)?).wrap_err_with(|| format!("{}", begun.display()))?;
    let own = program_sha256().map_err(|e| eyre!(e))?;
    let result = computation::end(&files, folder, &begun, build_commit(), &own);
    let result = result.and_then(|c| serde_json::to_string_pretty(&c).map_err(|e| e.to_string())).map(|t| t + "\n");
    finish(&folder.join("COMPUTATION.json"), result)
}

/// `groups-join` (module documentation).
///
/// # Errors
///
/// As [`draw_main`].
pub fn join_main(args: &[String]) -> Result<i32> {
    let names = [
        "--run-b", "--verdict-b", "--class-verdict-b", "--class-verdict-b-sha256", "--sample", "--sample-sha256", "--sample-tool-commit",
        "--sample-program-sha256", "--jobs", "--out",
    ];
    let o = options(args, names, &[&RUN_A[..], &PACKS_A, &["--engine-decision"]].concat())?;
    let b = Campaign::load("campaign B", Path::new(&o["--run-b"]), Path::new(&o["--verdict-b"]))?;
    let class_verdict_b = read(Path::new(&o["--class-verdict-b"]))?;
    let sample = read(Path::new(&o["--sample"]))?;
    let decision = o.get("--engine-decision").map(|p| read(Path::new(p))).transpose()?;
    let jobs: usize = o["--jobs"].parse()?;
    let out = Path::new(&o["--out"]);
    let (a, bound_b) = match (BoundA::load(&o, Some(&sha256_hex(&b.rank_table)))?, b.bind()) {
        (Ok(x), Ok(y)) => (x, y),
        (Err(e), _) | (_, Err(e)) => return finish(out, Err(e)),
    };
    let graphs = |class: &str| a.class(class);
    let of_packs = match &a {
        BoundA::Packs { packs, .. } => Some(|class: &str, graphs: &BTreeSet<String>| packs.records(class, graphs)),
        BoundA::Run(..) => None,
    };
    let join = assemble(
        CampaignA {
            bound: a.bound(),
            contents: a.contents(),
            graphs: &graphs,
            records: of_packs.as_ref().map(|records| records as RecordsOf),
        },
        (&bound_b, b.contents()),
        Statements {
            class_verdict_b: &class_verdict_b,
            sample: &sample,
            engine_decision: decision.as_deref(),
            accepted: Accepted {
                class_verdict_b: &o["--class-verdict-b-sha256"],
                sample: &o["--sample-sha256"],
                sample_tool_commit: &o["--sample-tool-commit"],
                sample_program: &o["--sample-program-sha256"],
            },
        },
        build_commit(),
        jobs,
    );
    let (text, other_counts) = match join {
        Ok(j) => (Ok(serde_json::to_string_pretty(&j)? + "\n"), Some(j.sample_other_counts)),
        Err(e) => (Err(e), None),
    };
    let code = finish(out, text)?;
    if let Some(o) = other_counts {
        let line = format!("groups-join: {} pairs of the sample have another count, the list has the sha256 {}", o.number, o.list_sha256);
        say(std::io::stdout(), &line);
    }
    Ok(code)
}

#[cfg(test)]
#[path = "groups_join_tests.rs"]
mod tests;
