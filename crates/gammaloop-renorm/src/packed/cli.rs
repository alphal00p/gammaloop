//! `packed <index|cut|attempts|freeze|reconcile|show|unpack>`: the inputs of a packed run and a look into its packs.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use clap::Subcommand;
use eyre::{Result, eyre};

use super::container::Pack;
use super::cut::cut;
use super::reconcile::{Given, StoreList, reconcile, write};
use super::seal::SealInput;
use super::source::{Index, build_index};
use super::take::Attempts;
use super::unit::RECEIPTS_FILE;
use crate::fsutil::{create_exclusive, sha256_hex};

#[derive(Debug, Subcommand)]
pub enum PackedCmd {
    /// Read every frame of ROOT/graphs once, compare every class with the generator's seal, and write
    /// ROOT/packed_index.jsonl and ROOT/ids.
    Index {
        #[arg(long)]
        root: PathBuf,
        #[command(flatten)]
        seal: SealInput,
        /// Only these classes; the index names the others as not indexed (default: every class of the seal).
        #[arg(long)]
        only: Vec<String>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Cut named graphs out of sealed folders into OUT, in the same form and with a seal of their own that names the one
    /// they were taken from.
    Cut {
        /// The sealed folders, one per class.
        #[arg(long)]
        tree: PathBuf,
        #[command(flatten)]
        seal: SealInput,
        /// A file with one graph id per line.
        #[arg(long)]
        ids: PathBuf,
        /// Graphs per unit.
        #[arg(long, default_value_t = 256)]
        per_unit: usize,
        #[arg(long)]
        out: PathBuf,
    },
    /// Read every archive a cluster left in a store and compare it with its kit and with the sealed chunks; print what is
    /// there as JSON, with the flags of the records per class ([`super::flags`]): exit 2 if an archive is refused or a
    /// record stops its class. Nothing else of the records is judged: that is the run's.
    Attempts {
        /// The run input `attempts`: a file {store, kit, sealed_sha256}.
        #[arg(long)]
        input: PathBuf,
        /// The index of all the sealed chunks.
        #[arg(long)]
        index: PathBuf,
        /// A run made from this store: print only in which archives the store and its packs differ (exit 2 if in any).
        #[arg(long)]
        run: Option<PathBuf>,
        /// A new file for the graphs that need a second value ([`super::second_value`]), one id per line: the run input
        /// `compute_again`.
        #[arg(long, conflicts_with = "run")]
        again: Option<PathBuf>,
        /// A new folder for the records with retained groups, one file per class: what the second decider is given.
        #[arg(long, conflicts_with = "run")]
        with_groups: Option<PathBuf>,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Write the list of the archives in STORE/out/<kit>/ from their bytes into the new file OUT ([`super::reconcile`]).
    Freeze {
        #[arg(long)]
        store: PathBuf,
        /// The sha256 of the kit's file SEALED.
        #[arg(long)]
        kit_sha256: String,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Compare the frozen list of a cluster's archives with exactly the packs a gate let pass, in the scope named here, and
    /// write the new folder OUT with reconciliation.json: exit 0 complete, 2 with exceptions, 3 without one over some classes
    /// of the stages only, 1 refused (no folder).
    Reconcile {
        #[arg(long)]
        list: PathBuf,
        #[arg(long)]
        list_sha256: String,
        /// The gate's verdict.json, in its folder.
        #[arg(long)]
        verdict: PathBuf,
        #[arg(long)]
        verdict_sha256: String,
        /// The packed index of the run.
        #[arg(long)]
        index: PathBuf,
        #[arg(long)]
        kit_sha256: String,
        #[arg(long)]
        plan_sha256: String,
        #[arg(long)]
        seal_sha256: String,
        #[arg(long, value_delimiter = ',', required = true)]
        stages: Vec<String>,
        /// The classes, by name: every one is in the stages and passed the gate.
        #[arg(long, value_delimiter = ',', required = true)]
        classes: Vec<String>,
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value_t = 8)]
        threads: usize,
    },
    /// Verify packs and print the index of each as one line of JSON (exit 2 if one is refused).
    Show {
        #[arg(required = true)]
        pack: Vec<PathBuf>,
    },
    /// Verify a pack and write its members and, per graph with a record, `graphs/<id>/records.jsonl` and
    /// `records.jsonl.journal` into the new folder OUT.
    Unpack {
        pack: PathBuf,
        #[arg(long)]
        out: PathBuf,
    },
}

pub fn run(cmd: PackedCmd) -> Result<i32> {
    match cmd {
        PackedCmd::Index { root, seal, only, threads } => {
            let only = (!only.is_empty()).then(|| only.into_iter().collect());
            let index: Index = build_index(&root, &seal, only.as_ref(), threads)?;
            let graphs: usize = index.classes.values().map(|c| c.graphs).sum();
            let units: usize = index.classes.values().map(|c| c.units).sum();
            println!(
                "seal {}, chunk table {}: {} classes with {units} units and {graphs} graphs, {} empty, {} not indexed {:?}",
                index.seal_sha256,
                index.chunk_table_sha256,
                index.classes.len(),
                index.empty.len(),
                index.not_indexed.len(),
                index.not_indexed
            );
        }
        PackedCmd::Cut { tree, seal, ids, per_unit, out } => {
            std::fs::create_dir(&out).map_err(|e| eyre!("the new folder {}: {e}", out.display()))?;
            let text = std::fs::read_to_string(&ids)?;
            let names: BTreeSet<String> = text.lines().map(str::to_owned).collect();
            if names.len() != text.lines().count() {
                return Err(eyre!("{}: a graph twice", ids.display()));
            }
            let own = cut(&tree, &seal, &names, per_unit, &out)?;
            println!("{} graphs", names.len());
            for (sha256, path) in [(&own.sha256, &own.path), (&own.chunks_sha256, &own.chunks)] {
                println!("{sha256}  {}", path.display());
            }
        }
        PackedCmd::Attempts { input, index, run, again, with_groups, threads } => {
            let index = Index::read(&index)?;
            let attempts = Attempts::open(&input, &index)?;
            let (found, bad) = match run {
                Some(run) => (attempts.unread(&index, &run, threads)?, vec!["/differ"]),
                None => {
                    if let Some(dir) = &with_groups {
                        std::fs::create_dir(dir).map_err(|e| eyre!("the new folder {}: {e}", dir.display()))?;
                    }
                    (attempts.survey(&index, with_groups.as_deref(), threads)?, vec!["/found/refused", "/found/class_stops"])
                }
            };
            println!("{}", serde_json::to_string_pretty(&found)?);
            if let Some(path) = again {
                let ids: BTreeMap<String, String> = serde_json::from_value(found["found"]["compute_again"].clone())?;
                if !create_exclusive(&path, ids.keys().map(|g| format!("{g}\n")).collect::<String>().as_bytes())? {
                    return Err(eyre!("{} exists", path.display()));
                }
            }
            let none = |list: &&str| found.pointer(list).and_then(|b| b.as_array()).is_some_and(Vec::is_empty);
            return Ok(if bad.iter().all(none) { 0 } else { 2 });
        }
        PackedCmd::Freeze { store, kit_sha256, out, threads } => {
            let list = StoreList::freeze(&store, &kit_sha256, threads)?;
            let text = list.text();
            if !create_exclusive(&out, text.as_bytes())? {
                return Err(eyre!("{} exists", out.display()));
            }
            println!("{} archives, sha256 {}", list.archives.len(), sha256_hex(text.as_bytes()));
        }
        PackedCmd::Reconcile { list, list_sha256, verdict, verdict_sha256, index, kit_sha256, plan_sha256, seal_sha256, stages, classes, out, threads } => {
            let given = Given { list: (&list, &list_sha256), verdict: (&verdict, &verdict_sha256), index: &index };
            let doc = reconcile(&given, [&kit_sha256, &plan_sha256, &seal_sha256], &stages, &classes, threads)?;
            write(&out, &doc)?;
            println!("{}", serde_json::to_string_pretty(&doc)?);
            let is = match (doc.complete, doc.partial) {
                (true, _) => "complete".to_owned(),
                (false, true) => format!("partial, not complete: {} classes of the stages are left out; {} exceptions", doc.omitted.len(), doc.exceptions.len()),
                (false, false) => format!("not complete, {} exceptions", doc.exceptions.len()),
            };
            println!("{is}, with {} graphs from the supplement", doc.from_supplement);
            return Ok(if doc.complete { 0 } else if doc.exceptions.is_empty() { 3 } else { 2 });
        }
        PackedCmd::Show { pack } => {
            let mut rc = 0;
            for p in &pack {
                match Pack::read(p) {
                    Ok(x) => println!("{}", serde_json::json!({"path": p, "sha256": x.sha256, "bytes": x.len, "index": x.index})),
                    Err(e) => {
                        eprintln!("{e:#}");
                        rc = 2;
                    }
                }
            }
            return Ok(rc);
        }
        PackedCmd::Unpack { pack, out } => {
            let x = Pack::read(&pack)?;
            std::fs::create_dir(&out).map_err(|e| eyre!("the new folder {}: {e}", out.display()))?;
            unpack(&x, &out)?;
        }
    }
    Ok(0)
}

/// Writes the members and the graphs' own files of a verified pack into `out`.
pub fn unpack(pack: &Pack, out: &Path) -> Result<()> {
    std::fs::write(out.join("index.json"), serde_json::to_string_pretty(&pack.index)? + "\n")?;
    for m in &pack.index.members {
        std::fs::write(out.join(&m.name), pack.member(&m.name))?;
    }
    for g in &pack.index.graphs {
        let dir = out.join("graphs").join(&g.id);
        for (member, file, span) in [
            ("records", "records.jsonl", g.records),
            ("journals", "records.jsonl.journal", g.journal),
            ("receipts", RECEIPTS_FILE, g.receipts),
        ] {
            let Some(span) = span else { continue };
            std::fs::create_dir_all(&dir)?;
            std::fs::write(dir.join(file), pack.span(member, span)?)?;
        }
    }
    Ok(())
}
