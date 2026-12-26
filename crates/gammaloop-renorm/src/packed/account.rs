//! The account of a packed run against the seal of its graphs: every class of the stages that ran is complete, is
//! incomplete, was left out with a reason, or is empty by the generator's answer; a class that is none of these is an
//! error, and so is a complete class with another number of graphs than the seal has.
//!
//! It says what was computed. That a class PASSES, with the answers of the independent checkers and the cuts that close
//! its open graphs, only the gate says ([`super::closing`]).

use std::collections::{BTreeMap, BTreeSet};

use eyre::{Result, eyre};
use serde::{Deserialize, Serialize};

use super::source::Index;
use super::unit::Kind;
use crate::backend::{BarrierContext, BarrierOutcome, PhaseSums};
use crate::fsutil::write_atomic;

pub const ACCOUNT_SCHEMA: &str = "gammaloop-renorm.account/1";

/// The numbers of one stage.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct StageAccount {
    pub sealed_classes: usize,
    pub sealed_graphs: usize,
    /// Classes in which every graph has a value.
    pub complete: usize,
    pub graphs_complete: usize,
    /// Their graphs with a flagged part, which need a proof from outside before the class passes.
    pub graphs_flagged: usize,
    pub incomplete: usize,
    pub left_out: usize,
    pub empty: usize,
}

/// The account of a run.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Account {
    pub schema: String,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    /// Of a run over a cut: the seal and the chunk table its graphs were taken from.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cut_from: Option<[String; 2]>,
    /// The stages that ran.
    pub stages: BTreeMap<String, StageAccount>,
    /// The graphs of the complete classes with a flagged part: class -> graph -> sha256 of its record.
    pub flagged: BTreeMap<String, BTreeMap<String, String>>,
    /// The classes that are not complete or were left out: class -> reasons.
    pub open: BTreeMap<String, Vec<String>>,
    /// The empty classes: class -> the generator's answer.
    pub empty: BTreeMap<String, String>,
    /// The classes of the seal that the index left out.
    pub not_indexed: BTreeSet<String>,
    /// Whether nothing of the stages is left to compute: no class is open or missing in the index.
    pub whole: bool,
}

/// Makes the account of the classes of `stages` from the index, the classes left out when the run was planned, and the
/// phase's sums.
pub fn account(index: &Index, stages: &BTreeSet<String>, left_out: &BTreeMap<String, String>, sums: &PhaseSums) -> Result<Account> {
    let no = |class: &str, why: String| eyre!("REFUSED [Account] class {class}: {why}");
    let mut out = Account {
        schema: ACCOUNT_SCHEMA.to_owned(),
        seal_sha256: index.seal_sha256.clone(),
        chunk_table_sha256: index.chunk_table_sha256.clone(),
        cut_from: index.cut_from.clone(),
        not_indexed: index.not_indexed.clone(),
        ..Account::default()
    };
    for (class, e) in index.classes.iter().filter(|(_, e)| stages.contains(&e.stage)) {
        let s = out.stages.entry(e.stage.clone()).or_default();
        s.sealed_classes += 1;
        s.sealed_graphs += e.graphs;
        match (sums.in_files.get(class), sums.incomplete.get(class), left_out.get(class)) {
            (Some(units), None, None) => {
                let (mut n, mut graphs, mut flagged) = (0, 0, BTreeMap::new());
                for (unit, v) in units {
                    let field = |k: &str| v.get(k).cloned().ok_or_else(|| no(class, format!("unit {unit} has no {k}")));
                    if serde_json::from_value::<Kind>(field("kind")?)? == Kind::Main {
                        n += 1;
                        graphs += serde_json::from_value::<usize>(field("graphs")?)?;
                        flagged.append(&mut serde_json::from_value::<BTreeMap<String, String>>(field("flagged")?)?);
                    }
                }
                if (n, graphs) != (e.units, e.graphs) {
                    return Err(no(class, format!("{n} units with {graphs} graphs, the seal has {} with {}", e.units, e.graphs)));
                }
                s.complete += 1;
                s.graphs_complete += graphs;
                s.graphs_flagged += flagged.len();
                if !flagged.is_empty() {
                    out.flagged.insert(class.clone(), flagged);
                }
            }
            (None, Some(reasons), None) => {
                s.incomplete += 1;
                out.open.insert(class.clone(), reasons.clone());
            }
            (None, None, Some(why)) => {
                s.left_out += 1;
                out.open.insert(class.clone(), vec![format!("left out: {why}")]);
            }
            (a, b, c) => {
                return Err(no(class, format!("complete {}, incomplete {}, left out {}", a.is_some(), b.is_some(), c.is_some())));
            }
        }
    }
    for (class, e) in index.empty.iter().filter(|(_, e)| stages.contains(&e.stage)) {
        if sums.in_files.contains_key(class) || sums.incomplete.contains_key(class) {
            return Err(no(class, "the seal has it without a graph, the run with units".into()));
        }
        let s = out.stages.entry(e.stage.clone()).or_default();
        s.sealed_classes += 1;
        s.empty += 1;
        out.empty.insert(class.clone(), e.zero_reason.clone());
    }
    let known = |c: &String| index.classes.get(c).is_some_and(|e| stages.contains(&e.stage));
    if let Some(c) = sums.in_files.keys().chain(sums.incomplete.keys()).find(|c| !known(c)) {
        return Err(no(c, "the run has it, the seal's stages that ran do not".into()));
    }
    out.whole = out.open.is_empty() && out.not_indexed.is_empty();
    Ok(out)
}

/// The files of a barrier over packs, below its folder: `computed_classes.tsv` (every pack of the complete classes, by its
/// sha256; what may be summed is the gate's `passed_packs.tsv`) and `account.json`. The packs' bytes are the gate's to
/// read; here each must be there. Of a run over a part of the units ([`super::unit::part_of`]) there is no account, and
/// `computed_part.tsv` holds the packs of the classes of which every unit of the part is good.
pub fn close(ctx: &BarrierContext, account: Option<&Account>) -> Result<BarrierOutcome> {
    let (mut there, mut table) = (true, "class\tunit\tkind\tpack\tsha256\n".to_owned());
    for (class, units) in &ctx.sums.in_files {
        for (unit, v) in units {
            let text = |k: &str| v[k].as_str().ok_or_else(|| eyre!("unit {unit} names no {k}"));
            let (kind, path, sha256) = (text("kind")?, text("path")?, text("sha256")?);
            there &= ctx.run_dir.join(path).is_file();
            table.push_str(&format!("{class}\t{unit}\t{kind}\t{path}\t{sha256}\n"));
        }
    }
    let name = if account.is_some() { "computed_classes" } else { "computed_part" };
    let mut outputs = BTreeMap::from([(name.to_owned(), ctx.out_dir.join(format!("{name}.tsv")))]);
    write_atomic(&outputs[name], table.as_bytes())?;
    if let Some(a) = account {
        let sum = ctx.out_dir.join("account.json");
        write_atomic(&sum, (serde_json::to_string_pretty(a)? + "\n").as_bytes())?;
        outputs.insert("account".to_owned(), sum);
    }
    Ok(BarrierOutcome {
        outputs,
        checks: BTreeMap::from([("every_named_pack_is_there".to_owned(), there)]),
        notes: account.map_or_else(|| BTreeMap::from([("part".to_owned(), "a part of the units: no account".to_owned())]), Account::notes),
    })
}

impl Account {
    /// One line per stage, for a barrier's notes.
    pub fn notes(&self) -> BTreeMap<String, String> {
        let mut out = BTreeMap::from([
            ("seal_sha256".to_owned(), self.seal_sha256.clone()),
            ("chunk_table_sha256".to_owned(), self.chunk_table_sha256.clone()),
            ("whole".to_owned(), self.whole.to_string()),
            ("not_indexed".to_owned(), self.not_indexed.len().to_string()),
        ]);
        if let Some([seal, chunks]) = &self.cut_from {
            out.insert("cut_from".to_owned(), format!("seal {seal}, chunk table {chunks}"));
        }
        for (stage, s) in &self.stages {
            let line = format!(
                "{} classes and {} graphs sealed; {} complete with {} graphs, {} of them flagged, {} incomplete, {} left out, {} empty",
                s.sealed_classes, s.sealed_graphs, s.complete, s.graphs_complete, s.graphs_flagged, s.incomplete, s.left_out, s.empty
            );
            out.insert(format!("stage_{stage}"), line);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use serde_json::{Value, json};

    use super::*;
    use crate::packed::source::{ClassEntry, EmptyClass, ExternalSpace};

    fn index() -> Index {
        let class = |name: &str, stage: &str, graphs, units| {
            let e = ClassEntry {
                class: name.into(),
                stage: stage.into(),
                legs: 2,
                ghost_number: 0,
                external_space: ExternalSpace::DDimensional,
                model_sha256: "m".into(),
                graphs,
                units,
                chunks_sha256: String::new(),
                manifest_sha256: String::new(),
            };
            (name.to_owned(), e)
        };
        let none = EmptyClass { class: "E".into(), stage: "1".into(), legs: 2, ghost_number: 0, zero_reason: "NO graph".into() };
        Index {
            root: PathBuf::new(),
            seal_sha256: "s".into(),
            chunk_table_sha256: "t".into(),
            cut_from: None,
            classes: BTreeMap::from([class("A", "1", 5, 2), class("B", "1", 3, 1), class("C", "2a", 1, 1)]),
            empty: BTreeMap::from([("E".to_owned(), none)]),
            not_indexed: BTreeSet::new(),
            units: BTreeMap::new(),
        }
    }

    fn unit(id: &str, kind: &str, graphs: usize, flagged: &[&str]) -> (String, Value) {
        let flagged: BTreeMap<&str, &str> = flagged.iter().map(|g| (*g, "sha")).collect();
        (id.to_owned(), json!({"kind": kind, "graphs": graphs, "flagged": flagged}))
    }

    #[test]
    fn every_sealed_class_of_the_stages_has_one_place_and_its_number() {
        let (index, stages) = (index(), BTreeSet::from(["1".to_owned()]));
        let a = vec![unit("A#0", "main", 3, &[]), unit("A#1", "main", 2, &[]), unit("A#control0", "control", 1, &[])];
        let b = |flagged: &[&str]| vec![unit("B#0", "main", 3, flagged)];
        let sums = |b| PhaseSums { in_files: BTreeMap::from([("A".to_owned(), a.clone()), ("B".to_owned(), b)]), ..PhaseSums::default() };
        let none = BTreeMap::new();
        let x = account(&index, &stages, &none, &sums(b(&[]))).unwrap();
        let s = &x.stages["1"];
        assert_eq!((s.sealed_classes, s.sealed_graphs, s.complete, s.graphs_complete, s.empty), (3, 8, 2, 8, 1));
        assert!(x.whole && x.stages.len() == 1 && x.empty["E"].contains("NO graph") && (x.seal_sha256.as_str(), x.chunk_table_sha256.as_str()) == ("s", "t"));
        // a flagged graph is computed, and named
        let x = account(&index, &stages, &none, &sums(b(&["g"]))).unwrap();
        assert!(x.whole && (x.stages["1"].complete, x.stages["1"].graphs_flagged) == (2, 1) && x.flagged["B"].contains_key("g"));
        // a class incomplete, and one left out
        let mut open = sums(b(&[]));
        open.in_files.remove("A");
        open.incomplete.insert("A".into(), vec!["A#1: no result".into()]);
        assert_eq!(account(&index, &stages, &none, &open).unwrap().open["A"], ["A#1: no result"]);
        open.incomplete.clear();
        assert!(account(&index, &stages, &none, &open).unwrap_err().to_string().contains("class A: complete false"));
        let left = BTreeMap::from([("A".to_owned(), "not selected".to_owned())]);
        assert!(!account(&index, &stages, &left, &open).unwrap().whole);
        // a unit too few, a graph too few, a class of another stage
        for bad in [vec![a[0].clone()], vec![a[0].clone(), unit("A#1", "main", 1, &[])]] {
            let mut s = sums(b(&[]));
            s.in_files.insert("A".into(), bad);
            assert!(account(&index, &stages, &none, &s).unwrap_err().to_string().contains("the seal has 2 with 5"));
        }
        let mut s = sums(b(&[]));
        s.in_files.insert("C".into(), b(&[]));
        assert!(account(&index, &stages, &none, &s).unwrap_err().to_string().contains("class C"));
    }
}
