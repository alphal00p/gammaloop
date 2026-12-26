//! The final reconciliation: the archives a cluster left, as they lay there when its last job had ended, against exactly
//! the packs a gate let pass.
//!
//! The list of the archives ([`StoreList`]) is made on the cluster from the bytes, after the last transfer, and never
//! changed again; `packed freeze` makes the same of a store at home. It has every archive below `out/<kit>/`, also one
//! without a side file and one of a job that ended early:
//!
//! ```text
//! #g5job.archives/1
//! #kit TAB <sha256 of SEALED>
//! #utc TAB <YYYY-MM-DDTHH:MM:SSZ>
//! #archive TAB bytes TAB sha256
//! <class>/<name>.tar.zst TAB <bytes> TAB <sha256>
//! #end TAB <number of archives>
//! ```
//!
//! sorted by the first column as bytes, each archive once and at least one, every line with its end.
//!
//! [`reconcile`] takes that list, the verdict of a gate and the scope its caller names: kit, plan, seal, stages and
//! classes. In the scope every class is one the gate let pass, with a pack for every chunk of the seal, and the archives
//! its packs were read from are those of the list, by name, size and sha256, each in one pack and none left over. Every
//! pack the gate let pass in the scope is read here and has the digest the gate gave it, those of the cuts too: a cut is
//! computed here and names no archive, or it is read from archives, and then from those of the list as well. What differs
//! is a sentence among the exceptions; of a scope that is empty, unknown or only partly judged there is no reconciliation
//! at all.
//!
//! It is complete only without an exception and over every class of its stages that has graphs. One over some of them is
//! partial: it says so and names the others with what the gate says of them.
//!
//! The graphs to which the archives give no value are counted apart, by class and in all: those that are open in the run's
//! own packs, which must be, each by its name, those the verdict says a cut closed ([`super::supplement`]).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use serde::{Deserialize, Serialize};
use serde_json::Value;

use super::container::Pack;
use super::gate::{GATE_SCHEMA, Verdict};
use super::source::{Index, parallel};
use super::take::{ATTEMPTS_INPUT, is_sha256};
use super::unit::INDEX_INPUT;
use crate::fsutil::{create_exclusive, sha256_file, sha256_hex, utc_stamp};

pub const RECONCILIATION_SCHEMA: &str = "gammaloop-renorm.reconciliation/3";
const LIST_FORMAT: &str = "#g5job.archives/1";
const LIST_COLUMNS: &str = "#archive\tbytes\tsha256";
const ARCHIVE: &str = ".tar.zst";
/// The columns of the gate's table of passed packs ([`mod@super::gate`]).
const PASSED: &str = "class\trun\tunit\tpack\tsha256\tvalues_of";

fn no(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// An archive's size and the sha256 of its bytes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Bytes {
    pub bytes: u64,
    pub sha256: String,
}

/// The archives of a store, by `<class>/<name>`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StoreList {
    pub kit_sha256: String,
    pub utc: String,
    pub archives: BTreeMap<String, Bytes>,
}

fn class_of(archive: &str) -> &str {
    archive.split_once('/').map_or("", |(class, _)| class)
}

impl StoreList {
    /// The list as a file.
    #[must_use]
    pub fn text(&self) -> String {
        let rows: String = self.archives.iter().map(|(name, a)| format!("{name}\t{}\t{}\n", a.bytes, a.sha256)).collect();
        format!("{LIST_FORMAT}\n#kit\t{}\n#utc\t{}\n{LIST_COLUMNS}\n{rows}#end\t{}\n", self.kit_sha256, self.utc, self.archives.len())
    }

    /// Reads the form of [`StoreList::text`] and nothing else.
    ///
    /// # Errors
    ///
    /// The first line that is not of the form.
    pub fn of(text: &str) -> Result<StoreList> {
        let bad = |what: String| no("StoreList", what);
        let body = text.strip_suffix('\n').ok_or_else(|| bad("its last line has no end".into()))?;
        let lines: Vec<&str> = body.split('\n').collect();
        let [format, kit, utc, columns, rows @ .., end] = &lines[..] else { return Err(bad(format!("{} lines", lines.len()))) };
        let field = |line: &str, name: &str| {
            let value = line.strip_prefix(name).and_then(|l| l.strip_prefix('\t')).filter(|v| !v.is_empty() && !v.contains('\t'));
            value.map(str::to_owned).ok_or_else(|| bad(format!("{line:?} is no line {name}")))
        };
        if (*format, *columns) != (LIST_FORMAT, LIST_COLUMNS) {
            return Err(bad(format!("the form {format:?} with {columns:?}, not {LIST_FORMAT:?} with {LIST_COLUMNS:?}")));
        }
        let (kit_sha256, utc, announced) = (field(kit, "#kit")?, field(utc, "#utc")?, field(end, "#end")?);
        if !is_sha256(&kit_sha256) || announced != rows.len().to_string() || rows.is_empty() {
            return Err(bad(format!("the kit {kit_sha256:?}, {} archives and {announced} announced", rows.len())));
        }
        let mut archives: BTreeMap<String, Bytes> = BTreeMap::new();
        for line in rows {
            let [name, bytes, sha256] = line.split('\t').collect::<Vec<_>>()[..] else { return Err(bad(format!("{line:?}"))) };
            let parts: Vec<&str> = name.split('/').collect();
            let named = matches!(parts[..], [class, file] if !class.is_empty() && !file.starts_with('.') && file.len() > ARCHIVE.len() && file.ends_with(ARCHIVE));
            let size = bytes.parse::<u64>().ok().filter(|n| n.to_string() == bytes);
            let (true, true, Some(bytes)) = (named, is_sha256(sha256), size) else { return Err(bad(format!("no archive: {line:?}"))) };
            if archives.last_key_value().is_some_and(|(last, _)| last.as_str() >= name) {
                return Err(bad(format!("{name} is not behind the archive before it")));
            }
            archives.insert(name.to_owned(), Bytes { bytes, sha256: sha256.to_owned() });
        }
        Ok(StoreList { kit_sha256, utc, archives })
    }

    /// The list of the store whose archives lie in `store/out/<the first 16 of the kit>/<class>/`, from their bytes.
    ///
    /// # Errors
    ///
    /// A store without that folder or without an archive; a file that cannot be read.
    pub fn freeze(store: &Path, kit_sha256: &str, threads: usize) -> Result<StoreList> {
        if !is_sha256(kit_sha256) {
            return Err(no("StoreList", format!("the kit {kit_sha256:?}")));
        }
        let root = store.join("out").join(&kit_sha256[..16]);
        let mut found: Vec<(String, PathBuf)> = Vec::new();
        for class in std::fs::read_dir(&root).wrap_err_with(|| root.display().to_string())? {
            let dir = class?.path();
            for file in if dir.is_dir() { Some(std::fs::read_dir(&dir)?) } else { None }.into_iter().flatten() {
                let path = file?.path();
                let name = path.strip_prefix(&root)?.to_str().ok_or_else(|| eyre!("a file name that is not UTF-8: {}", path.display()))?;
                if name.ends_with(ARCHIVE) && !name.contains("/.") {
                    found.push((name.to_owned(), path.clone()));
                }
            }
        }
        if found.is_empty() {
            return Err(no("StoreList", format!("no archive below {}", root.display())));
        }
        let measured = parallel(&found, threads, |(name, path)| Ok((name.clone(), Bytes { bytes: std::fs::metadata(path)?.len(), sha256: sha256_file(path)? })))?;
        Ok(StoreList { kit_sha256: kit_sha256.to_owned(), utc: utc_stamp(), archives: measured.into_iter().collect() })
    }
}

/// What a reconciliation is asked about: everything in it is named by its caller.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Scope {
    pub kit_sha256: String,
    pub seal_sha256: String,
    pub chunk_table_sha256: String,
    pub plan_sha256: String,
    pub stages: Vec<String>,
    pub classes: Vec<String>,
}

/// What is counted of a class: the seal's graphs, the packs the gate let pass (those of cuts too), and the archives its
/// packs were read from.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct ClassCount {
    pub graphs: usize,
    pub packs: usize,
    pub archives: usize,
    /// Of the graphs those without a value in the archives, which come from the supplement.
    pub from_supplement: usize,
}

/// The archives of the list in no class of the scope.
#[derive(Debug, Clone, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(deny_unknown_fields)]
pub struct Outside {
    pub archives: usize,
    pub classes: Vec<String>,
}

/// The document of a reconciliation, `reconciliation.json`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Reconciliation {
    pub schema: String,
    pub utc: String,
    pub program_sha256: String,
    /// The gate's `verdict.json` and its table of passed packs.
    pub verdict_sha256: String,
    pub passed_packs_sha256: String,
    pub store_list_sha256: String,
    pub scope: Scope,
    pub classes: BTreeMap<String, ClassCount>,
    pub outside: Outside,
    /// Not every class of the stages is in the scope; the others with their state for the gate.
    pub partial: bool,
    pub omitted: BTreeMap<String, String>,
    /// The sum of [`ClassCount::from_supplement`], and the sha256 of the supplement the gate was given.
    pub from_supplement: usize,
    #[serde(deserialize_with = "Option::deserialize")]
    pub supplement_sha256: Option<String>,
    /// One sentence for each difference.
    pub exceptions: Vec<String>,
    /// There is no exception, and it is not partial.
    pub complete: bool,
}

/// What [`reconcile`] is given: each file with the sha256 its caller names.
#[derive(Debug, Clone)]
pub struct Given<'a> {
    pub list: (&'a Path, &'a str),
    /// The gate's `verdict.json`, in its folder.
    pub verdict: (&'a Path, &'a str),
    /// The packed index of the run.
    pub index: &'a Path,
}

/// A pack the gate let pass.
struct Passed {
    class: String,
    run: PathBuf,
    pack: String,
    sha256: String,
}

fn passed_packs(text: &str) -> Result<Vec<Passed>> {
    let bad = |line: &str| no("PassedPacks", format!("{line:?}"));
    let body = text.strip_suffix('\n').ok_or_else(|| bad("its last line has no end"))?;
    let mut lines = body.split('\n');
    if lines.next() != Some(PASSED) {
        return Err(bad("another head line"));
    }
    let of = |line: &str| match line.split('\t').collect::<Vec<_>>()[..] {
        [class, run, _, pack, sha256, _] => Ok(Passed { class: class.into(), run: run.into(), pack: pack.into(), sha256: sha256.into() }),
        _ => Err(bad(line)),
    };
    lines.map(of).collect()
}

/// The archives one pack was read from and those it could not use, with the reason.
struct Read {
    archives: Vec<(String, Bytes)>,
    not_complete: Vec<String>,
    /// The graphs without a value.
    open: Vec<String>,
}

/// What the pack `p` says of its archives, which must be of the kit and the seal of the scope; `None`: it was computed
/// here. `archived`: its run takes its units from archives.
fn read_from(p: &Passed, archived: bool, scope: &Scope) -> Result<Option<Read>> {
    let path = p.run.join(&p.pack);
    let pack = Pack::read(&path)?;
    let at = path.display();
    if pack.sha256 != p.sha256 {
        return Err(no("PackChanged", format!("{at} has the sha256 {}, the gate judged {}", pack.sha256, p.sha256)));
    }
    let usage: Value = serde_json::from_slice(pack.member("usage")).wrap_err_with(|| format!("the member usage of {at}"))?;
    let source = &usage[ATTEMPTS_INPUT];
    let said = |k: &str| source[k].as_str().unwrap_or("nothing");
    if source.is_null() == archived {
        let made = |archived: bool| if archived { "read from archives" } else { "computed here" };
        return Err(no("OtherSource", format!("{at} was {}, the units of its run are {}", made(!archived), made(archived))));
    }
    if !archived {
        return Ok(None);
    }
    for (k, must) in [("kit_sha256", &scope.kit_sha256), ("seal_sha256", &scope.seal_sha256), ("chunk_table_sha256", &scope.chunk_table_sha256)] {
        if said(k) != must {
            return Err(no("OtherScope", format!("{at} has the {k} {}, the scope {must}", said(k))));
        }
    }
    let of = |a: &Value| -> Option<(String, Bytes)> {
        Some((format!("{}/{}", p.class, a["name"].as_str()?), Bytes { bytes: a["bytes"].as_u64()?, sha256: a["sha256"].as_str()?.to_owned() }))
    };
    let no_list = || no("NoAttempts", format!("{at} does not name its archives"));
    let archives = source["archives"].as_array().ok_or_else(no_list)?.iter().map(|a| of(a).ok_or_else(no_list)).collect::<Result<_>>()?;
    let not_complete = source["not_complete"].as_array().ok_or_else(no_list)?;
    let not_complete = not_complete.iter().map(|a| a.as_str().map(|a| format!("{}/{a}", p.class)).ok_or_else(no_list)).collect::<Result<_>>()?;
    let open = pack.open_graphs().map(|g| g.id.clone()).collect();
    Ok(Some(Read { archives, not_complete, open }))
}

/// Compares the frozen list with the packs the gate let pass, in the scope of the kit, plan and seal `kit`, `plan` and
/// `seal`, the stages `stages` and the classes `classes`.
///
/// # Errors
///
/// A file that is not the one named; a list or a verdict of something else; a scope without a stage or a class, with one
/// twice or one the seal has not, with a class of another stage, or with one the gate did not let pass as a whole.
pub fn reconcile(given: &Given, [kit, plan, seal]: [&str; 3], stages: &[String], classes: &[String], threads: usize) -> Result<Reconciliation> {
    let bytes = |(path, sha256): (&Path, &str)| -> Result<String> {
        let bytes = std::fs::read(path).wrap_err_with(|| format!("reading {}", path.display()))?;
        let is = sha256_hex(&bytes);
        if is != sha256 {
            return Err(no("OtherFile", format!("{} has the sha256 {is}, not {sha256}", path.display())));
        }
        String::from_utf8(bytes).wrap_err_with(|| path.display().to_string())
    };
    let list = StoreList::of(&bytes(given.list)?)?;
    let verdict: Verdict = serde_json::from_str(&bytes(given.verdict)?).wrap_err("the gate's verdict")?;
    if verdict.schema != GATE_SCHEMA {
        return Err(no("OtherFile", format!("a verdict of the form {}, not {GATE_SCHEMA}", verdict.schema)));
    }
    let run = verdict.runs.first().ok_or_else(|| no("OtherFile", "a verdict on no run"))?;
    let input = |name: &str| run.inputs.get(name).map_or("none", String::as_str);
    for (what, is, must) in [
        ("kit of the list", list.kit_sha256.as_str(), kit),
        ("plan of the run", input("plan"), plan),
        ("seal of the run", &run.seal_sha256, seal),
        ("index of the run", input(INDEX_INPUT), &sha256_file(given.index)?),
    ] {
        if is != must {
            return Err(no("OtherScope", format!("the {what} is {is}, not {must}")));
        }
    }
    if let Some([from, _]) = &run.cut_from {
        return Err(no("OtherScope", format!("the run is over a cut of the seal {from}")));
    }
    let index = Index::read(given.index)?;
    let once = |names: &[String]| !names.is_empty() && names.iter().collect::<BTreeSet<_>>().len() == names.len();
    if !once(stages) || !once(classes) {
        return Err(no("Scope", format!("{} stages and {} classes: none, or one twice", stages.len(), classes.len())));
    }
    let of_stage = |s: &String| index.classes.values().any(|c| c.stage == *s);
    if let Some(s) = stages.iter().find(|s| !of_stage(s)) {
        return Err(no("Scope", format!("the seal has no class with graphs in the stage {s:?}")));
    }
    let name = if verdict.trial.is_some() { "passed_packs_of_a_trial.tsv" } else { "passed_packs.tsv" };
    let passed_sha256 = verdict.files.get(name).ok_or_else(|| no("OtherFile", format!("the verdict names no {name}")))?;
    let passed = passed_packs(&bytes((&given.verdict.0.with_file_name(name), passed_sha256))?)?;
    let scope = Scope {
        kit_sha256: kit.to_owned(),
        seal_sha256: seal.to_owned(),
        chunk_table_sha256: run.chunk_table_sha256.clone(),
        plan_sha256: plan.to_owned(),
        stages: stages.to_vec(),
        classes: classes.iter().cloned().collect::<BTreeSet<_>>().into_iter().collect(),
    };
    let mut count: BTreeMap<String, ClassCount> = BTreeMap::new();
    for class in &scope.classes {
        let entry = index.classes.get(class).ok_or_else(|| no("Scope", format!("the seal has no class {class} with graphs")))?;
        if !stages.contains(&entry.stage) {
            return Err(no("Scope", format!("{class} is of the stage {}", entry.stage)));
        }
        let packs: Vec<&Passed> = passed.iter().filter(|p| p.class == *class).collect();
        let own: BTreeSet<&String> = packs.iter().filter(|p| p.run == run.run).map(|p| &p.pack).collect();
        if own.len() != entry.units {
            return Err(no("Scope", format!("the gate let {} packs of {class} pass, the seal has {} chunks", own.len(), entry.units)));
        }
        count.insert(class.clone(), ClassCount { graphs: entry.graphs, packs: packs.len(), ..ClassCount::default() });
    }
    if !run.inputs.contains_key(ATTEMPTS_INPUT) {
        return Err(no("NoAttempts", "the run does not take its units from archives"));
    }
    // every class of the stages with graphs that is not in the scope
    let passes: BTreeSet<&String> = passed.iter().map(|p| &p.class).collect();
    let state = |class: &String| match verdict.not_passed.get(class) {
        Some(n) => format!("not passed, {n} reasons"),
        None if passes.contains(class) => "passed".to_owned(),
        None => "not judged".to_owned(),
    };
    let of_the_stages = index.classes.iter().filter(|(c, entry)| stages.contains(&entry.stage) && !count.contains_key(*c));
    let mut omitted: BTreeMap<String, String> = of_the_stages.map(|(c, _)| (c.clone(), state(c))).collect();
    omitted.extend(index.not_indexed.iter().map(|c| (c.clone(), "left out when the index was built".to_owned())));

    let mut packs: Vec<(&Passed, bool, bool)> = Vec::new();
    for p in passed.iter().filter(|p| count.contains_key(&p.class)) {
        let of = verdict.runs.iter().position(|r| r.run == p.run).ok_or_else(|| no("PassedPacks", format!("{} is no run of the verdict", p.run.display())))?;
        packs.push((p, of == 0, verdict.runs[of].inputs.contains_key(ATTEMPTS_INPUT)));
    }
    let read = parallel(&packs, threads, |(p, _, archived)| read_from(p, *archived, &scope))?;

    let mut exceptions: Vec<String> = verdict.trial.iter().map(|why| format!("The gate's verdict is on a trial: {why}.")).collect();
    let named = verdict.supplement.iter().flat_map(|s| &s.graphs).filter(|g| count.contains_key(&g.class));
    let mut named: BTreeSet<&String> = named.map(|g| &g.graph).collect();
    let mut in_packs: BTreeMap<&String, (&Bytes, &str)> = BTreeMap::new();
    let mut not_complete: BTreeMap<&str, &str> = BTreeMap::new();
    for ((p, own, _), r) in packs.iter().zip(&read) {
        let Some(r) = r else { continue };
        if !own {
            // the archives of a cut are among those of the run's units
            exceptions.extend(r.archives.iter().filter(|(name, a)| list.archives.get(name) != Some(a)).map(|(name, a)| {
                format!("The archive {name} of {} bytes and sha256 {}, from which {} of {} was read, is not in the list.", a.bytes, a.sha256, p.pack, p.run.display())
            }));
            continue;
        }
        for (name, a) in &r.archives {
            count.get_mut(&p.class).expect("a class of the scope").archives += 1;
            if let Some((_, other)) = in_packs.insert(name, (a, &p.pack)) {
                exceptions.push(format!("The archive {name} was read for {other} and for {}.", p.pack));
            }
        }
        not_complete.extend(r.not_complete.iter().filter_map(|a| a.split_once(": ")));
        for id in &r.open {
            count.get_mut(&p.class).expect("a class of the scope").from_supplement += 1;
            if !named.remove(id) {
                exceptions.push(format!("The graph {id} has no value in {}, and the verdict names none from the supplement.", p.pack));
            }
        }
    }
    exceptions.extend(named.iter().map(|id| format!("The verdict names a value of {id} from the supplement, and the graph is not open in the run.")));
    let mut outside = Outside::default();
    let mut others: BTreeSet<&str> = BTreeSet::new();
    for (name, a) in &list.archives {
        if !count.contains_key(class_of(name)) {
            outside.archives += 1;
            others.insert(class_of(name));
            continue;
        }
        match (in_packs.remove(name), not_complete.get(name.as_str())) {
            (Some((b, _)), _) if a == b => {}
            (Some((b, pack)), _) => exceptions.push(format!(
                "The archive {name} has {} bytes of sha256 {} in the list, and {pack} was read from {} bytes of sha256 {}.", a.bytes, a.sha256, b.bytes, b.sha256
            )),
            (None, Some(why)) => exceptions.push(format!("The archive {name} is in the list and no pack was read from it: {why}.")),
            (None, None) => exceptions.push(format!("The archive {name} is in the list and no pack knows it.")),
        }
    }
    exceptions.extend(in_packs.iter().map(|(name, (_, pack))| format!("The archive {name} is not in the list, and {pack} was read from it.")));
    outside.classes = others.into_iter().map(str::to_owned).collect();
    Ok(Reconciliation {
        schema: RECONCILIATION_SCHEMA.to_owned(),
        utc: utc_stamp(),
        program_sha256: sha256_file(Path::new("/proc/self/exe"))?,
        verdict_sha256: given.verdict.1.to_owned(),
        passed_packs_sha256: passed_sha256.clone(),
        store_list_sha256: given.list.1.to_owned(),
        scope,
        from_supplement: count.values().map(|c| c.from_supplement).sum(),
        supplement_sha256: verdict.supplement.as_ref().map(|s| s.sha256.clone()),
        classes: count,
        outside,
        partial: !omitted.is_empty(),
        complete: exceptions.is_empty() && omitted.is_empty(),
        omitted,
        exceptions,
    })
}

/// Writes a reconciliation into the new folder `out` as `reconciliation.json`.
///
/// # Errors
///
/// The folder exists.
pub fn write(out: &Path, doc: &Reconciliation) -> Result<()> {
    std::fs::create_dir(out).wrap_err_with(|| format!("the new folder {}", out.display()))?;
    create_exclusive(&out.join("reconciliation.json"), (serde_json::to_string_pretty(doc)? + "\n").as_bytes()).map(drop)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_list_is_read_in_its_one_form() {
        let of = |names: &[&str]| StoreList {
            kit_sha256: "0".repeat(64),
            utc: "2026-12-23T00:00:00Z".into(),
            archives: names.iter().map(|n| ((*n).to_owned(), Bytes { bytes: 7, sha256: "a".repeat(64) })).collect(),
        };
        let list = of(&["B_B/c0.1.tar.zst", "B_B/c0.1.w2.tar.zst", "B_B_B/c0.1.tar.zst", "G_G/c1.1.tar.zst"]);
        let text = list.text();
        assert_eq!(StoreList::of(&text).unwrap(), list);
        assert!(StoreList::of(&of(&[]).text()).unwrap_err().to_string().contains("0 archives and 0 announced"));
        let row = |name: &str| format!("{name}\t7\t{}\n", "a".repeat(64));
        let (first, second) = (row("B_B/c0.1.tar.zst"), row("B_B/c0.1.w2.tar.zst"));
        for (from, to, why) in [
            ("#g5job.archives/1", "#g5job.archives/2".to_owned(), "the form"),
            ("#end\t4\n", "#end\t4".into(), "no end"),
            ("#end\t4", "#end\t3".into(), "4 archives and 3 announced"),
            ("#end\t4\n", String::new(), "is no line #end"),
            (first.as_str(), String::new(), "3 archives and 4 announced"),
            (&first, second.clone(), "is not behind"),
            (&first, row("B_B/.c0.1.tar.zst"), "no archive"),
            (&first, row("c0.1.tar.zst"), "no archive"),
            (&first, row("B_B/x/c0.1.tar.zst"), "no archive"),
            (&first, row("B_B/c0.1.tar.zst.json"), "no archive"),
            (&first, first.replace("\t7\t", "\t07\t"), "no archive"),
            (&first, first.replace("aa\n", "A\n"), "no archive"),
            ("#kit\t0", "#kit\tx".into(), "the kit"),
            ("#utc\t", "#utc".into(), "is no line #utc"),
        ] {
            assert!(text.contains(from), "{from}");
            let said = StoreList::of(&text.replacen(from, &to, 1)).unwrap_err().to_string();
            assert!(said.contains("REFUSED [StoreList]") && said.contains(why), "{why}: {said}");
        }
    }

    #[test]
    fn a_store_is_frozen_from_its_bytes() {
        let dir = tempfile::tempdir().unwrap();
        let kit = "0".repeat(64);
        assert!(StoreList::freeze(dir.path(), &kit, 2).is_err());
        let root = dir.path().join("out").join(&kit[..16]);
        for class in ["B_B", "G_G"] {
            std::fs::create_dir_all(root.join(class)).unwrap();
        }
        assert!(StoreList::freeze(dir.path(), &kit, 2).unwrap_err().to_string().contains("no archive"));
        for name in ["G_G/c0.1.tar.zst", "B_B/c0.1.tar.zst", "B_B/c0.1.tar.zst.json", "B_B/.c1.1.tar.zst", "B_B/c1.1.tar.zst.part"] {
            std::fs::write(root.join(name), name).unwrap();
        }
        let list = StoreList::freeze(dir.path(), &kit, 2).unwrap();
        assert_eq!(list.archives.keys().collect::<Vec<_>>(), ["B_B/c0.1.tar.zst", "G_G/c0.1.tar.zst"]);
        assert_eq!(list.archives["G_G/c0.1.tar.zst"], Bytes { bytes: 16, sha256: sha256_hex(b"G_G/c0.1.tar.zst") });
        assert_eq!(StoreList::of(&list.text()).unwrap(), list);
    }
}
