//! The seal of the generated graphs, in two tables written by `graphpack`:
//! - the seal ([`SEAL_HEAD`]): a row for every class of whole stages, its numbers and the sha256 of each of its files;
//! - the chunk table ([`CHUNKS_HEAD`]), bound to the seal by its sha256: a row for every chunk, its place in the class's
//!   graph file and the sha256 of its compressed bytes.
//!
//! Together they are the denominator of a run: [`super::source::build_index`] takes a class only as its row has it and
//! misses none, takes a chunk only by its sha256, and the index, the frozen identity and the final account name both
//! tables by theirs.

use std::collections::BTreeMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};

use super::source::{PART, TAR, check_class_name, chunk_table};
use super::take::is_sha256;
use crate::fsutil::{sha256_file, sha256_hex, write_atomic};

/// The first line of a seal.
pub const SEAL_HEAD: &str = "#graphpack seal 1";
/// The first line of a chunk table.
pub const CHUNKS_HEAD: &str = "#graphpack chunks 1";
/// The files of a class whose sha256 the seal has, named as its columns.
pub const SEALED_FILES: [&str; 4] = ["L3.tar.zst", "L3.chunks.tsv", "MANIFEST.tsv.zst", "graphs.json.zst"];
/// No entry.
const NONE: &str = "-";

/// The seal a caller asks for: the two files, and the sha256 each must have.
#[derive(Debug, Clone, PartialEq, Eq, clap::Args)]
pub struct SealInput {
    /// The seal of the classes.
    #[arg(long = "seal")]
    pub path: PathBuf,
    #[arg(long = "seal-sha256")]
    pub sha256: String,
    /// The table of the chunks.
    #[arg(long = "chunk-table")]
    pub chunks: PathBuf,
    #[arg(long = "chunk-table-sha256")]
    pub chunks_sha256: String,
}

/// The row of one chunk.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SealedChunk {
    pub offset: u64,
    pub length: u64,
    pub graphs: usize,
    /// sha256 of the compressed bytes.
    pub sha256: String,
}

/// The row of one class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SealedClass {
    pub class: String,
    pub stage: String,
    pub ghost_number: u64,
    pub legs: u32,
    /// Graphs and chunks of [`PART`].
    pub graphs: usize,
    pub chunks: usize,
    /// The sha256 of each of [`SEALED_FILES`] (a class without a graph has no graph file and no chunk table).
    pub files: BTreeMap<String, String>,
    /// Of a class without a graph: the generator's answer.
    pub zero_reason: Option<String>,
}

impl SealedClass {
    /// Refuses a value of the class that is not the seal's.
    pub fn require(&self, what: &str, sealed: impl std::fmt::Display, found: impl std::fmt::Display) -> Result<()> {
        let (sealed, found) = (sealed.to_string(), found.to_string());
        if sealed != found {
            return Err(eyre!("REFUSED [NotTheSealedClass] class {}: {what} {found}, the seal has {sealed}", self.class));
        }
        Ok(())
    }

    /// Refuses a file whose sha256 is not the seal's.
    pub fn require_file(&self, name: &str, found: &str) -> Result<()> {
        self.require(name, self.files.get(name).map_or(NONE, String::as_str), found)
    }
}

/// A seal as read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Seal {
    /// Of a cut: the sha256 of the seal and of the chunk table its graphs were taken from.
    pub cut_from: Option<[String; 2]>,
    pub sha256: String,
    pub chunk_table_sha256: String,
    /// class -> its chunks in order.
    pub chunks: BTreeMap<String, Vec<SealedChunk>>,
    /// The model file the graphs were generated from.
    pub model_sha256: String,
    pub classes: BTreeMap<String, SealedClass>,
}

/// A table of graphpack as read: the lines `#name TAB value ...` of its head, and its rows by column.
struct Table {
    head: BTreeMap<String, String>,
    columns: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    /// Reads the table whole: the sha256 it must have, its first line, a line of columns that begins with `#class`, the
    /// rows, and `#end TAB <number> <what>` as its last line.
    fn read(path: &Path, sha256: &str, first: &str, what: &str) -> Result<Table> {
        let at = path.display();
        let text = std::fs::read_to_string(path).wrap_err_with(|| format!("reading {at}"))?;
        let found = sha256_hex(text.as_bytes());
        if found != sha256 {
            return Err(eyre!("REFUSED [NotTheSeal] {at}: sha256 {found}, asked for {sha256}"));
        }
        let bad = |why: String| eyre!("REFUSED [SealUnreadable] {at}: {why}");
        let mut lines = text.lines();
        if lines.next() != Some(first) || !text.ends_with('\n') {
            return Err(bad(format!("does not begin with {first:?} or is cut")));
        }
        let mut out = Table { head: BTreeMap::new(), columns: Vec::new(), rows: Vec::new() };
        let mut end = None;
        for l in lines {
            let f: Vec<String> = l.split('\t').map(str::to_owned).collect();
            match (f[0].as_str(), out.columns.is_empty()) {
                _ if end.is_some() => return Err(bad("a line after the end".into())),
                ("#class", true) => out.columns = f,
                ("#end", false) => end = Some(f[1..].join("\t")),
                (h, true) if h.starts_with('#') => {
                    // the lines `#sum` are many and are not read
                    out.head.insert(h.to_owned(), f.get(1).cloned().unwrap_or_default());
                }
                (h, false) if !h.starts_with('#') && f.len() == out.columns.len() => out.rows.push(f),
                _ => return Err(bad(format!("the line {l:.80} has no place here"))),
            }
        }
        if end != Some(format!("{} {what}", out.rows.len())) {
            return Err(bad(format!("{} {what}, announced {end:?}", out.rows.len())));
        }
        Ok(out)
    }

    fn get<'a>(&self, row: &'a [String], name: &str) -> Result<&'a str> {
        let i = self.columns.iter().position(|c| c == name).ok_or_else(|| eyre!("no column {name}"))?;
        Ok(&row[i])
    }
}

impl Seal {
    /// Reads the seal asked for and its chunk table, whole, and compares the two: the table names the seal, and has for
    /// every class the seal's number of chunks and graphs, each chunk behind the one before.
    pub fn read(input: &SealInput) -> Result<Seal> {
        let table = Table::read(&input.path, &input.sha256, SEAL_HEAD, "classes")?;
        let bad = |path: &Path, why: String| eyre!("REFUSED [SealUnreadable] {}: {why}", path.display());
        let mut classes = BTreeMap::new();
        for r in &table.rows {
            let row = row(&table, r).map_err(|e| bad(&input.path, format!("{}: {e:#}", r[0])))?;
            if let Some(twice) = classes.insert(row.class.clone(), row) {
                return Err(bad(&input.path, format!("class {} twice", twice.class)));
            }
        }
        let from = |k: &str| table.head.get(k).cloned();
        let cut_from = match (from("#cut_from_seal"), from("#cut_from_chunk_table")) {
            (None, None) => None,
            (Some(a), Some(b)) if is_sha256(&a) && is_sha256(&b) => Some([a, b]),
            other => return Err(bad(&input.path, format!("cut from {other:?}"))),
        };
        let model = table.head.get("#model").filter(|m| !m.is_empty());
        let model = model.ok_or_else(|| bad(&input.path, "names no model".into()))?.clone();

        let (of_seal, chunks) = sealed_chunks(&input.chunks, &input.chunks_sha256)?;
        let bad = |why: String| bad(&input.chunks, why);
        if of_seal != input.sha256 {
            return Err(bad(format!("is of the seal {of_seal:?}, not {}", input.sha256)));
        }
        for class in classes.keys().chain(chunks.keys()) {
            let of = chunks.get(class).map_or(&[][..], Vec::as_slice);
            let have = (of.len(), of.iter().map(|c| c.graphs).sum::<usize>());
            let want = classes.get(class).map_or((0, 0), |s: &SealedClass| (s.chunks, s.graphs));
            if have != want {
                return Err(bad(format!("class {class}: {} chunks with {} graphs, the seal has {} with {}", have.0, have.1, want.0, want.1)));
            }
        }
        Ok(Seal {
            cut_from,
            sha256: input.sha256.clone(),
            chunk_table_sha256: input.chunks_sha256.clone(),
            chunks,
            model_sha256: model,
            classes,
        })
    }
}

/// The chunk table `path` with this sha256: the seal it names, and class -> its chunks, each behind the one before.
pub(super) fn sealed_chunks(path: &Path, sha256: &str) -> Result<(String, BTreeMap<String, Vec<SealedChunk>>)> {
    let table = Table::read(path, sha256, CHUNKS_HEAD, "chunks")?;
    let mut chunks: BTreeMap<String, Vec<SealedChunk>> = BTreeMap::new();
    for r in &table.rows {
        let get = |name: &str| table.get(r, name);
        let of = chunks.entry(get("#class")?.to_owned()).or_default();
        let c = SealedChunk {
            offset: get("offset")?.parse()?,
            length: get("length")?.parse()?,
            graphs: get("graphs")?.parse()?,
            sha256: get("sha256")?.to_owned(),
        };
        let next = of.last().map_or(0, |c| c.offset + c.length);
        if get("chunk")?.parse::<usize>()? != of.len() || c.offset != next || !is_sha256(&c.sha256) {
            return Err(eyre!(
                "REFUSED [SealUnreadable] {}: {} {}: out of order, not behind the chunk before, or without a sha256",
                path.display(),
                r[0],
                get("chunk")?
            ));
        }
        of.push(c);
    }
    Ok((table.head.get("#seal").cloned().unwrap_or_default(), chunks))
}

fn row(table: &Table, cells: &[String]) -> Result<SealedClass> {
    let get = |name: &str| table.get(cells, name);
    let class = get("#class")?;
    check_class_name(class)?;
    let some = |v: &str| (v != NONE).then(|| v.to_owned());
    let out = SealedClass {
        class: class.to_owned(),
        stage: get("stage")?.to_owned(),
        ghost_number: get("ghost")?.parse()?,
        legs: get("legs")?.parse()?,
        graphs: get(PART)?.parse()?,
        chunks: get(&format!("{PART}_chunks"))?.parse()?,
        files: SEALED_FILES
            .iter()
            .filter_map(|n| get(n).map(|v| some(v).map(|v| ((*n).to_owned(), v))).transpose())
            .collect::<Result<_>>()?,
        zero_reason: some(get("zero_reason")?),
    };
    let empty = out.graphs == 0;
    let files = if empty { 2 } else { SEALED_FILES.len() };
    if (out.chunks == 0) != empty || out.zero_reason.is_some() != empty || out.files.len() != files {
        return Err(eyre!(
            "{} graphs in {} chunks, {} files, reason {:?}",
            out.graphs,
            out.chunks,
            out.files.len(),
            out.zero_reason
        ));
    }
    Ok(out)
}

/// A class for [`write_seal`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ToSeal {
    pub class: String,
    pub stage: String,
    pub ghost_number: u64,
    pub graphs: usize,
    pub chunks: usize,
}

/// Seals class folders this program made itself (`made_by`: a cut out of the sealed folders `from`, the dry run, a
/// test) in the file `path` and the chunk table `CHUNKS.tsv` beside it, and returns what a caller asks [`Seal::read`]
/// for. It states what is there and proves nothing about the generator.
pub fn write_seal(
    path: &Path,
    graphs: &Path,
    made_by: &str,
    from: Option<&Seal>,
    model_sha256: &str,
    classes: &[ToSeal],
) -> Result<SealInput> {
    let mut text = format!("{SEAL_HEAD}\n#generator\t{NONE}\t{made_by}\n#model\t{model_sha256}\t{NONE}\n");
    if let Some(s) = from {
        text += &format!("#cut_from_seal\t{}\n#cut_from_chunk_table\t{}\n", s.sha256, s.chunk_table_sha256);
    }
    text += &format!("#class\tstage\tghost\tlegs\t{PART}\t{PART}_chunks\t{}\tzero_reason\n", SEALED_FILES.join("\t"));
    let mut sorted: Vec<&ToSeal> = classes.iter().collect();
    sorted.sort_by(|a, b| a.class.cmp(&b.class));
    for c in sorted {
        let legs = c.class.split('_').filter(|w| *w != "gh" && *w != "src").count();
        text += &format!("{}\t{}\t{}\t{legs}\t{}\t{}", c.class, c.stage, c.ghost_number, c.graphs, c.chunks);
        for name in SEALED_FILES {
            let file = graphs.join(&c.class).join(name);
            text += &format!("\t{}", if file.exists() { sha256_file(&file)? } else { NONE.to_owned() });
        }
        text += &format!("\t{}\n", if c.graphs == 0 { made_by } else { NONE });
    }
    text += &format!("#end\t{} classes\n", classes.len());
    write_atomic(path, text.as_bytes())?;
    let sha256 = sha256_hex(text.as_bytes());
    let mut table = format!("{CHUNKS_HEAD}\n#seal\t{sha256}\n#class\tchunk\toffset\tlength\tgraphs\tsha256\n");
    let mut n = 0;
    for c in classes.iter().filter(|c| c.graphs > 0) {
        let dir = graphs.join(&c.class);
        let mut tar = std::fs::File::open(dir.join(TAR))?;
        for (k, (offset, length, graphs)) in chunk_table(&dir.join(SEALED_FILES[1]))?.into_iter().enumerate() {
            let mut packed = vec![0u8; usize::try_from(length)?];
            tar.read_exact(&mut packed)?;
            table += &format!("{}\t{k}\t{offset}\t{length}\t{graphs}\t{}\n", c.class, sha256_hex(&packed));
            n += 1;
        }
    }
    table += &format!("#end\t{n} chunks\n");
    let chunks = path.with_file_name("CHUNKS.tsv");
    write_atomic(&chunks, table.as_bytes())?;
    Ok(SealInput { path: path.to_path_buf(), sha256, chunks, chunks_sha256: sha256_hex(table.as_bytes()) })
}

#[cfg(test)]
mod tests {
    use super::*;

    const ROWS: &str = "#graphpack seal 1\n#generator\tg\t/g\n#model\tm\t/m\n#sum\tstages 1\tclasses 2\n\
        #class\tstage\tghost\tlegs\tL3\tL2\tL3_chunks\tL3.tar.zst\tL3.chunks.tsv\tMANIFEST.tsv.zst\tgraphs.json.zst\tzero_reason\n\
        B_B\t1\t0\t2\t300\t7\t2\ta\tb\tc\td\t-\n\
        gh_B_src_B\t1\t0\t2\t0\t0\t0\t-\t-\te\tf\tthe generator returned NO graph\n\
        #end\t2 classes\n";

    /// The chunk table of [`ROWS`], the seal's sha256 written `SEAL`, a sha256 `X`.
    const CHUNKS: &str = "#graphpack chunks 1\n#seal\tSEAL\t/s\n#class\tpart\tchunk\toffset\tlength\tgraphs\tsha256\n\
        B_B\tL3\t0\t0\t10\t256\tX\nB_B\tL3\t1\t10\t7\t44\tX\n#end\t2 chunks\n";

    fn read(seal: &str, chunks: &str) -> Result<Seal> {
        let dir = tempfile::tempdir().unwrap();
        let sha256 = sha256_hex(seal.as_bytes());
        let table = chunks.replace("SEAL", &sha256).replace('X', &"0".repeat(64));
        let (path, chunks) = (dir.path().join("seal.tsv"), dir.path().join("chunks.tsv"));
        std::fs::write(&path, seal).unwrap();
        std::fs::write(&chunks, &table).unwrap();
        Seal::read(&SealInput { path, sha256, chunks, chunks_sha256: sha256_hex(table.as_bytes()) })
    }

    #[test]
    fn a_seal_is_read_by_its_columns_and_a_cut_or_contradicting_one_is_refused() {
        let s = read(ROWS, CHUNKS).unwrap();
        assert_eq!(s.chunks["B_B"].iter().map(|c| (c.offset, c.graphs)).collect::<Vec<_>>(), [(0, 256), (10, 44)]);
        let b = &s.classes["B_B"];
        assert_eq!((s.model_sha256.as_str(), b.graphs, b.chunks, b.legs, b.stage.as_str()), ("m", 300, 2, 2, "1"));
        assert_eq!(b.files["MANIFEST.tsv.zst"], "c");
        assert!(s.classes["gh_B_src_B"].zero_reason.as_deref().unwrap().contains("NO graph"));
        for (from, to) in [
            ("#end\t2 classes\n", ""),
            ("#end\t2 classes", "#end\t3 classes"),
            ("gh_B_src_B\t1", "B_B\t1"),
            ("#model\tm\t/m\n", ""),
            ("\tL3_chunks\t", "\tchunks\t"),
            ("B_B\t1\t0\t2\t300", "B_B\t1\t0\t2\t0"),
            ("the generator returned NO graph", "-"),
            ("\ta\tb\tc", "\ta\t-\tc"),
            ("seal 1", "seal 2"),
        ] {
            assert!(ROWS.contains(from), "{from:?}");
            assert!(read(&ROWS.replacen(from, to, 1), CHUNKS).is_err(), "{from:?} -> {to:?} accepted");
        }
        for (from, to) in [
            ("SEAL", "another"),
            ("B_B\tL3\t1\t10\t7\t44\tX\n#end\t2", "#end\t1"),
            ("\t44\t", "\t43\t"),
            ("\t1\t10\t7", "\t1\t11\t7"),
            ("B_B\tL3\t1", "B_B\tL3\t2"),
            ("B_B\tL3\t1\t10", "H_H\tL3\t0\t0"),
            ("\t44\tX", "\t44\t-"),
            ("#end\t2 chunks\n", ""),
            ("chunks 1", "chunks 2"),
        ] {
            assert!(CHUNKS.contains(from), "{from:?}");
            assert!(read(ROWS, &CHUNKS.replacen(from, to, 1)).is_err(), "{from:?} -> {to:?} accepted");
        }
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("seal.tsv");
        std::fs::write(&path, ROWS).unwrap();
        let other = SealInput { chunks: path.clone(), path, sha256: sha256_hex(b"another"), chunks_sha256: String::new() };
        assert!(Seal::read(&other).unwrap_err().to_string().contains("NotTheSeal"));
    }
}
