//! The DOT-only mode: from graph files and the model alone, without any engine record, per class `networks.jsonl`
//! (every model with an index block, the empty decoration of a label-free graph included) and, for a model with groups
//! and values, `coordinates.jsonl` (the projection with its residual); one `class_bases.jsonl` line per class (refused
//! classes and classes without graphs included). A class is refused as a whole at its first refusal (by graph id): no
//! partial `networks.jsonl` is left. A model WITHOUT values runs in the NAMED networks-only mode: its class lines carry
//! `"mode": "networks_only"`, `arithmetic` and `heads.text` null, and no `coordinates.jsonl` is written by design; for
//! a model with values no byte of any output changes. A class is built and written in pieces ([`ClassTexts`]) of
//! [`PIECE`] graph files, so its memory is that of one piece: a class can have more than a million graphs at 50 to 90
//! kB each. The texts of sealed graphs come from their archives without a file per graph
//! (`group_plan::sealed::networks`).

use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use serde_json::{Value, json};

use super::build::{GraphNets, NetModel, NetRefusal, networks_lines, refuse};
use super::formats::{ClassBasisLine, ClassCounts, ClassLeg, ClassRefusal, heads_json};
use super::project::ClassProjector;

/// Options of the DOT-only mode.
#[derive(Clone, Debug)]
pub struct Options {
    /// The directory holding one subdirectory of DOT files per class (searched recursively for `*.dot`).
    pub dots: PathBuf,
    /// The output directory.
    pub out: PathBuf,
    /// The classes (subdirectory names); empty: every subdirectory.
    pub classes: Vec<String>,
    /// The concrete model of the values (`None`: the block's only one, or none).
    pub concrete_model: Option<String>,
    /// Write the primes of each basis call into the class line (key [`super::formats::CLASS_LINE_PRIMES_KEY`];
    /// the request (8)). Off: every byte as before.
    pub record_primes: bool,
}

fn dot_files(dir: &Path, out: &mut Vec<PathBuf>) -> std::io::Result<()> {
    if !dir.exists() {
        return Ok(());
    }
    for e in fs::read_dir(dir)? {
        let p = e?.path();
        if p.is_dir() {
            dot_files(&p, out)?;
        } else if p.extension().is_some_and(|x| x == "dot") {
            out.push(p);
        }
    }
    Ok(())
}

/// The number of graph files of a class held in memory at a time.
pub const PIECE: usize = 4096;

/// The graph texts of one class in pieces, read one piece at a time.
pub struct ClassTexts<'a> {
    /// The number of pieces; zero for a class without graphs.
    pub pieces: usize,
    /// The texts of one piece.
    pub read: Box<dyn Fn(usize) -> Result<Vec<String>, NetRefusal> + 'a>,
}

impl ClassTexts<'_> {
    /// The DOT files below `dir` in the order of their paths, `piece` of them at a time.
    fn files(dir: &Path, piece: usize) -> Result<Self, NetRefusal> {
        let mut files = Vec::new();
        dot_files(dir, &mut files).map_err(|e| refuse("io", "-", e.to_string()))?;
        files.sort();
        let piece = piece.max(1);
        let pieces = files.len().div_ceil(piece);
        let read = move |k: usize| {
            let texts: Vec<Result<String, NetRefusal>> = files[k * piece..files.len().min((k + 1) * piece)]
                .par_iter()
                .map(|p| fs::read_to_string(p).map_err(|e| refuse("io", "?", format!("{}: {e}", p.display()))))
                .collect();
            texts.into_iter().collect()
        };
        Ok(Self { pieces, read: Box::new(read) })
    }
}

/// A file of JSON lines, under a temporary name until it is complete.
struct Lines {
    path: PathBuf,
    file: std::io::BufWriter<fs::File>,
}

impl Lines {
    fn temporary(path: &Path) -> PathBuf {
        path.with_extension("jsonl.tmp")
    }

    fn create(path: PathBuf) -> std::io::Result<Self> {
        let file = std::io::BufWriter::new(fs::File::create(Self::temporary(&path))?);
        Ok(Self { path, file })
    }

    fn finish(mut self) -> std::io::Result<()> {
        self.file.flush()?;
        fs::rename(Self::temporary(&self.path), &self.path)
    }
}

fn line_text(l: &Value) -> String {
    serde_json::to_string(l).expect("json") + "\n"
}

fn write_lines(path: &Path, lines: &[Value]) -> std::io::Result<()> {
    let mut f = Lines::create(path.to_owned())?;
    for l in lines {
        f.file.write_all(line_text(l).as_bytes())?;
    }
    f.finish()
}

/// The concrete model the run projects with: the one named, else the block's only one, else none.
pub fn concrete_model(m: &NetModel, named: Option<&str>) -> Result<Option<String>, NetRefusal> {
    let have: Vec<String> = m
        .block()
        .values
        .as_ref()
        .map(|v| v.keys().cloned().collect())
        .unwrap_or_default();
    match named {
        Some(n) if have.iter().any(|h| h == n) => Ok(Some(n.to_owned())),
        Some(n) => Err(refuse("concrete_model", "-", format!("no concrete model {n} (have {have:?})"))),
        None if have.len() == 1 => Ok(have.first().cloned()),
        None if have.is_empty() => Ok(None),
        None => Err(refuse("concrete_model", "-", format!("several concrete models {have:?}: name one"))),
    }
}

/// The class legs of a class without any graph: from the scheme (component tuple of the class, process order).
fn legs_without_graphs(m: &NetModel, fields: &[String]) -> Result<Vec<ClassLeg>, NetRefusal> {
    let tuples = m
        .scheme
        .component_tuples(fields)
        .map_err(|e| refuse("class", "-", e.to_string()))?;
    let first = tuples.first().ok_or_else(|| refuse("class", "-", "no tuple"))?;
    let (_, _, position) = m.scheme.process(first).map_err(|e| refuse("class", "-", e.to_string()))?;
    let mut legs = Vec::new();
    for (k, field) in fields.iter().enumerate() {
        let index = position.iter().position(|p| *p == k).expect("a position") as u32;
        let particle = &first[k];
        let slots = m
            .particle_slots(particle)
            .ok_or_else(|| refuse("leg_join", "-", format!("{particle} not covered")))?;
        legs.push(ClassLeg {
            leg: k as u32 + 1,
            particle: field.clone(),
            state: if m.scheme.particles[particle].pdg > 0 { "incoming".into() } else { "outgoing".into() },
            external_index: index,
            slots: slots.iter().map(|s| m.slot_info(s)).collect(),
            graph: None,
            record: None,
        });
    }
    Ok(legs)
}

/// The class-level legs of a class's graphs: the class field as particle, the slots equal in every graph.
pub fn class_legs(fields: &[String], graphs: &[GraphNets]) -> Result<Vec<ClassLeg>, NetRefusal> {
    let first = &graphs[0];
    for g in graphs {
        for (a, b) in g.legs.iter().zip(&first.legs) {
            if a.slots != b.slots || a.state != b.state || a.external_index != b.external_index {
                return Err(refuse(
                    "class_legs_differ",
                    &g.graph,
                    format!("class leg {} differs from graph {}", a.leg, first.graph),
                ));
            }
        }
    }
    Ok(first
        .legs
        .iter()
        .zip(fields)
        .map(|(l, f)| ClassLeg {
            leg: l.leg,
            particle: f.clone(),
            state: l.state.clone(),
            external_index: l.external_index,
            slots: l.slots.clone(),
            graph: None,
            record: None,
        })
        .collect())
}

/// What one class gave.
pub struct ClassOutput {
    /// The `class_bases.jsonl` line.
    pub line: ClassBasisLine,
    /// The primes of each basis call ([`super::project::ClassProjector::basis_primes`]); `None` without a basis.
    pub basis_primes: Option<Vec<(String, Vec<u64>)>>,
}

/// The DOT-only mode on one class directory.
pub fn run_class(m: &NetModel, class: &str, dir: &Path, out: &Path, concrete: Option<&str>) -> ClassOutput {
    run_class_in_pieces(m, class, dir, out, concrete, PIECE)
}

/// [`run_class`] with `piece` graph files in memory at a time; the output does not depend on `piece`.
pub fn run_class_in_pieces(
    m: &NetModel,
    class: &str,
    dir: &Path,
    out: &Path,
    concrete: Option<&str>,
    piece: usize,
) -> ClassOutput {
    run_class_texts(m, class, ClassTexts::files(dir, piece), out, concrete)
}

/// One class from its graph texts, or from the refusal met while they were looked up.
fn run_class_texts(
    m: &NetModel,
    class: &str,
    texts: Result<ClassTexts, NetRefusal>,
    out: &Path,
    concrete: Option<&str>,
) -> ClassOutput {
    let model_fingerprint = m.model.fingerprint().to_string();
    let mut line = ClassBasisLine {
        class: class.to_owned(),
        legs: Vec::new(),
        model_fingerprint,
        model_file_sha256: m.scheme.model_sha256.clone(),
        index_model_sha256: m.fingerprint.clone(),
        concrete_model: concrete.map(str::to_owned),
        conventions: json!(m.block().conventions),
        heads: heads_json(m.block()),
        status: "generated".into(),
        refusal: None,
        counts: ClassCounts::default(),
        basis: None,
        // no concrete model: the model has no values, the mode is named
        networks_only: concrete.is_none(),
    };
    let class_dir = out.join(class);
    let refused = |mut line: ClassBasisLine, r: NetRefusal| {
        for name in ["networks.jsonl", "coordinates.jsonl"] {
            let _ = fs::remove_file(class_dir.join(name));
            let _ = fs::remove_file(Lines::temporary(&class_dir.join(name)));
        }
        line.status = "refused".into();
        line.refusal = Some(ClassRefusal {
            name: r.name,
            graph: if r.graph == "-" || r.graph == "?" { None } else { Some(r.graph) },
            labels: r.labels,
            detail: r.detail,
        });
        line.basis = None;
        ClassOutput { line, basis_primes: None }
    };
    let fields = match m.class_fields(class) {
        Ok(f) => f,
        Err(r) => return refused(line, r),
    };
    let texts = match texts {
        Ok(t) => t,
        Err(r) => return refused(line, r),
    };
    if texts.pieces == 0 {
        match legs_without_graphs(m, &fields) {
            Ok(l) => line.legs = l,
            Err(r) => return refused(line, r),
        }
        line.status = "no_graphs".into();
        return ClassOutput { line, basis_primes: None };
    }
    match write_class(m, class, &fields, &texts, &class_dir, concrete, &mut line) {
        Ok(basis_primes) => ClassOutput { line, basis_primes },
        Err(r) => refused(line, r),
    }
}

/// The graphs of one piece of a class, ascending by id.
fn piece_graphs(m: &NetModel, class: &str, fields: &[String], texts: &[String]) -> Result<Vec<GraphNets>, NetRefusal> {
    let built: Vec<Result<GraphNets, NetRefusal>> = texts.par_iter().map(|t| m.build_graph(class, fields, t)).collect();
    let mut graphs = built.into_iter().collect::<Result<Vec<_>, _>>()?;
    graphs.sort_by(|a, b| a.graph.cmp(&b.graph));
    if let Some(w) = graphs.windows(2).find(|w| w[0].graph == w[1].graph) {
        return Err(refuse("duplicate_graph", &w[0].graph, "two DOT files of one graph"));
    }
    Ok(graphs)
}

/// The files of a class with graphs, piece by piece: `networks.jsonl` and, for a model with groups and values,
/// `coordinates.jsonl`; the class's legs, counts and basis go into `line`. Returns the primes of the basis calls. The
/// lines are ascending by graph id, so the pieces must follow each other in the order of the ids (files named by their
/// graphs do), else the class is refused (`file_order`). After a refusal the counts in `line` are those of the pieces
/// read.
fn write_class(
    m: &NetModel,
    class: &str,
    fields: &[String],
    texts: &ClassTexts,
    class_dir: &Path,
    concrete: Option<&str>,
    line: &mut ClassBasisLine,
) -> Result<Option<Vec<(String, Vec<u64>)>>, NetRefusal> {
    let io = |e: std::io::Error| refuse("io", "-", e.to_string());
    let mut projection: Option<(ClassProjector, Lines)> = None;
    let mut networks: Option<Lines> = None;
    let mut last: Option<String> = None;
    let (mut zero_dec, mut zero_graphs) = (0u64, 0u64);
    for k in 0..texts.pieces {
        let graphs = piece_graphs(m, class, fields, &(texts.read)(k)?)?;
        if graphs.is_empty() {
            return Err(refuse("empty_piece", "-", format!("the piece {k} of the class has no graph")));
        }
        let legs = class_legs(fields, &graphs)?;
        if let Some(l) = &last {
            if *l == graphs[0].graph {
                return Err(refuse("duplicate_graph", l, "two DOT files of one graph"));
            }
            if *l > graphs[0].graph {
                return Err(refuse("file_order", &graphs[0].graph, format!("its file comes after the one of {l}")));
            }
            if legs != line.legs {
                return Err(refuse("class_legs_differ", &graphs[0].graph, format!("the class legs differ from those up to {l}")));
            }
        }
        last = graphs.last().map(|g| g.graph.clone());
        line.legs = legs;
        line.counts.graphs += graphs.len() as u64;
        line.counts.decorations += graphs.iter().map(|g| g.decorations.len() as u64).sum::<u64>();
        let texts: Vec<String> =
            graphs.par_iter().map(|g| networks_lines(m, g).iter().map(|l| line_text(&l.to_json())).collect()).collect();
        if networks.is_none() {
            fs::create_dir_all(class_dir).map_err(io)?;
            networks = Some(Lines::create(class_dir.join("networks.jsonl")).map_err(io)?);
        }
        let out = networks.as_mut().expect("created");
        texts.iter().try_for_each(|t| out.file.write_all(t.as_bytes())).map_err(io)?;
        // the projection, for a model with groups and values
        let Some(concrete) = concrete else { continue };
        if projection.is_none() {
            let projector = ClassProjector::new(m, class, &line.legs, concrete)?;
            projection = Some((projector, Lines::create(class_dir.join("coordinates.jsonl")).map_err(io)?));
        }
        let (projector, out) = projection.as_mut().expect("created");
        let rows: Vec<Result<(String, u64, bool), NetRefusal>> = graphs
            .par_iter()
            .map(|g| {
                let ls = projector.coordinates(g)?;
                let zero = ls.iter().filter(|l| l.zero).count();
                Ok((ls.iter().map(|l| line_text(&l.to_json())).collect(), zero as u64, zero == ls.len()))
            })
            .collect();
        for r in rows {
            let (text, zero, whole) = r?;
            zero_dec += zero;
            zero_graphs += u64::from(whole);
            out.file.write_all(text.as_bytes()).map_err(io)?;
        }
    }
    if let Some(f) = networks {
        f.finish().map_err(io)?;
    }
    let Some((projector, out)) = projection else { return Ok(None) };
    out.finish().map_err(io)?;
    line.counts.computed_zero_decorations = Some(zero_dec);
    line.counts.computed_zero_graphs = Some(zero_graphs);
    line.basis = Some(projector.basis.clone());
    Ok(Some(projector.basis_primes.clone()))
}

/// The DOT-only mode on every class of `opts.dots`: writes the per-class files and `class_bases.jsonl`; returns
/// the class lines.
pub fn run(m: &NetModel, opts: &Options) -> Result<Vec<ClassBasisLine>, NetRefusal> {
    concrete_model(m, opts.concrete_model.as_deref())?;
    let mut classes = opts.classes.clone();
    if classes.is_empty() {
        for e in fs::read_dir(&opts.dots).map_err(|e| refuse("io", "-", e.to_string()))? {
            let p = e.map_err(|e| refuse("io", "-", e.to_string()))?.path();
            if p.is_dir() {
                classes.push(p.file_name().expect("name").to_string_lossy().into_owned());
            }
        }
    }
    run_texts(m, opts, classes, &|class| ClassTexts::files(&opts.dots.join(class), PIECE))
}

/// [`run`] on `classes` with the graph texts that `texts` gives for each (`opts.dots` and `opts.classes` are not read).
pub fn run_texts<'a>(
    m: &NetModel,
    opts: &Options,
    mut classes: Vec<String>,
    texts: &dyn Fn(&str) -> Result<ClassTexts<'a>, NetRefusal>,
) -> Result<Vec<ClassBasisLine>, NetRefusal> {
    let concrete = concrete_model(m, opts.concrete_model.as_deref())?;
    classes.sort();
    classes.dedup();
    fs::create_dir_all(&opts.out).map_err(|e| refuse("io", "-", e.to_string()))?;
    let mut lines: BTreeMap<String, ClassBasisLine> = BTreeMap::new();
    // the primes of each basis call, per class (written only with `record_primes`)
    let mut primes: BTreeMap<String, Value> = BTreeMap::new();
    // keep the lines of classes not run now (a run on a subset of classes)
    let bases = opts.out.join("class_bases.jsonl");
    if let Ok(text) = fs::read_to_string(&bases) {
        for l in text.lines().filter(|l| !l.trim().is_empty()) {
            let v: Value = serde_json::from_str(l).map_err(|e| refuse("io", "-", e.to_string()))?;
            let line = ClassBasisLine::read(&v).map_err(|e| refuse("format_key", "-", e.0))?;
            if let Some(p) = v.get(super::formats::CLASS_LINE_PRIMES_KEY) {
                primes.insert(line.class.clone(), p.clone());
            }
            lines.insert(line.class.clone(), line);
        }
    }
    for class in &classes {
        let out = run_class_texts(m, class, texts(class), &opts.out, concrete.as_deref());
        primes.remove(class);
        if let Some(p) = &out.basis_primes {
            primes.insert(class.clone(), super::formats::basis_primes_json(p));
        }
        lines.insert(class.clone(), out.line);
    }
    let json: Vec<Value> = lines
        .values()
        .map(|l| {
            let mut v = l.to_json();
            if opts.record_primes
                && let Some(p) = primes.get(&l.class)
            {
                v[super::formats::CLASS_LINE_PRIMES_KEY] = p.clone();
            }
            v
        })
        .collect();
    write_lines(&bases, &json).map_err(|e| refuse("io", "-", e.to_string()))?;
    Ok(lines.into_values().collect())
}
