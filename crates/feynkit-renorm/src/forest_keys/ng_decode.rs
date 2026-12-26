//! THE DECODING CHECK of the tagged class-record reader for a model with a flavour group(a digest authenticates the
//! input, not the decoding): it checks what the fit consumes, the ASSEMBLED coefficients.
//!
//! # What is compared
//!
//! On a class record read by [`ClassRecordSource`] (through the run's binding, [`check_run`]), per key `(r, k)`:
//!
//! - THE READER: its assembled atom `sum_(j, word) value_(j, word) B_j F_word` ([`ClassRecordSource::class_atoms`],
//!   exactly what the fit's preparation consumes), expanded; each term split into its number, its INDEX PRODUCT (the
//!   group heads `T`, `delta`, `epsf` on gauge labels, the letters `y(a, b)` and `conj(y(b, a))` and `delta` on
//!   flavour labels) and the REST `R` (everything else: the value's Lorentz, Dirac, momentum and coupling structure and
//!   the powers of `N_g`, kept SYMBOLIC so that every power of `N_g` is compared on its own), `R` in the one canonical
//!   form of summed labels ([`canonical_term`], port vocabulary); each index product evaluated at EVERY component of
//!   the class's gauge and flavour slots (dense contraction, [`contract`]) with the projector's port tables and the
//!   values file's exact letter tables (`conj(y(b, a))` the complex conjugate of the entry, never the adjoint tensor);
//! - THE WITNESS, assembled separately from the WRITTEN record: per key with `k >= 1` and per invariant
//!   `(j, flavour, dimension_factor)` the written value, in the canonical form of summed labels, times the
//!   normalisation `-(16 pi^2 ratio / i)^order` (the class weight in the units of the order, `ratio` the header's
//!   `loop_ratio`), translated into the port's vocabulary ([`ClassRecordSource::to_port`], the value vocabulary only),
//!   split into numbers and `R`, `R` times `N_g^k` (`k` the written word's power plus the written dimension factor);
//!   times the written basis element `j` evaluated from the record's own basis expression (its `(leg, slot)`
//!   labels, the same tables) and the written word evaluated by `flavour_words::Alphabet::evaluate` on the projector
//!   tables (the evaluation the check of every class compares with the component contraction of the graphs).
//!
//! Per key, per `R`, per component, per embedding of `i`, in EVERY field of `exact::decision_fields` (the standard pair
//! and the independent pair; a disagreement of the fields is refused by its name), the two must be equal. Mismatches
//! (those of the first field) are counted (a run reports them all); a check that cannot run is refused by name:
//! `DecodeValues` (the values file), `DecodeAtom` (a factor or label the check cannot place, an index factor inside a
//! value, `pi` left after the normalisation), `UnboundDimension`, and the reader's own refusals.
//!
//! # The run ([`check_run`]): records bound to their classes
//!
//! The records are read ONLY through the fit's binding (`mu_ladder::binding`): the run's gate verdict admitted by
//! its pin, the plan by the verdict's `plan_sha256` and row for row, each record at `<classes>/<id>/class_record.json`
//! verified against the verdict's `class_record_sha256` of THAT id (`RecordNotTheBindings`, `MissingClass`,
//! `RecordNotNamed`), each class read once (`class ... read twice`); the record's legs must be the plan's legs of its
//! class (`ClassLegs`), and without a selection every generated class of the plan is checked exactly once
//! (`ClassCount`). "Classes checked" counts distinct plan classes.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use super::class_records::{ClassRecordSource, ReaderPlant};
use crate::exact::PrimeField;
use crate::flavour_words::FlavourFactor;
use crate::functional::{LabelKind, Leg, heads, label_factor, label_kind, parameter};
use crate::index_model::{Label, OpenLabel, Qi};
use crate::networks::build::NetModel;
use crate::networks::contract::{Arr, contract};
use crate::networks::formats::ClassLeg;
use crate::networks::project::{ClassProjector, FieldCtx};
use crate::summed_labels::{Vocabulary, canonical, canonical_term};

/// What the decoding check read and found in one class (or in a run, summed).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct DecodeCheck {
    /// Classes checked.
    pub classes: u64,
    /// Keys `(r, k)` compared.
    pub keys: u64,
    /// Rest parts `R` compared (per key).
    pub parts: u64,
    /// Components x parts x embeddings evaluated.
    pub evaluations: u64,
    /// Components x parts x embeddings where the reader's assembled coefficient and the witness differ.
    pub mismatches: u64,
    /// The first mismatch, described.
    pub first_mismatch: Option<String>,
}

impl DecodeCheck {
    /// Adds another class's counts.
    pub fn add(&mut self, other: &DecodeCheck) {
        self.classes += other.classes;
        self.keys += other.keys;
        self.parts += other.parts;
        self.evaluations += other.evaluations;
        self.mismatches += other.mismatches;
        if self.first_mismatch.is_none() {
            self.first_mismatch.clone_from(&other.first_mismatch);
        }
    }
}

/// The values of the check: the model with the file's set installed (N2's [`model_with_values`]), the set's name,
/// the multiplicity's value `N`, the exact tables of the letters (`Q(i)` entries, row-major) and the sha256 of the
/// file's bytes.
///
/// [`model_with_values`]: crate::networks::verify::model_with_values
pub struct DecodeValues {
    /// The model of the witness (the production model with the set installed in memory).
    pub model: NetModel,
    /// The set's name.
    pub set: String,
    /// The value of the multiplicity.
    pub n: u64,
    /// Letter tensor -> its exact entries.
    pub tables: BTreeMap<String, Vec<Vec<Qi>>>,
    /// sha256 of the file's bytes (as given and checked).
    pub sha256: String,
}

fn values_err(detail: impl Into<String>) -> String {
    format!("DecodeValues: {}", detail.into())
}

fn atom_err(detail: impl Into<String>) -> String {
    format!("DecodeAtom: {}", detail.into())
}

/// Reads the values file of the check (bytes bound by `sha256`) for the production model `model_text` whose
/// multiplicity is `multiplicity`: the tables of the model's LETTERS (the alphabet's tensors).
///
/// # Errors
///
/// `DecodeValues`: N2's refusals of the file (`flavour_values_digest`, `flavour_values`), no value of the
/// multiplicity, a letter table that is not a square matrix of `Q(i)` texts of size `N`.
pub fn read_values(model_text: &str, bytes: &[u8], sha256: &str, multiplicity: &str) -> Result<DecodeValues, String> {
    let (model, set) = crate::networks::verify::model_with_values(model_text, bytes, sha256)
        .map_err(|e| values_err(format!("[{}] {}", e.name, e.detail)))?;
    let v: serde_json::Value = serde_json::from_slice(bytes).map_err(|e| values_err(e.to_string()))?;
    let values = &v["values"];
    let n = values["dimensions"][multiplicity]
        .as_u64()
        .filter(|n| *n >= 1)
        .ok_or_else(|| values_err(format!("no value of {multiplicity} in the set {set}")))?;
    let alphabet = crate::networks::flavour::alphabet(&model)
        .map_err(|e| values_err(format!("[{}] {}", e.name, e.detail)))?
        .ok_or_else(|| values_err("the model has no flavour group"))?;
    let mut tables = BTreeMap::new();
    for name in alphabet.tensors.keys() {
        let rows = values[name.as_str()]["entries"]
            .as_array()
            .filter(|r| r.len() as u64 == n)
            .ok_or_else(|| values_err(format!("{name}: no table of {n} rows in the set {set}")))?;
        let mut m = Vec::new();
        for row in rows {
            let r: Vec<Qi> = row
                .as_array()
                .filter(|r| r.len() as u64 == n)
                .ok_or_else(|| values_err(format!("{name}: a row is not of length {n}")))?
                .iter()
                .map(|x| {
                    x.as_str()
                        .ok_or_else(|| values_err(format!("{name}: an entry is not a text")))
                        .and_then(|s| Qi::parse(s).map_err(|e| values_err(format!("{name}: {s:?}: {e}"))))
                })
                .collect::<Result<_, _>>()?;
            m.push(r);
        }
        tables.insert(name.clone(), m);
    }
    Ok(DecodeValues {
        model,
        set,
        n,
        tables,
        sha256: sha256.to_owned(),
    })
}

fn identity(n: usize) -> Arr {
    let mut a = Arr::zeros(&[n, n]);
    for k in 0..n {
        a.data[k * n + k] = 1;
    }
    a
}

/// The image of an exact `Q(i)` number for the image `i_img` of `i` (`conj`: the complex conjugate).
fn qi_image(field: &PrimeField, q: &Qi, i_img: u64, conj: bool) -> Result<u64, String> {
    let re = field.rational(&q.re).map_err(|e| atom_err(e.to_string()))?;
    let im = field.rational(&q.im).map_err(|e| atom_err(e.to_string()))?;
    let i = if conj { field.neg(i_img) } else { i_img };
    Ok(field.add(re, field.mul(im, i)))
}

/// The axes of a class: every gauge slot (of a declared SU(n) group of the tables) and every flavour slot of the
/// class legs, in leg and slot order, with its dimension under the tables.
fn class_axes(
    legs: &[ClassLeg],
    t: &FieldCtx,
    flavour_spaces: &BTreeSet<String>,
) -> Result<Vec<(OpenLabel, usize)>, String> {
    let mut out = Vec::new();
    for l in legs {
        for (s, info) in l.slots.iter().enumerate() {
            let gauge = info.group.as_ref().is_some_and(|g| t.port_t[0].contains_key(g));
            if !gauge && !flavour_spaces.contains(&info.space) {
                continue;
            }
            let dim = *t
                .dims
                .get(&info.space)
                .ok_or_else(|| atom_err(format!("leg {} slot {s}: space {} without dimension", l.leg, info.space)))?;
            out.push((OpenLabel { leg: l.leg, slot: s as u32 }, dim));
        }
    }
    Ok(out)
}

/// A tensor on some open axes (`labels`, each an axis of the class) broadcast to the full component vector over
/// `axes` (row-major); axes the tensor does not carry are constant.
fn broadcast(axes: &[(OpenLabel, usize)], labels: &[OpenLabel], arr: &Arr) -> Result<Vec<u64>, String> {
    let total: usize = axes.iter().map(|(_, d)| *d).product();
    let mut pos: Vec<Option<usize>> = vec![None; axes.len()];
    for (k, l) in labels.iter().enumerate() {
        let a = axes
            .iter()
            .position(|(x, _)| x == l)
            .ok_or_else(|| atom_err(format!("label {l:?} is no axis of the class")))?;
        if arr.dims[k] != axes[a].1 {
            return Err(atom_err(format!("label {l:?}: dimension {} against the axis's {}", arr.dims[k], axes[a].1)));
        }
        pos[a] = Some(k);
    }
    let mut strides = vec![1usize; arr.dims.len()];
    for k in (0..arr.dims.len().saturating_sub(1)).rev() {
        strides[k] = strides[k + 1] * arr.dims[k + 1];
    }
    let mut out = vec![0u64; total];
    let mut idx = vec![0usize; axes.len()];
    for v in out.iter_mut() {
        let mut sub = 0usize;
        for (a, p) in pos.iter().enumerate() {
            if let Some(k) = p {
                sub += idx[a] * strides[*k];
            }
        }
        *v = arr.data[sub];
        for a in (0..axes.len()).rev() {
            idx[a] += 1;
            if idx[a] < axes[a].1 {
                break;
            }
            idx[a] = 0;
        }
    }
    Ok(out)
}

/// The kind of a factor of an assembled term.
enum Factor {
    Number(Atom),
    Index(Atom),
    Rest(Atom),
}

/// Splits one term into numbers, index factors and the rest (module docs).
fn split_term(term: AtomView, letters: &BTreeMap<Symbol, String>) -> Result<Vec<Factor>, String> {
    let h = heads();
    let gauge = |v: AtomView| matches!(label_kind(v), Some(LabelKind::Adjoint | LabelKind::Fundamental));
    let flav = |v: AtomView| label_kind(v) == Some(LabelKind::Flavour);
    let is_letter = |v: AtomView| -> bool {
        let AtomView::Fun(f) = v else { return false };
        let a: Vec<AtomView> = f.iter().collect();
        letters.contains_key(&f.get_symbol()) && a.len() == 2 && flav(a[0]) && flav(a[1])
    };
    let is_index = |v: AtomView| -> bool {
        let AtomView::Fun(f) = v else { return false };
        let s = f.get_symbol();
        let a: Vec<AtomView> = f.iter().collect();
        if s == h.t {
            a.len() == 3 && a.iter().all(|x| gauge(*x))
        } else if s == h.delta {
            a.len() == 2 && ((gauge(a[0]) && gauge(a[1])) || (flav(a[0]) && flav(a[1])))
        } else if s == h.epsf {
            !a.is_empty() && a.iter().all(|x| gauge(*x))
        } else if s == Symbol::CONJ {
            a.len() == 1 && is_letter(a[0])
        } else {
            is_letter(v)
        }
    };
    let list: Vec<AtomView> = match term {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut out = Vec::new();
    for f in list {
        match f {
            AtomView::Num(_) => out.push(Factor::Number(f.to_owned())),
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                let k = match e {
                    AtomView::Num(_) => e.to_owned().to_canonical_string().parse::<u32>().ok(),
                    _ => None,
                };
                match k {
                    Some(k) if is_index(b) => {
                        for _ in 0..k {
                            out.push(Factor::Index(b.to_owned()));
                        }
                    }
                    _ => out.push(Factor::Rest(f.to_owned())),
                }
            }
            v if is_index(v) => out.push(Factor::Index(v.to_owned())),
            v => out.push(Factor::Rest(v.to_owned())),
        }
    }
    Ok(out)
}

/// The canonical text of a rest part (the one canonical form of summed labels, port vocabulary).
fn rest_key(rest: &[Atom]) -> Result<String, String> {
    let r = Atom::mul_many(rest.iter());
    Ok(canonical_term(r.as_view(), Vocabulary::Port)
        .map_err(|e| atom_err(format!("the canonical form of {r}: {e}")))?
        .to_canonical_string())
}

/// What the check evaluates with in one class.
struct Ctx<'a> {
    field: PrimeField,
    t: std::sync::Arc<FieldCtx>,
    values: &'a DecodeValues,
    axes: Vec<(OpenLabel, usize)>,
    /// The sample legs' gauge and flavour label (canonical text) -> its axis.
    open_of: BTreeMap<String, OpenLabel>,
    letters: BTreeMap<Symbol, String>,
}

impl Ctx<'_> {
    fn total(&self) -> usize {
        self.axes.iter().map(|(_, d)| *d).product()
    }

    /// An index product of the reader (its factors) at every component, embedding `e`.
    fn eval_index(&self, factors: &[Atom], e: usize) -> Result<Vec<u64>, String> {
        let h = heads();
        let i_img = self.t.i_img[e];
        let n = self.values.n as usize;
        let mut summed: BTreeMap<String, u32> = BTreeMap::new();
        let mut label = |v: AtomView| -> Label {
            let s = v.to_owned().to_canonical_string();
            match self.open_of.get(&s) {
                Some(o) => Label::Open(*o),
                None => {
                    let next = summed.len() as u32;
                    Label::Summed(*summed.entry(s).or_insert(next))
                }
            }
        };
        let group_of = |v: AtomView| -> Result<String, String> {
            label_factor(v).ok_or_else(|| atom_err(format!("the label {v} has no group")))
        };
        let mut list: Vec<(Arr, Vec<Label>)> = Vec::new();
        for f in factors {
            let AtomView::Fun(fun) = f.as_view() else {
                return Err(atom_err(format!("the index factor {f}")));
            };
            let s = fun.get_symbol();
            let a: Vec<AtomView> = fun.iter().collect();
            let arr = if s == h.t {
                let g = group_of(a[0])?;
                self.t.port_t[e].get(&g).cloned().ok_or_else(|| atom_err(format!("no T table of {g}")))?
            } else if s == h.epsf {
                let g = group_of(a[0])?;
                self.t.port_eps.get(&g).cloned().ok_or_else(|| atom_err(format!("no epsilon table of {g}")))?
            } else if s == h.delta {
                if label_kind(a[0]) == Some(LabelKind::Flavour) {
                    identity(n)
                } else {
                    let g = group_of(a[0])?;
                    let tt = self.t.port_t[e].get(&g).ok_or_else(|| atom_err(format!("no T table of {g}")))?;
                    match label_kind(a[0]) {
                        Some(LabelKind::Adjoint) => identity(tt.dims[0]),
                        _ => identity(tt.dims[1]),
                    }
                }
            } else {
                // a letter or the conjugate of one
                let (call, conj) = if s == Symbol::CONJ {
                    (a[0], true)
                } else {
                    (f.as_view(), false)
                };
                let AtomView::Fun(cf) = call else {
                    return Err(atom_err(format!("the index factor {f}")));
                };
                let name = self
                    .letters
                    .get(&cf.get_symbol())
                    .ok_or_else(|| atom_err(format!("the index factor {f}")))?;
                let table = self
                    .values
                    .tables
                    .get(name)
                    .ok_or_else(|| values_err(format!("no table of {name}")))?;
                let mut m = Arr::zeros(&[n, n]);
                for (r, row) in table.iter().enumerate() {
                    for (c, q) in row.iter().enumerate() {
                        m.data[r * n + c] = qi_image(&self.field, q, i_img, conj)?;
                    }
                }
                let args: Vec<Label> = cf.iter().map(&mut label).collect();
                list.push((m, args));
                continue;
            };
            let args: Vec<Label> = a.iter().map(|x| label(*x)).collect();
            list.push((arr, args));
        }
        let mut open: Vec<OpenLabel> = Vec::new();
        for (_, ls) in &list {
            for l in ls {
                if let Label::Open(o) = l
                    && !open.contains(o)
                {
                    open.push(*o);
                }
            }
        }
        let open_labels: Vec<Label> = open.iter().map(|o| Label::Open(*o)).collect();
        let arr = contract(&self.field, list, &open_labels).map_err(atom_err)?;
        broadcast(&self.axes, &open, &arr)
    }

    /// The written basis element of the record at every component, embedding `e`.
    fn eval_basis(&self, e: &crate::networks::formats::BasisElement, emb: usize) -> Result<Vec<u64>, String> {
        let i_img = self.t.i_img[emb];
        let mut out = vec![0u64; self.total()];
        for term in &e.expression {
            let mut dims: BTreeMap<Label, usize> = BTreeMap::new();
            let lab = |a: &crate::networks::formats::LabelRef| -> Label {
                match a {
                    crate::networks::formats::LabelRef::Open { leg, slot } => {
                        Label::Open(OpenLabel { leg: *leg, slot: *slot })
                    }
                    crate::networks::formats::LabelRef::Sum(m) => Label::Summed(*m),
                }
            };
            for (o, d) in &self.axes {
                dims.insert(Label::Open(*o), *d);
            }
            for f in &term.factors {
                let tt = self.t.port_t[emb].get(&f.group);
                match (f.head.as_str(), tt) {
                    ("T", Some(tt)) if f.args.len() == 3 => {
                        for (a, d) in f.args.iter().zip([tt.dims[0], tt.dims[1], tt.dims[2]]) {
                            dims.entry(lab(a)).or_insert(d);
                        }
                    }
                    ("epsf", Some(tt)) => {
                        for a in &f.args {
                            dims.entry(lab(a)).or_insert(tt.dims[1]);
                        }
                    }
                    _ => {}
                }
            }
            for _ in 0..=term.factors.len() {
                for f in term.factors.iter().filter(|f| f.head == "delta" && f.args.len() == 2) {
                    let (x, y) = (lab(&f.args[0]), lab(&f.args[1]));
                    if let Some(d) = dims.get(&x).or_else(|| dims.get(&y)).copied() {
                        dims.entry(x).or_insert(d);
                        dims.entry(y).or_insert(d);
                    }
                }
            }
            let mut list: Vec<(Arr, Vec<Label>)> = Vec::new();
            for f in &term.factors {
                let args: Vec<Label> = f.args.iter().map(lab).collect();
                let arr = match f.head.as_str() {
                    "T" => self.t.port_t[emb]
                        .get(&f.group)
                        .cloned()
                        .ok_or_else(|| atom_err(format!("basis {}: no T table of {}", e.name, f.group)))?,
                    "epsf" => self
                        .t
                        .port_eps
                        .get(&f.group)
                        .cloned()
                        .ok_or_else(|| atom_err(format!("basis {}: no epsilon table of {}", e.name, f.group)))?,
                    "delta" => identity(
                        *dims
                            .get(&args[0])
                            .ok_or_else(|| atom_err(format!("basis {}: a delta without a dimension", e.name)))?,
                    ),
                    hd => return Err(atom_err(format!("basis {}: head {hd}", e.name))),
                };
                list.push((arr, args));
            }
            let mut open: Vec<OpenLabel> = Vec::new();
            for (_, ls) in &list {
                for l in ls {
                    if let Label::Open(o) = l
                        && !open.contains(o)
                    {
                        open.push(*o);
                    }
                }
            }
            let open_labels: Vec<Label> = open.iter().map(|o| Label::Open(*o)).collect();
            let c = qi_image(&self.field, &term.coef, i_img, false)?;
            let v = if list.is_empty() {
                vec![1u64; self.total()]
            } else {
                let arr = contract(&self.field, list, &open_labels).map_err(atom_err)?;
                broadcast(&self.axes, &open, &arr)?
            };
            for (o, x) in out.iter_mut().zip(&v) {
                *o = self.field.add(*o, self.field.mul(c, *x));
            }
        }
        Ok(out)
    }
}

/// One rest part's contributions: (number, what it multiplies).
type Parts<K> = BTreeMap<(u32, u32), BTreeMap<String, Vec<(Atom, K)>>>;

/// The decoding check of one class (module documentation): the reader `src` (its plant included), the class in
/// class leg order, the sample legs `legs` (the port model's standard legs of the class), the values `values`.
///
/// The decision fields on the `sm_ng` path (the boundary `sm_ng.reader_decoding` of [`crate::ng_cert`]): the
/// comparison runs in every field of [`crate::exact::decision_fields`] (the standard pair AND the independent
/// pair): equal needs equal in every field; mismatches in the first field are final (reported as the check's
/// mismatches, the counts are those of the first field); a disagreement of the fields is refused by its name.
/// The records' coefficients were produced inside the engine's window (`exact::RECONSTRUCTION_PRIMES`).
///
/// # Errors
///
/// The reader's refusals; `DecodeAtom`; `DecodeValues`; `UnboundDimension`; the projector's refusals (named); a
/// refusal of the fields (`FieldsDisagree`, ...).
pub fn decode_check(
    src: &ClassRecordSource<'_>,
    class: &[String],
    legs: &[Leg],
    values: &DecodeValues,
) -> Result<DecodeCheck, String> {
    let mut first: Option<DecodeCheck> = None;
    crate::ng_cert::decide(
        crate::ng_cert::Boundary::ReaderDecoding,
        &crate::ng_cert::Producer::Window(crate::exact::RECONSTRUCTION_PRIMES),
        |i, field| -> Result<bool, String> {
            let d = decode_check_in(src, class, legs, values, field)?;
            let equal = d.mismatches == 0;
            if i == 0 {
                first = Some(d);
            }
            Ok(equal)
        },
        |e| format!("class {class:?}: the decoding check: {e}"),
    )?;
    first.ok_or_else(|| format!("class {class:?}: the decoding check evaluated no field"))
}

/// [`decode_check`] in ONE field.
fn decode_check_in(
    src: &ClassRecordSource<'_>,
    class: &[String],
    legs: &[Leg],
    values: &DecodeValues,
    field: &PrimeField,
) -> Result<DecodeCheck, String> {
    let field = field.clone();
    let rec = src.record(class).ok_or_else(|| format!("class {class:?}: no class record"))?;
    let header = &rec.header;
    let words = src
        .flavour_reading(class)
        .ok_or_else(|| format!("class {}: no flavour reading (a model without a flavour group)", header.class))?;
    let multiplicity = src
        .multiplicity()
        .ok_or_else(|| format!("class {}: the reader has no multiplicity", header.class))?
        .to_owned();
    let model = src.model();
    let ng = Atom::var(parameter(model, &multiplicity).map_err(|e| atom_err(e.to_string()))?);
    // the tables: N2's projector under the installed set
    let proj = ClassProjector::new(&values.model, &header.class, &header.legs, &values.set)
        .map_err(|e| format!("[{}] {}", e.name, e.detail))?;
    let t = proj.tables(&field).map_err(|e| format!("[{}] {}", e.name, e.detail))?;
    let flavour_spaces: BTreeSet<String> = words.alphabet.spaces.keys().cloned().collect();
    let axes = class_axes(&header.legs, &t, &flavour_spaces)?;
    // the sample legs' labels -> the class's axes, by the slot's group and kind (gauge) or the flavour slot
    let mut open_of: BTreeMap<String, OpenLabel> = BTreeMap::new();
    for (k, l) in legs.iter().enumerate() {
        let cl = header
            .legs
            .iter()
            .find(|x| x.leg as usize == k + 1)
            .ok_or_else(|| atom_err(format!("no class leg {}", k + 1)))?;
        for a in &l.labels {
            let v = a.as_view();
            let found: Vec<usize> = match label_kind(v) {
                Some(kind @ (LabelKind::Adjoint | LabelKind::Fundamental)) => {
                    let g = label_factor(v);
                    cl.slots
                        .iter()
                        .enumerate()
                        .filter(|(_, s)| {
                            s.group == g
                                && match kind {
                                    LabelKind::Adjoint => s.rep.as_deref() == Some("A"),
                                    _ => matches!(s.rep.as_deref(), Some("F" | "Fbar")),
                                }
                        })
                        .map(|(s, _)| s)
                        .collect()
                }
                Some(LabelKind::Flavour) => cl
                    .slots
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| flavour_spaces.contains(&s.space))
                    .map(|(s, _)| s)
                    .collect(),
                _ => continue,
            };
            match found.as_slice() {
                [s] => {
                    open_of.insert(a.to_canonical_string(), OpenLabel { leg: cl.leg, slot: *s as u32 });
                }
                _ => return Err(atom_err(format!("leg {} ({}): the label {a} matches {} slots", cl.leg, l.field, found.len()))),
            }
        }
    }
    let mut letters: BTreeMap<Symbol, String> = BTreeMap::new();
    for name in words.alphabet.tensors.keys() {
        if let Ok(s) = parameter(model, name) {
            letters.insert(s, name.clone());
        }
    }
    let ctx = Ctx {
        field: field.clone(),
        t: t.clone(),
        values,
        axes,
        open_of,
        letters,
    };

    // THE READER: the assembled atoms the fit consumes
    let (_, atoms) = src.class_atoms(class, legs).map_err(|e| e.to_string())?;
    let mut index_products: BTreeMap<String, Vec<Atom>> = BTreeMap::new();
    let mut reader: Parts<String> = BTreeMap::new();
    for ((r, k), atom) in &atoms {
        let key = (u32::try_from(*r).map_err(|_| atom_err("a negative r"))?, u32::try_from(*k).map_err(|_| atom_err("a negative k"))?);
        let slot = reader.entry(key).or_default();
        let e = atom.expand();
        let terms: Vec<AtomView> = match e.as_view() {
            AtomView::Add(a) => a.iter().collect(),
            _ if e.is_zero() => vec![],
            v => vec![v],
        };
        for term in terms {
            let mut num = Atom::num(1);
            let mut idx = Vec::new();
            let mut rest = Vec::new();
            for f in split_term(term, &ctx.letters)? {
                match f {
                    Factor::Number(a) => num = &num * &a,
                    Factor::Index(a) => idx.push(a),
                    Factor::Rest(a) => rest.push(a),
                }
            }
            let ik = Atom::mul_many(idx.iter()).to_canonical_string();
            index_products.entry(ik.clone()).or_insert(idx);
            slot.entry(rest_key(&rest)?).or_default().push((num, ik));
        }
    }

    // THE WITNESS: assembled from the written record
    let ratio = Atom::parse(&header.loop_ratio, "feynkit_renorm_forest", Default::default())
        .map_err(|e| atom_err(format!("loop_ratio {}: {e}", header.loop_ratio)))?;
    let pi = Atom::var(Symbol::PI);
    let norm = (Atom::num(-1)
        * (Atom::num(16) * pi.pow(Atom::num(2)) * ratio / Atom::i()).pow(Atom::num(i64::from(header.order))))
    .expand();
    let mut witness: Parts<(usize, String)> = BTreeMap::new();
    let mut words_of: BTreeMap<String, FlavourFactor> = BTreeMap::new();
    for key in &rec.keys {
        if key.k == 0 {
            continue;
        }
        for iv in &key.by_invariant {
            let text = iv
                .flavour
                .as_deref()
                .ok_or_else(|| atom_err(format!("key ({}, {}) j {}: no flavour text", key.r, key.k, iv.j)))?;
            let written = FlavourFactor::parse(text).map_err(|e| e.to_string())?;
            let power = witness_power(&written, &iv.dimension_factor, &multiplicity, &header.class)?;
            let structure = FlavourFactor {
                powers: BTreeMap::new(),
                structure: written.structure.clone(),
            };
            let wk = structure.to_string();
            words_of.entry(wk.clone()).or_insert(structure);
            let raw = Atom::parse(&iv.value, "feynkit_renorm_forest", Default::default())
                .map_err(|e| atom_err(format!("key ({}, {}) j {}: {e}", key.r, key.k, iv.j)))?;
            let value = if crate::summed_labels::form_disabled() {
                raw
            } else {
                canonical(&raw, Vocabulary::Forest).map_err(|e| atom_err(e.to_string()))?
            };
            let value = (value * &norm).expand();
            if value.is_zero() {
                continue;
            }
            if value.contains_symbol(Symbol::PI) {
                return Err(atom_err(format!("key ({}, {}) j {}: pi left after the normalisation", key.r, key.k, iv.j)));
            }
            let port = src.to_port(class, legs, &value).map_err(|e| e.to_string())?.expand();
            let terms: Vec<AtomView> = match port.as_view() {
                AtomView::Add(a) => a.iter().collect(),
                _ if port.is_zero() => vec![],
                v => vec![v],
            };
            let slot = witness.entry((key.r, key.k)).or_default();
            for term in terms {
                let mut num = Atom::num(1);
                let mut rest = Vec::new();
                for f in split_term(term, &ctx.letters)? {
                    match f {
                        Factor::Number(a) => num = &num * &a,
                        Factor::Index(a) => {
                            return Err(atom_err(format!("key ({}, {}) j {}: an index factor {a} in a value", key.r, key.k, iv.j)));
                        }
                        Factor::Rest(a) => rest.push(a),
                    }
                }
                for _ in 0..power {
                    rest.push(ng.clone());
                }
                slot.entry(rest_key(&rest)?).or_default().push((num, (iv.j, wk.clone())));
            }
        }
    }

    // the comparison, per embedding
    let mut out = DecodeCheck {
        classes: 1,
        ..Default::default()
    };
    let keys: BTreeSet<(u32, u32)> = reader.keys().chain(witness.keys()).copied().collect();
    out.keys = keys.len() as u64;
    let total = ctx.total();
    let ns = words.starts.len();
    let ne = words.ends.len();
    let fl_axes: Vec<OpenLabel> = words.starts.iter().chain(&words.ends).map(|(o, _)| *o).collect();
    let shape = vec![values.n as usize; ns + ne];
    let starts: Vec<usize> = (0..ns).collect();
    let ends: Vec<usize> = (ns..ns + ne).collect();
    let symbols = BTreeMap::from([(multiplicity.clone(), values.n)]);
    let empty = BTreeMap::new();
    for e in 0..t.i_img.len() {
        let i_img = t.i_img[e];
        let mut idx_vec: BTreeMap<&str, Vec<u64>> = BTreeMap::new();
        for (k, f) in &index_products {
            idx_vec.insert(k.as_str(), ctx.eval_index(f, e)?);
        }
        let mut basis_vec: BTreeMap<usize, Vec<u64>> = BTreeMap::new();
        for el in &rec.basis.elements {
            basis_vec.insert(el.j, ctx.eval_basis(el, e)?);
        }
        let mut word_vec: BTreeMap<&str, Vec<u64>> = BTreeMap::new();
        for (k, w) in &words_of {
            let arr = words
                .alphabet
                .evaluate(w, &field, &symbols, &t.declared[e], &starts, &ends, &shape)
                .map_err(|x| x.to_string())?;
            word_vec.insert(k.as_str(), broadcast(&ctx.axes, &fl_axes, &arr)?);
        }
        for key in &keys {
            let rr = reader.get(key).unwrap_or(&empty);
            let ww = witness.get(key);
            let parts: BTreeSet<&String> = rr.keys().chain(ww.into_iter().flat_map(|w| w.keys())).collect();
            if e == 0 {
                out.parts += parts.len() as u64;
            }
            for part in parts {
                let mut have = vec![0u64; total];
                for (num, ik) in rr.get(part).into_iter().flatten() {
                    let c = crate::fingerprint::number_image(&field, i_img, num.as_view()).map_err(|x| atom_err(x.to_string()))?;
                    let v = &idx_vec[ik.as_str()];
                    for (h, x) in have.iter_mut().zip(v) {
                        *h = field.add(*h, field.mul(c, *x));
                    }
                }
                let mut want = vec![0u64; total];
                for (num, (j, wk)) in ww.and_then(|w| w.get(part)).into_iter().flatten() {
                    let c = crate::fingerprint::number_image(&field, i_img, num.as_view()).map_err(|x| atom_err(x.to_string()))?;
                    let b = basis_vec
                        .get(j)
                        .ok_or_else(|| atom_err(format!("j {j} is not an element of the written basis")))?;
                    let w = &word_vec[wk.as_str()];
                    for ((x, bb), ww) in want.iter_mut().zip(b).zip(w) {
                        *x = field.add(*x, field.mul(c, field.mul(*bb, *ww)));
                    }
                }
                for (c, (h, w)) in have.iter().zip(&want).enumerate() {
                    out.evaluations += 1;
                    if h != w {
                        out.mismatches += 1;
                        if out.first_mismatch.is_none() {
                            out.first_mismatch = Some(format!(
                                "class {} key ({}, {}) part {:.120}: component {c} embedding {e}: the reader {h}, the witness {w}",
                                header.class, key.0, key.1, part
                            ));
                        }
                    }
                }
            }
        }
    }
    Ok(out)
}

/// The input of [`check_run`]: the port model and the model file, the run's binding (its gate verdict and pin, the
/// plan), the directory of its class records, an optional selection of class ids and the reader's plant.
pub struct RunInput<'a> {
    /// The port model (`sm_ng` sampled).
    pub port: &'a crate::spec::Model,
    /// The model file's text.
    pub model_text: &'a str,
    /// The gate verdict's bytes.
    pub verdict: &'a [u8],
    /// Its pin (sha256).
    pub verdict_pin: &'a str,
    /// The plan's text.
    pub plan_text: &'a str,
    /// `<classes>/<id>/class_record.json`.
    pub classes_dir: &'a Path,
    /// The class ids to check (`None`: every record the binding names).
    pub ids: Option<&'a [String]>,
    /// The reader's plant (a control of the check only).
    pub plant: ReaderPlant,
}

/// What [`check_run`] found: per class (its id) the check or its refusal, the total, the plan's classes.
pub struct RunCheck {
    /// Per class id: the check or the refusal.
    pub per_class: Vec<(String, Result<DecodeCheck, String>)>,
    /// The sum over the checked classes.
    pub total: DecodeCheck,
    /// The plan's generated classes.
    pub plan_generated: usize,
}

/// The selected-class mode of [`check_run`]: the classes bound and checked are exactly the ids asked for.
///
/// # Errors
///
/// `ClassCount` naming the ids asked for and not checked, and the classes checked and not asked for.
pub fn selected_classes_seen(ids: &[String], seen: &BTreeSet<String>) -> Result<(), String> {
    let asked: BTreeSet<String> = ids.iter().cloned().collect();
    if asked != *seen {
        let missing: Vec<&String> = asked.difference(seen).collect();
        let extra: Vec<&String> = seen.difference(&asked).collect();
        return Err(format!(
            "ClassCount: the selected classes are not the classes checked: asked and not checked {missing:?}, checked and not asked {extra:?} (refused)"
        ));
    }
    Ok(())
}

/// The witness's power of the multiplicity of one invariant: the written word's powers and the record's dimension
/// factor, each of the multiplicity, summed without overflow.
///
/// # Errors
///
/// `UnboundDimension`: another symbol, or a sum beyond `u32`.
pub fn witness_power(
    written: &FlavourFactor,
    dimension_factor: &BTreeMap<String, u32>,
    multiplicity: &str,
    class: &str,
) -> Result<u32, String> {
    let mut power = 0u32;
    for (s, p) in written.powers.iter().chain(dimension_factor.iter()) {
        if s != multiplicity {
            return Err(format!("UnboundDimension: {s} in class {class}"));
        }
        power = power
            .checked_add(*p)
            .ok_or_else(|| format!("UnboundDimension: class {class}: a power of {multiplicity} beyond u32"))?;
    }
    Ok(power)
}

/// The decoding check of a run (module documentation, "The run"): every record read through the fit's binding.
///
/// # Errors
///
/// The binding's refusals (`BindingNotThePin`, `VerdictNotThePlans`, `RecordNotTheBindings`, `MissingClass`,
/// `RecordNotNamed`, a class read twice, ...), `ClassLegs`, `ClassCount`, the plan's format.
pub fn check_run(input: &RunInput<'_>, values: &DecodeValues) -> Result<RunCheck, String> {
    use crate::group_plan::plan3::{ClassStatus, Plan3};
    use crate::mu_ladder::binding::{BindingInput, VerifiedBinding};
    let plan = Plan3::read(input.plan_text).map_err(|e| format!("the plan: {e}"))?;
    let b = VerifiedBinding::admit(
        &BindingInput {
            bytes: input.verdict,
            pin: input.verdict_pin,
        },
        u32::try_from(plan.header.order).map_err(|_| "the plan's order".to_owned())?,
    )?;
    // Only a run's gate verdict binds the check (a rehearsal index skips the plan's digest and rows)
    if b.kind() != crate::mu_ladder::binding::BindingKind::GateVerdict {
        return Err(format!(
            "BindingKind: the decoding check reads records only through a run's gate verdict; the binding is the {} (refused)",
            b.kind().as_str()
        ));
    }
    b.check_plan(&crate::group_graphs::sha256_hex(input.plan_text.as_bytes()))?;
    b.check_plan_rows(&plan)?;
    let records = b.read_records(input.classes_dir, input.ids)?;
    let mut bound = b.bind_records(input.port, input.model_text, &records)?;
    bound.set_reader_plant(input.plant);
    let generated: Vec<&crate::group_plan::plan3::Plan3Class> =
        plan.classes.iter().filter(|c| c.status == Some(ClassStatus::Generated)).collect();
    let mut per_class = Vec::new();
    let mut total = DecodeCheck::default();
    let mut seen: BTreeSet<String> = BTreeSet::new();
    for class in bound.classes_in_given_order().to_vec() {
        let h = bound.header(&class).ok_or("the binding: no header")?;
        let id = h.class.clone();
        if !seen.insert(id.clone()) {
            return Err(format!("ClassCount: class {id} bound twice (refused)"));
        }
        let pc = generated
            .iter()
            .find(|c| c.id == id)
            .ok_or_else(|| format!("ClassLegs: class {id} is no generated class of the plan (refused)"))?;
        let rec_fields: Vec<&str> = h.legs.iter().map(|l| l.particle.as_str()).collect();
        let plan_fields: Vec<&str> = pc.legs.iter().map(|l| l.field.as_str()).collect();
        if rec_fields != plan_fields || class.iter().map(String::as_str).collect::<Vec<_>>() != plan_fields {
            return Err(format!(
                "ClassLegs: class {id}: the record's legs {rec_fields:?}, the plan's {plan_fields:?} (refused)"
            ));
        }
        let legs = crate::functional::standard_legs(input.port.fields(), &class).map_err(|e| e.to_string())?;
        let r = decode_check(bound.reader(), &class, &legs, values);
        if let Ok(d) = &r {
            total.add(d);
        }
        per_class.push((id, r));
    }
    match input.ids {
        None if seen.len() != generated.len() => {
            return Err(format!(
                "ClassCount: {} classes bound, the plan has {} generated classes (refused)",
                seen.len(),
                generated.len()
            ));
        }
        Some(ids) => selected_classes_seen(ids, &seen)?,
        None => {}
    }
    Ok(RunCheck {
        per_class,
        total,
        plan_generated: generated.len(),
    })
}
