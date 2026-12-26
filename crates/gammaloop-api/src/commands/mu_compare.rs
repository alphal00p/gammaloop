//! `gammaloop-mu-compare`: THE MULTIPLET FORMULATION AGAINST THE COMPONENT ROUTE, by value.
//!
//! Nothing here is a second implementation of something that exists: the files are read by the strict readers of
//! `feynkit_renorm::networks::formats` (`ClassRecord::read`, `ContractedLine::read`, `NetworksLine::read`); every
//! record read as class data passes THE admission function `feynkit_renorm::record_admission::admit_record`; labels are
//! moved by the engine's relabelling `gammalooprs::uv::relabel::relabel_keys` (legs renamed, the eliminated momentum
//! re-expressed, the scheme's canonical form); group tensors are evaluated by the port's `GroupEvaluator`, native
//! colour is translated by the port's `forest_keys::to_package` (Idenso's `t(a,i,j)` -> the port's `T(a,j,i)`,
//! `f(a,b,c)` -> `f(a,c,b)`: the native side read in Idenso's convention, row on the colour-3 leg); graphs are mapped
//! by the port's `group_graphs::multiplet_key`; values are compared by the engine's own equality
//! (`compare_records::values_equal_explained`: expanded difference, summed labels, the scheme's canonical form, the
//! exact reduction), never as text; networks are rebuilt by the DOT-only mode's builder (`NetModel::build_graph`).
//!
//! # The comparison (`compare`)
//! The CLASS side is a class record `gamma5.multiplet.class/1` (the multiplet route, or the declared arm of rung 0) with
//! its model: per key `(r, k)` and basis element `j` a value `v_j` (the `/2` text); the class datum is the tensor
//! `D = sum_j v_j B_j` on the class legs. The COMPONENT side is the component route: per component tuple `t` of the
//! class (every choice of components of the class fields, `Scheme::component_tuples`), the group record of `t` and its
//! per-graph records, or the generator's proof that `t` has no graph.
//! - Expansion at a tuple: the open slots of the class are split into the slots of the NATIVE group (colour on the
//!   component side, `--native-colour G`; none for a class without it) and the others. The others are fixed at the
//!   components of `t` (the component model's `multiplet.components`, 1-based per group, cross-checked against
//!   `reverse_map.particles[..].components`); the native slots stay open. Both sides are then projected onto one basis
//!   of the invariant tensors of the native group on the native slots (the port's spanning set `bases::group_tensors`,
//!   its lexicographically first independent subset): the class side as `M_g(t) = sum_j v_j alpha_{j,g}(t)` with
//!   `alpha_{j,g}(t)` the coordinates of `B_j` sliced at `t`; the component side term by term, each term's native
//!   colour factor translated by `to_package` and projected, its remaining factor kept in the engine's form:
//!   `N_g(t) = sum_terms rest x c_g(colour)`. Without a native group the basis is the number 1 and `M(t)` is the plain
//!   expansion `sum_j v_j B_j(t)`. Every coordinate is exact: `GF(p)` in both embeddings of `i` (the conjugate one with
//!   transposed generators), real and imaginary parts split, rationals reconstructed over primes and confirmed by one
//!   more; a target outside the span of the basis (a non-invariant colour factor, a residual) or a dependent basis is
//!   a refusal by name, never a fallback. (The `sqrt 3` of SU(3): the Galois conjugation `sqrt 3 -> -sqrt 3` negates
//!   adjoint component 8 on both the basis and the target arrays alike, so a coordinate is the same in both
//!   embeddings by construction.)
//! - Labels: the component record's legs are joined to the class legs by the generator's process order (incoming,
//!   i.e. non-negative PDG code, first: `relabel::class_leg_of_momentum`), its particle checked; its momenta and
//!   half-edges renamed to those of the class record's legs (header `legs[].momentum`, `hedge`) by `relabel_keys`; with
//!   `--members` every permutation `pi` of identical class legs is also taken (the member `m[i] = t[pi[i]]` of the
//!   tuple's record, the sign of `pi` on the Grassmann-odd legs) and compared with the class side at `m`: the per-tuple
//!   comparison through the engine's relabelling.
//! - A tuple whose generator output has no graph: the class side must expand to exactly zero there.
//! - Per graph (`--contracted` and `--multiplet-dots`): every graph of both sides gets its `multiplet_key`; per tuple
//!   and key, the class side's graphs of that key (contracted records, expanded) against the sum of the component
//!   graphs of that key in `t`. The map is CHECKED: a component graph whose key no class-side graph has is a refusal
//!   (`unmapped_component_graph`); keys held by several class-side graphs are compared as one group and named; a class
//!   graph without component graph at `t` must expand to zero; and the inputs reproduce the class level (the weighted
//!   sum of the per-graph records equals the group record, `(-1)^(order - loops)`, on both sides).
//! - Every difference is LOCATED: class, tuple, `(r, k)`, native coordinate `g`, and at graph level the key with its
//!   class-side graph ids.
//!
//! # Bose symmetry (`bose`)
//! For every permutation `pi` of identical class legs (same class field, same state) the class record's keys of each
//! element are relabelled by `relabel_keys` (the labels of leg `pi[i]` renamed to those of leg `i`, the eliminated
//! momentum re-expressed, the sign of `pi` on the Grassmann-odd legs) and the coordinates mapped through the basis
//! permuted with the legs (`B_j` with leg `m` read as leg `pi^-1(m)` equals `sum_k P_kj B_k`, `P` exact): the record is
//! Bose symmetric iff `sign sum_j P_kj relabel(v_j) = v_k` for every `k`. (`relabel.rs` leaves group factors untouched;
//! the relabelling of a contracted record also permutes the coordinates.)
//!
//! # The contraction check against graph and model (`d3`)
//! Every line of `networks.jsonl` (and every decoration of a contracted record) is rebuilt from its DOT and the model
//! by the DOT-only mode's builder and compared in full (network sha256, canonical bytes, terms, legs, occurrences).
//!
//! # Plants (`plant`, `--plant`)
//! Data-level plants are written by `plant` (a graph's contracted values negated; two coordinates of a class record
//! exchanged; production's transposition plant's coordinates spliced into a DOT-only directory); `--plant
//! remap_eliminated` hands `relabel_keys` one extra leg, so that the eliminated momentum is renamed but never
//! re-expressed (the plant); `d3 --plant` plants the three faults into one line.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

use eyre::{Result, WrapErr, eyre};
use feynkit_renorm::exact::{ExactError, FieldArray, FieldMatrix, PrimeField, PrimeSequence, reconstruct_rationals_over};
use feynkit_renorm::fields::Space;
use feynkit_renorm::fingerprint::ISign;
use feynkit_renorm::forest_keys::{ForestCouplings, ForestLegs, to_package};
use feynkit_renorm::functional::{Leg as PortLeg, fresh, heads, label};
use feynkit_renorm::group_graphs::{Scheme, dot, multiplet_key};
use feynkit_renorm::groups::explicit::GroupEvaluator;
use feynkit_renorm::groups::{GaugeFactor, GaugeGroup, Rep};
use feynkit_renorm::index_model::Qi;
use feynkit_renorm::networks::formats::{
    BasisTerm, ClassHeader, ClassLeg, ClassRecord, ContractedLine, CoordinatesLine, LabelRef, NetworksLine, ValueForm,
};
use feynkit_renorm::record_admission::admit_record;
use gammalooprs::model::Model;
use gammalooprs::uv::UVgenerationSettings;
use gammalooprs::uv::relabel::{Leg as RLeg, class_leg_of_momentum, legs_of, relabel_keys, restricted_sign};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder};
use symbolica::domains::rational::Rational;

use crate::commands::compare_records::{bmhv_settings, load_model, parse_value, read_records, values_equal_explained};

/// The schema of every report this tool writes.
pub const REPORT_SCHEMA: &str = "gamma5.multiplet.mu_compare/1";

/// The most primes a reconstruction may use (the last one confirms).
const MAX_PRIMES: usize = 8;

/// A refusal by name.
fn refused(name: &str, detail: impl std::fmt::Display) -> eyre::Report {
    eyre!("REFUSED [{name}] {detail}")
}

/// Keys of one record by `(r, k)`, with one value per basis element (a component record: one value).
pub type KeysJ = BTreeMap<(u32, u32), Vec<Atom>>;

/// A computation in one prime: (field, the plus embedding, the conjugate one) -> the images in each.
pub type Embeddings<'a> = dyn Fn(&PrimeField, &GroupEvaluator, &GroupEvaluator) -> Result<(Vec<u64>, Vec<u64>)> + 'a;

/// (member, tuple, graph id or `None` for the group record).
type MovedKey = (usize, usize, Option<String>);

/// The plants of this tool (never in production).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Plant {
    /// Production.
    #[default]
    None,
    /// `relabel_keys` is handed one extra leg: the eliminated momentum is renamed and never re-expressed.
    RemapEliminated,
}

impl Plant {
    /// The plant of a name.
    pub fn from_name(name: &str) -> Result<Self> {
        match name {
            "none" => Ok(Plant::None),
            "remap_eliminated" => Ok(Plant::RemapEliminated),
            other => Err(eyre!("unknown plant {other:?} (remap_eliminated)")),
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Files
// ---------------------------------------------------------------------------------------------------------------

fn read_json(path: &Path) -> Result<Value> {
    let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    serde_json::from_str(&text).wrap_err_with(|| format!("'{}' is not JSON", path.display()))
}

fn read_jsonl(path: &Path) -> Result<Vec<Value>> {
    let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str(l).wrap_err_with(|| format!("{}: a line that is not JSON", path.display())))
        .collect()
}

/// sha256 (lower-case hex) of a file's bytes.
pub fn file_sha256(path: &Path) -> Result<String> {
    let bytes = fs::read(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
    Ok(feynkit_renorm::group_graphs::sha256_hex(&bytes))
}

/// The index-model fingerprint of a model file (`None`: the file has no block).
pub fn block_fingerprint(text: &str) -> Result<Option<String>> {
    let v: Value = serde_json::from_str(text).wrap_err("the model is not JSON")?;
    Ok(v.pointer(feynkit_renorm::index_model::BLOCK_POINTER).map(feynkit_renorm::index_model::fingerprint))
}

fn dot_files(dir: &Path, out: &mut BTreeMap<String, PathBuf>) -> Result<()> {
    for e in fs::read_dir(dir).wrap_err_with(|| format!("could not list '{}'", dir.display()))? {
        let p = e?.path();
        if p.is_dir() {
            dot_files(&p, out)?;
        } else if p.extension().is_some_and(|x| x == "dot") {
            let id = p.file_stem().and_then(|s| s.to_str()).unwrap_or_default().to_owned();
            if let Some(prev) = out.insert(id.clone(), p.clone()) {
                return Err(eyre!("graph {id} has two DOT files: {} and {}", prev.display(), p.display()));
            }
        }
    }
    Ok(())
}

fn qi_atom(q: &Qi) -> Atom {
    Atom::num(q.re.clone()) + Atom::num(q.im.clone()) * Atom::i()
}

fn keys_of_record(record: &Value, what: &str) -> Result<BTreeMap<(u32, u32), Atom>> {
    let mut out = BTreeMap::new();
    for k in record["keys"].as_array().ok_or_else(|| eyre!("{what}: no keys"))? {
        // exact integers (targeted port, guard 5): THE key reader (`direct_admission::key_coordinate`) in place of
        // `as u32` (r = 2^32 was read as r = 0)
        let (Some((r, kk)), Some(text)) = (feynkit_renorm::direct_admission::key_coordinate(k), k["value"].as_str())
        else {
            return Err(eyre!("{what}: a key without a coordinate (r, k) of u32 or a value: {k}"));
        };
        if out.insert((r, kk), parse_value(text)?).is_some() {
            return Err(eyre!("{what}: key ({r},{kk}) twice"));
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------------------------
// The class side
// ---------------------------------------------------------------------------------------------------------------

/// One graph of the class side (a contracted record).
#[derive(Clone, Debug)]
pub struct ClassGraphValues {
    /// Loop count.
    pub loops: u32,
    /// Per key, per basis element.
    pub keys: KeysJ,
}

/// A class record with its model (the multiplet route, or the declared arm of rung 0).
pub struct ClassSide {
    /// The class record's path.
    pub path: PathBuf,
    /// The record (strict reader).
    pub record: ClassRecord,
    /// The model file.
    pub model_path: PathBuf,
    /// The engine's model.
    pub model: Model,
    /// The index-model fingerprint of the model file.
    pub fingerprint: String,
    /// Per key, per basis element.
    pub keys: KeysJ,
    /// Per class leg (0-based): the record's flow is `sink`.
    pub sink: Vec<bool>,
}

fn invariant_values(n: usize, items: impl Iterator<Item = (usize, bool, String)>, what: &str) -> Result<Vec<Atom>> {
    let mut v = vec![Atom::Zero; n];
    for (j, unbound, text) in items {
        if unbound {
            return Err(refused("dimension_factor", format!("{what}: a value with an unbound dimension factor or a flavour factor (not compared here)")));
        }
        if j >= n {
            return Err(eyre!("{what}: element {j} outside the basis of {n}"));
        }
        v[j] = &v[j] + &parse_value(&text)?;
    }
    Ok(v)
}

/// The form of a file this comparison reads: the comparison handles no flavour words, so it reads the `/1` form
/// only, and a model with a flavour group is refused (`flavour`), never read as a model without one.
fn plain_form(model_text: &str) -> Result<ValueForm<'static>> {
    let v: Value = serde_json::from_str(model_text).wrap_err("the model is not JSON")?;
    let block = feynkit_renorm::index_model::IndexModel::from_model(&v).map_err(|e| eyre!("the index-model block: {e}"))?;
    if block.as_ref().is_some_and(feynkit_renorm::networks::flavour::block_has_flavour) {
        return Err(refused("flavour", "the model has a flavour group: its values are not compared here"));
    }
    Ok(ValueForm::Plain)
}

impl ClassSide {
    /// Reads a class record and checks it against its model (file sha256, index-model fingerprint).
    pub fn read(path: &Path, model_path: &Path) -> Result<Self> {
        let v = read_json(path)?;
        let text = fs::read_to_string(model_path)
            .wrap_err_with(|| format!("could not read the model '{}'", model_path.display()))?;
        let form = plain_form(&text)?;
        let record =
            ClassRecord::read(&v, form).map_err(|e| refused("class_record", format!("{}: {e}", path.display())))?;
        let fingerprint = block_fingerprint(&text)?
            .ok_or_else(|| refused("class_model", "the class side's model has no index-model block"))?;
        let h = &record.header;
        if h.index_model_sha256 != fingerprint {
            return Err(refused(
                "foreign_index_model",
                format!("class record of index model {}, the model's block is {fingerprint}", h.index_model_sha256),
            ));
        }
        let file_sha = file_sha256(model_path)?;
        if h.model_file_sha256 != file_sha {
            return Err(refused(
                "model_file",
                format!("class record of model file {}, the given file is {file_sha}", h.model_file_sha256),
            ));
        }
        let n = record.basis.elements.len();
        let mut keys = KeysJ::new();
        for k in &record.keys {
            let vals = invariant_values(
                n,
                k.by_invariant.iter().map(|x| (x.j, !x.dimension_factor.is_empty() || x.flavour.is_some(), x.value.clone())),
                &format!("class record key ({},{})", k.r, k.k),
            )?;
            keys.insert((k.r, k.k), vals);
        }
        let model = load_model(model_path)?;
        let sink = h
            .legs
            .iter()
            .map(|l| match l.state.as_str() {
                "incoming" => Ok(true),
                "outgoing" => Ok(false),
                s => Err(eyre!("class leg {} in state {s:?}", l.leg)),
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self { path: path.to_owned(), record, model_path: model_path.to_owned(), model, fingerprint, keys, sink })
    }

    /// The header.
    pub fn header(&self) -> &ClassHeader {
        &self.record.header
    }

    /// The class legs' record join `(momentum, hedge)`, by class leg (0-based).
    pub fn joins(&self) -> Result<Vec<(usize, usize)>> {
        self.header()
            .legs
            .iter()
            .map(|l| {
                let r = l.record.as_ref().ok_or_else(|| eyre!("class leg {} without the record join", l.leg))?;
                Ok((r.momentum as usize, r.hedge as usize))
            })
            .collect()
    }

    /// The legs of the class record as the relabelling reads them (by momentum).
    pub fn rlegs(&self) -> Result<Vec<RLeg>> {
        let joins = self.joins()?;
        let mut legs: Vec<RLeg> = joins
            .iter()
            .enumerate()
            .map(|(k, (m, h))| RLeg {
                momentum: *m,
                hedge: *h,
                sink: self.sink[k],
                particle: self.header().legs[k].particle.clone(),
                pdg: 0,
            })
            .collect();
        legs.sort_by_key(|l| l.momentum);
        if legs.iter().enumerate().any(|(i, l)| l.momentum != i) {
            return Err(eyre!("the class record's legs do not carry the momenta 0..n once each"));
        }
        let n = legs.len() as i64;
        if self.header().momentum_eliminated.is_some_and(|m| m != n - 1) {
            return Err(refused(
                "momentum_eliminated",
                format!("the class record eliminates P({:?}); the relabelling eliminates the last, P({})",
                        self.header().momentum_eliminated, n - 1),
            ));
        }
        Ok(legs)
    }

    /// The class side's graphs from contracted records: each line admitted (`admit_record` with the model's
    /// fingerprint), read by the strict reader, on the class record's basis, its legs those of the class record.
    pub fn read_contracted(&self, paths: &[PathBuf]) -> Result<BTreeMap<String, ClassGraphValues>> {
        let n = self.record.basis.elements.len();
        let joins = self.joins()?;
        let mut out = BTreeMap::new();
        for p in paths {
            for v in read_jsonl(p)? {
                admit_record(Some(&self.fingerprint), &v)
                    .map_err(|e| refused(e.name(), format!("{}: {e}", p.display())))?;
                // the class side's model was admitted without a flavour group (`plain_form`): the /1 form
                let line = ContractedLine::read(&v, ValueForm::Plain)
                    .map_err(|e| refused("contracted", format!("{}: {e}", p.display())))?;
                let id = line.raw.get("id").and_then(Value::as_str).unwrap_or_default().to_owned();
                if line.basis_id != self.record.basis.id || line.basis_sha256 != self.record.basis.sha256 {
                    return Err(refused("basis", format!("contracted graph {id} is on another basis")));
                }
                // the record's legs are the class record's (joined by edge)
                let legs = line.raw.get("legs").and_then(Value::as_array).ok_or_else(|| eyre!("{id}: no legs"))?;
                for (k, cl) in self.header().legs.iter().enumerate() {
                    let rj = cl.record.as_ref().expect("checked by joins");
                    let l = legs
                        .iter()
                        .find(|l| l["edge"].as_i64() == Some(rj.edge))
                        .ok_or_else(|| refused("leg_join", format!("{id}: no leg on edge {}", rj.edge)))?;
                    if l["momentum"].as_u64() != Some(joins[k].0 as u64) || l["hedge"].as_u64() != Some(joins[k].1 as u64) {
                        return Err(refused("leg_join", format!("{id}: class leg {} joined otherwise than the class record", cl.leg)));
                    }
                    let sink = l["flow"].as_str() == Some("sink");
                    if sink != self.sink[k] {
                        return Err(refused("leg_join", format!("{id}: class leg {} has flow {}", cl.leg, l["flow"])));
                    }
                }
                let mut keys = KeysJ::new();
                for key in &line.keys {
                    let vals = invariant_values(
                        n,
                        key.by_invariant.iter().map(|x| (x.j, !x.dimension_factor.is_empty() || x.flavour.is_some(), x.value.clone())),
                        &format!("{id} key ({},{})", key.r, key.k),
                    )?;
                    keys.insert((key.r, key.k), vals);
                }
                // exact integers (targeted port, guard 5): the loop count narrowed by name (it was cast `as u32`)
                let loops: u32 = feynkit_renorm::exact_int::narrow(
                    "mu_compare::read_contracted",
                    "a loop count",
                    line.raw.get("loops").and_then(Value::as_u64).ok_or_else(|| eyre!("{id}: no loops"))?,
                )?;
                if out.insert(id.clone(), ClassGraphValues { loops, keys }).is_some() {
                    return Err(eyre!("contracted graph {id} twice"));
                }
            }
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Tensors: the basis, the native projection, all exact through the port's GroupEvaluator
// ---------------------------------------------------------------------------------------------------------------

/// An open slot of the class.
#[derive(Clone, Debug)]
pub struct Slot {
    /// Class leg (1-based).
    pub leg: u32,
    /// Slot of the leg (0-based).
    pub slot: u32,
    /// Its group.
    pub group: String,
    /// Its representation.
    pub rep: Rep,
    /// Its space in the port's vocabulary.
    pub space: Space,
    /// Its label (`space.label(10000 + 10 leg + slot)`, the port's standard leg labels).
    pub label: Atom,
    /// In the native group.
    pub native: bool,
}

/// The group machinery of one class.
pub struct Tensors {
    /// The gauge group of the class record's `heads`.
    pub group: GaugeGroup,
    /// Every open slot, class leg order then slot order.
    pub slots: Vec<Slot>,
    /// The native group (name, n).
    pub native: Option<(String, usize)>,
    /// The basis elements as port terms `(coefficient, product)`.
    pub elements: Vec<Vec<(Qi, Atom)>>,
    /// The basis of the native invariants on the native slots (port atoms).
    pub native_basis: Vec<Atom>,
    /// Its texts.
    pub native_basis_text: Vec<String>,
}

fn rep_of(r: Option<&str>) -> Result<Rep> {
    match r {
        Some("A") => Ok(Rep::Adjoint),
        Some("F") => Ok(Rep::Fundamental),
        Some("Fbar") => Ok(Rep::Antifundamental),
        other => Err(eyre!("a slot of representation {other:?}")),
    }
}

/// Evaluates a sum of products of port group heads over `open` (term by term).
fn eval_atom(ev: &GroupEvaluator, atom: &Atom, open: &[Atom]) -> Result<FieldArray> {
    let expanded = atom.expand();
    let shape: Vec<usize> = open.iter().map(|l| ev.label_dim(l.as_view())).collect::<Result<_, _>>()?;
    let mut acc = FieldArray::zeros(&shape);
    if expanded.is_zero() {
        return Ok(acc);
    }
    let terms: Vec<Atom> = match expanded.as_view() {
        AtomView::Add(a) => a.iter().map(|t| t.to_owned()).collect(),
        _ => vec![expanded.clone()],
    };
    for t in terms {
        let arr = ev.evaluate_contracted(&t, open)?;
        acc = acc.zip_with(&arr, |a, b| ev.field().add(a, b))?;
    }
    Ok(acc)
}

fn eval_terms(ev: &GroupEvaluator, terms: &[(Qi, Atom)], open: &[Atom], conj: bool) -> Result<FieldArray> {
    let f = ev.field();
    let shape: Vec<usize> = open.iter().map(|l| ev.label_dim(l.as_view())).collect::<Result<_, _>>()?;
    let mut acc = FieldArray::zeros(&shape);
    for (c, a) in terms {
        let x = feynkit_renorm::index_model::values::qi_image(f, c, conj).map_err(|e| eyre!("{e:?}"))?;
        let arr = eval_atom(ev, a, open)?.map(|v| f.mul(v, x));
        acc = acc.zip_with(&arr, |p, q| f.add(p, q))?;
    }
    Ok(acc)
}

/// Solves `basis * x = target` per target over one field: `x[t][b]` (refusals by name).
fn solve(field: &PrimeField, basis: &[FieldArray], targets: &[FieldArray], what: &str) -> Result<Vec<Vec<u64>>> {
    let comps = basis.first().map(|b| b.data().len()).unwrap_or(1);
    if basis.iter().chain(targets).any(|a| a.data().len() != comps) {
        return Err(eyre!("{what}: arrays of different sizes"));
    }
    if targets.is_empty() {
        return Ok(Vec::new());
    }
    if basis.is_empty() {
        // no invariant: every target must vanish (a computed zero)
        for (t, a) in targets.iter().enumerate() {
            if !a.is_zero() {
                return Err(refused("residual", format!("{what}: target {t} is not zero and the basis is empty")));
            }
        }
        return Ok(vec![Vec::new(); targets.len()]);
    }
    let m: Vec<Vec<u64>> = (0..comps).map(|c| basis.iter().map(|b| b.data()[c]).collect()).collect();
    let rhs: Vec<Vec<u64>> = (0..comps).map(|c| targets.iter().map(|t| t.data()[c]).collect()).collect();
    let mm = field.matrix(&m)?;
    let bb = field.matrix(&rhs)?;
    let x = match mm.solve_unique(&bb) {
        Ok(x) => x,
        Err(ExactError::InconsistentSystem(cols)) => {
            return Err(refused("residual", format!("{what}: targets {cols:?} are not in the span of the basis")));
        }
        Err(ExactError::NotUnique(k)) => {
            return Err(refused("basis_dependent", format!("{what}: the basis has a kernel of dimension {k}")));
        }
        Err(e) => return Err(e.into()),
    };
    let e = field.entries(&x);
    Ok((0..targets.len()).map(|t| (0..basis.len()).map(|b| e[b][t]).collect()).collect())
}

impl Tensors {
    /// The machinery of a class record's basis; `native` the group kept native on the component side.
    pub fn new(class: &ClassSide, native: Option<&str>) -> Result<Self> {
        let h = class.header();
        let mut factors = Vec::new();
        let mut kinds: BTreeMap<String, usize> = BTreeMap::new();
        for g in h.heads["groups"].as_array().ok_or_else(|| eyre!("class record heads without groups"))? {
            let name = g["group"].as_str().ok_or_else(|| eyre!("a heads group without name"))?;
            let (text, n) = match (g["kind"].as_str(), g["n"].as_u64()) {
                (Some("SU"), Some(n)) => (format!("SU({n})"), n as usize),
                (Some("U1"), _) => ("U(1)".to_owned(), 1),
                other => return Err(eyre!("group {name} of kind {other:?}")),
            };
            factors.push(GaugeFactor::new(name, &text, &format!("g_{name}"))?);
            kinds.insert(name.to_owned(), n);
        }
        let group = GaugeGroup::new(factors)?;
        if let Some(n) = native {
            if kinds.get(n).is_none_or(|k| *k < 2) {
                return Err(eyre!("the native group {n} is not an SU(N) group of the class record"));
            }
        }
        let mut slots = Vec::new();
        for l in &h.legs {
            for (s, info) in l.slots.iter().enumerate() {
                let g = info.group.clone().ok_or_else(|| eyre!("class leg {} slot {s} of no group", l.leg))?;
                let n = *kinds.get(&g).ok_or_else(|| eyre!("class leg {} slot {s}: group {g} not in heads", l.leg))?;
                let rep = rep_of(info.rep.as_deref())?;
                let space = match rep {
                    Rep::Adjoint => Space::Adjoint { factor: g.clone(), dim: n * n - 1 },
                    _ => Space::Fundamental { factor: g.clone(), dim: n },
                };
                let lab = label(&space, 10_000 + 10 * u64::from(l.leg) + s as u64);
                slots.push(Slot {
                    leg: l.leg,
                    slot: s as u32,
                    native: native == Some(g.as_str()),
                    group: g,
                    rep,
                    space,
                    label: lab,
                });
            }
        }
        let mut t = Self {
            group,
            slots,
            native: native.map(|n| (n.to_owned(), kinds[n])),
            elements: Vec::new(),
            native_basis: Vec::new(),
            native_basis_text: Vec::new(),
        };
        let ident: Vec<u32> = (0..=h.legs.len() as u32).collect();
        t.elements = class
            .record
            .basis
            .elements
            .iter()
            .map(|e| t.element_terms(&e.expression, &ident))
            .collect::<Result<_>>()?;
        t.choose_native_basis()?;
        Ok(t)
    }

    fn slot(&self, leg: u32, slot: u32) -> Result<&Slot> {
        self.slots
            .iter()
            .find(|s| s.leg == leg && s.slot == slot)
            .ok_or_else(|| eyre!("no open slot ({leg},{slot}) in the class"))
    }

    /// A basis expression as port terms; `legmap[m]` is the leg read for leg `m` (the identity, or a permutation).
    pub fn element_terms(&self, expr: &[BasisTerm], legmap: &[u32]) -> Result<Vec<(Qi, Atom)>> {
        let h = heads();
        let mut out = Vec::new();
        for term in expr {
            // the space of each summed label: from T (adjoint, fundamental, fundamental), epsf (fundamental) and
            // delta (the space of its other argument)
            let mut space: BTreeMap<u32, Space> = BTreeMap::new();
            let n_of = |g: &str| -> Result<usize> {
                self.group
                    .factor(g)
                    .map(|f| f.n())
                    .ok_or_else(|| eyre!("basis factor of unknown group {g}"))
            };
            for f in &term.factors {
                let n = n_of(&f.group)?;
                for (k, a) in f.args.iter().enumerate() {
                    if let LabelRef::Sum(s) = a {
                        let sp = match (f.head.as_str(), k) {
                            ("T", 0) => Some(Space::Adjoint { factor: f.group.clone(), dim: n * n - 1 }),
                            ("T", _) | ("epsf", _) => Some(Space::Fundamental { factor: f.group.clone(), dim: n }),
                            _ => None,
                        };
                        if let Some(sp) = sp {
                            space.insert(*s, sp);
                        }
                    }
                }
            }
            for _ in 0..term.factors.len() + 1 {
                for f in term.factors.iter().filter(|f| f.head == "delta") {
                    let known: Option<Space> = f.args.iter().find_map(|a| match a {
                        LabelRef::Open { leg, slot } => self.slot(*leg, *slot).ok().map(|s| s.space.clone()),
                        LabelRef::Sum(s) => space.get(s).cloned(),
                    });
                    if let Some(sp) = known {
                        for a in &f.args {
                            if let LabelRef::Sum(s) = a {
                                space.entry(*s).or_insert_with(|| sp.clone());
                            }
                        }
                    }
                }
            }
            let mut summed: BTreeMap<u32, Atom> = BTreeMap::new();
            let mut product = Atom::num(1);
            for f in &term.factors {
                let mut args = Vec::new();
                for a in &f.args {
                    args.push(match a {
                        LabelRef::Open { leg, slot } => {
                            let l = *legmap.get(*leg as usize).ok_or_else(|| eyre!("leg {leg} outside the class"))?;
                            self.slot(l, *slot)?.label.clone()
                        }
                        LabelRef::Sum(s) => {
                            let sp = space.get(s).ok_or_else(|| eyre!("summed label s({s}) of unknown space"))?;
                            summed.entry(*s).or_insert_with(|| fresh(sp)).clone()
                        }
                    });
                }
                let head = match f.head.as_str() {
                    "T" => h.t,
                    "delta" => h.delta,
                    "epsf" => h.epsf,
                    other => return Err(eyre!("basis head {other}")),
                };
                let mut b = FunctionBuilder::new(head);
                for a in &args {
                    b = b.add_arg(a);
                }
                product *= b.finish();
            }
            out.push((term.coef.clone(), product));
        }
        Ok(out)
    }

    /// The labels of the native slots (class order).
    pub fn native_labels(&self) -> Vec<Atom> {
        self.slots.iter().filter(|s| s.native).map(|s| s.label.clone()).collect()
    }

    /// The labels of every open slot (class order).
    pub fn all_labels(&self) -> Vec<Atom> {
        self.slots.iter().map(|s| s.label.clone()).collect()
    }

    fn evaluator(&self, field: &PrimeField, conj: bool) -> Result<GroupEvaluator> {
        Ok(GroupEvaluator::new(&self.group, 1, field.clone(), if conj { ISign::Minus } else { ISign::Plus })?)
    }

    fn choose_native_basis(&mut self) -> Result<()> {
        let Some((name, _)) = self.native.clone() else {
            self.native_basis = vec![Atom::num(1)];
            self.native_basis_text = vec!["1".into()];
            return Ok(());
        };
        let factor = self.group.factor(&name).expect("checked").clone();
        let slots: Vec<(Atom, Rep)> =
            self.slots.iter().filter(|s| s.native).map(|s| (s.label.clone(), s.rep.clone())).collect();
        if slots.is_empty() {
            self.native_basis = vec![Atom::num(1)];
            self.native_basis_text = vec!["1".into()];
            return Ok(());
        }
        let spanning = feynkit_renorm::bases::group_tensors(&factor, &slots).map_err(|e| eyre!("{e}"))?;
        let field = PrimeField::standard();
        let ev = self.evaluator(&field, false)?;
        let open = self.native_labels();
        let arrays: Vec<FieldArray> = spanning.iter().map(|a| eval_atom(&ev, a, &open)).collect::<Result<_>>()?;
        let comps = arrays.first().map(|a| a.data().len()).unwrap_or(0);
        let m: Vec<Vec<u64>> = (0..comps).map(|c| arrays.iter().map(|a| a.data()[c]).collect()).collect();
        let chosen = field.matrix_with_columns(&m, arrays.len())?.independent_columns();
        self.native_basis = chosen.iter().map(|k| spanning[*k].clone()).collect();
        self.native_basis_text = self.native_basis.iter().map(|a| a.to_canonical_string()).collect();
        Ok(())
    }

    /// Exact `Q(i)` numbers from a computation in both embeddings of every prime: `compute(field, plus, minus)`
    /// returns the images of fixed numbers in the plus and the conjugate embedding.
    pub fn exact(
        &self,
        compute: &Embeddings<'_>,
    ) -> Result<Vec<Qi>> {
        let rationals: Vec<Rational> = reconstruct_rationals_over(PrimeSequence::standard(), MAX_PRIMES, |field| {
            let plus = self.evaluator(field, false)?;
            let minus = self.evaluator(field, true)?;
            let (p, m) = compute(field, &plus, &minus)?;
            if p.len() != m.len() {
                return Err(eyre!("the two embeddings gave {} and {} numbers", p.len(), m.len()));
            }
            let mut out = Vec::with_capacity(2 * p.len());
            for (a, b) in p.iter().zip(&m) {
                let (re, im) = field.split_gaussian(*a, *b)?;
                out.push(re);
                out.push(im);
            }
            Ok::<_, eyre::Report>(out)
        })
        .map_err(|e| {
            if e.to_string().contains("REFUSED") {
                e
            } else {
                refused("reconstruction", format!("{e}"))
            }
        })?;
        Ok(rationals.chunks(2).map(|c| Qi::new(c[0].clone(), c[1].clone())).collect())
    }

    /// The Gram matrix of the written basis evaluated here (a check of the reading of the heads against the
    /// written `gram`).
    pub fn gram(&self) -> Result<Vec<Vec<Qi>>> {
        let n = self.elements.len();
        let open = self.all_labels();
        let flat = self.exact(&|field, plus, minus| {
            let ap: Vec<FieldArray> = self.elements.iter().map(|e| eval_terms(plus, e, &open, false)).collect::<Result<_>>()?;
            let am: Vec<FieldArray> = self.elements.iter().map(|e| eval_terms(minus, e, &open, true)).collect::<Result<_>>()?;
            let dot = |a: &FieldArray, b: &FieldArray| {
                a.data().iter().zip(b.data()).fold(0u64, |s, (x, y)| field.add(s, field.mul(*x, *y)))
            };
            let mut p = Vec::new();
            let mut m = Vec::new();
            for j in 0..n {
                for k in 0..n {
                    p.push(dot(&am[j], &ap[k]));
                    m.push(dot(&ap[j], &am[k]));
                }
            }
            Ok((p, m))
        })?;
        Ok(flat.chunks(n.max(1)).map(|c| c.to_vec()).collect())
    }

    /// The fixed components of the non-native slots for a component tuple (one entry per slot, `None` = native).
    pub fn fixed_components(&self, tuple: &[String], comps: &ComponentModel) -> Result<Vec<Option<usize>>> {
        self.slots
            .iter()
            .map(|s| {
                if s.native {
                    return Ok(None);
                }
                let p = tuple
                    .get(s.leg as usize - 1)
                    .ok_or_else(|| eyre!("tuple {tuple:?} has no leg {}", s.leg))?;
                let c = comps
                    .particles
                    .get(p)
                    .and_then(|x| x.components.get(&s.group))
                    .ok_or_else(|| refused("component", format!("particle {p} has no component of group {}", s.group)))?;
                Ok(Some(*c))
            })
            .collect()
    }

    /// The array `a` (over every slot) with the non-native slots fixed: an array over the native slots.
    fn slice(&self, a: &FieldArray, fixed: &[Option<usize>]) -> FieldArray {
        let shape = a.shape();
        let free: Vec<usize> = (0..shape.len()).filter(|k| fixed[*k].is_none()).collect();
        let out_shape: Vec<usize> = free.iter().map(|k| shape[*k]).collect();
        FieldArray::from_fn(&out_shape, |ix| {
            let mut full: Vec<usize> = fixed.iter().map(|x| x.unwrap_or(0)).collect();
            for (p, k) in free.iter().enumerate() {
                full[*k] = ix[p];
            }
            a.get(&full)
        })
    }

    /// `alpha[t][j][g]`: the native coordinates of every basis element sliced at every tuple (`fixed[t]`).
    pub fn expansion(&self, fixed: &[Vec<Option<usize>>]) -> Result<Vec<Vec<Vec<Qi>>>> {
        let nb = self.native_basis.len();
        let ne = self.elements.len();
        let open_all = self.all_labels();
        let open_native = self.native_labels();
        let flat = self.exact(&|field, plus, minus| {
            let mut p = Vec::new();
            let mut m = Vec::new();
            for (ev, conj, out) in [(plus, false, &mut p), (minus, true, &mut m)] {
                let basis: Vec<FieldArray> =
                    self.native_basis.iter().map(|a| eval_atom(ev, a, &open_native)).collect::<Result<_>>()?;
                let full: Vec<FieldArray> =
                    self.elements.iter().map(|e| eval_terms(ev, e, &open_all, conj)).collect::<Result<_>>()?;
                let mut targets = Vec::new();
                for f in fixed {
                    for a in &full {
                        targets.push(self.slice(a, f));
                    }
                }
                for x in solve(field, &basis, &targets, "the class basis sliced at a tuple")? {
                    out.extend(x);
                }
            }
            Ok((p, m))
        })?;
        Ok(flat
            .chunks((ne * nb).max(1))
            .take(fixed.len())
            .map(|t| t.chunks(nb.max(1)).map(|g| g.to_vec()).collect())
            .collect())
    }

    /// `P[k][j]`: the basis permuted with the legs (`B_j` with leg `m` read as leg `inv[m]`) on the basis.
    pub fn permutation_matrix(&self, class: &ClassSide, inv: &[u32]) -> Result<Vec<Vec<Qi>>> {
        let ne = self.elements.len();
        let permuted: Vec<Vec<(Qi, Atom)>> = class
            .record
            .basis
            .elements
            .iter()
            .map(|e| self.element_terms(&e.expression, inv))
            .collect::<Result<_>>()?;
        let open = self.all_labels();
        let flat = self.exact(&|field, plus, minus| {
            let mut p = Vec::new();
            let mut m = Vec::new();
            for (ev, conj, out) in [(plus, false, &mut p), (minus, true, &mut m)] {
                let basis: Vec<FieldArray> =
                    self.elements.iter().map(|e| eval_terms(ev, e, &open, conj)).collect::<Result<_>>()?;
                let targets: Vec<FieldArray> =
                    permuted.iter().map(|e| eval_terms(ev, e, &open, conj)).collect::<Result<_>>()?;
                for x in solve(field, &basis, &targets, "the permuted basis")? {
                    out.extend(x);
                }
            }
            Ok((p, m))
        })?;
        // flat[j][k] = coordinate k of the permuted element j; P[k][j]
        let mut pm = vec![vec![Qi::new(Rational::from(0), Rational::from(0)); ne]; ne];
        for j in 0..ne {
            for k in 0..ne {
                pm[k][j] = flat[j * ne + k].clone();
            }
        }
        Ok(pm)
    }

    /// The native coordinates of port colour factors (one array each over the native slots).
    pub fn native_coordinates(&self, factors: &[Atom]) -> Result<Vec<Vec<Qi>>> {
        let nb = self.native_basis.len();
        if factors.is_empty() {
            return Ok(Vec::new());
        }
        let open = self.native_labels();
        let flat = self.exact(&|field, plus, minus| {
            let mut p = Vec::new();
            let mut m = Vec::new();
            for (ev, out) in [(plus, &mut p), (minus, &mut m)] {
                let basis: Vec<FieldArray> =
                    self.native_basis.iter().map(|a| eval_atom(ev, a, &open)).collect::<Result<_>>()?;
                let targets: Vec<FieldArray> = factors.iter().map(|a| eval_atom(ev, a, &open)).collect::<Result<_>>()?;
                for x in solve(field, &basis, &targets, "a native colour factor")? {
                    out.extend(x);
                }
            }
            Ok((p, m))
        })?;
        Ok(flat.chunks(nb.max(1)).take(factors.len()).map(|c| c.to_vec()).collect())
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The component model
// ---------------------------------------------------------------------------------------------------------------

/// A particle of the component model.
#[derive(Clone, Debug)]
pub struct CompParticle {
    /// PDG code.
    pub pdg: i64,
    /// Antiparticle.
    pub antiname: String,
    /// Multiplet field.
    pub field: String,
    /// Group -> component (0-based).
    pub components: BTreeMap<String, usize>,
    /// Grassmann-odd.
    pub odd: bool,
}

/// The component model of the reference route.
pub struct ComponentModel {
    /// The file.
    pub path: PathBuf,
    /// The engine's model.
    pub model: Model,
    /// The generator's reading (fields, rules, multiplet key).
    pub scheme: Scheme,
    /// Its particles.
    pub particles: BTreeMap<String, CompParticle>,
    /// The index-model fingerprint (`None`: no block, the component route).
    pub fingerprint: Option<String>,
}

impl ComponentModel {
    /// Reads a component model.
    pub fn read(path: &Path) -> Result<Self> {
        let text = fs::read_to_string(path).wrap_err_with(|| format!("could not read '{}'", path.display()))?;
        let v: Value = serde_json::from_str(&text)?;
        let reverse = v.pointer("/extensions/hepkit_renorm/reverse_map/particles");
        let mut particles = BTreeMap::new();
        for p in v["particles"].as_array().ok_or_else(|| eyre!("component model without particles"))? {
            let name = p["name"].as_str().ok_or_else(|| eyre!("a particle without name"))?.to_owned();
            let mut components = BTreeMap::new();
            if let Some(c) = p.pointer("/multiplet/components").and_then(Value::as_object) {
                for (g, k) in c {
                    let k = k.as_u64().filter(|k| *k >= 1).ok_or_else(|| eyre!("{name}: component {g} not >= 1"))?;
                    components.insert(g.clone(), k as usize - 1);
                }
            }
            // cross-check with the reverse map's components (their component numbers, 0-based)
            if let Some(r) = reverse.and_then(|r| r.get(&name)) {
                let mut theirs: Vec<u64> = r["components"]
                    .as_array()
                    .map(|a| a.iter().filter_map(|x| x.get(1).and_then(Value::as_u64)).collect())
                    .unwrap_or_default();
                let mut ours: Vec<u64> = components.values().map(|k| *k as u64).collect();
                theirs.sort();
                ours.sort();
                if theirs != ours {
                    return Err(refused(
                        "component",
                        format!("{name}: multiplet.components {ours:?}, reverse_map components {theirs:?}"),
                    ));
                }
            }
            particles.insert(
                name.clone(),
                CompParticle {
                    pdg: p["pdg_code"].as_i64().ok_or_else(|| eyre!("{name}: no pdg_code"))?,
                    antiname: p["antiname"].as_str().ok_or_else(|| eyre!("{name}: no antiname"))?.to_owned(),
                    field: p.pointer("/multiplet/name").and_then(Value::as_str).unwrap_or_default().to_owned(),
                    components,
                    odd: match p["statistics"].as_str() {
                        Some("fermionic") => true,
                        Some("bosonic") => false,
                        other => return Err(eyre!("{name}: statistics {other:?}")),
                    },
                },
            );
        }
        Ok(Self {
            path: path.to_owned(),
            model: load_model(path)?,
            scheme: Scheme::from_text(&text).map_err(|e| eyre!("{e}"))?,
            particles,
            fingerprint: block_fingerprint(&text)?,
        })
    }

    fn particle(&self, p: &str) -> Result<&CompParticle> {
        self.particles.get(p).ok_or_else(|| eyre!("particle {p} not in the component model"))
    }

    /// The particle and code a record writes for the tuple particle `p` (`relabel::Relabelling::written`).
    fn written(&self, p: &str) -> Result<(String, i64)> {
        let x = self.particle(p)?;
        Ok(if x.pdg < 0 { (x.antiname.clone(), -x.pdg) } else { (p.to_owned(), x.pdg) })
    }
}

// ---------------------------------------------------------------------------------------------------------------
// The component side: tuples, records, the join, native colour
// ---------------------------------------------------------------------------------------------------------------

/// One component tuple.
pub struct TupleData {
    /// The tuple in class leg order.
    pub tuple: Vec<String>,
    /// Its generator group name.
    pub name: String,
    /// The generator's graphs (id, loops).
    pub graphs: Vec<(String, u32)>,
    /// DOT files by graph id.
    pub dots: BTreeMap<String, PathBuf>,
    /// The group record (None: no graph).
    pub group: Option<Value>,
    /// The per-graph records (ok, admitted) by id.
    pub records: BTreeMap<String, Value>,
}

/// Every component tuple of the class: the generator's output under `dots` (sub-directories with `graphs.json`,
/// matched by its `group`) and the engine's output under `eng` (the same sub-directory names: `group.json`,
/// `records.jsonl`). A tuple without a directory is a refusal (`missing_tuple`).
pub fn read_tuples(cm: &ComponentModel, fields: &[String], dots: &Path, eng: &Path) -> Result<Vec<TupleData>> {
    let mut by_group: BTreeMap<String, PathBuf> = BTreeMap::new();
    for e in fs::read_dir(dots).wrap_err_with(|| format!("could not list '{}'", dots.display()))? {
        let p = e?.path();
        let gj = p.join("graphs.json");
        if p.is_dir() && gj.is_file() {
            let v = read_json(&gj)?;
            let g = v["group"].as_str().ok_or_else(|| eyre!("{}: no group", gj.display()))?.to_owned();
            if let Some(prev) = by_group.insert(g.clone(), p.clone()) {
                return Err(eyre!("group {g} in {} and {}", prev.display(), p.display()));
            }
        }
    }
    let tuples = cm.scheme.component_tuples(fields).map_err(|e| eyre!("{e}"))?;
    let mut out = Vec::new();
    for t in tuples {
        let name = t.join("_");
        let dir = by_group
            .get(&name)
            .ok_or_else(|| refused("missing_tuple", format!("tuple {name}: no generator output under {}", dots.display())))?;
        let gj = read_json(&dir.join("graphs.json"))?;
        let mut graphs = Vec::new();
        for g in gj["graphs"].as_array().ok_or_else(|| eyre!("{name}: graphs.json without graphs"))? {
            let id = g["id"].as_str().ok_or_else(|| eyre!("{name}: a graph without id"))?.to_owned();
            let tuple: Vec<String> = g["tuple"]
                .as_array()
                .map(|a| a.iter().filter_map(|x| x.as_str().map(str::to_owned)).collect())
                .unwrap_or_default();
            if tuple != t {
                return Err(eyre!("{name}: graph {id} of tuple {tuple:?}"));
            }
            // exact integers (targeted port, guard 5): a graph without an integer loop count is refused (it was read as
            // 0), a loop count beyond u32 too (it was cast `as u32`)
            let Some(loops) = g["loops"].as_u64() else {
                return Err(eyre!("{name}: graph {id} has no integer loop count: {}", g["loops"]));
            };
            let loops: u32 = feynkit_renorm::exact_int::narrow("mu_compare::read_tuples", "a loop count", loops)?;
            graphs.push((id, loops));
        }
        let mut dot_map = BTreeMap::new();
        dot_files(dir, &mut dot_map)?;
        let (group, records) = if graphs.is_empty() {
            (None, BTreeMap::new())
        } else {
            let sub = dir.file_name().ok_or_else(|| eyre!("a tuple directory without name"))?;
            let e = eng.join(sub);
            let group = read_json(&e.join("group.json"))?;
            admit_record(cm.fingerprint.as_deref(), &group)
                .map_err(|x| refused(x.name(), format!("{name} group record: {x}")))?;
            let mut records = BTreeMap::new();
            for (id, r) in read_records(&e.join("records.jsonl"))? {
                admit_record(cm.fingerprint.as_deref(), &r)
                    .map_err(|x| refused(x.name(), format!("{name} record {id}: {x}")))?;
                if r["status"] != "ok" {
                    return Err(refused("record_status", format!("{name}: graph {id} status {}", r["status"])));
                }
                records.insert(id, r);
            }
            for (id, _) in &graphs {
                if !records.contains_key(id) {
                    return Err(refused("missing_record", format!("{name}: graph {id} without an ok record")));
                }
                if !dot_map.contains_key(id) {
                    return Err(refused("missing_dot", format!("{name}: graph {id} without its DOT")));
                }
            }
            if records.len() != graphs.len() {
                return Err(refused("foreign_record", format!("{name}: {} records for {} graphs", records.len(), graphs.len())));
            }
            (Some(group), records)
        };
        out.push(TupleData { tuple: t, name, graphs, dots: dot_map, group, records });
    }
    Ok(out)
}

/// The labels of a component record moved onto the class record's legs, at the member `m[i] = t[pi[i]]`.
pub struct Join {
    /// The component record's legs.
    pub legs: Vec<RLeg>,
    /// Component momentum -> class momentum.
    pub momentum: BTreeMap<usize, usize>,
    /// Component half-edge -> class half-edge.
    pub hedge: BTreeMap<usize, usize>,
    /// The sign of `pi` on the odd legs.
    pub sign: i64,
}

impl Join {
    fn is_identity(&self) -> bool {
        self.sign == 1 && self.momentum.iter().all(|(a, b)| a == b) && self.hedge.iter().all(|(a, b)| a == b)
    }
}

/// The join of a component record of tuple `t` onto the class legs at the member of `pi`.
pub fn join(record: &Value, t: &[String], pi: &[usize], cm: &ComponentModel, class: &ClassSide) -> Result<Join> {
    let legs = legs_of(record)?;
    let n = t.len();
    if legs.len() != n || pi.len() != n {
        return Err(refused("leg_join", format!("record with {} legs, tuple of {n}", legs.len())));
    }
    let pdgs: Vec<i64> = t.iter().map(|p| cm.particle(p).map(|x| x.pdg)).collect::<Result<_>>()?;
    let order = class_leg_of_momentum(&pdgs);
    for (m, leg) in order.iter().enumerate() {
        let (want, _) = cm.written(&t[*leg])?;
        if legs[m].particle != want {
            return Err(refused(
                "leg_join",
                format!("momentum {m} carries {}, class leg {} of the tuple is written {want}", legs[m].particle, leg + 1),
            ));
        }
    }
    let mom_of_leg: BTreeMap<usize, usize> = order.iter().enumerate().map(|(m, l)| (*l, m)).collect();
    let joins = class.joins()?;
    let mut momentum = BTreeMap::new();
    let mut hedge = BTreeMap::new();
    for i in 0..n {
        let from = mom_of_leg[&pi[i]];
        momentum.insert(from, joins[i].0);
        hedge.insert(legs[from].hedge, joins[i].1);
        // the flows of the two legs must agree (a source is not a sink)
        if legs[from].sink != class.sink[i] {
            return Err(refused("leg_join", format!("class leg {} joined to a leg of the other flow", i + 1)));
        }
    }
    let odd: Vec<bool> = t.iter().map(|p| cm.particle(p).map(|x| x.odd)).collect::<Result<_>>()?;
    Ok(Join { legs, momentum, hedge, sign: restricted_sign(pi, &odd) })
}

/// The class record's legs for `relabel_keys` (the target numbering), with the plant's extra leg.
fn target_legs(class: &ClassSide, plant: Plant) -> Result<Vec<RLeg>> {
    let mut legs = class.rlegs()?;
    if plant == Plant::RemapEliminated {
        let n = legs.len();
        legs.push(RLeg { momentum: n, hedge: 1_000_000, sink: true, particle: "PLANT".into(), pdg: 0 });
    }
    Ok(legs)
}

/// Keys moved by a join (`relabel_keys`, the engine's; skipped for the identity without a plant).
pub fn moved_keys(
    settings: &UVgenerationSettings,
    model: &Model,
    keys: &BTreeMap<(u32, u32), Atom>,
    j: &Join,
    class: &ClassSide,
    plant: Plant,
) -> Result<BTreeMap<(u32, u32), Atom>> {
    if j.is_identity() && plant == Plant::None {
        return Ok(keys.clone());
    }
    relabel_keys(settings, model, keys, &target_legs(class, plant)?, &j.momentum, &j.hedge, j.sign)
}

fn is_colour_rep(view: AtomView) -> bool {
    if let AtomView::Fun(f) = view {
        let symbol = f.get_symbol();
        let name = symbol.get_stripped_name();
        if name == "coad" || name == "cof" {
            return true;
        }
        if name == "dind" {
            return f.iter().next().is_some_and(is_colour_rep);
        }
    }
    false
}

fn is_colour_factor(view: AtomView) -> bool {
    match view {
        AtomView::Fun(f) => f.iter().any(is_colour_rep),
        AtomView::Pow(p) => is_colour_factor(p.get_base_exp().0),
        _ => false,
    }
}

/// The terms of a value split into (rest, native colour factor): the colour factor is the product of the factors
/// with a colour slot (`coad`, `cof`, `dind(cof)`), the rest everything else (the engine's form, untouched).
pub fn colour_split(value: &Atom) -> Vec<(Atom, Atom)> {
    let expanded = value.expand();
    if expanded.is_zero() {
        return Vec::new();
    }
    let terms: Vec<AtomView> = match expanded.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        t => vec![t],
    };
    terms
        .into_iter()
        .map(|t| {
            let factors: Vec<AtomView> = match t {
                AtomView::Mul(m) => m.iter().collect(),
                x => vec![x],
            };
            let mut rest = Atom::num(1);
            let mut colour = Atom::num(1);
            for f in factors {
                if is_colour_factor(f) {
                    colour *= f.to_owned();
                } else {
                    rest *= f.to_owned();
                }
            }
            (rest, colour)
        })
        .collect()
}

/// Native colour factors (engine form, on the class record's half-edges) and their coordinates.
pub struct NativeColour<'a> {
    tensors: &'a Tensors,
    legs: Vec<PortLeg>,
    forest: ForestLegs,
    index: HashMap<String, usize>,
    factors: Vec<Atom>,
    coords: Vec<Vec<Qi>>,
}

impl<'a> NativeColour<'a> {
    /// For the class record's legs.
    pub fn new(tensors: &'a Tensors, class: &ClassSide) -> Result<Self> {
        let joins = class.joins()?;
        let mut legs = Vec::new();
        let mut forest = ForestLegs::default();
        for (k, l) in class.header().legs.iter().enumerate() {
            legs.push(PortLeg {
                field: l.particle.clone(),
                labels: tensors.slots.iter().filter(|s| s.native && s.leg == l.leg).map(|s| s.label.clone()).collect(),
                momentum: k + 1,
            });
            let sign = if class.sink[k] { 1 } else { -1 };
            forest.hedge_leg.insert(joins[k].1 as i64, k + 1);
            forest.momentum.insert(joins[k].0 as i64, (k + 1, sign));
            if let Some(r) = &l.record {
                forest.edge.insert(r.edge, (k + 1, sign));
            }
        }
        Ok(Self { tensors, legs, forest, index: HashMap::new(), factors: Vec::new(), coords: Vec::new() })
    }

    /// Registers a colour factor (engine form); its index.
    pub fn add(&mut self, colour: &Atom) -> Result<usize> {
        let text = colour.to_canonical_string();
        if let Some(k) = self.index.get(&text) {
            return Ok(*k);
        }
        let port = if *colour == Atom::num(1) {
            Atom::num(1)
        } else {
            let (name, n) = self
                .tensors
                .native
                .clone()
                .ok_or_else(|| refused("native_colour", format!("a colour factor without --native-colour: {colour}")))?;
            to_package(colour, &self.legs, &self.forest, &ForestCouplings::default(), (&name, n))
                .map_err(|e| refused("to_package", format!("{colour}: {e}")))?
        };
        self.factors.push(port);
        self.index.insert(text, self.factors.len() - 1);
        Ok(self.factors.len() - 1)
    }

    /// Computes the coordinates of every registered factor (exact).
    pub fn solve(&mut self) -> Result<()> {
        self.coords = self.tensors.native_coordinates(&self.factors)?;
        Ok(())
    }

    /// `N_g` of a value: `sum_terms rest x c_g(colour)`.
    pub fn project(&self, value: &Atom) -> Result<Vec<Atom>> {
        let nb = self.tensors.native_basis.len();
        let mut out = vec![Atom::Zero; nb];
        for (rest, colour) in colour_split(value) {
            let k = *self
                .index
                .get(&colour.to_canonical_string())
                .ok_or_else(|| eyre!("a colour factor not registered: {colour}"))?;
            for (g, c) in self.coords[k].iter().enumerate() {
                if !c.is_zero() {
                    out[g] = &out[g] + &(&rest * &qi_atom(c));
                }
            }
        }
        Ok(out)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Comparisons
// ---------------------------------------------------------------------------------------------------------------

/// One compared value.
#[derive(Clone, Debug)]
pub struct Cmp {
    /// Equal.
    pub equal: bool,
    /// The JSON entry.
    pub entry: Value,
}

fn compare_vectors(
    settings: &UVgenerationSettings,
    model: &Model,
    class_side: &BTreeMap<(u32, u32), Vec<Atom>>,
    component: &BTreeMap<(u32, u32), Vec<Atom>>,
    nb: usize,
    tag: &Value,
) -> Result<Vec<Cmp>> {
    let keys: BTreeSet<(u32, u32)> = class_side.keys().chain(component.keys()).copied().collect();
    let mut out = Vec::new();
    for key in keys {
        for g in 0..nb {
            let a = class_side.get(&key).map(|v| v[g].clone()).unwrap_or(Atom::Zero);
            let b = component.get(&key).map(|v| v[g].clone()).unwrap_or(Atom::Zero);
            let (verdict, detail) = values_equal_explained(settings, model, &a, &b)?;
            let mut entry = json!({"r": key.0, "k": key.1, "g": g, "status": if verdict.is_equal() {"equal"} else {"different"},
                                   "rule": verdict.as_str(), "class_zero": a.expand().is_zero(), "component_zero": b.expand().is_zero()});
            if let Some(d) = detail {
                entry["exact_reduction"] = d;
            }
            for (k, v) in tag.as_object().into_iter().flatten() {
                entry[k] = v.clone();
            }
            out.push(Cmp { equal: verdict.is_equal(), entry });
        }
    }
    Ok(out)
}

/// The key that maps graphs between the two sides: the port's `multiplet_key` (vertices by operator and role, lines
/// and legs by multiplet field: the component graphs of one multiplet graph share it), or, for two component models
/// with the same rule and particle names (rung 0), the generator's `content_key` (one graph to one graph).
fn graph_key(g: &dot::DotGraph, scheme: &Scheme, content: bool) -> Result<String> {
    if content {
        let c = feynkit_renorm::group_graphs::content_key(g, scheme, &|r: &str| Ok(r.to_owned()))
            .map_err(|e| eyre!("{e}"))?;
        Ok(c.key)
    } else {
        multiplet_key(g, scheme).map_err(|e| eyre!("{e}"))
    }
}

/// The class side's vector `M_g(t) = sum_j v_j alpha_{j,g}(t)` of one key set.
fn class_vector(keys: &KeysJ, alpha: &[Vec<Qi>], nb: usize) -> BTreeMap<(u32, u32), Vec<Atom>> {
    keys.iter()
        .map(|(key, v)| {
            let mut out = vec![Atom::Zero; nb];
            for (j, vj) in v.iter().enumerate() {
                for g in 0..nb {
                    let c = &alpha[j][g];
                    if !c.is_zero() && !vj.is_zero() {
                        out[g] = &out[g] + &(vj * &qi_atom(c));
                    }
                }
            }
            (*key, out)
        })
        .collect()
}

/// All permutations `pi` of the class legs that map every leg onto a leg of the same class field and state.
pub fn identical_permutations(legs: &[ClassLeg]) -> Vec<Vec<usize>> {
    let n = legs.len();
    let mut out = Vec::new();
    let mut cur = vec![usize::MAX; n];
    let mut used = vec![false; n];
    fn go(i: usize, legs: &[ClassLeg], cur: &mut Vec<usize>, used: &mut Vec<bool>, out: &mut Vec<Vec<usize>>) {
        if i == legs.len() {
            out.push(cur.clone());
            return;
        }
        for j in 0..legs.len() {
            if !used[j] && legs[j].particle == legs[i].particle && legs[j].state == legs[i].state {
                used[j] = true;
                cur[i] = j;
                go(i + 1, legs, cur, used, out);
                used[j] = false;
            }
        }
    }
    go(0, legs, &mut cur, &mut used, &mut out);
    out
}

/// Inputs of `compare`.
#[derive(Clone, Debug, Default)]
pub struct CompareInputs {
    /// The class record.
    pub class_record: PathBuf,
    /// Its model.
    pub model: PathBuf,
    /// The component model.
    pub component_model: PathBuf,
    /// The generator's output per tuple.
    pub component_dots: PathBuf,
    /// The engine's output per tuple.
    pub component_eng: PathBuf,
    /// The group kept native on the component side.
    pub native: Option<String>,
    /// The class side's contracted records (per graph).
    pub contracted: Vec<PathBuf>,
    /// The class side's DOT files (per graph).
    pub multiplet_dots: Option<PathBuf>,
    /// Also every member of every tuple through the relabelling.
    pub members: bool,
    /// The plant.
    pub plant: Plant,
    /// Graphs paired by content key (rung 0: two component models with the same rule names) instead of the
    /// multiplet key.
    pub pair_content: bool,
    /// The report.
    pub out: PathBuf,
}

/// What `compare` found.
#[derive(Debug, Default)]
pub struct CompareOutcome {
    /// Values compared at class level.
    pub class_values: usize,
    /// Of them different.
    pub class_different: usize,
    /// Values compared at graph level.
    pub graph_values: usize,
    /// Of them different.
    pub graph_different: usize,
    /// Located differences (class, tuple, key, g, graph group).
    pub located: Vec<Value>,
}

/// The comparison of a class record with the component route (see the module).
pub fn compare(inputs: &CompareInputs) -> Result<CompareOutcome> {
    let settings = bmhv_settings();
    let class = ClassSide::read(&inputs.class_record, &inputs.model)?;
    let cm = ComponentModel::read(&inputs.component_model)?;
    let h = class.header().clone();
    let fields: Vec<String> = h.legs.iter().map(|l| l.particle.clone()).collect();
    let tensors = Tensors::new(&class, inputs.native.as_deref())?;
    let nb = tensors.native_basis.len();
    // the reading of the written basis checked against its written Gram matrix
    let gram = tensors.gram()?;
    if gram != class.record.basis.gram {
        return Err(refused("gram", format!("the written basis evaluated here gives {gram:?}, written {:?}", class.record.basis.gram)));
    }
    let tuples = read_tuples(&cm, &fields, &inputs.component_dots, &inputs.component_eng)?;
    let perms: Vec<Vec<usize>> = if inputs.members {
        identical_permutations(&h.legs)
    } else {
        vec![(0..h.legs.len()).collect()]
    };
    // every (tuple, member) pair and the member tuples' expansion
    let mut members: Vec<(usize, Vec<usize>, Vec<String>)> = Vec::new();
    for (ti, t) in tuples.iter().enumerate() {
        for pi in &perms {
            let m: Vec<String> = pi.iter().map(|k| t.tuple[*k].clone()).collect();
            members.push((ti, pi.clone(), m));
        }
    }
    let fixed: Vec<Vec<Option<usize>>> =
        members.iter().map(|(_, _, m)| tensors.fixed_components(m, &cm)).collect::<Result<_>>()?;
    let alpha = tensors.expansion(&fixed)?;
    // per-graph inputs
    let graph_level = !inputs.contracted.is_empty();
    let class_graphs = if graph_level { class.read_contracted(&inputs.contracted)? } else { BTreeMap::new() };
    let mut class_key_of: BTreeMap<String, String> = BTreeMap::new();
    let mut class_by_key: BTreeMap<String, Vec<String>> = BTreeMap::new();
    if graph_level {
        let dir = inputs.multiplet_dots.as_ref().ok_or_else(|| eyre!("--contracted needs --multiplet-dots"))?;
        let mut dots = BTreeMap::new();
        dot_files(dir, &mut dots)?;
        let text = fs::read_to_string(&inputs.model)?;
        let scheme = Scheme::from_text(&text).map_err(|e| eyre!("{e}"))?;
        let ids: BTreeSet<&String> = class_graphs.keys().collect();
        let record_ids: BTreeSet<&String> = class.record.graphs.iter().map(|g| &g.id).collect();
        if ids != record_ids {
            return Err(refused("graph_set", "the contracted records are not the class record's graphs"));
        }
        for id in ids {
            let p = dots.get(id).ok_or_else(|| refused("missing_dot", format!("class graph {id} without its DOT")))?;
            let g = dot::parse(&fs::read_to_string(p)?).map_err(|e| eyre!("{}: {e}", p.display()))?;
            let key = graph_key(&g, &scheme, inputs.pair_content).map_err(|e| eyre!("{id}: {e}"))?;
            class_by_key.entry(key.clone()).or_default().push(id.clone());
            class_key_of.insert(id.clone(), key);
        }
        // the class side's graphs reproduce the class record
        let order = i64::from(h.order);
        let mut sum: KeysJ = KeysJ::new();
        for g in class_graphs.values() {
            let w = if (order - i64::from(g.loops)) % 2 == 0 { 1 } else { -1 };
            for (key, v) in &g.keys {
                let e = sum.entry(*key).or_insert_with(|| vec![Atom::Zero; v.len()]);
                for (j, x) in v.iter().enumerate() {
                    e[j] = &e[j] + &(x * &Atom::num(w));
                }
            }
        }
        let ident = vec![vec![Qi::new(Rational::from(1), Rational::from(0))]];
        for j in 0..class.record.basis.elements.len() {
            let a: KeysJ = sum.iter().map(|(k, v)| (*k, vec![v[j].clone()])).collect();
            let b: KeysJ = class.keys.iter().map(|(k, v)| (*k, vec![v[j].clone()])).collect();
            let cmp = compare_vectors(&settings, &class.model, &class_vector(&a, &ident, 1), &class_vector(&b, &ident, 1), 1, &json!({"j": j}))?;
            if let Some(c) = cmp.iter().find(|c| !c.equal) {
                return Err(refused("class_sum", format!("the contracted records do not sum to the class record: {}", c.entry)));
            }
        }
    }
    // native colour factors of every component record
    let mut native = NativeColour::new(&tensors, &class)?;
    let mut moved: BTreeMap<MovedKey, BTreeMap<(u32, u32), Atom>> = BTreeMap::new();
    for (mi, (ti, pi, _)) in members.iter().enumerate() {
        let t = &tuples[*ti];
        let Some(group) = &t.group else { continue };
        let j = join(group, &t.tuple, pi, &cm, &class)?;
        let keys = moved_keys(&settings, &cm.model, &keys_of_record(group, &t.name)?, &j, &class, inputs.plant)?;
        for v in keys.values() {
            for (_, c) in colour_split(v) {
                native.add(&c)?;
            }
        }
        moved.insert((mi, *ti, None), keys);
        if graph_level && pi.iter().enumerate().all(|(i, k)| i == *k) {
            for (id, r) in &t.records {
                let jg = join(r, &t.tuple, pi, &cm, &class)?;
                let keys = moved_keys(&settings, &cm.model, &keys_of_record(r, id)?, &jg, &class, inputs.plant)?;
                for v in keys.values() {
                    for (_, c) in colour_split(v) {
                        native.add(&c)?;
                    }
                }
                moved.insert((mi, *ti, Some(id.clone())), keys);
            }
        }
    }
    native.solve()?;
    let mut outcome = CompareOutcome::default();
    let mut tuple_reports = Vec::new();
    for (mi, (ti, pi, m)) in members.iter().enumerate() {
        let t = &tuples[*ti];
        let identity = pi.iter().enumerate().all(|(i, k)| i == *k);
        let mvec = class_vector(&class.keys, &alpha[mi], nb);
        let tag = json!({"tuple": t.tuple, "member": m, "permutation": pi});
        let mut report = json!({"tuple": t.tuple, "member": m, "permutation": pi, "graphs": t.graphs.len()});
        // class level
        let cvec: BTreeMap<(u32, u32), Vec<Atom>> = match moved.get(&(mi, *ti, None)) {
            Some(keys) => keys.iter().map(|(k, v)| Ok((*k, native.project(v)?))).collect::<Result<_>>()?,
            None => BTreeMap::new(), // no graph: the class side must vanish
        };
        let cmps = compare_vectors(&settings, &class.model, &mvec, &cvec, nb, &tag)?;
        let diff: Vec<&Cmp> = cmps.iter().filter(|c| !c.equal).collect();
        outcome.class_values += cmps.len();
        outcome.class_different += diff.len();
        report["class_level"] = json!({"values": cmps.len(), "different": diff.len(),
            "status": if t.group.is_none() { if diff.is_empty() {"no_graph_and_zero"} else {"no_graph_but_not_zero"} }
                      else if diff.is_empty() {"equal"} else {"different"},
            "entries": cmps.iter().map(|c| c.entry.clone()).collect::<Vec<_>>()});
        for d in &diff {
            outcome.located.push(json!({"class": h.class, "level": "class", "at": d.entry}));
        }
        // graph level
        if graph_level && identity {
            let cscheme = &cm.scheme;
            let mut comp_by_key: BTreeMap<String, Vec<String>> = BTreeMap::new();
            for (id, _) in &t.graphs {
                let p = &t.dots[id];
                let g = dot::parse(&fs::read_to_string(p)?).map_err(|e| eyre!("{}: {e}", p.display()))?;
                let key = graph_key(&g, cscheme, inputs.pair_content).map_err(|e| eyre!("{id}: {e}"))?;
                if !class_by_key.contains_key(&key) {
                    return Err(refused(
                        "unmapped_component_graph",
                        format!("tuple {}: component graph {id} has a multiplet key no class graph has", t.name),
                    ));
                }
                comp_by_key.entry(key).or_default().push(id.clone());
            }
            // the component graphs reproduce the group record (identity member only: the same records)
            if let (true, Some(group)) = (identity, &t.group) {
                let order = i64::from(h.order);
                let mut sum: BTreeMap<(u32, u32), Atom> = BTreeMap::new();
                for (id, loops) in &t.graphs {
                    let w = if (order - i64::from(*loops)) % 2 == 0 { 1 } else { -1 };
                    for (k, v) in keys_of_record(&t.records[id], id)? {
                        let e = sum.entry(k).or_insert(Atom::Zero);
                        *e = &*e + &(&v * &Atom::num(w));
                    }
                }
                let gk = keys_of_record(group, &t.name)?;
                let as1 = |m: &BTreeMap<(u32, u32), Atom>| m.iter().map(|(k, v)| (*k, vec![v.clone()])).collect::<BTreeMap<_, _>>();
                let cmp = compare_vectors(&settings, &cm.model, &as1(&sum), &as1(&gk), 1, &json!({}))?;
                if let Some(c) = cmp.iter().find(|c| !c.equal) {
                    return Err(refused("group_sum", format!("tuple {}: the per-graph records do not sum to the group record: {}", t.name, c.entry)));
                }
            }
            let mut groups = Vec::new();
            for (key, cids) in &class_by_key {
                let mut mkeys = KeysJ::new();
                for id in cids {
                    for (k, v) in &class_graphs[id].keys {
                        let e = mkeys.entry(*k).or_insert_with(|| vec![Atom::Zero; v.len()]);
                        for (j, x) in v.iter().enumerate() {
                            e[j] = &e[j] + x;
                        }
                    }
                }
                let mvec = class_vector(&mkeys, &alpha[mi], nb);
                let mut cvec: BTreeMap<(u32, u32), Vec<Atom>> = BTreeMap::new();
                let comps = comp_by_key.get(key).cloned().unwrap_or_default();
                for id in &comps {
                    for (k, v) in &moved[&(mi, *ti, Some(id.clone()))] {
                        let pv = native.project(v)?;
                        let e = cvec.entry(*k).or_insert_with(|| vec![Atom::Zero; nb]);
                        for g in 0..nb {
                            e[g] = &e[g] + &pv[g];
                        }
                    }
                }
                let gtag = json!({"tuple": t.tuple, "member": m, "class_graphs": cids, "component_graphs": comps.len()});
                let cmps = compare_vectors(&settings, &class.model, &mvec, &cvec, nb, &gtag)?;
                let nd = cmps.iter().filter(|c| !c.equal).count();
                outcome.graph_values += cmps.len();
                outcome.graph_different += nd;
                for d in cmps.iter().filter(|c| !c.equal) {
                    outcome.located.push(json!({"class": h.class, "level": "graph", "at": d.entry}));
                }
                groups.push(json!({"class_graphs": cids, "merged": cids.len() > 1, "component_graphs": comps,
                                   "values": cmps.len(), "different": nd,
                                   "entries": cmps.iter().filter(|c| !c.equal).map(|c| c.entry.clone()).collect::<Vec<_>>()}));
            }
            report["graph_level"] = json!({"keys": groups.len(), "groups": groups});
        }
        tuple_reports.push(report);
    }
    let gram_json: Vec<Vec<String>> = gram.iter().map(|r| r.iter().map(Qi::to_text).collect()).collect();
    let out = json!({
        "schema": REPORT_SCHEMA, "mode": "compare", "class": h.class, "order": h.order,
        "class_record": {"path": class.path, "sha256": file_sha256(&class.path)?, "basis": class.record.basis.id,
                         "elements": class.record.basis.elements.len(), "gram_evaluated_here": gram_json},
        "model": {"path": class.model_path, "sha256": file_sha256(&class.model_path)?},
        "component_model": {"path": cm.path, "sha256": file_sha256(&cm.path)?},
        "native": inputs.native, "native_basis": tensors.native_basis_text,
        "native_colour_factors": native.factors.len(),
        "members": inputs.members, "plant": format!("{:?}", inputs.plant),
        "graph_pairing": if inputs.pair_content { "content_key" } else { "multiplet_key" },
        "tuples": tuple_reports.len(),
        "class_level": {"values": outcome.class_values, "different": outcome.class_different},
        "graph_level": if graph_level { json!({"values": outcome.graph_values, "different": outcome.graph_different,
                                                "class_graphs": class_graphs.len(), "keys": class_by_key.len()}) } else { Value::Null },
        "verdict": if outcome.class_different + outcome.graph_different == 0 {"equal"} else {"different"},
        "located": outcome.located,
        "per_tuple": tuple_reports,
    });
    fs::write(&inputs.out, serde_json::to_string_pretty(&out)?)?;
    Ok(outcome)
}

// ---------------------------------------------------------------------------------------------------------------
// Bose symmetry
// ---------------------------------------------------------------------------------------------------------------

/// What `bose` found.
#[derive(Debug, Default)]
pub struct BoseOutcome {
    /// Permutations checked (identity excluded).
    pub permutations: usize,
    /// Values compared.
    pub values: usize,
    /// Of them different.
    pub different: usize,
}

/// The Bose symmetry of a class record (see the module).
pub fn bose(class_record: &Path, model: &Path, plant: Plant, out: &Path) -> Result<BoseOutcome> {
    let settings = bmhv_settings();
    let class = ClassSide::read(class_record, model)?;
    let tensors = Tensors::new(&class, None)?;
    let gram = tensors.gram()?;
    if gram != class.record.basis.gram {
        return Err(refused("gram", format!("the written basis evaluated here gives {gram:?}, written {:?}", class.record.basis.gram)));
    }
    let h = class.header().clone();
    let n = h.legs.len();
    let joins = class.joins()?;
    let ne = class.record.basis.elements.len();
    let mut outcome = BoseOutcome::default();
    let mut reports = Vec::new();
    // the Grassmann parity of a class leg: from the class model's particle statistics
    let text = fs::read_to_string(model)?;
    let mv: Value = serde_json::from_str(&text)?;
    let odd_of = |p: &str| -> Result<bool> {
        let x = mv["particles"]
            .as_array()
            .and_then(|a| a.iter().find(|q| q["name"] == p))
            .ok_or_else(|| eyre!("class leg particle {p} not in the model"))?;
        Ok(x["statistics"] == "fermionic")
    };
    let odd: Vec<bool> = h.legs.iter().map(|l| odd_of(&l.particle)).collect::<Result<_>>()?;
    for pi in identical_permutations(&h.legs) {
        if pi.iter().enumerate().all(|(i, k)| i == *k) {
            continue;
        }
        outcome.permutations += 1;
        // the labels of leg pi[i] renamed to those of leg i
        let mut momentum = BTreeMap::new();
        let mut hedge = BTreeMap::new();
        for i in 0..n {
            momentum.insert(joins[pi[i]].0, joins[i].0);
            hedge.insert(joins[pi[i]].1, joins[i].1);
        }
        let sign = restricted_sign(&pi, &odd);
        // inv[m] = i with pi[i] = m (1-based legs; index 0 unused)
        let mut inv = vec![0u32; n + 1];
        for i in 0..n {
            inv[pi[i] + 1] = i as u32 + 1;
        }
        let p = tensors.permutation_matrix(&class, &inv)?;
        let legs = target_legs(&class, plant)?;
        let mut relabelled: Vec<BTreeMap<(u32, u32), Atom>> = Vec::new();
        for j in 0..ne {
            let kj: BTreeMap<(u32, u32), Atom> = class.keys.iter().map(|(k, v)| (*k, v[j].clone())).collect();
            relabelled.push(relabel_keys(&settings, &class.model, &kj, &legs, &momentum, &hedge, sign)?);
        }
        let mut new: KeysJ = KeysJ::new();
        for key in class.keys.keys() {
            let mut v = vec![Atom::Zero; ne];
            for k in 0..ne {
                for j in 0..ne {
                    if !p[k][j].is_zero() {
                        let r = relabelled[j].get(key).cloned().unwrap_or(Atom::Zero);
                        v[k] = &v[k] + &(&r * &qi_atom(&p[k][j]));
                    }
                }
            }
            new.insert(*key, v);
        }
        for (j, r) in relabelled.iter().enumerate() {
            for key in r.keys() {
                if !class.keys.contains_key(key) {
                    return Err(eyre!("element {j}: the relabelling made key {key:?}"));
                }
            }
        }
        let ident = vec![vec![Qi::new(Rational::from(1), Rational::from(0))]];
        let mut entries = Vec::new();
        for j in 0..ne {
            let a: KeysJ = new.iter().map(|(k, v)| (*k, vec![v[j].clone()])).collect();
            let b: KeysJ = class.keys.iter().map(|(k, v)| (*k, vec![v[j].clone()])).collect();
            let cmps = compare_vectors(&settings, &class.model, &class_vector(&a, &ident, 1), &class_vector(&b, &ident, 1), 1, &json!({"j": j}))?;
            outcome.values += cmps.len();
            outcome.different += cmps.iter().filter(|c| !c.equal).count();
            entries.extend(cmps.into_iter().map(|c| c.entry));
        }
        reports.push(json!({"permutation": pi, "sign": sign,
                            "P": p.iter().map(|r| r.iter().map(Qi::to_text).collect::<Vec<_>>()).collect::<Vec<_>>(),
                            "entries": entries}));
    }
    let doc = json!({
        "schema": REPORT_SCHEMA, "mode": "bose", "class": h.class, "order": h.order,
        "class_record": {"path": class.path, "sha256": file_sha256(&class.path)?, "basis": class.record.basis.id},
        "plant": format!("{plant:?}"), "permutations": outcome.permutations, "values": outcome.values,
        "different": outcome.different,
        "verdict": if outcome.permutations == 0 { "no_identical_legs" } else if outcome.different == 0 { "symmetric" } else { "not_symmetric" },
        "per_permutation": reports,
    });
    fs::write(out, serde_json::to_string_pretty(&doc)?)?;
    Ok(outcome)
}

// ---------------------------------------------------------------------------------------------------------------
// The contraction check against graph and model
// ---------------------------------------------------------------------------------------------------------------

/// The plants on one networks line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum D3Plant {
    /// An external label summed with itself (one other label of a product replaced by an open label of it).
    SelfSummed,
    /// One declared tensor removed from every product.
    TensorRemoved,
    /// The labels of two class legs exchanged.
    LegsExchanged,
}

impl D3Plant {
    /// From a name.
    pub fn from_name(n: &str) -> Result<Self> {
        match n {
            "self_summed" => Ok(Self::SelfSummed),
            "tensor_removed" => Ok(Self::TensorRemoved),
            "legs_exchanged" => Ok(Self::LegsExchanged),
            o => Err(eyre!("unknown d3 plant {o:?} (self_summed, tensor_removed, legs_exchanged)")),
        }
    }
}

fn plant_network(
    m: &feynkit_renorm::networks::build::NetModel,
    net: &feynkit_renorm::index_model::ExplicitNetwork,
    plant: D3Plant,
    legs: (u32, u32),
) -> Result<feynkit_renorm::networks::formats::NetworkJson> {
    use feynkit_renorm::index_model::{Head, Label, OpenLabel};
    let mut n = net.clone();
    match plant {
        D3Plant::SelfSummed => {
            for t in &mut n.terms {
                let open: Option<Label> = t.factors.iter().flat_map(|f| f.args.iter()).find(|l| matches!(l, Label::Open(_))).copied();
                if let Some(o) = open {
                    'outer: for f in &mut t.factors {
                        for a in &mut f.args {
                            if *a != o {
                                *a = o;
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
        D3Plant::TensorRemoved => {
            for t in &mut n.terms {
                if let Some(k) = t.factors.iter().position(|f| matches!(f.head, Head::Tensor(_))) {
                    t.factors.remove(k);
                }
            }
        }
        D3Plant::LegsExchanged => {
            for t in &mut n.terms {
                for f in &mut t.factors {
                    for a in &mut f.args {
                        if let Label::Open(OpenLabel { leg, slot }) = *a {
                            if leg == legs.0 {
                                *a = Label::Open(OpenLabel { leg: legs.1, slot });
                            } else if leg == legs.1 {
                                *a = Label::Open(OpenLabel { leg: legs.0, slot });
                            }
                        }
                    }
                }
            }
        }
    }
    // the planted network written as a record would write it: through THE canonical form when it admits it, else the
    // terms as written by hand (a malformed network)
    match m.vm.canonical(&n) {
        Ok(c) => Ok(feynkit_renorm::networks::build::network_json(&c)),
        Err(e) => {
            // the canonical form refuses the planted network: the SAME plant written into the record's terms
            // directly (the record's hash left as it was: a record whose network was changed after it was written)
            let mut j = feynkit_renorm::networks::build::network_json(&m.vm.canonical(net).map_err(|e| eyre!("{e:?}"))?);
            for t in &mut j.terms {
                match plant {
                    D3Plant::SelfSummed => {
                        let open = t.factors.iter().flat_map(|f| f.args.iter()).find(|l| matches!(l, LabelRef::Open { .. })).copied();
                        if let Some(o) = open {
                            'outer: for f in &mut t.factors {
                                for a in &mut f.args {
                                    if *a != o {
                                        *a = o;
                                        break 'outer;
                                    }
                                }
                            }
                        }
                    }
                    D3Plant::TensorRemoved => {
                        if let Some(k) = t.factors.iter().position(|f| f.head != "delta") {
                            let f = t.factors.remove(k);
                            if let Some(c) = t.content.get_mut(&f.head) {
                                *c -= 1;
                            }
                            t.content.retain(|_, c| *c > 0);
                        }
                    }
                    D3Plant::LegsExchanged => {
                        for f in &mut t.factors {
                            for a in &mut f.args {
                                if let LabelRef::Open { leg, slot } = *a {
                                    if leg == legs.0 {
                                        *a = LabelRef::Open { leg: legs.1, slot };
                                    } else if leg == legs.1 {
                                        *a = LabelRef::Open { leg: legs.0, slot };
                                    }
                                }
                            }
                        }
                    }
                }
            }
            j.canonical = format!("{} [planted {plant:?}; the canonical form refused it: {e:?}]", j.canonical);
            Ok(j)
        }
    }
}

/// What `d3` found.
#[derive(Debug, Default)]
pub struct D3Outcome {
    /// Lines checked.
    pub lines: usize,
    /// Of them different from the graph and the model.
    pub different: usize,
    /// Contracted decorations checked.
    pub decorations: usize,
    /// Of them different.
    pub decorations_different: usize,
}

/// The networks of a class (DOT-only output and contracted records) rebuilt from the DOTs and the model and compared.
#[allow(clippy::too_many_arguments)]
pub fn d3(
    model: &Path,
    class: &str,
    dots: &Path,
    networks: &Path,
    contracted: &[PathBuf],
    plant: Option<(D3Plant, String, (u32, u32))>,
    out: &Path,
) -> Result<D3Outcome> {
    let text = fs::read_to_string(model)?;
    let form = plain_form(&text)?;
    let m = feynkit_renorm::networks::build::NetModel::from_text(&text).map_err(|e| eyre!("REFUSED {e}"))?;
    let fields = m.class_fields(class).map_err(|e| eyre!("REFUSED {e}"))?;
    let mut dot_map = BTreeMap::new();
    dot_files(dots, &mut dot_map)?;
    let mut built: BTreeMap<String, feynkit_renorm::networks::build::GraphNets> = BTreeMap::new();
    let mut get = |id: &str| -> Result<feynkit_renorm::networks::build::GraphNets> {
        if let Some(g) = built.get(id) {
            return Ok(g.clone());
        }
        let p = dot_map.get(id).ok_or_else(|| refused("missing_dot", format!("graph {id}")))?;
        let g = m
            .build_graph(class, &fields, &fs::read_to_string(p)?)
            .map_err(|e| refused(&e.name, format!("{}: {}", e.graph, e.detail)))?;
        built.insert(id.to_owned(), g.clone());
        Ok(g)
    };
    let mut outcome = D3Outcome::default();
    let mut diffs = Vec::new();
    let mut planted_done = false;
    let mut planted_via = "";
    for v in read_jsonl(&networks.join(class).join("networks.jsonl"))? {
        let mut line = NetworksLine::read(&v).map_err(|e| refused("networks", e))?;
        let g = get(&line.graph)?;
        let d = g
            .decorations
            .iter()
            .find(|d| d.labels == line.labels)
            .ok_or_else(|| refused("decoration", format!("{} {:?}: no such decoration in the DOT", line.graph, line.labels)))?;
        if let Some((p, gid, legs)) = &plant {
            if *gid == line.graph && !planted_done {
                line.network = plant_network(&m, &d.network, *p, *legs)?;
                planted_via = if line.network.canonical.contains("[planted") { "terms written directly (the canonical form refuses the planted network)" } else { "through the canonical form (a consistent record)" };
                planted_done = true;
            }
        }
        let rebuilt = feynkit_renorm::networks::build::network_json(&d.canonical);
        let mut what = Vec::new();
        if line.network.sha256 != rebuilt.sha256 {
            what.push("sha256");
        }
        if line.network.canonical != rebuilt.canonical {
            what.push("canonical");
        }
        if line.network.terms != rebuilt.terms || line.network.zero != rebuilt.zero {
            what.push("terms");
        }
        if line.legs != g.legs {
            what.push("legs");
        }
        if line.index_model_sha256 != m.fingerprint {
            what.push("index_model");
        }
        outcome.lines += 1;
        if !what.is_empty() {
            outcome.different += 1;
            diffs.push(json!({"graph": line.graph, "labels": feynkit_renorm::networks::formats::monomial_json(&line.labels), "fields": what}));
        }
    }
    if let Some((_, gid, _)) = &plant {
        if !planted_done {
            return Err(eyre!("the plant's graph {gid} has no networks line"));
        }
    }
    for p in contracted {
        for v in read_jsonl(p)? {
            let line = ContractedLine::read(&v, form).map_err(|e| refused("contracted", e))?;
            let id = line.raw.get("id").and_then(Value::as_str).unwrap_or_default().to_owned();
            let g = get(&id)?;
            let want: Vec<(feynkit_renorm::networks::formats::Monomial, String)> =
                g.decorations.iter().map(|d| (d.labels.clone(), d.canonical.sha256())).collect();
            outcome.decorations += line.decorations.len();
            if line.decorations != want {
                outcome.decorations_different += 1;
                diffs.push(json!({"contracted_graph": id}));
            }
            if line.class_legs != g.legs {
                diffs.push(json!({"contracted_graph": id, "fields": ["class_legs"]}));
                outcome.decorations_different += 1;
            }
        }
    }
    let doc = json!({
        "schema": REPORT_SCHEMA, "mode": "d3", "class": class, "model": {"path": model, "sha256": file_sha256(model)?},
        "plant": plant.as_ref().map(|(p, g, l)| json!({"plant": format!("{p:?}"), "graph": g, "legs": [l.0, l.1], "written": planted_via})),
        "lines": outcome.lines, "different": outcome.different,
        "contracted_decorations": outcome.decorations, "contracted_different": outcome.decorations_different,
        "verdict": if outcome.different + outcome.decorations_different == 0 { "equal" } else { "different" },
        "differences": diffs,
    });
    fs::write(out, serde_json::to_string_pretty(&doc)?)?;
    Ok(outcome)
}

// ---------------------------------------------------------------------------------------------------------------
// Data-level plants
// ---------------------------------------------------------------------------------------------------------------

/// PLANT: the values of one graph's contracted record negated (a wrong sign in one graph).
pub fn plant_sign(contracted: &Path, graph: &str, out: &Path) -> Result<()> {
    let mut lines = Vec::new();
    let mut found = false;
    for v in read_jsonl(contracted)? {
        // a plant tool of this comparison: it handles no flavour words, so the /1 form only
        let mut line = ContractedLine::read(&v, ValueForm::Plain).map_err(|e| refused("contracted", e))?;
        if line.raw.get("id").and_then(Value::as_str) == Some(graph) {
            found = true;
            for k in &mut line.keys {
                for x in &mut k.by_invariant {
                    x.value = (-parse_value(&x.value)?).expand().to_canonical_string();
                }
            }
        }
        lines.push(serde_json::to_string(&line.to_json())?);
    }
    if !found {
        return Err(eyre!("graph {graph} not in {}", contracted.display()));
    }
    fs::write(out, lines.join("\n") + "\n")?;
    Ok(())
}

/// PLANT: the values of two basis elements exchanged in every key of a class record.
pub fn plant_swap(class_record: &Path, a: usize, b: usize, out: &Path) -> Result<()> {
    // a plant tool of this comparison: it handles no flavour words, so the /1 form only
    let mut rec = ClassRecord::read(&read_json(class_record)?, ValueForm::Plain).map_err(|e| refused("class_record", e))?;
    for k in &mut rec.keys {
        for x in &mut k.by_invariant {
            if x.j == a {
                x.j = b;
            } else if x.j == b {
                x.j = a;
            }
        }
        k.by_invariant.sort_by(|x, y| (x.j, &x.dimension_factor, &x.flavour).cmp(&(y.j, &y.dimension_factor, &y.flavour)));
    }
    for z in &mut rec.keys_zero_in_sum {
        if z.j == a {
            z.j = b;
        } else if z.j == b {
            z.j = a;
        }
    }
    rec.keys_zero_in_sum.sort_by_key(|x| (x.r, x.k, x.j));
    let v = rec.to_json()?;
    ClassRecord::read(&v, ValueForm::Plain).map_err(|e| eyre!("the planted record does not read back: {e}"))?;
    fs::write(out, serde_json::to_string_pretty(&v)?)?;
    Ok(())
}

/// PLANT: production's transposition plant (its DOT-only coordinates) spliced into a copy of the production DOT-only
/// directory of one class: `class_bases.jsonl` and `networks.jsonl` production's, `coordinates.jsonl` the planted run's
/// with each line's `network_sha256` set to production's network of that decoration, so that the production
/// contraction tool contracts the planted coordinates.
pub fn plant_splice(networks: &Path, planted: &Path, class: &str, out: &Path) -> Result<usize> {
    fs::create_dir_all(out.join(class))?;
    fs::copy(networks.join("class_bases.jsonl"), out.join("class_bases.jsonl"))?;
    fs::copy(networks.join(class).join("networks.jsonl"), out.join(class).join("networks.jsonl"))?;
    let mut sha: BTreeMap<(String, feynkit_renorm::networks::formats::Monomial), String> = BTreeMap::new();
    for v in read_jsonl(&networks.join(class).join("networks.jsonl"))? {
        let l = NetworksLine::read(&v).map_err(|e| refused("networks", e))?;
        sha.insert((l.graph.clone(), l.labels.clone()), l.network.sha256.clone());
    }
    let mut lines = Vec::new();
    let mut changed = 0;
    let prod: BTreeMap<(String, feynkit_renorm::networks::formats::Monomial), Vec<String>> = read_jsonl(&networks.join(class).join("coordinates.jsonl"))?
        .iter()
        .map(|v| {
            // a plant tool of this comparison: it handles no flavour words, so the /1 form only
            let l = CoordinatesLine::read(v, ValueForm::Plain).map_err(|e| refused("coordinates", e))?;
            Ok(((l.graph.clone(), l.labels.clone()), l.coordinates.iter().map(|c| c.value.to_text()).collect()))
        })
        .collect::<Result<_>>()?;
    for v in read_jsonl(&planted.join(class).join("coordinates.jsonl"))? {
        let mut l = CoordinatesLine::read(&v, ValueForm::Plain).map_err(|e| refused("coordinates", e))?;
        let key = (l.graph.clone(), l.labels.clone());
        let s = sha.get(&key).ok_or_else(|| eyre!("planted line {key:?} not in production's networks"))?;
        let mine: Vec<String> = l.coordinates.iter().map(|c| c.value.to_text()).collect();
        if prod.get(&key) != Some(&mine) {
            changed += 1;
        }
        l.network_sha256 = s.clone();
        lines.push(serde_json::to_string(&l.to_json())?);
    }
    fs::write(out.join(class).join("coordinates.jsonl"), lines.join("\n") + "\n")?;
    Ok(changed)
}
