//! Keys of GammaLoop's UV forest as class data of the port: per-graph
//! records read, divided by their own loop normalisation, translated into
//! the vocabulary of [`crate::functional`] and evaluated on the port's
//! samples (port of the oracle's `extraction` translator and of the
//! evaluation step of its `gammaloop_backend`, Rust side).
//!
//! # Records
//!
//! One JSON record per generated component diagram (written by the forest's run,
//! `crates/gammalooprs/tests/uv_bmhv_order1.rs`): `particles` (one written particle per class leg),
//! `loops`, `loop_ratio` (`m/c`, the run's), `keys` (`"r,k"` -> canonical text of `Z(G) = -K_f T Rbar_eta
//! G`), `legs` (for every external momentum `P(n)` of GammaLoop's basis: its edge, half-edge, flow and the
//! class leg it belongs to) and `status` (`ok`; anything else is a refusal of the graph: its class has no
//! sum).
//!
//! # Units (the engine's record contract)
//!
//! GammaLoop's per-loop factor is `c = (i/(16 pi^2)) / (m/c)` (`m/c` the
//! record's `loop_ratio`, `-1` with GammaLoop's default normalisation); the
//! package's coefficients are `c_package[r, k] = -keys(r, k) / c^L` with `L`
//! the record's OWN loop count, never a factor fitted at another loop count.
//! A `pi` left after the division is refused. Only keys with `k >= 1` are
//! local data.
//!
//! # Translation ([`to_package`])
//!
//! As the oracle's `to_package`: linear combinations of compact vectors in an argument distributed; dummy
//! labels renamed canonically; Idenso's chain and trace shorthands undone; compact vectors in slots made
//! explicit; `mink(d)` full, `mink(4)` / `mink(dh)` reached through `gbar` / `ghat`; `P(n)`, `Q(e)` of an
//! external edge `sign * p(leg)`; Idenso's `t(a, i, j)` the package's `T(a, j, i)`, `f(a, b, c)` its `f(a,
//! c, b)` (the algebra library's `epsilon` is refused, [`IDENSO_LEVI_CIVITA`]); `cas(2, R)`, `idx(2, R)` of
//! `SU(N)` as numbers; couplings through the written model's couplings and reverse map; the building blocks
//! of the new engine's key form [`BLOCKS_KEY_FORM`] (`pbar`, `phat`, `gbar`, `ghat`, the Levi-Civita tensor
//! `levi_civita` with `+1`, which is the port's `eps`). Refused by name ([`KeyError`]): an unknown head or
//! symbol, an auxiliary mass, a logarithm, a loop momentum, `pi`, a regulator or the tag inside a
//! coefficient, a power other than a positive integer, a floating-point number, a zeta value that is not a
//! declared constant ([`crate::constants`]). A declared constant (`symbolica::zeta(3)`) becomes its store
//! symbol (`feynkit_renorm::zeta3`); it is read only where THE raw rule admits it (per key of every record,
//! by the record's scheme, ghost number and loops, before and after the translation,
//! [`crate::constants::check_key`]); the class data split every key linearly into channels (the part
//! without a constant and one channel per constant) and evaluate each channel on its own (a constant is
//! never given a number). C1's flag `master_constant` raised on a record still refuses it (no
//! explained-flag path).
//!
//! # Class data ([`RecordSource`])
//!
//! The data of a multiplet-level class on port samples are the sum over its
//! component tuples of the translated keys of every diagram of the tuple,
//! evaluated on the samples with the component slots of each leg fixed
//! ([`crate::fingerprint::Samples::reduced`]). A class whose graph list has a
//! graph without an `ok` record, or a class without a graph list, is REFUSED
//! (no sum), never zero; a class that the run lists with no diagram is zero
//! only when the caller has recorded it as verified zero
//! ([`RecordSource::accept_empty`], with the reason).
//!
//! Also refused (fail closed, by graph): a position listed twice in
//! `graphs.json` or a record whose own `position` is another; a record whose
//! `loop_ratio` differs by value from the run's
//! ([`RecordSource::with_loop_ratio`], `-1` by default: GammaLoop's default
//! normalisation, the forest runner's); unclean engine checks or `engine_c12`
//! checks (missing ones included); keys in raw form (`key_form` other than
//! `canonical` and [`crate::summed_labels::KEY_FORM`]) without the
//! canonicalisation error that the runner records with them
//! (`canonical_error`).
//!
//! Every key is read in the one canonical form of summed labels
//! ([`crate::summed_labels`], [`package_keys_of`]): a key of records version 1
//! (`canonical`) or `raw` is canonicalised when it is read; a key of a record
//! of version 2 ([`crate::summed_labels::KEY_FORM`]) must already be in it.

use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    path::{Path, PathBuf},
    sync::Mutex,
};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    symbol,
};
use thiserror::Error;

pub mod class_records;
pub mod ng_decode;
#[cfg(test)]
mod veto_tests;

use crate::direct::DataForm;
use crate::{
    fields::Space,
    fingerprint::{Fingerprinter, Samples},
    functional::{LabelKind, Leg, coupling, fresh, heads, label_kind, parameter},
    laurent_data::{LaurentSource, ParametricLaurent},
    matching::MatchingError,
    readout::Laurent,
    spec::Model,
};

/// Refusals of the translator and of the record reader.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum KeyError {
    /// A coefficient the translator refuses (module documentation).
    #[error("translation: {0}")]
    Translation(String),
    /// A record that cannot be read.
    #[error("record: {0}")]
    Record(String),
    /// A class without a complete set of records.
    #[error("incomplete class {class}: {reason}")]
    Incomplete {
        /// The class.
        class: String,
        /// Why.
        reason: String,
    },
    /// The model file's reverse map of parameters refused by THE one check of its rows
    /// ([`crate::reverse_map::check_rows`], run by [`ForestCouplings::from_model_json`] with the reader's port before
    /// any row is mapped): the number of findings and the first one, word for word. Its fixed name is
    /// [`REVERSE_MAP_ROW`].
    #[error("ReverseMapRow: the model file's reverse map: {count} finding(s) of reverse_map::check_rows; the first: {first}")]
    ReverseMapRow {
        /// The number of findings.
        count: usize,
        /// The first finding, word for word.
        first: String,
    },
}

/// The fixed name of [`KeyError::ReverseMapRow`], the first word of its text.
pub const REVERSE_MAP_ROW: &str = "ReverseMapRow";

fn tr(text: impl Into<String>) -> KeyError {
    KeyError::Translation(text.into())
}

const AUXILIARY_MASSES: [&str; 8] = [
    "M", "M_vac", "M_exp", "mUV", "mUVexp", "muv", "muvsq", "mUVsq",
];
/// The key form of the new engine's records (`bmhv_blocks/2`; a record of any other key form is refused by name): couplings written in the
/// input parameters (the loop factors of inserted vertices as numbers and `pi`), the
/// building blocks `gammalooprs::pbar(i, mink(dim, mu))`, `phat(..)` (barred and hatted
/// parts of external momentum `i`), `gbar(mink(dim, mu), mink(dim, nu))`, `ghat(..)`,
/// `dot(P(i, mink(4)), P(j, mink(4)))` and `dot(P(i, mink(dh)), P(j, mink(dh)))`, the
/// Levi-Civita tensor `gammalooprs::levi_civita` with `levi_civita(0,1,2,3) = +1` (the
/// port's `eps`, no factor: the convention is the writer's, `feynkit_model::levi_civita`;
/// the algebra library's own `epsilon` in a record is refused, [`IDENSO_LEVI_CIVITA`]).
/// Read by [`package_keys_blocks`] and [`to_package`]; the reader of record
/// sets keeps the form ([`crate::engine_sets`]).
pub const BLOCKS_KEY_FORM: &str = "bmhv_blocks/2";

/// The refusal name of a record that holds the algebra library's Levi-Civita tensor (`epsilon`, normalised
/// `epsilon^{0123} = -i`) instead of the engine's `levi_civita`: no current writer emits it (the engine converts
/// it once, `feynkit_model::levi_civita::idenso_factor`), and the older form is not read (no legacy support).
pub const IDENSO_LEVI_CIVITA: &str = "IdensoLeviCivita";

const PLACEHOLDERS: [&str; 4] = [
    "AutG",
    "GrassmannSign",
    "InternalFermionLoopSign",
    "ExternalFermionOrderingSign",
];
const SLOTS: [&str; 5] = ["mink", "bis", "cof", "coad", "dind"];
const LABEL_SLOTS: [&str; 4] = ["mink", "bis", "cof", "coad"];

fn fun_name(view: AtomView) -> Option<String> {
    match view {
        AtomView::Fun(f) => Some(f.get_symbol().get_stripped_name().to_owned()),
        _ => None,
    }
}

fn args(view: AtomView) -> Vec<AtomView> {
    match view {
        AtomView::Fun(f) => f.iter().collect(),
        _ => Vec::new(),
    }
}

fn terms(atom: &Atom) -> Vec<Atom> {
    let e = atom.expand();
    match e.as_view() {
        AtomView::Add(a) => a.iter().map(|t| t.to_owned()).collect(),
        _ if e.is_zero() => Vec::new(),
        _ => vec![e],
    }
}

fn positive_integer(view: AtomView) -> Option<u64> {
    match view {
        AtomView::Num(_) => {
            let text = view.to_canonical_string();
            text.parse::<u64>().ok().filter(|n| *n > 0)
        }
        _ => None,
    }
}

/// The factors of a term, a positive integer power of a function written as
/// repeated factors (every other power stays one factor).
fn factors(term: AtomView) -> Vec<Atom> {
    let list: Vec<AtomView> = match term {
        AtomView::Mul(m) => m.iter().collect(),
        other => vec![other],
    };
    let mut out = Vec::new();
    for f in list {
        if let AtomView::Pow(p) = f {
            let (base, exp) = p.get_base_exp();
            if matches!(base, AtomView::Fun(_))
                && let Some(n) = positive_integer(exp)
            {
                for _ in 0..n {
                    out.push(base.to_owned());
                }
                continue;
            }
        }
        out.push(f.to_owned());
    }
    out
}

/// Rebuilds `view` bottom-up; `f(function, rebuilt args)` may replace a
/// function.
fn rebuild(view: AtomView, f: &mut dyn FnMut(AtomView, &[Atom]) -> Option<Atom>) -> Atom {
    match view {
        AtomView::Fun(fun) => {
            let a: Vec<Atom> = fun.iter().map(|x| rebuild(x, f)).collect();
            if let Some(new) = f(view, &a) {
                return new;
            }
            let mut b = FunctionBuilder::new(fun.get_symbol());
            for x in &a {
                b = b.add_arg(x);
            }
            b.finish()
        }
        AtomView::Add(add) => {
            let mut out = Atom::Zero;
            for x in add.iter() {
                out += rebuild(x, f);
            }
            out
        }
        AtomView::Mul(mul) => {
            let mut out = Atom::num(1);
            for x in mul.iter() {
                out *= rebuild(x, f);
            }
            out
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            rebuild(b, f).pow(rebuild(e, f))
        }
        other => other.to_owned(),
    }
}

/// `D` of a compact vector `Q(.., mink(D))`, `P(.., mink(D))`, `K(.., mink(D))`.
fn compact_space(view: AtomView) -> Option<Atom> {
    let name = fun_name(view)?;
    if !matches!(name.as_str(), "Q" | "P" | "K") {
        return None;
    }
    let a = args(view);
    let last = *a.last()?;
    if fun_name(last).as_deref() == Some("mink") {
        let inner = args(last);
        if inner.len() == 1 {
            return Some(inner[0].to_owned());
        }
    }
    None
}

/// `[(c, V)]` if `view` is a sum of numbers times compact vectors.
fn combination(view: AtomView) -> Option<Vec<(Atom, Atom)>> {
    let list: Vec<AtomView> = match view {
        AtomView::Add(a) => a.iter().collect(),
        AtomView::Mul(_) => vec![view],
        _ => return None,
    };
    let mut out = Vec::new();
    for term in list {
        let fs: Vec<AtomView> = match term {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        let vectors: Vec<&AtomView> = fs.iter().filter(|f| compact_space(**f).is_some()).collect();
        let numbers: Vec<&AtomView> = fs
            .iter()
            .filter(|f| matches!(f, AtomView::Num(_)))
            .collect();
        if vectors.len() != 1 || vectors.len() + numbers.len() != fs.len() {
            return None;
        }
        let mut c = Atom::num(1);
        for n in numbers {
            c *= n.to_owned();
        }
        out.push((c, vectors[0].to_owned()));
    }
    Some(out)
}

fn call(head: Symbol, a: &[Atom]) -> Atom {
    let mut b = FunctionBuilder::new(head);
    for x in a {
        b = b.add_arg(x);
    }
    b.finish()
}

/// Every function argument that is a linear combination of compact vectors
/// distributed over the function.
pub fn linear_arguments(atom: &Atom) -> Atom {
    fn go(view: AtomView) -> Atom {
        match view {
            AtomView::Fun(fun) => {
                let a: Vec<Atom> = fun.iter().map(go).collect();
                for (j, x) in a.iter().enumerate() {
                    if let Some(comb) = combination(x.as_view()) {
                        let mut total = Atom::Zero;
                        for (c, v) in comb {
                            let mut b = a.clone();
                            b[j] = v;
                            total += c * go(call(fun.get_symbol(), &b).as_view());
                        }
                        return total;
                    }
                }
                call(fun.get_symbol(), &a)
            }
            AtomView::Add(add) => {
                let mut out = Atom::Zero;
                for x in add.iter() {
                    out += go(x);
                }
                out
            }
            AtomView::Mul(mul) => {
                let mut out = Atom::num(1);
                for x in mul.iter() {
                    out *= go(x);
                }
                out
            }
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                go(b).pow(e.to_owned())
            }
            other => other.to_owned(),
        }
    }
    go(atom.as_view())
}

/// Every contracted index label of a slot renamed canonically
/// (`feynkit_renorm_forest::summed(n)`, `n` the rank of its text); open slots `hedge(..)` kept.
pub fn relabel_dummies(atom: &Atom) -> Atom {
    let mut labels: BTreeSet<String> = BTreeSet::new();
    atom.as_view().visitor(&mut |v| {
        if let Some(name) = fun_name(v)
            && LABEL_SLOTS.contains(&name.as_str())
        {
            let a = args(v);
            if a.len() == 2 && fun_name(a[1]).as_deref() != Some("hedge") {
                labels.insert(a[1].to_canonical_string());
            }
        }
        true
    });
    if labels.is_empty() {
        return atom.clone();
    }
    let rank: HashMap<String, usize> = labels
        .into_iter()
        .enumerate()
        .map(|(n, t)| (t, n))
        .collect();
    let dummy = symbol!("feynkit_renorm_forest::summed");
    rebuild(atom.as_view(), &mut |v, a| {
        let name = fun_name(v)?;
        if LABEL_SLOTS.contains(&name.as_str()) && a.len() == 2 {
            let text = args(v)[1].to_canonical_string();
            if let Some(n) = rank.get(&text) {
                let AtomView::Fun(f) = v else { return None };
                return Some(call(
                    f.get_symbol(),
                    &[a[0].clone(), dummy.call((*n as i64,))],
                ));
            }
        }
        None
    })
}

/// Idenso's chain and trace shorthands written as explicit contractions.
fn undo_shorthands(atom: &Atom) -> Result<Atom, KeyError> {
    use idenso::shorthands::UndoShorthands;
    use spenso::structure::abstract_index::AbstractIndex;
    let a = atom
        .undo_trace::<AbstractIndex>()
        .map_err(|e| tr(format!("undo_trace: {e}")))?;
    a.undo_chain::<AbstractIndex>()
        .map_err(|e| tr(format!("undo_chain: {e}")))
}

/// Compact vectors in slots made explicit; `dot(u, v)` / `g(u, v)` of two
/// compact vectors as their contraction.
pub fn explicit_indices(atom: &Atom) -> Result<Atom, KeyError> {
    let mink = symbol!("spenso::mink");
    let ix = symbol!("feynkit_renorm_forest::ix");
    let mut counter: i64 = 0;
    let component = |vector: AtomView, space: &Atom, counter: &mut i64| -> (Atom, Atom) {
        *counter += 1;
        let i = ix.call((*counter,));
        let a = args(vector);
        let AtomView::Fun(f) = vector else {
            unreachable!("a compact vector is a function")
        };
        let mut b: Vec<Atom> = a[..a.len() - 1].iter().map(|x| x.to_owned()).collect();
        b.push(mink.call((space, &i)));
        (call(f.get_symbol(), &b), i)
    };
    let mut out = Atom::Zero;
    for term in terms(atom) {
        let mut value = Atom::num(1);
        for fa in factors(term.as_view()) {
            let v = fa.as_view();
            let Some(name) = fun_name(v) else {
                value *= fa;
                continue;
            };
            let a = args(v);
            if matches!(name.as_str(), "dot" | "g")
                && a.len() == 2
                && compact_space(a[0]).is_some()
                && compact_space(a[1]).is_some()
            {
                let (d0, d1) = (compact_space(a[0]).unwrap(), compact_space(a[1]).unwrap());
                if d0 != d1 {
                    return Err(tr(format!(
                        "a scalar product of vectors of different spaces: {fa}"
                    )));
                }
                let (u, i) = component(a[0], &d0, &mut counter);
                let (w, _) = {
                    let AtomView::Fun(f) = a[1] else {
                        unreachable!()
                    };
                    let b = args(a[1]);
                    let mut c: Vec<Atom> = b[..b.len() - 1].iter().map(|x| x.to_owned()).collect();
                    c.push(mink.call((&d0, &i)));
                    (call(f.get_symbol(), &c), ())
                };
                value *= u * w;
                continue;
            }
            if compact_space(v).is_some() {
                return Err(tr(format!("a bare compact vector {fa}")));
            }
            let mut extra = Vec::new();
            let AtomView::Fun(f) = v else { unreachable!() };
            let mut new_args = Vec::new();
            for x in a {
                if let Some(space) = compact_space(x) {
                    let (comp, i) = component(x, &space, &mut counter);
                    extra.push(comp);
                    new_args.push(mink.call((&space, &i)));
                } else {
                    new_args.push(x.to_owned());
                }
            }
            let mut new = call(f.get_symbol(), &new_args);
            for e in extra {
                new *= e;
            }
            value *= new;
        }
        out += value;
    }
    Ok(out)
}

/// The external data of a component diagram: GammaLoop's half-edge `h` of an
/// external leg -> class leg (1-based); external momentum `n` and external
/// edge `e` -> `(leg, sign)` with `P(n) = sign p(leg)` (the port's momenta
/// are incoming: `sign = +1` for a momentum flowing into the graph).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ForestLegs {
    /// Half-edge -> leg.
    pub hedge_leg: BTreeMap<i64, usize>,
    /// External momentum -> (leg, sign).
    pub momentum: BTreeMap<i64, (usize, i64)>,
    /// External edge -> (leg, sign).
    pub edge: BTreeMap<i64, (usize, i64)>,
}

impl ForestLegs {
    /// From a record's `legs`.
    ///
    /// # Errors
    ///
    /// A leg entry without one of its fields, a flow other than `sink` /
    /// `source`, a leg named twice.
    pub fn from_json(legs: &serde_json::Value) -> Result<Self, KeyError> {
        let list = legs
            .as_array()
            .ok_or_else(|| KeyError::Record("no legs".into()))?;
        let mut out = ForestLegs::default();
        let mut seen = BTreeSet::new();
        for l in list {
            let get = |k: &str| {
                l[k].as_i64()
                    .ok_or_else(|| KeyError::Record(format!("leg {l}: no {k}")))
            };
            let (n, edge, hedge, leg) =
                (get("momentum")?, get("edge")?, get("hedge")?, get("leg")?);
            let sign = match l["flow"].as_str() {
                Some("sink") => 1,
                Some("source") => -1,
                _ => return Err(KeyError::Record(format!("leg {l}: no flow"))),
            };
            let leg = usize::try_from(leg).map_err(|_| KeyError::Record(format!("leg {l}")))? + 1;
            if !seen.insert(leg) {
                return Err(KeyError::Record(format!("leg {leg} named twice")));
            }
            out.hedge_leg.insert(hedge, leg);
            out.momentum.insert(n, (leg, sign));
            out.edge.insert(edge, (leg, sign));
        }
        Ok(out)
    }
}

/// The scalar symbols of a written model file: UFO coupling and parameter
/// names -> expressions in the port's parameter symbols.
#[derive(Clone, Debug, Default)]
pub struct ForestCouplings {
    map: HashMap<String, Atom>,
    /// couplings that cannot be substituted, with the reason (refused where used)
    refused: HashMap<String, String>,
}

impl ForestCouplings {
    /// From the JSON text of a format-2 file written by the port's (or the
    /// oracle's) writer: its reverse map of parameters and its couplings.
    ///
    /// FIRST, before any row is mapped, THE one check of the reverse map's rows,
    /// [`crate::reverse_map::check_rows`] with `model` as the port (the checks of the file alone
    /// and of the port): any finding refuses the file, [`KeyError::ReverseMapRow`]. Every refusal
    /// of a row is that check's; this reader keeps only the parsing it needs to map a row (a matrix
    /// entry's base and indices, the port's matrix). A `parameter` row maps the row's own name (the
    /// check refuses a row whose target is another name).
    ///
    /// # Errors
    ///
    /// [`KeyError::ReverseMapRow`]; a coupling that does not parse or names an unknown symbol. A
    /// coupling with a Laurent block is its `eps^0` term when every other term is zero (the
    /// oracle's rule); with a non-zero term at another power it is kept as a refusal: a coefficient
    /// that uses it is refused (not substitutable after the pole part). A symbolic multiplicity
    /// declared external and declared again, or with its conjugate alias `CC__<name>` declared or
    /// named by a row, is refused; the conjugate of an internal parameter that is not manifestly
    /// real is not formed, and a coupling that uses it is kept as a refusal.
    pub fn from_model_json(text: &str, model: &Model) -> Result<Self, KeyError> {
        let doc: serde_json::Value =
            serde_json::from_str(text).map_err(|e| KeyError::Record(format!("model file: {e}")))?;
        let rows = crate::reverse_map::check_rows(&doc, Some(model));
        if let Some(first) = rows.findings.first() {
            return Err(KeyError::ReverseMapRow {
                count: rows.findings.len(),
                first: first.clone(),
            });
        }
        let rmap = &doc["extensions"]["hepkit_renorm"]["reverse_map"]["parameters"];
        let rmap = rmap
            .as_object()
            .ok_or_else(|| KeyError::Record("model file: no reverse map of parameters".into()))?;
        let mut params: HashMap<String, Atom> = HashMap::new();
        let fe = symbol!("feynkit_renorm_forest::flavour_entry");
        let fec = symbol!("feynkit_renorm_forest::flavour_entry_conj");
        for (ufo, entry) in rmap {
            let kind = entry[0].as_str().unwrap_or_default();
            let name = entry[1].as_str().unwrap_or_default();
            if kind.starts_with("matrix_entry") {
                // `y_u(1,2)`: an entry of a flavour matrix, evaluated on the per-sample matrices
                let (base, idx) = name.split_once('(').ok_or_else(|| {
                    KeyError::Record(format!("model file: matrix entry {ufo}: {name}"))
                })?;
                let (i, j) = idx
                    .trim_end_matches(')')
                    .split_once(',')
                    .and_then(|(a, b)| {
                        Some((a.trim().parse::<i64>().ok()?, b.trim().parse::<i64>().ok()?))
                    })
                    .ok_or_else(|| {
                        KeyError::Record(format!("model file: matrix entry {ufo}: {name}"))
                    })?;
                if !model.is_matrix(base) {
                    return Err(KeyError::Record(format!(
                        "model file: {ufo}: {base} is not a flavour matrix"
                    )));
                }
                let b = Atom::var(symbol!(format!("feynkit_renorm_forest::{base}")));
                let e = fe.call((&b, i, j));
                let c = fec.call((&b, i, j));
                let value = match kind {
                    "matrix_entry" => e.clone(),
                    "matrix_entry_real" => (&e + &c) / Atom::num(2),
                    "matrix_entry_imaginary" => (&e - &c) / (Atom::num(2) * Atom::i()),
                    other => {
                        return Err(KeyError::Record(format!(
                            "model file: parameter {ufo} of kind {other:?}"
                        )));
                    }
                };
                // the conjugate of an entry (complexconjugate(..) in a coupling, read as `CC__<name>`)
                let conj = match kind {
                    "matrix_entry" => c,
                    _ => value.clone(),
                };
                params.insert(format!("CC__{ufo}"), conj);
                params.insert(ufo.clone(), value);
                continue;
            }
            let sym = match kind {
                "coupling" => coupling(model, name),
                "parameter" => parameter(model, ufo),
                "regulator" => continue,
                // the renormalisation parameters of the model file (internal, resolved from their
                // expressions below)
                "coefficient" | "coefficient_total" | "coefficient_class" => continue,
                other => {
                    return Err(KeyError::Record(format!(
                        "model file: parameter {ufo} of kind {other:?}"
                    )));
                }
            }
            .map_err(|e| KeyError::Record(format!("model file: {ufo}: {e}")))?;
            params.insert(format!("CC__{ufo}"), Atom::var(sym));
            params.insert(ufo.clone(), Atom::var(sym));
        }
        // the port model's SYMBOLIC multiplicity (`sm_ng`'s `N_g`): a model file of the renormalised theory names it
        // in its counterterm couplings as an EXTERNAL parameter without a reverse-map row; it is bound, as a
        // `parameter` row would be, to the port parameter of that name (the symbol the class-record reader gives the
        // flavour spaces' dimension, `class_records` and `ng_decode`), and ONLY when the model file declares it
        // external and the reverse map does not name it. Any other unknown symbol stays refused by name; a model of
        // numeric multiplicity binds nothing here.
        if let Some(m) = model.multiplicity().symbol()
            && !rmap.contains_key(m)
        {
            let natures = |n: &str| -> Vec<String> {
                doc["parameters"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .filter(|p| p["name"].as_str() == Some(n))
                    .map(|p| p["nature"].as_str().unwrap_or("(no nature)").to_owned())
                    .collect()
            };
            let declared = natures(m);
            if declared.iter().any(|n| n == "external") {
                // The binding gives TWO spellings, `m` and its conjugate alias `CC__m`; a model file that declares
                // either otherwise is refused, never shadowed: `m` declared more than once (an internal of the same
                // name among them), `CC__m` declared or named by a row
                let alias = format!("CC__{m}");
                let alias_declared = natures(&alias);
                if declared.len() != 1 || !alias_declared.is_empty() || rmap.contains_key(&alias) {
                    return Err(KeyError::Record(format!(
                        "model file: the port's multiplicity {m} is declared as {declared:?} and its conjugate alias {alias} as {alias_declared:?}{}: the reader binds both to the port parameter {m} only for ONE external declaration of {m} and none of {alias} (refused)",
                        if rmap.contains_key(&alias) { ", named by a reverse-map row" } else { "" }
                    )));
                }
                let sym = parameter(model, m)
                    .map_err(|e| KeyError::Record(format!("model file: {m}: {e}")))?;
                params.insert(alias, Atom::var(sym));
                params.insert(m.to_owned(), Atom::var(sym));
            }
        }
        let ns = "feynkit_renorm_ufo";
        // internal parameters given by expressions (the renormalisation parameters of the model
        // file of the renormalised theory, which may refer to other internal parameters): resolved
        // into the port's parameter symbols, in dependency order; one whose expression names an
        // unknown symbol stays unresolved (a coupling that uses it is refused by name), a cycle too
        let mut pending: Vec<(String, String)> = doc["parameters"]
            .as_array()
            .into_iter()
            .flatten()
            .filter(|p| p["nature"].as_str() == Some("internal"))
            .filter_map(|p| {
                Some((
                    p["name"].as_str()?.to_owned(),
                    p["expression"].as_str()?.to_owned(),
                ))
            })
            .filter(|(n, _)| !params.contains_key(n))
            .collect();
        // An internal's conjugate alias `CC__name` is its own value only when that value is MANIFESTLY REAL: no
        // imaginary number in it, and every parameter it names its own conjugate (the same value with each parameter
        // replaced by its conjugate alias; a complex matrix entry is not). Otherwise the alias is not formed and is
        // refused where used, by this reason (never the value itself: the wrong sign of `complexconjugate(i*N_g)`)
        let mut conj_refused: HashMap<String, String> = HashMap::new();
        loop {
            let mut progress = false;
            let mut rest = Vec::new();
            for (name, text) in pending {
                let text = conjugates(&text.replace("1\u{1d456}", "\u{1d456}"))?;
                let Ok(parsed) = Atom::parse(&text, ns, Default::default()) else {
                    rest.push((name, text));
                    continue;
                };
                let (mut atom, mut conj) = (parsed.clone(), parsed);
                let (mut ok, mut conj_ok) = (true, true);
                for s in atom.get_all_symbols(true) {
                    if s.get_namespace() != ns {
                        continue;
                    }
                    let short = s.get_stripped_name();
                    match params.get(short) {
                        Some(v) => atom = atom.replace(Atom::var(s)).with(v.clone()),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                    // the conjugate of `x` is `CC__x`, of `CC__x` it is `x`
                    let other = short.strip_prefix("CC__").map_or_else(|| format!("CC__{short}"), str::to_owned);
                    match params.get(&other) {
                        Some(c) => conj = conj.replace(Atom::var(s)).with(c.clone()),
                        None => conj_ok = false,
                    }
                }
                if ok {
                    let v = atom.expand();
                    let real = conj_ok
                        && (&conj - &v).expand().is_zero()
                        && !v.to_canonical_string().contains('\u{1d456}');
                    if real {
                        params.insert(format!("CC__{name}"), v.clone());
                    } else {
                        conj_refused.insert(
                            format!("CC__{name}"),
                            format!(
                                "the conjugate of the internal parameter {name} = {v}: not manifestly real (an imaginary number, or a parameter that is not its own conjugate); the reader does not form it (refused where used)"
                            ),
                        );
                    }
                    params.insert(name, v);
                    progress = true;
                } else {
                    rest.push((name, text));
                }
            }
            pending = rest;
            if !progress || pending.is_empty() {
                break;
            }
        }
        let mut map = params.clone();
        // the conjugates not formed are refused by name where used (`get`), as a coupling that uses one (below)
        let mut refused = conj_refused.clone();
        'couplings: for c in doc["couplings"].as_array().into_iter().flatten() {
            let name = c["name"].as_str().unwrap_or_default().to_owned();
            // a Laurent block: its eps^0 term is the coupling, when every other term is zero
            // (the oracle's `Couplings`); a non-zero term at another power cannot be substituted
            // after the pole part
            let laurent_zero;
            let expr = if let Some(block) = c.get("laurent").filter(|l| !l.is_null()) {
                let terms = block["terms"].as_object().ok_or_else(|| {
                    KeyError::Record(format!("coupling {name}: a Laurent block without terms"))
                })?;
                let mut other = Vec::new();
                for (k, t) in terms {
                    if k.trim() == "0" {
                        continue;
                    }
                    let t = t
                        .as_str()
                        .unwrap_or_default()
                        .replace("1\u{1d456}", "\u{1d456}");
                    let zero = Atom::parse(&conjugates(&t)?, ns, Default::default())
                        .map(|a| a.expand().is_zero())
                        .unwrap_or(false);
                    if !zero {
                        other.push(k.clone());
                    }
                }
                if !other.is_empty() {
                    refused.insert(
                        name.clone(),
                        format!(
                            "coupling {name} has Laurent terms eps^{other:?} (not substitutable after the pole part)"
                        ),
                    );
                    continue;
                }
                laurent_zero = terms
                    .get("0")
                    .and_then(|t| t.as_str())
                    .unwrap_or("0")
                    .to_owned();
                laurent_zero.as_str()
            } else {
                c["expression"].as_str().ok_or_else(|| {
                    KeyError::Record(format!("coupling {name} without an expression"))
                })?
            };
            let text = expr.replace("1\u{1d456}", "\u{1d456}");
            // complexconjugate(x) of a parameter: the symbol CC__x (a real parameter: x itself)
            let text = conjugates(&text)?;
            let mut atom = Atom::parse(&text, ns, Default::default())
                .map_err(|e| KeyError::Record(format!("coupling {name}: {e}")))?;
            // The decision never depends on the order of the symbol set (a hash set): the coupling's symbols of the
            // file's namespace sorted by name; EVERY unknown symbol is refused (the file, the first by name) BEFORE
            // a conjugate the reader does not form defers the coupling (refused where used, by the first such
            // conjugate by name)
            let mut symbols: Vec<_> = atom.get_all_symbols(true).into_iter().filter(|s| s.get_namespace() == ns).collect();
            symbols.sort_by(|a, b| a.get_stripped_name().cmp(b.get_stripped_name()));
            if let Some(s) = symbols.iter().find(|s| {
                !params.contains_key(s.get_stripped_name()) && !conj_refused.contains_key(s.get_stripped_name())
            }) {
                return Err(KeyError::Record(format!("coupling {name}: unknown symbol {}", s.get_stripped_name())));
            }
            if let Some(reason) = symbols.iter().find_map(|s| conj_refused.get(s.get_stripped_name())) {
                // A conjugate the reader does not form: the coupling is refused where used
                refused.insert(name.clone(), format!("coupling {name}: {reason}"));
                continue 'couplings;
            }
            for s in symbols {
                atom = atom.replace(Atom::var(s)).with(params[s.get_stripped_name()].clone());
            }
            map.insert(name, atom.expand());
        }
        Ok(ForestCouplings { map, refused })
    }

    /// The expression of a UFO name (`Err` with the reason for a coupling that
    /// cannot be substituted; `Ok(None)` for an unknown name).
    pub fn get(&self, name: &str) -> Result<Option<&Atom>, String> {
        if let Some(reason) = self.refused.get(name) {
            return Err(reason.clone());
        }
        Ok(self.map.get(name))
    }
}

/// `complexconjugate(name)` written as `CC__name` (the only argument a coupling
/// of the written files conjugates is one parameter name).
pub(crate) fn conjugates(text: &str) -> Result<String, KeyError> {
    let key = "complexconjugate(";
    let mut out = String::new();
    let mut rest = text;
    while let Some(i) = rest.find(key) {
        out.push_str(&rest[..i]);
        let after = &rest[i + key.len()..];
        let end = after.find(')').ok_or_else(|| {
            KeyError::Record(format!("coupling {text}: unbalanced complexconjugate"))
        })?;
        let name = after[..end].trim();
        if name.is_empty() || !name.chars().all(|c| c.is_alphanumeric() || c == '_') {
            return Err(KeyError::Record(format!(
                "coupling {text}: complexconjugate of {name:?}"
            )));
        }
        out.push_str("CC__");
        out.push_str(name);
        rest = &after[end + 1..];
    }
    out.push_str(rest);
    Ok(out)
}

fn parse_ratio(text: &str) -> Result<Atom, KeyError> {
    Atom::parse(text, "feynkit_renorm_forest", Default::default())
        .map(|a| a.expand())
        .map_err(|e| KeyError::Record(format!("loop ratio {text:.80}: {e}")))
}

/// The package's `c[r, k]` (`k >= 1`) of a record's keys:
/// `-keys / c^L` with `c = (i/(16 pi^2)) / loop_ratio` (module documentation),
/// in GammaLoop's vocabulary.
///
/// # Errors
///
/// A key or value that does not parse; `pi` left after the division.
pub fn package_keys(
    keys: &BTreeMap<String, String>,
    loops: u32,
    loop_ratio: &str,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    package_keys_of(keys, loops, loop_ratio, false)
}

/// [`package_keys`] of a record whose `key_form` says whether its keys are
/// written in the canonical form of summed labels
/// ([`crate::summed_labels::KEY_FORM`], `written_canonical`). Every key is
/// read in that form ([`crate::summed_labels::canonical`]): keys of older
/// records (`canonical`, `raw`) are canonicalised here; a key of a record
/// that says it is written canonical and is not is refused by name.
///
/// # Errors
///
/// As [`package_keys`]; a refusal of the canonical form; a key that is not a
/// fixed point of the form in a record that says it is.
pub fn package_keys_of(
    keys: &BTreeMap<String, String>,
    loops: u32,
    loop_ratio: &str,
    written_canonical: bool,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    package_keys_at(keys, loops, loops, loop_ratio, written_canonical)
}

/// [`package_keys_of`] of a graph of `loops` loops whose inserted vertices
/// have the total loop order `order - loops` (every inserted coupling of loop
/// order `l` carries `i (16 pi^2)^-l`, the writer's form): the package's
/// `c[r, k]` in the units `(i/(16 pi^2))^order` of the order are
/// `-keys / c^loops * (16 pi^2)^(order - loops) * (-i)^(order - loops)` (the
/// graph's data in the units of its own loop count, then taken to the order
/// as [`crate::readout::Laurent::in_order`] does; the oracle's
/// `inserted_order_factor` and `Laurent.in_order`). This function applies
/// `-1/c^loops * (-i)^(order - loops)` to the keys (still in GammaLoop's
/// vocabulary: the inserted couplings are symbols, so no `pi` may be left);
/// [`inserted_loop_factor`] applies `(16 pi^2)^(order - loops)` after the
/// translation has substituted the couplings: a coupling without its loop
/// factor (or a factor without its coupling) leaves `pi` there and is refused.
///
/// # Errors
///
/// As [`package_keys_of`]; `order < loops`.
pub fn package_keys_at(
    keys: &BTreeMap<String, String>,
    loops: u32,
    order: u32,
    loop_ratio: &str,
    written_canonical: bool,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    package_keys_inner(keys, loops, order, loop_ratio, written_canonical, false, DataForm::Tagged, None)
}

/// [`package_keys_at`] (`blocks` false) or [`package_keys_blocks`] (`blocks` true) on keys of data of form `form`
/// ([`crate::direct`]): on tagged data exactly those functions (a key with `k <= 0` is not read); on direct data the
/// keys `(0, k >= 1)` and, under the certificate `complete` only, the constant `(0, 0)` are read, every other key and a
/// value holding the tag are refused by name ([`crate::direct::admit_key`], [`crate::direct::refuse_tag_symbol`]).
///
/// # Errors
///
/// As [`package_keys_at`]; the refusals of the direct form.
#[allow(clippy::too_many_arguments)]
pub fn package_keys_in(
    keys: &BTreeMap<String, String>,
    loops: u32,
    order: u32,
    loop_ratio: &str,
    written_canonical: bool,
    blocks: bool,
    form: DataForm,
    tag: Option<&str>,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    package_keys_inner(keys, loops, order, loop_ratio, written_canonical, blocks, form, tag)
}

/// The package's `c[r, k]` (`k >= 1`) of the keys of a record of the key form
/// [`BLOCKS_KEY_FORM`] (the new engine's building blocks): its couplings are
/// written in the input parameters, so the loop factors `i (16 pi^2)^-l` of
/// its inserted vertices stand in the key as numbers and `pi`. The whole factor
/// of [`package_keys_at`] and [`inserted_loop_factor`] is applied here, before
/// the translation: `-keys / c^loops * (-i)^(order - loops) * (16 pi^2)^(order -
/// loops)`; a `pi` left afterwards is refused. Nothing is applied after the
/// translation ([`order_units_after_translation`]).
///
/// # Errors
///
/// As [`package_keys_at`].
pub fn package_keys_blocks(
    keys: &BTreeMap<String, String>,
    loops: u32,
    order: u32,
    loop_ratio: &str,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    package_keys_inner(keys, loops, order, loop_ratio, false, true, DataForm::Tagged, None)
}

#[allow(clippy::too_many_arguments)]
fn package_keys_inner(
    keys: &BTreeMap<String, String>,
    loops: u32,
    order: u32,
    loop_ratio: &str,
    written_canonical: bool,
    blocks: bool,
    form: DataForm,
    tag: Option<&str>,
) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
    use crate::summed_labels::{SummedLabelError, Vocabulary, canonical};
    if order < loops {
        return Err(KeyError::Record(format!(
            "a graph of {loops} loops has no data at order {order}"
        )));
    }
    let parse = |t: &str| {
        Atom::parse(t, "feynkit_renorm_forest", Default::default())
            .map_err(|e| KeyError::Record(format!("{t:.80}: {e}")))
    };
    let ratio = parse(loop_ratio)?;
    let pi = Atom::var(Symbol::PI);
    let c = Atom::i() / (Atom::num(16) * pi.pow(Atom::num(2))) / ratio;
    let phase = Atom::num(-1) * Atom::i();
    let inserted = if blocks {
        (Atom::num(16) * pi.pow(Atom::num(2))).pow(Atom::num(i64::from(order - loops)))
    } else {
        Atom::num(1)
    };
    let factor = (Atom::num(-1) / c.pow(Atom::num(i64::from(loops)))
        * phase.pow(Atom::num(i64::from(order - loops)))
        * inserted)
        .expand();
    let mut out = BTreeMap::new();
    for (key, text) in keys {
        let (r, k) = key
            .split_once(',')
            .and_then(|(a, b)| Some((a.trim().parse::<i32>().ok()?, b.trim().parse::<i32>().ok()?)))
            .ok_or_else(|| KeyError::Record(format!("key {key}")))?;
        // tagged data: k <= 0 not read (the old rule); direct data: (0, k >= 1), and (0, 0) only under the
        // certificate `complete`, everything else refused (crate::direct)
        if !crate::direct::admit_key(form, r, k, loops).map_err(|e| KeyError::Record(e.to_string()))? {
            continue;
        }
        let raw = parse(text)?;
        if form.is_direct() {
            crate::direct::refuse_tag_symbol(raw.as_view(), &format!("key ({r}, {k})"), tag)
                .map_err(|e| KeyError::Record(e.to_string()))?;
        }
        let value = if crate::summed_labels::form_disabled() {
            raw.clone()
        } else {
            canonical(&raw, Vocabulary::Forest)
                .map_err(|e| tr(format!("key ({r}, {k}): summed labels: {e}")))?
        };
        if written_canonical && value != raw {
            return Err(KeyError::Record(
                SummedLabelError::NotCanonical {
                    key: format!("{r}, {k}"),
                }
                .to_string(),
            ));
        }
        let value = (value * &factor).expand();
        if value.is_zero() {
            continue;
        }
        if value.contains_symbol(Symbol::PI) {
            return Err(tr(format!(
                "key ({r}, {k}): pi left after the loop factor ({loops} loops)"
            )));
        }
        out.insert((r, k), value);
    }
    Ok(out)
}

/// The labels of the class legs by kind, and fresh dummies per term.
struct Labels<'a> {
    legs: &'a [Leg],
    native: Space,
    native_fund: Space,
    dummies: HashMap<(String, String), Atom>,
}

impl Labels<'_> {
    /// The label of `kind` of class leg `leg`. A group slot (`adjoint`, `fund`) of a value is a slot of the
    /// NATIVE factor and binds only to that factor's label of the leg (a leg may carry labels of several
    /// factors, e.g. `Q` an SU(2) and a colour fundamental). Exactly one label must match.
    fn leg(&self, leg: usize, kind: &str) -> Result<Atom, KeyError> {
        let l = self
            .legs
            .get(leg - 1)
            .ok_or_else(|| tr(format!("leg {leg} of {} legs", self.legs.len())))?;
        let native = match &self.native {
            Space::Adjoint { factor, .. } => factor.as_str(),
            _ => "",
        };
        let of_native = |lab: &Atom| crate::functional::label_factor(lab.as_view()).as_deref() == Some(native);
        let found: Vec<&Atom> = l
            .labels
            .iter()
            .filter(|lab| {
                let k = label_kind(lab.as_view());
                match kind {
                    "lorentz" => k == Some(LabelKind::Lorentz),
                    "spinor" => k == Some(LabelKind::Spinor),
                    "adjoint" => k == Some(LabelKind::Adjoint) && of_native(lab),
                    "fund" => k == Some(LabelKind::Fundamental) && of_native(lab),
                    _ => false,
                }
            })
            .collect();
        match found.as_slice() {
            [lab] => Ok((*lab).clone()),
            [] => Err(tr(format!(
                "leg {leg} ({}) has no {kind} label{}",
                l.field,
                if matches!(kind, "adjoint" | "fund") { format!(" of the native factor {native}") } else { String::new() }
            ))),
            many => Err(tr(format!(
                "leg {leg} ({}) has {} {kind} labels: ambiguous (refused)",
                l.field,
                many.len()
            ))),
        }
    }

    fn dummy(&mut self, kind: &str, text: String) -> Atom {
        let space = match kind {
            "lorentz" => Space::Lorentz,
            "spinor" => Space::Spinor,
            "adjoint" => self.native.clone(),
            _ => self.native_fund.clone(),
        };
        self.dummies
            .entry((kind.to_owned(), text))
            .or_insert_with(|| fresh(&space))
            .clone()
    }
}

fn group_invariant(name: &str, view: AtomView) -> Result<Atom, KeyError> {
    let a = args(view);
    if a.len() != 2 || a[0].to_canonical_string() != "2" {
        return Err(tr(format!("group invariant {view}")));
    }
    let rep = fun_name(a[1]).ok_or_else(|| tr(format!("group invariant {view}")))?;
    let inner = args(a[1]);
    let n: i64 = inner
        .first()
        .and_then(|d| d.to_canonical_string().parse().ok())
        .ok_or_else(|| {
            tr(format!(
                "group invariant of a symbolic representation: {view}"
            ))
        })?;
    match (name, rep.as_str()) {
        (_, "coad") => {
            let root = ((n + 1) as f64).sqrt().round() as i64;
            if root * root != n + 1 {
                return Err(tr(format!("adjoint dimension {n}: {view}")));
            }
            Ok(Atom::num(root))
        }
        ("cas", "cof") => Ok(Atom::num((n * n - 1, 2 * n))),
        ("idx", "cof") => Ok(Atom::num((1, 2))),
        _ => Err(tr(format!("group invariant {view}"))),
    }
}

/// A coefficient of a generated diagram (GammaLoop's vocabulary) as an
/// expression of the port's vocabulary on the legs `legs` (labels of the
/// class legs as the samples carry them; momenta numbered by the legs'
/// momentum numbers). `native` is the gauge factor whose indices are explicit
/// (colour).
///
/// # Errors
///
/// [`KeyError::Translation`] for anything the module documentation does not
/// list.
pub fn to_package(
    expr: &Atom,
    legs: &[Leg],
    forest_legs: &ForestLegs,
    couplings: &ForestCouplings,
    native: (&str, usize),
) -> Result<Atom, KeyError> {
    let h = heads();
    let full = ["dim", "d"];
    let hat = ["dh"];
    let expr = linear_arguments(expr);
    let expr = relabel_dummies(&expr);
    let expr = undo_shorthands(&expr)?;
    let expr = explicit_indices(&expr)?;
    let mut labels = Labels {
        legs,
        native: Space::Adjoint {
            factor: native.0.to_owned(),
            dim: native.1 * native.1 - 1,
        },
        native_fund: Space::Fundamental {
            factor: native.0.to_owned(),
            dim: native.1,
        },
        dummies: HashMap::new(),
    };
    let mut out = Atom::Zero;
    for term in terms(&expr) {
        labels.dummies.clear();
        let mut projectors: Vec<Atom> = Vec::new();
        let mut value = Atom::num(1);
        for fa in factors(term.as_view()) {
            let v = fa.as_view();
            match v {
                AtomView::Num(_) => {
                    let t = fa.to_canonical_string();
                    if t.contains('.') || t.contains('e') {
                        return Err(tr(format!("a floating-point number {t}")));
                    }
                    value *= fa;
                    continue;
                }
                AtomView::Var(s) => {
                    value *= scalar(s.get_symbol(), couplings)?;
                    continue;
                }
                AtomView::Pow(p) => {
                    let (b, e) = p.get_base_exp();
                    if let (AtomView::Var(s), Some(n)) = (b, positive_integer(e)) {
                        value *= scalar(s.get_symbol(), couplings)?.pow(Atom::num(n as i64));
                        continue;
                    }
                    return Err(tr(format!(
                        "power {fa}: only a positive integer power of a coupling or of a tensor is local"
                    )));
                }
                AtomView::Fun(_) => {}
                _ => return Err(tr(format!("factor {fa}"))),
            }
            let name_owned = fun_name(v).unwrap();
            let name = name_owned.as_str();
            let a = args(v);
            if PLACEHOLDERS.contains(&name) {
                return Err(tr(format!("generator placeholder {name} in a coefficient")));
            }
            // A declared constant (`symbolica::zeta(3)`) becomes its store symbol (its channel); an undeclared
            // zeta value is refused by name. Its admission at the key is the caller's per-key check after the
            // translation
            match crate::constants::of_key_function(v) {
                Ok(Some(d)) => {
                    value *= Atom::var(d.store_symbol());
                    continue;
                }
                Ok(None) => {}
                Err(e) => return Err(tr(format!("{fa}: {e}"))),
            }
            if name == "log" {
                return Err(tr(format!("a logarithm in a coefficient: {fa}")));
            }
            if name == "K" {
                return Err(tr(format!("a loop momentum in a coefficient: {fa}")));
            }
            if matches!(name, "cas" | "idx") {
                value *= group_invariant(name, v)?;
                continue;
            }
            let mut resolved: Vec<(&str, Atom)> = Vec::new();
            for x in &a {
                let Some(slot) = fun_name(*x) else { continue };
                if !SLOTS.contains(&slot.as_str()) {
                    continue;
                }
                let rep = if slot == "dind" { args(*x)[0] } else { *x };
                let rname = fun_name(rep).unwrap_or_default();
                let kind = match rname.as_str() {
                    "mink" => "lorentz",
                    "bis" => "spinor",
                    "coad" => "adjoint",
                    "cof" => "fund",
                    _ => return Err(tr(format!("slot {x}"))),
                };
                let ra = args(rep);
                if ra.len() != 2 {
                    return Err(tr(format!("slot {x}")));
                }
                let ix = ra[1];
                let hedge = if fun_name(ix).as_deref() == Some("hedge") {
                    args(ix)
                        .first()
                        .and_then(|n| n.to_canonical_string().parse::<i64>().ok())
                } else {
                    None
                };
                let mut lab = match hedge {
                    Some(hg) => {
                        let leg = forest_legs.hedge_leg.get(&hg).ok_or_else(|| {
                            tr(format!("half-edge {hg} is not an external leg: {fa}"))
                        })?;
                        labels.leg(*leg, kind)?
                    }
                    None => labels.dummy(kind, ix.to_canonical_string()),
                };
                if kind == "lorentz" {
                    let dim = ra[0];
                    let space = match dim {
                        AtomView::Num(_) if dim.to_canonical_string() == "4" => "bar",
                        AtomView::Var(s) if full.contains(&s.get_symbol().get_stripped_name()) => {
                            "full"
                        }
                        AtomView::Var(s) if hat.contains(&s.get_symbol().get_stripped_name()) => {
                            "hat"
                        }
                        _ => return Err(tr(format!("Lorentz dimension {dim}"))),
                    };
                    if space != "full" {
                        let z = fresh(&Space::Lorentz);
                        projectors.push(if space == "bar" {
                            h.gbar.call((&lab, &z))
                        } else {
                            h.ghat.call((&lab, &z))
                        });
                        lab = z;
                    }
                }
                resolved.push((kind, lab));
            }
            let labs: Vec<&Atom> = resolved.iter().map(|(_, l)| l).collect();
            let momentum_head = matches!(name, "Q" | "P" | "pbar" | "phat" | "qbar" | "qhat");
            if labs.len() + usize::from(momentum_head) != a.len() {
                return Err(tr(format!("arguments of {fa} that are not slots")));
            }
            let first_int = || -> Result<i64, KeyError> {
                a[0].to_canonical_string()
                    .parse()
                    .map_err(|_| tr(format!("{fa}: first argument")))
            };
            let need = |n: usize| -> Result<(), KeyError> {
                if labs.len() == n {
                    Ok(())
                } else {
                    Err(tr(format!("{fa}: {} slots, {n} expected", labs.len())))
                }
            };
            let factor = match name {
                "Q" => {
                    need(1)?;
                    let e = first_int()?;
                    let (leg, sign) = forest_legs
                        .edge
                        .get(&e)
                        .ok_or_else(|| tr(format!("the momentum of an internal edge: {fa}")))?;
                    Atom::num(*sign) * h.p.call((legs[*leg - 1].momentum as i64, labs[0]))
                }
                "P" => {
                    need(1)?;
                    let n = first_int()?;
                    let (leg, sign) = forest_legs
                        .momentum
                        .get(&n)
                        .ok_or_else(|| tr(format!("external momentum {fa} outside the basis")))?;
                    Atom::num(*sign) * h.p.call((legs[*leg - 1].momentum as i64, labs[0]))
                }
                // the building blocks of BLOCKS_KEY_FORM: the barred / hatted part of an external
                // momentum, the barred / hatted metric, the Levi-Civita tensor with +1
                "pbar" | "phat" => {
                    need(1)?;
                    let n = first_int()?;
                    let (leg, sign) = forest_legs
                        .momentum
                        .get(&n)
                        .ok_or_else(|| tr(format!("external momentum {fa} outside the basis")))?;
                    let z = fresh(&Space::Lorentz);
                    let projector = if name == "pbar" {
                        h.gbar.call((labs[0], &z))
                    } else {
                        h.ghat.call((labs[0], &z))
                    };
                    Atom::num(*sign) * h.p.call((legs[*leg - 1].momentum as i64, &z)) * projector
                }
                // bmhv_blocks/2: the barred / hatted part of an edge momentum (element values), read as
                // `Q` is: an external edge's momentum by its leg; an internal edge is refused by name
                "qbar" | "qhat" => {
                    need(1)?;
                    let e = first_int()?;
                    let (leg, sign) = forest_legs
                        .edge
                        .get(&e)
                        .ok_or_else(|| tr(format!("the momentum of an internal edge: {fa}")))?;
                    let z = fresh(&Space::Lorentz);
                    let projector = if name == "qbar" {
                        h.gbar.call((labs[0], &z))
                    } else {
                        h.ghat.call((labs[0], &z))
                    };
                    Atom::num(*sign) * h.p.call((legs[*leg - 1].momentum as i64, &z)) * projector
                }
                "gbar" | "ghat" => {
                    need(2)?;
                    if resolved.iter().any(|(k, _)| *k != "lorentz") {
                        return Err(tr(format!(
                            "{fa}: a metric with a slot that is not Lorentz"
                        )));
                    }
                    if name == "gbar" {
                        h.gbar.call((labs[0], labs[1]))
                    } else {
                        h.ghat.call((labs[0], labs[1]))
                    }
                }
                "levi_civita" => {
                    need(4)?;
                    h.eps.call((labs[0], labs[1], labs[2], labs[3]))
                }
                "gamma" => {
                    need(3)?;
                    h.gamma.call((labs[2], labs[0], labs[1]))
                }
                "gamma5" => {
                    need(2)?;
                    h.gamma5.call((labs[0], labs[1]))
                }
                "projm" => {
                    need(2)?;
                    h.pl.call((labs[0], labs[1]))
                }
                "projp" => {
                    need(2)?;
                    h.pr.call((labs[0], labs[1]))
                }
                "g" => {
                    need(2)?;
                    if resolved[0].0 == "lorentz" {
                        h.g.call((labs[0], labs[1]))
                    } else {
                        h.delta.call((labs[0], labs[1]))
                    }
                }
                "t" => {
                    need(3)?;
                    h.t.call((labs[0], labs[2], labs[1]))
                }
                "f" => {
                    need(3)?;
                    h.f.call((labs[0], labs[2], labs[1]))
                }
                "epsilon" => {
                    // the algebra library's own tensor: no current writer emits it (the engine writes
                    // `levi_civita`, converted once by `feynkit_model::levi_civita::idenso_factor`), so
                    // a record that holds it is refused (no legacy support)
                    return Err(tr(format!(
                        "{IDENSO_LEVI_CIVITA}: {fa}: the algebra library's Levi-Civita tensor in a record; \
                         the engine writes levi_civita (key form {BLOCKS_KEY_FORM}), the older form is not read"
                    )));
                }
                "PiBar" => {
                    need(2)?;
                    h.gbar.call((labs[0], labs[1]))
                }
                "PiHat" => {
                    need(2)?;
                    h.ghat.call((labs[0], labs[1]))
                }
                other => return Err(tr(format!("head {other} ({fa})"))),
            };
            value *= factor;
        }
        for p in projectors {
            value *= p;
        }
        out += value;
    }
    Ok(out)
}

fn scalar(s: Symbol, couplings: &ForestCouplings) -> Result<Atom, KeyError> {
    if s == Symbol::PI {
        return Err(tr(
            "pi in a coefficient (the loop factor is not the package's)",
        ));
    }
    let name = s.get_stripped_name();
    if AUXILIARY_MASSES.contains(&name) {
        return Err(tr(format!("auxiliary mass {name} in a coefficient")));
    }
    couplings
        .get(name)
        .map_err(tr)?
        .cloned()
        .ok_or_else(|| tr(format!("unknown symbol {} in a coefficient", s.get_name())))
}

/// A translated coefficient of data of order `order` split by channel (the part
/// without a declared constant and one channel per constant, each admitted at
/// `order`: [`crate::constants::channels_at`]) and by monomials of the free
/// parameters `names` (exponents in that order) with coefficients free of them.
/// The admission of a constant at its KEY is checked before
/// ([`translated_key_check`]).
fn by_monomials(
    atom: &Atom,
    model: &Model,
    names: &[String],
    order: u32,
) -> Result<BTreeMap<ChannelMono, Atom>, KeyError> {
    let mut out = BTreeMap::new();
    for (channel, part) in crate::constants::channels_at(atom, order).map_err(|e| tr(e.to_string()))? {
        for (mono, a) in by_parameter_monomials(&part, model, names)? {
            out.insert((channel.clone(), mono), a);
        }
    }
    Ok(out)
}

/// A coefficient without a constant split by monomials of the free parameters
/// `names` (exponents in that order) with coefficients free of them.
fn by_parameter_monomials(
    atom: &Atom,
    model: &Model,
    names: &[String],
) -> Result<BTreeMap<MonoKey, Atom>, KeyError> {
    let symbols: Vec<Symbol> = names
        .iter()
        .map(|n| {
            parameter(model, n)
                .or_else(|_| {
                    model
                        .group()
                        .factors()
                        .iter()
                        .find(|f| f.coupling() == n)
                        .ok_or_else(|| tr(format!("free parameter {n}")))
                        .and_then(|f| coupling(model, f.name()).map_err(|e| tr(e.to_string())))
                })
                .map_err(|e| tr(format!("free parameter {n}: {e}")))
        })
        .collect::<Result<_, _>>()?;
    let fe = symbol!("feynkit_renorm_forest::flavour_entry");
    let fec = symbol!("feynkit_renorm_forest::flavour_entry_conj");
    let mut out: BTreeMap<MonoKey, Atom> = BTreeMap::new();
    for term in terms(atom) {
        let mut exps = vec![0i64; symbols.len()];
        let mut entries: Vec<FlavourEntry> = Vec::new();
        let mut rest = Atom::num(1);
        let list: Vec<AtomView> = match term.as_view() {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        for f in list {
            let (base, n) = match f {
                AtomView::Pow(p) => {
                    let (b, e) = p.get_base_exp();
                    (b, positive_integer(e).map(|x| x as i64))
                }
                other => (other, Some(1)),
            };
            if let AtomView::Var(s) = base
                && let Some(k) = symbols.iter().position(|x| *x == s.get_symbol())
            {
                let n = n.ok_or_else(|| tr(format!("power {f} of a parameter")))?;
                exps[k] += n;
                continue;
            }
            if let AtomView::Fun(g) = base
                && (g.get_symbol() == fe || g.get_symbol() == fec)
            {
                let n = n.ok_or_else(|| tr(format!("power {f} of a flavour entry")))?;
                let a: Vec<AtomView> = g.iter().collect();
                let name = match a.first() {
                    Some(AtomView::Var(v)) => v.get_symbol().get_stripped_name().to_owned(),
                    _ => return Err(tr(format!("flavour entry {f}"))),
                };
                let idx = |x: Option<&AtomView>| -> Result<usize, KeyError> {
                    x.and_then(|v| v.to_canonical_string().parse::<usize>().ok())
                        .filter(|i| *i >= 1)
                        .ok_or_else(|| tr(format!("flavour entry {f}")))
                };
                let (i, j) = (idx(a.get(1))?, idx(a.get(2))?);
                for _ in 0..n {
                    entries.push((name.clone(), g.get_symbol() == fec, i - 1, j - 1));
                }
                continue;
            }
            rest *= f.to_owned();
        }
        entries.sort();
        *out.entry((exps, entries)).or_insert(Atom::Zero) += rest;
    }
    Ok(out
        .into_iter()
        .map(|(e, a)| (e, a.expand()))
        .filter(|(_, a)| !a.is_zero())
        .collect())
}

/// One component tuple of a class with its summed, translated keys: `(r, k)`
/// -> monomial -> coefficient (port vocabulary, labels of the standard legs).
type TupleKeys = BTreeMap<(i32, i32), BTreeMap<ChannelMono, Atom>>;

/// A channel ([`crate::constants::RATIONAL`] or a declared constant's name) and a monomial of the free parameters
/// ([`by_monomials`]).
type ChannelMono = (String, MonoKey);

/// An entry `(matrix, conjugate, row, column)` (0-based) of a flavour matrix,
/// evaluated on the samples' per-sample matrices.
type FlavourEntry = (String, bool, usize, usize);

/// A monomial of the free parameters (exponents) times flavour entries.
type MonoKey = (Vec<i64>, Vec<FlavourEntry>);

/// The component slots `(slot, component)` of each leg of a component tuple.
type TupleComponents = Vec<Vec<(usize, usize)>>;

/// The cache of prepared classes: (class, parameter names and leg labels).
type PreparedCache = Mutex<HashMap<(Vec<String>, Vec<String>), std::sync::Arc<Prepared>>>;

/// A class prepared from its records: per component tuple its component
/// slots per leg and its keys.
struct Prepared {
    tuples: Vec<(TupleComponents, TupleKeys)>,
    graphs: usize,
    /// The order of the class data (every record's, in the units of the order).
    order: u32,
    /// The form of the class data ([`crate::direct`]).
    form: DataForm,
}

/// Where the records are: a run directory, or a bundle in memory (class
/// directory name -> file name -> text).
enum Files {
    Dir(PathBuf),
    Bundle(BTreeMap<String, BTreeMap<String, String>>),
}

impl Files {
    fn class_dirs(&self) -> Vec<String> {
        match self {
            Files::Dir(d) => std::fs::read_dir(d)
                .map(|it| {
                    it.flatten()
                        .filter(|e| e.path().join("graphs.json").exists())
                        .map(|e| e.file_name().to_string_lossy().to_string())
                        .collect()
                })
                .unwrap_or_default(),
            Files::Bundle(b) => b.keys().cloned().collect(),
        }
    }

    fn read(&self, class_dir: &str, file: &str) -> Option<String> {
        match self {
            Files::Dir(d) => std::fs::read_to_string(d.join(class_dir).join(file)).ok(),
            Files::Bundle(b) => b.get(class_dir).and_then(|m| m.get(file)).cloned(),
        }
    }
}

/// The Grassmann sign of a leg permutation: record leg `k` is leg `map[k]`
/// of the model's order, `odd[k]` whether record leg `k` is Grassmann-odd;
/// `(-1)^(inversions of map among the odd legs)`. The arithmetic of
/// [`leg_order_sign`], which reads the parities from the model.
pub fn grassmann_sign(map: &[usize], odd: &[bool]) -> i64 {
    let o: Vec<usize> = map
        .iter()
        .zip(odd)
        .filter(|(_, x)| **x)
        .map(|(m, _)| *m)
        .collect();
    let mut inv = 0usize;
    for i in 0..o.len() {
        for j in i + 1..o.len() {
            if o[i] > o[j] {
                inv += 1;
            }
        }
    }
    if inv.is_multiple_of(2) { 1 } else { -1 }
}

/// THE sign of a class whose records state their legs in another order than the
/// model's class (the general rule): the signature of the leg permutation
/// RESTRICTED TO THE GRASSMANN-ODD LEGS ([`grassmann_sign`]). Record leg `k`
/// (field `record[k]`) is leg `map[k]` of the model's class (the completeness
/// leg map, [`crate::engine_sets::leg_map`]). Whether a leg is odd is read from
/// the model's statistics of the field ([`crate::fields::FieldInfo::odd`]),
/// never from its name: fermions and ghosts are odd, the BRST source of a
/// fermion is even (it does not count), the source of a boson is odd. The one
/// function used wherever the reader maps legs
/// ([`RecordSource::set_leg_order`], called by
/// [`crate::engine_sets::EngineSets::source`]).
///
/// # Errors
///
/// [`KeyError::Record`]: `map` not a permutation of `0..record.len()`, a
/// field the model does not know.
pub fn leg_order_sign(model: &Model, record: &[String], map: &[usize]) -> Result<i64, KeyError> {
    let mut seen = vec![false; record.len()];
    if map.len() != record.len()
        || map
            .iter()
            .any(|&j| j >= seen.len() || std::mem::replace(&mut seen[j], true))
    {
        return Err(KeyError::Record(format!(
            "class {}: the leg map {map:?} is not a permutation of its legs",
            record.join(" ")
        )));
    }
    let odd: Vec<bool> = record
        .iter()
        .map(|f| {
            model.fields().get(f).map(|x| x.odd).ok_or_else(|| {
                KeyError::Record(format!(
                    "class {}: the field {f} the model does not know",
                    record.join(" ")
                ))
            })
        })
        .collect::<Result<_, _>>()?;
    Ok(grassmann_sign(map, &odd))
}

// ------------------------------------------------------------------------------------------ C9: auxiliary masses

/// The engine's flag of a record whose raw pole keys contain an auxiliary mass
/// (`gammalooprs` `ForestChecks::flag`: a pole key with the symbol `mUV`
/// (vacuum mass) or `mUVexp` (expansion mass)). Such a record is read only
/// under the binding reading of C9: its keys are split exactly
/// ([`split_nonlocal`]) and every mass-dependent coefficient is decided zero by
/// the port's own decision of the interim rule
/// ([`crate::dirac_basis::decide_text_zero`]); a coefficient that survives
/// refuses the record's CLASS by name.
pub const C9_FLAG: &str = "auxiliary_mass";

/// The engine flag that may accompany [`C9_FLAG`] (the auxiliary mass sits
/// in a logarithm: `log(mUV^(-2))`, with `log(mu_r^2)`). Raised without
/// [`C9_FLAG`] the record stays refused.
pub const C9_WITH: &str = "logarithm";

/// The start of the refusal of a class whose flagged record keeps a
/// mass-dependent coefficient.
pub const C9_SURVIVES: &str = "C9: auxiliary-mass term survives";

/// The end of a [`C9_SURVIVES`] refusal: a surviving dependence on the
/// auxiliary mass (a logarithm or any power of `mUV`, polynomial ones included;
/// never the physical Higgs mass `m2`, a different symbol whose polynomial
/// terms are keys of the result) is a finding to be reported.
pub const C9_FINDING: &str =
    "a finding to be reported: the forest should have removed this auxiliary-mass dependence";

/// The start of the refusal of a term the split cannot classify (an
/// auxiliary mass or a logarithm elsewhere than as a factor of a term).
pub const C9_UNCLASSIFIED: &str = "C9: unclassified auxiliary-mass term";

/// The mass-dependent coefficient of one signature of a key
/// ([`split_nonlocal`]): the signature is the product of the term's
/// non-local factors (each logarithm and each power of an auxiliary mass,
/// with its power: every distinct product its own coefficient).
#[derive(Clone, Debug)]
pub struct NonLocalTerm {
    /// The signature (canonical text of the product of the factors).
    pub signature: String,
    /// What each factor of the signature is (one entry per factor).
    pub kinds: Vec<String>,
    /// The coefficient: the sum of the rest of every term of the signature.
    pub coefficient: Atom,
}

/// The decision on one mass-dependent coefficient of a flagged record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct C9Coefficient {
    /// The key window `(r, k)`.
    pub key: (i32, i32),
    /// The signature ([`NonLocalTerm::signature`]).
    pub signature: String,
    /// The kinds of its factors.
    pub kinds: Vec<String>,
    /// The rule that decided it zero: `canonical form` (the signature's terms
    /// cancel in the canonical form of summed labels: present in the raw key,
    /// absent after the form), or the zero decision's rule per monomial of the
    /// parameters (`dimensions; exact cross-check agreed (D = ...)`: the
    /// dimension rule decided, the exact reduction agreed).
    pub rule: String,
    /// The monomials of the parameters and flavour entries decided.
    pub monomials: usize,
}

/// The admission of one record flagged [`C9_FLAG`] (condition (4) of
/// the reading of C9): its flags and every mass-dependent coefficient
/// with the rule that decided it zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct C9Admission {
    /// The record (file and id).
    pub record: String,
    /// The class (fields in the run's leg order).
    pub class: Vec<String>,
    /// The raised engine flags.
    pub flags: Vec<String>,
    /// The signatures of the raw pole keys (before the canonical form).
    pub raw_signatures: usize,
    /// Every mass-dependent coefficient, decided zero.
    pub coefficients: Vec<C9Coefficient>,
}

impl C9Admission {
    /// The record as JSON (for a run's evidence).
    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({
            "record": self.record,
            "class": self.class,
            "flags": self.flags,
            "raw_signatures": self.raw_signatures,
            "mass_dependent_coefficients": self.coefficients.len(),
            "coefficients": self.coefficients.iter().map(|c| serde_json::json!({
                "key": [c.key.0, c.key.1],
                "signature": c.signature,
                "kinds": c.kinds,
                "rule": c.rule,
                "monomials": c.monomials,
            })).collect::<Vec<_>>(),
        })
    }
}

fn is_auxiliary(s: Symbol) -> bool {
    AUXILIARY_MASSES.contains(&s.get_stripped_name())
}

/// Whether `view` contains an auxiliary mass (`mass`) or a logarithm (`log`) anywhere.
fn contains_nonlocal(view: AtomView, mass: bool, log: bool) -> bool {
    match view {
        AtomView::Var(s) => mass && is_auxiliary(s.get_symbol()),
        AtomView::Fun(f) => {
            (log && f.get_symbol().get_stripped_name() == "log")
                || f.iter().any(|a| contains_nonlocal(a, mass, log))
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            contains_nonlocal(b, mass, log) || contains_nonlocal(e, mass, log)
        }
        AtomView::Mul(m) => m.iter().any(|a| contains_nonlocal(a, mass, log)),
        AtomView::Add(a) => a.iter().any(|x| contains_nonlocal(x, mass, log)),
        _ => false,
    }
}

/// What a factor of a term is for the split: `None` (local), the kind of a
/// non-local factor, or a refusal ([`C9_UNCLASSIFIED`]).
fn nonlocal_kind(fa: AtomView) -> Result<Option<String>, KeyError> {
    let log_kind = |f: AtomView| {
        if contains_nonlocal(f, true, false) {
            "logarithm of an auxiliary mass".to_owned()
        } else {
            "logarithm".to_owned()
        }
    };
    let unclassified = || {
        tr(format!(
            "{C9_UNCLASSIFIED}: {fa} (refused: not classified by the engine's flag nor the oracle's split)"
        ))
    };
    match fa {
        AtomView::Fun(f) if f.get_symbol().get_stripped_name() == "log" => Ok(Some(log_kind(fa))),
        AtomView::Var(s) if is_auxiliary(s.get_symbol()) => {
            Ok(Some("polynomial power 1 of an auxiliary mass".into()))
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            if !contains_nonlocal(fa, true, true) {
                return Ok(None);
            }
            if contains_nonlocal(e, true, true) {
                return Err(unclassified());
            }
            match b {
                AtomView::Fun(f) if f.get_symbol().get_stripped_name() == "log" => {
                    match positive_integer(e) {
                        Some(n) => Ok(Some(format!("power {n} of a {}", log_kind(b)))),
                        None => Err(unclassified()),
                    }
                }
                AtomView::Var(s) if is_auxiliary(s.get_symbol()) => {
                    match (positive_integer(e), e) {
                        (Some(n), _) => {
                            Ok(Some(format!("polynomial power {n} of an auxiliary mass")))
                        }
                        (None, AtomView::Num(_)) => Ok(Some(format!(
                            "non-polynomial power {e} of an auxiliary mass"
                        ))),
                        _ => Err(unclassified()),
                    }
                }
                _ => Err(unclassified()),
            }
        }
        _ if contains_nonlocal(fa, true, true) => Err(unclassified()),
        _ => Ok(None),
    }
}

/// The exact split of a key (expanded) into its part free of the auxiliary
/// masses and of logarithms and the coefficient of every signature (the product
/// of a term's logarithms and powers of auxiliary masses; each power and each
/// logarithm its own coefficient), as the oracle's `extraction.split_nonlocal`.
/// Every coefficient must vanish (a pole key is local and free of the masses;
/// the oracle requires each signature's coefficient to be zero as a value): a
/// logarithm (of the mass or not), a polynomial power of an auxiliary mass (the
/// auxiliary masses never enter a structure of the result: the result's `m2`
/// keys carry the model's parameter `m2`, a local factor read as a key) and a
/// non-polynomial power.
///
/// # Errors
///
/// [`C9_UNCLASSIFIED`]: an auxiliary mass or a logarithm inside another
/// object (an argument of another function, an exponent, a power of a
/// logarithm that is not a positive integer).
pub fn split_nonlocal(value: &Atom) -> Result<(Atom, Vec<NonLocalTerm>), KeyError> {
    let mut local = Vec::new();
    let mut groups: BTreeMap<String, (Vec<String>, Vec<Atom>)> = BTreeMap::new();
    for term in terms(value) {
        let mut sig = Atom::num(1);
        let mut kinds = Vec::new();
        let mut rest = Atom::num(1);
        for fa in factors(term.as_view()) {
            match nonlocal_kind(fa.as_view())? {
                Some(k) => {
                    sig *= &fa;
                    kinds.push(k);
                }
                None => rest *= &fa,
            }
        }
        if kinds.is_empty() {
            local.push(term);
            continue;
        }
        kinds.sort();
        let g = groups
            .entry(sig.to_canonical_string())
            .or_insert_with(|| (kinds, Vec::new()));
        g.1.push(rest);
    }
    let out = groups
        .into_iter()
        .map(|(signature, (kinds, rests))| NonLocalTerm {
            signature,
            kinds,
            coefficient: Atom::add_many(rests.iter()).expand(),
        })
        .filter(|t| !t.coefficient.is_zero())
        .collect();
    Ok((Atom::add_many(local.iter()), out))
}

/// The ghost number of a class as THE raw rule reads it ([`crate::constants::Ghost`]): 0 or 1, else refused by name.
fn ghost_of_number(n: i64, what: &str) -> Result<crate::constants::Ghost, String> {
    u64::try_from(n)
        .ok()
        .and_then(crate::constants::Ghost::of_number)
        .ok_or_else(|| format!("{what}: ghost number {n}, outside THE raw rule (refused)"))
}

/// The refusal of a declared constant `name` at the key `(r, k)` of a tagged record (THE raw rule,
/// [`crate::constants::ConstantError::NotAdmittedAtKey`]); a negative coordinate admits nothing.
fn not_admitted_at_key(name: &str, ghost: crate::constants::Ghost, loops: u32, (r, k): (i32, i32)) -> String {
    match (u32::try_from(r), u32::try_from(k)) {
        (Ok(r), Ok(k)) => crate::constants::ConstantError::NotAdmittedAtKey {
            name: name.to_owned(),
            scheme: crate::constants::Scheme::Tagged,
            ghost,
            loops,
            r,
            k,
        }
        .to_string(),
        _ => format!(
            "the constant {name} at the engine key (r, k) = ({r}, {k}) of a tagged record, ghost number {ghost}, L = {loops}: a negative coordinate admits nothing (feynkit_renorm::constants::KEY_ADMISSIONS; refused)"
        ),
    }
}

/// THE raw per-key check of the keys of ONE record of the component route (`"r,k"` -> text in the key spelling;
/// always tagged: the direct form is refused on this route), BEFORE anything is summed and whatever its flags or
/// `clean` say. Every declared constant of every key must be admitted at the key by THE raw rule
/// ([`crate::constants::check_key`]) under the class's ghost number (`ghost`, asked only when a key carries a
/// constant) and the GRAPH's loops `loops` (`rec["loops"]`, never the record's order). A key whose text does not
/// contain the name `zeta` holds no zeta head and is not parsed.
///
/// # Errors
///
/// A key that does not parse; an undeclared zeta value; [`crate::constants::ConstantError::NotAdmittedAtKey`].
pub(crate) fn raw_key_check<'a>(
    keys: impl IntoIterator<Item = (&'a str, &'a str)>,
    ghost: impl Fn() -> Result<i64, String>,
    loops: u32,
) -> Result<(), String> {
    for (key, text) in keys {
        if !text.contains("zeta") {
            continue;
        }
        let atom = Atom::parse(text, "feynkit_renorm_forest", Default::default())
            .map_err(|e| format!("key ({key}): {e}"))?;
        let found = crate::constants::in_key(&atom).map_err(|e| format!("key ({key}): {e}"))?;
        let Some(d) = found.iter().next() else {
            continue;
        };
        let g = ghost_of_number(ghost()?, &format!("key ({key})"))?;
        let (r, k) = key
            .split_once(',')
            .and_then(|(a, b)| Some((a.trim().parse::<i32>().ok()?, b.trim().parse::<i32>().ok()?)))
            .ok_or_else(|| format!("key {key}"))?;
        let (Ok(ru), Ok(ku)) = (u32::try_from(r), u32::try_from(k)) else {
            return Err(not_admitted_at_key(d.name, g, loops, (r, k)));
        };
        crate::constants::check_key(&atom, crate::constants::Scheme::Tagged, g, loops, (ru, ku))
            .map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// The same rule on a TRANSLATED key (store spelling), after [`to_package`] and again after
/// [`order_units_after_translation`]: the native check ([`crate::constants::check_native`]), then every declared
/// constant admitted at the key by THE raw rule, linear ([`crate::constants::split_linear`]). A constant that
/// appears only after the substitution (a coupling bound to a store symbol) is refused at its key.
///
/// # Errors
///
/// The native check's refusal; the refusal of a constant not admitted at the key; a non-linear one.
pub(crate) fn translated_key_check(
    value: &Atom,
    ghost: impl Fn() -> Result<i64, String>,
    loops: u32,
    key: (i32, i32),
) -> Result<(), String> {
    crate::constants::check_native(value, &format!("key ({}, {})", key.0, key.1)).map_err(|e| e.to_string())?;
    let found = crate::constants::in_store(value);
    if found.is_empty() {
        return Ok(());
    }
    let g = ghost_of_number(ghost()?, &format!("key ({}, {})", key.0, key.1))?;
    let admitted = match (u32::try_from(key.0), u32::try_from(key.1)) {
        (Ok(r), Ok(k)) => crate::constants::admitted_in_key(crate::constants::Scheme::Tagged, g, loops, r, k),
        _ => BTreeSet::new(),
    };
    if let Some(d) = found.iter().find(|d| !admitted.contains(*d)) {
        return Err(not_admitted_at_key(d.name, g, loops, key));
    }
    crate::constants::split_linear(value).map(|_| ()).map_err(|e| e.to_string())
}

/// The raised engine flags of a record when the record is admitted under C9
/// (`Some`: [`C9_FLAG`] raised, nothing but [`C9_WITH`] beside it), `None`
/// for a clean record.
///
/// The individual flags are read BEFORE the summary `clean` (a raised veto survives): each of
/// [`crate::engine_sets::CHECK_FLAGS`] must be a boolean, any other boolean raised beside them counts as raised,
/// and a summary that contradicts the flags is refused.
///
/// # Errors
///
/// A flag or the summary missing or not a boolean; a summary contradicting the flags; unclean checks of any other
/// kind (the record is not usable). Every refusal says `engine checks not clean`.
fn c9_flags(rec: &serde_json::Value) -> Result<Option<Vec<String>>, String> {
    let checks = &rec["engine_checks"];
    let Some(map) = checks.as_object() else {
        return Err(format!("engine checks not clean: engine_checks is {checks}, not an object"));
    };
    let mut raised: Vec<String> = Vec::new();
    for f in crate::engine_sets::CHECK_FLAGS {
        match map.get(f).and_then(serde_json::Value::as_bool) {
            Some(true) => raised.push(f.to_owned()),
            Some(false) => {}
            None => {
                return Err(format!(
                    "engine checks not clean: the flag {f} is {}, not a boolean",
                    map.get(f).unwrap_or(&serde_json::Value::Null)
                ));
            }
        }
    }
    for (k, v) in map {
        if k != "clean" && !crate::engine_sets::CHECK_FLAGS.contains(&k.as_str()) && v.as_bool() == Some(true) {
            raised.push(k.clone());
        }
    }
    let Some(clean) = map.get("clean").and_then(serde_json::Value::as_bool) else {
        return Err(format!(
            "engine checks not clean: the summary clean is {}, not a boolean",
            map.get("clean").unwrap_or(&serde_json::Value::Null)
        ));
    };
    if clean != raised.is_empty() {
        return Err(format!(
            "engine checks not clean: the summary contradicts the flags (clean = {clean}, raised: [{}])",
            raised.join(", ")
        ));
    }
    if raised.is_empty() {
        return Ok(None);
    }
    if raised.iter().any(|f| f == C9_FLAG) && raised.iter().all(|f| f == C9_FLAG || f == C9_WITH) {
        return Ok(Some(raised));
    }
    Err(format!("engine checks not clean (raised: {})", raised.join(", ")))
}

/// Momentum conservation imposed on class data on `legs` (the momentum of
/// the last leg written as minus the sum of the others), as
/// [`crate::functional::Density::vertex_function`] imposes it.
fn conserved(atom: &Atom, legs: &[Leg]) -> Atom {
    let h = heads();
    let Some(last) = legs.last() else {
        return atom.clone();
    };
    let others: Vec<usize> = legs[..legs.len() - 1].iter().map(|l| l.momentum).collect();
    let last = last.momentum as i64;
    let out = atom.replace_map(|view, _, out| {
        let AtomView::Fun(fun) = view else {
            return;
        };
        if fun.get_symbol() != h.p {
            return;
        }
        let args: Vec<AtomView> = fun.iter().collect();
        if args.len() == 2 && crate::functional::small_integer(args[0]) == Some(last) {
            let sum: Atom = others
                .iter()
                .map(|&k| h.p.call((k as i64, args[1])))
                .collect::<Vec<_>>()
                .iter()
                .sum();
            **out = -sum;
        }
    });
    crate::functional::absorb(&out.expand())
}

/// The legs of a component tuple: its reduced legs, its component slots per leg, the record's legs.
type TupleLegs<'a> = (&'a [Leg], &'a [Vec<(usize, usize)>], &'a ForestLegs);

/// The seed of the samples of the dimension rule of C9 (any fixed value).
const C9_SALT: u64 = 0x0c9;

/// THE zero decision of a translated key of data of order `order` that may carry declared exact constants
/// ([`crate::constants`]), on the class legs `legs` (the class's standard legs; momentum conservation imposed here):
/// the key is split into its channels ([`crate::constants::channels_at`]: linear, each constant admitted at `order`,
/// refused by name otherwise), and EACH channel is decided by both rules, which must agree (`c9_decide`: the
/// dimension rule in every decision field and the exact reduction with the group step). A declared constant is never
/// given a number: it is an independent transcendental, so the key is zero if and only if every channel is (at order
/// 3, where `zeta3` is the only one, `{1, zeta(3)}` is independent over the rationals). Returns channel -> (zero,
/// the record of the decision); a key that is zero as an atom has no channel. The admission of a constant at its KEY
/// is the caller's.
///
/// # Errors
///
/// By name: a constant not admitted at `order`, undeclared, or not linear; a disagreement of the two rules or of
/// the fields; a refusal of either rule.
pub fn decide_key_zero(
    model: &Model,
    class: &[String],
    legs: &[Leg],
    key: &Atom,
    order: u32,
) -> Result<BTreeMap<String, (bool, String)>, String> {
    let comps: Vec<Vec<(usize, usize)>> = vec![Vec::new(); legs.len()];
    let mut out = BTreeMap::new();
    for (channel, part) in crate::constants::channels_at(key, order).map_err(|e| e.to_string())? {
        let a = conserved(&part, legs);
        let decision =
            c9_decide(model, class, legs, &comps, &a).map_err(|e| format!("channel {channel}: {e}"))?;
        out.insert(channel, decision);
    }
    Ok(out)
}

/// The verdict of [`decide_key_zero`]'s per-channel decisions: zero iff every channel is zero; non-zero only where the
/// non-zero channels are proven independent ([`crate::constants::verdict`]); otherwise refused by name.
///
/// # Errors
///
/// The unproven independence of the non-zero channels.
pub fn key_zero_verdict(decided: &BTreeMap<String, (bool, String)>) -> Result<bool, String> {
    crate::constants::verdict(decided.iter().map(|(n, (z, _))| (n.as_str(), *z))).map_err(|e| e.to_string())
}

/// The decision of one coefficient of class data (port vocabulary, on the
/// reduced legs of a component tuple) by the interim rule: the dimension rule
/// in every field of [`crate::exact::decision_fields`] (a disagreement refused
/// by [`crate::exact::fields_verdict`]'s names), in the even dimensions from 4
/// that decide its bound ([`crate::orders::decides`]), up to
/// [`crate::fingerprint::MAX_DIMENSION`]; the exact reduction cross-checks
/// ([`crate::dirac_basis::decide_text_zero`]).
fn c9_decide(
    model: &Model,
    class: &[String],
    legs: &[Leg],
    comps: &[Vec<(usize, usize)>],
    a: &Atom,
) -> Result<(bool, String), String> {
    use crate::orders::decides;
    let mut by_dims =
        |b: crate::orders::TermBound| -> Result<(bool, String), crate::dirac_basis::ReduceError> {
            let bad = |e: String| crate::dirac_basis::ReduceError::Input(e);
            let mut dims = vec![4usize, 6, 8];
            while !decides(&dims, b) {
                let next = dims.last().copied().unwrap_or(8) + 2;
                if next > crate::fingerprint::MAX_DIMENSION {
                    return Err(bad(format!(
                        "the dimensions up to {} do not decide the bound h = {}, t = {} (hatted: {}; rule 1 needs D up to {})",
                        crate::fingerprint::MAX_DIMENSION,
                        b.h,
                        b.t,
                        b.hatted,
                        crate::orders::needed_dimension(&[4, 6, 8], b)
                    )));
                }
                dims.push(next);
            }
            let mut zero = Vec::new();
            // every field of the one function
            for df in crate::exact::decision_fields() {
                let mut z = true;
                for &d in &dims {
                    let fp = Fingerprinter::new(model, df.field.clone(), d)
                        .map_err(|e| bad(e.to_string()))?;
                    let smp = fp
                        .samples(class, 3, C9_SALT)
                        .map_err(|e| bad(e.to_string()))?;
                    let labels = |l: &[Leg]| -> Vec<Vec<String>> {
                        l.iter()
                            .map(|x| x.labels.iter().map(|y| y.to_canonical_string()).collect())
                            .collect()
                    };
                    if labels(smp.legs()) != labels(legs) {
                        return Err(bad(
                            "the samples' legs are not the class's standard legs".into()
                        ));
                    }
                    let red = smp.reduced(comps).map_err(|e| bad(e.to_string()))?;
                    let v = fp.evaluate(a, &red).map_err(|e| bad(e.to_string()))?;
                    if v.iter().any(|x| *x != 0) {
                        z = false;
                        break;
                    }
                }
                zero.push(z);
            }
            let z = crate::exact::fields_verdict(&zero).map_err(crate::dirac_basis::ReduceError::Fields)?;
            Ok((z, format!("D = {dims:?}, the decision fields")))
        };
    match crate::dirac_basis::decide_text_zero(a, model, &mut by_dims) {
        // both rules decided and agree (the interim rule's record); a decision of one rule alone is
        // refused
        Ok(crate::dirac_basis::ZeroDecision::Dimensions { zero, dimensions, .. }) => Ok((
            zero,
            format!("{} ({dimensions})", crate::dirac_basis::DIMENSIONS_AGREED),
        )),
        Ok(other) => Err(format!("zero test: {}", other.rule())),
        Err(e) => Err(format!("zero test: {e}")),
    }
}

/// The class data of a forest run directory (module documentation).
pub struct RecordSource<'m> {
    model: &'m Model,
    files: Files,
    couplings: ForestCouplings,
    /// particle -> component slots `(slot, component)`.
    components: HashMap<String, Vec<(usize, usize)>>,
    native: (String, usize),
    empty_ok: BTreeMap<Vec<String>, String>,
    /// The run's `m/c` (every record must carry it, by value).
    loop_ratio: Atom,
    /// Records without `engine_c12` accepted, with the reason
    /// ([`RecordSource::accept_absent_c12`]).
    absent_c12: Option<String>,
    /// Records of order `>= 2` may be read: set only by the record source of
    /// admitted engine sets ([`crate::engine_sets::EngineSets::source`]).
    admitted: bool,
    cache: PreparedCache,
    /// The admissions of records flagged [`C9_FLAG`] (record -> admission).
    c9: Mutex<BTreeMap<String, C9Admission>>,
    /// Class (the records' leg order) -> the Grassmann sign of its records'
    /// leg order against the model's ([`RecordSource::set_leg_order_sign`]).
    leg_signs: BTreeMap<Vec<String>, i64>,
}

/// Why a record of order `>= 2` is refused by a public constructor.
const NOT_ADMITTED: &str = "a record of order >= 2 is read only from admitted engine sets \
     (EngineSets::source: the records' model admitted against the loop's own, the class complete \
     against its enumeration); RecordSource::new and RecordSource::from_bundle read order 1 only";

impl<'m> RecordSource<'m> {
    /// The source of the run directory `dir` (one sub-directory per class,
    /// `graphs.json` and one record per graph) for the model file `model_json`
    /// (the file the graphs were generated from) of `model`.
    ///
    /// # Errors
    ///
    /// The model file's errors ([`ForestCouplings::from_model_json`]).
    pub fn new(model: &'m Model, model_json: &str, dir: &Path) -> Result<Self, KeyError> {
        Self::with_files(model, model_json, Files::Dir(dir.to_owned()))
    }

    /// The source of a bundle of records in memory: `bundle[class dir][file]`
    /// is the text of `graphs.json` or of a record (`<position>.json`), as in a
    /// run directory. Order 1 only: a record of order `>= 2` is refused when
    /// read (it comes only through [`crate::engine_sets::EngineSets::source`],
    /// which admits the records' model and the class's completeness first);
    /// likewise [`RecordSource::new`].
    ///
    /// # Errors
    ///
    /// As [`RecordSource::new`].
    pub fn from_bundle(
        model: &'m Model,
        model_json: &str,
        bundle: BTreeMap<String, BTreeMap<String, String>>,
    ) -> Result<Self, KeyError> {
        Self::with_files(model, model_json, Files::Bundle(bundle))
    }

    /// [`RecordSource::from_bundle`] for engine sets whose admission (and,
    /// at order `>= 2`, completeness) the caller has decided: records of
    /// order `>= 2` are read. Only [`crate::engine_sets::EngineSets`] calls it.
    pub(crate) fn from_admitted_bundle(
        model: &'m Model,
        model_json: &str,
        bundle: BTreeMap<String, BTreeMap<String, String>>,
    ) -> Result<Self, KeyError> {
        let mut src = Self::with_files(model, model_json, Files::Bundle(bundle))?;
        src.admitted = true;
        Ok(src)
    }

    fn with_files(model: &'m Model, model_json: &str, files: Files) -> Result<Self, KeyError> {
        let couplings = ForestCouplings::from_model_json(model_json, model)?;
        let doc: serde_json::Value = serde_json::from_str(model_json)
            .map_err(|e| KeyError::Record(format!("model file: {e}")))?;
        let parts = doc["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
            .as_object()
            .ok_or_else(|| KeyError::Record("model file: no reverse map of particles".into()))?;
        let mut components = HashMap::new();
        for (name, rec) in parts {
            let comps: Vec<(usize, usize)> = rec["components"]
                .as_array()
                .ok_or_else(|| KeyError::Record(format!("particle {name}: no components")))?
                .iter()
                .map(|p| {
                    let s = p[0].as_u64();
                    let c = p[1].as_u64();
                    match (s, c) {
                        (Some(s), Some(c)) => Ok((s as usize, c as usize)),
                        _ => Err(KeyError::Record(format!("particle {name}: component {p}"))),
                    }
                })
                .collect::<Result<_, _>>()?;
            components.insert(name.clone(), comps);
        }
        let native = model
            .group()
            .factors()
            .iter()
            .find(|f| !f.is_abelian() && f.n() == 3)
            .map(|f| (f.name().to_owned(), f.n()))
            .ok_or_else(|| KeyError::Record("no SU(3) factor for the native colour".into()))?;
        refuse_direct_records(&files)?;
        Ok(RecordSource {
            model,
            files,
            couplings,
            components,
            native,
            empty_ok: BTreeMap::new(),
            loop_ratio: Atom::num(-1),
            absent_c12: None,
            admitted: false,
            cache: Mutex::new(HashMap::new()),
            c9: Mutex::new(BTreeMap::new()),
            leg_signs: BTreeMap::new(),
        })
    }

    /// The run's loop ratio `m/c` (text, e.g. `-1`, the default: GammaLoop's
    /// default normalisation). A record that carries another value is refused.
    ///
    /// # Errors
    ///
    /// A text that does not parse.
    pub fn with_loop_ratio(mut self, ratio: &str) -> Result<Self, KeyError> {
        self.loop_ratio = parse_ratio(ratio)?;
        if let Ok(mut c) = self.cache.lock() {
            c.clear();
        }
        Ok(self)
    }

    /// Accepts records that say they carry no `engine_c12` witness
    /// (`"engine_c12": {"recorded": false}`, written by a reader of a record
    /// schema without it, [`crate::engine_sets`]), with the reason. A record
    /// with unclean `engine_c12` checks, or with neither the checks nor that
    /// statement, is still refused.
    pub fn accept_absent_c12(&mut self, reason: &str) {
        self.absent_c12 = Some(reason.to_owned());
    }

    /// The reason given to [`RecordSource::accept_absent_c12`], if any.
    pub fn absent_c12(&self) -> Option<&str> {
        self.absent_c12.as_deref()
    }

    /// Accepts a class whose run lists no diagram as zero, with the reason
    /// (an independent evaluation that proves the zero). Without it such a
    /// class is refused.
    pub fn accept_empty(&mut self, class: &[String], reason: &str) {
        let mut c = class.to_vec();
        c.sort();
        self.empty_ok.insert(c, reason.to_owned());
    }

    fn class_dir(fields: &[String]) -> String {
        fields.join("_")
    }

    /// The fields of a class in the run's leg order (the run directory whose
    /// sorted fields are those of `class`).
    pub fn run_fields(&self, class: &[String]) -> Result<Vec<String>, KeyError> {
        let mut want = class.to_vec();
        want.sort();
        for dir in self.files.class_dirs() {
            let Some(text) = self.files.read(&dir, "graphs.json") else {
                continue;
            };
            let doc: serde_json::Value = serde_json::from_str(&text)
                .map_err(|e| KeyError::Record(format!("{dir}/graphs.json: {e}")))?;
            let f: Vec<String> = doc["fields"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(|x| x.as_str().map(str::to_owned))
                        .collect()
                })
                .ok_or_else(|| KeyError::Record(format!("{dir}/graphs.json: no fields")))?;
            let mut s = f.clone();
            s.sort();
            if s == want {
                return Ok(f);
            }
        }
        Err(KeyError::Incomplete {
            class: class.join(" "),
            reason: "no graph list in the run directory (class not generated)".into(),
        })
    }

    /// The sign of the data of `class` read in its records' leg order when
    /// that order is not the model's (the enumeration's): the parity of the
    /// leg permutation restricted to the Grassmann-odd legs
    /// ([`grassmann_sign`]). Set by [`crate::engine_sets::EngineSets::source`]
    /// from the class's completeness record (its leg map); every key of the
    /// class is multiplied by it. The engine writes a class's keys with its
    /// fermion legs in the generator's order; the port's vertex function on
    /// the same legs orders the odd fields by position, so two orders that
    /// exchange odd legs differ by this sign (seen on the Yukawa pair
    /// `L Ebar Hdag` + `E H Lbar`: anti-hermitian data without it).
    pub fn set_leg_order_sign(&mut self, class: &[String], sign: i64) {
        let sign = if sign < 0 { -1 } else { 1 };
        self.leg_signs.insert(class.to_vec(), sign);
        if let Ok(mut c) = self.cache.lock() {
            c.clear();
        }
    }

    /// The class `class` (the records' leg order) is read against the model's
    /// class by the leg map `map` (record leg `k` is the model's leg
    /// `map[k]`): its sign is [`leg_order_sign`] (the one rule) and is set by
    /// [`RecordSource::set_leg_order_sign`]. Returns the sign.
    ///
    /// # Errors
    ///
    /// As [`leg_order_sign`].
    pub fn set_leg_order(&mut self, class: &[String], map: &[usize]) -> Result<i64, KeyError> {
        let sign = leg_order_sign(self.model, class, map)?;
        self.set_leg_order_sign(class, sign);
        Ok(sign)
    }

    /// The leg-order signs set ([`RecordSource::set_leg_order_sign`]).
    pub fn leg_order_signs(&self) -> &BTreeMap<Vec<String>, i64> {
        &self.leg_signs
    }

    /// The admissions of the records flagged [`C9_FLAG`] read so far (one per
    /// record, in the order of their names).
    pub fn c9_admissions(&self) -> Vec<C9Admission> {
        self.c9
            .lock()
            .map(|m| m.values().cloned().collect())
            .unwrap_or_default()
    }

    /// The pole keys of one record in GammaLoop's vocabulary, canonical and
    /// in the units of the order ([`package_keys_at`]). A record flagged
    /// [`C9_FLAG`] (`c9`: its raised flags) gives only the part of each key
    /// free of the auxiliary masses and of logarithms ([`split_nonlocal`],
    /// after the canonical form), and only when every mass-dependent
    /// coefficient is decided zero: translated on the tuple's legs (group
    /// and flavour values substituted as for the class data), split by the
    /// monomials of the model's parameters and flavour entries, momentum
    /// conservation imposed, each decided by the interim rule (the dimension
    /// rule on two primes, the exact reduction cross-checks); the admission
    /// is recorded ([`RecordSource::c9_admissions`]).
    ///
    /// # Errors
    ///
    /// As [`package_keys_at`]; [`C9_SURVIVES`] naming the record, the key and
    /// the signature (the class is refused); [`C9_UNCLASSIFIED`]; a refusal of
    /// the translation or of the zero decision of a coefficient.
    #[allow(clippy::too_many_arguments)]
    fn local_keys(
        &self,
        class: &[String],
        legs: &[Leg],
        file: &str,
        keys: &BTreeMap<String, String>,
        (loops, order, ratio, written_canonical, blocks): (u64, u64, &str, bool, bool),
        (reduced, comps, fl): TupleLegs<'_>,
        c9: Option<Vec<String>>,
    ) -> Result<BTreeMap<(i32, i32), Atom>, KeyError> {
        let rec_err = |e: KeyError| KeyError::Record(format!("{file}: {e}"));
        let (l32, o32) = (window_u32(loops, file)?, window_u32(order, file)?);
        let mut pk = if blocks {
            package_keys_blocks(keys, l32, o32, ratio)
        } else {
            package_keys_at(keys, l32, o32, ratio, written_canonical)
        }
        .map_err(rec_err)?;
        if self.leg_signs.get(class) == Some(&-1) {
            for v in pk.values_mut() {
                *v = Atom::num(-1) * &*v;
            }
        }
        let Some(flags) = c9 else {
            return Ok(pk);
        };
        let ghost = || {
            crate::matching::ghost_number(self.model, class)
                .map(i64::from)
                .map_err(|e| e.to_string())
        };
        // the raw signatures (before the canonical form), for the record
        let mut raw: BTreeSet<((i32, i32), String)> = BTreeSet::new();
        for (key, text) in keys {
            let Some((r, k)) = key.split_once(',').and_then(|(a, b)| {
                Some((a.trim().parse::<i32>().ok()?, b.trim().parse::<i32>().ok()?))
            }) else {
                return Err(KeyError::Record(format!("{file}: key {key}")));
            };
            if k <= 0 {
                continue;
            }
            let atom = Atom::parse(text, "feynkit_renorm_forest", Default::default())
                .map_err(|e| KeyError::Record(format!("{file}: key ({r}, {k}): {e}")))?;
            for t in split_nonlocal(&atom).map_err(rec_err)?.1 {
                raw.insert(((r, k), t.signature));
            }
        }
        let names: Vec<String> = self
            .model
            .parameter_dimensions()
            .iter()
            .map(|(n, _)| n.clone())
            .collect();
        let mut out = BTreeMap::new();
        let mut coefficients = Vec::new();
        let mut decided: BTreeSet<((i32, i32), String)> = BTreeSet::new();
        for ((r, k), value) in pk {
            let (local, nonlocal) = split_nonlocal(&value)
                .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
            for t in nonlocal {
                let what = format!(
                    "{file} key ({r}, {k}): {} ({})",
                    t.signature,
                    t.kinds.join(", ")
                );
                let p = to_package(
                    &t.coefficient,
                    reduced,
                    fl,
                    &self.couplings,
                    (&self.native.0, self.native.1),
                )
                .and_then(|p| order_units_after_translation(p, loops, order, blocks))
                .map_err(|e| KeyError::Record(format!("C9: the coefficient of {what}: {e}")))?;
                // Condition (c) on the translation of the pole coefficient too
                translated_key_check(&p, ghost, l32, (r, k))
                    .map_err(|e| KeyError::Record(format!("C9: the coefficient of {what}: {e}")))?;
                let monos = by_monomials(&p, self.model, &names, o32)
                    .map_err(|e| KeyError::Record(format!("C9: the coefficient of {what}: {e}")))?;
                // every (channel, monomial) decided; then ONE verdict per parameter monomial over all its channels
                // (crate::constants::verdicts_by, the support test): zero, surviving (proven non-zero), or undecided
                // (refused by name, never C9_SURVIVES)
                let mut rules = BTreeSet::new();
                let mut decided_monos: Vec<(&MonoKey, &str, bool, String)> = Vec::new();
                for ((channel, mk), a) in &monos {
                    let a = conserved(a, reduced);
                    let (zero, rule) =
                        c9_decide(self.model, class, legs, comps, &a).map_err(|e| {
                            KeyError::Record(format!(
                                "C9: the coefficient of {what}, channel {channel}: {e}"
                            ))
                        })?;
                    decided_monos.push((mk, channel.as_str(), zero, rule));
                }
                let verdicts = crate::constants::verdicts_by(
                    decided_monos.iter().map(|(mk, ch, zero, _)| (*mk, *ch, *zero)),
                );
                for (mk, v) in verdicts {
                    let nonzero: Vec<String> = decided_monos
                        .iter()
                        .filter(|(m, _, zero, _)| *m == mk && !zero)
                        .map(|(_, ch, _, rule)| format!("{ch}: {rule}"))
                        .collect();
                    match v {
                        Ok(true) => {}
                        Ok(false) => {
                            return Err(KeyError::Record(format!(
                                "{C9_SURVIVES}: record {what}, monomial {mk:?}: not zero (the channels {}); {C9_FINDING}",
                                nonzero.join("; ")
                            )));
                        }
                        Err(e) => {
                            return Err(KeyError::Record(format!(
                                "C9: the coefficient of {what}, monomial {mk:?}: undecided ({}): {e}",
                                nonzero.join("; ")
                            )));
                        }
                    }
                }
                rules.extend(decided_monos.into_iter().map(|(_, _, _, rule)| rule));
                decided.insert(((r, k), t.signature.clone()));
                coefficients.push(C9Coefficient {
                    key: (r, k),
                    signature: t.signature,
                    kinds: t.kinds,
                    rule: if rules.is_empty() {
                        "translation: the coefficient is zero once translated".into()
                    } else {
                        rules.into_iter().collect::<Vec<_>>().join("; ")
                    },
                    monomials: monos.len(),
                });
            }
            if !local.is_zero() {
                out.insert((r, k), local);
            }
        }
        for ((r, k), sig) in &raw {
            if !decided.contains(&((*r, *k), sig.clone())) {
                coefficients.push(C9Coefficient {
                    key: (*r, *k),
                    signature: sig.clone(),
                    kinds: Vec::new(),
                    rule: "canonical form (the signature's terms cancel in the canonical form of summed labels)"
                        .into(),
                    monomials: 0,
                });
            }
        }
        coefficients.sort_by(|a, b| (a.key, &a.signature).cmp(&(b.key, &b.signature)));
        let adm = C9Admission {
            record: file.to_owned(),
            class: class.to_vec(),
            flags,
            raw_signatures: raw.len(),
            coefficients,
        };
        if let Ok(mut m) = self.c9.lock() {
            m.insert(file.to_owned(), adm);
        }
        Ok(out)
    }

    fn prepare(
        &self,
        class: &[String],
        legs: &[Leg],
        names: &[String],
    ) -> Result<std::sync::Arc<Prepared>, KeyError> {
        let mut tag = names.to_vec();
        tag.extend(
            legs.iter()
                .flat_map(|l| l.labels.iter().map(|x| x.to_canonical_string())),
        );
        let key = (class.to_vec(), tag);
        if let Some(p) = self.cache.lock().unwrap().get(&key) {
            return Ok(p.clone());
        }
        let p = std::sync::Arc::new(self.prepare_graphs(class, legs, names, None)?);
        self.cache.lock().unwrap().insert(key, p.clone());
        Ok(p)
    }

    /// The prepared keys of the graphs of a class (all, or the run positions
    /// in `only`; with `only` the completeness of the class is not required).
    fn prepare_graphs(
        &self,
        class: &[String],
        legs: &[Leg],
        names: &[String],
        only: Option<&BTreeSet<u64>>,
    ) -> Result<Prepared, KeyError> {
        let fields = self.run_fields(class)?;
        if fields != class {
            return Err(KeyError::Record(format!(
                "class {class:?} asked in another leg order than the run's {fields:?}"
            )));
        }
        let dir = Self::class_dir(&fields);
        let list: serde_json::Value = serde_json::from_str(
            &self
                .files
                .read(&dir, "graphs.json")
                .ok_or_else(|| KeyError::Record(format!("{dir}/graphs.json missing")))?,
        )
        .map_err(|e| KeyError::Record(e.to_string()))?;
        let graphs = list["graphs"]
            .as_array()
            .ok_or_else(|| KeyError::Record("graphs.json without graphs".into()))?;
        let mut sorted = class.to_vec();
        sorted.sort();
        if only.is_none() && graphs.is_empty() && !self.empty_ok.contains_key(&sorted) {
            return Err(KeyError::Incomplete {
                class: class.join(" "),
                reason: "the generator produced no diagram (not assumed zero)".into(),
            });
        }
        let mut per_tuple: BTreeMap<Vec<String>, TupleKeys> = BTreeMap::new();
        let mut bad = Vec::new();
        let mut seen: BTreeSet<u64> = BTreeSet::new();
        let mut orders: BTreeSet<u64> = BTreeSet::new();
        for g in graphs {
            let pos = g["position"].as_u64().unwrap_or(u64::MAX);
            if only.is_some_and(|o| !o.contains(&pos)) {
                continue;
            }
            if !seen.insert(pos) {
                bad.push(format!("{pos}: listed twice in graphs.json"));
                continue;
            }
            let file = format!("{dir}/{pos:05}.json");
            let Some(text) = self.files.read(&dir, &format!("{pos:05}.json")) else {
                bad.push(format!("{pos}: no record"));
                continue;
            };
            let rec: serde_json::Value = serde_json::from_str(&text)
                .map_err(|e| KeyError::Record(format!("{}: {e}", file)))?;
            let pos_name = record_name(pos, &rec);
            let file = match rec["id"].as_str() {
                Some(id) => format!("{file} (record {id})"),
                None => file,
            };
            if rec["status"].as_str() != Some("ok") {
                bad.push(format!("{pos_name}: {}", rec["status"]));
                continue;
            }
            if rec["position"].as_u64().is_some_and(|p| p != pos) {
                bad.push(format!(
                    "{pos}: the record says position {}",
                    rec["position"]
                ));
                continue;
            }
            // the flags are read here; their refusal waits for THE raw per-key check below, so that a forbidden key
            // is still named when the flags refuse too
            let c9 = c9_flags(&rec);
            let c12_absent_ok = self.absent_c12.is_some()
                && rec["engine_c12"]["recorded"].as_bool() == Some(false)
                && rec["engine_c12"].get("clean").is_none();
            if !c12_absent_ok && rec["engine_c12"]["clean"].as_bool() != Some(true) {
                bad.push(format!("{pos_name}: engine_c12 checks not clean"));
                continue;
            }
            let written_canonical =
                rec["key_form"].as_str() == Some(crate::summed_labels::KEY_FORM);
            if let Err(e) = converted_form(&rec) {
                bad.push(format!("{pos_name}: {e}"));
                continue;
            }
            // input-parameter units: ONE predicate on every path
            let blocks = input_parameter_units(&rec);
            match rec["key_form"].as_str() {
                Some("canonical") => {}
                Some(BLOCKS_KEY_FORM) => {}
                Some(form) if form == crate::summed_labels::KEY_FORM => {}
                Some("raw")
                    if rec["canonical_error"]
                        .as_str()
                        .is_some_and(|e| !e.trim().is_empty()) => {}
                other => {
                    bad.push(format!(
                        "{pos_name}: key form {other:?} without a recorded canonicalisation error"
                    ));
                    continue;
                }
            }
            let loops = rec["loops"]
                .as_u64()
                .filter(|l| *l >= 1)
                .ok_or_else(|| KeyError::Record(format!("{}: no loop count", file)))?;
            let order = record_order(&rec, loops, &file)?;
            if order >= 2 && !self.admitted {
                return Err(KeyError::Record(format!(
                    "{file}: order {order}: {NOT_ADMITTED}"
                )));
            }
            orders.insert(order);
            let ratio = rec["loop_ratio"]
                .as_str()
                .ok_or_else(|| KeyError::Record(format!("{}: no loop ratio", file)))?;
            if (parse_ratio(ratio)? - &self.loop_ratio).expand() != Atom::Zero {
                bad.push(format!(
                    "{pos_name}: loop ratio {ratio}, the run's {}",
                    self.loop_ratio
                ));
                continue;
            }
            let keys: BTreeMap<String, String> = rec["keys"]
                .as_object()
                .ok_or_else(|| KeyError::Record(format!("{}: no keys", file)))?
                .iter()
                .map(|(k, v)| (k.clone(), v.as_str().unwrap_or_default().to_owned()))
                .collect();
            // THE raw per-key check, before anything is summed and whatever the flags or `clean` say: the class's
            // ghost number, the GRAPH's loops (never the record's order)
            let ghost = || {
                crate::matching::ghost_number(self.model, class)
                    .map(i64::from)
                    .map_err(|e| e.to_string())
            };
            let (l32, o32) = (window_u32(loops, &file)?, window_u32(order, &file)?);
            if let Err(e) = raw_key_check(keys.iter().map(|(k, v)| (k.as_str(), v.as_str())), ghost, l32) {
                match &c9 {
                    Err(f) => bad.push(format!("{pos_name}: {e}; {f}")),
                    Ok(_) => bad.push(format!("{pos_name}: {e}")),
                }
                continue;
            }
            let c9 = match c9 {
                Ok(f) => f,
                Err(e) => {
                    bad.push(format!("{pos_name}: {e}"));
                    continue;
                }
            };
            let fl = ForestLegs::from_json(&rec["legs"])?;
            let tuple: Vec<String> = rec["particles"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(|x| x.as_str().map(str::to_owned))
                        .collect()
                })
                .unwrap_or_default();
            let entry = per_tuple.entry(tuple.clone()).or_default();
            // the legs of the tuple: the standard legs reduced at the components
            let comps: Vec<Vec<(usize, usize)>> = tuple
                .iter()
                .map(|p| self.components.get(p).cloned().unwrap_or_default())
                .collect();
            let reduced: Vec<Leg> = legs
                .iter()
                .zip(&comps)
                .map(|(l, c)| Leg {
                    field: l.field.clone(),
                    labels: l
                        .labels
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| !c.iter().any(|(s, _)| s == j))
                        .map(|(_, x)| x.clone())
                        .collect(),
                    momentum: l.momentum,
                })
                .collect();
            let pk = self.local_keys(
                class,
                legs,
                &file,
                &keys,
                (loops, order, ratio, written_canonical, blocks),
                (&reduced, &comps, &fl),
                c9,
            )?;
            for ((r, k), value) in pk {
                let p = to_package(
                    &value,
                    &reduced,
                    &fl,
                    &self.couplings,
                    (&self.native.0, self.native.1),
                )
                .map_err(|e| KeyError::Record(format!("{} key ({r},{k}): {e}", file)))?;
                // The per-key rule on the translated atom, after the translation and again after the units
                translated_key_check(&p, ghost, l32, (r, k))
                    .map_err(|e| KeyError::Record(format!("{} key ({r},{k}): {e}", file)))?;
                let p = order_units_after_translation(p, loops, order, blocks)
                    .map_err(|e| KeyError::Record(format!("{} key ({r},{k}): {e}", file)))?;
                translated_key_check(&p, ghost, l32, (r, k))
                    .map_err(|e| KeyError::Record(format!("{} key ({r},{k}): {e}", file)))?;
                let monos = by_monomials(&p, self.model, names, o32)?;
                let slot = entry.entry((r, k)).or_default();
                for (e, a) in monos {
                    *slot.entry(e).or_insert(Atom::Zero) += a;
                }
            }
        }
        if !bad.is_empty() {
            return Err(KeyError::Incomplete {
                class: class.join(" "),
                reason: format!("graphs without a usable record: {}", bad.join("; ")),
            });
        }
        if orders.len() > 1 {
            return Err(KeyError::Incomplete {
                class: class.join(" "),
                reason: format!("records of different orders {orders:?} in one class"),
            });
        }
        let order = window_u32(orders.into_iter().next().unwrap_or(1), &dir)?;
        let tuples = per_tuple
            .into_iter()
            .map(|(tuple, keys)| {
                let comps = tuple
                    .iter()
                    .map(|p| self.components.get(p).cloned().unwrap_or_default())
                    .collect();
                let keys = keys
                    .into_iter()
                    .map(|(k, m)| (k, m.into_iter().map(|(e, a)| (e, a.expand())).collect()))
                    .collect();
                (comps, keys)
            })
            .collect();
        Ok(Prepared {
            tuples,
            graphs: graphs.len(),
            order,
            // the component route reads tagged data only (direct records refused: refuse_direct_records)
            form: DataForm::Tagged,
        })
    }

    /// The data of the graphs at the run positions `positions` of a class
    /// (one multiplet-level graph, for example) on `samples`, as
    /// [`LaurentSource::laurent`] gives the class.
    ///
    /// # Errors
    ///
    /// As [`LaurentSource::laurent`]; a position without a usable record.
    pub fn laurent_of_graphs(
        &self,
        class: &[String],
        positions: &BTreeSet<u64>,
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        let prepared = self
            .prepare_graphs(class, samples.legs(), names, Some(positions))
            .map_err(|e| refused(class, e))?;
        evaluate_prepared(class, &prepared, fp, samples)
    }

    /// Every usable record of a class, its keys `c[r, k]` (`k >= 1`) translated
    /// into the crate's vocabulary on the class legs `legs` (reduced at the
    /// record's component slots), as `(position, (r, k), expression)`: the text
    /// objects an exact decision reads ([`crate::dirac_basis::reduce_text`]).
    ///
    /// # Errors
    ///
    /// A class the run did not generate; a record that does not parse or
    /// translate; a graph without a usable record (named).
    pub fn package_atoms(
        &self,
        class: &[String],
        legs: &[Leg],
    ) -> Result<Vec<PackageAtom>, KeyError> {
        let fields = self.run_fields(class)?;
        if fields != class {
            return Err(KeyError::Record(format!(
                "class {class:?} asked in another leg order than the run's {fields:?}"
            )));
        }
        let dir = Self::class_dir(&fields);
        let list: serde_json::Value = serde_json::from_str(
            &self
                .files
                .read(&dir, "graphs.json")
                .ok_or_else(|| KeyError::Record(format!("{dir}/graphs.json missing")))?,
        )
        .map_err(|e| KeyError::Record(e.to_string()))?;
        let mut out = Vec::new();
        for g in list["graphs"].as_array().into_iter().flatten() {
            let pos = g["position"].as_u64().unwrap_or(u64::MAX);
            let file = format!("{dir}/{pos:05}.json");
            let text = self
                .files
                .read(&dir, &format!("{pos:05}.json"))
                .ok_or_else(|| KeyError::Record(format!("{file}: no record")))?;
            let rec: serde_json::Value = serde_json::from_str(&text)
                .map_err(|e| KeyError::Record(format!("{file}: {e}")))?;
            let file = match rec["id"].as_str() {
                Some(id) => format!("{file} (record {id})"),
                None => file,
            };
            if rec["status"].as_str() != Some("ok") {
                return Err(KeyError::Record(format!("{file}: not a usable record")));
            }
            // as on the class path, the flags' refusal waits for THE raw per-key check
            let c9 = c9_flags(&rec);
            let loops = rec["loops"]
                .as_u64()
                .filter(|l| *l >= 1)
                .ok_or_else(|| KeyError::Record(format!("{file}: no loop count")))?;
            let order = record_order(&rec, loops, &file)?;
            if order >= 2 && !self.admitted {
                return Err(KeyError::Record(format!(
                    "{file}: order {order}: {NOT_ADMITTED}"
                )));
            }
            let ratio = rec["loop_ratio"]
                .as_str()
                .ok_or_else(|| KeyError::Record(format!("{file}: no loop ratio")))?;
            let keys: BTreeMap<String, String> = rec["keys"]
                .as_object()
                .ok_or_else(|| KeyError::Record(format!("{file}: no keys")))?
                .iter()
                .map(|(k, v)| (k.clone(), v.as_str().unwrap_or_default().to_owned()))
                .collect();
            let fl = ForestLegs::from_json(&rec["legs"])?;
            let tuple: Vec<String> = rec["particles"]
                .as_array()
                .map(|a| {
                    a.iter()
                        .filter_map(|x| x.as_str().map(str::to_owned))
                        .collect()
                })
                .unwrap_or_default();
            let comps: Vec<Vec<(usize, usize)>> = tuple
                .iter()
                .map(|p| self.components.get(p).cloned().unwrap_or_default())
                .collect();
            let reduced: Vec<Leg> = legs
                .iter()
                .zip(&comps)
                .map(|(l, c)| Leg {
                    field: l.field.clone(),
                    labels: l
                        .labels
                        .iter()
                        .enumerate()
                        .filter(|(j, _)| !c.iter().any(|(s, _)| s == j))
                        .map(|(_, x)| x.clone())
                        .collect(),
                    momentum: l.momentum,
                })
                .collect();
            let written_canonical =
                rec["key_form"].as_str() == Some(crate::summed_labels::KEY_FORM);
            // input-parameter units: ONE predicate on every path
            let blocks = input_parameter_units(&rec);
            converted_form(&rec).map_err(|e| KeyError::Record(format!("{file}: {e}")))?;
            let order = record_order(&rec, loops, &file)?;
            // Conditions (a) and (c), as on the class path
            let ghost = || {
                crate::matching::ghost_number(self.model, class)
                    .map(i64::from)
                    .map_err(|e| e.to_string())
            };
            let l32 = window_u32(loops, &file)?;
            if let Err(e) = raw_key_check(keys.iter().map(|(k, v)| (k.as_str(), v.as_str())), ghost, l32) {
                let flags = c9.as_ref().err().map(|f| format!("; {f}")).unwrap_or_default();
                return Err(KeyError::Record(format!("{file}: not a usable record ({e}{flags})")));
            }
            let c9 = c9.map_err(|e| KeyError::Record(format!("{file}: not a usable record ({e})")))?;
            for ((r, k), value) in self.local_keys(
                class,
                legs,
                &file,
                &keys,
                (loops, order, ratio, written_canonical, blocks),
                (&reduced, &comps, &fl),
                c9,
            )? {
                let p = to_package(
                    &value,
                    &reduced,
                    &fl,
                    &self.couplings,
                    (&self.native.0, self.native.1),
                )
                .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
                translated_key_check(&p, ghost, l32, (r, k))
                    .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
                let p = order_units_after_translation(p, loops, order, blocks)
                    .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
                translated_key_check(&p, ghost, l32, (r, k))
                    .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
                // a declared constant: linear and admitted at the record's order (its store symbol stays in the atom)
                crate::constants::channels_at(&p, window_u32(order, &file)?)
                    .map_err(|e| KeyError::Record(format!("{file} key ({r},{k}): {e}")))?;
                out.push((pos, (r, k), p));
            }
        }
        Ok(out)
    }

    /// The run's graph list of a class: `(position, multiplet key)`.
    ///
    /// # Errors
    ///
    /// A class the run did not generate.
    pub fn graph_list(&self, class: &[String]) -> Result<Vec<(u64, String)>, KeyError> {
        let fields = self.run_fields(class)?;
        let list: serde_json::Value = serde_json::from_str(
            &self
                .files
                .read(&Self::class_dir(&fields), "graphs.json")
                .ok_or_else(|| KeyError::Record("graphs.json missing".into()))?,
        )
        .map_err(|e| KeyError::Record(e.to_string()))?;
        Ok(list["graphs"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|g| {
                (
                    g["position"].as_u64().unwrap_or(u64::MAX),
                    g["multiplet_key"].as_str().unwrap_or_default().to_owned(),
                )
            })
            .collect())
    }

    /// The number of graphs of a class in the run (after a successful
    /// preparation; `None` before).
    pub fn graphs(&self, class: &[String]) -> Option<usize> {
        self.cache
            .lock()
            .unwrap()
            .iter()
            .find(|((c, _), _)| c == class)
            .map(|(_, p)| p.graphs)
    }
}

/// `(16 pi^2)^(order - loops)` times a translated key of a graph of `loops`
/// loops at order `order` (the loop factor of its inserted couplings, whose
/// expressions the translation substituted; [`package_keys_at`]).
///
/// # Errors
///
/// `pi` left after the factor (a coupling without its loop factor, or the
/// factor without its coupling).
/// The factor applied after the translation: [`inserted_loop_factor`] for the
/// older key forms, nothing for [`BLOCKS_KEY_FORM`] (its keys took the whole
/// factor before the translation, [`package_keys_blocks`]).
///
/// # Errors
///
/// As [`inserted_loop_factor`].
pub fn order_units_after_translation(
    value: Atom,
    loops: u64,
    order: u64,
    blocks: bool,
) -> Result<Atom, KeyError> {
    if blocks {
        Ok(value)
    } else {
        inserted_loop_factor(value, loops, order)
    }
}

pub fn inserted_loop_factor(value: Atom, loops: u64, order: u64) -> Result<Atom, KeyError> {
    if order == loops {
        return Ok(value);
    }
    let n = i64::try_from(order - loops).map_err(|_| tr("order"))?;
    let pi = Atom::var(Symbol::PI);
    let v = (value * (Atom::num(16) * pi.pow(Atom::num(2))).pow(Atom::num(n))).expand();
    if v.contains_symbol(Symbol::PI) {
        return Err(tr(format!(
            "pi left after the loop factor (16 pi^2)^{n} of the inserted couplings ({loops} loops, order {order})"
        )));
    }
    Ok(v)
}

/// A graph's name in a refusal: its position and, when the record has one, its id.
fn record_name(pos: u64, rec: &serde_json::Value) -> String {
    match rec["id"].as_str() {
        Some(id) => format!("{pos} (record {id})"),
        None => pos.to_string(),
    }
}

/// The order of a record's data: its field `order` (a reader of graphs with
/// inserted vertices writes it), else its loop count; never below the loop
/// count.
fn record_order(rec: &serde_json::Value, loops: u64, file: &str) -> Result<u64, KeyError> {
    // the loop count and the order fix the pole window and the units: both within u32, checked here on both routes
    // before either is narrowed
    let order = match rec.get("order") {
        None => loops,
        Some(v) => v.as_u64().filter(|o| *o >= loops).ok_or_else(|| {
            KeyError::Record(format!("{file}: order {v} for a graph of {loops} loops"))
        })?,
    };
    for (what, n) in [("loop count", loops), ("order", order)] {
        if u32::try_from(n).is_err() {
            return Err(KeyError::Record(format!(
                "{file}: {what} {n} is out of range (refused, never narrowed)"
            )));
        }
    }
    Ok(order)
}

/// A number [`record_order`] admitted, as `u32` (checked: never narrowed).
fn window_u32(n: u64, file: &str) -> Result<u32, KeyError> {
    u32::try_from(n).map_err(|_| KeyError::Record(format!("{file}: {n} is out of range (refused, never narrowed)")))
}

fn refused(class: &[String], e: KeyError) -> MatchingError {
    MatchingError::NotPorted(format!("class {class:?}: {e}"))
}

impl LaurentSource for RecordSource<'_> {
    /// A forest run delivers the key text of every class it sums.
    fn has_key_text(&self) -> bool {
        true
    }

    fn classes(&self) -> Vec<Vec<String>> {
        let mut out = Vec::new();
        for dir in self.files.class_dirs() {
            if let Some(text) = self.files.read(&dir, "graphs.json")
                && let Ok(doc) = serde_json::from_str::<serde_json::Value>(&text)
                && let Some(f) = doc["fields"].as_array()
            {
                out.push(
                    f.iter()
                        .filter_map(|x| x.as_str().map(str::to_owned))
                        .collect(),
                );
            }
        }
        out
    }

    fn laurent(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        let legs = samples.legs();
        let fields: Vec<String> = legs.iter().map(|l| l.field.clone()).collect();
        if fields != class {
            return Err(refused(
                class,
                KeyError::Record(format!("samples of {fields:?}")),
            ));
        }
        let prepared = self
            .prepare(class, legs, names)
            .map_err(|e| refused(class, e))?;
        evaluate_prepared(class, &prepared, fp, samples)
    }
}

/// The prepared keys of a class evaluated on samples.
fn evaluate_prepared(
    class: &[String],
    prepared: &Prepared,
    fp: &Fingerprinter,
    samples: &Samples,
) -> Result<ParametricLaurent, MatchingError> {
    {
        let f = fp.field();
        let n = samples.n();
        let mut out = ParametricLaurent::zero_of(prepared.form, prepared.order, f.clone(), n);
        for (comps, keys) in &prepared.tuples {
            let reduced = samples
                .reduced(comps)
                .map_err(|e| refused(class, KeyError::Record(e.to_string())))?;
            for ((r, k), monos) in keys {
                for ((channel, (e, entries)), a) in monos {
                    let mut v = fp.evaluate(a, &reduced).map_err(|err| {
                        refused(class, KeyError::Translation(format!("({r},{k}): {err}")))
                    })?;
                    for (name, conj, i, j) in entries {
                        let key = fp
                            .value_key(&if *conj {
                                format!("conj:{name}")
                            } else {
                                name.clone()
                            })
                            .map_err(|err| {
                                refused(class, KeyError::Translation(err.to_string()))
                            })?;
                        let m = samples.parameters().get(&key).ok_or_else(|| {
                            refused(
                                class,
                                KeyError::Translation(format!("no per-sample matrix {name}")),
                            )
                        })?;
                        for (s, x) in v.iter_mut().enumerate() {
                            *x = f.mul(*x, m.get(&[s, *i, *j]));
                        }
                    }
                    if v.iter().all(|x| *x == 0) {
                        continue;
                    }
                    // a declared constant's channel is a transcendental channel of its own name (never a number)
                    let lau = if channel == crate::constants::RATIONAL {
                        Laurent::new(
                            prepared.order,
                            f.clone(),
                            n,
                            BTreeMap::from([((*r, *k), v)]),
                            false,
                        )
                    } else {
                        Laurent::with_transcendental(
                            prepared.order,
                            f.clone(),
                            n,
                            BTreeMap::new(),
                            BTreeMap::from([(channel.clone(), BTreeMap::from([((*r, *k), v)]))]),
                            false,
                        )
                    }
                    .and_then(|x| x.with_form(prepared.form))
                    .map_err(|err| refused(class, KeyError::Record(err.to_string())))?;
                    out.add_term(e.clone(), lau)
                        .map_err(|err| refused(class, KeyError::Record(err.to_string())))?;
                }
            }
        }
        Ok(out)
    }
}

/// The key forms of a converted record (the bundle [`crate::engine_sets`] writes) read as TAGGED data.
const CONVERTED_TAGGED: [&str; 4] = ["canonical", BLOCKS_KEY_FORM, crate::summed_labels::KEY_FORM, "raw"];

/// THE validator of a converted record's form, on every path that reads one: one of the tagged forms
/// [`CONVERTED_TAGGED`] without a direct field; the direct form ([`crate::direct::DIRECT_KEY_FORM`]) is refused by
/// name (`DirectOnComponentRoute`: the direct mode is deleted on the component route); any other form is refused
/// ([`crate::direct::record_form`]), never read as tagged; a `raw` record only with its recorded canonicalisation
/// error (the rule of the preparation route, now on every route).
///
/// # Errors
///
/// `DirectOnComponentRoute`; `UnknownKeyForm`, `DirectFieldOnTaggedRecord`; `RawWithoutCanonicalError`.
pub(crate) fn converted_form(rec: &serde_json::Value) -> Result<(), crate::direct::DirectError> {
    if rec["key_form"].as_str() == Some(crate::direct::DIRECT_KEY_FORM) {
        return Err(crate::direct::DirectError::DirectOnComponentRoute {
            what: format!("converted record {}", rec["id"].as_str().unwrap_or("?")),
        });
    }
    let form = crate::direct::record_form(rec["key_form"].as_str().unwrap_or(""), rec, &CONVERTED_TAGGED)?;
    debug_assert_eq!(form, DataForm::Tagged);
    if rec["key_form"].as_str() == Some("raw")
        && !rec["canonical_error"].as_str().is_some_and(|e| !e.trim().is_empty())
    {
        return Err(crate::direct::DirectError::RawWithoutCanonicalError);
    }
    Ok(())
}

/// The refusal of the direct form at EVERY constructor of [`RecordSource`] (`new`, `from_bundle`,
/// `from_admitted_bundle`), before a class is read: every file of every class directory that is a JSON object of key
/// form [`crate::direct::DIRECT_KEY_FORM`] is refused by name (`DirectOnComponentRoute`; the direct mode is deleted
/// on the component route: the decision under ORDER rule 9). A file that does not parse is left to the reader's own
/// refusal when its class is read.
///
/// # Errors
///
/// `DirectOnComponentRoute`, naming the class directory and the file.
fn refuse_direct_records(files: &Files) -> Result<(), KeyError> {
    let check = |dir: &str, name: &str, text: &str| -> Result<(), KeyError> {
        let Ok(rec) = serde_json::from_str::<serde_json::Value>(text) else {
            return Ok(());
        };
        if rec["key_form"].as_str() == Some(crate::direct::DIRECT_KEY_FORM) {
            return Err(KeyError::Record(
                crate::direct::DirectError::DirectOnComponentRoute { what: format!("{dir}/{name}") }.to_string(),
            ));
        }
        Ok(())
    };
    match files {
        Files::Bundle(b) => {
            for (dir, fs) in b {
                for (name, text) in fs {
                    check(dir, name, text)?;
                }
            }
        }
        Files::Dir(root) => {
            for dir in files.class_dirs() {
                let Ok(it) = std::fs::read_dir(root.join(&dir)) else {
                    continue;
                };
                for e in it.flatten() {
                    let name = e.file_name().to_string_lossy().to_string();
                    if !name.ends_with(".json") {
                        continue;
                    }
                    if let Ok(text) = std::fs::read_to_string(e.path()) {
                        check(&dir, &name, &text)?;
                    }
                }
            }
        }
    }
    Ok(())
}

/// The keys of a converted record are in INPUT-PARAMETER units (the inserted vertices' loop factors as numbers and
/// `pi` inside the keys): the blocks form (one predicate everywhere, so that the factor `(16 pi^2)^(order -
/// loops)` is applied once).
fn input_parameter_units(rec: &serde_json::Value) -> bool {
    rec["key_form"].as_str() == Some(BLOCKS_KEY_FORM)
}

/// One key of a forest record in the crate's vocabulary: graph position, key window `(r, k)`, text.
pub type PackageAtom = (u64, (i32, i32), Atom);
