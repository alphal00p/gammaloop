//! The port's reader of CLASS records of the multiplet formulation.
//!
//! The port reads CLASS records (`gamma5.multiplet.class/1`, read with the frozen strict reader
//! [`ClassRecord::read`], never a second reader) and never raw records: a record of a run whose model has the
//! index-model block is admitted as class data only through THE admission function of the project ([`admit_record`]).
//!
//! # From a class record to the port's class data
//!
//! For each key `(r, k)` the class datum is `sum_j value_j B_j`: `value_j` is the key's coordinate on the
//! basis element `B_j` (the Lorentz-Dirac part, GammaLoop's vocabulary, the `/2` text of `group_sum`), read in
//! the units of the order as one record of `order` loops ([`super::package_keys_at`] with `loops = order`: the
//! class record's weight `(-1)^(order - loops)` of every graph is exactly the loop-dependent part of the
//! per-graph factor `-1/c^L (-i)^(order-L) (16 pi^2)^(order-L)` for the loop ratio `-1`, GammaLoop's default,
//! READ from the class header, `loop_ratio`, and refused if it is another, [`header_admission`]) and translated by
//! [`super::to_package`] on the class legs (joined by EDGE, the
//! header's `legs[].edge / momentum / hedge`, never by position; a leg's momentum flows in for an incoming
//! leg, out for an outgoing one); `B_j` is the element's expression in the PORT's group heads (`T`, `delta`,
//! `epsf`), its open labels bound PER (class leg, slot): the slot's group names the port's factor, its
//! representation the kind of label (adjoint, fundamental), so that a leg with labels of several factors
//! (`Q`: an SU(2) and a colour fundamental) binds each slot to its own factor ([`basis_atom`]). A group slot
//! inside a value is a slot of a NATIVE factor only (one not declared in the block); a declared group's slot
//! there is refused. Everything after (the evaluation on the samples, readouts, fits) is the port's
//! unchanged path.
//!
//! Refused by name, never read: a class record of another model or index model, of a model without the
//! block, with an unbound dimension symbol, a class asked in another leg order, a slot or head the basis
//! translation does not know, a summed label whose space cannot be derived.
//!
//! # Flavour (the model with a symbolic number of generations `N_g`)
//!
//! A model file with a flavour group (`sm_ng`) is read with a port model of SYMBOLIC multiplicity (`sm_ng` sampled);
//! a numeric port model is refused (`FlavourFactor`), and the dimension symbols of the flavour spaces must be exactly
//! the port model's multiplicity (`UnboundDimension`). Each record is read in the schema `/2` of the loaded model,
//! every value's flavour text admitted for its class by the flavour reading of the record's class legs
//! (`networks::flavour::FlavourCtx`: the ONE parser `FlavourFactor::parse`, the model's letters, typed chains on the
//! class's start and end labels). A class with MORE THAN ONE start leg is refused (`StartLegs`: at most one open
//! chain per class). A dimension factor whose symbol is the multiplicity becomes `N_g^k` (the bounded axis, the port
//! parameter `N_g`), any other symbol `UnboundDimension`. The key's atom is the JOINT view (one fit over every word,
//! no per-word fit): `sum_(j, word) value_(j, word) B_j F_word`, `F_word` the port's flavour tensor of the word
//! (`bases::flavour_expression`, the tensor `bases::attach` writes) on the flavour labels of the class's start and
//! end legs (the port model's roles of the legs' fields), times `N_g^k`; a chain whose ends are not those legs is
//! refused (`ChainEnds`). [`super::ng_decode`] checks every decoded factor against the numeric witness of the
//! reduction.

use std::collections::{BTreeMap, HashMap};

use serde_json::Value;
use symbolica::atom::{Atom, AtomCore};

use super::{
    ForestCouplings, ForestLegs, KeyError, Prepared, TupleKeys, by_monomials, evaluate_prepared,
    package_keys_in, refused, to_package, tr,
};
use crate::direct::DataForm;
use crate::fields::Space;
use crate::fingerprint::{Fingerprinter, Samples};
use crate::functional::{LabelKind, Leg, fresh, heads, label_factor, label_kind};
use crate::laurent_data::ParametricLaurent;
use crate::matching::MatchingError;
use crate::networks::build::NetModel;
use crate::networks::flavour::FlavourCtx;
use crate::networks::formats::{BasisElement, ClassLeg, ClassRecord, InvariantValue, LabelRef, ValueForm};
use crate::spec::Model;

mod joined;
pub use joined::{Half, JOINED_CLASS_SCHEMA};

/// The loop ratio the class weight `(-1)^(order - loops)` assumes (module docs); a header with another is refused.
pub const WEIGHT_LOOP_RATIO: i64 = -1;

/// The native factor's name when the block declares every group: no group slot may occur in a value.
pub const NO_NATIVE: &str = "(none: every group is declared)";

/// The value of the key planted into a copy of an ALL-ZERO class record of order `order` ([`planted_control_copy`]):
/// a non-zero scalar in the model's couplings with the engine's loop factor of the order, `g^2 pi^(-2 order)`.
pub fn planted_zero_class_value(order: u64) -> String {
    format!("UFO::{{}}::g^2*𝜋^(-{})", 2 * order)
}

/// The planted copy of a class record for the class-data comparison's second control (`feynkit-group-graphs
/// compare-class-data`): a class with a key gets the sign of its first value flipped; an ALL-ZERO class (no key:
/// every key zero in the sum, a legitimate record) gets ONE planted non-zero key (`r` 0, `k` 1, the basis element
/// 0, the value [`planted_zero_class_value`] of the header's order): zero against zero is equal, zero against a
/// value is a difference, and the comparison must see that difference. Returns the copy and whether the class is
/// all-zero.
///
/// # Errors
///
/// `MalformedClassRecord`: no list of keys, no order in the header, or a first key without a value.
pub fn planted_control_copy(record: &Value) -> Result<(Value, bool), String> {
    let mut doc = record.clone();
    let keys = doc["keys"]
        .as_array()
        .ok_or("MalformedClassRecord: the class record has no list of keys")?;
    if keys.is_empty() {
        let order = doc["header"]["order"]
            .as_u64()
            .ok_or("MalformedClassRecord: the class record's header has no order")?;
        doc["keys"] = serde_json::json!([{"r": 0, "k": 1, "by_invariant": [
            {"j": 0, "dimension_factor": {}, "value": planted_zero_class_value(order), "terms": 1}]}]);
        return Ok((doc, true));
    }
    let v0 = doc["keys"][0]["by_invariant"][0]["value"]
        .as_str()
        .ok_or("MalformedClassRecord: the first key has no value")?
        .to_owned();
    doc["keys"][0]["by_invariant"][0]["value"] = Value::from(format!("-({v0})"));
    Ok((doc, false))
}

/// The class-data comparison's verdict at one dimension (`compare-class-data`): the two sides equal and the
/// planted copy different from the component side; for a class with a key also the component side negated
/// different and the class not zero; for an ALL-ZERO class the multiplet side zero (the negated component side of
/// a zero class is zero again: that control cannot differ and is not applicable).
pub fn class_data_passes(
    all_zero: bool,
    equal: bool,
    multiplet_zero: bool,
    negated_differs: bool,
    planted_differs: bool,
) -> bool {
    if all_zero {
        equal && multiplet_zero && planted_differs
    } else {
        equal && !multiplet_zero && negated_differs && planted_differs
    }
}

/// THE admission of a record (raw, contracted, or of the component formulation) as class data for the reader's
/// model file `model` (ONE rule, ONE function: [`crate::record_admission::admit_record`]; its sha256 pinned by
/// a test), with the reader's index-model fingerprint ([`crate::index_model::model_fingerprint`]).
///
/// # Errors
///
/// The admission's refusal, by its name (`RawRecord`, `UnstampedRecordOfIndexModel`, `ForeignIndexModel`,
/// `StampedRecordWithoutIndexModel`, `MalformedStamp`, `LabelHead`).
pub fn admit_record(record: &Value, model: &Value) -> Result<(), String> {
    let fingerprint = crate::index_model::model_fingerprint(model);
    crate::record_admission::admit_record(fingerprint.as_deref(), record)
        .map_err(|e| format!("{}: {e}", e.name()))
}

/// One class record as read: the record, the sha256 of its bytes and, for a model with a flavour group, the class's
/// flavour reading (from the record's class legs), one entry.
struct ReadRecord {
    rec: ClassRecord,
    sha256: String,
    words: Option<FlavourCtx>,
}

/// A planted defect of the reader: the control of the decoding check ([`super::ng_decode`]), never set by a
/// production path ([`ClassRecordSource::with_plant`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ReaderPlant {
    /// No plant.
    #[default]
    None,
    /// Two type-compatible trace words of equal weight exchanged in the decoding: in every trace made of the letters
    /// of `y_d` only, or of `y_e` only, the two matrices are exchanged (`Tr(y_d y_d^dag)` <-> `Tr(y_e y_e^dag)`).
    SwapTraces,
    /// After the flavour factors have been decoded: every assembled term `value_j B_j F_word` of a model with a
    /// flavour group replaced by zero (the source mutation).
    EraseAssembled,
    /// After the flavour factors have been decoded: every assembled term of a model with a flavour group
    /// multiplied by `1 + p1 p2` (`p1 p2` the product of the standard pair of `exact::decision_fields`): right
    /// modulo the standard pair only, the signature of a wrong reconstruction.
    ScaleByStandardPair,
}

/// What the reader holds for a model with a flavour group (module docs, "Flavour"). The parsed model file is shared
/// (`Arc`), so that a copy of the reader ([`ClassRecordSource::without_records`]) holds the same model's reading.
#[derive(Clone)]
struct NgReading {
    net: std::sync::Arc<NetModel>,
    multiplicity: String,
    plant: ReaderPlant,
}

/// One invariant of a class record as the reader decodes it (module docs, "Flavour"): its key and basis element,
/// its written flavour text and dimension factor, the flavour labels of the class's start and end legs on the
/// sample legs (starts, then ends, in leg order), and the port atom of its flavour factor on them (the factor the
/// reader multiplies `value_j B_j` by).
#[derive(Clone, Debug)]
pub struct DecodedFlavour {
    /// `r`.
    pub r: u32,
    /// `k`.
    pub k: u32,
    /// The basis element.
    pub j: usize,
    /// The written flavour text.
    pub text: String,
    /// The written dimension factor.
    pub dimension_factor: BTreeMap<String, u32>,
    /// The flavour labels of the start legs, then of the end legs.
    pub open: Vec<Atom>,
    /// The port atom of the flavour factor.
    pub atom: Atom,
}

/// The flavour reading of a class record from its header's class legs (before the strict read, which needs it).
///
/// The spaces are the LOADED MODEL's, never the record's claim: every class leg's slots must be exactly the slot
/// spaces the model declares for the particle of its field (the model's `reverse_map.particles`, inverted; written, or
/// the duals of its partner's), in order, before any word is read; else `LegSlots`. So a generation slot (and the
/// letters typed on it) can only be the one the model gives the particle.
///
/// Each slot is compared as a whole record (space, group and label: the model's [`NetModel::slot_info`]), so a forged
/// `group` or `rep` that a later reader (`slot_label`) trusts is `LegSlots` too; and the class legs are numbered by
/// their position (`leg == k + 1` for `legs[k]`), else `LegNumber`.
fn record_words(net: &NetModel, v: &Value) -> Result<FlavourCtx, KeyError> {
    let h = &v["header"];
    let class = h["class"].as_str().unwrap_or("?");
    let legs: Vec<ClassLeg> = h["legs"]
        .as_array()
        .ok_or_else(|| KeyError::Record("MalformedClassRecord: the header has no list of legs".into()))?
        .iter()
        .enumerate()
        .map(|(k, l)| ClassLeg::read(l, "record", &format!("class_record.header.legs[{k}]")))
        .collect::<Result<_, _>>()
        .map_err(|e| KeyError::Record(format!("MalformedClassRecord: {e}")))?;
    // the model's own map from its particles to the port's fields (`extensions.hepkit_renorm.reverse_map.particles`),
    // inverted: the class leg names a FIELD; its particle is the one the model maps to it, uniquely
    let mut particle_of: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (name, entry) in net.value["extensions"]["hepkit_renorm"]["reverse_map"]["particles"]
        .as_object()
        .into_iter()
        .flatten()
    {
        if let Some(field) = entry["field"].as_str() {
            particle_of.entry(field.to_owned()).or_default().push(name.clone());
        }
    }
    for (k, l) in legs.iter().enumerate() {
        if u64::from(l.leg) != k as u64 + 1 {
            return Err(KeyError::Record(format!(
                "LegNumber: class {class}: header.legs[{k}] ({}) has leg number {}, its position is {}",
                l.particle,
                l.leg,
                k + 1
            )));
        }
        let declared = match particle_of.get(&l.particle).map(Vec::as_slice) {
            Some([one]) => net.vm.particles.get(one),
            _ => None,
        }
        .ok_or_else(|| {
            KeyError::Record(format!(
                "LegSlots: class {class} leg {}: the field {:?} is not the field of exactly one particle of the model ({:?})",
                l.leg,
                l.particle,
                particle_of.get(&l.particle)
            ))
        })?;
        let claimed: Vec<&str> = l.slots.iter().map(|s| s.space.as_str()).collect();
        let model: Vec<&str> = declared.slots.iter().map(String::as_str).collect();
        if claimed != model {
            return Err(KeyError::Record(format!(
                "LegSlots: class {class} leg {} ({}): the record claims the slot spaces {claimed:?}, the model declares {model:?}",
                l.leg, l.particle
            )));
        }
        // the whole slot record: the group and label as the model declares them for each space
        for (s, space) in l.slots.iter().zip(&declared.slots) {
            let want = net.slot_info(space);
            if *s != want {
                return Err(KeyError::Record(format!(
                    "LegSlots: class {class} leg {} ({}): the record claims the slot {:?} (group {:?}, rep {:?}), the model declares group {:?}, rep {:?}",
                    l.leg, l.particle, s.space, s.group, s.rep, want.group, want.rep
                )));
            }
        }
    }
    FlavourCtx::new(net, &legs, class)
        .map_err(|e| KeyError::Record(format!("{}: class {class}: {}", e.name, e.detail)))?
        .ok_or_else(|| KeyError::Record(format!("FlavourFactor: class {class}: the model has no flavour group")))
}

/// The plant [`ReaderPlant::SwapTraces`] on a factor.
fn swap_traces(mut f: crate::flavour_words::FlavourFactor) -> Result<crate::flavour_words::FlavourFactor, KeyError> {
    for t in &mut f.structure.traces {
        let names: std::collections::BTreeSet<&str> = t.iter().map(|l| l.name.as_str()).collect();
        let to = match names.into_iter().collect::<Vec<_>>().as_slice() {
            ["y_d"] => "y_e",
            ["y_e"] => "y_d",
            _ => continue,
        };
        for l in t.iter_mut() {
            l.name = to.to_owned();
        }
    }
    f.canonical()
        .map_err(|e| KeyError::Record(format!("the plant: {e}")))
}

/// THE class rule ([`crate::constants::ClassAdmission`]) on one translated value `value` of the class key `key`: its
/// channels ([`crate::constants::split_linear`]), each other than the rational one admitted at the key under the class
/// data's order, scheme (the header's form: a direct stamp, else tagged; the form is total on D, so no class record
/// leaves its scheme unstated) and the class's ghost number. A value without a declared constant is not split. The
/// native check ([`crate::constants::check_native`]: no float, no foreign constant, no unknown store scalar) runs
/// FIRST on every translated value, constant or not (a coupling bound to a foreign constant or a float enters only by
/// the substitution, after the raw scan), as the component route's translated check does. With `graph_loops` `Some(L)`
/// (the reader of ONE graph's data) every channel is admitted by THE raw rule at the graph's own `L` instead.
fn class_key_check(
    model: &Model,
    class: &[String],
    (order, graph_loops): (u32, Option<u32>),
    form: DataForm,
    value: &Atom,
    (r, k): (i32, i32),
) -> Result<(), String> {
    crate::constants::check_native(value, &format!("class key ({r}, {k})")).map_err(|e| e.to_string())?;
    if crate::constants::in_store(value).is_empty() {
        return Ok(());
    }
    let n = crate::matching::ghost_number(model, class).map_err(|e| e.to_string())?;
    let ghost = u64::try_from(n)
        .ok()
        .and_then(crate::constants::Ghost::of_number)
        .ok_or_else(|| format!("ghost number {n}, outside THE class rule (refused)"))?;
    let scheme = match form {
        DataForm::Tagged => crate::constants::Scheme::Tagged,
        DataForm::Direct { .. } => crate::constants::Scheme::Direct,
    };
    let channels = crate::constants::split_linear(value).map_err(|e| e.to_string())?;
    // The data of ONE graph by THE raw rule at its own loop count
    if let Some(loops) = graph_loops {
        let admitted = match (u32::try_from(r), u32::try_from(k)) {
            (Ok(ru), Ok(ku)) => crate::constants::admitted_in_key(scheme, ghost, loops, ru, ku),
            _ => std::collections::BTreeSet::new(),
        };
        for name in channels.keys().filter(|n| n.as_str() != crate::constants::RATIONAL) {
            if !admitted.iter().any(|d| d.name == name.as_str()) {
                return Err(match (u32::try_from(r), u32::try_from(k)) {
                    (Ok(ru), Ok(ku)) => crate::constants::ConstantError::NotAdmittedAtKey {
                        name: name.clone(),
                        scheme,
                        ghost,
                        loops,
                        r: ru,
                        k: ku,
                    }
                    .to_string(),
                    _ => format!(
                        "the constant {name} at the key ({r}, {k}) of one graph: a negative coordinate admits nothing (refused)"
                    ),
                });
            }
        }
        return Ok(());
    }
    let adm = crate::constants::ClassAdmission { order, scheme, ghost };
    for name in channels.keys() {
        if name != crate::constants::RATIONAL {
            adm.admit(name, r, k).map_err(|e| e.to_string())?;
        }
    }
    Ok(())
}

impl ReadRecord {
    /// The form of the record's data (its header's direct stamp, else tagged).
    fn form(&self) -> DataForm {
        self.rec.header.form()
    }
}

/// The class records of a run, read for the port (module docs).
pub struct ClassRecordSource<'m> {
    model: &'m Model,
    couplings: ForestCouplings,
    native: (String, usize),
    /// FeynKit's `Model::fingerprint()` (the DOTs' and the class header's `model_fingerprint`).
    model_sha256: String,
    /// sha256 of the model file's bytes (the class header's `model_file_sha256`).
    model_file_sha256: String,
    index_model_sha256: String,
    /// Class fields (class leg order) -> its record and the sha256 of its bytes as read: ONE entry, written only into a
    /// vacant slot (a second record of the class is refused and leaves the first untouched).
    records: BTreeMap<Vec<String>, ReadRecord>,
    /// The declared groups of the block (name -> SU(n) dimension `n`).
    declared: BTreeMap<String, usize>,
    /// The evanescent tag the model file declares (the stray-tag guard of direct records).
    tag: Option<String>,
    /// The flavour reading of a model with a flavour group (module docs, "Flavour"); `None` without one.
    flavour: Option<NgReading>,
    /// `Some(L)` for the reader of ONE graph's data ([`Self::for_one_graph`]): its translated values are admitted
    /// by THE raw rule at the graph's own loop count `L` (never the class order); `None` for a class record (THE
    /// class rule of its order).
    graph_loops: Option<u32>,
}

/// What gives the key text of a class: per key `(r, k)` the port atom of its sum on the class legs, and the order
/// ([`ClassRecordSource::class_atoms`]). A step that reads two campaigns gives the atoms of the summed records.
pub trait KeyAtoms {
    /// The atoms of `class`.
    ///
    /// # Errors
    ///
    /// As [`ClassRecordSource::class_atoms`].
    fn key_atoms(&self, class: &[String], legs: &[Leg]) -> Result<(u32, BTreeMap<(i32, i32), Atom>), KeyError>;
}

impl KeyAtoms for ClassRecordSource<'_> {
    fn key_atoms(&self, class: &[String], legs: &[Leg]) -> Result<(u32, BTreeMap<(i32, i32), Atom>), KeyError> {
        self.class_atoms(class, legs)
    }
}

/// What the translation does with a declared constant in a value of a class record.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Constants {
    /// Admitted or refused by the class rule at its key.
    ByClassRule,
    /// Refused wherever it stands: the sum of two campaigns has no channel for it yet.
    Refused,
}

impl<'m> ClassRecordSource<'m> {
    /// The source for the model file `model_text` (format 2 with the block) of the port model `model`.
    /// The native factor is the port's non-abelian factor the block does not declare (none: no group slot
    /// may occur in a value).
    ///
    /// # Errors
    ///
    /// A model without the block (`StampedRecordWithoutIndexModel`: a class record has no meaning there),
    /// the couplings of the model file, more than one native factor.
    pub fn new(model: &'m Model, model_text: &str) -> Result<Self, KeyError> {
        let v: Value = serde_json::from_str(model_text)
            .map_err(|e| KeyError::Record(format!("model file: {e}")))?;
        let index_model_sha256 = crate::index_model::model_fingerprint(&v).ok_or_else(|| {
            KeyError::Record(
                "StampedRecordWithoutIndexModel: class records are read only for a model with the index-model block"
                    .into(),
            )
        })?;
        let block = crate::index_model::IndexModel::from_model(&v)
            .map_err(|e| KeyError::Record(format!("the index-model block: {e}")))?
            .ok_or_else(|| KeyError::Record("no index-model block".into()))?;
        // a model with a flavour group: read with a port model of symbolic multiplicity, whose name is the one
        // dimension symbol of the flavour spaces (module docs, "Flavour")
        let flavour = if crate::networks::flavour::block_has_flavour(&block) {
            let crate::spec::Multiplicity::Symbol(multiplicity) = model.multiplicity() else {
                return Err(KeyError::Record(format!(
                    "FlavourFactor: the model file has a flavour group; the port model {} has a numeric multiplicity (a symbolic one, e.g. sm_ng, reads it)",
                    model.name()
                )));
            };
            let net = NetModel::from_text(model_text)
                .map_err(|e| KeyError::Record(format!("{}: the model file: {}", e.name, e.detail)))?;
            let alphabet = crate::networks::flavour::alphabet(&net)
                .map_err(|e| KeyError::Record(format!("{}: the model file: {}", e.name, e.detail)))?
                .ok_or_else(|| KeyError::Record("FlavourFactor: no alphabet".into()))?;
            let symbols = alphabet.dimension_symbols();
            if symbols.len() != 1 || !symbols.contains(multiplicity) {
                return Err(KeyError::Record(format!(
                    "UnboundDimension: the flavour spaces' dimension symbols {symbols:?}, the port model's multiplicity {multiplicity}"
                )));
            }
            Some(NgReading {
                net: std::sync::Arc::new(net),
                multiplicity: multiplicity.clone(),
                plant: ReaderPlant::None,
            })
        } else {
            None
        };
        let declared: BTreeMap<String, usize> = block
            .groups
            .iter()
            .flatten()
            .filter_map(|g| group_n(g).map(|n| (g.name.clone(), n)))
            .collect();
        let natives: Vec<(String, usize)> = model
            .group()
            .factors()
            .iter()
            .filter(|f| !f.is_abelian() && !declared.contains_key(f.name()))
            .map(|f| (f.name().to_owned(), f.n()))
            .collect();
        let native = match natives.as_slice() {
            [] => (NO_NATIVE.to_owned(), 1),
            [one] => one.clone(),
            many => {
                return Err(KeyError::Record(format!(
                    "{} native factors {many:?}: the reader takes one",
                    many.len()
                )));
            }
        };
        Ok(Self {
            model,
            couplings: ForestCouplings::from_model_json(model_text, model)?,
            native,
            model_sha256: feynkit_model::Model::from_json(model_text)
                .map_err(|e| {
                    KeyError::Record(format!("model file: FeynKit does not load it: {e}"))
                })?
                .fingerprint()
                .to_string(),
            index_model_sha256,
            model_file_sha256: crate::group_graphs::sha256_hex(model_text.as_bytes()),
            records: BTreeMap::new(),
            declared,
            tag: crate::direct::declared_tag(model_text),
            flavour,
            graph_loops: None,
        })
    }

    pub fn with_plant(mut self, plant: ReaderPlant) -> Self {
        self.set_plant(plant);
        self
    }

    /// [`Self::with_plant`] in place.
    pub fn set_plant(&mut self, plant: ReaderPlant) {
        if let Some(ng) = &mut self.flavour {
            ng.plant = plant;
        }
    }

    /// The class record read for `class` (class leg order), for the decoding check ([`super::ng_decode`]: its
    /// witness is assembled from the record's written values, basis and words).
    pub fn record(&self, class: &[String]) -> Option<&ClassRecord> {
        self.records.get(class).map(|r| &r.rec)
    }

    /// A value of the record of `class`, already in the units of the order, translated into the port's vocabulary on
    /// the sample legs `legs` (the reader's translation `to_package` with its couplings and native factor, on the
    /// record's class legs): the decoding check's witness uses it for the value vocabulary only and assembles
    /// everything else itself.
    ///
    /// # Errors
    ///
    /// A class without a record; the translation's refusals.
    pub fn to_port(&self, class: &[String], legs: &[Leg], value: &Atom) -> Result<Atom, KeyError> {
        let read = self.records.get(class).ok_or_else(|| KeyError::Incomplete {
            class: class.join(" "),
            reason: "no class record (in this leg order)".into(),
        })?;
        let fl = forest_legs(&read.rec.header.legs)?;
        to_package(value, legs, &fl, &self.couplings, (&self.native.0, self.native.1))
    }

    /// The port model.
    pub fn model(&self) -> &Model {
        self.model
    }

    /// The multiplicity's name for a model with a flavour group (`None` without one).
    pub fn multiplicity(&self) -> Option<&str> {
        self.flavour.as_ref().map(|ng| ng.multiplicity.as_str())
    }

    /// The flavour reading of the record of `class` (its alphabet and its start and end labels), for a model with a
    /// flavour group.
    pub fn flavour_reading(&self, class: &[String]) -> Option<&FlavourCtx> {
        self.records.get(class).and_then(|r| r.words.as_ref())
    }

    /// Reads one `class_record.json` (the strict reader [`ClassRecord::read_any`]: the tagged form exactly as
    /// [`ClassRecord::read`], or the direct form with its stamp, [`crate::direct`]) and admits it for this model.
    /// The records of one source are of ONE form: a record whose form differs from those read before is refused
    /// (`MixedKeyForms`, `DirectOptionMix`, `CertificateMix` across classes of one run are refused alike: one
    /// run, one form and one option; the certificate is the class's own, so two certificates may differ between
    /// classes: ghost number 0 `not_requested`, ghost number 1 `complete`).
    ///
    /// # Errors
    ///
    /// `PartialClassRecord` (a direct sum over one chunk); the strict reader's refusal; `ForeignModel`,
    /// `ForeignIndexModel`; a class read twice; an unbound dimension symbol (`UnboundDimension`); a record of another
    /// form or option than those read before.
    pub fn add(&mut self, text: &str) -> Result<Vec<String>, KeyError> {
        // a malformed record (not JSON, truncated, a field missing or of another type) is refused BY NAME; a class
        // whose every key is zero (no key) is a legitimate record: it reads as an all-zero class
        let v: Value = serde_json::from_str(text)
            .map_err(|e| KeyError::Record(format!("MalformedClassRecord: not JSON: {e}")))?;
        // a direct sum over one chunk (`--chunk`) is never a class record: refused by name
        if let Some(refusal) = crate::networks::formats::partial_class_record(&v) {
            return Err(KeyError::Record(refusal));
        }
        // the form of the loaded model: schema /1 without a flavour group; with one, /2 with every value's flavour
        // text admitted for the class by the flavour reading of the record's class legs
        let words = match &self.flavour {
            None => None,
            Some(ng) => Some(record_words(&ng.net, &v)?),
        };
        // at most one open chain per class (MORE THAN ONE start leg refused), decided on the record's class
        // legs before anything else is read
        if let Some(c) = &words
            && c.starts.len() > 1
        {
            return Err(KeyError::Record(format!(
                "StartLegs: class {}: {} start legs (legs {:?}); the reader takes at most one open chain per class",
                v["header"]["class"].as_str().unwrap_or("?"),
                c.starts.len(),
                c.starts.iter().map(|(o, _)| o.leg).collect::<Vec<_>>()
            )));
        }
        let form = match &words {
            None => ValueForm::Plain,
            Some(c) => ValueForm::Flavoured(c),
        };
        let rec = ClassRecord::read_any(&v, form)
            .map_err(|e| KeyError::Record(format!("MalformedClassRecord: {e}")))?;
        let h = &rec.header;
        if let Some(first) = self.records.values().next() {
            crate::direct::same_run(first.form(), h.form())
                .map_err(|e| KeyError::Record(format!("class {}: {e}", h.class)))?;
        }
        header_admission(
            h,
            &self.model_sha256,
            &self.model_file_sha256,
            &self.index_model_sha256,
        )
        .map_err(KeyError::Record)?;
        heads_agree(&h.heads, &self.declared, &rec.basis.elements)
            .map_err(|e| KeyError::Record(format!("HeadsDisagree: class {}: {e}", h.class)))?;
        for k in &rec.keys {
            for iv in &k.by_invariant {
                let bound = |s: &String| self.flavour.as_ref().is_some_and(|ng| *s == ng.multiplicity);
                if !iv.dimension_factor.keys().all(bound) {
                    return Err(KeyError::Record(format!(
                        "UnboundDimension: class {} key ({}, {}) j {}: {:?}",
                        h.class, k.r, k.k, iv.j, iv.dimension_factor
                    )));
                }
            }
        }
        let fields: Vec<String> = h.legs.iter().map(|l| l.particle.clone()).collect();
        // a direct record's certificate belongs to its class's ghost number
        if h.direct.is_some() {
            let form = h.form();
            let ghost = crate::matching::ghost_number(self.model, &fields)
                .map_err(|e| KeyError::Record(format!("class {}: ghost number: {e}", h.class)))?;
            crate::direct::admit_certificate(form, ghost)
                .map_err(|e| KeyError::Record(format!("class {}: {e}", h.class)))?;
        }
        // only into a vacant slot: a second record of the class is refused and changes nothing
        match self.records.entry(fields.clone()) {
            std::collections::btree_map::Entry::Occupied(_) => {
                Err(KeyError::Record(format!("class {fields:?} read twice")))
            }
            std::collections::btree_map::Entry::Vacant(slot) => {
                slot.insert(ReadRecord {
                    sha256: crate::group_graphs::sha256_hex(text.as_bytes()),
                    rec,
                    words,
                });
                Ok(fields)
            }
        }
    }

    /// A copy of this reader for the same model with NO record read (one parsed model serves the one-graph
    /// records of a class, each read by its own copy; [`Self::new`] parses the model file each time).
    #[must_use]
    pub fn without_records(&self) -> Self {
        Self {
            model: self.model,
            couplings: self.couplings.clone(),
            native: self.native.clone(),
            model_sha256: self.model_sha256.clone(),
            model_file_sha256: self.model_file_sha256.clone(),
            index_model_sha256: self.index_model_sha256.clone(),
            records: BTreeMap::new(),
            declared: self.declared.clone(),
            tag: self.tag.clone(),
            // The flavour reading is the MODEL's (as `tag`), not a record's: copied
            flavour: self.flavour.clone(),
            graph_loops: None,
        }
    }

    /// [`Self::without_records`] for the data of ONE graph of `loops` loops (the one-graph sources of the
    /// qualification, `direct_qual::bind_graphs`): every translated value is admitted by THE raw rule
    /// ([`crate::constants::admitted_in_key`]) under the graph's own loop count, the scheme of the record's form and
    /// the class's ghost number (the header's certificate is the graph's own and is checked against it), never by the
    /// class rule of the record's order.
    #[must_use]
    pub fn for_one_graph(&self, loops: u32) -> Self {
        let mut one = self.without_records();
        one.graph_loops = Some(loops);
        one
    }

    /// The classes read (class leg order).
    pub fn classes(&self) -> Vec<Vec<String>> {
        self.records.keys().cloned().collect()
    }

    /// The form of the data of `class` (its header's stamp; tagged for a class without a record).
    pub fn class_form(&self, class: &[String]) -> DataForm {
        self.records.get(class).map(ReadRecord::form).unwrap_or_default()
    }

    /// The run's form: tagged, or direct with the run's one option (the certificate of the result is that of the
    /// first record: certificates are per class). Every record was admitted against the first one ([`Self::add`]).
    pub fn run_form(&self) -> DataForm {
        self.records.values().next().map(ReadRecord::form).unwrap_or_default()
    }

    /// The record of `class` (class leg order) as the run names it (its header's class id) and the sha256 of the
    /// bytes it was read from (one entry with the record: they never disagree).
    pub fn record_identity(&self, class: &[String]) -> Option<(&str, &str)> {
        let r = self.records.get(class)?;
        Some((r.rec.header.class.as_str(), r.sha256.as_str()))
    }

    /// The header of the class record read for `class` (class leg order).
    pub fn header(&self, class: &[String]) -> Option<&crate::networks::formats::ClassHeader> {
        self.records.get(class).map(|r| &r.rec.header)
    }

    /// The number of graphs the class record of `class` lists.
    pub fn graph_count(&self, class: &[String]) -> Option<usize> {
        self.records.get(class).map(|r| r.rec.graphs.len())
    }

    /// The port atoms of a class on the class legs `legs` (the samples' legs, class leg order): per key
    /// `(r, k)`, `sum_j value_j B_j` in the units of the order (module docs), and the order.
    ///
    /// # Errors
    ///
    /// A class without a record, asked in another leg order; the translation's refusals.
    pub fn class_atoms(
        &self,
        class: &[String],
        legs: &[Leg],
    ) -> Result<(u32, BTreeMap<(i32, i32), Atom>), KeyError> {
        let (order, by_j) = self.class_atoms_by_invariant(class, legs)?;
        let mut out: BTreeMap<(i32, i32), Atom> = BTreeMap::new();
        for (key, per) in by_j {
            let sum = out.entry(key).or_insert(Atom::Zero);
            for a in per.into_values() {
                *sum += a;
            }
        }
        Ok((
            order,
            out.into_iter().map(|(k, a)| (k, a.expand())).collect(),
        ))
    }

    /// [`Self::class_atoms`] per invariant: per key `(r, k)` and invariant `j`, `value_j B_j` (not expanded); the sum
    /// over `j` is the key's atom.
    ///
    /// # Errors
    ///
    /// As [`Self::class_atoms`].
    pub fn class_atoms_by_invariant(
        &self,
        class: &[String],
        legs: &[Leg],
    ) -> Result<(u32, BTreeMap<(i32, i32), BTreeMap<usize, Atom>>), KeyError> {
        self.by_invariant(class, legs, Constants::ByClassRule)
    }

    /// [`Self::class_atoms_by_invariant`], with what is done with a declared constant in a value.
    fn by_invariant(
        &self,
        class: &[String],
        legs: &[Leg],
        constants: Constants,
    ) -> Result<(u32, BTreeMap<(i32, i32), BTreeMap<usize, Atom>>), KeyError> {
        let read = self.records.get(class).ok_or_else(|| KeyError::Incomplete {
            class: class.join(" "),
            reason: "no class record (in this leg order)".into(),
        })?;
        let rec = &read.rec;
        let fields: Vec<String> = legs.iter().map(|l| l.field.clone()).collect();
        if fields != class {
            return Err(KeyError::Record(format!(
                "class {class:?} asked on legs of {fields:?}"
            )));
        }
        let fl = forest_legs(&rec.header.legs)?;
        let order = rec.header.order;
        let form = rec.header.form();
        let mut basis: HashMap<usize, Atom> = HashMap::new();
        for e in &rec.basis.elements {
            basis.insert(
                e.j,
                basis_atom(e, legs, &rec.header.legs, &self.declared, &self.native.0)?,
            );
        }
        let mut out: BTreeMap<(i32, i32), BTreeMap<usize, Atom>> = BTreeMap::new();
        for key in &rec.keys {
            for iv in &key.by_invariant {
                let b = basis.get(&iv.j).ok_or_else(|| {
                    tr(format!(
                        "key ({}, {}): j {} is not in the basis",
                        key.r, key.k, iv.j
                    ))
                })?;
                if self.native.0 == NO_NATIVE && (iv.value.contains("::coad(") || iv.value.contains("::cof(")) {
                    return Err(KeyError::Record(format!(
                        "GroupSlotInValue: class {} key ({}, {}) j {}: a group slot in a value although every group is declared",
                        rec.header.class, key.r, key.k, iv.j
                    )));
                }
                let keys = BTreeMap::from([(format!("{},{}", key.r, key.k), iv.value.clone())]);
                // the invariant's flavour factor (a model with a flavour group; module docs, "Flavour")
                let fa = match &self.flavour {
                    None => None,
                    Some(_) => Some(self.flavour_atom(read, iv, legs)?.1),
                };
                for ((r, k), value) in package_keys_in(
                    &keys,
                    order,
                    order,
                    &rec.header.loop_ratio,
                    false,
                    false,
                    form,
                    self.tag.as_deref(),
                )? {
                    let p = to_package(
                        &value,
                        legs,
                        &fl,
                        &self.couplings,
                        (&self.native.0, self.native.1),
                    )
                    .map_err(|e| {
                        KeyError::Record(format!(
                            "{} key ({r},{k}) j {}: {e}",
                            rec.header.class, iv.j
                        ))
                    })?;
                    // THE class rule per key after the translation: every channel other than the rational one
                    // admitted at the class key by the class's order, scheme (the header's form) and ghost number,
                    // else NotAdmittedAtClassKey
                    class_key_check(self.model, class, (order, self.graph_loops), form, &p, (r, k)).map_err(|e| {
                        KeyError::Record(format!(
                            "{} key ({r},{k}) j {}: {e}",
                            rec.header.class, iv.j
                        ))
                    })?;
                    // before the sum over the flavour words, in which the constants of two values could cancel
                    if constants == Constants::Refused
                        && let Some(constant) = crate::constants::in_store(&p).first()
                    {
                        return Err(KeyError::Record(format!(
                            "ConstantChannelClosingOwed: class {}, key ({r}, {k}), j {}: a value has the constant {}, and \
                             the sum of two campaigns has no channel for it yet (never added without it; refused)",
                            class.join(" "),
                            iv.j,
                            constant.name
                        )));
                    }
                    let term = match &fa {
                        None => p * b,
                        Some(_) if self.flavour.as_ref().is_some_and(|ng| ng.plant == ReaderPlant::EraseAssembled) => {
                            Atom::Zero
                        }
                        Some(f)
                            if self
                                .flavour
                                .as_ref()
                                .is_some_and(|ng| ng.plant == ReaderPlant::ScaleByStandardPair) =>
                        {
                            let pair: u64 = crate::exact::decision_fields()
                                .iter()
                                .filter(|x| x.role == crate::exact::FieldRole::Standard)
                                .map(|x| x.field.p())
                                .product();
                            let off = Atom::num(1) + Atom::num(i64::try_from(pair).expect("p1 p2 < 2^63"));
                            p * b * f * off
                        }
                        Some(f) => p * b * f,
                    };
                    if fa.is_some() {
                        // a model with a flavour group (the N_g line): the values of one (r, k, j) of distinct
                        // flavour words are the terms of the sum over flavour, each times its own flavour factor
                        // (the reader refused a repeated (j, dimension_factor, flavour) already)
                        *out.entry((r, k))
                            .or_default()
                            .entry(iv.j)
                            .or_insert(Atom::Zero) += term;
                        continue;
                    }
                    // one value per (r, k, j): a slot is filled once, an occupied one is refused by name, never added
                    // to (the reader refuses repeats, this guards the consumer itself)
                    match out.entry((r, k)).or_default().entry(iv.j) {
                        std::collections::btree_map::Entry::Vacant(slot) => {
                            slot.insert(term);
                        }
                        std::collections::btree_map::Entry::Occupied(_) => {
                            return Err(KeyError::Record(format!(
                                "duplicate_key: class {} key ({r},{k}) j {}: the slot is filled already (one value per key and invariant; refused)",
                                rec.header.class, iv.j
                            )));
                        }
                    }
                }
            }
        }
        Ok((order, out))
    }

    /// The flavour factor of one invariant of a read record on the sample legs `legs` (module docs, "Flavour"):
    /// the flavour labels of the start and end legs (starts, then ends) and the port atom `N_g^k F_word`.
    fn flavour_atom(
        &self,
        read: &ReadRecord,
        iv: &InvariantValue,
        legs: &[Leg],
    ) -> Result<(Vec<Atom>, Atom), KeyError> {
        let class = read.rec.header.class.as_str();
        let ng = self
            .flavour
            .as_ref()
            .ok_or_else(|| KeyError::Record(format!("FlavourFactor: class {class}: the model has no flavour group")))?;
        let words = read
            .words
            .as_ref()
            .ok_or_else(|| KeyError::Record(format!("FlavourFactor: class {class}: no flavour reading")))?;
        let text = iv
            .flavour
            .as_deref()
            .ok_or_else(|| KeyError::Record(format!("FlavourFactor: class {class} j {}: no flavour text", iv.j)))?;
        // the ONE parser of flavour texts and the class's admission (the strict read admitted it already; read again
        // here)
        let mut f = words
            .admit_text(text)
            .map_err(|e| KeyError::Record(format!("{}: class {class} j {}: {}", e.name, iv.j, e.detail)))?;
        if ng.plant == ReaderPlant::SwapTraces {
            f = swap_traces(f)?;
        }
        // the port's start and end legs (the roles of the legs' fields in the port model) and their flavour labels
        let (mut starts, mut ends, mut start_legs, mut end_legs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (n, l) in legs.iter().enumerate() {
            let Some(role) = crate::flavour::flavour_role(self.model, &l.field) else {
                continue;
            };
            let label = l
                .labels
                .last()
                .filter(|a| label_kind(a.as_view()) == Some(LabelKind::Flavour))
                .ok_or_else(|| tr(format!("class {class}: leg {} ({}) has no flavour label", n + 1, l.field)))?
                .clone();
            match role {
                crate::flavour::Role::Start => {
                    starts.push(label);
                    start_legs.push(n as u32 + 1);
                }
                crate::flavour::Role::End => {
                    ends.push(label);
                    end_legs.push(n as u32 + 1);
                }
            }
        }
        let rec_starts: Vec<u32> = words.starts.iter().map(|(o, _)| o.leg).collect();
        let rec_ends: Vec<u32> = words.ends.iter().map(|(o, _)| o.leg).collect();
        if rec_starts != start_legs || rec_ends != end_legs {
            return Err(KeyError::Record(format!(
                "ChainEnds: class {class} j {} {text:?}: the record's chains run from legs {rec_starts:?} to legs {rec_ends:?}; the class's start legs are {start_legs:?}, its end legs {end_legs:?}",
                iv.j
            )));
        }
        // the powers of the multiplicity: the text's and the dimension factor's
        let mut power = 0u32;
        for (s, k) in f.powers.iter().chain(iv.dimension_factor.iter()) {
            if *s != ng.multiplicity {
                return Err(KeyError::Record(format!(
                    "UnboundDimension: class {class} j {}: {s} is not the multiplicity {}",
                    iv.j, ng.multiplicity
                )));
            }
            power = power
                .checked_add(*k)
                .ok_or_else(|| KeyError::Record(format!("UnboundDimension: class {class} j {}: a power beyond u32", iv.j)))?;
        }
        let mut atom = crate::bases::flavour_expression(self.model, &f.structure, &starts, &ends)
            .map_err(|e| tr(format!("class {class} j {}: {e}", iv.j)))?;
        let n_g = Atom::var(
            crate::functional::parameter(self.model, &ng.multiplicity)
                .map_err(|e| tr(format!("class {class}: {e}")))?,
        );
        for _ in 0..power {
            atom = &atom * &n_g;
        }
        let mut open = starts;
        open.extend(ends);
        Ok((open, atom))
    }

    /// Every invariant of the record of `class` (class leg order) with its decoded flavour factor on the sample legs
    /// `legs` ([`DecodedFlavour`]), for the decoding check ([`super::ng_decode`]): a model with a flavour group only.
    ///
    /// # Errors
    ///
    /// A class without a record, asked on other legs; the decoding's refusals (module docs, "Flavour").
    pub fn decoded_flavours(&self, class: &[String], legs: &[Leg]) -> Result<Vec<DecodedFlavour>, KeyError> {
        let read = self.records.get(class).ok_or_else(|| KeyError::Incomplete {
            class: class.join(" "),
            reason: "no class record (in this leg order)".into(),
        })?;
        let fields: Vec<String> = legs.iter().map(|l| l.field.clone()).collect();
        if fields != class {
            return Err(KeyError::Record(format!("class {class:?} asked on legs of {fields:?}")));
        }
        let mut out = Vec::new();
        for key in &read.rec.keys {
            for iv in &key.by_invariant {
                let (open, atom) = self.flavour_atom(read, iv, legs)?;
                out.push(DecodedFlavour {
                    r: key.r,
                    k: key.k,
                    j: iv.j,
                    text: iv.flavour.clone().unwrap_or_default(),
                    dimension_factor: iv.dimension_factor.clone(),
                    open,
                    atom,
                });
            }
        }
        Ok(out)
    }

    fn prepare(
        &self,
        class: &[String],
        legs: &[Leg],
        names: &[String],
    ) -> Result<Prepared, KeyError> {
        let (order, atoms) = self.class_atoms(class, legs)?;
        let mut keys: TupleKeys = BTreeMap::new();
        for ((r, k), a) in atoms {
            let slot = keys.entry((r, k)).or_default();
            for (e, x) in by_monomials(&a, self.model, names, order)? {
                *slot.entry(e).or_insert(Atom::Zero) += x;
            }
        }
        let keys = keys
            .into_iter()
            .map(|(k, m)| (k, m.into_iter().map(|(e, a)| (e, a.expand())).collect()))
            .collect();
        let graphs = self.records.get(class).map_or(0, |r| r.rec.graphs.len());
        Ok(Prepared {
            tuples: vec![(vec![Vec::new(); legs.len()], keys)],
            graphs,
            order,
            form: self.class_form(class),
        })
    }
}

/// The outcome of comparing a class record's values with other values on the same samples
/// ([`ClassRecordSource::compare_with`]): never the values themselves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ValueComparison {
    /// The record's values equal the other values.
    pub equal: bool,
    /// The record's values are zero.
    pub zero: bool,
    /// The number of monomials of the record's values.
    pub monomials: usize,
}

// The reader is NO fit data by itself: it does not implement `LaurentSource` and exports no values. Class records
// reach the fits only as `mu_ladder::binding::BoundRecords`, which only the admission makes
// (`VerifiedBinding::bind_records`, from the bytes it admitted); a comparison of record sets gets its OUTCOME
// (`compare_with`, the cross-validation command `feynkit-group-graphs same-records`).
impl ClassRecordSource<'_> {
    /// The class's parametric Laurent data on `samples`, for the fit data of the bound records (crate only).
    pub(crate) fn laurent_of(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
    ) -> Result<ParametricLaurent, MatchingError> {
        let prepared = self
            .prepare(class, samples.legs(), names)
            .map_err(|e| refused(class, e))?;
        evaluate_prepared(class, &prepared, fp, samples)
    }

    /// The class's values on `samples` COMPARED with `other` (values of another source on the same samples): the
    /// outcome only (equal, zero, the number of monomials), for the cross-validation of record sets; the values stay
    /// inside.
    ///
    /// # Errors
    ///
    /// As the reader's translation and evaluation.
    pub fn compare_with(
        &self,
        class: &[String],
        fp: &Fingerprinter,
        names: &[String],
        samples: &Samples,
        other: &ParametricLaurent,
    ) -> Result<ValueComparison, MatchingError> {
        let mine = self.laurent_of(class, fp, names, samples)?;
        // the channel maps decide equality and zero of the values only where the channels of both are proven
        // independent over the rationals (crate::constants::verdict, the support test): otherwise refused by name,
        // never reported as distinct or non-zero values
        let support: std::collections::BTreeSet<String> = mine
            .nonzero_channels()
            .into_iter()
            .chain(other.nonzero_channels())
            .collect();
        crate::constants::verdict(support.iter().map(|n| (n.as_str(), false))).map_err(|e| {
            refused(
                class,
                KeyError::Record(format!("the comparison of the class values: {e}")),
            )
        })?;
        Ok(ValueComparison {
            equal: &mine == other,
            zero: mine.is_zero(),
            monomials: mine.terms().len(),
        })
    }
}

/// `n` of an `SU(n)` group of the block (`None` for another kind).
fn group_n(g: &crate::index_model::Group) -> Option<usize> {
    if g.kind != crate::index_model::GroupKind::Su || g.native {
        return None;
    }
    g.n.and_then(|n| usize::try_from(n).ok())
}

/// The legs of the class header as the translation reads them: per class leg its record join (half-edge,
/// momentum, edge), the momentum flowing in for an incoming leg and out for an outgoing one.
///
/// # Errors
///
/// A leg without its record join, an unknown state, a leg named twice.
pub fn forest_legs(legs: &[ClassLeg]) -> Result<ForestLegs, KeyError> {
    let mut out = ForestLegs::default();
    for l in legs {
        let j = l
            .record
            .as_ref()
            .ok_or_else(|| KeyError::Record(format!("class leg {}: no record join", l.leg)))?;
        let sign = match l.state.as_str() {
            "incoming" => 1,
            "outgoing" => -1,
            s => {
                return Err(KeyError::Record(format!(
                    "class leg {}: state {s:?}",
                    l.leg
                )));
            }
        };
        let leg = l.leg as usize;
        if out.hedge_leg.insert(j.hedge, leg).is_some()
            || out.edge.insert(j.edge, (leg, sign)).is_some()
        {
            return Err(KeyError::Record(format!(
                "class leg {}: half-edge or edge named twice",
                l.leg
            )));
        }
        out.momentum.insert(j.momentum, (leg, sign));
    }
    Ok(out)
}

/// The label of slot `slot` of class leg `leg` among the sample legs' labels, and its space: the slot's group
/// names the port factor (`declared`: its `n`) and its representation the kind; exactly one label must match
/// (module docs).
///
/// # Errors
///
/// No slot, a slot of no declared group, a representation of no kind, none or several matching labels.
pub fn slot_label(
    legs: &[Leg],
    class_legs: &[ClassLeg],
    declared: &BTreeMap<String, usize>,
    leg: u32,
    slot: u32,
) -> Result<(Atom, Space), KeyError> {
    let cl = class_legs
        .iter()
        .find(|l| l.leg == leg)
        .ok_or_else(|| tr(format!("class leg {leg} not in the header")))?;
    let s = cl
        .slots
        .get(slot as usize)
        .ok_or_else(|| tr(format!("class leg {leg} has no slot {slot}")))?;
    let group = s.group.as_deref().ok_or_else(|| {
        tr(format!(
            "class leg {leg} slot {slot} ({}) is in no group",
            s.space
        ))
    })?;
    let n = *declared.get(group).ok_or_else(|| {
        tr(format!(
            "class leg {leg} slot {slot}: group {group} is not a declared SU(n) group"
        ))
    })?;
    let (kind, space) = match s.rep.as_deref() {
        Some("A") => (
            LabelKind::Adjoint,
            Space::Adjoint {
                factor: group.to_owned(),
                dim: n * n - 1,
            },
        ),
        Some("F" | "Fbar") => (
            LabelKind::Fundamental,
            Space::Fundamental {
                factor: group.to_owned(),
                dim: n,
            },
        ),
        r => {
            return Err(tr(format!(
                "class leg {leg} slot {slot}: representation {r:?}"
            )));
        }
    };
    let l = legs
        .get(leg as usize - 1)
        .ok_or_else(|| tr(format!("no sample leg {leg}")))?;
    let found: Vec<&Atom> = l
        .labels
        .iter()
        .filter(|a| {
            label_kind(a.as_view()) == Some(kind)
                && label_factor(a.as_view()).as_deref() == Some(group)
        })
        .collect();
    match found.as_slice() {
        [a] => Ok(((*a).clone(), space)),
        [] => Err(tr(format!(
            "leg {leg} ({}) has no {kind:?} label of the factor {group} (slot {slot}, {})",
            l.field, s.space
        ))),
        many => Err(tr(format!(
            "leg {leg} ({}) has {} {kind:?} labels of the factor {group}: ambiguous",
            l.field,
            many.len()
        ))),
    }
}

/// The port atom of a basis element on the sample legs (module docs): `sum_terms coef prod_factors head(args)`,
/// open labels by [`slot_label`], each summed label a fresh label of the space its positions give (`T`: adjoint,
/// fundamental, fundamental; `epsf`: fundamental; `delta`: its partner's).
///
/// # Errors
///
/// A head other than `T`, `delta`, `epsf`; a group the block does not declare or the NATIVE factor; a summed
/// label whose space cannot be derived or that is not used exactly twice; [`slot_label`]'s refusals.
pub fn basis_atom(
    e: &BasisElement,
    legs: &[Leg],
    class_legs: &[ClassLeg],
    declared: &BTreeMap<String, usize>,
    native: &str,
) -> Result<Atom, KeyError> {
    let h = heads();
    let mut total = Atom::Zero;
    for term in &e.expression {
        // the space of every summed label, from its positions
        let mut space: BTreeMap<u32, Space> = BTreeMap::new();
        let mut uses: BTreeMap<u32, usize> = BTreeMap::new();
        for f in &term.factors {
            if f.group == native || !declared.contains_key(&f.group) {
                return Err(tr(format!(
                    "basis {}: group {} is not a declared group",
                    e.name, f.group
                )));
            }
            let n = declared[&f.group];
            let adj = Space::Adjoint {
                factor: f.group.clone(),
                dim: n * n - 1,
            };
            let fund = Space::Fundamental {
                factor: f.group.clone(),
                dim: n,
            };
            let pos: Vec<Option<Space>> = match (f.head.as_str(), f.args.len()) {
                ("T", 3) => vec![Some(adj), Some(fund.clone()), Some(fund)],
                ("epsf", k) if k == n => vec![Some(fund); k],
                ("delta", 2) => vec![None, None],
                (hd, k) => {
                    return Err(tr(format!(
                        "basis {}: head {hd} with {k} arguments",
                        e.name
                    )));
                }
            };
            for (a, s) in f.args.iter().zip(pos) {
                if let LabelRef::Sum(m) = a {
                    *uses.entry(*m).or_default() += 1;
                    if let Some(s) = s {
                        space.insert(*m, s);
                    }
                }
            }
        }
        if let Some((m, n)) = uses.iter().find(|(_, n)| **n != 2) {
            return Err(tr(format!(
                "basis {}: summed label {m} used {n} times",
                e.name
            )));
        }
        // deltas: a summed label takes its partner's space (open: the slot's; summed: iterate)
        for _ in 0..=uses.len() {
            for f in term.factors.iter().filter(|f| f.head == "delta") {
                let sp = |a: &LabelRef| -> Result<Option<Space>, KeyError> {
                    match a {
                        LabelRef::Open { leg, slot } => {
                            Ok(Some(slot_label(legs, class_legs, declared, *leg, *slot)?.1))
                        }
                        LabelRef::Sum(m) => Ok(space.get(m).cloned()),
                    }
                };
                let (x, y) = (sp(&f.args[0])?, sp(&f.args[1])?);
                for (a, other) in [(&f.args[0], &y), (&f.args[1], &x)] {
                    if let (LabelRef::Sum(m), Some(s)) = (a, other) {
                        space.entry(*m).or_insert_with(|| s.clone());
                    }
                }
            }
        }
        if let Some(m) = uses.keys().find(|m| !space.contains_key(m)) {
            return Err(tr(format!(
                "basis {}: the space of summed label {m} cannot be derived",
                e.name
            )));
        }
        let fresh_of: BTreeMap<u32, Atom> = space.iter().map(|(m, s)| (*m, fresh(s))).collect();
        let label = |a: &LabelRef| -> Result<Atom, KeyError> {
            match a {
                LabelRef::Open { leg, slot } => {
                    Ok(slot_label(legs, class_legs, declared, *leg, *slot)?.0)
                }
                LabelRef::Sum(m) => Ok(fresh_of[m].clone()),
            }
        };
        let mut t = Atom::num(term.coef.re.clone()) + Atom::num(term.coef.im.clone()) * Atom::i();
        for f in &term.factors {
            let args: Vec<Atom> = f.args.iter().map(label).collect::<Result<_, _>>()?;
            let head = match f.head.as_str() {
                "T" => h.t,
                "delta" => h.delta,
                _ => h.epsf,
            };
            let mut b = symbolica::atom::FunctionBuilder::new(head);
            for a in &args {
                b = b.add_arg(a);
            }
            t *= b.finish();
        }
        total += t;
    }
    Ok(total.expand())
}

/// The class record's `heads` object against the block's declared groups (the join of the port's factor by
/// group name, `heads.groups[]`): every declared SU(n) group has its entry with kind `SU` and the same `n`, and
/// every head a basis element uses (`T`, `delta`, `epsf`) names its declared tensor there.
///
/// # Errors
///
/// A group missing or of another kind or `n`; a head used by the basis without its tensor.
pub fn heads_agree(
    heads: &Value,
    declared: &BTreeMap<String, usize>,
    elements: &[BasisElement],
) -> Result<(), String> {
    let mut by: BTreeMap<String, &Value> = BTreeMap::new();
    for g in heads["groups"]
        .as_array()
        .ok_or("heads.groups is not a list")?
    {
        let name = g["group"].as_str().ok_or("heads.groups[]: no group")?;
        by.insert(name.to_owned(), g);
    }
    for (name, n) in declared {
        let g = by
            .get(name)
            .ok_or_else(|| format!("the declared group {name} has no heads entry"))?;
        if g["kind"] != "SU" || g["n"].as_u64() != u64::try_from(*n).ok() {
            return Err(format!(
                "group {name}: heads say kind {} n {}, the block SU({n})",
                g["kind"], g["n"]
            ));
        }
    }
    for e in elements {
        for t in &e.expression {
            for f in &t.factors {
                let g = by.get(&f.group).ok_or_else(|| {
                    format!("basis {}: group {} has no heads entry", e.name, f.group)
                })?;
                let named = match f.head.as_str() {
                    "T" => g["T"]["tensor"].is_string(),
                    "delta" => g["delta"]["tensor"].is_string(),
                    "epsf" => g["epsf"]
                        .as_array()
                        .is_some_and(|l| l.iter().any(|x| x["tensor"].is_string())),
                    _ => false,
                };
                if !named {
                    return Err(format!(
                        "basis {}: head {} of group {} names no declared tensor",
                        e.name, f.head, f.group
                    ));
                }
            }
        }
    }
    Ok(())
}

/// The class header against the reader's model: its `model_fingerprint` (FeynKit's, the DOTs') and `model_file_sha256`, its index
/// model, and its `loop_ratio` READ from the header (never assumed): equal by value to the ratio the class weight
/// `(-1)^(order - loops)` assumes ([`WEIGHT_LOOP_RATIO`]), `loop_ratio_from` one of `records`, `engine_settings`.
///
/// # Errors
///
/// `ForeignModel`, `ForeignIndexModel`, `LoopRatio`, by name.
pub fn header_admission(
    h: &crate::networks::formats::ClassHeader,
    model_fingerprint: &str,
    model_file_sha256: &str,
    index_model_sha256: &str,
) -> Result<(), String> {
    if h.model_fingerprint != model_fingerprint || h.model_file_sha256 != model_file_sha256 {
        return Err(format!(
            "ForeignModel: class {} of the model {} (file {}), the reader's model is {model_fingerprint} (file {model_file_sha256})",
            h.class, h.model_fingerprint, h.model_file_sha256
        ));
    }
    if h.index_model_sha256 != index_model_sha256 {
        return Err(format!(
            "ForeignIndexModel: class {} of the index model {}, the reader's is {index_model_sha256}",
            h.class, h.index_model_sha256
        ));
    }
    let ratio =
        Atom::parse(&h.loop_ratio, "feynkit_renorm_forest", Default::default()).map_err(|e| {
            format!(
                "LoopRatio: class {}: loop_ratio {:?} does not parse: {e}",
                h.class, h.loop_ratio
            )
        })?;
    if ratio != Atom::num(WEIGHT_LOOP_RATIO) {
        return Err(format!(
            "LoopRatio: class {}: loop_ratio {} (from {}), the class weight (-1)^(order-loops) assumes {WEIGHT_LOOP_RATIO}",
            h.class, h.loop_ratio, h.loop_ratio_from
        ));
    }
    if !["records", "engine_settings"].contains(&h.loop_ratio_from.as_str()) {
        return Err(format!(
            "LoopRatio: class {}: loop_ratio_from {:?}",
            h.class, h.loop_ratio_from
        ));
    }
    Ok(())
}

/// The admission of a class record for the SOLVE of order `order` (beyond [`header_admission`], which the reader
/// applies to every record): the record's order is the solve's (`WrongOrder`: a record of another order is never
/// read into a step), and its row form is named and is the run's (`RowForm`). The key form and the value form are
/// the strict reader's ([`crate::networks::formats::ClassRecord::read`] refuses any other than
/// [`crate::networks::formats::KEY_FORM`], [`crate::networks::formats::VALUE_FORM`]).
///
/// # Errors
///
/// `WrongOrder`, `RowForm`, by name with the class.
pub fn solve_admission(
    h: &crate::networks::formats::ClassHeader,
    order: u32,
    row_form: &str,
) -> Result<(), String> {
    if h.order != order {
        return Err(format!(
            "WrongOrder: class {} is a record of order {}, the step is of order {order} (refused, never read)",
            h.class, h.order
        ));
    }
    match h.row_form.as_deref() {
        Some(f) if f == row_form => Ok(()),
        Some(f) => Err(format!(
            "RowForm: class {} has the row form {f:?}, the run's is {row_form:?} (refused)",
            h.class
        )),
        None => Err(format!(
            "RowForm: class {} names no row form, the run's is {row_form:?} (refused)",
            h.class
        )),
    }
}

#[cfg(test)]
mod join_tests;

#[cfg(test)]
mod one_graph_tests {
    use super::*;

    /// The one-graph sources of the qualification (`direct_qual::bind_graphs`, through
    /// [`ClassRecordSource::for_one_graph`]): a translated value holding zeta(3) at `(0, 1)` of the tagged class `B B`
    /// (ghost number 0) written at order 3 is admitted by the class rule (the class record) and for a graph of 3 loops,
    /// refused for a graph of 1 or 2 loops. In an earlier version the one-graph source read it under the class order:
    /// admitted.
    #[test]
    fn a_one_graph_source_reads_under_the_graphs_own_loops() {
        let model = Model::builtin("sm_one_family").unwrap();
        let class = vec!["B".to_owned(), "B".to_owned()];
        let z = Atom::num(2) * Atom::var(crate::constants::by_name("zeta3").unwrap().store_symbol());
        let check = |graph_loops| class_key_check(&model, &class, (3, graph_loops), DataForm::Tagged, &z, (0, 1));
        assert_eq!(check(None), Ok(()), "the class record of order 3");
        assert_eq!(check(Some(3)), Ok(()), "a graph of 3 loops");
        for loops in [1u32, 2] {
            let e = check(Some(loops)).unwrap_err();
            assert!(
                e.contains(&format!("(r, k) = (0, 1) of a tagged record, ghost number 0, L = {loops}")),
                "a graph of {loops} loops: {e}"
            );
        }
    }
}
