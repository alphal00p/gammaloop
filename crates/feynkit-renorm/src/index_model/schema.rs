//! The types of the block `extensions.hepkit_renorm.index_model`, its strict
//! reader and its deterministic writer.
//!
//! One type per field, reserved fields included. The reader refuses by name an
//! unknown key ANYWHERE in the block, a missing required key, a value of the
//! wrong type, an unknown `format`, a bad name and a network outside the
//! grammar. It checks the SHAPE of each field only; every relation between
//! fields (duals, slots, coverage, orders, ...) is the validator's
//! ([`super::validate`]).
//!
//! JSON forms read (the reference text of the schema):
//! - a rational (`mass_dimension`, a grading charge): a JSON integer or a
//!   string `"p"` / `"p/q"` (decimal integers);
//! - an element of `Q(i)` (a conjugation `factor`, a value entry): a JSON
//!   integer or a string of the network grammar's constants (`"1"`, `"-1"`,
//!   `"1/2*i"`, `"(1+i)/2"`);
//! - a value table `{"entries": [...]}`: nested arrays of the tensor's shape
//!   (slot 0 outermost), each leaf an element of `Q(i)`.

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value, json};
use symbolica::domains::integer::Integer;
use symbolica::domains::rational::Rational;

use super::grammar::is_valid_name;
use super::{Network, Qi, Refusal, RefusalKind};

/// The one format string of the block.
pub const FORMAT: &str = "gamma5-index-model/1";

/// The JSON pointer of the block inside a format-2 model file.
pub const BLOCK_POINTER: &str = "/extensions/hepkit_renorm/index_model";

/// The whole block.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct IndexModel {
    /// `conventions`: slot-order and sign conventions ((i) to (vi)), copied into every class
    /// record; no check reads them.
    pub conventions: BTreeMap<String, String>,
    /// `index_spaces[]`.
    pub index_spaces: Vec<IndexSpace>,
    /// `groups[]` (optional; `None` when absent).
    pub groups: Option<Vec<Group>>,
    /// `gradings[]`.
    pub gradings: Vec<Grading>,
    /// `tensors[]`.
    pub tensors: Vec<Tensor>,
    /// `values` (optional): concrete model -> its values.
    pub values: Option<BTreeMap<String, ConcreteValues>>,
    /// `particles`: written entries (one member of a pair or both).
    pub particles: BTreeMap<String, ParticleEntry>,
    /// `rules`: format-2 rule name -> its rows.
    pub rules: BTreeMap<String, RuleEntry>,
    /// `parameter_orders` (optional): parameter -> its orders.
    pub parameter_orders: Option<BTreeMap<String, Vec<(String, i64)>>>,
    /// `operators` (optional, RESERVED): operator -> its shifts.
    pub operators: Option<BTreeMap<String, OperatorShift>>,
}

/// The dimension of an index space: a positive integer or a symbol.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Dim {
    /// A number.
    Int(u64),
    /// A symbol (bound per concrete model by `values.<model>.dimensions`).
    Symbol(String),
}

/// The dual of an index space.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Dual {
    /// `"self"`.
    SelfDual,
    /// Another declared space.
    Space(String),
}

/// One entry of `index_spaces[]`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct IndexSpace {
    /// The name.
    pub name: String,
    /// `dim`.
    pub dim: Dim,
    /// `dual`.
    pub dual: Dual,
    /// `metric` (optional; only on a self-dual space).
    pub metric: Option<String>,
}

/// `groups[].kind`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum GroupKind {
    /// `"SU"`.
    Su,
    /// `"U1"`.
    U1,
    /// `"explicit"`: generator values from `values`.
    Explicit,
    /// `"flavour"`: the generation spaces of a model with a flavour index
    /// (several fields, each a pair `X`/`Xbar` of dual spaces of any
    /// dimension, symbolic included); no `n`, no `heads`, no generators.
    Flavour,
}

/// `groups[].heads`.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct GroupHeads {
    /// The generator tensor `(A, Fbar, F)`.
    pub generator: Option<String>,
    /// The structure tensor `(A, A, A)`, totally antisymmetric.
    pub structure: Option<String>,
    /// The symmetric `d` `(A, A, A)`.
    pub dsym: Option<String>,
    /// The Levi-Civita tensors of the fundamental (`F^n` or `Fbar^n`).
    pub epsilon: Option<Vec<String>>,
}

/// One entry of `groups[]` (metadata of the SM back end).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Group {
    /// The name.
    pub name: String,
    /// `kind`.
    pub kind: GroupKind,
    /// `n` (SU(n)).
    pub n: Option<u64>,
    /// `native` (default false).
    pub native: bool,
    /// `spaces`: label (`A`, `F`, `Fbar`; for `flavour` the field labels `X`, `Xbar`) -> declared
    /// space; absent exactly for a native group.
    pub spaces: Option<BTreeMap<String, String>>,
    /// `heads` (optional).
    pub heads: Option<GroupHeads>,
}

/// One entry of `gradings[]` (RESERVED but for the agreement of the charges and their
/// conservation).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Grading {
    /// The name.
    pub name: String,
    /// `modulus`: an integer `>= 2`, or `None` for U(1) (`null`).
    pub modulus: Option<i64>,
    /// `charges`: particle -> charge (absent: 0; an antiparticle's charge
    /// is the negative of its partner's).
    pub charges: BTreeMap<String, Rational>,
}

/// `tensors[].conjugate`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Conjugate {
    /// The target tensor.
    pub tensor: String,
    /// `perm`: slot `i` of this tensor is dual to the target's slot `perm[i]`.
    pub perm: Vec<usize>,
    /// `factor`: `conj(T[a]) = factor U[b]`, `b_{perm[i]} = a_i`.
    pub factor: Qi,
}

/// One entry of `tensors[]`.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Tensor {
    /// The name.
    pub name: String,
    /// The slot spaces.
    pub slots: Vec<String>,
    /// Symmetric subsets of slots.
    pub symmetric: Vec<Vec<usize>>,
    /// Antisymmetric subsets of slots.
    pub antisymmetric: Vec<Vec<usize>>,
    /// `conjugate` (optional).
    pub conjugate: Option<Conjugate>,
    /// `orders` (optional): `[[order, k]..]`.
    pub orders: Option<Vec<(String, i64)>>,
    /// `mass_dimension` (optional; absent counts 0).
    pub mass_dimension: Option<Rational>,
    /// `group` (optional).
    pub group: Option<String>,
}

/// The closed list of `builtin` value names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Builtin {
    /// `structure`: the structure constants of the tensor's group.
    Structure,
    /// `dsym`: its symmetric `d`.
    Dsym,
    /// `generator_F`: the fundamental generator, slots (A, Fbar = row, F =
    /// column), convention (ii).
    GeneratorF,
    /// `levi_civita_F`: the Levi-Civita tensor of the fundamental,
    /// convention (iii).
    LeviCivitaF,
}

impl Builtin {
    /// The JSON name.
    pub fn name(self) -> &'static str {
        match self {
            Builtin::Structure => "structure",
            Builtin::Dsym => "dsym",
            Builtin::GeneratorF => "generator_F",
            Builtin::LeviCivitaF => "levi_civita_F",
        }
    }

    /// The builtin of a JSON name; `None` outside the closed list.
    pub fn from_name(name: &str) -> Option<Self> {
        [
            Builtin::Structure,
            Builtin::Dsym,
            Builtin::GeneratorF,
            Builtin::LeviCivitaF,
        ]
        .into_iter()
        .find(|b| b.name() == name)
    }
}

/// A nested array of exact entries (slot 0 outermost).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Entries {
    /// A leaf.
    Leaf(Qi),
    /// One level of the array.
    List(Vec<Entries>),
}

/// The value table of one tensor in one concrete model.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum ValueTable {
    /// `{"builtin": <name>}` (through `fr/groups` only).
    Builtin(Builtin),
    /// `{"entries": [...]}`.
    Entries(Entries),
}

/// `values.<concrete model>`.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct ConcreteValues {
    /// `dimensions` (optional): symbol -> its integer.
    pub dimensions: BTreeMap<String, u64>,
    /// tensor -> its table.
    pub tables: BTreeMap<String, ValueTable>,
}

/// `particles.<name>.chirality`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Chirality {
    /// `"L"`.
    L,
    /// `"R"`.
    R,
}

impl Chirality {
    /// The other chirality (the derived entry of an unwritten partner).
    pub fn flipped(self) -> Self {
        match self {
            Chirality::L => Chirality::R,
            Chirality::R => Chirality::L,
        }
    }
}

/// One written entry of `particles`.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Default)]
pub struct ParticleEntry {
    /// The slot spaces (`[]` for none).
    pub slots: Vec<String>,
    /// `chirality` (optional): the tag names the Dirac field's physical
    /// projection (the one that carries its gauge couplings); the conjugate
    /// field carries the SAME tag (inherited, not flipped), and when both
    /// members of a pair write a tag the two must be equal, else refused by
    /// name `partner_chirality`.
    pub chirality: Option<Chirality>,
    /// `source_of` (optional): the format-2 particle this is the source of.
    pub source_of: Option<String>,
    /// `mass_dimension` (optional, RESERVED).
    pub mass_dimension: Option<Rational>,
}

/// One row of a rule.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Row {
    /// `label`: `None` iff the rule has rank 1; unique in the model.
    pub label: Option<u64>,
    /// `network`.
    pub network: Network,
}

/// One entry of `rules`: the rows of the form written; `rank` is their number.
/// A form AT the exact rank (over `Q(i)` on the coordinates (Lorentz column,
/// parameter monomial), and by value in every concrete model with values) may
/// be any basis whose exact re-expansion equals the rule. An OVER-COMPLETE form
/// (more rows than the exact rank) is admitted only as the basis form: each row
/// ONE tensor direction times ONE Lorentz column, the (direction, column) pairs
/// distinct, the distinct directions linearly independent canonically and by
/// value, a non-zero expansion (`over_complete_shape`, `dependent_directions`,
/// `zero_expansion`). A component model's dependent colour rows (the four-gluon
/// vertex's three `f f` products) are therefore not an admissible form: the
/// writer re-expresses them on its basis.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct RuleEntry {
    /// The rows.
    pub rows: Vec<Row>,
    /// `rank`: the number of rows of the form written.
    pub rank: u64,
}

/// `operators.<operator>.grassmann`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Parity {
    /// `"even"`.
    Even,
    /// `"odd"`.
    Odd,
}

/// One entry of `operators`: the shifts relative to an action density.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct OperatorShift {
    /// `ghost_number`.
    pub ghost_number: i64,
    /// `grassmann`.
    pub grassmann: Parity,
    /// `mass_dimension`.
    pub mass_dimension: Rational,
}

// ----------------------------------------------------------------- reading

fn refuse(kind: RefusalKind, path: &str, what: impl AsRef<str>) -> Refusal {
    Refusal::new(kind, format!("{path}: {}", what.as_ref()))
}

/// A JSON object read with its known keys; `finish` refuses the rest.
struct Obj<'a> {
    map: &'a Map<String, Value>,
    path: String,
    known: BTreeSet<&'static str>,
}

impl<'a> Obj<'a> {
    fn new(value: &'a Value, path: &str) -> Result<Self, Refusal> {
        let map = value
            .as_object()
            .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not an object"))?;
        Ok(Self {
            map,
            path: path.to_owned(),
            known: BTreeSet::new(),
        })
    }

    fn at(&self, key: &str) -> String {
        format!("{}.{key}", self.path)
    }

    fn opt(&mut self, key: &'static str) -> Option<&'a Value> {
        self.known.insert(key);
        self.map.get(key)
    }

    fn req(&mut self, key: &'static str) -> Result<&'a Value, Refusal> {
        self.known.insert(key);
        self.map
            .get(key)
            .ok_or_else(|| refuse(RefusalKind::MissingKey, &self.at(key), "missing"))
    }

    fn finish(self) -> Result<(), Refusal> {
        for key in self.map.keys() {
            if !self.known.contains(key.as_str()) {
                return Err(refuse(
                    RefusalKind::UnknownKey,
                    &format!("{}.{key}", self.path),
                    "unknown key",
                ));
            }
        }
        Ok(())
    }
}

fn as_str<'a>(v: &'a Value, path: &str) -> Result<&'a str, Refusal> {
    v.as_str()
        .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not a string"))
}

fn as_array<'a>(v: &'a Value, path: &str) -> Result<&'a Vec<Value>, Refusal> {
    v.as_array()
        .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not a list"))
}

fn as_name(v: &Value, path: &str) -> Result<String, Refusal> {
    let s = as_str(v, path)?;
    if !is_valid_name(s) {
        let kind = if super::grammar::RESERVED_NAMES.contains(&s) {
            RefusalKind::ReservedName
        } else {
            RefusalKind::BadName
        };
        return Err(refuse(
            kind,
            path,
            format!(
                "{s:?} is not a name of the grammar [A-Za-z_][A-Za-z0-9_.]* outside i I leg sum delta lab"
            ),
        ));
    }
    Ok(s.to_owned())
}

fn as_int(v: &Value, path: &str) -> Result<i64, Refusal> {
    v.as_i64()
        .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not an integer"))
}

fn as_index(v: &Value, path: &str) -> Result<usize, Refusal> {
    v.as_u64()
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not a non-negative integer"))
}

/// Reads a rational: a JSON integer or a string `"p"` / `"p/q"`.
pub fn read_rational(v: &Value, path: &str) -> Result<Rational, Refusal> {
    if let Some(n) = v.as_i64() {
        return Ok(Rational::from(n));
    }
    let Some(s) = v.as_str() else {
        return Err(refuse(
            RefusalKind::WrongType,
            path,
            "a rational is an integer or a string \"p/q\"",
        ));
    };
    let bad = || {
        refuse(
            RefusalKind::BadRational,
            path,
            format!("{s:?} is not p or p/q"),
        )
    };
    let int = |t: &str| -> Option<Integer> {
        let digits = t.strip_prefix('-').unwrap_or(t);
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        t.parse::<Integer>().ok()
    };
    match s.split_once('/') {
        None => int(s).map(Rational::from).ok_or_else(bad),
        Some((p, q)) => {
            let (p, q) = (int(p).ok_or_else(bad)?, int(q).ok_or_else(bad)?);
            if q.is_zero() || q.is_negative() {
                return Err(bad());
            }
            Ok(Rational::from(p) / &Rational::from(q))
        }
    }
}

/// Reads an element of `Q(i)`: a JSON integer or a constant of the grammar.
pub fn read_qi(v: &Value, path: &str) -> Result<Qi, Refusal> {
    if let Some(n) = v.as_i64() {
        return Ok(Qi::int(n));
    }
    let s = v.as_str().ok_or_else(|| {
        refuse(
            RefusalKind::WrongType,
            path,
            "an element of Q(i) is an integer or a string",
        )
    })?;
    Qi::parse(s).map_err(|r| refuse(r.kind, path, r.context))
}

fn read_orders(v: &Value, path: &str) -> Result<Vec<(String, i64)>, Refusal> {
    let mut out = Vec::new();
    for (k, pair) in as_array(v, path)?.iter().enumerate() {
        let p = format!("{path}[{k}]");
        let pair = as_array(pair, &p)?;
        if pair.len() != 2 {
            return Err(refuse(
                RefusalKind::WrongType,
                &p,
                "an order is [name, power]",
            ));
        }
        let name = as_str(&pair[0], &format!("{p}[0]"))?.to_owned();
        let power = as_int(&pair[1], &format!("{p}[1]"))?;
        out.push((name, power));
    }
    Ok(out)
}

fn read_subsets(v: Option<&Value>, path: &str) -> Result<Vec<Vec<usize>>, Refusal> {
    let Some(v) = v else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for (k, s) in as_array(v, path)?.iter().enumerate() {
        let p = format!("{path}[{k}]");
        out.push(
            as_array(s, &p)?
                .iter()
                .enumerate()
                .map(|(j, x)| as_index(x, &format!("{p}[{j}]")))
                .collect::<Result<_, _>>()?,
        );
    }
    Ok(out)
}

fn read_entries(v: &Value, path: &str) -> Result<Entries, Refusal> {
    match v {
        Value::Array(list) => Ok(Entries::List(
            list.iter()
                .enumerate()
                .map(|(k, x)| read_entries(x, &format!("{path}[{k}]")))
                .collect::<Result<_, _>>()?,
        )),
        _ => Ok(Entries::Leaf(read_qi(v, path)?)),
    }
}

impl IndexModel {
    /// Reads the block of a whole format-2 model file: `Ok(None)` when the
    /// file has no block.
    pub fn from_model(model: &Value) -> Result<Option<Self>, Refusal> {
        match model.pointer(BLOCK_POINTER) {
            None => Ok(None),
            Some(block) => Self::read(block).map(Some),
        }
    }

    /// Reads the block (`extensions.hepkit_renorm.index_model`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::index_model::{IndexModel, RefusalKind};
    /// use serde_json::json;
    ///
    /// let block = json!({"format": "gamma5-index-model/1", "conventions": {}, "index_spaces": [],
    ///                    "gradings": [], "tensors": [], "particles": {}, "rules": {}});
    /// let m = IndexModel::read(&block).unwrap();
    /// assert_eq!(IndexModel::read(&m.write()).unwrap(), m);
    /// let mut bad = block.clone();
    /// bad["tensors"] = json!([{"name": "f", "slots": [], "antisymetric": []}]);
    /// assert_eq!(IndexModel::read(&bad).unwrap_err().kind, RefusalKind::UnknownKey);
    /// ```
    pub fn read(block: &Value) -> Result<Self, Refusal> {
        let root = "index_model";
        let mut o = Obj::new(block, root)?;
        let format = as_str(o.req("format")?, &o.at("format"))?;
        if format != FORMAT {
            return Err(refuse(
                RefusalKind::UnknownFormat,
                &o.at("format"),
                format!("{format:?} (known: {FORMAT:?})"),
            ));
        }
        let mut conventions = BTreeMap::new();
        {
            let path = o.at("conventions");
            let c = o.req("conventions")?;
            let c = c
                .as_object()
                .ok_or_else(|| refuse(RefusalKind::WrongType, &path, "not an object"))?;
            for (k, v) in c {
                conventions.insert(k.clone(), as_str(v, &format!("{path}.{k}"))?.to_owned());
            }
        }
        let mut index_spaces = Vec::new();
        {
            let path = o.at("index_spaces");
            for (k, s) in as_array(o.req("index_spaces")?, &path)?.iter().enumerate() {
                let p = format!("{path}[{k}]");
                let mut so = Obj::new(s, &p)?;
                let name = as_name(so.req("name")?, &so.at("name"))?;
                let dim_path = so.at("dim");
                let dim = match so.req("dim")? {
                    Value::String(sym) => {
                        if !is_valid_name(sym) {
                            return Err(refuse(
                                RefusalKind::BadName,
                                &dim_path,
                                format!("{sym:?}"),
                            ));
                        }
                        Dim::Symbol(sym.clone())
                    }
                    v => match v.as_u64() {
                        Some(n) if n >= 1 => Dim::Int(n),
                        _ => {
                            return Err(refuse(
                                RefusalKind::BadDimension,
                                &dim_path,
                                "a dimension is an integer >= 1 or a symbol",
                            ));
                        }
                    },
                };
                let dual_path = so.at("dual");
                let dual = match as_str(so.req("dual")?, &dual_path)? {
                    "self" => Dual::SelfDual,
                    other => Dual::Space(as_name(&Value::String(other.to_owned()), &dual_path)?),
                };
                let metric = match so.opt("metric") {
                    None => None,
                    Some(m) => Some(as_name(m, &so.at("metric"))?),
                };
                so.finish()?;
                index_spaces.push(IndexSpace {
                    name,
                    dim,
                    dual,
                    metric,
                });
            }
        }
        let groups = match o.opt("groups") {
            None => None,
            Some(g) => {
                let path = o.at("groups");
                let mut out = Vec::new();
                for (k, g) in as_array(g, &path)?.iter().enumerate() {
                    out.push(read_group(g, &format!("{path}[{k}]"))?);
                }
                Some(out)
            }
        };
        let mut gradings = Vec::new();
        {
            let path = o.at("gradings");
            for (k, g) in as_array(o.req("gradings")?, &path)?.iter().enumerate() {
                let p = format!("{path}[{k}]");
                let mut go = Obj::new(g, &p)?;
                let name = as_name(go.req("name")?, &go.at("name"))?;
                let modulus = match go.req("modulus")? {
                    Value::Null => None,
                    v => Some(as_int(v, &go.at("modulus"))?),
                };
                let cpath = go.at("charges");
                let charges_v = go.req("charges")?;
                let charges_map = charges_v
                    .as_object()
                    .ok_or_else(|| refuse(RefusalKind::WrongType, &cpath, "not an object"))?;
                let mut charges = BTreeMap::new();
                for (particle, q) in charges_map {
                    charges.insert(
                        particle.clone(),
                        read_rational(q, &format!("{cpath}.{particle}"))?,
                    );
                }
                go.finish()?;
                gradings.push(Grading {
                    name,
                    modulus,
                    charges,
                });
            }
        }
        let mut tensors = Vec::new();
        {
            let path = o.at("tensors");
            for (k, t) in as_array(o.req("tensors")?, &path)?.iter().enumerate() {
                tensors.push(read_tensor(t, &format!("{path}[{k}]"))?);
            }
        }
        let values = match o.opt("values") {
            None => None,
            Some(v) => Some(read_values(v, &o.at("values"))?),
        };
        let mut particles = BTreeMap::new();
        {
            let path = o.at("particles");
            let pv = o.req("particles")?;
            let pm = pv
                .as_object()
                .ok_or_else(|| refuse(RefusalKind::WrongType, &path, "not an object"))?;
            for (name, e) in pm {
                let p = format!("{path}.{name}");
                let mut eo = Obj::new(e, &p)?;
                let slots = as_array(eo.req("slots")?, &eo.at("slots"))?
                    .iter()
                    .enumerate()
                    .map(|(j, s)| as_name(s, &format!("{p}.slots[{j}]")))
                    .collect::<Result<Vec<_>, _>>()?;
                let chirality = match eo.opt("chirality") {
                    None => None,
                    Some(c) => Some(match as_str(c, &eo.at("chirality"))? {
                        "L" => Chirality::L,
                        "R" => Chirality::R,
                        other => {
                            return Err(refuse(
                                RefusalKind::WrongType,
                                &eo.at("chirality"),
                                format!("{other:?} (known: \"L\", \"R\")"),
                            ));
                        }
                    }),
                };
                let source_of = match eo.opt("source_of") {
                    None => None,
                    Some(s) => Some(as_str(s, &eo.at("source_of"))?.to_owned()),
                };
                let mass_dimension = match eo.opt("mass_dimension") {
                    None => None,
                    Some(d) => Some(read_rational(d, &eo.at("mass_dimension"))?),
                };
                eo.finish()?;
                particles.insert(
                    name.clone(),
                    ParticleEntry {
                        slots,
                        chirality,
                        source_of,
                        mass_dimension,
                    },
                );
            }
        }
        let mut rules = BTreeMap::new();
        {
            let path = o.at("rules");
            let rv = o.req("rules")?;
            let rm = rv
                .as_object()
                .ok_or_else(|| refuse(RefusalKind::WrongType, &path, "not an object"))?;
            for (name, r) in rm {
                let p = format!("{path}.{name}");
                let mut ro = Obj::new(r, &p)?;
                let rank_path = ro.at("rank");
                let rank = ro.req("rank")?.as_u64().ok_or_else(|| {
                    refuse(
                        RefusalKind::WrongType,
                        &rank_path,
                        "not a non-negative integer",
                    )
                })?;
                let rows_path = ro.at("rows");
                let mut rows = Vec::new();
                for (k, row) in as_array(ro.req("rows")?, &rows_path)?.iter().enumerate() {
                    let rp = format!("{rows_path}[{k}]");
                    let mut wo = Obj::new(row, &rp)?;
                    let label = match wo.req("label")? {
                        Value::Null => None,
                        v => Some(v.as_u64().filter(|n| *n >= 1).ok_or_else(|| {
                            refuse(
                                RefusalKind::WrongType,
                                &format!("{rp}.label"),
                                "a label is null or an integer >= 1",
                            )
                        })?),
                    };
                    let npath = wo.at("network");
                    let text = as_str(wo.req("network")?, &npath)?;
                    let network =
                        Network::parse(text).map_err(|r| refuse(r.kind, &npath, r.context))?;
                    wo.finish()?;
                    rows.push(Row { label, network });
                }
                ro.finish()?;
                rules.insert(name.clone(), RuleEntry { rows, rank });
            }
        }
        let parameter_orders = match o.opt("parameter_orders") {
            None => None,
            Some(v) => {
                let path = o.at("parameter_orders");
                let m = v
                    .as_object()
                    .ok_or_else(|| refuse(RefusalKind::WrongType, &path, "not an object"))?;
                let mut out = BTreeMap::new();
                for (p, orders) in m {
                    out.insert(p.clone(), read_orders(orders, &format!("{path}.{p}"))?);
                }
                Some(out)
            }
        };
        let operators = match o.opt("operators") {
            None => None,
            Some(v) => {
                let path = o.at("operators");
                let m = v
                    .as_object()
                    .ok_or_else(|| refuse(RefusalKind::WrongType, &path, "not an object"))?;
                let mut out = BTreeMap::new();
                for (op, shift) in m {
                    let p = format!("{path}.{op}");
                    let mut so = Obj::new(shift, &p)?;
                    let ghost_number = as_int(so.req("ghost_number")?, &so.at("ghost_number"))?;
                    let grassmann = match as_str(so.req("grassmann")?, &so.at("grassmann"))? {
                        "even" => Parity::Even,
                        "odd" => Parity::Odd,
                        other => {
                            return Err(refuse(
                                RefusalKind::WrongType,
                                &so.at("grassmann"),
                                format!("{other:?} (known: \"even\", \"odd\")"),
                            ));
                        }
                    };
                    let mass_dimension =
                        read_rational(so.req("mass_dimension")?, &so.at("mass_dimension"))?;
                    so.finish()?;
                    out.insert(
                        op.clone(),
                        OperatorShift {
                            ghost_number,
                            grassmann,
                            mass_dimension,
                        },
                    );
                }
                Some(out)
            }
        };
        o.finish()?;
        Ok(Self {
            conventions,
            index_spaces,
            groups,
            gradings,
            tensors,
            values,
            particles,
            rules,
            parameter_orders,
            operators,
        })
    }

    /// The block as JSON (deterministic: every optional field written only when present, networks
    /// in their canonical print). The model writer emits the block through this function.
    pub fn write(&self) -> Value {
        let mut o = Map::new();
        o.insert("format".into(), json!(FORMAT));
        o.insert("conventions".into(), json!(self.conventions));
        o.insert(
            "index_spaces".into(),
            Value::Array(
                self.index_spaces
                    .iter()
                    .map(|s| {
                        let mut m = Map::new();
                        m.insert("name".into(), json!(s.name));
                        m.insert(
                            "dim".into(),
                            match &s.dim {
                                Dim::Int(n) => json!(n),
                                Dim::Symbol(x) => json!(x),
                            },
                        );
                        m.insert(
                            "dual".into(),
                            match &s.dual {
                                Dual::SelfDual => json!("self"),
                                Dual::Space(x) => json!(x),
                            },
                        );
                        if let Some(metric) = &s.metric {
                            m.insert("metric".into(), json!(metric));
                        }
                        Value::Object(m)
                    })
                    .collect(),
            ),
        );
        if let Some(groups) = &self.groups {
            o.insert(
                "groups".into(),
                Value::Array(groups.iter().map(write_group).collect()),
            );
        }
        o.insert(
            "gradings".into(),
            Value::Array(
                self.gradings
                    .iter()
                    .map(|g| {
                        json!({"name": g.name, "modulus": g.modulus,
                               "charges": g.charges.iter().map(|(p, q)| (p.clone(), rational_json(q))).collect::<Map<_, _>>()})
                    })
                    .collect(),
            ),
        );
        o.insert(
            "tensors".into(),
            Value::Array(self.tensors.iter().map(write_tensor).collect()),
        );
        if let Some(values) = &self.values {
            let mut vm = Map::new();
            for (model, cv) in values {
                let mut m = Map::new();
                if !cv.dimensions.is_empty() {
                    m.insert("dimensions".into(), json!(cv.dimensions));
                }
                for (t, table) in &cv.tables {
                    m.insert(
                        t.clone(),
                        match table {
                            ValueTable::Builtin(b) => json!({"builtin": b.name()}),
                            ValueTable::Entries(e) => json!({"entries": entries_json(e)}),
                        },
                    );
                }
                vm.insert(model.clone(), Value::Object(m));
            }
            o.insert("values".into(), Value::Object(vm));
        }
        o.insert(
            "particles".into(),
            Value::Object(
                self.particles
                    .iter()
                    .map(|(name, e)| {
                        let mut m = Map::new();
                        m.insert("slots".into(), json!(e.slots));
                        if let Some(c) = e.chirality {
                            m.insert(
                                "chirality".into(),
                                json!(match c {
                                    Chirality::L => "L",
                                    Chirality::R => "R",
                                }),
                            );
                        }
                        if let Some(s) = &e.source_of {
                            m.insert("source_of".into(), json!(s));
                        }
                        if let Some(d) = &e.mass_dimension {
                            m.insert("mass_dimension".into(), rational_json(d));
                        }
                        (name.clone(), Value::Object(m))
                    })
                    .collect(),
            ),
        );
        o.insert(
            "rules".into(),
            Value::Object(
                self.rules
                    .iter()
                    .map(|(name, r)| {
                        (
                            name.clone(),
                            json!({"rank": r.rank, "rows": r.rows.iter().map(|row| json!({"label": row.label, "network": row.network.to_text()})).collect::<Vec<_>>()}),
                        )
                    })
                    .collect(),
            ),
        );
        if let Some(po) = &self.parameter_orders {
            o.insert(
                "parameter_orders".into(),
                Value::Object(
                    po.iter()
                        .map(|(p, orders)| (p.clone(), orders_json(orders)))
                        .collect(),
                ),
            );
        }
        if let Some(ops) = &self.operators {
            o.insert(
                "operators".into(),
                Value::Object(
                    ops.iter()
                        .map(|(op, s)| {
                            (
                                op.clone(),
                                json!({"ghost_number": s.ghost_number,
                                       "grassmann": match s.grassmann { Parity::Even => "even", Parity::Odd => "odd" },
                                       "mass_dimension": rational_json(&s.mass_dimension)}),
                            )
                        })
                        .collect(),
                ),
            );
        }
        Value::Object(o)
    }
}

fn opt_name(o: &mut Obj<'_>, key: &'static str) -> Result<Option<String>, Refusal> {
    match o.opt(key) {
        None => Ok(None),
        Some(x) => Ok(Some(as_name(x, &o.at(key))?)),
    }
}

fn read_group(g: &Value, p: &str) -> Result<Group, Refusal> {
    let mut go = Obj::new(g, p)?;
    let name = as_name(go.req("name")?, &go.at("name"))?;
    let kind = match as_str(go.req("kind")?, &go.at("kind"))? {
        "SU" => GroupKind::Su,
        "U1" => GroupKind::U1,
        "explicit" => GroupKind::Explicit,
        "flavour" => GroupKind::Flavour,
        other => {
            return Err(refuse(
                RefusalKind::GroupKind,
                &go.at("kind"),
                format!("{other:?} (known: \"SU\", \"U1\", \"explicit\", \"flavour\")"),
            ));
        }
    };
    let n = match go.opt("n") {
        None => None,
        Some(v) => Some(v.as_u64().ok_or_else(|| {
            refuse(
                RefusalKind::WrongType,
                &go.at("n"),
                "not a non-negative integer",
            )
        })?),
    };
    let native = match go.opt("native") {
        None => false,
        Some(v) => v
            .as_bool()
            .ok_or_else(|| refuse(RefusalKind::WrongType, &go.at("native"), "not a boolean"))?,
    };
    let spaces = match go.opt("spaces") {
        None => None,
        Some(v) => {
            let sp = go.at("spaces");
            let m = v
                .as_object()
                .ok_or_else(|| refuse(RefusalKind::WrongType, &sp, "not an object"))?;
            let mut out = BTreeMap::new();
            for (label, space) in m {
                out.insert(label.clone(), as_name(space, &format!("{sp}.{label}"))?);
            }
            Some(out)
        }
    };
    let heads = match go.opt("heads") {
        None => None,
        Some(v) => {
            let hp = go.at("heads");
            let mut ho = Obj::new(v, &hp)?;
            let generator = opt_name(&mut ho, "generator")?;
            let structure = opt_name(&mut ho, "structure")?;
            let dsym = opt_name(&mut ho, "dsym")?;
            let epsilon = match ho.opt("epsilon") {
                None => None,
                Some(x) => {
                    let ep = ho.at("epsilon");
                    Some(
                        as_array(x, &ep)?
                            .iter()
                            .enumerate()
                            .map(|(k, t)| as_name(t, &format!("{ep}[{k}]")))
                            .collect::<Result<Vec<_>, _>>()?,
                    )
                }
            };
            ho.finish()?;
            Some(GroupHeads {
                generator,
                structure,
                dsym,
                epsilon,
            })
        }
    };
    go.finish()?;
    Ok(Group {
        name,
        kind,
        n,
        native,
        spaces,
        heads,
    })
}

fn read_tensor(t: &Value, p: &str) -> Result<Tensor, Refusal> {
    let mut to = Obj::new(t, p)?;
    let name = as_name(to.req("name")?, &to.at("name"))?;
    let slots = as_array(to.req("slots")?, &to.at("slots"))?
        .iter()
        .enumerate()
        .map(|(j, s)| as_name(s, &format!("{p}.slots[{j}]")))
        .collect::<Result<Vec<_>, _>>()?;
    let symmetric = read_subsets(to.opt("symmetric"), &to.at("symmetric"))?;
    let antisymmetric = read_subsets(to.opt("antisymmetric"), &to.at("antisymmetric"))?;
    let conjugate = match to.opt("conjugate") {
        None => None,
        Some(c) => {
            let cp = to.at("conjugate");
            let mut co = Obj::new(c, &cp)?;
            let tensor = as_name(co.req("tensor")?, &co.at("tensor"))?;
            let perm = as_array(co.req("perm")?, &co.at("perm"))?
                .iter()
                .enumerate()
                .map(|(j, x)| as_index(x, &format!("{cp}.perm[{j}]")))
                .collect::<Result<Vec<_>, _>>()?;
            let factor = read_qi(co.req("factor")?, &co.at("factor"))?;
            co.finish()?;
            Some(Conjugate {
                tensor,
                perm,
                factor,
            })
        }
    };
    let orders = match to.opt("orders") {
        None => None,
        Some(o) => Some(read_orders(o, &to.at("orders"))?),
    };
    let mass_dimension = match to.opt("mass_dimension") {
        None => None,
        Some(d) => Some(read_rational(d, &to.at("mass_dimension"))?),
    };
    let group = match to.opt("group") {
        None => None,
        Some(g) => Some(as_name(g, &to.at("group"))?),
    };
    to.finish()?;
    Ok(Tensor {
        name,
        slots,
        symmetric,
        antisymmetric,
        conjugate,
        orders,
        mass_dimension,
        group,
    })
}

fn read_values(v: &Value, path: &str) -> Result<BTreeMap<String, ConcreteValues>, Refusal> {
    let m = v
        .as_object()
        .ok_or_else(|| refuse(RefusalKind::WrongType, path, "not an object"))?;
    let mut out = BTreeMap::new();
    for (model, cv) in m {
        let p = format!("{path}.{model}");
        let cm = cv
            .as_object()
            .ok_or_else(|| refuse(RefusalKind::WrongType, &p, "not an object"))?;
        let mut values = ConcreteValues::default();
        for (key, x) in cm {
            let kp = format!("{p}.{key}");
            if key == "dimensions" {
                let dm = x
                    .as_object()
                    .ok_or_else(|| refuse(RefusalKind::WrongType, &kp, "not an object"))?;
                for (sym, n) in dm {
                    let n = n.as_u64().filter(|n| *n >= 1).ok_or_else(|| {
                        refuse(
                            RefusalKind::BadDimension,
                            &format!("{kp}.{sym}"),
                            "a bound dimension is an integer >= 1",
                        )
                    })?;
                    values.dimensions.insert(sym.clone(), n);
                }
                continue;
            }
            let mut to = Obj::new(x, &kp)?;
            let builtin = to.opt("builtin");
            let entries = to.opt("entries");
            to.finish()?;
            let table = match (builtin, entries) {
                (Some(b), None) => {
                    let name = as_str(b, &format!("{kp}.builtin"))?;
                    ValueTable::Builtin(Builtin::from_name(name).ok_or_else(|| {
                        refuse(
                            RefusalKind::UnknownBuiltin,
                            &format!("{kp}.builtin"),
                            format!(
                                "{name:?} (the closed list: structure, dsym, generator_F, levi_civita_F)"
                            ),
                        )
                    })?)
                }
                (None, Some(e)) => ValueTable::Entries(read_entries(e, &format!("{kp}.entries"))?),
                _ => {
                    return Err(refuse(
                        RefusalKind::WrongType,
                        &kp,
                        "a value table is {\"builtin\": <name>} or {\"entries\": [...]}",
                    ));
                }
            };
            values.tables.insert(key.clone(), table);
        }
        out.insert(model.clone(), values);
    }
    Ok(out)
}

/// A rational as JSON: an integer when integral, else the string `"p/q"`.
pub fn rational_json(q: &Rational) -> Value {
    if q.is_integer()
        && let Some(n) = q.numerator().to_i64()
    {
        return json!(n);
    }
    json!(q.to_string())
}

fn orders_json(orders: &[(String, i64)]) -> Value {
    Value::Array(orders.iter().map(|(o, k)| json!([o, k])).collect())
}

fn entries_json(e: &Entries) -> Value {
    match e {
        Entries::Leaf(q) => json!(q.to_text()),
        Entries::List(v) => Value::Array(v.iter().map(entries_json).collect()),
    }
}

fn write_group(g: &Group) -> Value {
    let mut m = Map::new();
    m.insert("name".into(), json!(g.name));
    m.insert(
        "kind".into(),
        json!(match g.kind {
            GroupKind::Su => "SU",
            GroupKind::U1 => "U1",
            GroupKind::Explicit => "explicit",
            GroupKind::Flavour => "flavour",
        }),
    );
    if let Some(n) = g.n {
        m.insert("n".into(), json!(n));
    }
    if g.native {
        m.insert("native".into(), json!(true));
    }
    if let Some(spaces) = &g.spaces {
        m.insert("spaces".into(), json!(spaces));
    }
    if let Some(h) = &g.heads {
        let mut hm = Map::new();
        if let Some(x) = &h.generator {
            hm.insert("generator".into(), json!(x));
        }
        if let Some(x) = &h.structure {
            hm.insert("structure".into(), json!(x));
        }
        if let Some(x) = &h.dsym {
            hm.insert("dsym".into(), json!(x));
        }
        if let Some(x) = &h.epsilon {
            hm.insert("epsilon".into(), json!(x));
        }
        m.insert("heads".into(), Value::Object(hm));
    }
    Value::Object(m)
}

fn write_tensor(t: &Tensor) -> Value {
    let mut m = Map::new();
    m.insert("name".into(), json!(t.name));
    m.insert("slots".into(), json!(t.slots));
    m.insert("symmetric".into(), json!(t.symmetric));
    m.insert("antisymmetric".into(), json!(t.antisymmetric));
    if let Some(c) = &t.conjugate {
        m.insert(
            "conjugate".into(),
            json!({"tensor": c.tensor, "perm": c.perm, "factor": c.factor.to_text()}),
        );
    }
    if let Some(o) = &t.orders {
        m.insert("orders".into(), orders_json(o));
    }
    if let Some(d) = &t.mass_dimension {
        m.insert("mass_dimension".into(), rational_json(d));
    }
    if let Some(g) = &t.group {
        m.insert("group".into(), json!(g));
    }
    Value::Object(m)
}
