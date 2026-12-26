//! The records that a store writes and the checks read (one definition): the
//! C12 witness ([`TagWitness`]), the admission record of C10 (a')
//! ([`AdmissionRecord`], [`AdmissionRow`]) and the structural-zero record
//! ([`StructuralZero`]: the ghost-number-0 classes of an order on which
//! `E<L>` is zero by structure, with the admission record and the C12 witness
//! it rests on). The check logic is in [`crate::checks`]; the store keeps the
//! records ([`super::OrderStore::record_structural_zero`]) in the full form
//! only (a bare boolean admission or a missing witness is refused there).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Map, Value};

use crate::remainders::BstarError;

type Result<T> = std::result::Result<T, BstarError>;

fn input(msg: impl Into<String>) -> BstarError {
    BstarError::Input(msg.into())
}

fn sorted(c: &[String]) -> Vec<String> {
    let mut c = c.to_vec();
    c.sort();
    c
}

/// The object `v` with exactly the fields `required` (a missing or unknown
/// field is refused: a record is never read by default).
pub(crate) fn exact_fields<'a>(
    v: &'a Value,
    required: &[&str],
    what: &str,
) -> Result<&'a Map<String, Value>> {
    let o = v
        .as_object()
        .ok_or_else(|| input(format!("{what}: a JSON object is needed, got {v}")))?;
    let missing: Vec<&&str> = required.iter().filter(|f| !o.contains_key(**f)).collect();
    if !missing.is_empty() {
        return Err(input(format!(
            "{what}: the fields {missing:?} are missing (refused, never defaulted)"
        )));
    }
    let unknown: Vec<&String> = o
        .keys()
        .filter(|k| !required.contains(&k.as_str()))
        .collect();
    if !unknown.is_empty() {
        return Err(input(format!("{what}: unknown fields {unknown:?}")));
    }
    Ok(o)
}

fn json_int(v: &Value, what: &str) -> Result<i64> {
    v.as_i64()
        .ok_or_else(|| input(format!("{what}: an integer is needed, got {v}")))
}

fn strings(v: &Value, what: &str) -> Result<Vec<String>> {
    v.as_array()
        .ok_or_else(|| input(format!("{what}: a list is needed, got {v}")))?
        .iter()
        .map(|x| {
            x.as_str()
                .map(str::to_owned)
                .ok_or_else(|| input(format!("{what}: a string is needed, got {x}")))
        })
        .collect()
}

/// The result of C12: graphs and ordinary children examined, violations, the
/// orders of the checked graphs.
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct TagWitness {
    /// Graphs examined.
    pub graphs: usize,
    /// Ordinary children examined.
    pub children: usize,
    /// One line per violation (graph, child, key).
    pub violations: Vec<String>,
    /// The orders of the checked graphs (those whose record names one).
    pub orders: Vec<u32>,
}

impl TagWitness {
    /// No violation.
    pub fn clean(&self) -> bool {
        self.violations.is_empty()
    }

    /// A witness with no ordinary child: valid for C10 (a') ("C12 covers what is consumed") but no
    /// evidence for O5.
    pub fn vacuous(&self) -> bool {
        self.children == 0
    }

    /// Reads a witness with exactly the fields `graphs`, `children`,
    /// `violations`, `orders` (a missing or misspelt field is refused: a
    /// witness is never read as clean by default).
    pub fn from_json(v: &Value) -> Result<Self> {
        let what = "C12 witness";
        let o = exact_fields(v, &["graphs", "children", "violations", "orders"], what)?;
        let list = |f: &str| -> Result<&Vec<Value>> {
            o[f].as_array()
                .ok_or_else(|| input(format!("{what}: {f} is a list")))
        };
        Ok(TagWitness {
            graphs: json_int(&o["graphs"], what)?.max(0) as usize,
            children: json_int(&o["children"], what)?.max(0) as usize,
            violations: list("violations")?
                .iter()
                .map(|x| {
                    x.as_str()
                        .map(str::to_owned)
                        .ok_or_else(|| input(format!("{what}: a violation is a string")))
                })
                .collect::<Result<_>>()?,
            orders: list("orders")?
                .iter()
                .map(|x| {
                    x.as_u64()
                        .map(|x| x as u32)
                        .ok_or_else(|| input(format!("{what}: an order is an integer")))
                })
                .collect::<Result<_>>()?,
        })
    }

    /// The JSON.
    pub fn to_json(&self) -> Value {
        let mut o = Map::new();
        o.insert("graphs".into(), Value::from(self.graphs));
        o.insert("children".into(), Value::from(self.children));
        o.insert("violations".into(), Value::from(self.violations.clone()));
        o.insert("orders".into(), Value::from(self.orders.clone()));
        Value::Object(o)
    }
}

/// One row of the admission check.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AdmissionRow {
    /// `O1`, `O2`, `O3` (required), `O4`, `E` (recommended).
    pub condition: String,
    /// Whether the row is required for the decision.
    pub required: bool,
    /// Rules (or entries) examined.
    pub rules: usize,
    /// Summands examined.
    pub summands: usize,
    /// Fermion legs examined.
    pub legs: usize,
    /// One line per failure (rule, structure, reason).
    pub failures: Vec<String>,
}

impl AdmissionRow {
    /// No failure.
    pub fn passed(&self) -> bool {
        self.failures.is_empty()
    }
}

/// The record of the admission check of C10 (a'): the model's fingerprint, the
/// entries scanned, per row the numbers examined and the failures, the
/// chirality table, the version of the check. A record read from the oracle's
/// JSON, which holds a bare boolean, has no fingerprint and no rows
/// ([`Self::legacy`]); it is refused wherever a model fingerprint is compared
/// (a structural-zero record carries this record, not a boolean).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AdmissionRecord {
    /// sha256 of the model file's JSON (`None` for a legacy record).
    pub fingerprint: Option<String>,
    /// The vertex families scanned (roles; store entries).
    pub entries: Vec<String>,
    /// The rows.
    pub rows: Vec<AdmissionRow>,
    /// Dirac field -> chirality of its `psi` (`L` or `R`; `"L,R"` on a conflict).
    pub chirality: BTreeMap<String, String>,
    /// The version of the check.
    pub version: String,
    pub(crate) legacy: Option<bool>,
}

/// The version of [`admission_check`].
pub const ADMISSION_VERSION: &str = "feynkit-renorm admission O1-O3 (+O4, E) 1";

impl AdmissionRecord {
    /// A full record (the admission check's result on the model file whose
    /// fingerprint is given).
    pub fn new(
        fingerprint: String,
        entries: Vec<String>,
        rows: Vec<AdmissionRow>,
        chirality: BTreeMap<String, String>,
        version: String,
    ) -> Self {
        AdmissionRecord {
            fingerprint: Some(fingerprint),
            entries,
            rows,
            chirality,
            version,
            legacy: None,
        }
    }

    /// A record that holds only the oracle's boolean.
    pub fn legacy(passed: bool) -> Self {
        AdmissionRecord {
            fingerprint: None,
            entries: Vec::new(),
            rows: Vec::new(),
            chirality: BTreeMap::new(),
            version: "oracle boolean".into(),
            legacy: Some(passed),
        }
    }

    /// Whether this is a legacy (boolean) record.
    pub fn is_legacy(&self) -> bool {
        self.legacy.is_some()
    }

    /// The decision: the rows O1-O3 ran and passed, and every recommended row that ran passed too.
    pub fn passed(&self) -> bool {
        if let Some(b) = self.legacy {
            return b;
        }
        let required = ["O1", "O2", "O3"]
            .iter()
            .all(|c| self.rows.iter().any(|r| r.condition == *c && r.required));
        required && self.rows.iter().all(AdmissionRow::passed)
    }

    /// The failures of every row, one line each.
    pub fn failures(&self) -> Vec<String> {
        self.rows
            .iter()
            .flat_map(|r| {
                r.failures
                    .iter()
                    .map(move |f| format!("{}: {f}", r.condition))
            })
            .collect()
    }
}

/// A C10 (a') record: the ghost-number-0 classes of order `order` on which
/// `E<order>` is recorded zero by structure instead of computed, with the
/// admission record and the C12 witness it rests on.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StructuralZero {
    /// The order `L`.
    pub order: u32,
    /// The classes (sorted).
    pub classes: Vec<Vec<String>>,
    /// The admission check (`None`: missing).
    pub admission: Option<AdmissionRecord>,
    /// The C12 witness (`None`: missing or not a witness).
    pub witness: Option<TagWitness>,
    /// Free text.
    pub detail: String,
    pub(crate) witness_text: Option<String>,
}

impl StructuralZero {
    /// A record.
    pub fn new(
        order: u32,
        classes: Vec<Vec<String>>,
        admission: Option<AdmissionRecord>,
        witness: Option<TagWitness>,
    ) -> Self {
        StructuralZero {
            order,
            classes: classes.iter().map(|c| sorted(c)).collect(),
            admission,
            witness,
            detail: String::new(),
            witness_text: None,
        }
    }

    /// Reads a record (the oracle's JSON: `admission` a boolean or null; or
    /// this crate's: `admission` the full record; `witness` an object, or
    /// anything else, which is kept as "not a witness"; [`Self::problem`]
    /// then refuses it). A store reads its records with
    /// [`Self::from_store_json`], which accepts only the full form.
    pub fn from_json(v: &Value) -> Result<Self> {
        let order = v["order"]
            .as_u64()
            .and_then(|o| u32::try_from(o).ok())
            .ok_or_else(|| input("a structural-zero record needs an order"))?;
        let classes = v["classes"]
            .as_array()
            .into_iter()
            .flatten()
            .map(|c| {
                c.as_array()
                    .into_iter()
                    .flatten()
                    .map(|x| x.as_str().unwrap_or("").to_owned())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let admission = match v.get("admission") {
            Some(Value::Bool(b)) => Some(AdmissionRecord::legacy(*b)),
            Some(a @ Value::Object(_)) => Some(AdmissionRecord::from_json(a)?),
            _ => None,
        };
        let (witness, witness_text) = match v.get("witness") {
            Some(w @ Value::Object(_)) => (Some(TagWitness::from_json(w)?), None),
            Some(other) => (None, Some(other.to_string())),
            None => (None, None),
        };
        let mut z = StructuralZero::new(order, Vec::new(), admission, witness);
        z.classes = classes.iter().map(|c| sorted(c)).collect();
        z.detail = v
            .get("detail")
            .and_then(Value::as_str)
            .unwrap_or("")
            .to_owned();
        z.witness_text = witness_text;
        Ok(z)
    }

    /// Why the record is not valid on its own (`None`: valid).
    pub fn problem(&self) -> Option<String> {
        match &self.admission {
            Some(a) if a.passed() => {}
            Some(a) => {
                return Some(format!(
                    "the admission check did not pass ({})",
                    if a.is_legacy() {
                        "admission False".to_owned()
                    } else {
                        a.failures().join("; ")
                    }
                ));
            }
            None => return Some("the admission check did not pass (admission None)".into()),
        }
        let Some(w) = &self.witness else {
            return Some(format!(
                "no C12 witness (a TagWitness of check_tag_witness is needed, got {})",
                self.witness_text.as_deref().unwrap_or("None")
            ));
        };
        if !w.clean() {
            return Some(format!(
                "the C12 witness has violations: {}",
                w.violations.join("; ")
            ));
        }
        if w.graphs < 1 {
            return Some("the C12 witness checked no graph".into());
        }
        let have: BTreeSet<u32> = w.orders.iter().copied().collect();
        let missing: Vec<u32> = (1..=self.order).filter(|o| !have.contains(o)).collect();
        if !missing.is_empty() {
            return Some(format!(
                "the C12 witness has no graph of the orders {missing:?} (every order 1..{} is needed)",
                self.order
            ));
        }
        if self.classes.is_empty() {
            return Some("the record names no class".into());
        }
        if let Some(c) = self.classes.iter().find(|c| c.len() < 2) {
            return Some(format!(
                "the class {c:?} has fewer than two legs (a one-leg class carries no remainder)"
            ));
        }
        let set: BTreeSet<&Vec<String>> = self.classes.iter().collect();
        if set.len() != self.classes.len() {
            return Some("the record lists a class twice".into());
        }
        None
    }

    /// Valid on its own.
    pub fn valid(&self) -> bool {
        self.problem().is_none()
    }
}

impl AdmissionRow {
    /// The JSON (`passed` is written for the reader and checked on reading).
    pub fn to_json(&self) -> Value {
        let mut o = Map::new();
        o.insert("condition".into(), Value::from(self.condition.clone()));
        o.insert("required".into(), Value::Bool(self.required));
        o.insert("rules".into(), Value::from(self.rules));
        o.insert("summands".into(), Value::from(self.summands));
        o.insert("legs".into(), Value::from(self.legs));
        o.insert("failures".into(), Value::from(self.failures.clone()));
        o.insert("passed".into(), Value::Bool(self.passed()));
        Value::Object(o)
    }

    /// Reads a row with exactly the fields of [`Self::to_json`]; a row other
    /// than O1-O3 (required) or O4, `E<L>` (recommended), a row whose
    /// `required` flag disagrees with that, and a `passed` that disagrees with
    /// the failures are refused.
    pub fn from_json(v: &Value) -> Result<Self> {
        let what = "admission row";
        let o = exact_fields(
            v,
            &[
                "condition",
                "required",
                "rules",
                "summands",
                "legs",
                "failures",
                "passed",
            ],
            what,
        )?;
        let condition = o["condition"]
            .as_str()
            .ok_or_else(|| input(format!("{what}: condition is a string")))?
            .to_owned();
        let count = |f: &str| -> Result<usize> {
            o[f].as_u64()
                .map(|x| x as usize)
                .ok_or_else(|| input(format!("{what} {condition}: {f} is a count")))
        };
        let row = AdmissionRow {
            required: o["required"]
                .as_bool()
                .ok_or_else(|| input(format!("{what} {condition}: required is a boolean")))?,
            rules: count("rules")?,
            summands: count("summands")?,
            legs: count("legs")?,
            failures: strings(&o["failures"], what)?,
            condition,
        };
        let required = matches!(row.condition.as_str(), "O1" | "O2" | "O3");
        let known = required
            || row.condition == "O4"
            || row
                .condition
                .strip_prefix('E')
                .is_some_and(|l| !l.is_empty() && l.chars().all(|c| c.is_ascii_digit()));
        if !known {
            return Err(input(format!("{what}: unknown row {:?}", row.condition)));
        }
        if row.required != required {
            return Err(input(format!(
                "{what} {}: required = {} (O1-O3 are required, O4 and E<L> recommended)",
                row.condition, row.required
            )));
        }
        if o["passed"].as_bool() != Some(row.passed()) {
            return Err(input(format!(
                "{what} {}: passed = {} disagrees with its failures {:?}",
                row.condition, o["passed"], row.failures
            )));
        }
        Ok(row)
    }
}

impl AdmissionRecord {
    /// The full record as JSON (a legacy boolean record cannot be written).
    ///
    /// # Errors
    ///
    /// A legacy record.
    pub fn to_json(&self) -> Result<Value> {
        let fp = match (&self.fingerprint, self.legacy) {
            (Some(f), None) => f.clone(),
            _ => {
                return Err(input(
                    "an admission record without a fingerprint (a bare boolean) is never written",
                ));
            }
        };
        let mut o = Map::new();
        o.insert("model_fingerprint".into(), Value::from(fp));
        o.insert("entries".into(), Value::from(self.entries.clone()));
        o.insert(
            "rows".into(),
            Value::Array(self.rows.iter().map(AdmissionRow::to_json).collect()),
        );
        o.insert(
            "chirality".into(),
            Value::Object(
                self.chirality
                    .iter()
                    .map(|(f, c)| (f.clone(), Value::from(c.clone())))
                    .collect(),
            ),
        );
        o.insert("version".into(), Value::from(self.version.clone()));
        Ok(Value::Object(o))
    }

    /// Reads the full record: exactly the fields of [`Self::to_json`], every
    /// row valid ([`AdmissionRow::from_json`]), each row once, the chirality
    /// table of strings.
    pub fn from_json(v: &Value) -> Result<Self> {
        let what = "admission record";
        let o = exact_fields(
            v,
            &[
                "model_fingerprint",
                "entries",
                "rows",
                "chirality",
                "version",
            ],
            what,
        )?;
        let text = |f: &str| -> Result<String> {
            o[f].as_str()
                .map(str::to_owned)
                .ok_or_else(|| input(format!("{what}: {f} is a string")))
        };
        let rows: Vec<AdmissionRow> = o["rows"]
            .as_array()
            .ok_or_else(|| input(format!("{what}: rows is a list")))?
            .iter()
            .map(AdmissionRow::from_json)
            .collect::<Result<_>>()?;
        let mut seen = BTreeSet::new();
        for r in &rows {
            if !seen.insert(r.condition.clone()) {
                return Err(input(format!("{what}: row {} twice", r.condition)));
            }
        }
        let chirality = o["chirality"]
            .as_object()
            .ok_or_else(|| input(format!("{what}: chirality is an object")))?
            .iter()
            .map(|(f, c)| {
                c.as_str()
                    .map(|c| (f.clone(), c.to_owned()))
                    .ok_or_else(|| {
                        input(format!("{what}: the chirality of {f} is a string, got {c}"))
                    })
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(AdmissionRecord {
            fingerprint: Some(text("model_fingerprint")?),
            entries: strings(&o["entries"], what)?,
            rows,
            chirality,
            version: text("version")?,
            legacy: None,
        })
    }
}

impl StructuralZero {
    /// The full record as JSON, as a store writes it: `order`, `classes`,
    /// `admission` (the full record), `witness`, `detail`.
    ///
    /// # Errors
    ///
    /// A record without an admission record, with a legacy one, or without a
    /// witness.
    pub fn to_json(&self) -> Result<Value> {
        let admission = self
            .admission
            .as_ref()
            .ok_or_else(|| input("a structural-zero record without its admission record"))?
            .to_json()?;
        let witness = self
            .witness
            .as_ref()
            .ok_or_else(|| input("a structural-zero record without its C12 witness"))?
            .to_json();
        let mut o = Map::new();
        o.insert("order".into(), Value::from(self.order));
        o.insert(
            "classes".into(),
            Value::Array(
                self.classes
                    .iter()
                    .map(|c| Value::from(c.clone()))
                    .collect(),
            ),
        );
        o.insert("admission".into(), admission);
        o.insert("witness".into(), witness);
        o.insert("detail".into(), Value::from(self.detail.clone()));
        Ok(Value::Object(o))
    }

    /// Reads a record as a store keeps it: exactly the fields of
    /// [`Self::to_json`], the full admission record and the witness required,
    /// every class a list of strings.
    pub fn from_store_json(v: &Value) -> Result<Self> {
        let what = "structural-zero record";
        let o = exact_fields(
            v,
            &["order", "classes", "admission", "witness", "detail"],
            what,
        )?;
        let order = o["order"]
            .as_u64()
            .and_then(|x| u32::try_from(x).ok())
            .ok_or_else(|| input(format!("{what}: order is an integer")))?;
        let classes = o["classes"]
            .as_array()
            .ok_or_else(|| input(format!("{what}: classes is a list")))?
            .iter()
            .map(|c| strings(c, what))
            .collect::<Result<Vec<_>>>()?;
        let mut z = StructuralZero::new(
            order,
            classes,
            Some(AdmissionRecord::from_json(&o["admission"])?),
            Some(TagWitness::from_json(&o["witness"])?),
        );
        z.detail = o["detail"]
            .as_str()
            .ok_or_else(|| input(format!("{what}: detail is a string")))?
            .to_owned();
        Ok(z)
    }
}
