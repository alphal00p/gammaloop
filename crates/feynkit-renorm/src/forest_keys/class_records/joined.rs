//! One class of an order that was computed in two campaigns ([`crate::campaign_join`]) as ONE record: the sum of the
//! two, made here and nowhere else.
//!
//! The document ([`JOINED_CLASS_SCHEMA`]) states the sum and what it is made of, so that a second program can calculate
//! it again: the weight of each campaign, both class records by digest, and for a campaign without a graph of the class
//! the proof of emptiness of its plan. The closing reads the same sum ([`ClassRecordSource::add_joined`]) and names
//! the digest of the document.
//!
//! A value of the sum is the text of campaign A's value, a plus sign and the text of campaign B's, or the one text there
//! is. It is not simplified: two values that cancel stay a value, and only a key that is zero in every record that has
//! it is among `keys_zero`.

use std::collections::BTreeSet;

use serde_json::json;

use super::*;
use crate::group_plan::plan3::{ClassStatus, Plan3, Plan3Class};
use crate::index_model::canonical_json_bytes;
use crate::networks::formats::{ClassKey, ZeroKey, keys_json, zero_keys_json};

/// The schema of the document of a joined class.
pub const JOINED_CLASS_SCHEMA: &str = "gamma5.joined-class/1";

/// What one campaign gives to a class.
#[derive(Clone, Copy)]
pub struct Half<'r, 'm> {
    /// Its class records, read on its own model file.
    pub records: &'r ClassRecordSource<'m>,
    /// The class in its plan.
    pub row: &'r Plan3Class,
    /// The sha256 of its plan.
    pub plan_sha256: &'r str,
}

fn differ(class: &[String], what: &str) -> KeyError {
    KeyError::Record(format!("JoinRecordsDiffer: class {}: {what} (never added; refused)", class.join(" ")))
}

impl<'r, 'm> Half<'r, 'm> {
    /// The campaign of the plan `plan` with the digest `plan_sha256`, at the class `id`.
    ///
    /// # Errors
    ///
    /// `JoinRecordsDiffer`: the plan has no such class.
    pub fn of_plan(
        records: &'r ClassRecordSource<'m>,
        (plan, plan_sha256): (&'r Plan3, &'r str),
        id: &str,
    ) -> Result<Self, KeyError> {
        let row = plan.classes.iter().find(|c| c.id == id);
        let row = row.ok_or_else(|| differ(&[id.to_owned()], &format!("the plan {plan_sha256} has no such class")))?;
        Ok(Self { records, row, plan_sha256 })
    }

    /// The record of `class`, with the graphs that the plan counts. `None`: the plan proves that there is none.
    fn record(&self, class: &[String], campaign: &str) -> Result<Option<&'r ReadRecord>, KeyError> {
        let (record, planned) = (self.records.records.get(class), self.row.total());
        let graphs = record.map_or(0, |r| r.rec.graphs.len());
        let id = record.is_none_or(|r| r.rec.header.class == self.row.id);
        let empty = self.row.status == Some(ClassStatus::ProvedEmpty) && self.row.proof.is_some();
        // a class without a component tuple has no count, and its proof stands in the plan
        if !id || graphs != planned.unwrap_or(0) || (record.is_none() && !empty) {
            return Err(differ(
                class,
                &format!("the plan of {campaign} has the row {} with {planned:?} graphs, proved empty: {empty}, the record {graphs} graphs", self.row.id),
            ));
        }
        Ok(record)
    }

    fn stated(&self, record: Option<&ReadRecord>) -> Value {
        let mut v = json!({"weight": 1, "plan_sha256": self.plan_sha256, "model_sha256": self.records.model_file_sha256,
            "graphs": record.map_or(0, |r| r.rec.graphs.len())});
        match (record, &self.row.proof) {
            (Some(r), _) => v["class_record_sha256"] = json!(r.sha256),
            (None, Some(proof)) => {
                v["proved_empty"] = proof.clone();
                v["proof_sha256"] = json!(crate::group_graphs::sha256_hex(&canonical_json_bytes(proof)));
            }
            (None, None) => {}
        }
        v
    }
}

/// The keys of the sum, and those that are zero in every record that has them.
fn sum(records: [Option<&ReadRecord>; 2]) -> (Vec<ClassKey>, Vec<ZeroKey>) {
    type Place = (usize, BTreeMap<String, u32>, Option<String>);
    let mut keys: BTreeMap<(u32, u32), BTreeMap<Place, (String, u64)>> = BTreeMap::new();
    let mut zeros: BTreeSet<((u32, u32), Place)> = BTreeSet::new();
    for rec in records.into_iter().flatten().map(|r| &r.rec) {
        for key in &rec.keys {
            let per = keys.entry((key.r, key.k)).or_default();
            for v in &key.by_invariant {
                // a record has one value at a place (its reader refuses a second)
                let (value, terms) = per.entry((v.j, v.dimension_factor.clone(), v.flavour.clone())).or_default();
                if !value.is_empty() {
                    value.push('+');
                }
                value.push_str(&v.value);
                *terms += v.terms;
            }
        }
        zeros.extend(rec.keys_zero_in_sum.iter().map(|z| ((z.r, z.k), (z.j, z.dimension_factor.clone(), z.flavour.clone()))));
    }
    zeros.retain(|(key, place)| !keys.get(key).is_some_and(|per| per.contains_key(place)));
    let by_invariant = |per: BTreeMap<Place, (String, u64)>| {
        let value = |((j, dimension_factor, flavour), (value, terms))| InvariantValue { j, dimension_factor, flavour, value, terms };
        per.into_iter().map(value).collect()
    };
    let zero = |((r, k), (j, dimension_factor, flavour))| ZeroKey { r, k, j, dimension_factor, flavour };
    (
        keys.into_iter().map(|((r, k), per)| ClassKey { r, k, by_invariant: by_invariant(per) }).collect(),
        zeros.into_iter().map(zero).collect(),
    )
}

/// Refuses two records that are not of one class in one order, form and basis, on the same legs.
fn same_class(class: &[String], a: &ReadRecord, b: &ReadRecord) -> Result<(), KeyError> {
    let (x, y) = (&a.rec.header, &b.rec.header);
    let (legs, ratio, basis) = (x.legs == y.legs, x.loop_ratio == y.loop_ratio, a.rec.basis == b.rec.basis);
    if x.order == y.order && a.form() == b.form() && legs && ratio && basis {
        return Ok(());
    }
    Err(differ(
        class,
        &format!(
            "orders {} and {}, forms {:?} and {:?}, the same legs: {legs}, one loop ratio: {ratio}, one basis: {basis}",
            x.order,
            y.order,
            a.form(),
            b.form()
        ),
    ))
}

impl<'m> ClassRecordSource<'m> {
    /// Refuses `a`'s values on this source's model file unless both files read them alike: every name in a value that
    /// either file defines, the factor whose slots may stand in a value, the declared groups, the tag, the multiplicity.
    fn reads_alike(&self, a: &Self, class: &[String], record: &ReadRecord) -> Result<(), KeyError> {
        let values = record.rec.keys.iter().flat_map(|k| &k.by_invariant);
        let names: BTreeSet<&str> =
            values.flat_map(|v| v.value.split(|c: char| !(c.is_alphanumeric() || c == '_'))).collect();
        let other: Vec<&str> = names.into_iter().filter(|n| self.couplings.get(n) != a.couplings.get(n)).collect();
        let model = |s: &Self| (s.native.clone(), s.declared.clone(), s.tag.clone(), s.multiplicity().map(str::to_owned));
        if other.is_empty() && model(self) == model(a) {
            return Ok(());
        }
        Err(differ(class, &format!("the two model files do not read the values of campaign A alike, names: {other:?}")))
    }

    /// The document of `class` from both campaigns, `[A, B]`; this source reads the final model, campaign B's. A class
    /// with graphs in both is added as the record of its sum. One with graphs in one campaign is not: it is read from
    /// its own source. The document says so by its two halves.
    ///
    /// The closing has no channel for a declared constant yet. Until it has one, a value with such a constant is refused
    /// in either half, not even added where the constants would cancel.
    ///
    /// # Errors
    ///
    /// `JoinRecordsDiffer`; `ConstantChannelClosingOwed`; [`Self::class_atoms`]'s of either record.
    pub fn add_joined(&mut self, class: &[String], [a, b]: [Half<'_, 'm>; 2]) -> Result<String, KeyError> {
        let records = [a.record(class, "campaign A")?, b.record(class, "campaign B")?];
        let one = records[1].or(records[0]).ok_or_else(|| differ(class, "no record of either campaign"))?;
        if let [Some(x), Some(y)] = records {
            same_class(class, x, y)?;
            self.reads_alike(a.records, class, x)?;
        }
        let legs = crate::functional::standard_legs(self.model.fields(), class).map_err(|e| tr(e.to_string()))?;
        for (half, _) in [a, b].iter().zip(records).filter(|(_, r)| r.is_some()) {
            half.records.by_invariant(class, &legs, Constants::Refused)?;
        }
        let (keys, keys_zero_in_sum) = sum(records);
        let h = &one.rec.header;
        let doc = json!({
            "schema": JOINED_CLASS_SCHEMA, "class": h.class, "order": h.order,
            "legs": h.legs.iter().map(ClassLeg::to_json).collect::<Vec<_>>(),
            "loop_ratio": h.loop_ratio, "basis_sha256": one.rec.basis.content_sha256(),
            "campaign_a": a.stated(records[0]), "campaign_b": b.stated(records[1]),
            "keys": keys_json(&keys), "keys_zero": zero_keys_json(&keys_zero_in_sum),
        });
        if let [Some(x), Some(y)] = records {
            let graphs = [x, y].iter().flat_map(|r| r.rec.graphs.clone()).collect();
            let rec = ClassRecord { keys, keys_zero_in_sum, graphs, ..y.rec.clone() };
            // the record has no bytes of its own: its digest is the document's
            let sha256 = crate::group_graphs::sha256_hex(&bytes(&doc));
            self.records.insert(class.to_vec(), ReadRecord { rec, sha256, words: y.words.clone() });
        }
        Ok(String::from_utf8(bytes(&doc)).expect("JSON is UTF-8"))
    }
}

/// The bytes of the document's file: canonical JSON and a line end.
fn bytes(doc: &Value) -> Vec<u8> {
    let mut bytes = canonical_json_bytes(doc);
    bytes.push(b'\n');
    bytes
}
