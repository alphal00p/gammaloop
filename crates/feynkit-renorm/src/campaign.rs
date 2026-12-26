//! Which raw records a sum holds, and the verdict that let them into it.
//!
//! A contracted line of a direct run states in its `contraction` the digest of its raw record ([`RAW_LINE_FIELD`]). The
//! class record of a class that the end gate of a campaign judged states in its header the member [`CAMPAIGN_FIELD`]
//! ([`Campaign`]): the verdict and the lists it was summed under, and one digest of all its records
//! ([`records_sha256`]). Beside it stands [`VALUES_OF_FIELD`], what the gate says the values are (the order, the
//! counterterm vertices left out), so that a sum over a part of the diagrams is not taken for the whole class.
//!
//! A contracted line also states the elements of its graph that are free of a logarithm and of the auxiliary mass only
//! on their momentum conservation ([`CLOSED_ELEMENTS_FIELD`]). The class record does not: a list stands beside it.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::direct_verdict::is_sha256_hex;
use crate::group_graphs::sha256_hex;

/// The field of a contracted line's `contraction`: the sha256 of the raw record's line WITHOUT its newline. The gate's
/// tables name a record by `record_sha256`, which is taken with the newline.
pub const RAW_LINE_FIELD: &str = "raw_line_sha256";
/// The field of a contracted line's `contraction`: the elements that the contraction closed ([`ClosedElement`]). A line of
/// a graph without one has no such field.
pub const CLOSED_ELEMENTS_FIELD: &str = "closed_elements";
/// The member of a class header.
pub const CAMPAIGN_FIELD: &str = "campaign";
/// What the values of the sum are, as the gate says it (`order`, `max_vertex_loop_order`).
pub const VALUES_OF_FIELD: &str = "values_of";

/// An element of a graph, a subgraph's counterterm, whose value keeps terms with a mark of an unfinished subtraction (a
/// logarithm, the auxiliary mass, a constant that is not admitted) in a pole. They cancel on the momentum conservation
/// of the element: the contraction showed it, as the second of the two programs that this decision needs.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedElement {
    /// Its place in the record's list.
    pub element: usize,
    /// Its lines.
    pub support: Vec<usize>,
    /// The relations put in, one for each connected part, as `Q(9) = P(1)+Q(6)`.
    pub relations: Vec<String>,
    /// The marked terms, by the mass state and the key of the value they stand in.
    pub closed: Vec<ClosedTerms>,
}

/// The marked terms of one key of an element's value, whose sum is zero.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ClosedTerms {
    pub mass_state: String,
    pub r: u32,
    pub k: u32,
    pub terms: usize,
    /// Beside the relations the sum needed the identities of four dimensions (the exact reduction).
    pub reduced: bool,
}

/// The elements that the `contraction` of a contracted line states as closed.
///
/// # Errors
///
/// `ClosedElements`: a field that does not read, or an entry without a term.
pub fn closed_elements(contraction: &Value) -> Result<Vec<ClosedElement>, String> {
    let Some(stated) = contraction.get(CLOSED_ELEMENTS_FIELD) else { return Ok(Vec::new()) };
    let closed: Vec<ClosedElement> = serde_json::from_value(stated.clone()).map_err(|e| format!("ClosedElements: {e}"))?;
    let empty = |element: &ClosedElement| element.closed.is_empty() || element.closed.iter().any(|closed| closed.terms == 0);
    if closed.is_empty() || closed.iter().any(empty) {
        return Err(format!("ClosedElements: an entry without a term: {stated}"));
    }
    Ok(closed)
}

/// The verdict a class was summed under. Every field is required.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Campaign {
    /// The gate's `verdict.json`.
    pub gate_verdict_sha256: String,
    /// The `reconciliation.json` of that verdict.
    pub reconciliation_sha256: String,
    /// The gate's list of the packs that passed.
    pub passed_packs_sha256: String,
    /// The seal of the graphs.
    pub seal_sha256: String,
    /// The plan of the run.
    pub plan_sha256: String,
    /// The engine that computed the records.
    pub engine_sha256: String,
    /// The program that contracted and summed them.
    pub contract_sha256: String,
    /// The graphs of the class.
    pub graphs: usize,
    /// The packs that hold their records.
    pub packs: usize,
    /// All records of the class ([`records_sha256`]).
    pub records_sha256: String,
}

impl Campaign {
    fn digests(&self) -> [(&'static str, &str); 8] {
        [
            ("gate_verdict_sha256", &self.gate_verdict_sha256),
            ("reconciliation_sha256", &self.reconciliation_sha256),
            ("passed_packs_sha256", &self.passed_packs_sha256),
            ("seal_sha256", &self.seal_sha256),
            ("plan_sha256", &self.plan_sha256),
            ("engine_sha256", &self.engine_sha256),
            ("contract_sha256", &self.contract_sha256),
            ("records_sha256", &self.records_sha256),
        ]
    }
}

/// The digest of a set of records: the sha256 over the lines `<graph> TAB <digest of its line> LF`, by graph as bytes.
/// `records`: the graph and the sha256 of its record's line without the newline.
#[must_use]
pub fn records_sha256(records: &BTreeMap<String, String>) -> String {
    sha256_hex(records.iter().map(|(graph, line)| format!("{graph}\t{line}\n")).collect::<String>().as_bytes())
}

/// The campaign the header of the class document `document` names, `None` if it names none.
///
/// # Errors
///
/// `CampaignMember`: the member without [`VALUES_OF_FIELD`] or the other way round; a field that is missing, unknown or
/// no digest; another number of graphs than the document's; no pack; values of another order, or those of a sample.
pub fn admit_campaign(document: &Value) -> Result<Option<Campaign>, String> {
    let header = &document["header"];
    let bad = |why: String| format!("CampaignMember: class {}: {why}", header["class"]);
    let (campaign, values_of) = match (header.get(CAMPAIGN_FIELD), header.get(VALUES_OF_FIELD)) {
        (None, None) => return Ok(None),
        (Some(campaign), Some(values_of)) => (campaign, values_of),
        _ => return Err(bad(format!("{CAMPAIGN_FIELD} and {VALUES_OF_FIELD} stand together"))),
    };
    let campaign: Campaign = serde_json::from_value(campaign.clone()).map_err(|e| bad(e.to_string()))?;
    if let Some((field, text)) = campaign.digests().into_iter().find(|(_, text)| !is_sha256_hex(text)) {
        return Err(bad(format!("{field} {text:?} is no sha256")));
    }
    let graphs = document["graphs"].as_array().map_or(0, Vec::len);
    if campaign.graphs != graphs || campaign.packs == 0 {
        return Err(bad(format!("{} graphs in {} packs, the record has {graphs} graphs", campaign.graphs, campaign.packs)));
    }
    let values_of: BTreeMap<String, String> = serde_json::from_value(values_of.clone()).map_err(|e| bad(e.to_string()))?;
    if values_of.get("order") != Some(&header["order"].to_string()) || values_of.contains_key("sample") {
        return Err(bad(format!("values of {values_of:?} in a class of order {}", header["order"])));
    }
    Ok(Some(campaign))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// The digest over all records, by hand: sorted as bytes, one line a graph.
    #[test]
    fn the_digest_of_the_records_is_that_of_their_list() {
        let records = BTreeMap::from([("B_B-2".to_owned(), "bb".to_owned()), ("B_B-10".to_owned(), "aa".to_owned())]);
        assert_eq!(records_sha256(&records), sha256_hex(b"B_B-10\taa\nB_B-2\tbb\n"));
    }

    /// What a line does not state is no closed element; an entry says which terms, and nothing that is not known here.
    #[test]
    fn a_closed_element_names_its_terms() {
        let terms = json!({"mass_state": "identified", "r": 0, "k": 1, "terms": 4, "reduced": false});
        let good = json!([{"element": 2, "support": [3, 4], "relations": ["Q(9) = P(1)+Q(6)"], "closed": [terms]}]);
        assert_eq!(closed_elements(&json!({"schema": "s"})), Ok(Vec::new()));
        let read = closed_elements(&json!({"closed_elements": good})).unwrap();
        assert_eq!((read.len(), read[0].element, read[0].closed[0].terms), (1, 2, 4));
        assert_eq!(json!(read), good);
        let refused = |change: &dyn Fn(&mut Value)| {
            let mut stated = good.clone();
            change(&mut stated);
            let why = closed_elements(&json!({"closed_elements": stated})).unwrap_err();
            assert!(why.starts_with("ClosedElements: "), "{why}");
        };
        refused(&|stated| *stated = json!([]));
        refused(&|stated| *stated = Value::Null);
        refused(&|stated| stated[0]["closed"] = json!([]));
        refused(&|stated| stated[0]["closed"][0]["terms"] = json!(0));
        refused(&|stated| stated[0]["more"] = json!(1));
        refused(&|stated| drop(stated[0].as_object_mut().unwrap().remove("relations")));
    }

    #[test]
    fn a_member_with_a_defect_is_refused() {
        let digest = "0".repeat(64);
        let mut member = json!({"graphs": 2, "packs": 1});
        for field in [
            "gate_verdict_sha256", "reconciliation_sha256", "passed_packs_sha256", "seal_sha256", "plan_sha256", "engine_sha256",
            "contract_sha256", "records_sha256",
        ] {
            member[field] = json!(digest);
        }
        let good = json!({"graphs": [{}, {}], "header": {"class": "B_B", "order": 3, "campaign": member,
            "values_of": {"order": "3", "max_vertex_loop_order": "0"}}});
        assert_eq!(admit_campaign(&good).unwrap().unwrap().packs, 1);
        assert_eq!(admit_campaign(&json!({"graphs": [], "header": {"class": "B_B"}})), Ok(None));
        let refused = |change: &dyn Fn(&mut Value)| {
            let mut document = good.clone();
            change(&mut document);
            let why = admit_campaign(&document).unwrap_err();
            assert!(why.starts_with("CampaignMember: "), "{why}");
        };
        let without = |document: &mut Value, at: &str, field: &str| {
            document.pointer_mut(at).unwrap().as_object_mut().unwrap().remove(field).unwrap();
        };
        refused(&|d| without(d, "/header", CAMPAIGN_FIELD));
        refused(&|d| without(d, "/header", VALUES_OF_FIELD));
        for field in member.as_object().unwrap().keys() {
            refused(&|d| without(d, "/header/campaign", field));
        }
        refused(&|d| d["header"]["campaign"]["more"] = json!(1));
        refused(&|d| d["header"]["campaign"]["plan_sha256"] = json!("A".repeat(64)));
        refused(&|d| d["header"]["campaign"]["records_sha256"] = json!(""));
        refused(&|d| d["header"]["campaign"]["graphs"] = json!(3));
        refused(&|d| d["header"]["campaign"]["packs"] = json!(0));
        refused(&|d| d["header"]["values_of"]["order"] = json!("2"));
        refused(&|d| d["header"]["values_of"]["sample"] = json!("some"));
    }
}
