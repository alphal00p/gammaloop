//! The admission check of a ONE-LEG ghost-number-1 class whose readouts are
//! predicted zero: the abelian ghost alone, `(gh_B,)`, at order 2 (the lemma:
//! `ST(F)` has no coordinate on `∫ c_B` for a ghost-number-conserving,
//! Lorentz-invariant F that is neutral under the rigid U(1) rotating each Dirac
//! multiplet with its sterile partner, so `X_l[∫ c_B] = 0` and the tree side on
//! `(gh_B,)` is 0).
//!
//! The check reads the ENGINE's per-graph records (`records.jsonl` of a
//! `renormalize --records` run: per graph its `id`, `status`,
//! `parameter_monomial` and keys `{k, r, value}`, the coefficient of
//! `eta^r eps^-k`) and decides every statement by VALUE: each value is parsed
//! into an atom, sums are formed on atoms, and a statement holds when the
//! expanded atom is zero. No text is compared and no charge is read (the
//! grouping uses the record's own `parameter_monomial`, and the graph's kind
//! is read from its lines in the DOT through the particle's multiplet field
//! of the reverse map; the model's `charge` and `y_charge` attributes are not
//! used).
//!
//! Levels, per graph unless named otherwise (order 2, keys `(r, k)`):
//! - `evanescent`: `c[0,1] = c[0,2] = 0` (Delta_1 is purely hatted and at zero
//!   external momentum every hatted object closes into `dh = -2 eta`, so no
//!   term survives at `eta = 0`; the step (2) / C3 statement on this class).
//! - `all_keys_zero`: every key is zero (required of a graph whose exchanged
//!   boson is a gauge field: no physical mass, so a counterterm polynomial of
//!   mass dimension 4 at `p = 0` must vanish once the auxiliary masses drop).
//! - `diagonal`: `pole(2) = c[0,2]`, `pole(1) = c[0,1] + c[1,2]` and
//!   `finite = c[1,1] + c[2,2]` are zero for the graph alone.
//! - per parameter monomial (the graphs sharing one `parameter_monomial`; for
//!   the Yukawa graphs the pair "breaking vertex on the doublet line / on the
//!   singlet line of the same loop"): the three diagonal sums.
//! - per kind (the graphs of one [`Kind`]: the Yukawa pair `{scalar,
//!   fermions}`, or all graphs exchanging one gauge boson), grouped by the
//!   graphs' lines and so independent of the values (the engine writes the
//!   parameter monomial `1` for a record without keys): the three diagonal sums.
//! - class: the three diagonal sums over every graph (the readouts C2 and
//!   `X_2` read; with the tree side zero they must vanish).
//!
//! Keys that no level constrains (`(1,1)` or `(2,2)` alone, `(2,1)`) are
//! reported, not judged; the graphs with a non-zero key of `r = 2` are listed
//! (a positive control that the engine writes two powers of the tag).

use std::collections::{BTreeMap, BTreeSet};

use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};

use crate::group_graphs::{GroupError, Scheme, dot};

/// The namespace in which record values are parsed (that of
/// [`crate::forest_keys`]).
const NAMESPACE: &str = "feynkit_renorm_forest";

/// A refusal of the check, by name.
#[derive(Debug, thiserror::Error)]
pub enum OnePointError {
    #[error("record line {line}: {message}")]
    Record { line: usize, message: String },
    #[error("graph {id}: {message}")]
    Graph { id: String, message: String },
    #[error("{0}")]
    Dot(#[from] GroupError),
}

/// The kind of a two-loop graph of the class: the field of its boson line.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    /// A gauge field (`B`, `W`, `G`) is exchanged.
    Gauge(String),
    /// A scalar is exchanged (a Yukawa graph): the scalar field and the two
    /// fermion multiplets of the loop.
    Yukawa {
        scalar: String,
        fermions: Vec<String>,
    },
    /// Anything else (one loop, several bosons): reported, judged at class level only.
    Other(String),
}

/// One graph's keys, parsed.
#[derive(Debug, Clone)]
pub struct GraphKeys {
    pub id: String,
    pub loops: u64,
    pub parameter_monomial: String,
    pub kind: Kind,
    /// `(r, k)` -> the value (expanded).
    pub keys: BTreeMap<(i64, i64), Atom>,
}

fn expanded_is_zero(a: &Atom) -> bool {
    a.expand().is_zero()
}

fn sum_of<'a>(atoms: impl Iterator<Item = &'a Atom>) -> Atom {
    let mut s = Atom::Zero;
    for a in atoms {
        s += a.clone();
    }
    s.expand()
}

impl GraphKeys {
    fn key(&self, r: i64, k: i64) -> Atom {
        self.keys.get(&(r, k)).cloned().unwrap_or(Atom::Zero)
    }
    /// `pole(2)`, `pole(1)`, `finite` of order 2.
    pub fn diagonal(&self) -> [Atom; 3] {
        [
            self.key(0, 2),
            sum_of([self.key(0, 1), self.key(1, 2)].iter()),
            sum_of([self.key(1, 1), self.key(2, 2)].iter()),
        ]
    }
}

/// The kind of a graph from its DOT: the fields (reverse map) of its internal
/// lines; a boson line is a line whose field is not a fermion multiplet of the
/// loop (`fermions`: the fields of the Grassmann-odd particles).
pub fn kind_of(text: &str, scheme: &Scheme, odd: &BTreeSet<String>) -> Result<Kind, OnePointError> {
    let g = dot::parse(text)?;
    let mut bosons = BTreeSet::new();
    let mut fermions = BTreeSet::new();
    for (_, _, at) in &g.edges {
        if at.get("external").is_some_and(|e| e != "null") {
            continue;
        }
        let p = at
            .get("particle")
            .ok_or_else(|| GroupError::Dot("an edge without particle".into()))?;
        let info = scheme
            .particles
            .get(p)
            .ok_or_else(|| GroupError::UnknownParticle(p.clone()))?;
        let base = if info.pdg < 0 {
            info.antiname.clone()
        } else {
            p.clone()
        };
        let field = scheme
            .particles
            .get(&base)
            .and_then(|i| i.field.clone())
            .ok_or_else(|| GroupError::Dot(format!("particle {base} has no multiplet field")))?;
        if odd.contains(&base) {
            fermions.insert(field);
        } else {
            bosons.insert(field);
        }
    }
    let bosons: Vec<String> = bosons.into_iter().collect();
    Ok(match bosons.as_slice() {
        [b] if ["B", "W", "G"].contains(&b.as_str()) => Kind::Gauge(b.clone()),
        [s] => Kind::Yukawa {
            scalar: s.clone(),
            fermions: fermions.into_iter().collect(),
        },
        other => Kind::Other(format!("{other:?}")),
    })
}

/// Reads the engine's `records.jsonl` (every line one graph). A record whose
/// status is not `ok` is refused by name; a key value that does not parse is
/// refused.
pub fn read_records(
    text: &str,
    kind: &dyn Fn(&str) -> Result<Kind, OnePointError>,
) -> Result<Vec<GraphKeys>, OnePointError> {
    let mut out: BTreeMap<String, GraphKeys> = BTreeMap::new();
    for (n, line) in text
        .lines()
        .enumerate()
        .filter(|(_, l)| !l.trim().is_empty())
    {
        let bad = |m: &str| OnePointError::Record {
            line: n + 1,
            message: m.to_owned(),
        };
        let v: Value = serde_json::from_str(line).map_err(|e| bad(&e.to_string()))?;
        let id = v["id"].as_str().ok_or_else(|| bad("no id"))?.to_owned();
        if v["status"].as_str() != Some("ok") {
            return Err(OnePointError::Graph {
                id,
                message: format!("status {}", v["status"]),
            });
        }
        let mut keys = BTreeMap::new();
        for key in v["keys"].as_array().ok_or_else(|| bad("no keys"))? {
            let r = key["r"].as_i64().ok_or_else(|| bad("key without r"))?;
            let k = key["k"].as_i64().ok_or_else(|| bad("key without k"))?;
            let text = key["value"]
                .as_str()
                .ok_or_else(|| bad("key without value"))?;
            let atom = Atom::parse(text, NAMESPACE, Default::default())
                .map_err(|e| bad(&format!("value of ({r},{k}) does not parse: {e}")))?;
            let previous = keys.insert((r, k), atom.expand());
            if previous.is_some() {
                return Err(bad(&format!("key ({r},{k}) twice")));
            }
        }
        let g = GraphKeys {
            kind: kind(&id)?,
            id: id.clone(),
            loops: v["loops"].as_u64().ok_or_else(|| bad("no loops"))?,
            parameter_monomial: v["parameter_monomial"].as_str().unwrap_or("").to_owned(),
            keys,
        };
        // a resumed run may repeat a graph: the last record counts, and must agree
        if let Some(old) = out.get(&g.id) {
            let same = old.keys.len() == g.keys.len()
                && old.keys.iter().all(|(k, a)| {
                    g.keys
                        .get(k)
                        .is_some_and(|b| expanded_is_zero(&sum_of([a.clone(), -b.clone()].iter())))
                });
            if !same {
                return Err(bad("a graph recorded twice with different keys"));
            }
        }
        out.insert(g.id.clone(), g);
    }
    Ok(out.into_values().collect())
}

fn diag_json(d: &[Atom; 3]) -> Value {
    json!({
        "pole2_zero": expanded_is_zero(&d[0]),
        "pole1_zero": expanded_is_zero(&d[1]),
        "finite_zero": expanded_is_zero(&d[2]),
    })
}

/// The report of every level (module documentation) and the verdict
/// `admitted`: every graph `evanescent`, every gauge graph `all_keys_zero`,
/// every parameter monomial's and the class's diagonal sums zero.
pub fn check(graphs: &[GraphKeys]) -> Value {
    let mut per_graph = Vec::new();
    let mut ok = !graphs.is_empty();
    let mut r2 = Vec::new();
    for g in graphs {
        let evanescent = expanded_is_zero(&g.key(0, 1)) && expanded_is_zero(&g.key(0, 2));
        let all_zero = g.keys.values().all(expanded_is_zero);
        let gauge = matches!(g.kind, Kind::Gauge(_));
        ok &= evanescent && (!gauge || all_zero);
        let nonzero: Vec<String> = g
            .keys
            .iter()
            .filter(|(_, a)| !expanded_is_zero(a))
            .map(|((r, k), _)| format!("({r},{k})"))
            .collect();
        if g.keys
            .iter()
            .any(|((r, _), a)| *r == 2 && !expanded_is_zero(a))
        {
            r2.push(g.id.clone());
        }
        per_graph.push(json!({
            "id": g.id, "loops": g.loops, "kind": format!("{:?}", g.kind),
            "parameter_monomial": g.parameter_monomial,
            "evanescent": evanescent, "all_keys_zero": all_zero,
            "diagonal": diag_json(&g.diagonal()),
            "nonzero_keys": nonzero,
        }));
    }
    let mut monomials: BTreeMap<&str, Vec<&GraphKeys>> = BTreeMap::new();
    for g in graphs {
        monomials.entry(&g.parameter_monomial).or_default().push(g);
    }
    let mut per_monomial = Vec::new();
    for (m, gs) in &monomials {
        let ds: Vec<[Atom; 3]> = gs.iter().map(|g| g.diagonal()).collect();
        let d: [Atom; 3] = std::array::from_fn(|i| sum_of(ds.iter().map(|x| &x[i])));
        ok &= d.iter().all(expanded_is_zero);
        per_monomial.push(json!({
            "parameter_monomial": m,
            "graphs": gs.iter().map(|g| g.id.clone()).collect::<Vec<_>>(),
            "diagonal": diag_json(&d),
        }));
    }
    // per kind (the Yukawa pair {scalar, fermions}, each gauge boson): the same
    // sums grouped by the graphs' own lines, which does not depend on the
    // values (a record of zero keys has the parameter monomial "1")
    let mut kinds: BTreeMap<String, Vec<&GraphKeys>> = BTreeMap::new();
    for g in graphs {
        kinds.entry(format!("{:?}", g.kind)).or_default().push(g);
    }
    let mut per_kind = Vec::new();
    for (kind, gs) in &kinds {
        let ds: Vec<[Atom; 3]> = gs.iter().map(|g| g.diagonal()).collect();
        let d: [Atom; 3] = std::array::from_fn(|i| sum_of(ds.iter().map(|x| &x[i])));
        ok &= d.iter().all(expanded_is_zero);
        per_kind.push(json!({
            "kind": kind,
            "graphs": gs.iter().map(|g| g.id.clone()).collect::<Vec<_>>(),
            "diagonal": diag_json(&d),
        }));
    }
    let diagonals: Vec<[Atom; 3]> = graphs.iter().map(GraphKeys::diagonal).collect();
    let class: [Atom; 3] = std::array::from_fn(|i| sum_of(diagonals.iter().map(|d| &d[i])));
    ok &= class.iter().all(expanded_is_zero);
    let mut keys_class = BTreeMap::new();
    let all: BTreeSet<(i64, i64)> = graphs.iter().flat_map(|g| g.keys.keys().copied()).collect();
    for (r, k) in all {
        let s = sum_of(graphs.iter().filter_map(|g| g.keys.get(&(r, k))));
        keys_class.insert(format!("({r},{k})"), json!({"zero": expanded_is_zero(&s)}));
    }
    json!({
        "graphs": graphs.len(),
        "admitted": ok,
        "class": {"diagonal": diag_json(&class), "keys": keys_class},
        "per_monomial": per_monomial,
        "per_kind": per_kind,
        "per_graph": per_graph,
        "graphs_with_r2_key": r2,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(id: &str, mono: &str, keys: &[(i64, i64, &str)]) -> String {
        let keys: Vec<Value> = keys
            .iter()
            .map(|(r, k, v)| json!({"r": r, "k": k, "value": v}))
            .collect();
        json!({"id": id, "status": "ok", "loops": 2, "parameter_monomial": mono, "keys": keys})
            .to_string()
    }

    #[test]
    fn levels_decide_by_value() {
        let kind = |id: &str| -> Result<Kind, OnePointError> {
            Ok(if id.starts_with('g') {
                Kind::Gauge("B".into())
            } else {
                Kind::Yukawa {
                    scalar: "H".into(),
                    fermions: vec!["Q".into(), "U".into()],
                }
            })
        };
        // a pair that cancels on the diagonal, single graphs non-zero, an (r=2) key,
        // and a gauge graph with zero keys written as a sum that cancels
        let text = [
            rec(
                "y1",
                "y",
                &[(1, 2, "3*m2^2"), (1, 1, "a"), (2, 2, "-a+b"), (2, 1, "7")],
            ),
            rec("y2", "y", &[(1, 2, "-3*m2^2"), (1, 1, "-b")]),
            rec("g1", "gp", &[(1, 1, "x-x")]),
        ]
        .join("\n");
        let graphs = read_records(&text, &kind).unwrap();
        let r = check(&graphs);
        assert_eq!(r["admitted"], json!(true), "{r:#}");
        assert_eq!(
            r["per_kind"].as_array().unwrap().len(),
            2,
            "the pair and the gauge graph"
        );
        // the pair level does not depend on the monomials: the same pair with the
        // engine's monomial "1" on one graph is still judged as a pair
        let relabelled = [
            rec("y1", "1", &[(1, 2, "3*m2^2")]),
            rec("y2", "y", &[(1, 2, "-2*m2^2")]),
        ]
        .join("\n");
        let pair_report = check(&read_records(&relabelled, &kind).unwrap());
        let pair = &pair_report["per_kind"][0];
        assert_eq!(pair["graphs"].as_array().unwrap().len(), 2);
        assert_eq!(pair["diagonal"]["pole1_zero"], json!(false));
        assert_eq!(pair_report["admitted"], json!(false));
        assert_eq!(r["graphs_with_r2_key"], json!(["y1"]));
        let y1 = r["per_graph"]
            .as_array()
            .unwrap()
            .iter()
            .find(|g| g["id"] == "y1")
            .unwrap();
        assert_eq!(y1["diagonal"]["pole1_zero"], json!(false));
        assert_eq!(y1["diagonal"]["finite_zero"], json!(false));
        // controls: a pair that does not cancel, a gauge graph with a key, a
        // non-evanescent (0,1) key: each refuses
        for bad in [
            vec![
                rec("y1", "y", &[(1, 2, "3")]),
                rec("y2", "y", &[(1, 2, "-2")]),
            ],
            vec![rec("g1", "gp", &[(2, 1, "1")])],
            vec![rec("y1", "y", &[(0, 1, "1"), (1, 2, "-1")])],
        ] {
            let graphs = read_records(&bad.join("\n"), &kind).unwrap();
            assert_eq!(check(&graphs)["admitted"], json!(false));
        }
        // a record that is not ok is refused by name
        let failed = json!({"id": "y9", "status": "refused", "keys": []}).to_string();
        assert!(read_records(&failed, &kind).is_err());
    }
}
