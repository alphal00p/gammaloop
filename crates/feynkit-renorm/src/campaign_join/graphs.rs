//! Check (b) of the join: the graphs of campaign A are the graphs the final model has under the same cut.
//!
//! Both models generate each class under the vertex cut. Two graphs are the same when their content (rules by name,
//! lines, legs and vertex slots: [`content_key`]), symmetry factor and overall factor are. The IDs of the two sides differ
//! always, because an ID contains the digest of the model file; the IDs generated on campaign A's model must be exactly
//! those of its frozen list, otherwise the comparison would not be about its graphs.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use feynkit_graph::FeynmanDiagram;
use feynkit_model::Model;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

use crate::group_graphs::{GroupError, GroupRequest, Scheme, content_key, dot, for_each_graph_streamed_cut};
use crate::group_plan::vertex_cut::VertexCut;

/// The refusal of graph sets that are not one to one.
pub const JOIN_GRAPHS_DIFFER: &str = "JoinGraphsDiffer";
/// The refusal of a frozen list that is not what campaign A's model generates.
pub const JOIN_GRAPH_LIST_NOT_AS: &str = "JoinGraphListNotAs";

/// The digest of (content with slots, symmetry factor, overall factor): 32 bytes per graph, a class can have a million.
type Key = [u8; 32];

/// One class whose graph sets are equal.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClassGraphs {
    /// The class.
    pub class: String,
    /// Its graphs (the same number on both sides).
    pub graphs: usize,
    /// The graph of the final model with the same content, by the ID of campaign A.
    pub partner: BTreeMap<String, String>,
    /// The DOT on the final model of the partner of every graph that was asked for, by the ID of the partner.
    pub dots: BTreeMap<String, String>,
}

impl ClassGraphs {
    /// A row of the proof's `graphs`.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({"class": self.class, "a": self.graphs, "final": self.graphs, "matched": self.partner.len()})
    }
}

/// `[n, m, s]` of an overall factor `AutG(n)^-1 * CouplingsMultiplicity(m) * GrassmannSign(s)`; the generator leaves out
/// `m = 1`. `None`: a factor of another kind or one twice, so the weight of the graph is not known.
fn overall_factor(text: &str) -> Option<[i64; 3]> {
    let mut found = [None; 3];
    for factor in text.split('*') {
        let inverse = factor.strip_prefix('(').and_then(|f| f.strip_suffix(")^(-1)"));
        let call = inverse.unwrap_or(factor).strip_prefix("feynkit_generator_factor::{}::")?;
        let (head, number) = call.strip_suffix(')')?.split_once('(')?;
        let place = match (head, inverse.is_some()) {
            ("AutG", true) => 0,
            ("CouplingsMultiplicity", false) => 1,
            ("GrassmannSign", false) => 2,
            _ => return None,
        };
        if found[place].replace(number.parse().ok()?).is_some() {
            return None;
        }
    }
    Some([found[0]?, found[1].unwrap_or(1), found[2]?])
}

fn key(text: &str, scheme: &Scheme) -> Result<Key, GroupError> {
    let graph = dot::parse(text)?;
    let c = content_key(&graph, scheme, &|rule| Ok(rule.to_owned()))?;
    let factor = graph.graph.get("overall_factor");
    let known = factor.and_then(|f| overall_factor(f));
    let known = known.ok_or_else(|| GroupError::Dot(format!("the overall factor {factor:?} is not of a known form")))?;
    let mut h = Sha256::new();
    h.update(format!("{}\0{}\0{known:?}", c.slot_key, c.symmetry_factor));
    Ok(h.finalize().into())
}

/// The graph IDs of a class by key, and the DOTs of the graphs with a key in `wanted` by ID.
type Keyed = (BTreeMap<Key, BTreeSet<String>>, BTreeMap<String, String>);

/// On one thread. The key is taken where a graph is built, and only a wanted DOT outlives that place: a class can have a
/// million graphs.
fn by_key(model: &Arc<Model>, scheme: &Scheme, request: &GroupRequest, wanted: BTreeSet<Key>) -> Result<Keyed, GroupError> {
    let mut out = Keyed::default();
    let own = scheme.clone();
    let keep = move |_: &FeynmanDiagram, _: &str, dot: String| {
        let k = key(&dot, &own)?;
        Ok((k, wanted.contains(&k).then_some(dot)))
    };
    for_each_graph_streamed_cut(model, scheme, request, VertexCut::LoopOrderZero, 1, keep, &mut |g, (k, dot)| {
        out.1.extend(dot.map(|d| (g.id.clone(), d)));
        out.0.entry(k).or_default().insert(g.id);
        Ok(())
    })?;
    Ok(out)
}

/// The first few names of a list.
fn some<'a>(ids: impl Iterator<Item = &'a String>) -> String {
    ids.take(3).cloned().collect::<Vec<_>>().join(", ")
}

/// Check (b) of one class (module documentation). `frozen`: the IDs of the class in campaign A's frozen networks;
/// `dots_of`: those whose partners are wanted with their DOT.
///
/// # Errors
///
/// [`JOIN_GRAPH_LIST_NOT_AS`], [`JOIN_GRAPHS_DIFFER`], both with counts and the first IDs; a generator's refusal.
pub fn compare_graphs(
    class: &str,
    a: (&Arc<Model>, &Scheme),
    b: (&Arc<Model>, &Scheme),
    request: &GroupRequest,
    frozen: &BTreeSet<String>,
    dots_of: &BTreeSet<String>,
) -> Result<ClassGraphs, String> {
    let side = |(m, s): (&Arc<Model>, &Scheme), wanted: BTreeSet<Key>, what: &str| {
        by_key(m, s, request, wanted).map_err(|e| format!("{JOIN_GRAPHS_DIFFER}: the class {class} on {what}: {e} (refused)"))
    };
    let (of_a, _) = side(a, BTreeSet::new(), "the model of campaign A")?;
    let ids: BTreeSet<&String> = of_a.values().flatten().collect();
    let frozen: BTreeSet<&String> = frozen.iter().collect();
    if ids != frozen {
        return Err(format!(
            "{JOIN_GRAPH_LIST_NOT_AS}: the class {class}: {} graphs are generated and not in the frozen list ({}), {} \
             are in the list and not generated ({}) (refused)",
            ids.difference(&frozen).count(), some(ids.difference(&frozen).copied()),
            frozen.difference(&ids).count(), some(frozen.difference(&ids).copied()),
        ));
    }
    let wanted = of_a.iter().filter(|(_, ids)| !ids.is_disjoint(dots_of)).map(|(k, _)| *k).collect();
    let (of_b, mut dots) = side(b, wanted, "the final model")?;
    let mut partner = BTreeMap::new();
    let (mut only_a, mut only_b) = (Vec::new(), Vec::new());
    for (k, x) in &of_a {
        // graphs of one key have one value, so any pairing among them is right; the numbers must agree
        let y = of_b.get(k);
        partner.extend(x.iter().cloned().zip(y.into_iter().flatten().cloned()));
        only_a.extend(x.iter().skip(y.map_or(0, BTreeSet::len)));
        only_b.extend(y.into_iter().flatten().skip(x.len()));
    }
    only_b.extend(of_b.iter().filter(|(k, _)| !of_a.contains_key(*k)).flat_map(|(_, y)| y));
    if !(only_a.is_empty() && only_b.is_empty()) {
        return Err(format!(
            "{JOIN_GRAPHS_DIFFER}: the class {class}: {} graphs only in campaign A ({}), {} only on the final model \
             ({}) (refused)",
            only_a.len(), some(only_a.iter().copied()), only_b.len(), some(only_b.iter().copied()),
        ));
    }
    // a key can have more graphs than were asked for
    let asked: BTreeSet<&String> = dots_of.iter().filter_map(|id| partner.get(id)).collect();
    dots.retain(|id, _| asked.contains(id));
    Ok(ClassGraphs { class: class.to_owned(), graphs: ids.len(), partner, dots })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::group_graphs::{Legs, for_each_graph_cut};

    /// Two graphs that differ in a factor of the weight have two keys, and a weight with an unknown factor has none.
    #[test]
    fn the_key_holds_the_whole_overall_factor() {
        let mut d: Value = serde_json::from_str(include_str!("../../../feynkit-model/tests/fixtures/schema_v2_example.json")).unwrap();
        for r in d["vertex_rules"].as_array_mut().unwrap() {
            if r["role"].is_null() {
                r["role"] = json!("tree");
            }
            if r["loop_order"].is_null() {
                r["loop_order"] = json!(0);
            }
        }
        d["extensions"]["hepkit_renorm"] = json!({
            "operators": {"S0": {}, "Delta_1": {}, "dS1_GG": {}, "Q_L_G": {}},
            "reverse_map": {"particles": {
                "G": {"field": "G"}, "Q": {"field": "Q"}, "Q~": {"field": "Qbar"}, "ghG": {"field": "ghG"},
                "ghG~": {"field": "ghGbar"}, "rhoG": {"field": "rhoG"}, "RQ": {"field": "RQ"}, "RQ~": {"field": "RQbar"}
            }}
        });
        let text = d.to_string();
        let (scheme, model) = (Scheme::from_text(&text).unwrap(), Arc::new(Model::from_json(&text).unwrap()));
        let legs = Legs::Fields(vec!["Q".into(), "Qbar".into()]);
        let request = GroupRequest { order: 1, legs, empty_reason: None, one_particle_irreducible: true };
        let mut dots = Vec::new();
        for_each_graph_cut(&model, &scheme, &request, VertexCut::Uncut, &mut |g| {
            dots.push(g.dot);
            Ok(())
        })
        .unwrap();
        let dot = &dots[0];
        // the sign of this graph as the generator wrote it, the last factor
        let sign = if dot.contains("GrassmannSign(1)\"") { "GrassmannSign(1)" } else { "GrassmannSign(-1)" };
        let end = format!("{sign}\"");
        assert_eq!(dot.matches(end.as_str()).count(), 1, "{dot}");
        let with = |more: &str| dot.replace(end.as_str(), &format!("{sign}{more}\""));
        let times = |factor: &str| with(&format!("*feynkit_generator_factor::{{}}::{factor}"));
        let of = |text: &str| key(text, &scheme);
        let two = times("CouplingsMultiplicity(2)");
        // what the key held before is the same for both
        let content = |text: &str| content_key(&dot::parse(text).unwrap(), &scheme, &|rule| Ok(rule.to_owned())).unwrap();
        let (a, b) = (content(dot), content(&two));
        assert_eq!((&a.slot_key, a.symmetry_factor, a.sign), (&b.slot_key, b.symmetry_factor, b.sign));
        assert_ne!(of(dot).unwrap(), of(&two).unwrap());
        assert_ne!(of(&two).unwrap(), of(&times("CouplingsMultiplicity(3)")).unwrap());
        assert_eq!(of(dot).unwrap(), of(&times("CouplingsMultiplicity(1)")).unwrap());
        for unknown in [times("InternalFermionLoopSign(-1)"), times("GrassmannSign(1)"), with("*2"), times("AutG(2)")] {
            let e = of(&unknown).unwrap_err().to_string();
            assert!(e.contains("not of a known form"), "{e}");
        }
    }
}
