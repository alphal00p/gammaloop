//! Shared support of the tests of `store` and `writer`: the frozen stores and
//! models of the oracle (`tests/fixtures`, provenance in
//! `tests/fixtures/provenance.json`).
#![allow(dead_code)]

#[allow(unused_imports)]
pub use feynkit_renorm::model_values as values;

use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::Read,
    path::PathBuf,
    sync::Arc,
};

use feynkit_renorm::{
    bases::{AllOrderBasis, AllOrderElement},
    functional::{Density, LocalFunctional},
    spec::Model,
    store::OrderStore,
};
use flate2::read::GzDecoder;
use serde_json::Value;

/// The directory of the exported fixtures.
pub fn fixtures() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// The text of a fixture (`.gz` files are decompressed).
pub fn text(name: &str) -> String {
    let raw = fs::read(fixtures().join(name)).unwrap_or_else(|error| panic!("{name}: {error}"));
    if name.ends_with(".gz") {
        let mut out = String::new();
        GzDecoder::new(raw.as_slice())
            .read_to_string(&mut out)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        out
    } else {
        String::from_utf8(raw).unwrap_or_else(|error| panic!("{name}: {error}"))
    }
}

/// A fixture as JSON.
pub fn json(name: &str) -> Value {
    serde_json::from_str(&text(name)).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// A shipped model.
pub fn model(name: &str) -> Model {
    Model::builtin(name).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// The frozen one-loop store of a model (`sm_one_family` or `sm`).
pub fn frozen_store(model: &Model) -> OrderStore {
    let name = format!("golden/{}_store.json.gz", model.name());
    OrderStore::from_json(model, &text(&name)).unwrap_or_else(|error| panic!("{name}: {error}"))
}

/// The synthetic order-2 store of the oracle's `test_output_orders.py` (target 3, `sm_one_family`).
pub fn order_two_store(model: &Model) -> OrderStore {
    let doc = json("orders/writer_order2.json.gz");
    OrderStore::from_value(model, &doc["store"])
        .unwrap_or_else(|error| panic!("order-2 store: {error}"))
}

/// A store with every entry restricted to the given leg classes (sorted field
/// names); `S0` also keeps every quadratic form (the propagators). Entries
/// left empty are dropped.
pub fn restricted_store(m: &Model, store: &OrderStore, classes: &[&[&str]]) -> OrderStore {
    let want: BTreeSet<Vec<String>> = classes
        .iter()
        .map(|c| {
            let mut v: Vec<String> = c.iter().map(|x| (*x).to_owned()).collect();
            v.sort();
            v
        })
        .collect();
    let mut out = OrderStore::new(store.model(), store.target()).unwrap();
    for e in store.entries() {
        let mut e = e.clone();
        let mut any = false;
        for f in e.laurent.values_mut() {
            let keep: Vec<_> = f
                .density()
                .monomials()
                .unwrap()
                .into_iter()
                .filter(|mo| {
                    let mut fs: Vec<String> =
                        mo.occurrences.iter().map(|o| o.field.clone()).collect();
                    fs.sort();
                    want.contains(&fs) || (e.name == "S0" && fs.len() == 2)
                })
                .collect();
            any |= !keep.is_empty();
            *f = LocalFunctional::integrate(Density::from_monomials(m.fields(), keep).unwrap())
                .unwrap();
        }
        if any {
            out.add(e).unwrap();
        }
    }
    out
}

// ------------------------------------------------------------------------------------------ canonical model files

/// The top-level arguments of a structure factor `Head(a,b,...)`.
fn split_args(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let (mut depth, mut cur) = (0i32, String::new());
    for c in text.chars() {
        match c {
            '(' => {
                depth += 1;
                cur.push(c)
            }
            ')' => {
                depth -= 1;
                cur.push(c)
            }
            ',' if depth == 0 => out.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

/// The top-level factors of a product string.
fn split_factors(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let (mut depth, mut cur) = (0i32, String::new());
    for c in text.chars() {
        match c {
            '(' => {
                depth += 1;
                cur.push(c)
            }
            ')' => {
                depth -= 1;
                cur.push(c)
            }
            '*' if depth == 0 => out.push(std::mem::take(&mut cur)),
            _ => cur.push(c),
        }
    }
    out.push(cur);
    out
}

/// The dummies of a structure: `dummy(n)` in Lorentz structures, negative
/// integers as arguments in colour structures.
fn dummies(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for f in split_factors(text) {
        let Some(open) = f.find('(') else { continue };
        for a in split_args(&f[open + 1..f.len() - 1]) {
            let inner = a
                .strip_prefix("Bar(")
                .or_else(|| a.strip_prefix("Hat("))
                .map(|x| x[..x.len() - 1].to_owned())
                .unwrap_or(a.clone());
            if (inner.starts_with("dummy(") || inner.starts_with('-')) && !out.contains(&inner) {
                out.push(inner);
            }
        }
    }
    out
}

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for i in 0..=p.len() {
            let mut q = p.clone();
            q.insert(i, n - 1);
            out.push(q);
        }
    }
    out
}

/// A structure string up to the names of its dummies and the order of its
/// factors (`Metric` and `Identity` symmetric): every renaming of the dummies
/// is tried and the least sorted form kept.
pub fn canonical_structure(text: &str) -> String {
    let ds = dummies(text);
    let colour = ds.iter().any(|d| d.starts_with('-'));
    let mut best: Option<String> = None;
    for perm in permutations(ds.len().min(7)) {
        let rename = |a: &str| -> String {
            match ds.iter().position(|d| d == a) {
                Some(k) => {
                    if colour {
                        format!("-{}", perm[k] + 1)
                    } else {
                        format!("dummy({})", perm[k] + 1)
                    }
                }
                None => a.to_owned(),
            }
        };
        let mut factors: Vec<String> = split_factors(text)
            .into_iter()
            .map(|f| {
                let Some(open) = f.find('(') else { return f };
                let head = &f[..open];
                let mut args: Vec<String> = split_args(&f[open + 1..f.len() - 1])
                    .into_iter()
                    .map(|a| {
                        for w in ["Bar(", "Hat("] {
                            if let Some(x) = a.strip_prefix(w) {
                                return format!("{w}{})", rename(&x[..x.len() - 1]));
                            }
                        }
                        rename(&a)
                    })
                    .collect();
                if head == "Metric" || head == "Identity" {
                    args.sort();
                }
                format!("{head}({})", args.join(","))
            })
            .collect();
        factors.sort();
        let s = factors.join("*");
        if best.as_ref().is_none_or(|b| s < *b) {
            best = Some(s);
        }
    }
    best.unwrap_or_default()
}

/// The minimal form of a model document ([`feynkit_renorm::rules_min`]), every rule checked.
pub fn minimal(doc: &Value) -> Value {
    let text = serde_json::to_string(doc).unwrap();
    let (out, m) = feynkit_renorm::rules_min::minimise_model_text(&text).expect("minimised");
    assert!(
        m.kept.is_empty() || m.kept.iter().all(|(_, w)| w.starts_with("unreadable")),
        "{:?}",
        m.kept
    );
    serde_json::from_str(&out).unwrap()
}

/// A model document in canonical form: rules as sorted lists of `[colour, Lorentz
/// structure, coupling expression, orders, Laurent block]` (no structure or
/// coupling names), structures and propagator numerators up to dummy names,
/// the operators without `definition`, the extension's operator data only for
/// the writer's own keys.
pub fn canonical_model(doc: &Value) -> Value {
    // rules are compared through their minimal form (crate::rules_min): a function of the
    // rule's exact value, so a file in the oracle's form and the writer's minimal file agree
    let doc = &minimal(doc);
    let mut out = doc.clone();
    let lorentz: std::collections::HashMap<String, (Value, String)> = doc["lorentz_structures"]
        .as_array()
        .unwrap()
        .iter()
        .map(|l| {
            (
                l["name"].as_str().unwrap().to_owned(),
                (
                    l["spins"].clone(),
                    canonical_structure(l["structure"].as_str().unwrap()),
                ),
            )
        })
        .collect();
    let couplings: std::collections::HashMap<String, Value> = doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|c| {
            let mut c = c.clone();
            let name = c["name"].as_str().unwrap().to_owned();
            c.as_object_mut().unwrap().remove("name");
            (name, c)
        })
        .collect();
    let obj = out.as_object_mut().unwrap();
    obj.remove("lorentz_structures");
    obj.remove("couplings");
    let rules: Vec<Value> = doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| {
            let mut triples = Vec::new();
            for (row, colour) in r["couplings"]
                .as_array()
                .unwrap()
                .iter()
                .zip(r["color_structures"].as_array().unwrap())
            {
                for (g, l) in row
                    .as_array()
                    .unwrap()
                    .iter()
                    .zip(r["lorentz_structures"].as_array().unwrap())
                {
                    if let Some(g) = g.as_str() {
                        let (spins, s) = &lorentz[l.as_str().unwrap()];
                        triples.push(serde_json::json!([
                            canonical_structure(colour.as_str().unwrap()),
                            s,
                            spins,
                            couplings[g]
                        ]));
                    }
                }
            }
            triples.sort_by_key(|t| t.to_string());
            let mut r = r.clone();
            let o = r.as_object_mut().unwrap();
            o.remove("color_structures");
            o.remove("lorentz_structures");
            o.remove("couplings");
            o.insert("terms".into(), Value::Array(triples));
            r
        })
        .collect();
    obj.insert("vertex_rules".into(), Value::Array(rules));
    for p in obj.get_mut("propagators").unwrap().as_array_mut().unwrap() {
        let num = p["numerator"].as_str().unwrap().to_owned();
        let mut terms: Vec<String> = num.split('+').map(canonical_structure).collect();
        terms.sort();
        p["numerator"] = Value::String(terms.join("+"));
    }
    for op in obj.get_mut("operators").unwrap().as_array_mut().unwrap() {
        op.as_object_mut().unwrap().remove("definition");
    }
    let ext = obj.get_mut("extensions").unwrap()["hepkit_renorm"]
        .as_object_mut()
        .unwrap();
    if let Some(ops) = ext.get_mut("operators") {
        for (_, a) in ops.as_object_mut().unwrap().iter_mut() {
            a.as_object_mut().unwrap().retain(|k, _| {
                [
                    "laurent_powers",
                    "bookkeeping",
                    "insertion_only",
                    "laurent_keys",
                ]
                .contains(&k.as_str())
            });
        }
    }
    out
}

/// Every difference of two JSON values (at most `limit`), as paths and values.
pub fn differences(a: &Value, b: &Value, path: &str, out: &mut Vec<String>, limit: usize) {
    if out.len() >= limit {
        return;
    }
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            let keys: std::collections::BTreeSet<&String> = x.keys().chain(y.keys()).collect();
            for k in keys {
                match (x.get(k), y.get(k)) {
                    (Some(u), Some(v)) => differences(u, v, &format!("{path}/{k}"), out, limit),
                    (u, v) => out.push(format!("{path}/{k}: {u:?} vs {v:?}")),
                }
            }
        }
        (Value::Array(x), Value::Array(y)) => {
            for (i, (u, v)) in x.iter().zip(y).enumerate() {
                let label = u
                    .get("name")
                    .and_then(|n| n.as_str())
                    .map(|n| format!("{i}:{n}"))
                    .unwrap_or(i.to_string());
                differences(u, v, &format!("{path}/{label}"), out, limit);
            }
            if x.len() != y.len() {
                out.push(format!("{path}: lengths {} vs {}", x.len(), y.len()));
            }
        }
        _ => {
            if a != b {
                out.push(format!("{path}: {a} vs {b}"))
            }
        }
    }
}

/// The differences of two documents as one string (empty when equal).
pub fn report(a: &Value, b: &Value) -> String {
    let mut out = Vec::new();
    differences(a, b, "", &mut out, 40);
    out.join("\n")
}

/// The first difference of two JSON values, as a path and the two values.
pub fn first_difference(a: &Value, b: &Value, path: &str) -> Option<String> {
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            let keys: std::collections::BTreeSet<&String> = x.keys().chain(y.keys()).collect();
            for k in keys {
                match (x.get(k), y.get(k)) {
                    (Some(u), Some(v)) => {
                        if let Some(d) = first_difference(u, v, &format!("{path}/{k}")) {
                            return Some(d);
                        }
                    }
                    (u, v) => return Some(format!("{path}/{k}: {u:?} vs {v:?}")),
                }
            }
            None
        }
        (Value::Array(x), Value::Array(y)) => {
            for (i, (u, v)) in x.iter().zip(y).enumerate() {
                let label = u
                    .get("name")
                    .and_then(|n| n.as_str())
                    .map(|n| format!("{i}:{n}"))
                    .unwrap_or(i.to_string());
                if let Some(d) = first_difference(u, v, &format!("{path}/{label}")) {
                    return Some(d);
                }
            }
            (x.len() != y.len()).then(|| format!("{path}: lengths {} vs {}", x.len(), y.len()))
        }
        _ => (a != b).then(|| format!("{path}: {a} vs {b}")),
    }
}

// ------------------------------------------------------------------------------------------ pinned bases

/// The oracle's all-order basis of a ghost number, restricted to `names` (all if `None`).
pub fn oracle_basis(m: &Model, ghost: i32, names: Option<&[String]>) -> AllOrderBasis {
    let doc = json(&format!("bases/sm_one_family_all_order_g{ghost}.json.gz"));
    let strings = |v: &Value| -> Vec<String> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_str().unwrap().to_owned())
            .collect()
    };
    let elements = doc["elements"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| names.is_none_or(|n| n.iter().any(|x| x == e["name"].as_str().unwrap())))
        .map(|e| AllOrderElement {
            name: e["name"].as_str().unwrap().to_owned(),
            digest: e["digest"].as_str().unwrap().to_owned(),
            functional: LocalFunctional::from_oracle(m.fields(), e["density"].as_str().unwrap())
                .unwrap(),
            leg_class: strings(&e["class"]),
            classes: e["classes"]
                .as_array()
                .unwrap()
                .iter()
                .map(strings)
                .collect(),
            sterile: strings(&e["sterile"]),
            form: e["form"].as_str().unwrap().chars().next().unwrap(),
            degree: e["degree"].as_u64().unwrap() as usize,
            kind: e["kind"].as_str().unwrap().to_owned(),
            hermiticity: e["hermiticity"].as_str().unwrap().to_owned(),
            flavour_legs: strings(&e["flavour_legs"]),
            flavour: None,
        })
        .collect();
    AllOrderBasis {
        ghost_number: ghost,
        hermitian: ghost == 0,
        elements,
        pinned: true,
        forms: feynkit_renorm::bases::BasisForms::All,
        targets: BTreeMap::new(),
    }
}

/// The bases the oracle's file lists in its extension.
pub fn bases_of(m: &Model, oracle: &Value) -> BTreeMap<i32, Arc<AllOrderBasis>> {
    let basis = oracle["extensions"]["hepkit_renorm"]["basis"]
        .as_object()
        .unwrap();
    let mut out = BTreeMap::new();
    for g in [0, 1] {
        let names: Vec<String> = basis
            .iter()
            .filter(|(_, r)| r["ghost_number"] == g)
            .map(|(n, _)| n.clone())
            .collect();
        if !names.is_empty() {
            out.insert(g, Arc::new(oracle_basis(m, g, Some(&names))));
        }
    }
    out
}

/// `(ghat^a_a - 2)(ghat^b_b - 4)(ghat^c_c - 6) Ebar gammahat^mu E B_mu`: zero in `D = 6, 8, 10`
/// (each hatted trace is `D - 4`), non-zero as text; its three traces count in `t` (rule 1), so the
/// dimensions of rule 1 reach `D = 12`.
pub fn planted_traces(
    m: &feynkit_renorm::spec::Model,
    tail: (&str, bool),
    shifts: &[i64],
) -> feynkit_renorm::functional::LocalFunctional {
    use feynkit_renorm::{
        fields::Space,
        functional::{Density, Occurrence, fresh, heads},
    };
    use symbolica::atom::Atom;
    let h = heads();
    let (s0, s1, mu) = (
        fresh(&Space::Spinor),
        fresh(&Space::Spinor),
        fresh(&Space::Lorentz),
    );
    let mut c = h.gammahat.call((&mu, &s0, &s1));
    for k in shifts {
        let a = fresh(&Space::Lorentz);
        c *= h.ghat.call((&a, &a)) - Atom::num(*k);
    }
    let last = if tail.1 {
        Occurrence::new(tail.0, vec![]).with_derivatives(vec![mu])
    } else {
        Occurrence::new(tail.0, vec![mu])
    };
    LocalFunctional::integrate(
        Density::monomial(
            m.fields(),
            c,
            vec![
                Occurrence::new("Ebar", vec![s0]),
                Occurrence::new("E", vec![s1]),
                last,
            ],
        )
        .unwrap(),
    )
    .unwrap()
}
