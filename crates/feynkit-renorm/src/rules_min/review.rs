//! The list of a model's vertex rules as the pass makes it: per rule the counts
//! before and in minimal form, both expressions and both equality checks
//! ([`super::RuleRecord`]); totals per family; the ten rules with the most
//! Lorentz structures before and after; the mapping old rule -> new rule.
//!
//! Expressions are Symbolica source: `sum (coupling)*(colour)*(Lorentz)` over the
//! non-empty entries of the coupling matrix, in the model file's notation.

use std::collections::BTreeMap;
use std::fmt::Write as _;

use serde_json::{Value, json};

use super::{Minimised, RuleRecord};

fn table(doc: &Value, key: &str, field: &str) -> BTreeMap<String, String> {
    doc[key]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(|x| {
            Some((
                x["name"].as_str()?.to_owned(),
                x[field].as_str()?.to_owned(),
            ))
        })
        .collect()
}

/// `sum (coupling)*(colour)*(Lorentz)` of one rule of a document.
pub fn rule_expression(doc: &Value, rule: &Value) -> String {
    let l = table(doc, "lorentz_structures", "structure");
    let c = table(doc, "couplings", "expression");
    let colours: Vec<&str> = rule["color_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(Value::as_str)
        .collect();
    let names: Vec<&str> = rule["lorentz_structures"]
        .as_array()
        .into_iter()
        .flatten()
        .filter_map(Value::as_str)
        .collect();
    let mut parts = Vec::new();
    for (ci, row) in rule["couplings"]
        .as_array()
        .into_iter()
        .flatten()
        .enumerate()
    {
        for (li, g) in row.as_array().into_iter().flatten().enumerate() {
            let Some(g) = g.as_str() else { continue };
            parts.push(format!(
                "({})*({})*({})",
                c.get(g).map(String::as_str).unwrap_or("?"),
                colours.get(ci).copied().unwrap_or("?"),
                names
                    .get(li)
                    .and_then(|n| l.get(*n))
                    .map(String::as_str)
                    .unwrap_or("?")
            ));
        }
    }
    parts.join(" + ")
}

fn family(name: &str) -> String {
    name.split('_').next().unwrap_or(name).to_owned()
}

#[derive(Default, Clone)]
struct Tot {
    rules: usize,
    now: [usize; 3],
    min: [usize; 3],
    now_multi: usize,
    min_multi: usize,
    exact: usize,
    explicit: usize,
}

impl Tot {
    fn add(&mut self, r: &RuleRecord) {
        self.rules += 1;
        for (i, (a, b)) in [
            (r.before.0, r.after.0),
            (r.before.1, r.after.1),
            (r.before.2, r.after.2),
        ]
        .iter()
        .enumerate()
        {
            self.now[i] += a;
            self.min[i] += b;
        }
        self.now_multi += usize::from(r.before.0 >= 2);
        self.min_multi += usize::from(r.after.0 >= 2);
        self.exact += usize::from(r.exact);
        self.explicit += usize::from(r.explicit);
    }
    fn json(&self) -> Value {
        json!({
            "rules": self.rules,
            "now_lorentz_structures": self.now[0], "min_lorentz_structures": self.min[0],
            "now_couplings": self.now[1], "min_couplings": self.min[1],
            "now_terms": self.now[2], "min_terms": self.min[2],
            "now_rules_with_2_or_more_structures": self.now_multi, "min_rules_with_2_or_more_structures": self.min_multi,
            "exact_ok": self.exact, "explicit_ok": self.explicit,
        })
    }
}

/// `(json, text, mapping)` of a model `old`, its minimised form `m`, the input's and output's
/// sha256 and the commit of the pass.
pub fn review(
    old: &Value,
    m: &Minimised,
    sha_in: &str,
    sha_out: &str,
    commit: &str,
) -> (Value, String, Value) {
    let new = m.document.to_serde();
    let old_rules: Vec<&Value> = old["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .collect();
    let new_rules: Vec<&Value> = new["vertex_rules"]
        .as_array()
        .into_iter()
        .flatten()
        .collect();
    let first_line = format!(
        "Output of the Rust pass feynkit-renorm rules_min (command feynkit-rules-min) at commit {commit}"
    );
    let mut fams: BTreeMap<String, Tot> = BTreeMap::new();
    let mut order: Vec<String> = Vec::new();
    let mut all = Tot::default();
    let mut rows = Vec::new();
    let mut mapping = Vec::new();
    for ((o, n), r) in old_rules.iter().zip(&new_rules).zip(&m.rules) {
        let fam = family(&r.name);
        if !order.contains(&fam) {
            order.push(fam.clone());
        }
        fams.entry(fam.clone()).or_default().add(r);
        all.add(r);
        rows.push(json!({
            "rule": r.name, "legs": o["particles"], "family": fam, "operator": o["operator"], "role": o["role"],
            "colour_structures": o["color_structures"],
            "now": {"lorentz_structures": r.before.0, "couplings": r.before.1, "terms": r.before.2, "expression": rule_expression(old, o)},
            "minimal": {"lorentz_structures": r.after.0, "couplings": r.after.1, "terms": r.after.2, "expression": rule_expression(&new, n)},
            "check": {"exact_difference_zero": r.exact, "explicit_matrices": r.explicit, "explicit_dimensions": [6, 8], "explicit_primes": 2},
            "flags": r.flags,
            "kept_as_is": m.kept.iter().any(|(k, _)| *k == r.name),
        }));
        let nl = table(&new, "lorentz_structures", "structure");
        let nc = table(&new, "couplings", "expression");
        let ls: BTreeMap<&str, &str> = n["lorentz_structures"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(Value::as_str)
            .map(|x| (x, nl.get(x).map(String::as_str).unwrap_or("?")))
            .collect();
        let cs: BTreeMap<&str, &str> = n["couplings"]
            .as_array()
            .into_iter()
            .flatten()
            .flat_map(|row| row.as_array().into_iter().flatten())
            .filter_map(Value::as_str)
            .map(|x| (x, nc.get(x).map(String::as_str).unwrap_or("?")))
            .collect();
        mapping.push(json!({
            "rule": o["name"], "new_rule": n["name"], "particles": o["particles"],
            "old": {"lorentz_structures": o["lorentz_structures"], "couplings": o["couplings"]},
            "new": {"lorentz_structures": n["lorentz_structures"], "couplings": n["couplings"]},
            "new_structures": ls, "new_couplings": cs,
            "check": {"exact_difference_zero": r.exact, "explicit_matrices": r.explicit},
        }));
    }
    let count = |d: &Value, k: &str| d[k].as_array().map(Vec::len).unwrap_or(0);
    let model_wide = json!({
        "lorentz_structures": [count(old, "lorentz_structures"), count(&new, "lorentz_structures")],
        "couplings": [count(old, "couplings"), count(&new, "couplings")],
    });
    let doc = json!({
        "about": first_line,
        "commit": commit,
        "model": {"name": old["name"], "sha256": sha_in, "rules": old_rules.len()},
        "minimal_model": {"sha256": sha_out},
        "notation": {
            "expression": "sum over the non-empty entries of (coupling)*(colour structure)*(Lorentz structure); Symbolica source; 1𝑖 is the imaginary unit",
            "lorentz": "the model file notation: P(mu,k) incoming momentum of leg k; Metric, Gamma(mu,row,col), Gamma5, ProjM=(1-Gamma5)/2, ProjP=(1+Gamma5)/2, Identity; Bar(..)/Hat(..) barred / hatted index, no wrapper full; idx(1,k) the index of leg k, dummy(n) summed",
            "levi_civita": "the file head Epsilon is UFO's (epsilon_{0123}=+1); the pass holds eps with epsilon^{0123}=+1, Epsilon = -eps in one constant",
            "counts": "lorentz_structures = distinct structures of the rule; couplings = distinct couplings; terms = over the non-empty entries, the summands of the entry's structure",
            "checks": "exact: the written minimal rule split again equals the old one term by term; explicit: both evaluated with the port's explicit matrices over GF(p), D = 6 and 8, in the four fields of exact::decision_fields",
        },
        "model_wide": model_wide,
        "totals": all.json(),
        "by_family": order.iter().map(|f| (f.clone(), fams[f].json())).collect::<serde_json::Map<_, _>>(),
        "kept_as_is": m.kept,
        "rules": rows,
    });
    // readable
    let mut md = String::new();
    let _ = writeln!(
        md,
        "{first_line}\n\n# Review of the vertex rules: now and in minimal form\n"
    );
    let _ = writeln!(
        md,
        "Model `{}` sha256 `{sha_in}` ({} rules); minimal model sha256 `{sha_out}`.\n",
        old["name"].as_str().unwrap_or(""),
        old_rules.len()
    );
    let _ = writeln!(
        md,
        "Definitions: the module documentation of `feynkit_renorm::rules_min` (full split without momentum conservation; coupling basis; fewest Lorentz structures, then no two proportional couplings in one colour structure, then couplings, then terms; per-shape product-basis search). Checks per rule: exact difference of canonical forms and explicit matrices (D = 6, 8; the four fields of exact::decision_fields). A rule failing either is kept and listed.\n"
    );
    let _ = writeln!(
        md,
        "## Totals\n\n| family | rules | rules with >= 2 structures now / min | Lorentz structures now / min | couplings now / min | terms now / min | exact ok | matrices ok |\n|---|---|---|---|---|---|---|---|"
    );
    let line = |md: &mut String, k: &str, t: &Tot| {
        let _ = writeln!(
            md,
            "| {k} | {} | {} / {} | {} / {} | {} / {} | {} / {} | {} | {} |",
            t.rules,
            t.now_multi,
            t.min_multi,
            t.now[0],
            t.min[0],
            t.now[1],
            t.min[1],
            t.now[2],
            t.min[2],
            t.exact,
            t.explicit
        );
    };
    for f in &order {
        line(&mut md, f, &fams[f]);
    }
    line(&mut md, "ALL", &all);
    let _ = writeln!(
        md,
        "\nModel-wide: distinct Lorentz structures {} -> {}, distinct couplings {} -> {}. Rules kept as they are: {} {:?}.\n",
        count(old, "lorentz_structures"),
        count(&new, "lorentz_structures"),
        count(old, "couplings"),
        count(&new, "couplings"),
        m.kept.len(),
        m.kept
    );
    let mut idx: Vec<usize> = (0..m.rules.len()).collect();
    idx.sort_by(|&a, &b| {
        let (ra, rb) = (&m.rules[a], &m.rules[b]);
        rb.before
            .0
            .cmp(&ra.before.0)
            .then(rb.before.2.cmp(&ra.before.2))
            .then(ra.name.cmp(&rb.name))
    });
    let _ = writeln!(
        md,
        "## The ten worst cases (most Lorentz structures now), before and after\n"
    );
    for &i in idx.iter().take(10) {
        let r = &m.rules[i];
        let _ = writeln!(
            md,
            "### `{}` ({}): {} structures, {} couplings, {} terms -> {} structures, {} couplings, {} terms\n",
            r.name,
            old_rules[i]["particles"]
                .as_array()
                .map(|a| a
                    .iter()
                    .filter_map(Value::as_str)
                    .collect::<Vec<_>>()
                    .join(", "))
                .unwrap_or_default(),
            r.before.0,
            r.before.1,
            r.before.2,
            r.after.0,
            r.after.1,
            r.after.2
        );
        let _ = writeln!(
            md,
            "Before:\n```\n{}\n```\nAfter:\n```\n{}\n```\n",
            rule_expression(old, old_rules[i]).replace(" + (", "\n+ ("),
            rule_expression(&new, new_rules[i]).replace(" + (", "\n+ (")
        );
    }
    if let Some(i) = m
        .rules
        .iter()
        .position(|r| r.name == "Delta1_gh_B_L1_L1bar")
    {
        let r = &m.rules[i];
        let _ = writeln!(
            md,
            "## An example\n\n`Delta1_gh_B_L1_L1bar`: {} structures / {} couplings -> {} / {}, {} terms:\n```\n{}\n```\n",
            r.before.0,
            r.before.1,
            r.after.0,
            r.after.1,
            r.after.2,
            rule_expression(&new, new_rules[i])
        );
    }
    let _ = writeln!(
        md,
        "## All rules\n\n| rule | legs | family | structures now -> min | couplings now -> min | terms now -> min | checks | flags |\n|---|---|---|---|---|---|---|---|"
    );
    for (i, r) in m.rules.iter().enumerate() {
        let legs = old_rules[i]["particles"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(Value::as_str)
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .unwrap_or_default();
        let ck = if r.exact && r.explicit {
            "ok"
        } else {
            "FAILED (kept)"
        };
        let _ = writeln!(
            md,
            "| `{}` | {legs} | {} | {} -> {} | {} -> {} | {} -> {} | {ck} | {} |",
            r.name,
            family(&r.name),
            r.before.0,
            r.after.0,
            r.before.1,
            r.after.1,
            r.before.2,
            r.after.2,
            r.flags.join("; ")
        );
    }
    let _ = writeln!(
        md,
        "\nThe minimal expression of every rule is in `review.json` (`rules[].minimal.expression`)."
    );
    let map = json!({
        "about": format!("{first_line}: old rule -> new rule (names, particles, colour structures, roles, operators and orders unchanged; Lorentz structures and couplings renamed L<n>/GC_<n> in order of first use)"),
        "old_sha256": sha_in, "new_sha256": sha_out, "rules": mapping,
    });
    (doc, md, map)
}
