//! M13-ng on real `sm_ng` rules written by `write_loops_upto` (loop order 1) from real order-1 basis elements
//! (`tests/m13ng_support`):
//! - the clean rich and tagged fixtures (`DeltaS1`; `E1`, `hatDelta1`, `bd_DeltaS1`) admitted, with `S0` and
//!   `Delta1` of `sm_ng` (the loop-order-0 rules of the `N_g` document) compared too;
//! - the flavour-row walker against an independent numeric contraction of every loop-order-1 rule of the rich
//!   fixture on `S + 4` independent tables (`m13_ng::walker`);
//! - the plants D2-D8 and C1-C7, each planted on a real rule and refused BY NAME by the stage that owns it, no
//!   earlier stage refusing (D1 is not `m13_ng`'s: `ng-check` against the accepted one-family model);
//! - C6 is the `(N_g - 1)` transfer between two colour rows, C6 and D6 asserted invisible to the one-family check on
//!   its single table; C5 typed (`AB -> BA`) is its own test, refused by coverage.

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    exact::decision_fields,
    m13_ng::{ADMISSION, COVERAGE, METADATA, ORDERS, values::VALUE, walker::walker_check},
    multiplet_check::{n_g_at_one_within, ng_n1_yukawas},
    networks::build::NetModel,
};
use m13ng_support::*;
use serde_json::{Value, json};

/// The verdict of M13-ng on a document: `Ok(())` or the refusal's name and detail.
fn verdict(fx: &Fixture, doc: &Value) -> Result<(), (String, String)> {
    let text = serde_json::to_string_pretty(doc).unwrap();
    fx.m13(&text).map(|_| ()).map_err(|e| (e.name, e.detail))
}

fn factors(net: &str) -> Vec<String> {
    let mut out = Vec::new();
    let (mut depth, mut cur) = (0i32, String::new());
    for ch in net.chars() {
        match ch {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        if ch == '*' && depth == 0 {
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(ch);
        }
    }
    out.push(cur);
    out
}

/// `name(a,b,...)` -> (name, [a, b, ...]).
fn head_args(f: &str) -> (String, Vec<String>) {
    let i = f.find('(').unwrap_or_else(|| panic!("a factor without arguments: {f}"));
    let name = f[..i].to_owned();
    let inner = &f[i + 1..f.len() - 1];
    let (mut depth, mut cur, mut args) = (0i32, String::new(), Vec::new());
    for ch in inner.chars() {
        match ch {
            '(' => depth += 1,
            ')' => depth -= 1,
            _ => {}
        }
        if ch == ',' && depth == 0 {
            args.push(std::mem::take(&mut cur));
        } else {
            cur.push(ch);
        }
    }
    args.push(cur);
    (name, args)
}

fn is_flavour(name: &str) -> bool {
    name.starts_with("y_")
}

fn max_sum(net: &str) -> u32 {
    let mut m = 0;
    let mut rest = net;
    while let Some(i) = rest.find("sum(") {
        let j = rest[i + 4..].find(')').unwrap();
        m = m.max(rest[i + 4..i + 4 + j].parse::<u32>().unwrap_or(0));
        rest = &rest[i + 4 + j..];
    }
    m
}

/// The terms of a printed network with their separators (`""` before the first, `" + "` / `" - "` before the
/// others): a written row is a sum of terms in general (a gauge row `delta delta + delta delta` times a trace).
fn terms(net: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    let (mut depth, mut sep, mut start, mut skip_to) = (0i32, String::new(), 0usize, 0usize);
    for (i, ch) in net.char_indices() {
        if i < skip_to {
            continue;
        }
        match ch {
            '(' | '[' => depth += 1,
            ')' | ']' => depth -= 1,
            _ => {}
        }
        if depth == 0 && (net[i..].starts_with(" + ") || net[i..].starts_with(" - ")) {
            out.push((std::mem::take(&mut sep), net[start..i].to_owned()));
            sep = net[i..i + 3].to_owned();
            start = i + 3;
            skip_to = i + 3;
        }
    }
    out.push((sep, net[start..].to_owned()));
    out
}

/// `f` applied to every term of a printed network, the separators kept.
fn per_term(net: &str, f: &dyn Fn(&str) -> String) -> String {
    terms(net).iter().map(|(sep, t)| format!("{sep}{}", f(t))).collect()
}

/// The number of flavour tensors of the FIRST term of a printed network.
fn flavour_count(net: &str) -> usize {
    let first = terms(net).into_iter().next().map(|(_, t)| t).unwrap_or_default();
    factors(&first).iter().filter(|f| is_flavour(&head_args(f).0)).count()
}

/// The row of `rule` whose (first term's) flavour tensors are exactly `n` and the row's index.
fn row_with(doc: &Value, rule: &str, n: usize) -> (usize, String) {
    rows(doc, rule)
        .into_iter()
        .enumerate()
        .find(|(_, r)| flavour_count(r) == n)
        .unwrap_or_else(|| panic!("{rule}: no row with {n} flavour tensors: {:?}", rows(doc, rule)))
}

/// The expression of coupling `name` (read only).
fn expression(doc: &Value, name: &str) -> String {
    doc["couplings"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["name"] == name)
        .and_then(|c| c["expression"].as_str())
        .unwrap_or_default()
        .to_owned()
}

fn join(fs: &[String]) -> String {
    fs.join("*")
}

#[test]
fn the_fixtures_pass_and_the_walker_agrees_with_an_independent_contraction() {
    let fx = rich();
    println!("rich: rules {:?}", fx.rules);
    for r in &fx.rules {
        println!("  {r}: {:?} cells {:?}", rows(&fx.doc, r), cells(&fx.doc, r, None));
    }
    let report = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("{e}"));
    println!(
        "rich M13-ng: store {} operators {:?} expected {} written {} values tuples {} groups {} nonzero {} numbers {} zero {} digest {}",
        report.store_sha256(),
        report.operators(),
        report.expected_groups(),
        report.written_groups(),
        report.values().tuples,
        report.values().groups,
        report.values().nonzero,
        report.values().values,
        report.values().zero.len(),
        report.values().digest
    );
    // the walker on every loop-order-1 rule of the rich fixture
    let m = NetModel::from_text(&fx.text()).unwrap();
    let w = walker_check(&m, &fx.rules, 4, 4).unwrap_or_else(|e| panic!("{e}"));
    println!(
        "walker: rules {} rows {} words {} numbers {} ranks {:?} failures {:?}",
        w.rules,
        w.rows,
        w.words.len(),
        w.numbers,
        w.ranks,
        w.failures
    );
    println!("walker words {:?}", w.words);
    assert!(w.failures.is_empty() && w.words.len() >= 10, "{:?}", w.failures);
    // the walker check refuses a mis-split row: the C1 swap evaluated against the walker of the planted model
    // is consistent (the walker reads the planted row) — so the cross-check's own plant is a wrong table convention:
    // a row whose chain is read transposed ([w]_(j,i)) differs; covered by the rank certificate (words independent).
    // the tagged fixture: E1, hatDelta1, bd_DeltaS1 written with their roles
    let tx = tagged();
    println!("tagged: rules {:?}", tx.rules);
    let roles: Vec<(String, String, String)> = tx.doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| tx.rules.contains(&r["name"].as_str().unwrap().to_owned()))
        .map(|r| (r["operator"].as_str().unwrap().to_owned(), r["role"].as_str().unwrap().to_owned(), r["name"].as_str().unwrap().to_owned()))
        .collect();
    println!("tagged roles {roles:?}");
    for (op, role) in [("DeltaS1", "ct_finite"), ("E1", "ct_finite"), ("hatDelta1", "breaking"), ("bd_DeltaS1", "breaking")] {
        assert!(roles.iter().any(|(o, r, _)| o == op && r == role), "{op} {role}: {roles:?}");
        assert!(roles.iter().filter(|(o, _, _)| o == op).all(|(_, r, _)| r == role), "{op}: {roles:?}");
    }
    let report = tx.m13(&tx.text()).unwrap_or_else(|e| panic!("{e}"));
    println!(
        "tagged M13-ng: operators {:?} expected {} written {} values groups {} nonzero {}",
        report.operators(),
        report.expected_groups(),
        report.written_groups(),
        report.values().groups,
        report.values().nonzero
    );
    let m = NetModel::from_text(&tx.text()).unwrap();
    let w = walker_check(&m, &tx.rules, 4, 4).unwrap_or_else(|e| panic!("{e}"));
    println!("tagged walker: rules {} words {:?} ranks {:?} failures {:?}", w.rules, w.words, w.ranks, w.failures);
    assert!(w.failures.is_empty(), "{:?}", w.failures);
}

/// One plant: its label, the name it must be refused by, the edit.
type Plant = (&'static str, &'static str, Box<dyn Fn(&Fixture, &mut Value)>);

#[test]
#[allow(clippy::too_many_lines)]
fn every_planted_defect_is_refused_by_name_and_by_no_earlier_check() {
    let fx = rich();
    let doc = &fx.doc;
    // the rule (among the order classes of one operator and class: the writer's `_<n>` siblings) with the row a
    // plant needs
    let pick = |op: &str, fs: &[&str], what: &str, pred: &dyn Fn(&str) -> bool| -> String {
        rules_of(doc, op, fs)
            .into_iter()
            .find(|r| pred(r))
            .unwrap_or_else(|| panic!("no {op} rule on {fs:?} with {what}: {:?}", rules_of(doc, op, fs)))
    };
    let any = |_: &str| true;
    let with_n = |n: usize| move |r: &str| rows(doc, r).iter().any(|x| flavour_count(x) == n);
    let bb = pick("DeltaS1", &["B", "B"], "a coupling with N_g", &|r| {
        cells(doc, r, None).iter().any(|c| expression(doc, c).contains("N_g"))
    });
    let gg = pick("DeltaS1", &["G", "G"], "a row without letters", &|r| rows(doc, r).iter().any(|x| !x.contains("y_")));
    let gq = pick("DeltaS1", &["G", "Q", "Qbar"], "a row of two flavour tensors", &with_n(2));
    let gq_delta = rules_of(doc, "DeltaS1", &["G", "Q", "Qbar"])
        .iter()
        .flat_map(|r| rows(doc, r))
        .flat_map(|x| factors(&x))
        .find(|f| f.starts_with("delta[gen."))
        .expect("a [1] row's generation delta on G Q Qbar");
    let qu = pick("DeltaS1", &["H", "Q", "Ubar"], "the open chain [y_u^dag y_d y_d^dag]", &|r| {
        rows(doc, r).iter().any(|x| flavour_count(x) == 3 && x.contains("y_d("))
    });
    let qu_eps = pick("DeltaS1", &["H", "Q", "Ubar"], "an epsF row", &|r| rows(doc, r).iter().any(|x| x.contains("epsF(")));
    let h4 = pick("DeltaS1", &["H", "H", "Hdag", "Hdag"], "a row of four flavour tensors", &with_n(4));
    let ggh = pick("DeltaS1", &["G", "G", "H", "Hdag"], "a Tr(y_u y_u^dag) and a Tr(y_d y_d^dag) row", &|r| {
        let rs = rows(doc, r);
        rs.iter().any(|x| x.contains("y_u(")) && rs.iter().any(|x| x.contains("y_d("))
    });
    let g4 = pick("DeltaS1", &["G", "G", "G", "G"], "two rows", &|r| rows(doc, r).len() > 1);
    let s0 = pick("S0", &["H", "Q", "Ubar"], "any", &any);
    let d1 = fx.doc["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["operator"] == "Delta1" && r["particles"].to_string().contains("gh_"))
        .map(|r| r["name"].as_str().unwrap().to_owned())
        .expect("a Delta1 ghost rule");
    println!("plant rules: {bb} {gg} {gq} {qu} {qu_eps} {h4} {ggh} {g4} {s0} {d1}");
    let df = decision_fields();
    let (p1, p2) = (df[0].field.p(), df[1].field.p());
    let neg = |_: Option<&str>, x: &str| format!("(-1)*({x})");
    let plants: Vec<Plant> = vec![
        ("D2: a DeltaS1 rule deleted (B B)", COVERAGE, {
            let r = bb.clone();
            Box::new(move |_, d| delete_rule(d, &r))
        }),
        ("D3: an S0 rule negated (Q Ubar H Yukawa)", VALUE, {
            let r = s0.clone();
            Box::new(move |_, d| map_couplings(d, &r, None, "neg", &neg))
        }),
        ("D3: a Delta1 ghost rule negated", VALUE, {
            let r = d1.clone();
            Box::new(move |_, d| map_couplings(d, &r, None, "neg", &neg))
        }),
        // (format 2 admits `breaking` only on odd rules of ghost number 1: the even role ct_singular is the role
        // defect format 2 cannot see)
        ("D4 (a): the role of DeltaS1 ct_finite -> ct_singular (the operator, its rules, CTFIN -> CTPOLE: consistent for format 2)", METADATA, {
            Box::new(move |_, d| {
                let rs: Vec<String> = d["vertex_rules"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .filter(|x| x["operator"] == "DeltaS1")
                    .map(|x| x["name"].as_str().unwrap().to_owned())
                    .collect();
                for r in &rs {
                    for c in cells(d, r, None) {
                        for o in coupling(d, &c)["orders"].as_array_mut().unwrap() {
                            if o[0] == "CTFIN" {
                                o[0] = json!("CTPOLE");
                            }
                        }
                    }
                }
                for x in d["vertex_rules"].as_array_mut().unwrap() {
                    if x["operator"] == "DeltaS1" {
                        x["role"] = json!("ct_singular");
                    }
                }
                for o in d["operators"].as_array_mut().unwrap() {
                    if o["name"] == "DeltaS1" && o.get("role").is_some() {
                        o["role"] = json!("ct_singular");
                    }
                }
                if let Some(o) = d.pointer_mut("/extensions/hepkit_renorm/operators/DeltaS1").filter(|o| o.get("role").is_some()) {
                    o["role"] = json!("ct_singular");
                }
                // declare CTPOLE as the writer does for a singular counterterm
                let os = d["orders"].as_array_mut().unwrap();
                if !os.iter().any(|o| o["name"] == "CTPOLE") {
                    let mut o = os.iter().find(|o| o["name"] == "CTFIN").unwrap().clone();
                    o["name"] = json!("CTPOLE");
                    o["role"] = json!("ct_singular");
                    o["hierarchy"] = json!(os.len() + 1);
                    os.push(o);
                }
                if let Some(r) = d.pointer_mut("/extensions/hepkit_renorm/reverse_map/orders").filter(|r| r.get("CTPOLE").is_none()) {
                    r["CTPOLE"] = r["CTFIN"].clone();
                }
            })
        }),
        ("D4 (b): YUK 2 -> 0 on a [y_u y_u^dag] cell", ORDERS, {
            let r = gq.clone();
            Box::new(move |_, d| {
                let (i, _) = row_with(d, &r, 2);
                map_couplings(d, &r, Some(i), "yuk", &|_, x| x.to_owned());
                for c in cells(d, &r, Some(i)) {
                    for o in coupling(d, &c)["orders"].as_array_mut().unwrap() {
                        if o[0] == "YUK" {
                            o[1] = json!(0);
                        }
                    }
                }
            })
        }),
        ("D4 (c): a Laurent term doubled, the expression intact", ADMISSION, {
            let r = bb.clone();
            Box::new(move |_, d| {
                map_couplings(d, &r, Some(0), "laurent", &|k, x| if k == Some("0") { format!("(2)*({x})") } else { x.to_owned() })
            })
        }),
        ("D4 (d): a scalar parameter named like a Yukawa tensor (y_u)", "sm_ng_parameter", Box::new(|_, d| {
            let p = d["parameters"].as_array().unwrap().iter().find(|p| p["name"] == "N_g").cloned().expect("N_g");
            let mut q = p;
            q["name"] = json!("y_u");
            d["parameters"].as_array_mut().unwrap().push(q);
        })),
        ("D5: c0 + c1 N_g -> c0 + c1 n0 (n0 = 3) on B B", COVERAGE, {
            let r = bb.clone();
            Box::new(move |_, d| map_couplings(d, &r, None, "d5", &|_, x| x.replace("N_g", "3")))
        }),
        // (the kernel of the one-family check's single table; the former D6, the two rows scaled by 10/7 and 6/11,
        // was seen by that check)
        ("D6: alpha Tr(A) - beta Tr(B) added on G G H Hdag (alpha = 1225, beta = 1089: the kernel of the one-family table)", VALUE, {
            let r = ggh.clone();
            Box::new(move |_, d| d6_kernel(d, &r))
        }),
        // (the coupling times 1 + p_standard p_second i: the same monomials, so the same order class; zero in both
        // standard fields, seen only in the independent ones)
        ("D7: + p_standard p_second i c on G G H Hdag", VALUE, {
            let r = ggh.clone();
            Box::new(move |_, d| {
                map_couplings(d, &r, Some(0), "d7", &|k, x| {
                    if k.is_none() || k == Some("0") {
                        format!("({x})*(1+({p1}*{p2})*1𝑖)")
                    } else {
                        x.to_owned()
                    }
                })
            })
        }),
        ("D8: the two legs of epsF swapped in an SU(2) row (Q Ubar H)", VALUE, {
            let r = qu_eps.clone();
            Box::new(move |_, d| {
                let (i, net) = rows(d, &r).into_iter().enumerate().find(|(_, x)| x.contains("epsF(")).expect("an epsF row");
                let swapped = per_term(&net, &|t| {
                    let fs: Vec<String> = factors(t)
                        .into_iter()
                        .map(|f| {
                            let (h, a) = head_args(&f);
                            if h == "epsF" { format!("epsF({},{})", a[1], a[0]) } else { f }
                        })
                        .collect();
                    join(&fs)
                });
                set_row(d, &r, i, &swapped);
            })
        }),
        ("C1: [y_u y_u^dag] -> [1] Tr(y_u y_u^dag) on G Q Qbar", COVERAGE, {
            let (r, delta) = (gq.clone(), gq_delta.clone());
            Box::new(move |_, d| {
                let (i, net) = row_with(d, &r, 2);
                let k = max_sum(&net);
                let new = per_term(&net, &|t| {
                    let mut fs: Vec<String> = factors(t).into_iter().filter(|f| !is_flavour(&head_args(f).0)).collect();
                    let ys: Vec<(String, Vec<String>)> = factors(t).iter().map(|f| head_args(f)).filter(|(h, _)| is_flavour(h)).collect();
                    fs.push(delta.clone());
                    fs.push(format!("{}(sum({}),sum({}))", ys[0].0, k + 1, k + 2));
                    fs.push(format!("{}(sum({}),sum({}))", ys[1].0, k + 2, k + 1));
                    join(&fs)
                });
                set_row(d, &r, i, &new);
            })
        }),
        ("C2: [y_u^dag y_d y_d^dag] -> [y_u^dag] Tr(y_d y_d^dag) on Q Ubar H", COVERAGE, {
            let r = qu.clone();
            Box::new(move |_, d| {
                // the open chain [y_u^dag y_d y_d^dag] (the row [y_u^dag] Tr(y_u y_u^dag) has three tensors too)
                let (i, net) = rows(d, &r)
                    .into_iter()
                    .enumerate()
                    .find(|(_, x)| flavour_count(x) == 3 && x.contains("y_d("))
                    .expect("the [y_u^dag y_d y_d^dag] row");
                let new = per_term(&net, &|t| {
                    let ys: Vec<(String, Vec<String>)> = factors(t).iter().map(|f| head_args(f)).filter(|(h, _)| is_flavour(h)).collect();
                    // f1(La, s1) f2(s1, s2) f3(s2, Lb) -> f1(La, Lb) f2(s1, s2) f3(s2, s1)
                    let mut fs: Vec<String> = factors(t).into_iter().filter(|f| !is_flavour(&head_args(f).0)).collect();
                    fs.push(format!("{}({},{})", ys[0].0, ys[0].1[0], ys[2].1[1]));
                    fs.push(format!("{}({},{})", ys[1].0, ys[1].1[0], ys[1].1[1]));
                    fs.push(format!("{}({},{})", ys[2].0, ys[2].1[0], ys[1].1[0]));
                    join(&fs)
                });
                set_row(d, &r, i, &new);
            })
        }),
        ("C3: N_g dropped from the fermion-loop term of B B", COVERAGE, {
            let r = bb.clone();
            Box::new(move |_, d| map_couplings(d, &r, None, "c3", &|_, x| x.replace("*N_g", "").replace("N_g*", "")))
        }),
        ("C4: Tr(y_u y_u^dag y_u y_u^dag) -> Tr(y_u y_u^dag)^2 on H H Hdag Hdag", COVERAGE, {
            let r = h4.clone();
            Box::new(move |_, d| {
                let (i, net) = row_with(d, &r, 4);
                let new = per_term(&net, &|t| {
                    let ys: Vec<(String, Vec<String>)> = factors(t).iter().map(|f| head_args(f)).filter(|(h, _)| is_flavour(h)).collect();
                    // f1(a,b) f2(b,c) f3(c,d) f4(d,a) -> f1(a,b) f2(b,a) f3(c,d) f4(d,c)
                    let mut fs: Vec<String> = factors(t).into_iter().filter(|f| !is_flavour(&head_args(f).0)).collect();
                    fs.push(format!("{}({},{})", ys[0].0, ys[0].1[0], ys[0].1[1]));
                    fs.push(format!("{}({},{})", ys[1].0, ys[1].1[0], ys[0].1[0]));
                    fs.push(format!("{}({},{})", ys[2].0, ys[2].1[0], ys[2].1[1]));
                    fs.push(format!("{}({},{})", ys[3].0, ys[3].1[0], ys[2].1[0]));
                    join(&fs)
                });
                set_row(d, &r, i, &new);
            })
        }),
        // (the plant; the former C6, two whole coupling rows swapped, changed the one-family amplitude too)
        ("C6: (N_g - 1) times one colour row's amplitude moved to another row of G G G G (one Lorentz column)", VALUE, {
            let r = g4.clone();
            Box::new(move |_, d| c6_transfer(d, &r))
        }),
        ("C7: N_g replaced by a closed generation delta on G G", ADMISSION, {
            let r = gg.clone();
            Box::new(move |_, d| {
                let rs = rows(d, &r);
                let (i, net) = rs.iter().enumerate().find(|(_, x)| !x.contains("y_")).map(|(i, x)| (i, x.clone())).expect("a row without letters");
                let k = max_sum(&net);
                set_row(d, &r, i, &format!("({net})*delta[gen.Q](sum({}),sum({}))", k + 1, k + 1));
                map_couplings(d, &r, Some(i), "c7", &|_, x| x.replace("*N_g", "").replace("N_g*", ""));
            })
        }),
    ];
    let mut bad = Vec::new();
    for (what, name, plant) in &plants {
        let mut d = fx.doc.clone();
        plant(&fx, &mut d);
        assert_ne!(d, fx.doc, "{what}: nothing planted");
        let v = verdict(&fx, &d);
        let shown = match &v {
            Ok(()) => "accepted".to_owned(),
            Err((n, x)) => format!("{n}: {}", x.chars().take(400).collect::<String>()),
        };
        println!("{what}: {shown}");
        match &v {
            Err((n, _)) if n == name => {}
            _ => bad.push(format!("{what}: expected {name}, got {shown}")),
        }
    }
    // C6 and D6 are invisible to the one-family check on its single Yukawa table (C6: the transfer vanishes at
    // N_g = 1: a kernel combination of that table); M13-ng refuses both (above). C5: its own test (typed).
    let image = fx.one_family_image();
    for (what, _, plant) in plants.iter().filter(|(w, _, _)| w.starts_with("C6") || w.starts_with("D6")) {
        let mut d = fx.doc.clone();
        plant(&fx, &mut d);
        let r = n_g_at_one_within(&d, &image, &ng_n1_yukawas(), Some(1)).unwrap_or_else(|e| panic!("{what}: {e}"));
        println!("{what}: the one-family check on its single table: {} group values, failures {:?}", r.group_values, r.failures);
        if !r.failures.is_empty() {
            bad.push(format!("{what}: seen by the one-family check on its single table: {:?}", r.failures));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// C6 (the plant): in the first Lorentz column of `rule` where two colour rows have different coupling cells
/// `a`, `b`, the amplitude `A` of `a` at `N_g = 1` moved between them as `a + (N_g - 1) A`, `b - (N_g - 1) A`
/// (expression and every Laurent term): zero at `N_g = 1`, not zero as a function of `N_g`.
fn c6_transfer(d: &mut Value, rule: &str) {
    let r = d["vertex_rules"].as_array().unwrap().iter().find(|r| r["name"] == rule).unwrap();
    let grid = r["couplings"].as_array().unwrap().clone();
    let mut pair = Vec::new();
    for col in 0..grid[0].as_array().unwrap().len() {
        pair = grid.iter().filter_map(|row| row[col].as_str().map(str::to_owned)).take(2).collect();
        if pair.len() == 2 && pair[0] != pair[1] {
            break;
        }
    }
    assert!(pair.len() == 2 && pair[0] != pair[1], "two colour rows with different cells in one column");
    let source = coupling(d, &pair[0]).clone();
    for (id, sign) in pair.iter().zip(["+", "-"]) {
        let shift = |current: &Value, original: &Value| {
            let amplitude = original.as_str().unwrap().replace("N_g", "1");
            json!(format!("({}){sign}((N_g)-1)*({amplitude})", current.as_str().unwrap()))
        };
        let c = coupling(d, id);
        c["expression"] = shift(&c["expression"], &source["expression"]);
        if let Some(terms) = c.pointer_mut("/laurent/terms").and_then(Value::as_object_mut) {
            for (k, v) in terms {
                *v = shift(v, &source["laurent"]["terms"][k]);
            }
        }
    }
}

/// The typed adjoint order: the order-one basis element of `gh_B B Q Qbar` (else `gh_B G Q Qbar`) whose open
/// word is `[y_u y_u^dag y_d y_d^dag]` (`AB`), written as a `hatDelta1` entry; the clean model is admitted;
/// every row holding both `y_u` and `y_d` rewritten as its typed adjoint order `BA` (`y_u <-> y_d`): the
/// one-family check does not see it, M13-ng refuses it by coverage (the word `AB` expected and not written,
/// `BA` written and not expected).
#[test]
fn c5_typed_ab_to_ba_is_refused_by_coverage() {
    use feynkit_renorm::{
        spec::Model,
        store::{OrderStore, Role, StoreEntry},
    };
    let ng = ng_fits_support::sm_ng(1);
    let required = "[y_u y_u^dag y_d y_d^dag]_(0,0)";
    let mut selected = None;
    for gauge in ["B", "G"] {
        let b = basis(&ng, 1, &["gh_B", gauge, "Q", "Qbar"]);
        if let Some(e) = b.elements.iter().find(|e| e.flavour.as_ref().is_some_and(|f| f.to_string() == required)) {
            println!("C5: {gauge} gh_B Q Qbar, element {} of {}", e.name, b.elements.len());
            selected = Some(e.functional.clone());
            break;
        }
    }
    let f = selected.expect("the open word AB in the order-one basis");
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store.add(StoreEntry::new("hatDelta1", 1, Role::Breaking, [((0, 0), f)], "C5: AB").unwrap()).unwrap();
    let fx = write(Model::builtin("sm_one_family").unwrap(), ng, store);
    let clean = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("C5 clean: {e}"));
    println!("C5 clean: admitted, groups {}", clean.values().groups);
    let mut d = fx.doc.clone();
    let mut swapped = 0;
    for r in &fx.rules {
        for (i, word) in rows(&fx.doc, r).iter().enumerate() {
            if word.contains("y_u(") && word.contains("y_d(") {
                let flipped = word.replace("y_u", "C5_UP").replace("y_d", "y_u").replace("C5_UP", "y_d");
                println!("C5: {r} row {i}: {word} -> {flipped}");
                set_row(&mut d, r, i, &flipped);
                swapped += 1;
            }
        }
    }
    assert!(swapped > 0);
    let at_one = n_g_at_one_within(&d, &fx.one_family_image(), &ng_n1_yukawas(), Some(1)).unwrap();
    println!("C5 typed swap, the one-family check: {} group values, failures {:?}", at_one.group_values, at_one.failures);
    assert!(at_one.failures.is_empty(), "the one-family check does not see C5");
    let (n, x) = verdict(&fx, &d).expect_err("C5 must be refused");
    println!("C5 typed swap, M13-ng: {n}: {}", x.chars().take(400).collect::<String>());
    assert_eq!(n, COVERAGE, "{x}");
    assert!(x.contains("[y_u y_u^dag y_d y_d^dag]") && x.contains("[y_d y_d^dag y_u y_u^dag]"), "{x}");
}

/// The writer's joint reduction (`flavour_rows`, step 3): two DIFFERENT basis elements of the word `1` on `G G G G`
/// with different powers of `N_g` (`N_g^0` and `N_g^1`; each piece's exact-rank rows are combined networks on its
/// own pivots, dependent together by the Jacobi identity: before the reduction the merged rule had 6 rows of rank 5
/// and the writer's admission refused it, `dependent_directions`) are written at the rule's exact rank, admitted,
/// and every group agrees by value with the expected vertex (`m13_ng`). The real order-1 store of `sm_ng` has both
/// pieces on `G G G G` (gauge and fermion loops).
#[test]
fn merged_rows_of_different_pivots_are_reduced_jointly() {
    use feynkit_renorm::{
        spec::Model,
        store::{OrderStore, Role, StoreEntry},
    };
    let one = Model::builtin("sm_one_family").unwrap();
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["G", "G", "G", "G"]);
    let f = ng_fits_support::sum(&[&piece(&ng, &b, "G_G_G_G_b3", 0), &piece(&ng, &b, "G_G_G_G_b8", 1)]);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "fixture: two pivots").unwrap())
        .unwrap();
    let fx = write(one, ng, store);
    assert_eq!(fx.rules, vec!["DeltaS1_G_G_G_G".to_owned()]);
    let rs = rows(&fx.doc, "DeltaS1_G_G_G_G");
    println!("DeltaS1_G_G_G_G: {} rows {rs:?} cells {:?}", rs.len(), cells(&fx.doc, "DeltaS1_G_G_G_G", None));
    let r = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("{e}"));
    println!("M13-ng: groups {} nonzero {} numbers {}", r.values().groups, r.values().nonzero, r.values().values);
    assert!(r.values().nonzero >= 2, "both powers of N_g compared by value");
}
