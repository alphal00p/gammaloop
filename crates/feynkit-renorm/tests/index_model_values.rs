//! The index model: the values of a concrete model. Builtins come from `fr/groups` only; entries
//! are exact in `Q(i)`.

mod index_model_support;

use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::groups::SpecialUnitary;
use feynkit_renorm::index_model::values::{self, Dense, concrete_tables};
use feynkit_renorm::index_model::{IndexModel, RefusalKind as K};
use index_model_support::*;
use serde_json::{Value, json};

fn with(model: &Value, f: impl FnOnce(&mut Value)) -> Value {
    let mut m = model.clone();
    f(&mut m);
    m
}

fn tables(model: &Value, concrete: &str, field: &PrimeField) -> values::ConcreteTables {
    let b = IndexModel::read(block(model)).unwrap();
    concrete_tables(&b, concrete, field).unwrap()
}

#[test]
fn builtins_equal_the_fr_groups_tables() {
    let m = multiplet_model(false);
    for field in values::fields() {
        let t = tables(&m, "sm_one_family", &field);
        for (n, tgen, f, d) in [(2usize, "TW", "epsA", None), (3, "TG", "fG", Some("dG"))] {
            let su = SpecialUnitary::new(n);
            let g = su.generators(&field).unwrap();
            let s = su.structure_constants(&field).unwrap();
            let tg = &t.plus[tgen];
            let tf = &t.plus[f];
            assert_eq!(tg.shape, g.shape());
            let mut count = 0;
            for a in 0..n * n - 1 {
                for r in 0..n {
                    for c in 0..n {
                        // convention (ii): TG(a, row = Fbar slot, column = F slot) = (T^a)_{row col}
                        assert_eq!(tg.get(&[a, r, c]), g.get(&[a, r, c]), "{tgen}[{a},{r},{c}]");
                        count += 1;
                    }
                }
                for b in 0..n * n - 1 {
                    for e in 0..n * n - 1 {
                        assert_eq!(tf.get(&[a, b, e]), s.get(&[a, b, e]));
                        if let Some(d) = d {
                            assert_eq!(
                                t.plus[d].get(&[a, b, e]),
                                su.d_tensor(&field).unwrap().get(&[a, b, e])
                            );
                        }
                    }
                }
            }
            if n == 2 {
                let eps = su.levi_civita(&field);
                for i in 0..2 {
                    for j in 0..2 {
                        assert_eq!(t.plus["epsF"].get(&[i, j]), eps.get(&[i, j]));
                        assert_eq!(t.plus["epsFb"].get(&[i, j]), eps.get(&[i, j]));
                    }
                }
            }
            println!(
                "p = {}: SU({n}) builtins equal fr/groups entry by entry ({count} generator entries)",
                field.p()
            );
            // CONTROL: a row/column transposition in the resolver fails the commutator
            values::commutator(&field, tg, tf).unwrap();
            let transposed = Dense {
                shape: tg.shape.clone(),
                data: (0..tg.data.len())
                    .map(|k| {
                        let (a, r, c) = (k / (n * n), (k / n) % n, k % n);
                        tg.get(&[a, c, r])
                    })
                    .collect(),
            };
            let e = values::commutator(&field, &transposed, tf).unwrap_err();
            println!(
                "CONTROL p = {}: SU({n}) generators transposed fail the commutator at {e:?}",
                field.p()
            );
            // CONTROL: the structure constants with their sign flipped
            let flipped = Dense {
                shape: tf.shape.clone(),
                data: tf.data.iter().map(|x| field.neg(*x)).collect(),
            };
            assert!(values::commutator(&field, tg, &flipped).is_err());
        }
    }
}

#[test]
fn conjugation_and_commutator_on_the_models() {
    for (what, m) in [
        ("multiplet model", multiplet_model(false)),
        (
            "component model, colour declared",
            component_colour_declared(),
        ),
    ] {
        let v = admitted(what, &m);
        for c in &v.conjugations {
            println!(
                "{what}: conjugate {} -> {} by value in {:?}",
                c.tensor, c.target, c.checked_by_value_in
            );
        }
        let tg = v.conjugations.iter().find(|c| c.tensor == "TG").unwrap();
        assert!(!tg.not_checked_by_value, "TG checked by value");
    }
    let v = admitted("multiplet model", &multiplet_model(false));
    assert!(
        !v.conjugations
            .iter()
            .find(|c| c.tensor == "TW")
            .unwrap()
            .not_checked_by_value
    );
    // TG's factor flipped, with and without values
    let flip = |m: &mut Value| {
        let t = block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|t| t["name"] == "TG")
            .unwrap();
        t["conjugate"]["factor"] = json!("-1");
    };
    let m = with(&multiplet_model(false), flip);
    assert_eq!(
        refused("TG's conjugation factor -1 with values", &m).kind,
        K::ConjugateValue
    );
    let m = with(&m, |m| {
        block_mut(m).as_object_mut().unwrap().remove("values");
    });
    let v = accepted("TG's conjugation factor -1 without values", &m);
    let tg = v.conjugations.iter().find(|c| c.tensor == "TG").unwrap();
    assert!(tg.not_checked_by_value);
    println!("record: TG -> TG factor {} NOT CHECKED BY VALUE", tg.factor);
    // the structure constants of W with their sign flipped (exact entries)
    let m = with(&multiplet_model(false), |m| {
        block_mut(m)["values"]["sm_one_family"]["epsA"] = json!({"entries": levi_civita3(-1)});
    });
    assert_eq!(
        refused("epsA (W's structure) with its sign flipped", &m).kind,
        K::Commutator
    );
    let m = with(&multiplet_model(false), |m| {
        block_mut(m)["values"]["sm_one_family"]["epsA"] = json!({"entries": levi_civita3(1)});
    });
    admitted("epsA as exact entries (eps^{123} = +1)", &m);
}

fn levi_civita3(sign: i64) -> Value {
    let mut out = vec![vec![vec![json!(0); 3]; 3]; 3];
    for (a, b, c, s) in [
        (0, 1, 2, 1),
        (1, 2, 0, 1),
        (2, 0, 1, 1),
        (1, 0, 2, -1),
        (0, 2, 1, -1),
        (2, 1, 0, -1),
    ] {
        out[a][b][c] = json!(s * sign);
    }
    json!(out)
}

/// The leptons with a concrete model of `ng` generations: the dimension bound, exact entries of the four matrices in
/// generation space. `yE` is any matrix and `yE_dag` its adjoint; `cLL` is symmetric and `cLL_dag` its complex
/// conjugate.
fn leptons_with_values(ng: usize) -> Value {
    let pair = |numerator: usize, denominator: usize, im: i64| {
        [
            json!(format!("{numerator}/{denominator}+({im})*i")),
            json!(format!("{numerator}/{denominator}-({im})*i")),
        ]
    };
    let zero = vec![vec![json!("0"); ng]; ng];
    let (mut y, mut y_dag, mut c, mut c_dag) = (zero.clone(), zero.clone(), zero.clone(), zero);
    for i in 0..ng {
        for j in 0..ng {
            [y[i][j], y_dag[j][i]] = pair(1 + i, 2 + j, i as i64 - 2 * j as i64);
            let (lo, hi) = (i.min(j), i.max(j));
            [c[i][j], c_dag[i][j]] = pair(1 + lo, 2 + hi, 2 * hi as i64 - lo as i64);
        }
    }
    with(&generations_model(), |m| {
        let values = &mut block_mut(m)["values"];
        let mut table = values["sm_one_family"].clone();
        table["dimensions"] = json!({"N_g": ng});
        for (name, entries) in [("yE", y), ("yE_dag", y_dag), ("cLL", c), ("cLL_dag", c_dag)] {
            table[name] = json!({"entries": entries});
        }
        *values = json!({"sm_n_families": table});
    })
}

#[test]
fn symbolic_dimensions_14_23() {
    let v = accepted(
        "the leptons, N_g symbolic, values of the gauge groups only",
        &generations_model(),
    );
    for c in &v.conjugations {
        let generations = c.tensor.starts_with("yE") || c.tensor.starts_with("cLL");
        assert_eq!(c.not_checked_by_value, generations, "{}", c.tensor);
    }
    let v = accepted(
        "the leptons with N_g = 3 and values of yE and cLL",
        &leptons_with_values(3),
    );
    for (tensor, declared) in [
        ("yE", true),
        ("cLL", true),
        ("yE_dag", false),
        ("cLL_dag", false),
    ] {
        let c = v.conjugations.iter().find(|c| c.tensor == tensor).unwrap();
        assert_eq!(c.checked_by_value_in, ["sm_n_families"], "{tensor}");
        assert_eq!(c.declared, declared, "{tensor}");
        assert!(
            !c.not_checked_by_value,
            "a derived relation is checked by value too"
        );
    }
    // a value table on a slot of dimension N_g with N_g unbound
    let m = with(&leptons_with_values(3), |m| {
        block_mut(m)["values"]["sm_n_families"]["dimensions"] = json!({})
    });
    let r = refused("14.23 plant: a value table on a slot with N_g unbound", &m);
    assert_eq!(r.kind, K::UnboundDimension);
    assert!(
        r.context.contains("sm_n_families")
            && (r.context.contains("yE") || r.context.contains("cLL"))
    );
    let m = with(&leptons_with_values(3), |m| {
        block_mut(m)["values"]["sm_n_families"]["dimensions"]["N_c"] = json!(3)
    });
    assert_eq!(
        refused("a binding of no declared symbol", &m).kind,
        K::DimensionBinding
    );
    // the shape of a table is the declared dimensions
    let m = with(&leptons_with_values(3), |m| {
        block_mut(m)["values"]["sm_n_families"]["dimensions"]["N_g"] = json!(2)
    });
    assert_eq!(
        refused("a table of the wrong shape", &m).kind,
        K::ValueShape
    );
    assert_eq!(
        refused("cLL's symmetry violated by value", &cll_not_symmetric()).kind,
        K::ValueSymmetry
    );
    // the conjugation of yE violated by value
    let m = with(&leptons_with_values(2), |m| {
        block_mut(m)["values"]["sm_n_families"]["yE_dag"] =
            block(m)["values"]["sm_n_families"]["yE"].clone()
    });
    assert_eq!(
        refused("yE_dag not the adjoint of yE by value", &m).kind,
        K::ConjugateValue
    );
    // one sign flipped in the entries of an antisymmetric tensor
    let m = with(&multiplet_model(false), |m| {
        let mut e = levi_civita3(1);
        e[0][1][2] = json!(-1);
        block_mut(m)["values"]["sm_one_family"]["epsA"] = json!({"entries": e});
    });
    assert_eq!(
        refused("one sign flipped in epsA's entries", &m).kind,
        K::ValueSymmetry
    );
}

/// The leptons of two generations with one entry of `cLL` (and of its conjugate) changed on one side of the diagonal.
fn cll_not_symmetric() -> Value {
    with(&leptons_with_values(2), |m| {
        for t in ["cLL", "cLL_dag"] {
            block_mut(m)["values"]["sm_n_families"][t]["entries"][0][1] = json!("17");
        }
    })
}

#[test]
fn an_explicit_group_takes_its_values_from_the_model() {
    // SU(2) as an explicit group: generators sigma/2 and eps as exact entries
    let m = with(&multiplet_model(false), |m| {
        let g = block_mut(m)["groups"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|g| g["name"] == "W")
            .unwrap();
        g["kind"] = json!("explicit");
        g.as_object_mut().unwrap().remove("n");
        let half = |s: &str| json!(s);
        let t = json!([
            [[half("0"), half("1/2")], [half("1/2"), half("0")]],
            [[half("0"), half("-1/2*i")], [half("1/2*i"), half("0")]],
            [[half("1/2"), half("0")], [half("0"), half("-1/2")]]
        ]);
        let v = &mut block_mut(m)["values"]["sm_one_family"];
        v["TW"] = json!({"entries": t});
        v["epsA"] = json!({"entries": levi_civita3(1)});
        v["epsF"] = json!({"entries": [[0, 1], [-1, 0]]});
        v["epsFb"] = json!({"entries": [[0, 1], [-1, 0]]});
    });
    admitted("W explicit with exact generators", &m);
    let bad = with(&m, |m| {
        block_mut(m)["values"]["sm_one_family"]["TW"]["entries"][1] =
            json!([["0", "1/2*i"], ["-1/2*i", "0"]])
    });
    let r = refused("sigma_2 / 2 with its sign flipped", &bad);
    assert!(matches!(r.kind, K::Commutator), "{}", r.name());
}

#[test]
fn verdicts_and_forms_do_not_depend_on_values() {
    for m in [multiplet_model(false), component_colour_declared()] {
        let with_values = admitted("with values", &m);
        let without = with(&m, |m| {
            block_mut(m).as_object_mut().unwrap().remove("values");
        });
        let without_values = admitted("without values", &without);
        let b = with_values.block.as_ref().unwrap();
        for (rule, e) in &b.rules {
            for k in 0..e.rows.len() {
                let x = with_values
                    .canonical(&with_values.row_explicit(rule, k).unwrap())
                    .unwrap();
                let y = without_values
                    .canonical(&without_values.row_explicit(rule, k).unwrap())
                    .unwrap();
                assert_eq!(x.sha256(), y.sha256(), "{rule} row {k}");
            }
        }
    }
}

/// The mutation table, value families and check 2: with the family switched
/// off the plant is not refused by its name (the mutant is caught).
#[test]
fn mutation_table_values_and_check_2() {
    use feynkit_renorm::index_model::validate::{Level, Switches, check_with};
    use std::collections::BTreeSet;
    let skip = |off: &[&'static str]| Switches {
        skip_format2: true,
        off: off.iter().copied().collect::<BTreeSet<_>>(),
        ..Switches::default()
    };
    let flip_tg = |m: &mut Value| {
        let t = block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|t| t["name"] == "TG")
            .unwrap();
        t["conjugate"]["factor"] = json!("-1");
    };
    let rows: Vec<(&str, Value, K)> = vec![
        ("values", cll_not_symmetric(), K::ValueSymmetry),
        (
            "commutator",
            with(&multiplet_model(false), |m| {
                block_mut(m)["values"]["sm_one_family"]["epsA"] =
                    json!({"entries": levi_civita3(-1)})
            }),
            K::Commutator,
        ),
        (
            "conjugate_value",
            with(&multiplet_model(false), flip_tg),
            K::ConjugateValue,
        ),
        (
            "orders_check2",
            with(&free_coefficients_model(), |m| {
                let name = coupling_of(m, "deltaS1_W_gh_W_gh_Wbar");
                let c = m["couplings"]
                    .as_array_mut()
                    .unwrap()
                    .iter_mut()
                    .find(|c| c["name"] == name.as_str())
                    .unwrap();
                c["orders"] = json!([["GW", 3], ["CT", 1]]);
            }),
            K::BookkeepingOrders,
        ),
    ];
    println!("| family switched off | plant | with the check | with the mutant |");
    for (family, m, kind) in rows {
        let with_check = check_with(&m, Level::Schema, &skip(&[])).expect_err(family);
        assert_eq!(with_check.kind, kind, "{family}");
        let mutant = check_with(&m, Level::Schema, &skip(&[family]));
        let shown = mutant.as_ref().map_or_else(
            |r| format!("refused [{}]", r.name()),
            |_| "ACCEPTED".to_owned(),
        );
        println!(
            "| {family} | {kind:?} | refused [{}] | {shown} |",
            with_check.name()
        );
        assert!(
            mutant.as_ref().map_or_else(|r| r.kind != kind, |_| true),
            "{family}: the mutant still refuses"
        );
    }
}
