//! Every plant is a required refusal, asserted by its exact name, on the five-space test model of
//! `ng_flavour_support` (and the accepted one-family model where the check is shared).
//! - Two generation slots on one physical fermion line (the second declared flavour pair, and a class leg with two
//!   generation slots): `flavour_two_chains`;
//! - a coordinate shifted by a producer prime is caught in the check's independent prime, the check's prime named by a
//!   written line is refused `check_prime`; networks and coordinates are a bijection (`written_join`), a generated
//!   class without lines is refused (`written_empty`), a coordinate outside the basis is refused (`written_index`),
//!   never a panic;
//! - every reader takes the form of the LOADED MODEL: the flavour fields of a flavoured class's values removed (schema
//!   `/1`) are refused `flavour_schema`, a word not of the model's alphabet or not on the class's legs is refused, a
//!   repeated power is refused `flavour_not_canonical`, a repeated key `duplicate_key`.

mod ng_flavour_support;

use feynkit_renorm::networks::build::NetModel;
use feynkit_renorm::networks::dotonly::class_legs;
use feynkit_renorm::networks::flavour::{FlavourCtx, TWO_CHAINS};
use feynkit_renorm::networks::formats::SlotInfo;
use ng_flavour_support::*;
use serde_json::{Value, json};

// ----------------------------------------------------------------------------------------------- the writer

/// The plant (`review1/two-slots.py`), in Rust: a second declared flavour pair `gen.X`/`gen.Xbar` in the flavour
/// group, its slot appended to every particle with a generation slot, and a spectator delta `delta[gen.X](leg(a),
/// leg(b))` across the fermion bilinear of every rule with fermion legs.
fn two_slot_model() -> Value {
    let mut v = five_space();
    let rules: Vec<(String, usize, usize)> = v["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|r| {
            let l: Vec<(usize, bool)> = r["particles"]
                .as_array()
                .unwrap()
                .iter()
                .enumerate()
                .filter_map(|(i, p)| gen_field(p.as_str().unwrap()).map(|(_, c)| (i + 1, c)))
                .collect();
            if l.is_empty() {
                return None;
            }
            let a = l.iter().find(|x| !x.1).unwrap().0;
            let b = l.iter().find(|x| x.1).unwrap().0;
            Some((r["name"].as_str().unwrap().to_owned(), a, b))
        })
        .collect();
    let im = &mut v["extensions"]["hepkit_renorm"]["index_model"];
    im["index_spaces"].as_array_mut().unwrap().extend([
        json!({"name": "gen.X", "dim": "N_g", "dual": "gen.Xbar"}),
        json!({"name": "gen.Xbar", "dim": "N_g", "dual": "gen.X"}),
    ]);
    for g in im["groups"].as_array_mut().unwrap() {
        if g["kind"] == "flavour" {
            g["spaces"]["X"] = json!("gen.X");
            g["spaces"]["Xbar"] = json!("gen.Xbar");
        }
    }
    for (_, p) in im["particles"].as_object_mut().unwrap() {
        let slots = p["slots"].as_array_mut().unwrap();
        if slots.iter().any(|s| s.as_str().unwrap().starts_with("gen.")) {
            slots.push(json!("gen.X"));
        }
    }
    for (name, a, b) in rules {
        for row in im["rules"][&name]["rows"].as_array_mut().unwrap() {
            let n = row["network"].as_str().unwrap().to_owned();
            row["network"] = json!(format!("({n})*delta[gen.X](leg({a}),leg({b}))"));
        }
    }
    v
}

#[test]
fn a_second_flavour_pair_on_every_fermion_is_refused_two_chains() {
    let m = model(&two_slot_model());
    let e = feynkit_renorm::networks::flavour::alphabet(&m).unwrap_err();
    assert_eq!(e.name, TWO_CHAINS, "{e:?}");
    // the class's projection (the `networks` run on Q_Qbar) is refused by the same name, first
    let e = project(&m, &["Q", "Qbar"], "sm_one_family").unwrap_err();
    assert_eq!(e, TWO_CHAINS);
}

#[test]
fn a_class_leg_with_two_generation_slots_is_refused_two_chains() {
    let m = model(&five_space());
    let graphs = build(&m, &["Q", "Qbar"], 1);
    let mut legs = class_legs(&["Q".to_owned(), "Qbar".to_owned()], &graphs).unwrap();
    assert!(FlavourCtx::new(&m, &legs, "Q_Qbar").unwrap().is_some(), "the clean legs are admitted");
    legs[0].slots.push(SlotInfo { space: "gen.U".into(), group: Some("Fl".into()), rep: Some("U".into()) });
    let e = FlavourCtx::new(&m, &legs, "Q_Qbar").unwrap_err();
    assert_eq!(e.name, TWO_CHAINS, "{e:?}");
}

// ----------------------------------------------------------------------------------------------------- the checks

mod checks {
    use super::*;
    use feynkit_renorm::exact::PrimeSequence;
    use feynkit_renorm::index_model::Qi;
    use feynkit_renorm::networks::project::MAX_PRIMES;
    use feynkit_renorm::networks::verify::{CHECK_FIELDS, verify_class, verify_flavour};

    fn flavour(m: &NetModel, fields: &[&str], plant: impl Fn(&mut Vec<feynkit_renorm::networks::formats::NetworksLine>, &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>)) -> Result<feynkit_renorm::networks::verify::FlavourCheck, String> {
        let (line, mut nets, mut coords) = written(m, fields)?;
        plant(&mut nets, &mut coords);
        verify_flavour(m, &line, &nets, &coords, "sm_ng_n3", None).map_err(|e| e.name)
    }

    fn plain(m: &NetModel, fields: &[&str], plant: impl Fn(&mut Vec<feynkit_renorm::networks::formats::NetworksLine>, &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>)) -> Result<feynkit_renorm::networks::verify::VerifyOutcome, String> {
        let (line, mut nets, mut coords) = written(m, fields)?;
        plant(&mut nets, &mut coords);
        verify_class(m, &line, &nets, &coords, None).map_err(|e| e.name)
    }

    /// The plant (`review1/prime`): the first coordinate shifted by the first producer prime. In the producer's
    /// prime the shift is invisible; the check's independent prime sees it.
    #[test]
    fn a_coordinate_shifted_by_a_producer_prime_is_caught() {
        let m = model(&five_space_numeric());
        let clean = flavour(&m, &["Q", "Qbar"], |_, _| {}).unwrap();
        assert_eq!(clean.mismatches(), 0);
        let c = flavour(&m, &["Q", "Qbar"], |_, coords| {
            let p = coords[0].primes[0];
            let x = &mut coords[0].coordinates[0];
            x.value = x.value.add(&Qi::int(p as i64));
        })
        .unwrap();
        assert!(c.line_mismatches > 0, "{c:?}");
        // the same in the one-family check (verify_class): refused written_residual
        let a = model(&accepted());
        assert!(plain(&a, &["Q", "Qbar"], |_, _| {}).is_ok());
        let e = plain(&a, &["Q", "Qbar"], |_, coords| {
            let p = coords[0].primes[0];
            let x = &mut coords[0].coordinates[0];
            x.value = x.value.add(&Qi::int(p as i64));
        })
        .unwrap_err();
        assert_eq!(e, "written_residual");
    }

    /// A coordinate shifted by ONE of the check's own primes is zero there and not in the other: refused, not passed.
    #[test]
    fn a_coordinate_shifted_by_a_check_prime_is_a_disagreement() {
        let m = model(&five_space_numeric());
        for check in PrimeSequence::standard().skip(MAX_PRIMES).take(CHECK_FIELDS).map(|f| f.p()) {
            let e = flavour(&m, &["Q", "Qbar"], |_, coords| {
                let x = &mut coords[0].coordinates[0];
                x.value = x.value.add(&Qi::int(check as i64));
            })
            .unwrap_err();
            assert_eq!(e, "check_primes_disagree");
        }
    }

    #[test]
    fn a_line_produced_in_the_check_prime_is_refused() {
        let m = model(&five_space_numeric());
        let a = model(&accepted());
        for check in PrimeSequence::standard().skip(MAX_PRIMES).take(CHECK_FIELDS).map(|f| f.p()) {
            let e = flavour(&m, &["Q", "Qbar"], |_, coords| coords[0].primes.push(check)).unwrap_err();
            assert_eq!(e, "check_prime");
            let e = plain(&a, &["B", "B"], |_, coords| coords[0].primes.push(check)).unwrap_err();
            assert_eq!(e, "check_prime");
        }
    }

    /// The plants (`review1/duplicate`, `review1/empty`): the last coordinates line replaced by the first; both files
    /// empty for a generated class; a networks line repeated.
    #[test]
    fn networks_and_coordinates_are_a_bijection_and_never_empty() {
        let m = model(&five_space_numeric());
        let a = model(&accepted());
        let last_is_first = |_: &mut Vec<_>, coords: &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>| {
            let first = coords[0].clone();
            *coords.last_mut().unwrap() = first;
        };
        assert_eq!(flavour(&m, &["Q", "Qbar"], last_is_first).unwrap_err(), "written_join");
        assert_eq!(plain(&a, &["Q", "Qbar"], last_is_first).unwrap_err(), "written_join");
        let empty = |nets: &mut Vec<feynkit_renorm::networks::formats::NetworksLine>, coords: &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>| {
            nets.clear();
            coords.clear();
        };
        assert_eq!(flavour(&m, &["H", "Hdag"], empty).unwrap_err(), "written_empty");
        assert_eq!(plain(&a, &["H", "Hdag"], empty).unwrap_err(), "written_empty");
        let twice = |nets: &mut Vec<feynkit_renorm::networks::formats::NetworksLine>, coords: &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>| {
            let n = nets[0].clone();
            let c = coords[0].clone();
            nets.push(n);
            coords.push(c);
        };
        assert_eq!(flavour(&m, &["Q", "Qbar"], twice).unwrap_err(), "written_join");
        assert_eq!(plain(&a, &["Q", "Qbar"], twice).unwrap_err(), "written_join");
        // a decoration dropped from both files: the class line's counts disagree
        let dropped = |nets: &mut Vec<feynkit_renorm::networks::formats::NetworksLine>, coords: &mut Vec<feynkit_renorm::networks::formats::CoordinatesLine>| {
            nets.pop();
            coords.retain(|c| nets.iter().any(|n| n.graph == c.graph && n.labels == c.labels));
        };
        assert_eq!(flavour(&m, &["Q", "Qbar"], dropped).unwrap_err(), "written_join");
    }

    /// The N = 3 tables live in a separate file bound by digest, never in the model. The set installed in memory
    /// checks the production model's written files with 0 mismatches; another digest is refused
    /// `flavour_values_digest`; a model that already has a set of that name is refused `flavour_values`.
    #[test]
    fn the_n3_tables_are_a_separate_file_bound_by_its_digest() {
        use feynkit_renorm::networks::verify::model_with_values;
        let text = serde_json::to_string(&five_space()).unwrap();
        let set = five_space_numeric()["extensions"]["hepkit_renorm"]["index_model"]["values"]["sm_ng_n3"].clone();
        let bytes = serde_json::to_vec(&json!({"name": "sm_ng_n3", "values": set})).unwrap();
        let sha = feynkit_renorm::group_graphs::sha256_hex(&bytes);
        let (mc, name) = model_with_values(&text, &bytes, &sha).unwrap();
        assert_eq!(name, "sm_ng_n3");
        let m = model(&five_space());
        let (line, nets, coords) = written(&m, &["H", "Hdag"]).unwrap();
        let c = verify_flavour(&mc, &line, &nets, &coords, &name, None).unwrap();
        assert_eq!(c.mismatches(), 0, "{c:?}");
        assert!(c.terms > 0 && c.lines > 0);
        let name_of = |r: Result<(NetModel, String), feynkit_renorm::networks::build::NetRefusal>| match r {
            Ok(_) => "admitted".to_owned(),
            Err(e) => e.name,
        };
        assert_eq!(name_of(model_with_values(&text, &bytes, &"0".repeat(64))), "flavour_values_digest");
        let inside = serde_json::to_string(&five_space_numeric()).unwrap();
        assert_eq!(name_of(model_with_values(&inside, &bytes, &sha)), "flavour_values");
    }

    /// A rule whose rows differ ONLY by a closed flavour trace (the shape of the written `DeltaS1_B_B_H_Hbar`; here
    /// the five-space model's `DeltaS1_W_W_W_W`, its third row replaced by its second times `Tr(y_u y_u_dag)`) is
    /// admitted by `model_with_values` with the N = 3 set, in which the trace is a number and the two rows are
    /// proportional; the same set as one of the model's OWN value sets is still refused
    /// `index_model.dependent_directions` by name, by the production loader and by `model_with_values` alike (the
    /// exclusion is the installed set's name only).
    #[test]
    fn rows_apart_by_a_flavour_trace_pass_the_installed_set_and_stay_refused_in_the_models_own_sets() {
        use feynkit_renorm::networks::verify::model_with_values;
        let traced = |mut v: Value| {
            let rows = v["extensions"]["hepkit_renorm"]["index_model"]["rules"]["DeltaS1_W_W_W_W"]["rows"]
                .as_array_mut()
                .unwrap();
            assert_eq!(rows.len(), 3);
            let second = rows[1]["network"].as_str().unwrap().to_owned();
            rows[2]["network"] = json!(format!("({second})*y_u(sum(5),sum(6))*y_u_dag(sum(6),sum(5))"));
            v
        };
        let refusal = |r: Result<NetModel, feynkit_renorm::networks::build::NetRefusal>| match r {
            Ok(_) => ("admitted".to_owned(), String::new()),
            Err(e) => (e.name, e.detail),
        };
        // the production model (sm_one_family only: no Yukawa tables, so no by-value check of the rule) loads
        let text = serde_json::to_string(&traced(five_space())).unwrap();
        assert_eq!(refusal(NetModel::from_text(&text)).0, "admitted");
        // the N = 3 set installed from its file: the trace collapses, the installed set is left out by value
        let set = five_space_numeric()["extensions"]["hepkit_renorm"]["index_model"]["values"]["sm_ng_n3"].clone();
        let bytes = serde_json::to_vec(&json!({"name": "sm_ng_n3", "values": set.clone()})).unwrap();
        let sha = feynkit_renorm::group_graphs::sha256_hex(&bytes);
        let (_, name) = model_with_values(&text, &bytes, &sha).unwrap();
        assert_eq!(name, "sm_ng_n3");
        // the same set as the model's OWN: refused by name by the production loader ...
        let inside = serde_json::to_string(&traced(five_space_numeric())).unwrap();
        let (n, d) = refusal(NetModel::from_text(&inside));
        assert_eq!(n, "index_model.dependent_directions", "{d}");
        assert!(d.contains("rules.DeltaS1_W_W_W_W") && d.contains("by value in concrete model sm_ng_n3"), "{d}");
        // ... and by model_with_values installing another set: only the installed name is left out
        let other = serde_json::to_vec(&json!({"name": "sm_ng_n3_file", "values": set})).unwrap();
        let osha = feynkit_renorm::group_graphs::sha256_hex(&other);
        let (n, d) = refusal(model_with_values(&inside, &other, &osha).map(|(m, _)| m));
        assert_eq!(n, "index_model.dependent_directions", "{d}");
        assert!(d.contains("by value in concrete model sm_ng_n3 ("), "{d}");
    }

    /// The plant (`review1/index`): a coordinate on element 123 of a one-element basis: refused
    /// `written_index`, never an index panic.
    #[test]
    fn a_coordinate_outside_the_basis_is_refused_not_a_panic() {
        let m = model(&five_space_numeric());
        let e = flavour(&m, &["Q", "Qbar"], |_, coords| coords[0].coordinates[0].j = 123).unwrap_err();
        assert_eq!(e, "written_index");
        let a = model(&accepted());
        let e = plain(&a, &["Q", "Qbar"], |_, coords| coords[0].coordinates[0].j = 123).unwrap_err();
        assert_eq!(e, "written_index");
    }

    /// A written `delta[gen.Q]` with a third argument (the
    /// network's sha256 left as written, so the files still join): refused `flavour_type` by the walk before any
    /// index, never a panic.
    #[test]
    fn a_generation_delta_with_three_arguments_is_refused_not_a_panic() {
        use feynkit_renorm::networks::formats::LabelRef;
        let m = model(&five_space_numeric());
        let e = flavour(&m, &["Q", "Qbar"], |nets, _| {
            let f = nets
                .iter_mut()
                .flat_map(|n| n.network.terms.iter_mut())
                .flat_map(|t| t.factors.iter_mut())
                .find(|f| f.head == "delta" && f.space.as_deref() == Some("gen.Q"))
                .expect("a generation delta in Q_Qbar");
            let extra = f.args[0];
            f.args.push(extra);
            assert!(matches!(f.args[2], LabelRef::Open { .. } | LabelRef::Sum(_)));
        })
        .unwrap_err();
        assert_eq!(e, "flavour_type");
    }
}

// -------------------------------------------------------------------------------------------------- the readers

mod readers {
    use super::*;
    use feynkit_renorm::networks::flavour::value_form;
    use feynkit_renorm::networks::formats::{CoordinatesLine, DUPLICATE_KEY, FLAVOUR_SCHEMA, ValueForm};

    /// The flavour fields of every `H_Hdag` value removed and the schema set to `/1`: refused in the form of the
    /// loaded model (a flavour group), never read as a model without one; the keys removed under `/2`: refused; a
    /// flavoured line read in the one-family form: refused.
    #[test]
    fn stripped_flavour_fields_are_refused_in_the_form_of_the_loaded_model() {
        let m = model(&five_space());
        let (_, lines) = project(&m, &["H", "Hdag"], "sm_one_family").unwrap();
        let w = words(&m, &["H", "Hdag"]);
        assert!(lines.len() > 1);
        for l in &lines {
            let mut v = l.to_json();
            assert_eq!(&CoordinatesLine::read(&v, value_form(&w)).unwrap(), l);
            v["schema"] = json!("gamma5.multiplet.coordinates/1");
            for c in v["coordinates"].as_array_mut().unwrap() {
                c.as_object_mut().unwrap().remove("flavour");
            }
            let e = CoordinatesLine::read(&v, value_form(&w)).unwrap_err().0;
            assert!(e.starts_with(FLAVOUR_SCHEMA), "{e}");
            v["schema"] = json!("gamma5.multiplet.coordinates/2");
            let e = CoordinatesLine::read(&v, value_form(&w)).unwrap_err().0;
            assert!(e.starts_with(FLAVOUR_SCHEMA), "{e}");
            let e = CoordinatesLine::read(&l.to_json(), ValueForm::Plain).unwrap_err().0;
            assert!(e.starts_with(FLAVOUR_SCHEMA), "{e}");
        }
    }

    fn replaced(line: &CoordinatesLine, from: &str, to: &str) -> Value {
        let mut v = line.to_json();
        for c in v["coordinates"].as_array_mut().unwrap() {
            if c["flavour"] == from {
                c["flavour"] = json!(to);
            }
        }
        v
    }

    /// A letter the model does not have, a chain on a class without generation legs, a chain on the wrong
    /// spaces of the class's legs, a repeated power: each refused by its name in the form of the loaded model.
    #[test]
    fn every_word_is_admitted_against_the_model_and_the_class_legs() {
        let m = model(&five_space());
        let hw = words(&m, &["H", "Hdag"]);
        let (_, hh) = project(&m, &["H", "Hdag"], "sm_one_family").unwrap();
        let line = hh
            .iter()
            .find(|l| l.coordinates.iter().any(|c| c.flavour.as_deref() == Some("Tr(y_e y_e^dag)")))
            .unwrap();
        let read = |v: &Value| CoordinatesLine::read(v, value_form(&hw)).unwrap_err().0;
        let e = read(&replaced(line, "Tr(y_e y_e^dag)", "Tr(y_typo y_typo^dag)"));
        assert!(e.contains("[flavour_unknown_letter]"), "{e}");
        let e = read(&replaced(line, "Tr(y_e y_e^dag)", "[1]_(0,0)"));
        assert!(e.contains("[flavour_labels]"), "{e}");
        let e = read(&replaced(line, "Tr(y_e y_e^dag)", "N_g^4294967295 N_g^1 Tr(y_e y_e^dag)"));
        assert!(e.contains("[flavour_not_canonical]"), "{e}");
        let qw = words(&m, &["Q", "Qbar"]);
        let (_, qq) = project(&m, &["Q", "Qbar"], "sm_one_family").unwrap();
        let line = qq
            .iter()
            .find(|l| l.coordinates.iter().any(|c| c.flavour.as_deref() == Some("[y_u y_u^dag]_(0,0)")))
            .unwrap();
        assert!(CoordinatesLine::read(&line.to_json(), value_form(&qw)).is_ok());
        for wrong in ["[y_u]_(0,0)", "[y_u^dag y_u]_(0,0)", "[y_u y_u^dag]_(0,1)"] {
            let e = CoordinatesLine::read(&replaced(line, "[y_u y_u^dag]_(0,0)", wrong), value_form(&qw)).unwrap_err().0;
            assert!(e.contains("[flavour_type]") || e.contains("[flavour_labels]"), "{wrong}: {e}");
        }
    }

    /// A coordinate key `(j, dimension_factor, flavour)` repeated.
    #[test]
    fn a_repeated_coordinate_key_is_refused() {
        let m = model(&five_space());
        let w = words(&m, &["H", "Hdag"]);
        let (_, hh) = project(&m, &["H", "Hdag"], "sm_one_family").unwrap();
        let mut v = hh[0].to_json();
        let c0 = v["coordinates"][0].clone();
        v["coordinates"].as_array_mut().unwrap().push(c0);
        let e = CoordinatesLine::read(&v, value_form(&w)).unwrap_err().0;
        assert!(e.starts_with(DUPLICATE_KEY), "{e}");
    }
}
