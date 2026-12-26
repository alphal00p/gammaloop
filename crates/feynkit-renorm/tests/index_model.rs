//! The index model: the types, the reader, the writer, the grammar of networks and the fingerprint.
//! Every control asserts the refusal's NAME.

mod index_model_support;

use feynkit_renorm::index_model::{
    IndexModel, Network, Qi, RefusalKind, canonical_json_bytes, fingerprint, model_fingerprint,
};
use index_model_support::*;
use serde_json::{Value, json};

/// The fingerprints of the one-family model and of its colour sector. The engine's guard computes the second one with
/// code of its own (`gammalooprs`, `uv/multiplet_guard_tests.rs`).
#[test]
fn the_models_keep_their_fingerprints() {
    for (what, m, sha) in [
        (
            "the one-family Standard Model",
            port(),
            "4492fdcec40a8009331b367d81325f9c8df7242a7d44c9a9a283e439f96c90f8",
        ),
        (
            COLOUR_SECTOR,
            fixture(COLOUR_SECTOR),
            "3f36f6ccda43730cc69f88a7807f0dfbd6a1d159a35ee0f718786172520dce80",
        ),
    ] {
        assert_eq!(model_fingerprint(&m).unwrap(), sha, "{what}");
    }
}

/// Every entry of the colour sector is the entry of the one-family model: nothing in it was written for a test. Left
/// out are the other groups' representations of a particle and the entries of the particles that are not in it.
#[test]
fn the_colour_sector_is_a_part_of_the_one_family_model() {
    let (whole, part) = (port(), fixture(COLOUR_SECTOR));
    let inside = |what: &str, whole: &Value, part: &Value| {
        let mut n = 0;
        match (whole, part) {
            (Value::Array(w), Value::Array(p)) => {
                for x in p {
                    assert!(w.contains(x), "{what}: {x}");
                    n += 1;
                }
            }
            (Value::Object(w), Value::Object(p)) => {
                for (k, x) in p {
                    assert_eq!(w.get(k), Some(x), "{what}: {k}");
                    n += 1;
                }
            }
            _ => panic!("{what}: two kinds of JSON"),
        }
        assert!(n > 0, "{what}: empty");
        println!("{what}: {n} entries");
    };
    for list in [
        "orders",
        "parameters",
        "couplings",
        "lorentz_structures",
        "propagators",
        "vertex_rules",
        "gauge_groups",
        "regularization",
    ] {
        inside(list, &whole[list], &part[list]);
    }
    let mut colour_only = whole["particles"].clone();
    for p in colour_only.as_array_mut().unwrap() {
        if let Some(r) = p.get_mut("representations").and_then(Value::as_object_mut) {
            r.retain(|group, _| group == "G");
        }
    }
    inside("particles", &colour_only, &part["particles"]);
    let operator = |m: &Value, name: &str| {
        m["operators"]
            .as_array()
            .unwrap()
            .iter()
            .find(|o| o["name"] == name)
            .unwrap()
            .clone()
    };
    for name in ["S0", "Delta1"] {
        let (mut w, mut p) = (operator(&whole, name), operator(&part, name));
        inside(name, &w["vertex_rules"], &p["vertex_rules"]);
        w["vertex_rules"] = Value::Null;
        p["vertex_rules"] = Value::Null;
        assert_eq!(w, p, "{name}");
    }
    let (w, p) = (block(&whole), block(&part));
    assert_eq!(w["conventions"], p["conventions"]);
    for key in ["index_spaces", "groups", "tensors", "particles", "rules"] {
        inside(key, &w[key], &p[key]);
    }
    let hypercharge = |b: &Value| {
        b["gradings"]
            .as_array()
            .unwrap()
            .iter()
            .find(|g| g["name"] == "Y")
            .unwrap()
            .clone()
    };
    assert_eq!(p["gradings"].as_array().unwrap().len(), 1);
    inside("Y", &hypercharge(w)["charges"], &hypercharge(p)["charges"]);
    inside(
        "values",
        &w["values"]["sm_one_family"],
        &p["values"]["sm_one_family"],
    );
    let reverse = |m: &Value| m["extensions"]["hepkit_renorm"]["reverse_map"].clone();
    for key in [
        "particles",
        "vertices",
        "propagators",
        "parameters",
        "orders",
    ] {
        inside(key, &reverse(&whole)[key], &reverse(&part)[key]);
    }
}

fn blocks() -> Vec<(String, Value)> {
    let mut out = vec![(
        "a part of the Standard Model".to_owned(),
        block(&fixture("fragment_multiplets.json")).clone(),
    )];
    for (name, m) in models() {
        out.push((name.to_owned(), block(&m).clone()));
    }
    out
}

#[test]
fn read_write_read_is_the_identity() {
    for (name, b) in blocks() {
        let m = IndexModel::read(&b).unwrap_or_else(|r| panic!("{name}: {r}"));
        let written = m.write();
        let again = IndexModel::read(&written).unwrap_or_else(|r| panic!("{name} written: {r}"));
        assert_eq!(again, m, "{name}");
        // the writer is deterministic: writing again gives the same bytes
        assert_eq!(
            canonical_json_bytes(&again.write()),
            canonical_json_bytes(&written),
            "{name}"
        );
        println!(
            "{name}: read -> write -> read identity, {} rules, {} tensors",
            m.rules.len(),
            m.tensors.len()
        );
    }
}

#[test]
fn insertion_row_example_of_2_2() {
    // 2.2's example: a parameter monomial per product
    let mut b = block(&free_coefficients_model()).clone();
    b["rules"]["deltaS1_W_W"]["rows"][0]["network"] =
        json!("c4*TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(1))");
    b["parameter_orders"] = json!({"c4": []});
    let m = IndexModel::read(&b).unwrap();
    let row = &m.rules["deltaS1_W_W"].rows[0].network;
    assert_eq!(row.terms.len(), 1);
    assert_eq!(row.terms[0].params.get("c4"), Some(&1));
    assert_eq!(IndexModel::read(&m.write()).unwrap(), m);
    assert_eq!(
        m.parameter_orders.as_ref().unwrap()["c4"],
        Vec::<(String, i64)>::new()
    );
}

#[test]
fn network_print_parse_is_the_identity() {
    let mut count = 0;
    for (name, b) in blocks() {
        let m = IndexModel::read(&b).unwrap();
        for (rule, e) in &m.rules {
            for row in &e.rows {
                let text = row.network.to_text();
                assert_eq!(
                    Network::parse(&text).unwrap(),
                    row.network,
                    "{name} {rule}: {text}"
                );
                count += 1;
            }
        }
    }
    for text in [
        "((2+i)/(1-i))*fG(leg(1,1),leg(1,2),leg(2))",
        "g_s^2*(TG(sum(1),leg(1),sum(2))*TG(sum(1),sum(2),leg(2)))",
        "-i/2*dG(leg(1),leg(2),leg(3)) + (1/3-2*i)*x^3*y*dG(leg(1),leg(3),leg(2)) - 7*i*delta[G.A](leg(2),leg(3))*fG(leg(1),sum(1),sum(1))",
        "0",
        "-1/2",
    ] {
        let n = Network::parse(text).unwrap();
        assert_eq!(
            Network::parse(&n.to_text()).unwrap(),
            n,
            "{text} -> {}",
            n.to_text()
        );
        println!("{text}  ->  {}", n.to_text());
        count += 1;
    }
    println!("{count} networks: print -> parse identity");
    for q in [
        "0",
        "1",
        "-1",
        "i",
        "-i",
        "1/2",
        "-3/4*i",
        "(1+i)/2",
        "(2+i)/(1-i)",
        "2^10",
        "(1-i)^3",
    ] {
        let x = Qi::parse(q).unwrap();
        assert_eq!(Qi::parse(&x.to_text()).unwrap(), x, "{q}");
    }
    assert_eq!(
        Qi::parse("(2+i)/(1-i)").unwrap(),
        Qi::parse("1/2+3/2*i").unwrap()
    );
}

/// Writes a JSON value with the keys of every object in REVERSED order and
/// the given indentation.
fn reversed(v: &Value, indent: usize, depth: usize) -> String {
    let pad = |d: usize| " ".repeat(indent * d);
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            keys.reverse();
            let inner: Vec<String> = keys
                .iter()
                .map(|k| {
                    format!(
                        "{}{}: {}",
                        pad(depth + 1),
                        serde_json::to_string(k).unwrap(),
                        reversed(&m[*k], indent, depth + 1)
                    )
                })
                .collect();
            format!("{{\n{}\n{}}}", inner.join(",\n"), pad(depth))
        }
        Value::Array(a) => {
            let inner: Vec<String> = a.iter().map(|x| reversed(x, indent, depth + 1)).collect();
            format!("[ {} ]", inner.join(" ,  "))
        }
        s => serde_json::to_string(s).unwrap(),
    }
}

#[test]
fn fingerprint_ignores_key_order_and_whitespace() {
    let colour = String::from_utf8(fixture_bytes(COLOUR_SECTOR)).unwrap();
    for (f, text) in [
        (COLOUR_SECTOR, colour),
        ("the one-family model", port_text()),
    ] {
        let model: Value = serde_json::from_str(&text).unwrap();
        let other_text = reversed(&model, 3, 0);
        assert_ne!(other_text, text);
        let other: Value = serde_json::from_str(&other_text).unwrap();
        let (a, b) = (
            model_fingerprint(&model).unwrap(),
            model_fingerprint(&other).unwrap(),
        );
        assert_eq!(a, b, "{f}");
        println!("{f}: index_model_sha256 {a} (keys reversed, whitespace changed: the same)");
    }
    // the canonical bytes sort keys by byte order ('B' < 'a') and carry no whitespace
    let v = json!({"a": 1, "B": [true, null, "x y"], "c": {"z": 1.5, "Z": -2}});
    assert_eq!(
        String::from_utf8(canonical_json_bytes(&v)).unwrap(),
        r#"{"B":[true,null,"x y"],"a":1,"c":{"Z":-2,"z":1.5}}"#
    );
}

#[test]
fn control_one_character_of_a_network_row_changes_the_fingerprint() {
    let model = fixture(COLOUR_SECTOR);
    let before = model_fingerprint(&model).unwrap();
    let mut changed = model.clone();
    let row = &mut block_mut(&mut changed)["rules"]["S0_G_G_G_G"]["rows"][0]["network"];
    let text = row.as_str().unwrap().to_owned();
    let new = text.replacen("leg(4)", "leg(3)", 1);
    assert_eq!(new.len(), text.len());
    *row = json!(new);
    let after = model_fingerprint(&changed).unwrap();
    println!("one character changed in S0_G_G_G_G row 0: {before} -> {after}");
    assert_ne!(before, after);
    assert_eq!(fingerprint(block(&model)), before);
}

fn read_refusal(what: &str, b: &Value) -> RefusalKind {
    let r = IndexModel::read(b).expect_err(what);
    println!("{what}: refused [{}] {}", r.name(), r.context);
    r.kind
}

#[test]
fn controls_of_the_reader() {
    let base = block(&fixture("fragment_multiplets.json")).clone();
    // a misspelled key
    let mut b = base.clone();
    b["tensors"][0]["antisymetric"] = b["tensors"][0]["antisymmetric"].clone();
    b["tensors"][0]
        .as_object_mut()
        .unwrap()
        .remove("antisymmetric");
    assert_eq!(read_refusal("antisymetric", &b), RefusalKind::UnknownKey);
    // unknown keys at other depths
    for (what, path) in [
        ("root", vec![]),
        ("index space", vec!["index_spaces", "0"]),
        ("particle", vec!["particles", "Q"]),
        ("rule", vec!["rules", "S0_W_W_W_W"]),
        ("row", vec!["rules", "S0_W_W_W_W", "rows", "0"]),
        ("conjugate", vec!["tensors", "2", "conjugate"]),
        ("grading", vec!["gradings", "0"]),
    ] {
        let mut b = base.clone();
        let mut node = &mut b;
        for k in &path {
            node = match k.parse::<usize>() {
                Ok(i) => &mut node[i],
                Err(_) => &mut node[*k],
            };
        }
        node["rogue"] = json!(1);
        assert_eq!(
            read_refusal(&format!("unknown key in {what}"), &b),
            RefusalKind::UnknownKey
        );
    }
    // groups, heads, values, operators, parameter_orders
    let mut b = base.clone();
    b["groups"][0]["heads"]["generatr"] = json!("TG");
    assert_eq!(read_refusal("heads.generatr", &b), RefusalKind::UnknownKey);
    let mut b = base.clone();
    b["values"]["sm_one_family"]["fG"]["bultin"] = json!("structure");
    assert_eq!(
        read_refusal("values ... bultin", &b),
        RefusalKind::UnknownKey
    );
    let mut b = base.clone();
    b["operators"] =
        json!({"S0": {"ghost_number": 0, "grassmann": "even", "mass_dimension": 4, "spin": 1}});
    assert_eq!(
        read_refusal("operators.S0.spin", &b),
        RefusalKind::UnknownKey
    );
    // an unknown format
    let mut b = base.clone();
    b["format"] = json!("gamma5-index-model/2");
    assert_eq!(read_refusal("format /2", &b), RefusalKind::UnknownFormat);
    // a wrong type
    let mut b = base.clone();
    b["index_spaces"][0]["dim"] = json!(true);
    assert_eq!(read_refusal("dim true", &b), RefusalKind::BadDimension);
    let mut b = base.clone();
    b["tensors"] = json!({"fG": 1});
    assert_eq!(
        read_refusal("tensors an object", &b),
        RefusalKind::WrongType
    );
    let mut b = base.clone();
    b["rules"]["S0_W_W_W_W"]["rank"] = json!("2");
    assert_eq!(read_refusal("rank a string", &b), RefusalKind::WrongType);
    let mut b = base.clone();
    b["particles"]["Q"]["mass_dimension"] = json!("3/0");
    assert_eq!(
        read_refusal("mass dimension 3/0", &b),
        RefusalKind::BadRational
    );
    // networks outside the grammar
    for (text, kind) in [
        ("TG(leg(1),leg(2),leg(3)", RefusalKind::NetworkSyntax),
        ("TG(leg(1),leg(2),leg(3)) TG", RefusalKind::NetworkSyntax),
        (
            "(1/0)*TG(leg(1),leg(2),leg(3))",
            RefusalKind::NetworkZeroDenominator,
        ),
        ("TG(leg(1),leg(2),leg(3))/c1", RefusalKind::NetworkDivision),
        ("TG(leg(1),leg(2),leg(3))^2", RefusalKind::NetworkPower),
        ("c1^0*TG(leg(1),leg(2),leg(3))", RefusalKind::NetworkPower),
        ("TG(leg(1),leg(2),x)", RefusalKind::NetworkArgument),
        ("TG(leg(0),leg(2),leg(3))", RefusalKind::NetworkArgument),
        (
            "I*TG(leg(1),leg(2),leg(3))",
            RefusalKind::ImaginaryUnitToken,
        ),
        (
            "\u{1D456}*TG(leg(1),leg(2),leg(3))",
            RefusalKind::ImaginaryUnitToken,
        ),
        ("1.5*TG(leg(1),leg(2),leg(3))", RefusalKind::NetworkSyntax),
        (
            "lab(1)*TG(leg(1),leg(2),leg(3))",
            RefusalKind::NetworkReservedHead,
        ),
        ("delta(leg(1),leg(2))", RefusalKind::NetworkReservedHead),
    ] {
        let mut b = base.clone();
        b["rules"]["S0_W_Q~_Q"]["rows"][0]["network"] = json!(text);
        assert_eq!(
            read_refusal(&format!("network {text:?}"), &b),
            kind,
            "{text}"
        );
    }
    // names of the grammar
    let mut b = base.clone();
    b["tensors"][0]["name"] = json!("i");
    assert_eq!(
        read_refusal("a tensor named i", &b),
        RefusalKind::ReservedName
    );
    let mut b = base.clone();
    b["index_spaces"][0]["name"] = json!("a-b");
    assert_eq!(read_refusal("a space named a-b", &b), RefusalKind::BadName);
}

#[test]
fn the_reserved_fields_are_typed() {
    let mut b = block(&fixture("fragment_multiplets.json")).clone();
    b["operators"] = json!({"S0": {"ghost_number": 0, "grassmann": "even", "mass_dimension": 4},
                           "Delta1": {"ghost_number": 1, "grassmann": "odd", "mass_dimension": "5"}});
    b["conventions"]["same_kind_spinors"] = json!("(vi) the first in grassmann_order is the row");
    b["particles"]["Q"]["mass_dimension"] = json!("3/2");
    b["tensors"][0]["mass_dimension"] = json!(0);
    let m = IndexModel::read(&b).unwrap();
    assert_eq!(m.operators.as_ref().unwrap().len(), 2);
    assert_eq!(IndexModel::read(&m.write()).unwrap(), m);
}
