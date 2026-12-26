//! The frozen formats of the DOT-only mode (`feynkit_renorm::networks::formats`): every example line of the
//! reference text reads and writes back to the same value; an unknown key, a missing key, a wrong schema, a
//! number not in `Qi::to_text` form, a residual not zero, a basis whose id, sha256 or text is not that of its
//! content are each refused (`format_key`).

use feynkit_renorm::index_model::Qi;
use feynkit_renorm::networks::formats::{
    Basis, BasisElement, BasisFactor, BasisGroup, BasisTerm, C12Counts, ClassBasisLine, ClassCounts, ClassGraph, ClassHeader, ClassKey, ClassLeg, ClassRecord, ContractedKey, ContractedLine, ContractedValue, Coordinate, InvariantKey, CoordinatesLine, DecorationRef, GraphJoin, HEADS_TEXT, InvariantValue, LabelRef, Multidegree, NetFactor, NetTerm, NetworkJson, NetworksLine, Occurrence, RecordJoin, Residual, SlotInfo, ZeroKey, FormatVersion, ValueForm, FlavourAdmission, FormatError, DUPLICATE_KEY, FLAVOUR_SCHEMA,
};
use serde_json::{Value, json};

fn w_slot() -> SlotInfo {
    SlotInfo {
        space: "W.A".into(),
        group: Some("W".into()),
        rep: Some("A".into()),
    }
}

fn leg(k: u32, graph: bool) -> ClassLeg {
    ClassLeg {
        leg: k,
        particle: "W".into(),
        state: "incoming".into(),
        external_index: k - 1,
        slots: vec![w_slot()],
        graph: graph.then(|| GraphJoin {
            edge: i64::from(k) - 1,
            edge_particle: "W".into(),
            vertex: i64::from(k) - 1,
            vertex_slot: 0,
        }),
        record: None,
    }
}

fn networks_line() -> NetworksLine {
    NetworksLine {
        class: "W_W".into(),
        graph: "W_W-0123456789abcdef".into(),
        loops: 2,
        model_fingerprint: "a".repeat(64),
        model_file_sha256: "e".repeat(64),
        index_model_sha256: "b".repeat(64),
        labels: vec![(101, 3)],
        occurrences: vec![
            Occurrence {
                vertex: 0,
                rule: "S0_W_W_W".into(),
                row: 0,
                label: None,
            },
            Occurrence {
                vertex: 3,
                rule: "S0_W_W_W_W".into(),
                row: 0,
                label: Some(101),
            },
        ],
        legs: vec![leg(1, true), leg(2, true)],
        multidegree: Multidegree {
            physical: [("GW".to_owned(), 4)].into(),
            bookkeeping: Default::default(),
        },
        network: NetworkJson {
            zero: false,
            sha256: "c".repeat(64),
            canonical: "gamma5-canon/1\n-1||1|delta[W.A](o(1,0),o(2,0));\n".into(),
            terms: vec![NetTerm {
                coef: Qi::int(-1),
                params: Default::default(),
                dims_number: 1,
                dims_symbols: Default::default(),
                factors: vec![NetFactor {
                    head: "delta".into(),
                    space: Some("W.A".into()),
                    args: vec![LabelRef::Open { leg: 1, slot: 0 }, LabelRef::Open { leg: 2, slot: 0 }],
                }],
                content: Default::default(),
            }],
        },
    }
}

fn basis() -> Basis {
    let mut b = Basis {
        id: String::new(),
        sha256: String::new(),
        groups: vec![BasisGroup {
            group: "W".into(),
            kind: "SU".into(),
            n: 2,
            slots: vec![(1, 0, "A".into()), (2, 0, "A".into())],
            spanning: 1,
            chosen: vec![0],
            rank: 1,
            null_space_dimension: 1,
            invariant_count: 1,
        }],
        elements: vec![BasisElement {
            j: 0,
            name: "W0".into(),
            per_group: vec![0],
            expression: vec![BasisTerm {
                coef: Qi::one(),
                factors: vec![
                    BasisFactor {
                        head: "T".into(),
                        group: "W".into(),
                        args: vec![LabelRef::Open { leg: 1, slot: 0 }, LabelRef::Sum(1), LabelRef::Sum(2)],
                    },
                    BasisFactor {
                        head: "T".into(),
                        group: "W".into(),
                        args: vec![LabelRef::Open { leg: 2, slot: 0 }, LabelRef::Sum(2), LabelRef::Sum(1)],
                    },
                ],
            }],
            normalisation: Qi::parse("3/4").unwrap(),
        }],
        gram: vec![vec![Qi::parse("3/4").unwrap()]],
    };
    b.seal("W_W");
    b
}

fn class_line() -> ClassBasisLine {
    ClassBasisLine {
        class: "W_W".into(),
        legs: vec![leg(1, false), leg(2, false)],
        model_fingerprint: "a".repeat(64),
        model_file_sha256: "e".repeat(64),
        index_model_sha256: "b".repeat(64),
        concrete_model: Some("sm_one_family".into()),
        conventions: json!({"matrix_slots": "(adjoint, row = barred leg, column = unbarred leg)"}),
        heads: json!({"text": HEADS_TEXT, "groups": [{"group": "W", "kind": "SU", "n": 2,
            "spaces": {"A": "W.A", "F": "W.F", "Fbar": "W.Fbar"},
            "T": {"tensor": "TW", "slots": ["W.A", "W.Fbar", "W.F"]},
            "epsf": [{"tensor": "epsF", "slots": ["W.F", "W.F"]}, {"tensor": "epsFb", "slots": ["W.Fbar", "W.Fbar"]}],
            "structure": "epsA", "dsym": null,
            "delta": {"tensor": "delta[W.F]", "slots": ["W.F", "W.Fbar"]}}]}),
        status: "generated".into(),
        refusal: None,
        networks_only: false,
        counts: ClassCounts {
            graphs: 1,
            decorations: 2,
            computed_zero_decorations: Some(0),
            computed_zero_graphs: Some(0),
        },
        basis: Some(basis()),
    }
}

fn coordinates_line() -> CoordinatesLine {
    let b = basis();
    CoordinatesLine {
        class: "W_W".into(),
        graph: "W_W-0123456789abcdef".into(),
        labels: vec![(101, 3)],
        network_sha256: "c".repeat(64),
        index_model_sha256: "b".repeat(64),
        concrete_model: "sm_one_family".into(),
        basis_id: b.id.clone(),
        basis_sha256: b.sha256.clone(),
        coordinates: vec![Coordinate {
            j: 0,
            dimension_factor: Default::default(),
            flavour: None,
            value: Qi::int(-4),
        }],
        zero: false,
        residual: Residual {
            zero: true,
            components: 9,
            evaluations: 36,
        },
        primes: vec![2_146_435_201, 1_074_266_113, 1_107_296_257],
        version: FormatVersion::V1,
    }
}

fn reparse(v: &Value) -> Value {
    serde_json::from_str(&serde_json::to_string(v).unwrap()).unwrap()
}

#[test]
fn every_line_reads_back_to_itself() {
    let n = networks_line();
    let v = reparse(&n.to_json());
    assert_eq!(NetworksLine::read(&v).unwrap(), n);
    let c = coordinates_line();
    let v = reparse(&c.to_json());
    assert_eq!(CoordinatesLine::read(&v, ValueForm::Plain).unwrap(), c);
    let b = class_line();
    let v = reparse(&b.to_json());
    assert_eq!(ClassBasisLine::read(&v).unwrap(), b);
    assert_eq!(
        v["basis"]["elements"][0]["text"],
        "1*T[W](o(1,0),s(1),s(2))*T[W](o(2,0),s(2),s(1))"
    );
    assert_eq!(v["basis"]["completeness"], json!({"rank": 1, "null_space_dimension": 1, "invariant_count": 1}));
    println!("networks.jsonl example: {}", n.to_json());
    println!("coordinates.jsonl example: {}", c.to_json());
    println!("class_bases.jsonl example: {}", b.to_json());
}

#[test]
fn controls_are_refused_by_name() {
    let refused = |v: Value, what: &str, read: &dyn Fn(&Value) -> bool| {
        assert!(!read(&v), "{what} was accepted");
    };
    let net = |v: &Value| NetworksLine::read(v).is_ok();
    let coo = |v: &Value| CoordinatesLine::read(v, ValueForm::Plain).is_ok();
    let cla = |v: &Value| ClassBasisLine::read(v).is_ok();
    // unknown key, missing key, wrong schema
    let mut v = networks_line().to_json();
    v["extra"] = json!(1);
    refused(v, "an unknown key", &net);
    let mut v = networks_line().to_json();
    v.as_object_mut().unwrap().remove("labels");
    refused(v, "a missing key", &net);
    let mut v = networks_line().to_json();
    v["schema"] = json!("gamma5.multiplet.networks/0");
    refused(v, "a wrong schema", &net);
    // labels not ascending
    let mut v = networks_line().to_json();
    v["labels"] = json!([[202, 5], [101, 3]]);
    refused(v, "labels not ascending", &net);
    // a number not in Qi::to_text form
    let mut v = coordinates_line().to_json();
    v["coordinates"][0]["value"] = json!("-8/2");
    refused(v, "a number not in canonical text", &coo);
    // a residual not zero
    let mut v = coordinates_line().to_json();
    v["residual"]["zero"] = json!(false);
    refused(v, "a non-zero residual", &coo);
    // zero flag disagreeing with the coordinates
    let mut v = coordinates_line().to_json();
    v["zero"] = json!(true);
    refused(v, "zero flag", &coo);
    // a basis whose content changed (sha256 no longer its content's)
    let mut v = class_line().to_json();
    v["basis"]["elements"][0]["normalisation"] = json!("1/2");
    refused(v, "a basis edited after sealing", &cla);
    // a basis text that is not the print of its expression
    let mut v = class_line().to_json();
    v["basis"]["elements"][0]["text"] = json!("T[W](o(2,0),s(1),s(2))");
    refused(v, "a text not the expression's", &cla);
    // a head outside the basis heads
    let mut v = class_line().to_json();
    v["basis"]["elements"][0]["expression"][0]["factors"][0]["head"] = json!("f");
    refused(v, "a head outside T, delta, epsf", &cla);
    // a refused status without its refusal
    let mut v = class_line().to_json();
    v["status"] = json!("refused");
    refused(v, "refused without refusal", &cla);
    // heads without its text
    let mut v = class_line().to_json();
    v["heads"]["text"] = json!("T(a,i,j) = (T^a)_{ji}");
    refused(v, "heads text changed", &cla);
    // completeness not the products
    let mut v = class_line().to_json();
    v["basis"]["completeness"]["rank"] = json!(2);
    refused(v, "completeness edited", &cla);
}

fn record_leg(k: u32) -> ClassLeg {
    let mut l = leg(k, false);
    l.record = Some(RecordJoin {
        edge: i64::from(k) - 1,
        momentum: i64::from(k) - 1,
        hedge: i64::from(k) - 1,
    });
    l
}

fn class_record() -> ClassRecord {
    ClassRecord {
        header: ClassHeader {
            class: "W_W".into(),
            order: 2,
            legs: vec![record_leg(1), record_leg(2)],
            model_fingerprint: "a".repeat(64),
            model_file_sha256: "e".repeat(64),
            index_model_sha256: "b".repeat(64),
            concrete_model: "sm_one_family".into(),
            engine_commit: "0123456789".into(),
            contraction_tool_commit: "abcdef0123".into(),
            conventions: class_line().conventions,
            heads: class_line().heads,
            momentum_eliminated: Some(1),
            dimensions: Default::default(),
            row_form: Some("exact_rank".into()),
            loop_ratio: "-1".into(),
            loop_ratio_from: "engine_settings".into(),
            direct: None,
            external_space: None,
        },
        basis: basis(),
        keys: vec![ClassKey {
            r: 0,
            k: 3,
            by_invariant: vec![InvariantValue {
                j: 0,
                dimension_factor: Default::default(),
                flavour: None,
                value: "g^2*sp(p1,p1)".into(),
                terms: 1,
            }],
        }],
        keys_zero_in_sum: vec![ZeroKey {
            r: 0,
            k: 5,
            j: 0,
            dimension_factor: Default::default(),
            flavour: None,
        }],
        graphs: vec![
            ClassGraph {
                id: "W_W-0123456789abcdef".into(),
                loops: 2,
                weight: 1,
                computed_zero: false,
                decorations: vec![DecorationRef {
                    labels: vec![(101, 3)],
                    network_sha256: "c".repeat(64),
                    computed_zero: false,
                }],
            },
            ClassGraph {
                id: "W_W-fedcba9876543210".into(),
                loops: 1,
                weight: -1,
                computed_zero: true,
                decorations: vec![DecorationRef {
                    labels: vec![],
                    network_sha256: "d".repeat(64),
                    computed_zero: true,
                }],
            },
        ],
        c12: C12Counts {
            summary: json!({"graphs": 2, "with_witness": 2, "ordinary_children_examined": 0, "vacuous": 2,
                            "failing": [], "clean": true}),
            unclean: 0,
            cleaned: 1,
        },
        version: FormatVersion::V1,
    }
}

fn contracted_line() -> ContractedLine {
    let mut raw = serde_json::Map::new();
    raw.insert("schema".into(), json!("gammaloop.renormalize.record/1"));
    raw.insert("id".into(), json!("W_W-0123456789abcdef"));
    raw.insert("loops".into(), json!(2));
    raw.insert("status".into(), json!("ok"));
    raw.insert("legs".into(), json!([{"edge": 0, "flow": "sink", "hedge": 0, "momentum": 0, "particle": "W", "pdg": 24}]));
    raw.insert("c12".into(), json!({"clean": true, "computed": true}));
    raw.insert("checks".into(), json!({"auxiliary_mass": false}));
    raw.insert("momentum_eliminated".into(), json!(1));
    ContractedLine {
        raw,
        index_model_sha256: "b".repeat(64),
        class_legs: vec![leg(1, true), leg(2, true)],
        decorations: vec![(vec![(101, 3)], "c".repeat(64))],
        tool_commit: "abcdef0123".into(),
        basis_id: basis().id,
        basis_sha256: basis().sha256,
        removed_fields: vec!["occurrence_labels".into(), "elements".into()],
        keys: vec![ContractedKey {
            r: 0,
            k: 3,
            by_invariant: vec![ContractedValue {
                j: 0,
                dimension_factor: Default::default(),
                flavour: None,
                value: "g^2*sp(p1,p1)".into(),
            }],
        }],
        version: FormatVersion::V1,
    }
}

/// The coordinate of a contracted value is EVERY field but `value` (`InvariantKey`, extensible, never the closed
/// tuple `(j, dimension_factor)`): two values that differ only in a coordinate field other than `j` are two
/// coordinates and are kept; an exact repeat of a coordinate is found by `ContractedKey::repeated` whichever of
/// the two comes first.
#[test]
fn invariant_key_is_every_coordinate_field() {
    let value = |j: usize, dims: &[(&str, u32)], text: &str| ContractedValue {
        j,
        dimension_factor: dims.iter().map(|(s, p)| (s.to_string(), *p)).collect(),
        flavour: None,
        value: text.into(),
    };
    let a = value(0, &[], "g^2");
    let b = value(0, &[("UFO::d", 1)], "g^2");
    assert_eq!(a.key(), InvariantKey { j: 0, dimension_factor: Default::default(), flavour: None });
    assert_ne!(a.key(), b.key(), "a further coordinate field than j makes another coordinate");
    let a2 = value(0, &[], "g^4");
    assert_eq!(a.key(), a2.key(), "the value is not a coordinate");
    let key = |values: Vec<ContractedValue>| ContractedKey { r: 0, k: 1, by_invariant: values };
    assert_eq!(key(vec![a.clone(), b.clone()]).repeated(), None, "two coordinates differing in one field are kept");
    assert_eq!(key(vec![b.clone(), a.clone()]).repeated(), None, "two coordinates differing in one field are kept");
    assert_eq!(key(vec![a.clone(), b.clone(), a2.clone()]).repeated(), Some(&a2), "an exact repeat, the first first");
    assert_eq!(key(vec![a2.clone(), b.clone(), a.clone()]).repeated(), Some(&a), "an exact repeat, the other first");
}

#[test]
fn class_record_and_contracted_line_read_back_and_refuse_controls() {
    let c = class_record();
    let v = reparse(&c.to_json().unwrap());
    assert_eq!(ClassRecord::read(&v, ValueForm::Plain).unwrap(), c);
    assert_eq!(v["c12"], json!({"summary": c.c12.summary, "unclean": 0, "cleaned": 1}));
    let l = contracted_line();
    let v = reparse(&l.to_json());
    assert_eq!(ContractedLine::read(&v, ValueForm::Plain).unwrap(), l);
    println!("class_record.json example: {}", c.to_json().unwrap());
    println!("contracted.jsonl example: {}", l.to_json());
    let rec = |v: &Value| ClassRecord::read(v, ValueForm::Plain).is_ok();
    let con = |v: &Value| ContractedLine::read(v, ValueForm::Plain).is_ok();
    let refused = |v: Value, what: &str, read: &dyn Fn(&Value) -> bool| assert!(!read(&v), "{what} was accepted");
    // class record controls
    let mut v = c.to_json().unwrap();
    v["c12"] = json!({"summary": null, "unclean": 0, "clean": 2});
    refused(v, "the old c12 key clean", &rec);
    let mut v = c.to_json().unwrap();
    v["header"]["extra"] = json!(1);
    refused(v, "an unknown header key", &rec);
    let mut v = c.to_json().unwrap();
    v["header"].as_object_mut().unwrap().remove("momentum_eliminated");
    refused(v, "a missing header key", &rec);
    let mut v = c.to_json().unwrap();
    v["graphs"][1]["weight"] = json!(1);
    refused(v, "a weight not (-1)^(order - loops)", &rec);
    let mut v = c.to_json().unwrap();
    v["graphs"][0]["computed_zero"] = json!(true);
    refused(v, "a graph zero flag disagreeing with its decorations", &rec);
    let mut v = c.to_json().unwrap();
    v["keys"][0]["by_invariant"][0]["j"] = json!(7);
    refused(v, "a j outside the basis", &rec);
    let mut v = c.to_json().unwrap();
    v["keys"][0]["by_invariant"][0]["value"] = json!("lab(101,3)*g^2");
    refused(v, "a label in a class value", &rec);
    let mut v = c.to_json().unwrap();
    v["refusals"] = json!([{"name": "x"}]);
    refused(v, "a refusal in a class record", &rec);
    let mut v = c.to_json().unwrap();
    v["header"]["key_form"] = json!("bmhv_blocks/2");
    refused(v, "a wrong key form", &rec);
    let mut v = c.to_json().unwrap();
    v["basis"]["gram"] = json!([["1/2"]]);
    refused(v, "a basis that is not its sealed content", &rec);
    let mut v = c.to_json().unwrap();
    v["header"]["loop_ratio"] = json!("1");
    refused(v, "a loop ratio other than -1", &rec);
    let mut v = c.to_json().unwrap();
    v["header"].as_object_mut().unwrap().remove("loop_ratio");
    refused(v, "a header without loop_ratio", &rec);
    // contracted line controls
    let mut v = l.to_json();
    v["occurrence_labels"] = json!({"vertices": [], "monomials": [[]]});
    refused(v, "a removed field present", &con);
    let mut v = l.to_json();
    v["keys"][0]["by_invariant"][0]["value"] = json!("lab(101,3)*g^2");
    refused(v, "a label in a key", &con);
    let mut v = l.to_json();
    v["checks"] = json!({"note": "lab(102,1)"});
    refused(v, "a label in a copied field", &con);
    let mut v = l.to_json();
    v["index_model"]["state"] = json!("raw");
    refused(v, "the state raw", &con);
    let mut v = l.to_json();
    v["mystery"] = json!(0);
    refused(v, "an unknown key", &con);
    let mut v = l.to_json();
    v.as_object_mut().unwrap().remove("class_legs");
    refused(v, "a missing key", &con);
    let mut v = l.to_json();
    v["status"] = json!("refused");
    refused(v, "a status other than ok", &con);
}

fn slot(space: &str, rep: &str) -> SlotInfo {
    SlotInfo {
        space: space.into(),
        group: Some("W".into()),
        rep: Some(rep.into()),
    }
}

fn leg_with(k: u32, particle: &str, slots: Vec<SlotInfo>) -> ClassLeg {
    ClassLeg {
        leg: k,
        particle: particle.into(),
        state: "incoming".into(),
        external_index: k - 1,
        slots,
        graph: None,
        record: None,
    }
}

fn basis_of(class: &str, factors: Vec<BasisFactor>) -> Basis {
    let mut b = Basis {
        id: String::new(),
        sha256: String::new(),
        groups: vec![],
        elements: vec![BasisElement {
            j: 0,
            name: "W0".into(),
            per_group: vec![0],
            expression: vec![BasisTerm { coef: Qi::one(), factors }],
            normalisation: Qi::int(2),
        }],
        gram: vec![vec![Qi::int(2)]],
    };
    b.seal(class);
    b
}

/// TEXT CORRECTED: a basis delta joins one F and one Fbar label IN EITHER ORDER; two labels of one space are refused;
/// T keeps its order (A, Fbar, F); epsf all F or all Fbar.
#[test]
fn basis_slot_types_are_checked() {
    use feynkit_renorm::networks::formats::check_basis_slots;
    let f = |h: &str, args: Vec<LabelRef>| BasisFactor { head: h.into(), group: "W".into(), args };
    let o = |leg, slot| LabelRef::Open { leg, slot };
    let legs = vec![
        leg_with(1, "L", vec![slot("W.F", "F")]),
        leg_with(2, "Lbar", vec![slot("W.Fbar", "Fbar")]),
        leg_with(3, "W", vec![slot("W.A", "A")]),
        leg_with(4, "H", vec![slot("W.F", "F")]),
    ];
    // delta in either order: accepted
    check_basis_slots(&basis_of("c", vec![f("delta", vec![o(1, 0), o(2, 0)])]), &legs).unwrap();
    check_basis_slots(&basis_of("c", vec![f("delta", vec![o(2, 0), o(1, 0)])]), &legs).unwrap();
    // PLANT: a delta between two F slots: refused
    let e = check_basis_slots(&basis_of("c", vec![f("delta", vec![o(1, 0), o(4, 0)])]), &legs).unwrap_err();
    println!("delta F-F: {e}");
    assert!(e.0.contains("delta"));
    // T in its order (A, Fbar, F): accepted; transposed: refused
    check_basis_slots(&basis_of("c", vec![f("T", vec![o(3, 0), o(2, 0), o(1, 0)])]), &legs).unwrap();
    let e = check_basis_slots(&basis_of("c", vec![f("T", vec![o(3, 0), o(1, 0), o(2, 0)])]), &legs).unwrap_err();
    println!("T transposed: {e}");
    // epsf on two F: accepted; on F and Fbar: refused
    check_basis_slots(&basis_of("c", vec![f("epsf", vec![o(1, 0), o(4, 0)])]), &legs).unwrap();
    assert!(check_basis_slots(&basis_of("c", vec![f("epsf", vec![o(1, 0), o(2, 0)])]), &legs).is_err());
    // epsf on a T's row through a summed label: the summed label is F at the epsf (dual of the T's Fbar row)
    check_basis_slots(
        &basis_of(
            "c",
            vec![f("T", vec![o(3, 0), LabelRef::Sum(1), o(4, 0)]), f("epsf", vec![o(1, 0), LabelRef::Sum(1)])],
        ),
        &legs,
    )
    .unwrap();
}

/// The networks-only mode of a model without values is NAMED in the class line (`mode`), its fixed texts on groups
/// and arithmetic are null, and the strict reader accepts the field ONLY in that mode; a line of a model with values
/// is the format's line without the mode (no `mode` key).
#[test]
fn the_networks_only_mode_is_named_and_refused_with_values() {
    use feynkit_renorm::networks::formats::{CLASS_LINE_MODE_KEY, NETWORKS_ONLY, arithmetic_json};
    let read = |v: &Value| ClassBasisLine::read(v);
    // CONTROL: a line with values has no `mode` key and the fixed texts
    let with = class_line();
    let v = with.to_json();
    assert!(v.get(CLASS_LINE_MODE_KEY).is_none());
    assert_eq!(v["arithmetic"], arithmetic_json());
    assert_eq!(v["heads"]["text"], HEADS_TEXT);
    assert!(!read(&v).unwrap().networks_only);
    // the networks-only line
    let mut l = class_line();
    l.concrete_model = None;
    l.basis = None;
    l.counts.computed_zero_decorations = None;
    l.counts.computed_zero_graphs = None;
    l.heads = json!({"text": HEADS_TEXT, "groups": []});
    l.networks_only = true;
    let v = l.to_json();
    assert_eq!(v[CLASS_LINE_MODE_KEY], NETWORKS_ONLY);
    assert!(v["arithmetic"].is_null() && v["heads"]["text"].is_null());
    let back = read(&v).unwrap();
    assert!(back.networks_only);
    assert_eq!(back.to_json(), v);
    // PLANTS: the mode with values (a concrete model, a basis, computed zeros) is refused
    let mut p = v.clone();
    p["concrete_model"] = json!("sm_one_family");
    assert!(read(&p).unwrap_err().0.contains("networks-only mode with values"));
    let mut p = v.clone();
    p["basis"] = with.to_json()["basis"].clone();
    assert!(read(&p).is_err());
    let mut p = v.clone();
    p["counts"]["computed_zero_decorations"] = json!(0);
    assert!(read(&p).unwrap_err().0.contains("networks-only mode with values"));
    // the mode with a fixed text not null is refused
    let mut p = v.clone();
    p["arithmetic"] = arithmetic_json();
    assert!(read(&p).is_err());
    let mut p = v.clone();
    p["heads"]["text"] = json!(HEADS_TEXT);
    assert!(read(&p).is_err());
    // a line WITHOUT the mode whose texts are null (lost, not by design) is refused
    let mut p = v.clone();
    p.as_object_mut().unwrap().remove(CLASS_LINE_MODE_KEY);
    assert!(read(&p).is_err());
    // the mode key on a line with values is refused; another mode value is refused
    let mut p = with.to_json();
    p[CLASS_LINE_MODE_KEY] = json!(NETWORKS_ONLY);
    assert!(read(&p).is_err());
    let mut p = v.clone();
    p[CLASS_LINE_MODE_KEY] = json!("coordinates");
    assert!(read(&p).is_err());
}

/// The sibling readers hold the class record's invariant, refused by the one refusal `duplicate_key`: a coordinate
/// twice in a coordinates line; a row twice or an `(r, k)` key twice in a contracted line; a `/1` contracted line
/// stamped by `value_form` refused by the schema rule. Each plant was read before the fix (the controls: the lines
/// themselves read back above).
#[test]
fn the_line_readers_refuse_a_repeated_coordinate() {
    let mut v = reparse(&coordinates_line().to_json());
    let c0 = v["coordinates"][0].clone();
    v["coordinates"].as_array_mut().unwrap().push(c0);
    let e = CoordinatesLine::read(&v, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("duplicate_key"), "coordinate twice: {e}");
    let mut v = reparse(&contracted_line().to_json());
    let row = v["keys"][0]["by_invariant"][0].clone();
    v["keys"][0]["by_invariant"].as_array_mut().unwrap().push(row);
    let e = ContractedLine::read(&v, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("duplicate_key"), "row twice: {e}");
    let mut v = reparse(&contracted_line().to_json());
    let k0 = v["keys"][0].clone();
    v["keys"].as_array_mut().unwrap().push(k0);
    let e = ContractedLine::read(&v, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("duplicate_key"), "key twice: {e}");
    let mut v = reparse(&contracted_line().to_json());
    v["value_form"] = json!("bmhv_direct/1");
    let e = ContractedLine::read(&v, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectStampInSchemaV1"), "value_form stamp on /1: {e}");
}

/// `ContractedLine::read_any` reads a tagged `/1` line as `read` does, and a direct `/2` line (the writer: the `/1`
/// line plus the value form `bmhv_direct/1`, the stamp and the colour's run identity) as the same line with its
/// stamp; the schema rule and a direct line of a wrong form or certificate are refused by name (by the ONE admission;
/// a direct field on a tagged line is `DirectFieldOnTaggedRecord`).
#[test]
fn read_any_reads_a_direct_contracted_line_with_its_stamp_and_refuses_the_controls() {
    use feynkit_renorm::direct::{DirectCertificate, DataForm, DirectOptionLabel};
    let line = contracted_line();
    let v1 = line.to_json();
    let (l, form) = ContractedLine::read_any(&v1, ValueForm::Plain).unwrap();
    assert_eq!((l, form), (line.clone(), DataForm::Tagged));
    let mut v2 = v1.clone();
    v2["keys"][0]["k"] = json!(2);
    v2["value_form"] = json!("bmhv_direct/1");
    v2["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    v2["direct_option"] = json!("A");
    v2["constant"] = json!("complete");
    v2["insertion_roles"] = json!(["breaking"]);
    // the symbols are the model's (the admission: `symbols` null, the regularization digest, the one loop
    // normalisation)
    v2["symbols"] = Value::Null;
    v2["regularization_sha256"] = json!("0".repeat(64));
    v2["loop_normalisation"] = json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"});
    v2["coloured_elements_clean"] = json!(true);
    v2["constant_flagged_groups"] = json!("no_flagged_group");
    v2["retained_constant_groups"] = json!([]);
    let (l, form) = ContractedLine::read_any(&v2, ValueForm::Plain).unwrap();
    let mut line2 = line.clone();
    line2.keys[0].k = 2;
    assert_eq!(l, line2);
    assert_eq!(form, DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None });
    let refusal = |v: &Value| ContractedLine::read_any(v, ValueForm::Plain).unwrap_err().to_string();
    let mut stamped_v1 = v1.clone();
    stamped_v1["direct_option"] = json!("A");
    assert!(refusal(&stamped_v1).contains("DirectFieldOnTaggedRecord"), "{}", refusal(&stamped_v1));
    let mut bare_v2 = v1.clone();
    bare_v2["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    assert!(refusal(&bare_v2).contains("SchemaV2WithoutDirectStamp"), "{}", refusal(&bare_v2));
    let mut wrong_form = v2.clone();
    wrong_form["value_form"] = json!("bmhv_blocks/2");
    assert!(refusal(&wrong_form).contains("DirectFieldOnTaggedRecord"), "{}", refusal(&wrong_form));
    let mut incomplete = v2.clone();
    incomplete["constant"] = json!("incomplete");
    assert!(refusal(&incomplete).contains("IncompleteConstant"), "{}", refusal(&incomplete));
}

/// A direct `/2` line as the contraction writes it (`DIRECT_FIELDS`: the stamp, the run identity, `symbols` null,
/// the regularization digest, the loop normalisation, `coloured_elements_clean`, `constant_flagged_groups`,
/// `retained_constant_groups`) is READ; a direct field on a tagged line is refused (`DirectFieldOnTaggedRecord`);
/// option C's six fields are admitted on option C only.
fn k_line(option: &str) -> Value {
    let mut v = contracted_line().to_json();
    // a direct key stays within the graph's loops (the fixture's tagged key (0, 3) is beyond its 2 loops)
    v["keys"][0]["k"] = json!(2);
    v["value_form"] = json!("bmhv_direct/1");
    v["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    v["direct_option"] = json!(option);
    v["constant"] = json!("complete");
    v["insertion_roles"] = json!(["breaking"]);
    v["symbols"] = Value::Null;
    v["regularization_sha256"] = json!("0".repeat(64));
    v["loop_normalisation"] = json!({"normalization": "MSbar", "additional_normalization": "-1", "loop_ratio": "-1"});
    v["coloured_elements_clean"] = json!(true);
    v["constant_flagged_groups"] = json!("no_flagged_group");
    v["retained_constant_groups"] = json!([]);
    v
}

#[test]
fn read_any_reads_the_lines_of_the_contraction_and_of_the_class_sum() {
    let (l, _) = ContractedLine::read_any(&k_line("A"), ValueForm::Plain).unwrap();
    let mut want = contracted_line();
    want.keys[0].k = 2;
    assert_eq!(l, want);
    // a direct key beyond the loops is refused by the key admission
    let mut beyond = k_line("A");
    beyond["keys"][0]["k"] = json!(3);
    assert!(ContractedLine::read_any(&beyond, ValueForm::Plain).unwrap_err().to_string().contains("PoleOutsideWindow"));
    let mut c = k_line("C");
    c["fallbacks"] = json!(0);
    c["root_channels"] = json!({"certified": 1, "pole": 0, "constant": 1, "zero_constant": 0, "fallbacks": 0, "margin": 0, "empty": 0, "mixed": 0});
    for f in ["scalar_order_max", "root_scalar_order_max", "master_order_max", "master_depth_max"] {
        c[f] = json!(2);
    }
    // the option-C reader (port of the limit of the admission): option C's six fields are admitted on an option-C
    // line and stripped by its /1 reading, REQUIRED there (`MissingOptionCField`), and refused by name on option A
    // (`OptionCFieldOnOptionA`)
    let (lc, _) = ContractedLine::read_any(&c, ValueForm::Plain).unwrap();
    assert_eq!(lc, want);
    let e = ContractedLine::read_any(&k_line("C"), ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("MissingOptionCField"), "{e}");
    let mut a_with_c = k_line("A");
    a_with_c["root_channels"] = json!({});
    let e = ContractedLine::read_any(&a_with_c, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("OptionCFieldOnOptionA") && e.contains("root_channels"), "{e}");
    // a direct field on a tagged (/1) line is refused by name (the admission)
    let mut v1 = contracted_line().to_json();
    v1["coloured_elements_clean"] = json!(true);
    let e = ContractedLine::read_any(&v1, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("DirectFieldOnTaggedRecord"), "{e}");
}

#[test]
fn the_gate_refuses_a_direct_line_on_the_content_of_its_fields() {
    use feynkit_renorm::direct_qual::keytext::text_side;
    assert!(text_side(&k_line("A"), true, 3, true, &Default::default()).readouts.is_ok(), "{:?}", text_side(&k_line("A"), true, 3, true, &Default::default()).readouts);
    // the gate's own refusals on lines the admission reads (a flagged status with its retained groups); a line the
    // admission refuses first (the names) never reaches the gate
    let group = json!([{"graph": "W_W-0123456789abcdef", "r": 0, "k": 0}]);
    for (what, fields, name) in [
        ("not clean", vec![("coloured_elements_clean", json!(false))], "ColouredElementsNotClean"),
        ("clean null", vec![("coloured_elements_clean", Value::Null)], "UncheckedColouredElements"),
        ("unresolved", vec![("constant_flagged_groups", json!("unresolved")), ("retained_constant_groups", group.clone())], "FlaggedConstant"),
        ("all resolved", vec![("constant_flagged_groups", json!("flagged_all_resolved")), ("retained_constant_groups", group.clone())], "FlaggedConstant"),
        ("unresolved without groups", vec![("constant_flagged_groups", json!("unresolved"))], "InconsistentFlaggedGroups"),
        ("groups without a flag", vec![("retained_constant_groups", group.clone())], "InconsistentFlaggedGroups"),
    ] {
        let mut v = k_line("A");
        for (field, value) in fields {
            v[field] = value;
        }
        let e = text_side(&v, true, 3, true, &Default::default()).readouts.unwrap_err();
        assert!(e.contains(name), "{what}: {e}");
    }
    let mut v = k_line("A");
    v.as_object_mut().unwrap().remove("coloured_elements_clean");
    // absent: the admission refuses it first (UncheckedColouredElements), by the field's name
    assert!(text_side(&v, true, 3, true, &Default::default()).readouts.unwrap_err().contains("coloured_elements_clean"));
}

#[test]
fn legs_compare_on_the_external_join_not_the_dot_vertex_and_the_bases_must_be_equal() {
    use feynkit_renorm::direct_qual::keytext::text_side;
    let a = text_side(&k_line("A"), true, 3, true, &Default::default());
    let mut v = k_line("A");
    v["class_legs"][0]["vertex"] = json!(7);
    v["class_legs"][0]["vertex_slot"] = json!(3);
    assert_eq!(text_side(&v, true, 3, true, &Default::default()).legs, a.legs, "a DOT-internal vertex is not part of the texts' labels");
    let mut w = k_line("A");
    w["contraction"]["basis_sha256"] = json!("0".repeat(64));
    assert_ne!(text_side(&w, true, 3, true, &Default::default()).legs, a.legs, "another basis: the invariants j are not the same");
}

/// The direct fields exactly as records write them (option A: option C's fields all null; option C:
/// `scalar_order_max` -1, master orders null; `symbols` null), grafted onto the fixture line.
fn real_fields(v: &mut Value, fields: Value) {
    for (k, x) in fields.as_object().unwrap() {
        v[k] = x.clone();
    }
}

#[test]
fn read_any_reads_the_direct_fields_of_the_contractions_and_the_class_sums_records() {
    let base = json!({"constant": "complete", "insertion_roles": ["breaking"], "coloured_elements_clean": true,
                      "constant_flagged_groups": "no_flagged_group", "retained_constant_groups": [], "symbols": null});
    // K, option A (direct-core): symbols null
    let mut k = k_line("A");
    real_fields(&mut k, base.clone());
    ContractedLine::read_any(&k, ValueForm::Plain).unwrap();
    // Option C's fields present and null (refused by name on option A)
    let mut a = k_line("A");
    real_fields(&mut a, base.clone());
    real_fields(&mut a, json!({"fallbacks": null, "root_channels": null, "scalar_order_max": null, "root_scalar_order_max": null, "master_order_max": null, "master_depth_max": null}));
    let e = ContractedLine::read_any(&a, ValueForm::Plain).unwrap_err().to_string();
    assert!(e.contains("OptionCFieldOnOptionA"), "{e}");
    // C, option C (a graph of B_B_gh_B): signed orders -1, master orders null: admitted (the option-C reader)
    let mut c = k_line("C");
    real_fields(&mut c, base);
    real_fields(&mut c, json!({"fallbacks": 0, "root_channels": {"certified": 3, "constant": 1, "empty": 1, "fallbacks": 0, "margin": 0, "mixed": 1, "pole": 3, "zero_constant": 2},
                               "scalar_order_max": -1, "root_scalar_order_max": -1, "master_order_max": null, "master_depth_max": null}));
    ContractedLine::read_any(&c, ValueForm::Plain).unwrap();
    // the physical-only form: a DIRECT line's space is read into its form; an unknown spelling and a TAGGED
    // line stating a space stay refused (never mixed with full)
    let mut pk = k.clone();
    pk["external_space"] = json!("four_dimensional");
    let (_, form) = ContractedLine::read_any(&pk, ValueForm::Plain).unwrap();
    assert_eq!(form.space(), Some(feynkit_renorm::direct::ExternalSpace::FourDimensional));
    assert_eq!(ContractedLine::read_any(&k, ValueForm::Plain).unwrap().1.space(), None, "none stated: unattested");
    pk["external_space"] = json!("FourDimensional");
    assert!(ContractedLine::read_any(&pk, ValueForm::Plain).unwrap_err().to_string().contains("UnknownExternalSpace"));
    let mut tagged = contracted_line().to_json();
    tagged["external_space"] = json!("four_dimensional");
    assert!(ContractedLine::read_any(&tagged, ValueForm::Plain).unwrap_err().to_string().contains("PhysicalOnlyFormNotAdmitted"), "the version of the format");
    // refused: a non-string role
    let mut r2 = k.clone();
    r2["insertion_roles"] = json!([1]);
    assert!(ContractedLine::read_any(&r2, ValueForm::Plain).unwrap_err().to_string().contains("insertion_roles"));
}

/// A flavour admission of a test: admits exactly the given texts, refuses every other as a letter the model does not
/// have.
struct Admit(&'static [&'static str]);

impl FlavourAdmission for Admit {
    fn admit(&self, text: &str) -> Result<(), String> {
        if self.0.contains(&text) {
            Ok(())
        } else {
            Err(format!("refused [flavour_unknown_letter]: {text}"))
        }
    }
}

fn refusal<T: std::fmt::Debug>(r: Result<T, FormatError>) -> String {
    r.unwrap_err().0
}

/// Every reader takes the schema from the LOADED MODEL, never from the file: in the form of a model with a flavour
/// group a value without its `flavour` (the `plain`: the keys removed, schema `/1`) and a file of schema `/1` (also
/// one with no value) are refused `flavour_schema`, a word the model does not admit is refused by the admission's
/// name; in the form of a model without one a `flavour` key and schema `/2` are refused (a contracted line or class
/// record of `/2` without the direct stamp by `SchemaV2WithoutDirectStamp`; a coordinates line by
/// `flavour_schema`).
#[test]
fn every_reader_takes_the_form_of_the_loaded_model() {
    let adm = Admit(&["1", "Tr(y_e y_e^dag)"]);
    let fl = ValueForm::Flavoured(&adm);
    let flav = Some("Tr(y_e y_e^dag)".to_owned());
    // the contracted line
    let mut l = contracted_line();
    l.version = FormatVersion::V2;
    l.keys[0].by_invariant[0].flavour = flav.clone();
    let v = reparse(&l.to_json());
    assert_eq!(v["contraction"]["schema"], "gamma5.multiplet.contracted/2");
    assert_eq!(ContractedLine::read(&v, fl).unwrap(), l);
    // a /2 line without the direct stamp under a model without a flavour group: the merged version rule's name
    assert!(refusal(ContractedLine::read(&v, ValueForm::Plain)).starts_with("SchemaV2WithoutDirectStamp"));
    let mut s = v.clone();
    s["contraction"]["schema"] = json!("gamma5.multiplet.contracted/1");
    s["keys"][0]["by_invariant"][0].as_object_mut().unwrap().remove("flavour");
    assert!(refusal(ContractedLine::read(&s, fl)).starts_with(FLAVOUR_SCHEMA));
    s["contraction"]["schema"] = json!("gamma5.multiplet.contracted/2");
    assert!(refusal(ContractedLine::read(&s, fl)).starts_with(FLAVOUR_SCHEMA));
    let mut t = v.clone();
    t["keys"][0]["by_invariant"][0]["flavour"] = json!("Tr(y_typo y_typo^dag)");
    assert!(refusal(ContractedLine::read(&t, fl)).contains("[flavour_unknown_letter]"));
    let mut e = l.clone();
    e.keys.clear();
    let ev = reparse(&e.to_json());
    assert_eq!(ev["contraction"]["schema"], "gamma5.multiplet.contracted/2", "an empty line of a flavoured model is /2");
    assert!(ContractedLine::read(&ev, fl).is_ok());
    let mut e1 = ev.clone();
    e1["contraction"]["schema"] = json!("gamma5.multiplet.contracted/1");
    assert!(refusal(ContractedLine::read(&e1, fl)).starts_with(FLAVOUR_SCHEMA));
    assert!(refusal(ContractedLine::read(&reparse(&contracted_line().to_json()), fl)).starts_with(FLAVOUR_SCHEMA));
    // the class record (values and zero keys)
    let mut c = class_record();
    c.version = FormatVersion::V2;
    for k in &mut c.keys {
        for x in &mut k.by_invariant {
            x.flavour = flav.clone();
        }
    }
    for z in &mut c.keys_zero_in_sum {
        z.flavour = Some("1".into());
    }
    let v = reparse(&c.to_json().unwrap());
    assert_eq!(v["schema"], "gamma5.multiplet.class/2");
    assert_eq!(ClassRecord::read(&v, fl).unwrap(), c);
    // as for the contracted line
    assert!(refusal(ClassRecord::read(&v, ValueForm::Plain)).starts_with("SchemaV2WithoutDirectStamp"));
    let mut s = v.clone();
    s["schema"] = json!("gamma5.multiplet.class/1");
    for k in s["keys"].as_array_mut().unwrap() {
        for x in k["by_invariant"].as_array_mut().unwrap() {
            x.as_object_mut().unwrap().remove("flavour");
        }
    }
    for z in s["keys_zero_in_sum"].as_array_mut().unwrap() {
        z.as_object_mut().unwrap().remove("flavour");
    }
    assert!(refusal(ClassRecord::read(&s, fl)).starts_with(FLAVOUR_SCHEMA));
    let mut z = v.clone();
    z["keys_zero_in_sum"][0].as_object_mut().unwrap().remove("flavour");
    assert!(refusal(ClassRecord::read(&z, fl)).starts_with(FLAVOUR_SCHEMA));
    let mut t = v.clone();
    t["keys"][0]["by_invariant"][0]["flavour"] = json!("Tr(y_typo y_typo^dag)");
    assert!(refusal(ClassRecord::read(&t, fl)).contains("[flavour_unknown_letter]"));
    assert!(refusal(ClassRecord::read(&reparse(&class_record().to_json().unwrap()), fl)).starts_with(FLAVOUR_SCHEMA));
    // the coordinates line
    let mut d = coordinates_line();
    d.version = FormatVersion::V2;
    d.coordinates[0].flavour = flav.clone();
    let v = reparse(&d.to_json());
    assert_eq!(v["schema"], "gamma5.multiplet.coordinates/2");
    assert_eq!(CoordinatesLine::read(&v, fl).unwrap(), d);
    assert!(refusal(CoordinatesLine::read(&v, ValueForm::Plain)).starts_with(FLAVOUR_SCHEMA));
    assert!(refusal(CoordinatesLine::read(&reparse(&coordinates_line().to_json()), fl)).starts_with(FLAVOUR_SCHEMA));
}

/// A repeated key is refused `duplicate_key`, never summed or dropped: in a contracted line a value key `(j,
/// dimension_factor, flavour)` within one `(r, k)` (the `dupvalue`, coefficient 12345) and a key `(r, k)`; in a class
/// record the same and a zero key; in a coordinates line a coordinate key.
#[test]
fn a_repeated_key_is_refused_by_name() {
    let dup = |r: String| assert!(r.starts_with(DUPLICATE_KEY), "{r}");
    let v = reparse(&contracted_line().to_json());
    let mut d = v.clone();
    let mut x = d["keys"][0]["by_invariant"][0].clone();
    x["value"] = json!("12345");
    d["keys"][0]["by_invariant"].as_array_mut().unwrap().push(x);
    dup(refusal(ContractedLine::read(&d, ValueForm::Plain)));
    let mut d = v.clone();
    let k = d["keys"][0].clone();
    d["keys"].as_array_mut().unwrap().push(k);
    dup(refusal(ContractedLine::read(&d, ValueForm::Plain)));
    let v = reparse(&class_record().to_json().unwrap());
    let mut d = v.clone();
    let mut x = d["keys"][0]["by_invariant"][0].clone();
    x["value"] = json!("12345");
    d["keys"][0]["by_invariant"].as_array_mut().unwrap().push(x);
    dup(refusal(ClassRecord::read(&d, ValueForm::Plain)));
    let mut d = v.clone();
    let k = d["keys"][0].clone();
    d["keys"].as_array_mut().unwrap().push(k);
    dup(refusal(ClassRecord::read(&d, ValueForm::Plain)));
    let mut d = v.clone();
    let z = d["keys_zero_in_sum"][0].clone();
    d["keys_zero_in_sum"].as_array_mut().unwrap().push(z);
    dup(refusal(ClassRecord::read(&d, ValueForm::Plain)));
    let mut d = reparse(&coordinates_line().to_json());
    let c = d["coordinates"][0].clone();
    d["coordinates"].as_array_mut().unwrap().push(c);
    dup(refusal(CoordinatesLine::read(&d, ValueForm::Plain)));
}

/// THE version rule of the merged readers.
/// (a) A document with the direct stamp under a model with a flavour group is refused `SymbolicModelAdmissionOwed` (the
/// symbolic direct reader is owed) by the strict readers; the class record's `read_any` and the contracted line's read
/// it (the lifted read), so a stamped document is refused by the direct admission's own names or, without its
/// `flavour`, by `flavour_schema`. (b) the form is the caller's, never the document's: one and the same document gets
/// the verdict of the form it is read in, by every reader, `read_any` included. (c) each form refuses the other's
/// values by name: under the plain form a value with a `flavour` key (`flavour_schema`) and a `/2` document without the
/// stamp (`SchemaV2WithoutDirectStamp`); under the flavoured form a value without its `flavour` and a `/1` document
/// (`flavour_schema`).
#[test]
fn the_version_rule_of_the_merged_readers() {
    let adm = Admit(&["1"]);
    let fl = ValueForm::Flavoured(&adm);
    let owed = |e: String| assert!(e.starts_with("SymbolicModelAdmissionOwed:"), "{e}");
    // (a) the contracted line: the stamped /2 line, and a /1 line with the stamp's value form
    let k = k_line("A");
    owed(refusal(ContractedLine::read(&k, fl)));
    let e = refusal(ContractedLine::read_any(&k, fl));
    assert!(e.starts_with(FLAVOUR_SCHEMA), "the lifted read: K's line has no flavour: {e}");
    let mut stamped_v1 = reparse(&contracted_line().to_json());
    stamped_v1["value_form"] = json!("bmhv_direct/1");
    owed(refusal(ContractedLine::read(&stamped_v1, fl)));
    let e = refusal(ContractedLine::read_any(&stamped_v1, fl));
    assert!(e.starts_with("contracted line: MissingDirectField:"), "the lifted read: {e}");
    // (a) the class record: a header with the direct option (the strict reader and read_any), and the direct value form
    let mut header_stamped = reparse(&class_record().to_json().unwrap());
    header_stamped["header"]["direct_option"] = json!("A");
    owed(refusal(ClassRecord::read(&header_stamped, fl)));
    let e = refusal(ClassRecord::read_any(&header_stamped, fl));
    assert!(e.starts_with("DirectStampInSchemaV1:"), "the lifted read: {e}");
    let mut direct_form = reparse(&class_record().to_json().unwrap());
    direct_form["header"]["value_form"] = json!("bmhv_direct/1");
    direct_form["schema"] = json!("gamma5.multiplet.class/2");
    let e = refusal(ClassRecord::read_any(&direct_form, fl));
    assert!(e.starts_with("MissingDirectField:"), "the lifted read: {e}");
    // (b) one document, the verdict of the form it is read in: a flavoured /2 line and a plain /1 line
    let mut l = contracted_line();
    l.version = FormatVersion::V2;
    l.keys[0].by_invariant[0].flavour = Some("1".to_owned());
    let flavoured = reparse(&l.to_json());
    assert_eq!(ContractedLine::read(&flavoured, fl).unwrap(), l);
    assert_eq!(ContractedLine::read_any(&flavoured, fl).unwrap().0, l);
    for e in [
        refusal(ContractedLine::read(&flavoured, ValueForm::Plain)),
        refusal(ContractedLine::read_any(&flavoured, ValueForm::Plain)),
    ] {
        assert!(e.contains("SchemaV2WithoutDirectStamp"), "{e}");
    }
    let plain = reparse(&contracted_line().to_json());
    assert_eq!(ContractedLine::read(&plain, ValueForm::Plain).unwrap(), contracted_line());
    assert_eq!(ContractedLine::read_any(&plain, ValueForm::Plain).unwrap().0, contracted_line());
    for e in [refusal(ContractedLine::read(&plain, fl)), refusal(ContractedLine::read_any(&plain, fl))] {
        assert!(e.contains(FLAVOUR_SCHEMA), "{e}");
    }
    // (c) the plain form refuses a flavour key on a /1 value, by name, in the contracted line and the class record
    let mut with_key = plain.clone();
    with_key["keys"][0]["by_invariant"][0]["flavour"] = json!("1");
    assert!(refusal(ContractedLine::read(&with_key, ValueForm::Plain)).starts_with(FLAVOUR_SCHEMA));
    let mut c = reparse(&class_record().to_json().unwrap());
    c["keys"][0]["by_invariant"][0]["flavour"] = json!("1");
    assert!(refusal(ClassRecord::read(&c, ValueForm::Plain)).starts_with(FLAVOUR_SCHEMA));
    // (c) the flavoured form refuses a /2 value without its flavour, by name
    let mut without = flavoured.clone();
    without["keys"][0]["by_invariant"][0].as_object_mut().unwrap().remove("flavour");
    assert!(refusal(ContractedLine::read(&without, fl)).starts_with(FLAVOUR_SCHEMA));
    // (c) an unknown schema keeps each parent's name: the text under the plain form, flavour_schema under the
    // flavoured form
    let mut third = plain.clone();
    third["contraction"]["schema"] = json!("gamma5.multiplet.contracted/7");
    assert!(refusal(ContractedLine::read(&third, ValueForm::Plain)).starts_with("contraction.schema: "));
    let mut third = flavoured.clone();
    third["contraction"]["schema"] = json!("gamma5.multiplet.contracted/7");
    assert!(refusal(ContractedLine::read(&third, fl)).starts_with(FLAVOUR_SCHEMA));
    let mut third = reparse(&class_record().to_json().unwrap());
    third["schema"] = json!("gamma5.multiplet.class/7");
    assert!(refusal(ClassRecord::read(&third, ValueForm::Plain)).starts_with("class_record.schema: "));
}

/// A contracted line with the direct stamp under a model with a flavour group is read by `ContractedLine::read_any` in
/// the LOADED MODEL's form: two values at one `(r, k, j, dimension factor)` with two flavour words are two values, not
/// a repeated key, and the stamp's form is returned; the gate's form-free admission (`contracted_line_v1`) passes the
/// same line. Under the flavoured form a value without its `flavour` is refused `flavour_schema`; under the plain form
/// a value with one is refused `flavour_schema`.
#[test]
fn read_any_reads_a_stamped_direct_contracted_line_under_a_flavour_group() {
    use feynkit_renorm::direct::{DataForm, DirectOptionLabel};
    let adm = Admit(&["1", "Tr(y_e y_e^dag)"]);
    let fl = ValueForm::Flavoured(&adm);
    let mut k = k_line("A");
    k["keys"][0]["by_invariant"][0]["flavour"] = json!("1");
    let mut second = k["keys"][0]["by_invariant"][0].clone();
    second["flavour"] = json!("Tr(y_e y_e^dag)");
    second["value"] = json!("2*g^2*sp(p1,p1)");
    k["keys"][0]["by_invariant"].as_array_mut().unwrap().push(second);
    let (line, form) = ContractedLine::read_any(&k, fl).unwrap();
    assert_eq!(line.version, FormatVersion::V2);
    assert_eq!((line.keys.len(), line.keys[0].r, line.keys[0].k), (1, 0, 2));
    let words: Vec<Option<&str>> = line.keys[0].by_invariant.iter().map(|x| x.flavour.as_deref()).collect();
    assert_eq!(words, vec![Some("1"), Some("Tr(y_e y_e^dag)")]);
    assert!(matches!(form, DataForm::Direct { option: DirectOptionLabel::A, .. }), "{form:?}");
    // the gate's admission (direct_readers, form-free) passes the same line, its stamp kept
    let (_, stamp) = feynkit_renorm::direct_admission::contracted_line_v1(&k).unwrap();
    assert!(stamp.is_some());
    // a value without its flavour: refused by the flavoured form
    let mut without = k.clone();
    without["keys"][0]["by_invariant"][1].as_object_mut().unwrap().remove("flavour");
    assert!(refusal(ContractedLine::read_any(&without, fl)).starts_with(FLAVOUR_SCHEMA));
    // the same flavoured line under the plain form: refused
    assert!(refusal(ContractedLine::read_any(&k, ValueForm::Plain)).starts_with(FLAVOUR_SCHEMA));
}

/// A class record with the direct stamp under a model with a flavour group is read by `ClassRecord::read_any` in the
/// LOADED MODEL's form: its values keep their `flavour` (two values at one `(r, k, j, dimension factor)` with two words
/// are two values, not a repeated key), the stamp is returned; the same document under the plain form is refused
/// `InvalidClassCoordinate` by the direct admission, and under the flavoured form a value without its `flavour` is
/// refused `flavour_schema`.
#[test]
fn read_any_reads_a_stamped_direct_class_record_under_a_flavour_group() {
    let adm = Admit(&["1", "Tr(y_e y_e^dag)"]);
    let fl = ValueForm::Flavoured(&adm);
    let mut rec = class_record();
    rec.version = FormatVersion::V2;
    rec.keys[0].k = 1;
    rec.keys[0].by_invariant[0].flavour = Some("1".to_owned());
    let mut second = rec.keys[0].by_invariant[0].clone();
    second.flavour = Some("Tr(y_e y_e^dag)".to_owned());
    second.value = "2*g^2*sp(p1,p1)".into();
    rec.keys[0].by_invariant.push(second);
    rec.keys_zero_in_sum[0].k = 2;
    rec.keys_zero_in_sum[0].flavour = Some("1".to_owned());
    let mut doc = reparse(&rec.to_json().unwrap());
    assert_eq!(doc["schema"], "gamma5.multiplet.class/2");
    doc["header"]["value_form"] = json!("bmhv_direct/1");
    doc["header"]["direct_option"] = json!("A");
    doc["header"]["constant"] = json!("complete");
    for (f, x) in feynkit_renorm::direct_admission::d21_empty() {
        doc["header"][f] = x;
    }
    let read = ClassRecord::read_any(&doc, fl).unwrap();
    assert!(read.header.direct.is_some(), "the stamp is returned");
    let mut unstamped = read.clone();
    unstamped.header.direct = None;
    assert_eq!(unstamped, rec, "the values with their flavour, as written");
    // Under the plain form the direct admission refuses the flavoured value first
    assert!(refusal(ClassRecord::read_any(&doc, ValueForm::Plain)).starts_with("InvalidClassCoordinate:"));
    let mut without = doc.clone();
    without["keys"][0]["by_invariant"][1].as_object_mut().unwrap().remove("flavour");
    assert!(refusal(ClassRecord::read_any(&without, fl)).starts_with(FLAVOUR_SCHEMA));
}

/// Exact integers (targeted port, guard 5): the direct gate's readers of loops and orders refuse by name what they
/// read as 0 or cast `as u32` before: `text_side` (a side without an integer loop count, or one beyond u32, is
/// unreadable and never counted) and `one_graph_record` (a class record without an integer order).
#[test]
fn guard5_the_direct_gate_reads_loops_and_orders_by_name() {
    use feynkit_renorm::direct_qual::keytext::text_side;
    use feynkit_renorm::direct_qual::run::one_graph_record;
    // the planted control: the fixture's line (2 loops) is read
    let side = text_side(&k_line("A"), true, 3, true, &Default::default());
    assert!(side.readouts.is_ok(), "{:?}", side.readouts);
    assert_eq!(side.loops, 2);
    let mut without = k_line("A");
    without.as_object_mut().unwrap().remove("loops");
    let side = text_side(&without, true, 3, true, &Default::default());
    assert_eq!(side.loops, 0);
    let e = side.readouts.unwrap_err();
    assert!(e.contains("no integer loop count: null"), "{e}");
    // 2^32 + 2 was cast `as u32` onto 2
    let mut wide = k_line("A");
    wide["loops"] = json!((1u64 << 32) + 2);
    let e = text_side(&wide, true, 3, true, &Default::default()).readouts.unwrap_err();
    assert!(e.starts_with("REFUSED [NotExactInteger] at direct_qual::text_side: a loop count does not fit u32"), "{e}");
    // a class record without an integer order is refused by name (it was read as 0)
    let (line, form) = ContractedLine::read_any(&k_line("A"), ValueForm::Plain).unwrap();
    let graph = json!({"id": "W_W-0123456789abcdef", "loops": 2, "weight": 1});
    let e = one_graph_record(&json!({"header": {}}), &line, form, &graph).unwrap_err().to_string();
    assert_eq!(e, "RecordMalformed: the class record: no integer order in its header: null (refused)");
}
