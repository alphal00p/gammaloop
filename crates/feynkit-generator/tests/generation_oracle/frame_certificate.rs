//! Diagnostic exact tensor admission for the frozen grouping-frame captures.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

use feynkit_graph::{CanonicalDiagramKey, NumeratorInterface};
use feynkit_model::Model;
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings};
use serde_json::{Value, json};
use spenso::iterators::IteratableTensor;
use spenso::network::library::panicing::ErroringLibrary;
use spenso::network::library::symbolic::{ExplicitKey, TensorLibrary};
use spenso::network::parsing::{ParseSettings as TensorParseSettings, ShadowedStructure};
use spenso::network::store::NetworkStore;
use spenso::network::{ExecutionResult, MinResultRank, Network, Sequential};
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::{PartialIndex, PartialStructure, PartialStructureExt};
use spenso::structure::representation::{Euclidean, RepName};
use spenso::structure::slot::{IsAbstractSlot, ParseableAind};
use spenso::structure::{Canonicalized, TensorStructure};
use spenso::tensor_symbol;
use spenso::tensors::parametric::ParamTensor;
use spenso_hep_lib as hep_lib;
use symbolica::atom::{Atom, AtomCore, Symbol};
use symbolica::function;
use symbolica::parser::ParseSettings;

const OLD_Q: &str = "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:q}::Q";
const CURRENT_Q: &str =
    "gammalooprs::{spenso::rank1,spenso::tensor,spenso::component-labels:subscript}::Q";
const OLD_VERTEX: &str = "gammalooprs::{spenso::index,spenso::index-label:v}::vertex";
const CURRENT_VERTEX: &str = "gammalooprs::{spenso::index}::vertex";

fn diagram(path: &Path, name: &str) -> Value {
    let data: Value = serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
    data["diagrams"]
        .as_array()
        .unwrap()
        .iter()
        .find(|diagram| diagram["name"] == name)
        .unwrap()
        .clone()
}

#[test]
#[ignore = "diagnostic frozen producer comparison"]
fn d65_prefactor_constructor_admission() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../target/frame-certificate");
    let old = diagram(&root.join("historical-frozen/comparison-qed.json"), "D65");
    let current = diagram(&root.join("current-frozen/comparison-qed.json"), "D65");
    let old = old["payload"]["numerator_prefactor"].as_str().unwrap();
    let current = current["payload"]["numerator_prefactor"].as_str().unwrap();
    // Bind only the presentation attributes removed from the same graph constructors.
    // The parser rejects duplicate symbol names with different tag sets in one process.
    assert_eq!(old.matches(OLD_Q).count(), 4);
    let old = old
        .replace(OLD_Q, CURRENT_Q)
        .replace(OLD_VERTEX, CURRENT_VERTEX);
    assert_eq!(old, current);
    let old = Atom::parse(&old, "frame certificate old", ParseSettings::default()).unwrap();
    let current = Atom::parse(
        current,
        "frame certificate current",
        ParseSettings::default(),
    )
    .unwrap();
    let old = NumeratorInterface::admit(old, None).unwrap();
    let current = NumeratorInterface::admit(current, None).unwrap();
    assert!(old.same_value(&current));
}

#[test]
#[ignore = "diagnostic effective-model fingerprint verifier"]
fn model_fingerprint_from_file() {
    let path = env::var("GAMMALOOP_FRAME_MODEL_INPUT").unwrap();
    let definition = fs::read_to_string(path).unwrap();
    let model = Model::from_json(&definition).unwrap();
    println!("FRAME_MODEL_FINGERPRINT={}", model.fingerprint());
    if let Ok(path) = env::var("GAMMALOOP_FRAME_MODEL_OUTPUT") {
        model.write_json(path).unwrap();
    }
}

/// This is a source-notation map, before Symbolica registers either name. Only the
/// two exact constructors above are mapped. It assumes their removed label tags
/// describe presentation, not a change to index/tensor semantics. It does not
/// remove arbitrary tags, rename indices, distribute products, or reorder ports.
fn constructor_mapping(source: &str) -> String {
    source
        .replace(OLD_Q, CURRENT_Q)
        .replace(OLD_VERTEX, CURRENT_VERTEX)
}

/// Full typed structural keys, not their digests. Names are request-local; the
/// paired keys define the name/index permutation between these singleton dumps.
fn keyed_dump(dump: &Value) -> BTreeMap<CanonicalDiagramKey, &Value> {
    let diagrams = dump["diagrams"].as_array().unwrap();
    let mut keys = BTreeMap::new();
    let mut names = BTreeSet::new();
    let mut ids = BTreeSet::new();
    for diagram in diagrams {
        let key = serde_json::from_value(diagram["key"].clone()).unwrap();
        assert!(keys.insert(key, diagram).is_none(), "duplicate full key");
        assert!(names.insert(diagram["name"].as_str().unwrap()));
        assert!(ids.insert(diagram["id"].as_str().unwrap()));
        assert_eq!(
            diagram["overall_factor"],
            diagram["payload"]["overall_factor"]
        );
    }
    let groups = dump["groups"].as_array().unwrap();
    assert_eq!(groups.len(), diagrams.len());
    let mut masters = BTreeSet::new();
    let mut sources = BTreeSet::new();
    let width = (diagrams.len() - 1).to_string().len();
    for group in groups {
        let master = group["master"].as_u64().unwrap() as usize;
        assert!(masters.insert(master));
        let diagram = &diagrams[master];
        let members = group["members"].as_array().unwrap();
        assert_eq!(members.len(), 1, "certificate is for singleton groups");
        let member = &members[0];
        let index = member["source_index"].as_u64().unwrap() as usize;
        assert!(index < diagrams.len() && sources.insert(index));
        assert_eq!(member["id"], diagram["id"]);
        assert_eq!(member["name"], diagram["name"]);
        assert_eq!(member["name"], format!("D{index:0width$}"));
        assert_eq!(member["ratio"], "1");
        assert_eq!(member["overall_factor"], diagram["overall_factor"]);
    }
    keys
}

fn admit_fragment(
    expression: &str,
    interface: Option<&Value>,
) -> Result<SymbolicTensor<PartialStructure>, String> {
    let atom = Atom::parse(
        constructor_mapping(expression),
        "frame certificate",
        ParseSettings::default(),
    )
    .map_err(|error| format!("parse: {error}"))?;
    let ports = interface
        .map(|value| NumeratorInterface::parse(&constructor_mapping(&value.to_string())))
        .transpose()
        .map_err(|error| format!("interface parse: {error}"))?;
    NumeratorInterface::admit(atom, ports).map_err(|error| format!("admit: {error}"))
}

fn fragment_receipt(
    expression: &str,
    interface: Option<&Value>,
) -> (Value, Result<SymbolicTensor<PartialStructure>, String>) {
    let admitted = admit_fragment(expression, interface);
    let inferred = admit_fragment(expression, None);
    let describe = |tensor: &SymbolicTensor<PartialStructure>| {
        json!({
            "expression": tensor.expression().to_canonical_string(),
            "logical_ports": format!("{:?}", tensor.structure().logical_slots()),
        })
    };
    let mut receipt = json!({
        "declared": interface,
        "parsed_declared": interface.map(|value| NumeratorInterface::parse(&constructor_mapping(&value.to_string())).map(|ports| ports.0.iter().map(AtomCore::to_canonical_string).collect::<Vec<_>>()).map_err(|error| format!("{error:?}"))),
        "inferred": inferred.as_ref().map(&describe).map_err(String::as_str),
        "admitted": admitted.as_ref().map(&describe).map_err(String::as_str),
        "mapped_q": expression.matches(OLD_Q).count(),
        "mapped_vertex": expression.matches(OLD_VERTEX).count(),
    });
    if let Ok(tensor) = &admitted {
        let (expression, ports) = NumeratorInterface::export(tensor);
        let restored = NumeratorInterface::admit(
            expression,
            ports
                .as_ref()
                .map(|ports| NumeratorInterface::parse(&ports.to_json()).unwrap()),
        )
        .unwrap();
        assert!(tensor.same_value(&restored), "admit/export roundtrip");
        receipt["exported_interface"] = ports
            .map(|p| serde_json::from_str::<Value>(&p.to_json()).unwrap())
            .into();
        receipt["roundtrip"] = true.into();
    }
    (receipt, admitted)
}

#[test]
fn typed_payload_negative_controls() {
    let _model = Model::yang_mills();
    let source = "spenso::{symmetric,linear,real,spenso::tensor}::g(spenso::{spenso::representation,spenso::self_dual}::mink(4,1),spenso::{spenso::representation,spenso::self_dual}::mink(4,2))";
    let tensor = admit_fragment(source, None).unwrap();
    for coefficient in ["2", "-1"] {
        let changed = admit_fragment(&format!("{coefficient}*({source})"), None).unwrap();
        assert!(!tensor.same_value(&changed));
    }
    assert!(admit_fragment(source, Some(&json!([]))).is_err());
    let scalar = admit_fragment("1", None).unwrap();
    for changed in ["2", "-1"] {
        assert!(!scalar.same_value(&admit_fragment(changed, None).unwrap()));
    }
    // A scalar cannot be declared to have a free Minkowski port.
    assert!(admit_fragment("1", Some(&json!(["spenso::mink(4)"]))).is_err());
    // Typed zero retains declared rank: equality must include logical ports.
    let zero = admit_fragment("0", None).unwrap();
    let vector_zero = admit_fragment("0", Some(&json!(["spenso::mink(4)"]))).unwrap();
    assert!(!zero.same_value(&vector_zero));
}

#[test]
fn typed_payload_order_and_constructor_controls() {
    let _model = Model::yang_mills();
    let source = "spenso::{symmetric,linear,real,spenso::tensor}::g(spenso::{spenso::representation,spenso::self_dual}::mink(4,1),spenso::{spenso::representation,spenso::self_dual}::mink(4,2))";
    let first = admit_fragment(source, None).unwrap();
    let second = admit_fragment(source, None).unwrap();
    assert!(first.same_value(&second), "independent equal admissions");

    let ports = json!(["spenso::mink(4,1)", "spenso::mink(4,2)"]);
    let reversed = json!(["spenso::mink(4,2)", "spenso::mink(4,1)"]);
    let ordered = admit_fragment(source, Some(&ports)).unwrap();
    let permuted = admit_fragment(source, Some(&reversed)).unwrap();
    assert_eq!(ordered.expression(), permuted.expression());
    assert_eq!(ordered.structure().logical_slots().len(), 2);
    assert_eq!(permuted.structure().logical_slots().len(), 2);
    assert!(
        !ordered.same_value(&permuted),
        "equal-rank port order matters"
    );

    let old = format!("{OLD_Q}(0,spenso::mink(4,{OLD_VERTEX}(2,1)))");
    let current = format!("{CURRENT_Q}(0,spenso::mink(4,{CURRENT_VERTEX}(2,1)))");
    assert_eq!(constructor_mapping(&old), current);
    assert_eq!(constructor_mapping(&current), current);
    assert!(
        admit_fragment(&old, None)
            .unwrap()
            .same_value(&admit_fragment(&current, None).unwrap()),
        "both exact constructor mappings preserve this admitted fixture"
    );
}

#[test]
#[ignore = "source-bound retained full ym_g7_L0 payload certificate"]
fn retained_ym_typed_payload_certificate() {
    let old: Value =
        serde_json::from_slice(&fs::read(env::var("GAMMALOOP_FRAME_OLD").unwrap()).unwrap())
            .unwrap();
    let current: Value =
        serde_json::from_slice(&fs::read(env::var("GAMMALOOP_FRAME_CURRENT").unwrap()).unwrap())
            .unwrap();
    let output = env::var("GAMMALOOP_FRAME_OUTPUT").unwrap();
    // Same importer and declared model initialization, independently admitted
    // payloads. This does not reconstruct historical producer inference/history.
    let model = Model::yang_mills();
    model.write_json(format!("{output}.model.json")).unwrap();
    let old_keys = keyed_dump(&old);
    let current_keys = keyed_dump(&current);
    assert_eq!(old_keys.len(), 2485);
    assert!(old_keys.keys().eq(current_keys.keys()));
    let names = |dump: &Value| {
        dump["diagrams"]
            .as_array()
            .unwrap()
            .iter()
            .map(|d| d["name"].as_str().unwrap().to_owned())
            .collect::<BTreeSet<_>>()
    };
    assert_eq!(names(&old), names(&current));
    let mut fragments = 0;
    let mut failures = 0;
    let mut failure_boundaries = BTreeMap::<String, usize>::new();
    let mut outcome_counts = BTreeMap::<String, BTreeMap<&str, usize>>::new();
    let mut outcomes = Vec::new();
    let mut first_failure = None;
    let mut added_interfaces = BTreeMap::<String, usize>::new();
    let mut mappings = [0usize; 2];
    let mut permutation = Vec::new();
    for (key, left) in &old_keys {
        let right = current_keys[key];
        for field in ["id", "aut", "basis", "overall_factor"] {
            assert_eq!(left[field], right[field], "{field}");
        }
        permutation.push(json!({"id": left["id"], "old": left["name"], "current": right["name"]}));
        let lp = &left["payload"];
        let rp = &right["payload"];
        assert!(
            lp.as_object()
                .unwrap()
                .keys()
                .eq(rp.as_object().unwrap().keys())
        );
        assert_eq!(lp["model"], old["diagrams"][0]["payload"]["model"]);
        assert_eq!(rp["model"], current["diagrams"][0]["payload"]["model"]);
        let mut compare = |boundary: String,
                           a: &Value,
                           b: &Value,
                           ai: Option<&Value>,
                           bi: Option<&Value>| {
            let a = a.as_str().unwrap();
            let b = b.as_str().unwrap();
            assert_eq!(b.matches(OLD_Q).count() + b.matches(OLD_VERTEX).count(), 0);
            mappings[0] += a.matches(OLD_Q).count();
            mappings[1] += a.matches(OLD_VERTEX).count();
            if ai.is_none() && bi.is_some() {
                *added_interfaces
                    .entry(boundary.split('/').next().unwrap().to_owned())
                    .or_default() += 1;
            } else {
                assert_eq!(ai, bi, "unexpected interface change");
            }
            let (ar, at) = fragment_receipt(a, ai);
            let (br, bt) = fragment_receipt(b, bi);
            fragments += 1;
            let equal = matches!((&at, &bt), (Ok(a), Ok(b)) if a.same_value(b));
            let mut categories = Vec::new();
            if at.is_err() {
                categories.push("old_err");
            }
            if bt.is_err() {
                categories.push("current_err");
            }
            let comparison = match (&at, &bt) {
                (Ok(a), Ok(b)) => {
                    let expression_equal = a.expression() == b.expression();
                    let a_ports = a.structure().logical_slots();
                    let b_ports = b.structure().logical_slots();
                    let ports_equal = a_ports == b_ports;
                    // Multiset equality is diagnostic only. It never replaces
                    // the ordered same_value decision or changes either tensor.
                    let mut unmatched = b_ports.iter().collect::<Vec<_>>();
                    let same_multiset = a_ports.len() == b_ports.len()
                        && a_ports.iter().all(|port| {
                            if let Some(index) = unmatched.iter().position(|other| *other == port) {
                                unmatched.swap_remove(index);
                                true
                            } else {
                                false
                            }
                        });
                    if !expression_equal {
                        categories.push("expression_neq");
                    }
                    if !ports_equal {
                        categories.push(if same_multiset {
                            "ports_neq_same_multiset"
                        } else {
                            "ports_neq_other"
                        });
                    }
                    assert_eq!(equal, expression_equal && ports_equal);
                    Some(json!({
                        "expression_equal": expression_equal,
                        "ports_equal": ports_equal,
                        "same_port_multiset": same_multiset,
                        "old_rank": a_ports.len(),
                        "current_rank": b_ports.len(),
                    }))
                }
                _ => None,
            };
            if equal {
                categories.push("equal");
            }
            let counts = outcome_counts
                .entry(boundary.split('/').next().unwrap().to_owned())
                .or_default();
            for category in &categories {
                *counts.entry(category).or_default() += 1;
            }
            outcomes.push(json!({
                "id": left["id"], "boundary": boundary,
                "current_only_interface": ai.is_none() && bi.is_some(),
                "mapped_text_equal": constructor_mapping(a) == b,
                "old_error": at.as_ref().err(), "current_error": bt.as_ref().err(),
                "comparison": comparison, "categories": categories,
            }));
            if !equal {
                failures += 1;
                *failure_boundaries
                    .entry(boundary.split('/').next().unwrap().to_owned())
                    .or_default() += 1;
                if first_failure.is_none() {
                    first_failure = Some(json!({"key": key, "boundary": boundary,
                        "historical": left, "current": right, "old_admission": ar, "current_admission": br}));
                }
            }
        };
        for (field, interface) in [
            ("numerator", "numerator_interface"),
            ("numerator_prefactor", "numerator_prefactor_interface"),
            ("projector", "projector_interface"),
        ] {
            compare(
                field.to_owned(),
                &lp[field],
                &rp[field],
                lp.get(interface),
                rp.get(interface),
            );
        }
        for field in ["vertices", "edges"] {
            let a = lp[field].as_array().unwrap();
            let b = rp[field].as_array().unwrap();
            assert_eq!(a.len(), b.len());
            for (index, (a, b)) in a.iter().zip(b).enumerate() {
                let (a, b) = if field == "edges" {
                    assert_eq!(a[0], b[0], "edge endpoints");
                    (&a[1], &b[1])
                } else {
                    (a, b)
                };
                compare(
                    format!("{field}/{index}"),
                    &a["numerator"],
                    &b["numerator"],
                    a.get("num_interface"),
                    b.get("num_interface"),
                );
                let a = a.as_object().unwrap();
                let b = b.as_object().unwrap();
                let keep = |k: &&String| !["numerator", "num_interface"].contains(&k.as_str());
                assert!(a.keys().filter(keep).eq(b.keys().filter(keep)));
                for k in a.keys().filter(keep) {
                    assert_eq!(a[k], b[k], "{field}/{index} role {k}");
                }
            }
        }
        for (field, value) in lp.as_object().unwrap() {
            if ![
                "model",
                "numerator",
                "numerator_prefactor",
                "projector",
                "vertices",
                "edges",
                "numerator_interface",
                "numerator_prefactor_interface",
                "projector_interface",
            ]
            .contains(&field.as_str())
            {
                assert_eq!(Some(value), rp.get(field), "payload {field}");
            }
        }
    }
    assert!(mappings.iter().all(|count| *count > 0));
    fs::write(&output, serde_json::to_vec_pretty(&json!({
        "pairs": old_keys.len(), "fragments": fragments, "typed_failures": failures, "failure_boundaries": failure_boundaries,
        "mapped_q": mappings[0], "mapped_vertex": mappings[1], "added_interfaces": added_interfaces,
        "name_permutation": permutation, "first_failure": first_failure,
        "outcome_counts": outcome_counts, "outcomes": outcomes,
        "outcome_count_scope": "Independent flags per fragment; expression and port inequalities may overlap. Missing comparison means an admission failed. Ordered same_value remains authoritative.",
        "common_importer_model": model.fingerprint().to_string(),
        "historical_model": old["diagrams"][0]["payload"]["model"],
        "current_model": current["diagrams"][0]["payload"]["model"],
        "scope": "Exact normalized expression and logical-port order under two declared constructor mappings; no historical inference, cache/history or arbitrary model equivalence certificate"
    })).unwrap()).unwrap();
    assert_eq!(failures, 0, "typed counterexample retained at {output}");
}

// Finite local component contraction only: the graph numerator is never expanded.
// Each input is consumed independently, including its original logical interface.
type ComponentLibrary = TensorLibrary<ParamTensor<ExplicitKey<AbstractIndex>>, AbstractIndex>;
type ComponentNetwork = Network<
    NetworkStore<ParamTensor<ShadowedStructure<AbstractIndex>>, Atom>,
    ExplicitKey<AbstractIndex>,
    Symbol,
    AbstractIndex,
>;

fn component_values(
    source: SymbolicTensor<PartialStructure>,
    library: &ComponentLibrary,
) -> (BTreeMap<Vec<usize>, Atom>, Value) {
    let cooking = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    let expected = source
        .structure()
        .logical_slots()
        .into_iter()
        .map(|slot| {
            let PartialIndex::Explicit(index) = slot.aind else {
                panic!("retained witness must have named ports");
            };
            let decoded = cooking.uncook(index.to_atom().as_view());
            slot.rep()
                .slot(AbstractIndex::from_view(decoded.as_view()).unwrap())
        })
        .collect::<Vec<_>>();
    let dimensions = expected
        .iter()
        .map(|s| usize::try_from(s.rep().dim).unwrap())
        .collect::<Vec<_>>();
    let functions = ErroringLibrary::<Symbol>::new();
    let settings = TensorParseSettings {
        take_first_term_from_sum: false,
        depth_limit: None,
        ..Default::default()
    };
    let lowered: Canonicalized<ComponentNetwork> = source
        .into_network(library, &functions, &settings, Some(&cooking))
        .unwrap();
    let (mut network, layout) = lowered.into_parts();
    network
        .execute::<Sequential, MinResultRank, _, _, _>(library, &functions)
        .unwrap();
    let ExecutionResult::Val(tensor) = network.result_tensor(library).unwrap() else {
        panic!("ranked witness must produce a component tensor");
    };
    let canonical_slots = tensor.external_structure_iter().collect::<Vec<_>>();
    assert_eq!(layout.canonical_to_logical(&canonical_slots), expected);
    let mut values = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for (indices, value) in tensor.iter_expanded() {
        let logical = layout.canonical_to_logical(&indices);
        assert!(logical.iter().zip(&dimensions).all(|(i, d)| i < d));
        assert!(seen.insert(logical.clone()), "duplicate native component");
        // Exact scalar normalization after finite contraction, never the source
        // tensor or graph. Couplings and momentum components remain symbolic.
        let value = value.to_owned().expand();
        if !value.is_zero() {
            assert!(values.insert(logical, value).is_none());
        }
    }
    let receipt = json!({
        "layout": format!("{layout:?}"),
        "canonical_slots": format!("{canonical_slots:?}"),
        "logical_slots": format!("{expected:?}"),
        "dimensions": dimensions, "dense_domain": dimensions.iter().product::<usize>(),
        "enumerated": seen.len(), "nonzero": values.len(),
        "scalar_normalization": "expand after finite local component contraction",
        "implicit_zero": "native iter_expanded storage omissions are zero; explicit scalar zeros removed",
    });
    (values, receipt)
}

#[test]
fn component_coordinate_direction_control() {
    let _model = Model::yang_mills();
    let rep = Euclidean {}.new_rep(2).to_lib();
    let head = tensor_symbol!("frame_component_direction");
    let slots = [701, 702, 703].map(|i| rep.slot::<AbstractIndex, _>(i).to_atom());
    let expression = function!(head, &slots[0], &slots[1], &slots[2]);
    let old_ports = json!(
        slots
            .iter()
            .map(AtomCore::to_canonical_string)
            .collect::<Vec<_>>()
    );
    let current_ports = json!([
        slots[1].to_canonical_string(),
        slots[2].to_canonical_string(),
        slots[0].to_canonical_string()
    ]);
    let mut library = ComponentLibrary::new();
    library
        .insert_explicit_sparse(
            ExplicitKey::from_iter([rep; 3], head, None),
            (0..2).flat_map(|i| {
                (0..2).flat_map(move |j| {
                    (0..2).map(move |k| (vec![i, j, k], Atom::num(100 * i + 10 * j + k + 1)))
                })
            }),
            Atom::Zero,
        )
        .unwrap();
    let source = expression.to_canonical_string();
    let (old, _) = component_values(admit_fragment(&source, Some(&old_ports)).unwrap(), &library);
    let (current, _) = component_values(
        admit_fragment(&source, Some(&current_ports)).unwrap(),
        &library,
    );
    assert_eq!(old.len(), 8);
    assert_eq!(current.len(), 8);
    for (x, value) in &old {
        assert_eq!(Some(value), current.get(&vec![x[1], x[2], x[0]]));
    }
    assert_eq!(old[&vec![1, 0, 0]], Atom::num(101));
    assert_eq!(current[&vec![0, 0, 1]], Atom::num(101));
    assert_eq!(current[&vec![0, 1, 0]], Atom::num(2));
    assert_eq!(current[&vec![1, 0, 0]], Atom::num(11));
}

#[test]
#[ignore = "bounded retained local positional-consumer diagnosis"]
fn retained_ym_component_consumer() {
    let old: Value =
        serde_json::from_slice(&fs::read(env::var("GAMMALOOP_FRAME_OLD").unwrap()).unwrap())
            .unwrap();
    let current: Value =
        serde_json::from_slice(&fs::read(env::var("GAMMALOOP_FRAME_CURRENT").unwrap()).unwrap())
            .unwrap();
    let output = env::var("GAMMALOOP_FRAME_OUTPUT").unwrap();
    let _model = Model::yang_mills();
    let old_keys = keyed_dump(&old);
    let current_keys = keyed_dump(&current);
    let library: ComponentLibrary = hep_lib::hep_lib_atom();
    let mut report = json!({
        "scope": "two retained local vertices; current importer and exact SU(3)/4D library under the existing constructor-map assumption",
        "coordinate_convention": "current_slots[i]=old_slots[p[i]]; y[i]=x[p[i]]; x[j]=y[inverse[j]]",
        "witnesses": [],
    });
    for (old_name, current_name, expected_axes, positive, wrong) in [
        (
            "D2109",
            "D0005",
            vec![0, 2, 1, 3, 5, 4],
            vec![0, 1, 2, 0, 0, 1],
            vec![1, 0, 2, 0, 0, 1],
        ),
        (
            "D2104",
            "D0003",
            vec![0, 2, 3, 1, 4, 6, 7, 5],
            vec![0, 1, 0, 1, 0, 0, 1, 1],
            vec![0, 0, 1, 1, 0, 0, 1, 1],
        ),
    ] {
        let (key, left) = old_keys
            .iter()
            .find(|(_, d)| d["name"] == old_name)
            .unwrap();
        let right = current_keys[key];
        assert_eq!(right["name"], current_name);
        assert_eq!(left["id"], right["id"]);
        let a = &left["payload"]["vertices"][2];
        let b = &right["payload"]["vertices"][2];
        let (ar, at) = fragment_receipt(a["numerator"].as_str().unwrap(), a.get("num_interface"));
        let (br, bt) = fragment_receipt(b["numerator"].as_str().unwrap(), b.get("num_interface"));
        let at = at.unwrap();
        let bt = bt.unwrap();
        assert!(
            !at.same_value(&bt),
            "strict order-sensitive result must remain unequal"
        );
        let old_slots = at.structure().logical_slots();
        let current_slots = bt.structure().logical_slots();
        assert_eq!(old_slots.len(), current_slots.len());
        let axes = current_slots
            .iter()
            .map(|slot| {
                let positions = old_slots
                    .iter()
                    .enumerate()
                    .filter(|(_, s)| *s == slot)
                    .map(|(i, _)| i)
                    .collect::<Vec<_>>();
                assert_eq!(positions.len(), 1);
                positions[0]
            })
            .collect::<Vec<_>>();
        assert_eq!(axes, expected_axes);
        let mut inverse = vec![usize::MAX; axes.len()];
        for (i, j) in axes.iter().enumerate() {
            assert_eq!(inverse[*j], usize::MAX);
            inverse[*j] = i;
        }
        assert!(inverse.iter().enumerate().all(|(j, i)| axes[*i] == j));
        let witness = json!({"key": key, "id": left["id"], "old_name": old_name, "current_name": current_name,
            "boundary": "vertices/2", "old_inlet": a, "current_inlet": b,
            "old_admission": ar, "current_admission": br, "axes": axes, "inverse": inverse,
            "status": "admitted; before independent native execution"});
        report["witnesses"].as_array_mut().unwrap().push(witness);
        fs::write(&output, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        let index = report["witnesses"].as_array().unwrap().len() - 1;
        let (old_values, old_receipt) = component_values(at, &library);
        report["witnesses"][index]["old_execution"] = old_receipt;
        fs::write(&output, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        let (current_values, current_receipt) = component_values(bt, &library);
        report["witnesses"][index]["current_execution"] = current_receipt;
        // Compare both supports. Because the slot map is bijective and dimensions
        // agree, coordinates outside their union are zero on both sides.
        let mut mismatches = Vec::new();
        for (x, value) in &old_values {
            let y = axes.iter().map(|i| x[*i]).collect::<Vec<_>>();
            if current_values.get(&y) != Some(value) {
                mismatches.push(json!({"old": x, "current": y, "old_value": value.to_canonical_string(), "current_value": current_values.get(&y).map(AtomCore::to_canonical_string)}));
            }
        }
        let current_only = current_values
            .keys()
            .filter(|y| {
                !old_values.contains_key(&inverse.iter().map(|i| y[*i]).collect::<Vec<_>>())
            })
            .count();
        let old_positive = inverse.iter().map(|i| positive[*i]).collect::<Vec<_>>();
        let zero = Atom::Zero;
        let positive_value = current_values.get(&positive).unwrap_or(&zero);
        let wrong_value = current_values.get(&wrong).unwrap_or(&zero);
        let zero_coordinate = vec![0; axes.len()];
        let controls_pass = !positive_value.is_zero()
            && positive_value != wrong_value
            && old_values.get(&old_positive) == Some(positive_value)
            && !old_values.contains_key(&zero_coordinate)
            && !current_values.contains_key(&zero_coordinate);
        let entries = |values: &BTreeMap<Vec<usize>, Atom>| {
            values.iter().map(|(indices, value)| json!({"indices": indices, "value": value.to_canonical_string()})).collect::<Vec<_>>()
        };
        fs::write(
            format!("{output}.{current_name}.components.json"),
            serde_json::to_vec(
                &json!({"old": entries(&old_values), "current": entries(&current_values)}),
            )
            .unwrap(),
        )
        .unwrap();
        let w = &mut report["witnesses"][index];
        w["mismatches"] = json!(mismatches);
        w["current_only_support"] = json!(current_only);
        w["controls"] = json!({"current_positive": positive, "old_positive": old_positive, "positive_value": positive_value.to_canonical_string(), "wrong_color_only": wrong, "wrong_value": wrong_value.to_canonical_string(), "zero_coordinate": zero_coordinate, "pass": controls_pass});
        w["status"] = json!("native comparison completed");
        fs::write(&output, serde_json::to_vec_pretty(&report).unwrap()).unwrap();
        assert!(
            mismatches.is_empty() && current_only == 0,
            "component counterexample retained at {output}"
        );
        assert!(
            controls_pass,
            "non-vacuity control failed; retained at {output}"
        );
    }
}
