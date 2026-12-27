//! Model format version 2: version-1 compatibility, the declared semantics of
//! the version-2 example model and the validation of every declaration.

use std::collections::BTreeMap;
use std::convert::Infallible;

use feynkit_model::{
    ComplexValue, EntityKind, EvaluatedValues, FieldKind, GaugeGroupKind, IndexSpace,
    LoopFactorConvention, Model, ModelError, ModelValidationError, NativeIndexSpace, OrderKind,
    RegularizationScheme, RenormalizationScheme, SchemaVersion, Statistics, VertexRole,
};
use serde_json::{Value, json};
use symbolica::atom::{Atom, AtomCore};
use symbolica::{parse, symbol};

const V2_EXAMPLE: &str = include_str!("fixtures/schema_v2_example.json");
const V1_GOLDEN: &str = include_str!("fixtures/v1_fingerprints.json");

/// Every version-1 model shipped with the repository or written by the BMHV
/// tooling before version 2, with the label of its recorded fingerprint.
fn version_one_models() -> Vec<(&'static str, Model)> {
    let files: [(&str, &str); 10] = [
        ("sm", include_str!("../../../assets/models/json/sm/sm.json")),
        (
            "scalars",
            include_str!("../../../assets/models/json/scalars/scalars.json"),
        ),
        (
            "scalars_2p_3p",
            include_str!("../../../assets/models/json/scalars/scalars_2p_3p.json"),
        ),
        (
            "scalar_gravity",
            include_str!("../../../assets/models/json/scalar_gravity/scalar_gravity.json"),
        ),
        ("fixture_sm", include_str!("fixtures/sm.json")),
        (
            "fixture_scalars_2p_3p",
            include_str!("fixtures/scalars_2p_3p.json"),
        ),
        (
            "tt_higgs_nlo",
            include_str!("../../feynkit-generator/tests/fixtures/tt_higgs_nlo_model.json"),
        ),
        (
            "gammaloop_scalars",
            include_str!("../../gammalooprs/src/test_resources/gammaloop_models/scalars.json"),
        ),
        (
            "hand_bmhv",
            include_str!("fixtures/bmhv_hand_written_v1.json"),
        ),
        (
            "stageA_tree",
            include_str!("fixtures/bmhv_one_family_tree_v1.json"),
        ),
    ];
    let mut models = files
        .into_iter()
        .map(|(label, json)| (label, Model::from_json(json).unwrap()))
        .collect::<Vec<_>>();
    models.extend([
        ("builtin_standard_model", Model::standard_model()),
        ("builtin_qcd", Model::qcd()),
        ("builtin_qed", Model::qed()),
        ("builtin_electroweak", Model::electroweak()),
        ("builtin_qcd_qed", Model::qcd_qed()),
        ("builtin_yang_mills", Model::yang_mills()),
        ("builtin_phi3", Model::phi3()),
        ("builtin_phi4", Model::phi4()),
        ("builtin_phi_3_4", Model::phi_3_4()),
        ("builtin_scalar_qed", Model::scalar_qed()),
    ]);
    models
}

fn example() -> Value {
    serde_json::from_str(V2_EXAMPLE).unwrap()
}

fn load(value: &Value) -> Result<Model, ModelError> {
    Model::from_json(&value.to_string())
}

fn validation_error(value: &Value) -> ModelValidationError {
    match load(value) {
        Err(ModelError::Validation(error)) => error,
        Err(other) => panic!("expected a validation error, got {other}"),
        Ok(_) => panic!("the mutated model was accepted"),
    }
}

fn position(value: &Value, list: &str, name: &str) -> usize {
    value[list]
        .as_array()
        .unwrap()
        .iter()
        .position(|entry| entry["name"] == name)
        .unwrap_or_else(|| panic!("{list} has no entry '{name}'"))
}

fn entry<'a>(value: &'a mut Value, list: &str, name: &str) -> &'a mut Value {
    let index = position(value, list, name);
    &mut value[list][index]
}

#[test]
fn version_one_models_keep_their_canonical_json_and_fingerprints() {
    let golden: Value = serde_json::from_str(V1_GOLDEN).unwrap();
    let models = version_one_models();
    assert_eq!(models.len(), golden["models"].as_object().unwrap().len());
    for (label, model) in models {
        let expected = golden["models"][label]["fingerprint"]
            .as_str()
            .unwrap_or_else(|| panic!("no recorded fingerprint for {label}"));
        assert_eq!(model.fingerprint().to_string(), expected, "{label}");
        let json = model.to_json().unwrap();
        assert_eq!(
            blake3::hash(json.as_bytes()).as_bytes(),
            model.fingerprint().as_bytes(),
            "{label}: the fingerprint is the hash of the canonical JSON"
        );
        assert_eq!(model.schema_version(), SchemaVersion::V1, "{label}");
        assert!(!json.contains("\"schema_version\""), "{label}");
        // Saved states encode the canonical JSON; they are unchanged with it.
        let bytes = bincode::encode_to_vec(&model, bincode::config::standard()).unwrap();
        assert_eq!(
            bytes,
            bincode::encode_to_vec(&json, bincode::config::standard()).unwrap(),
            "{label}"
        );
        let (restored, _): (Model, _) =
            bincode::decode_from_slice(&bytes, bincode::config::standard()).unwrap();
        assert_eq!(restored.fingerprint(), model.fingerprint(), "{label}");
    }
}

#[test]
fn version_one_defaults_reproduce_the_version_one_predicates() {
    for (label, model) in version_one_models() {
        assert!(model.regularization().is_none(), "{label}");
        assert!(
            model.gauge_groups().is_empty() && model.operators().is_empty(),
            "{label}"
        );
        assert!(
            model.flavour().is_none() && model.extensions().is_empty(),
            "{label}"
        );
        assert!(
            model
                .orders()
                .iter()
                .all(|order| order.kind == OrderKind::Coupling && order.role.is_none()),
            "{label}"
        );
        for particle in model.particles() {
            let name = format!("{label}: {}", particle.name);
            let version_one_odd = particle.spin % 2 == 0 || particle.ghost_number != 0;
            assert_eq!(particle.is_grassmann_odd(), version_one_odd, "{name}");
            assert_eq!(particle.is_ghost(), particle.ghost_number != 0, "{name}");
            // Without declared field kinds nothing is external-only, whatever
            // `propagating` says (version-1 models generate as before).
            assert!(!particle.is_external_only(), "{name}");
            assert!(!particle.is_brst_source(), "{name}");
            assert!(
                particle.statistics.is_none() && particle.field_kind.is_none(),
                "{name}"
            );
            assert!(
                particle.source_of.is_none() && particle.multiplet.is_none(),
                "{name}"
            );
            assert!(particle.representations.is_empty(), "{name}");
        }
        for coupling in model.couplings() {
            assert!(coupling.laurent.is_none(), "{label}: {}", coupling.name);
        }
        for rule in model.vertex_rules() {
            let name = format!("{label}: {}", rule.name);
            assert_eq!(
                (rule.loop_order, rule.role),
                (0, VertexRole::Tree),
                "{name}"
            );
            assert!(
                rule.operator.is_none() && rule.grassmann_order.is_none(),
                "{name}"
            );
            assert!(!rule.is_evanescent(&model), "{name}");
            let mut order = rule.odd_leg_order(&model);
            order.sort_unstable();
            let odd = rule
                .particles
                .iter()
                .enumerate()
                .filter(|(_, id)| model.particle_by_id(**id).unwrap().is_grassmann_odd())
                .map(|(position, _)| position)
                .collect::<Vec<_>>();
            assert_eq!(order, odd, "{name}");
        }
    }
}

#[test]
fn version_one_files_ignore_keys_spelled_like_version_two_declarations() {
    let raw: Value =
        serde_json::from_str(include_str!("fixtures/bmhv_one_family_tree_v1.json")).unwrap();
    assert!(raw.get("schema_version").is_none());
    assert!(raw.get("regularization").is_some() && raw.get("operators").is_some());
    let ghost = raw["particles"]
        .as_array()
        .unwrap()
        .iter()
        .find(|particle| particle["field_kind"] == "ghost")
        .expect("the stage-A writer annotates ghosts");
    assert_eq!(
        ghost["ghost_number"], 0,
        "commuting-ghost encoding of version 1"
    );
    let model = Model::from_json(&raw.to_string()).unwrap();
    let particle = model.particle(ghost["name"].as_str().unwrap()).unwrap();
    assert_eq!(particle.field_kind(), FieldKind::Field);
    assert!(!particle.is_grassmann_odd());
    assert!(model.regularization().is_none() && model.operators().is_empty());
    assert!(
        model
            .vertex_rules()
            .iter()
            .all(|rule| rule.role == VertexRole::Tree)
    );
}

#[test]
fn version_two_example_declares_its_semantics() {
    let model = Model::from_json(V2_EXAMPLE).unwrap();
    assert_eq!(model.schema_version(), SchemaVersion::V2);

    let quark = model.particle("Q").unwrap();
    assert_eq!(quark.statistics(), Statistics::Fermionic);
    assert_eq!(
        quark.multiplet.as_ref().unwrap().component("flavour"),
        Some(1)
    );
    assert_eq!(quark.representations["SU3C"], "3");
    let ghost = model.particle("ghG").unwrap();
    assert!(ghost.is_ghost() && ghost.is_grassmann_odd());
    assert_eq!(
        model.particle("ghG~").unwrap().field_kind(),
        FieldKind::Antighost
    );
    let rho = model.particle("rhoG").unwrap();
    assert!(rho.is_brst_source() && rho.is_external_only() && rho.is_grassmann_odd());
    assert!(!rho.is_ghost());
    assert_eq!(rho.source_of, Some(model.particle_id("G").unwrap()));
    let spinor_source = model.particle("RQ").unwrap();
    assert!(spinor_source.is_fermion() && !spinor_source.is_grassmann_odd());
    assert_eq!(
        spinor_source.source_of,
        Some(model.particle_id("Q~").unwrap())
    );

    let singular = model.vertex_rule("CT1_GG").unwrap();
    assert_eq!(
        (singular.loop_order, singular.role),
        (1, VertexRole::CtSingular)
    );
    assert!(singular.is_evanescent(&model));
    assert_eq!(
        model
            .operator_by_id(singular.operator.unwrap())
            .unwrap()
            .name,
        "dS1_GG"
    );
    let finite = model.vertex_rule("FCT1_GG").unwrap();
    assert_eq!(finite.role, VertexRole::CtFinite);
    assert!(!finite.is_evanescent(&model));
    let breaking = model.vertex_rule("V_DELTA_GHG_QQ").unwrap();
    assert_eq!(breaking.role, VertexRole::Breaking);
    assert!(breaking.is_evanescent(&model));
    assert_eq!(breaking.odd_leg_order(&model), [0, 1, 2]);
    assert_eq!(
        model
            .vertex_rule("V_SRC_RQBAR_GHG_Q")
            .unwrap()
            .odd_leg_order(&model),
        [1, 2]
    );
    let tree = model.vertex_rule("V_QQG").unwrap();
    assert_eq!(tree.odd_leg_order(&model), [0, 1]);
    assert!(!tree.is_evanescent(&model));
    let bar = model.lorentz_structure("FFV_L_BAR").unwrap();
    assert!(IndexSpace::Bar.occurs_in(&bar.structure));

    let pole = model.coupling("GC_CT1_GG_T").unwrap();
    let laurent = pole.laurent.as_ref().unwrap();
    assert_eq!(laurent.variable(), symbol!("UFO::eps"));
    assert_eq!(laurent.pole_order(), 1);
    let residue = laurent.coefficient(-1).unwrap();
    assert!(!residue.contains_symbol(symbol!("UFO::eps")));
    assert!(
        (residue / Atom::var(symbol!("UFO::eps")) - &pole.expression)
            .expand()
            .is_zero()
    );
    assert!(laurent.agrees_with(&model.expand_couplings(&Atom::var(symbol!("UFO::GC_CT1_GG_T")))));
    assert!(model.coupling("GC_FCT1_GG_L").unwrap().laurent.is_none());

    let regularization = model.regularization().unwrap();
    assert_eq!(regularization.scheme, RegularizationScheme::Bmhv);
    assert_eq!(
        regularization.renormalization_scheme,
        RenormalizationScheme::MsBar
    );
    assert_eq!(
        regularization.counterterm_convention.loop_factor,
        LoopFactorConvention::Explicit
    );
    assert_eq!(regularization.dimension, Some(symbol!("UFO::d")));
    assert_eq!(regularization.hat_dimension_value(), parse!("-2*UFO::eta"));
    let group = model.gauge_group("SU3C").unwrap();
    assert_eq!(
        (group.kind, group.n, group.native),
        (GaugeGroupKind::Su, Some(3), Some(NativeIndexSpace::Color))
    );
    assert_eq!(group.coupling, Some(model.parameter_id("gs").unwrap()));
    assert_eq!(model.flavour().unwrap().families, 1);
    let source_operator = model.operator_id("S0").unwrap();
    assert_eq!(model.operator_vertex_rules(source_operator).count(), 4);
    assert_eq!(
        model.extensions()["example"]["reference"],
        "one_loop_gamma5 report, sec. ct-rules"
    );

    let kinds = model
        .orders()
        .iter()
        .map(|order| (order.name.as_str(), (order.kind, order.role)))
        .collect::<BTreeMap<_, _>>();
    assert_eq!(kinds["CT"], (OrderKind::LoopCounterterm, None));
    assert_eq!(
        kinds["CTPOLE"],
        (OrderKind::Role, Some(VertexRole::CtSingular))
    );
}

#[test]
fn version_two_example_round_trips_canonically() {
    let model = Model::from_json(V2_EXAMPLE).unwrap();
    let json = model.to_json().unwrap();
    assert!(json.starts_with("{\"schema_version\":2,"));
    let restored = Model::from_json(&json).unwrap();
    assert_eq!(restored.to_json().unwrap(), json);
    assert_eq!(restored.fingerprint(), model.fingerprint());
    let pretty = Model::from_json(&model.to_json_pretty().unwrap()).unwrap();
    assert_eq!(pretty.fingerprint(), model.fingerprint());
    let bytes = bincode::encode_to_vec(&model, bincode::config::standard()).unwrap();
    let (decoded, _): (Model, _) =
        bincode::decode_from_slice(&bytes, bincode::config::standard()).unwrap();
    assert_eq!(decoded.to_json().unwrap(), json);
    for name in ["Q", "RQ", "rhoG"] {
        assert_eq!(
            decoded.particle(name).unwrap(),
            model.particle(name).unwrap()
        );
    }
    // The derived operator lists are written out.
    let written: Value = serde_json::from_str(&json).unwrap();
    assert_eq!(
        written["operators"][1]["vertex_rules"],
        json!(["V_DELTA_GHG_QQ"])
    );
    // Changing a declaration changes the identity.
    let mut changed = example();
    entry(&mut changed, "particles", "RQ")["texname"] = "R".into();
    assert_ne!(load(&changed).unwrap().fingerprint(), model.fingerprint());
}

#[test]
fn laurent_coefficient_values_persist_like_coupling_values() {
    let mut model = Model::from_json(V2_EXAMPLE).unwrap();
    assert!(!model.to_json().unwrap().contains("\"values\""));
    // An evaluator gives the coefficients of the pole couplings instead of a
    // value, and values for the others.
    let pole = ComplexValue::new(0.0, -0.03);
    let mut evaluated = EvaluatedValues::default();
    for coupling in model.couplings() {
        if coupling.laurent.is_some() {
            evaluated
                .laurent_couplings
                .insert(coupling.name.clone(), BTreeMap::from([(-1, pole)]));
        } else {
            evaluated
                .couplings
                .insert(coupling.name.clone(), ComplexValue::new(1.0, 0.0));
        }
    }
    model
        .recompute_with(&mut |_| Ok::<_, Infallible>(evaluated.clone()))
        .unwrap();
    let coupling = model.coupling("GC_CT1_GG_T").unwrap();
    assert_eq!(coupling.value, None);
    assert_eq!(coupling.laurent_values, BTreeMap::from([(-1, pole)]));

    // They are written as the `values` of the Laurent block and survive every
    // rebuild of the model from its definition.
    let json = model.to_json().unwrap();
    let mut written: Value = serde_json::from_str(&json).unwrap();
    assert_eq!(
        entry(&mut written, "couplings", "GC_CT1_GG_T")["laurent"]["values"],
        json!({"-1": [0.0, -0.03]})
    );
    let restored = Model::from_json(&json).unwrap();
    assert_eq!(restored.to_json().unwrap(), json);
    assert_eq!(
        restored.coupling("GC_CT1_GG_T").unwrap().laurent_values,
        coupling.laurent_values
    );
    model.simplify_zero_values().unwrap();
    assert_eq!(
        model.coupling("GC_CT1_GG_T").unwrap().laurent_values,
        BTreeMap::from([(-1, pole)])
    );
}

#[test]
fn version_two_without_declarations_keeps_its_version() {
    let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    value["schema_version"] = 2.into();
    let model = load(&value).unwrap();
    assert_eq!(model.schema_version(), SchemaVersion::V2);
    assert!(
        model
            .to_json()
            .unwrap()
            .starts_with("{\"schema_version\":2,")
    );
    assert_ne!(model.fingerprint(), Model::phi4().fingerprint());
}

#[test]
fn rejects_unsupported_schema_versions() {
    for version in [0, 3] {
        let mut value = example();
        value["schema_version"] = version.into();
        assert!(matches!(
            validation_error(&value),
            ModelValidationError::UnsupportedSchemaVersion { found, supported: 2 } if found == version
        ));
    }
    // A newer file whose content no longer deserialises reports its version.
    let mut value = example();
    value["schema_version"] = 3.into();
    value["particles"] = "a format of the future".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::UnsupportedSchemaVersion { found: 3, .. }
    ));
}

#[test]
fn rejects_inconsistent_laurent_blocks() {
    let mut value = example();
    entry(&mut value, "couplings", "GC_CT1_GG_T")["laurent"]["terms"]["-1"] = "5".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::LaurentMismatch { coupling } if coupling == "GC_CT1_GG_T"
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_CT1_GG_T")["laurent"]["terms"]["0"] = "eps".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::LaurentCoefficient { coupling, .. } if coupling == "GC_CT1_GG_T"
    ));

    let mut value = example();
    let coupling = entry(&mut value, "couplings", "GC_CT1_GG_T");
    coupling["laurent"]["variable"] = "ep".into();
    coupling["laurent"]["terms"]["-1"] = coupling["laurent"]["terms"]["-1"].clone();
    coupling["expression"] = "-5*1𝑖*gs^2/(16*pi^2*ep)".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::LaurentVariable { coupling, reason, .. }
            if coupling == "GC_CT1_GG_T" && reason.contains("epsilon")
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_CT1_GG_T")["laurent"]["variable"] = "2*eps".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::LaurentVariable { reason, .. } if reason.contains("single symbol")
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_CT1_GG_T")
        .as_object_mut()
        .unwrap()
        .remove("laurent");
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RegulatorDependence { coupling, .. } if coupling == "GC_CT1_GG_T"
    ));
}

#[test]
fn rejects_vertex_semantics_that_contradict_the_rule() {
    let mut value = example();
    entry(&mut value, "couplings", "GC_CT1_GG_HAT")["orders"] =
        json!([["CT", 1], ["CTPOLE", 1], ["QCD", 3]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::MixedCouplingOrders { vertex, .. } if vertex == "CT1_GG"
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "CT1_GG")["loop_order"] = 0.into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleLoopOrder { vertex, role: VertexRole::CtSingular, loop_order: 0 }
            if vertex == "CT1_GG"
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "V_QQG")["loop_order"] = 1.into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleLoopOrder {
            role: VertexRole::Tree,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_FCT1_GG_L")["orders"] =
        json!([["CT", 2], ["CTFIN", 1], ["QCD", 2]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OrderKindPower { vertex, order, kind: OrderKind::LoopCounterterm, expected: 1, actual: 2, .. }
            if vertex == "FCT1_GG" && order == "CT"
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_DELTA")["orders"] = json!([["QCD", 1]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OrderKindPower {
            kind: OrderKind::Insertion,
            expected: 1,
            actual: 0,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "couplings", "GC_SRC_RQ")["orders"] = json!([["QCD", 1], ["SRC", 2]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OrderKindPower {
            kind: OrderKind::Source,
            expected: 1,
            actual: 2,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "V_QQG")["role"] = "source".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleSourceLegs {
            role: VertexRole::Source,
            sources: 0,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "V_SRC_RHOG_GHG")
        .as_object_mut()
        .unwrap()
        .remove("role");
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleSourceLegs {
            role: VertexRole::Tree,
            sources: 1,
            ..
        }
    ));

    for declared in [json!([0, 1]), json!([0, 1, 1]), json!([2, 1, 3])] {
        let mut value = example();
        entry(&mut value, "vertex_rules", "V_DELTA_GHG_QQ")["grassmann_order"] = declared;
        assert!(matches!(
            validation_error(&value),
            ModelValidationError::GrassmannOrder { vertex, odd_legs, .. }
                if vertex == "V_DELTA_GHG_QQ" && odd_legs == [0, 1, 2]
        ));
    }
}

/// Rules of the action are Grassmann even with ghost number 0, rules of the
/// breaking insertion odd with ghost number 1.
#[test]
fn rejects_rules_whose_ghost_number_contradicts_their_role() {
    // Delta_1 (ghost, quark, antiquark) declared as part of the tree action.
    let mut value = example();
    entry(&mut value, "vertex_rules", "V_DELTA_GHG_QQ")["role"] = "tree".into();
    entry(&mut value, "vertex_rules", "V_DELTA_GHG_QQ")["operator"] = "S0".into();
    entry(&mut value, "couplings", "GC_DELTA")["orders"] = json!([["QCD", 1]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleGhostNumber { vertex, role: VertexRole::Tree, ghost_number: 1, odd_legs: 3 }
            if vertex == "V_DELTA_GHG_QQ"
    ));

    // An even rule of ghost number 0 declared as a breaking vertex.
    let mut value = example();
    entry(&mut value, "vertex_rules", "V_QQG")["role"] = "breaking".into();
    entry(&mut value, "vertex_rules", "V_QQG")["operator"] = "Delta_1".into();
    entry(&mut value, "couplings", "GC_QQG")["orders"] = json!([["DELTA", 1], ["QCD", 1]]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::RoleGhostNumber {
            role: VertexRole::Breaking,
            ghost_number: 0,
            odd_legs: 2,
            ..
        }
    ));
}

#[test]
fn rejects_inconsistent_order_and_operator_declarations() {
    let mut value = example();
    entry(&mut value, "orders", "CTPOLE")
        .as_object_mut()
        .unwrap()
        .remove("role");
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OrderDeclaration { order, kind: OrderKind::Role, .. } if order == "CTPOLE"
    ));

    let mut value = example();
    entry(&mut value, "orders", "CT")["role"] = "ct_finite".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OrderDeclaration { order, .. } if order == "CT"
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "V_QQG")["operator"] = "S9".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::UnknownReference {
            kind: EntityKind::VertexRule,
            target_kind: EntityKind::Operator,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "vertex_rules", "V_DELTA_GHG_QQ")["operator"] = "S0".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OperatorMismatch { vertex, operator, .. }
            if vertex == "V_DELTA_GHG_QQ" && operator == "S0"
    ));

    let mut value = example();
    entry(&mut value, "operators", "dS1_GG")["vertex_rules"] = json!(["CT1_GG", "FCT1_GG"]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::OperatorMismatch { vertex, operator, .. }
            if vertex == "FCT1_GG" && operator == "dS1_GG"
    ));

    let mut value = example();
    let duplicate = value["operators"][0].clone();
    value["operators"].as_array_mut().unwrap().push(duplicate);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::DuplicateName { kind: EntityKind::Operator, name } if name == "S0"
    ));
}

#[test]
fn rejects_particle_semantics_that_break_conjugation_or_brst_structure() {
    let mut value = example();
    entry(&mut value, "particles", "Q~")["statistics"] = "bosonic".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::ConjugationMismatch {
            property: "statistics",
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "particles", "ghG~")["ghost_number"] = (-2).into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::ConjugationMismatch {
            property: "ghost number",
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "particles", "ghG~")["field_kind"] = "ghost".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::ConjugationMismatch {
            property: "field kind",
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "particles", "ghG")["field_kind"] = "field".into();
    entry(&mut value, "particles", "ghG~")["field_kind"] = "field".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::FieldKindGhostNumber {
            field_kind: FieldKind::Field,
            ghost_number: 1,
            ..
        }
    ));

    let mut value = example();
    entry(&mut value, "particles", "rhoG")["propagating"] = true.into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::InvalidSource { particle, .. } if particle == "rhoG"
    ));

    let mut value = example();
    entry(&mut value, "particles", "rhoG")["statistics"] = "bosonic".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::InvalidSource { particle, .. } if particle == "rhoG"
    ));

    let mut value = example();
    entry(&mut value, "particles", "RQ")["source_of"] = "Q".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::InvalidSource { particle, .. } if particle == "RQ"
    ));

    let mut value = example();
    entry(&mut value, "particles", "G")["source_of"] = "ghG".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::InvalidSource { particle, .. } if particle == "G"
    ));

    // The source of the ghost is self-conjugate although the ghost is not.
    let mut value = example();
    let mut zeta = entry(&mut value, "particles", "rhoG").clone();
    zeta["pdg_code"] = 9031.into();
    zeta["name"] = "zetaG".into();
    zeta["antiname"] = "zetaG".into();
    zeta["spin"] = 1.into();
    zeta["ghost_number"] = (-2).into();
    zeta["statistics"] = "bosonic".into();
    zeta["source_of"] = "ghG".into();
    value["particles"].as_array_mut().unwrap().push(zeta);
    let model = load(&value).unwrap();
    assert_eq!(
        model.particle("zetaG").unwrap().source_of,
        Some(model.particle_id("ghG").unwrap())
    );

    let mut value = example();
    entry(&mut value, "particles", "rhoG")["source_of"] = "gluon".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::UnknownReference {
            field: "source_of",
            ..
        }
    ));
}

#[test]
fn rejects_invalid_group_multiplet_and_flavour_metadata() {
    let mut value = example();
    entry(&mut value, "particles", "Q")["representations"]["SU2L"] = "2".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Representation { group, .. } if group == "SU2L"
    ));

    let mut value = example();
    value["gauge_groups"]
        .as_array_mut()
        .unwrap()
        .push(json!({"name": "U1Y", "kind": "U1"}));
    entry(&mut value, "particles", "Q")["representations"]["U1Y"] = "one sixth".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Representation { group, .. } if group == "U1Y"
    ));

    for group in [
        json!({"name": "SU1", "kind": "SU", "n": 1}),
        json!({"name": "U1X", "kind": "U1", "n": 2}),
        json!({"name": "SU2L", "kind": "SU", "n": 2, "native": "color"}),
        json!({"name": "flavour", "kind": "U1"}),
    ] {
        let mut value = example();
        value["gauge_groups"].as_array_mut().unwrap().push(group);
        assert!(matches!(
            validation_error(&value),
            ModelValidationError::GaugeGroup { .. }
        ));
    }

    let mut value = example();
    entry(&mut value, "particles", "G")["multiplet"] =
        json!({"name": "Q", "components": {"flavour": 2}});
    value["flavour"]["families"] = 2.into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Multiplet { multiplet, .. } if multiplet == "Q"
    ));

    for components in [
        json!({"flavour": 0}),
        json!({"flavour": 2}),
        json!({"SU2L": 1}),
    ] {
        let mut value = example();
        entry(&mut value, "particles", "Q")["multiplet"]["components"] = components;
        assert!(matches!(
            validation_error(&value),
            ModelValidationError::Multiplet { .. }
        ));
    }

    let mut value = example();
    value["flavour"] = json!({"families": 0});
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Flavour { .. }
    ));

    let mut value = example();
    value["flavour"]["matrices"] =
        json!([{"name": "Y", "rows": 1, "cols": 2, "entries": [["gs"]]}]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Flavour { .. }
    ));

    let mut value = example();
    value["flavour"]["matrices"] =
        json!([{"name": "Y", "rows": 1, "cols": 1, "entries": [["yq"]]}]);
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::UnknownReference {
            kind: EntityKind::Flavour,
            target_kind: EntityKind::Parameter,
            ..
        }
    ));

    let mut value = example();
    value["flavour"]["matrices"] =
        json!([{"name": "Y", "rows": 1, "cols": 2, "entries": [["gs", null]]}]);
    let model = load(&value).unwrap();
    let matrix = model.flavour().unwrap().matrix("Y").unwrap();
    assert_eq!(
        (matrix.entry(0, 0), matrix.entry(0, 1)),
        (Some(model.parameter_id("gs").unwrap()), None)
    );
}

#[test]
fn rejects_invalid_index_spaces() {
    let cases = [
        // A dummy in the hatted and the barred space of one term.
        (
            "VV_HAT",
            "Metric(Bar(idx(1,1)),Bar(idx(1,2)))*P(Hat(dummy(1)),1)*P(Bar(dummy(1)),1)",
        ),
        // Epsilon is four-dimensional.
        (
            "VV_L_BAR",
            "Epsilon(Hat(idx(1,1)),idx(1,2),dummy(1),dummy(2))*P(dummy(1),1)*P(dummy(2),1)",
        ),
        // A wrapper on a spinor slot.
        (
            "FFV_L_BAR",
            "Gamma(idx(1,3),Bar(idx(1,1)),dummy(1))*ProjM(dummy(1),idx(1,2))",
        ),
        // A wrapper outside every Lorentz head.
        (
            "VV_L_BAR",
            "P(idx(1,1),1)*P(idx(1,2),1)*custom::f(Bar(idx(1,1)))",
        ),
        // A wrapper must take one bare index.
        ("VV_L_BAR", "P(Bar(idx(1,1),idx(1,2)),1)*P(idx(1,2),1)"),
        ("VV_L_BAR", "P(Bar(Hat(idx(1,1))),1)*P(idx(1,2),1)"),
        ("VV_L_BAR", "P(Bar(idx(1,1)+idx(1,2)),1)*P(idx(1,2),1)"),
    ];
    for (structure, text) in cases {
        let mut value = example();
        entry(&mut value, "lorentz_structures", structure)["structure"] = text.into();
        assert!(
            matches!(
                validation_error(&value),
                ModelValidationError::IndexSpace { kind: EntityKind::LorentzStructure, ref name, .. }
                    if name == structure
            ),
            "{text}"
        );
    }

    // The same index may change space between terms of a sum.
    let mut value = example();
    entry(&mut value, "lorentz_structures", "VV_L_BAR")["structure"] =
        "P(Bar(idx(1,1)),1)*P(Bar(idx(1,2)),1)+P(Hat(idx(1,1)),1)*P(Hat(idx(1,2)),1)".into();
    assert!(load(&value).is_ok());

    let mut value = example();
    entry(&mut value, "propagators", "G_prop")["numerator"] =
        "-1𝑖*Metric(Bar(idx(1,1)),Bar(idx(1,2)))".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::IndexSpace {
            kind: EntityKind::Propagator,
            ..
        }
    ));
}

#[test]
fn rejects_invalid_regularization_blocks() {
    let mut value = example();
    value["regularization"]["epsilon"] = "2*eps".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Regularization { .. }
    ));

    let mut value = example();
    value["regularization"]["evanescent_tag"] = "eps".into();
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::Regularization { .. }
    ));

    let mut value = example();
    value["regularization"]["scheme"] = "HV".into();
    assert!(matches!(load(&value), Err(ModelError::Json(_))));
}

#[test]
fn version_one_reader_semantics_of_wrappers_are_unchanged() {
    // In a version-1 file Bar and Hat are ordinary opaque functions.
    let mut value = example();
    value.as_object_mut().unwrap().remove("schema_version");
    entry(&mut value, "lorentz_structures", "VV_HAT")["structure"] =
        "Metric(idx(1,1),idx(1,2))*P(Hat(dummy(1)),1)*custom::f(Bar(dummy(1)))".into();
    let model = load(&value).unwrap();
    assert_eq!(model.schema_version(), SchemaVersion::V1);
    assert!(
        model
            .vertex_rules()
            .iter()
            .all(|rule| !rule.is_evanescent(&model))
    );
    let structure = &model.lorentz_structure("VV_HAT").unwrap().structure;
    assert!(structure.contains_symbol(symbol!("UFO::Hat")));
}

#[test]
fn declared_squared_masses_fix_the_line_and_must_agree_with_the_propagator() {
    let mut value = example();
    let mut parameter = value["parameters"][position(&value, "parameters", "gs")].clone();
    parameter["name"] = json!("msq");
    parameter["lhacode"] = json!([2]);
    value["parameters"].as_array_mut().unwrap().push(parameter);
    entry(&mut value, "particles", "G")["mass_squared"] = json!("msq");

    // The propagator denominator (P^2) disagrees with the declared squared mass.
    assert!(matches!(
        validation_error(&value),
        ModelValidationError::MassSquared { ref particle, .. } if particle == "G"
    ));

    entry(&mut value, "propagators", "G_prop")["denominator"] = json!("(P(idx(1,1)))^2-msq");
    let model = load(&value).unwrap();
    let gluon = model.particle("G").unwrap();
    let msq = Atom::var(symbol!("UFO::msq"));
    assert!(!gluon.is_massless(&model));
    assert_eq!(gluon.symbolic_mass_squared(&model), msq);
    assert_eq!(
        gluon.symbolic_mass(&model),
        msq.pow(Atom::num(1) / Atom::num(2))
    );
    let canonical = model.to_json().unwrap();
    assert!(canonical.contains("\"mass_squared\":\"msq\""));
    assert_eq!(
        Model::from_json(&canonical).unwrap().to_json().unwrap(),
        canonical
    );

    // An overall factor would make the squared mass ambiguous.
    let mut scaled = value.clone();
    entry(&mut scaled, "propagators", "G_prop")["denominator"] = json!("2*((P(idx(1,1)))^2-msq)");
    assert!(matches!(
        validation_error(&scaled),
        ModelValidationError::MassSquared { .. }
    ));

    // A squared mass is declared only for a particle of mass ZERO.
    let mut massive = value.clone();
    entry(&mut massive, "particles", "G")["mass"] = json!("gs");
    assert!(matches!(
        validation_error(&massive),
        ModelValidationError::MassSquared { .. }
    ));

    // A version-1 file keeps its version-1 meaning: the key is ignored.
    let mut version_one = value;
    version_one
        .as_object_mut()
        .unwrap()
        .remove("schema_version");
    entry(&mut version_one, "propagators", "G_prop")["denominator"] = json!("(P(idx(1,1)))^2");
    let model = load(&version_one).unwrap();
    let gluon = model.particle("G").unwrap();
    assert!(gluon.mass_squared.is_none() && gluon.is_massless(&model));
}

/// Version 2 rejects every key it does not define, at every level, except
/// inside `extensions`; version 1 keeps ignoring them.
#[test]
fn version_two_rejects_unknown_keys_at_every_level() {
    let mut base = example();
    // Objects the example does not have yet, so that every level is reached.
    base["functions"] = json!([{"name": "f1", "arguments": ["x"], "expression": "x"}]);
    base["form_factors"] = json!([{"name": "ff1", "type": null, "value": null}]);
    base["regularization"]["counterterm_convention"] =
        json!({"vertex": "i_vertex_function", "loop_factor": "explicit"});
    base["flavour"]["matrices"] = json!([{"name": "Y", "rows": 1, "cols": 1, "entries": [["gs"]]}]);
    load(&base).expect("the extended example is valid");
    let multiplet = format!("/particles/{}/multiplet", position(&base, "particles", "Q"));
    let laurent = format!(
        "/couplings/{}/laurent",
        position(&base, "couplings", "GC_CT1_GG_T")
    );
    let pointers = [
        "",
        "/orders/0",
        "/parameters/0",
        "/particles/0",
        multiplet.as_str(),
        "/propagators/0",
        "/lorentz_structures/0",
        "/couplings/0",
        laurent.as_str(),
        "/vertex_rules/0",
        "/functions/0",
        "/form_factors/0",
        "/regularization",
        "/regularization/counterterm_convention",
        "/gauge_groups/0",
        "/flavour",
        "/flavour/matrices/0",
        "/operators/0",
    ];
    for pointer in pointers {
        let mut value = base.clone();
        value
            .pointer_mut(pointer)
            .unwrap_or_else(|| panic!("no object at '{pointer}'"))
            .as_object_mut()
            .unwrap()
            .insert("unknown_key".to_owned(), json!(1));
        match validation_error(&value) {
            ModelValidationError::UnknownKey { key, path } => {
                assert_eq!(key, "unknown_key", "{pointer}: {path}");
            }
            other => panic!("{pointer}: {other}"),
        }
    }
    // The misspelt Grassmann order is refused, not dropped.
    let mut value = base.clone();
    let rule = entry(&mut value, "vertex_rules", "V_DELTA_GHG_QQ");
    let order = rule
        .as_object_mut()
        .unwrap()
        .remove("grassmann_order")
        .unwrap();
    rule["grassman_order"] = order;
    match validation_error(&value) {
        ModelValidationError::UnknownKey { key, path } => {
            assert_eq!(key, "grassman_order");
            assert!(path.contains("V_DELTA_GHG_QQ"), "{path}");
        }
        other => panic!("{other}"),
    }
    // Tool data in `extensions` is free, at any depth.
    let mut value = base.clone();
    value["extensions"]["some_tool"] = json!({"any": {"nested": ["keys", {"x": 1}]}});
    load(&value).unwrap();
    // A version-1 file keeps ignoring unknown keys (its bytes are unchanged).
    let mut value: Value = serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
    value["unknown_key"] = json!(1);
    value["particles"][0]["grassman_order"] = json!([0]);
    assert_eq!(
        load(&value).unwrap().fingerprint(),
        Model::phi4().fingerprint()
    );
}

/// `Model::beyond_version_one` names every version-2 declaration, and finds
/// nothing in a version-1 model.
#[test]
fn a_model_beyond_version_one_is_recognized_by_each_declaration() {
    for (name, model) in version_one_models() {
        let json: Value = serde_json::from_str(&model.to_json().unwrap()).unwrap();
        assert_eq!(Model::beyond_version_one(&json), None, "{name}");
    }
    let plain: Value = serde_json::from_str(&Model::standard_model().to_json().unwrap()).unwrap();
    let top = ["regularization", "gauge_groups", "flavour", "operators", "extensions"];
    for key in top {
        let mut json = plain.clone();
        json[key] = json!([]);
        assert_eq!(
            Model::beyond_version_one(&json),
            Some(format!("the key '{key}'"))
        );
    }
    for (list, keys) in [
        (
            "particles",
            &["mass_squared", "statistics", "field_kind", "source_of", "representations", "multiplet"][..],
        ),
        ("orders", &["kind", "role"]),
        ("couplings", &["laurent"]),
        ("vertex_rules", &["loop_order", "role", "operator", "grassmann_order"]),
    ] {
        for key in keys {
            let mut json = plain.clone();
            json[list].as_array_mut().unwrap().last_mut().unwrap()[*key] = json!(0);
            assert_eq!(
                Model::beyond_version_one(&json),
                Some(format!("the key '{key}' in '{list}'"))
            );
        }
    }
    assert_eq!(
        Model::beyond_version_one(&example()).as_deref(),
        Some("'schema_version' 2")
    );
}

/// `psibar gamma psi A` written in all ways: which odd leg stands first in the
/// file, and which one is declared first in the monomial. With the particle
/// first in the monomial the coupling has the other sign, and the charge is
/// the same.
#[test]
fn the_electric_charge_does_not_depend_on_the_writing_of_a_rule() {
    // Two fermions of the charges -1 and 2/3; the rule of the first one is
    // rewritten.
    let model = |particle_leg_first: bool, declared: Option<bool>, coupling: &str| {
        let particle = |name: &str, antiname: &str, pdg: i64, spin: i64, charge: &str| {
            json!({
                "pdg_code": pdg, "name": name, "antiname": antiname, "spin": spin, "color": 1,
                "mass": "ZERO", "width": "ZERO", "texname": name, "antitexname": antiname,
                "charge": charge, "ghost_number": 0, "lepton_number": 0, "y_charge": 0,
                "propagating": true
            })
        };
        let (legs, structure) = if particle_leg_first {
            (["f", "f~", "A"], "FFV_particle_first")
        } else {
            (["f~", "f", "A"], "FFV_antiparticle_first")
        };
        let mut rule = json!({"name": "V_ffA", "particles": legs, "color_structures": ["1"],
            "lorentz_structures": [structure], "couplings": [["GC_f"]]});
        if let Some(particle_first) = declared {
            rule["grassmann_order"] =
                if particle_first == particle_leg_first { json!([0, 1]) } else { json!([1, 0]) };
        }
        let value = json!({
            "schema_version": 2,
            "name": "two_charges",
            "restriction": null,
            "orders": [{"name": "TOY", "expansion_order": 99, "hierarchy": 1}],
            "parameters": [
                {"name": "ZERO", "lhablock": null, "lhacode": null, "nature": "internal",
                 "parameter_type": "real", "value": [0.0, 0.0], "expression": null},
                {"name": "e0", "lhablock": "TOY", "lhacode": [1], "nature": "external",
                 "parameter_type": "real", "value": [0.5, 0.0], "expression": null}
            ],
            "particles": [
                particle("f", "f~", 11, 2, "-1"),
                particle("f~", "f", -11, 2, "1"),
                particle("h", "h~", 13, 2, "2/3"),
                particle("h~", "h", -13, 2, "-2/3"),
                particle("A", "A", 22, 3, "0")
            ],
            "propagators": [],
            "lorentz_structures": [
                {"name": "FFV_antiparticle_first", "spins": [2, 2, 3],
                 "structure": "Gamma(idx(1,3),idx(1,1),idx(1,2))"},
                {"name": "FFV_particle_first", "spins": [2, 2, 3],
                 "structure": "Gamma(idx(1,3),idx(1,2),idx(1,1))"}
            ],
            "couplings": [
                {"name": "GC_f", "expression": coupling, "orders": [["TOY", 1]], "value": null},
                {"name": "GC_h", "expression": "2/3*1𝑖*e0", "orders": [["TOY", 1]],
                 "value": null}
            ],
            "vertex_rules": [
                rule,
                {"name": "V_hhA", "particles": ["h~", "h", "A"], "color_structures": ["1"],
                 "lorentz_structures": ["FFV_antiparticle_first"], "couplings": [["GC_h"]]}
            ]
        });
        load(&value).unwrap()
    };
    let e0 = Atom::var(symbol!("UFO::e0"));
    for particle_leg_first in [false, true] {
        for declared in [None, Some(false), Some(true)] {
            let (right, wrong) = if declared == Some(true) {
                ("1𝑖*e0", "-1𝑖*e0")
            } else {
                ("-1𝑖*e0", "1𝑖*e0")
            };
            let writing = format!("particle leg first {particle_leg_first}, declared {declared:?}");
            let model_of_the_term = model(particle_leg_first, declared, right);
            for (name, charge) in [
                ("f", -e0.clone()),
                ("f~", e0.clone()),
                ("h", &e0 * Atom::num((2, 3))),
                ("A", Atom::Zero),
            ] {
                let particle = model_of_the_term.particle(name).unwrap();
                let read = particle.electric_charge(&model_of_the_term);
                assert_eq!(read.unwrap(), charge, "{writing}: {name}");
            }
            // The other sign of the coupling is the charge +1 of `f`, which
            // disagrees with the rule of `h`.
            let other = model(particle_leg_first, declared, wrong);
            assert!(
                matches!(
                    other.particle("f").unwrap().electric_charge(&other),
                    Err(ModelError::InconsistentElectricCharge { .. })
                ),
                "{writing}"
            );
        }
    }
}
