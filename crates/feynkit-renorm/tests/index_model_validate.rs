//! The index model: the validator's two entry points. Every refusal is asserted by NAME; every
//! acceptance names the model.

mod index_model_support;

use std::collections::BTreeSet;

use feynkit_renorm::index_model::validate::{Level, Switches, check_with};
use feynkit_renorm::index_model::{IndexModel, Qi, RefusalKind as K, same_rule, validate};
use index_model_support::*;
use serde_json::{Value, json};

fn with(model: &Value, f: impl FnOnce(&mut Value)) -> Value {
    let mut m = model.clone();
    f(&mut m);
    m
}

fn tensor_mut<'a>(m: &'a mut Value, name: &str) -> &'a mut Value {
    block_mut(m)["tensors"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|t| t["name"] == name)
        .unwrap()
}

fn rule_mut<'a>(m: &'a mut Value, name: &str) -> &'a mut Value {
    m["vertex_rules"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|r| r["name"] == name)
        .unwrap()
}

fn lorentz_mut<'a>(m: &'a mut Value, name: &str) -> &'a mut Value {
    m["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|l| l["name"] == name)
        .unwrap()
}

fn coupling_mut<'a>(m: &'a mut Value, name: &str) -> &'a mut Value {
    m["couplings"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|r| r["name"] == name)
        .unwrap()
}

// ----------------------------------------------------------------- accepted

#[test]
fn accepted_models_of_14_21() {
    for (what, m) in models() {
        accepted(what, &m);
    }
    admitted("the colour sector", &fixture(COLOUR_SECTOR));
    admitted("free coefficients", &free_coefficients_model());
    let mj = mj();
    let before = serde_json::to_vec(&mj).unwrap();
    let v = accepted("MJ (no block)", &mj);
    assert!(v.block.is_none() && v.fingerprint.is_none());
    admitted("MJ (no block)", &mj);
    assert_eq!(
        serde_json::to_vec(&mj).unwrap(),
        before,
        "MJ's bytes unchanged"
    );
    let mut trivial = mj.clone();
    set_block(&mut trivial, trivial_block(&mj));
    admitted("MJ with the trivial block", &trivial);
    admitted(
        "component model, colour declared",
        &component_colour_declared(),
    );
    admitted("multiplet model, colour declared", &multiplet_model(false));
    admitted(
        "multiplet model, colour native (fallback)",
        &multiplet_model(true),
    );
}

#[test]
fn two_levels_14_21() {
    let leptons = generations_model();
    accepted("two like spinors, schema", &leptons);
    let r = refused_run("two like spinors, run", &leptons);
    assert_eq!(r.kind, K::NotRunnableC);
    assert!(
        r.context.contains("rule S0_L_L_H_H") && r.context.contains("`C`"),
        "{}",
        r.context
    );
    // an invented head in the colour sector
    let m = with(&fixture(COLOUR_SECTOR), |m| {
        lorentz_mut(m, "L1")["structure"] = json!("Fooo(idx(1,1),idx(1,2))*P(idx(1,3),2)");
    });
    let r = refused_run("an invented head", &m);
    assert_eq!(r.kind, K::LorentzHead);
    assert!(r.context.contains("S0_G_G_G"));
    // Epsilon: a run admits the qualified form only and keeps that refusal for every other form the schema accepts
    // (`levi_civita_vertices_at_the_run_level`); a hatted index is refused already by format 2's parser
    let eps = |structure: &str| {
        with(&fixture(COLOUR_SECTOR), |m| {
            lorentz_mut(m, "L1")["structure"] = json!(structure);
        })
    };
    let m =
        eps("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(dummy(1)))*P(Bar(dummy(1)),2)");
    accepted("an Epsilon vertex, schema", &m);
    admitted("an Epsilon vertex in the qualified form, run", &m);
    let m =
        eps("Epsilon(Hat(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(dummy(1)))*P(Bar(dummy(1)),2)");
    let r = refused("an Epsilon vertex with a hatted index, schema", &m);
    assert_eq!(r.kind, K::Format2);
    assert!(
        r.context.contains("L1") && r.context.contains("takes no hatted index"),
        "{}",
        r.context
    );
    let m =
        eps("Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,4)),Bar(dummy(1)))*P(Bar(dummy(1)),2)");
    accepted("an Epsilon vertex with a leg beyond its rule, schema", &m);
    let r = refused_run("an Epsilon vertex with a leg beyond its rule, run", &m);
    assert_eq!(r.kind, K::NotRunnableEpsilon);
    assert!(
        r.context.contains("rule S0_G_G_G") && r.context.contains("index 3 of Epsilon"),
        "{}",
        r.context
    );
    // Sigma and C with three arguments
    let m = with(&fixture(COLOUR_SECTOR), |m| {
        lorentz_mut(m, "L7")["structure"] =
            json!("Sigma(idx(1,1),dummy(1),idx(1,2),idx(1,3))*P(dummy(1),2)");
    });
    accepted("a Sigma vertex, schema", &m);
    assert_eq!(
        refused_run("a Sigma vertex, run", &m).kind,
        K::NotRunnableHead
    );
    let m = with(&leptons, |m| {
        lorentz_mut(m, "L_LLHH")["structure"] =
            json!("C(idx(1,1),dummy(1),dummy(2))*ProjM(dummy(1),idx(1,2))");
    });
    assert_eq!(refused("C with three arguments", &m).kind, K::LorentzArity);
}

// ------------------------------------------------------- the schema's refusals

#[test]
fn spaces_and_particles() {
    let base = multiplet_model(false);
    let m = with(&base, |m| {
        let s = block_mut(m)["index_spaces"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|s| s["name"] == "W.Fbar")
            .unwrap();
        s["dual"] = json!("W.A");
    });
    assert_eq!(
        refused("a dual not declared both ways", &m).kind,
        K::DualNotReciprocal
    );
    let m = with(&base, |m| {
        let s = block_mut(m)["index_spaces"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|s| s["name"] == "W.Fbar")
            .unwrap();
        s["dim"] = json!(3);
    });
    assert_eq!(
        refused("duals of different dimensions", &m).kind,
        K::DualDimension
    );
    let m = with(&base, |m| {
        block_mut(m)["particles"]["H"]["slots"] = json!(["X.F"])
    });
    assert_eq!(
        refused("an undeclared slot space", &m).kind,
        K::UnknownSpace
    );
    let m = with(&base, |m| {
        block_mut(m)["particles"]["W"]["slots"] = json!(["W.F"])
    });
    assert_eq!(
        refused(
            "a self-conjugate particle with a slot that is not self-dual",
            &m
        )
        .kind,
        K::SelfConjugateSlot
    );
    let m = with(&base, |m| {
        block_mut(m)["particles"]["Q~"] = json!({"slots": ["G.Fbar", "W.F"], "chirality": "L"})
    });
    assert_eq!(
        refused("an antiparticle without the dual slots", &m).kind,
        K::PartnerSlots
    );
    let m = with(&base, |m| {
        let s = block_mut(m)["index_spaces"].as_array_mut().unwrap();
        s.push(json!({"name": "Z", "dim": 2, "dual": "self", "metric": "TW"}));
    });
    assert!(matches!(
        refused("a metric that is not a tensor on (Z, Z)", &m).kind,
        K::MetricTensor | K::SpaceOutsideGroups
    ));
}

/// The reader and the validator keep the tensors in the order of the file, and every row is printed as it is written:
/// the rows of the fragment, a pairing with factors and signs included, and of the colour sector.
#[test]
fn tensors_and_rows_are_kept_as_written() {
    let colour = fixture(COLOUR_SECTOR);
    let v = accepted("the tensors of the colour sector", &colour);
    let fragment = fixture("fragment_multiplets.json");
    let read = IndexModel::read(block(&fragment)).unwrap();
    for (what, b, written, tensors) in [
        (
            "the colour sector",
            v.block.as_ref().unwrap(),
            block(&colour),
            &["TG", "fG", "dG"][..],
        ),
        (
            "the fragment",
            &read,
            block(&fragment),
            &["fG", "dG", "TG", "epsA", "TW", "epsF", "epsFb"][..],
        ),
    ] {
        let names: Vec<&str> = b.tensors.iter().map(|t| t.name.as_str()).collect();
        assert_eq!(names, tensors, "{what}");
        let mut rows = 0;
        for (rule, e) in &b.rules {
            for (k, row) in e.rows.iter().enumerate() {
                let text = written["rules"][rule]["rows"][k]["network"]
                    .as_str()
                    .unwrap();
                assert_eq!(row.network.to_text(), text, "{what}: {rule} row {k}");
                rows += 1;
            }
        }
        assert_eq!(b.rules.len(), written["rules"].as_object().unwrap().len());
        println!(
            "{what}: {} rules, {rows} rows as written",
            b.rules.len()
        );
    }
    let m3 = with(&colour, |m| {
        block_mut(m)["rules"]["S0_G_G_G_G"]["rows"][0]["network"] = json!(
            "fG(leg(1),leg(2),sum(1))*fG(leg(3),leg(4),sum(1))*delta[G.A](sum(1),sum(2))*delta[G.A](sum(2),sum(3))"
        );
    });
    assert_eq!(
        refused("a summed label used three times", &m3).kind,
        K::SummedLabelUse
    );
}

#[test]
fn colour_structures_of_the_block_and_of_the_rules() {
    let base = multiplet_model(false);
    for t3 in [
        "t3gen::{spenso::tensor}::TG(spenso::coad(8,idx(1,1)),spenso::cof(3,idx(1,2)),spenso::dind(spenso::cof(3,idx(1,3))))",
        "t3gen::{spenso::tensor}::TG(t3gen::gadj(8,idx(1,1)),spenso::cof(3,idx(1,2)),spenso::dind(spenso::cof(3,idx(1,3))))",
        "TG(1,2,3)",
    ] {
        let m = with(&base, |m| {
            rule_mut(m, "S0_G_Q_Q~")["color_structures"] = json!([t3])
        });
        assert_eq!(
            refused(&format!("T3's colour string {t3:?}"), &m).kind,
            K::ColourStructure
        );
    }
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_G_Q_Q~"]["rows"][0]["network"] = json!("TG(1,2,3)")
    });
    assert_eq!(
        refused("TG(1,2,3) in a row", &m).kind,
        K::NetworkArgument
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_G_Q_Q~"]["rows"][0]["network"] =
            json!("TG(leg(1),leg(3),leg(2))*delta[X.F](leg(2),leg(3))")
    });
    assert_eq!(
        refused("a head on an undeclared space in a row", &m).kind,
        K::DeltaSpace
    );
    // colour native
    let native = multiplet_model(true);
    let m = with(&native, |m| {
        rule_mut(m, "S0_G_Q_Q~")["color_structures"] = json!([
            "t3gen::{spenso::tensor}::TG(spenso::coad(8,idx(1,1)),spenso::cof(3,idx(1,2)),spenso::dind(spenso::cof(3,idx(1,3))))"
        ])
    });
    assert_eq!(
        refused("gf_opq's string with colour native", &m).kind,
        K::ColourStructure
    );
    let m = with(&native, |m| {
        block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "TGx", "slots": ["W.A"], "group": "G"}));
    });
    assert_eq!(
        refused("a declared tensor on a native group", &m).kind,
        K::NativeTensor
    );
    admitted("the fallback", &native);
    // the native group and its field labels
    let m = with(&native, |m| block_mut(m)["groups"][0]["spaces"] = json!({}));
    assert_eq!(
        refused("a native group with a spaces map", &m).kind,
        K::NativeGroupSpaces
    );
    let m = with(&native, |m| {
        block_mut(m)["groups"][1]
            .as_object_mut()
            .unwrap()
            .remove("spaces");
    });
    assert_eq!(
        refused("a group that is not native without spaces", &m).kind,
        K::GroupWithoutSpaces
    );
    // native colour in format 2 without a native group in the block
    let m = with(&native, |m| {
        block_mut(m)["groups"].as_array_mut().unwrap().remove(0);
    });
    assert_eq!(
        refused("native colour without a native group", &m).kind,
        K::NativeColourMissing
    );
}

#[test]
fn labels_and_label_rows_14_24() {
    let base = multiplet_model(false);
    let m = with(&base, |m| {
        rule_mut(m, "S0_W_W_W_W")["color_structures"] =
            json!(["lab(101,dummy(1))", "lab(102,dummy(1))"])
    });
    assert_eq!(
        refused("carrier 1's label rows", &m).kind,
        K::LabelRowCarrier1
    );
    let m = with(&fixture(COLOUR_SECTOR), |m| {
        rule_mut(m, "S0_G_G_G_G")["color_structures"] = json!(["lab(7,dummy(1))", "lab(8)"])
    });
    let r = refused("one row in carrier 1's form", &m);
    assert_eq!(r.kind, K::LabelRowCarrier1);
    assert!(r.context.contains("S0_G_G_G_G"));
    let m = with(&base, |m| {
        rule_mut(m, "S0_W_W_W_W")["color_structures"] = json!(["lab(102)", "lab(101)"])
    });
    assert_eq!(
        refused("a label row that disagrees with index_model.rules", &m).kind,
        K::LabelRowMismatch
    );
    let m = with(&base, |m| {
        rule_mut(m, "S0_W_W_W_W")["color_structures"] = json!(["1*lab(101)", "lab(102)"])
    });
    assert_eq!(
        refused("1*lab(101): only the literal lab(<id>)", &m).kind,
        K::ColourStructure
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["DeltaS1_W_W_W_W"]["rows"][0]["label"] = json!(101);
        rule_mut(m, "DeltaS1_W_W_W_W")["color_structures"] =
            json!(["lab(101)", "lab(202)", "lab(203)"]);
    });
    assert_eq!(
        refused("a label id in two rules", &m).kind,
        K::LabelDuplicate
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W_W"]["rows"][1]["label"] = json!(101);
        rule_mut(m, "S0_W_W_W_W")["color_structures"] = json!(["lab(101)", "lab(101)"]);
    });
    assert_eq!(
        refused("a label id twice in one rule", &m).kind,
        K::LabelDuplicate
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W_W"]["rows"][0]["label"] = Value::Null
    });
    assert_eq!(
        refused("label null in a rule of rank 2", &m).kind,
        K::LabelRank
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W_W"]["rank"] = json!(3)
    });
    assert_eq!(refused("rank 3 with two rows", &m).kind, K::RankRows);
    // a labelled fallback rule with a native colour structure
    let m = with(&multiplet_model(true), |m| {
        rule_mut(m, "S0_G_Q_Q~")["color_structures"] = json!(["lab(7)*T(1,2,3)"])
    });
    assert_eq!(
        refused(
            "a labelled fallback rule with a native colour structure",
            &m
        )
        .kind,
        K::LabelledNativeColour
    );
}

#[test]
fn rule_coverage_and_slots() {
    let base = multiplet_model(false);
    let m = with(&base, |m| {
        block_mut(m)["rules"]
            .as_object_mut()
            .unwrap()
            .remove("S0_W_W_W");
    });
    assert_eq!(
        refused("a rule with declared slots and no entry", &m).kind,
        K::MissingRuleEntry
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_X_Y"] =
            json!({"rank": 1, "rows": [{"label": null, "network": "1"}]})
    });
    assert_eq!(
        refused("an entry of no format-2 rule", &m).kind,
        K::UnknownRule
    );
    let m = with(&multiplet_model(true), |m| {
        block_mut(m)["rules"]["S0_G_G_G"] =
            json!({"rank": 1, "rows": [{"label": null, "network": "1"}]});
    });
    assert_eq!(
        refused("an entry for a rule without slots", &m).kind,
        K::RuleEntryWithoutSlots
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] = json!("epsA(leg(1),leg(2))")
    });
    assert_eq!(refused("arity", &m).kind, K::Arity);
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_Q_Q~"]["rows"][0]["network"] =
            json!("TW(leg(1),leg(2),leg(3))*delta[G.F](leg(2),leg(3))")
    });
    assert_eq!(
        refused("a leg in a slot of the wrong space", &m).kind,
        K::LegSlot
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] =
            json!("epsA(leg(1),leg(1),leg(3))")
    });
    assert_eq!(refused("a slot used twice", &m).kind, K::SlotUse);
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] =
            json!("epsA(leg(1),leg(2),leg(5))")
    });
    assert_eq!(refused("leg 5 of a three-leg rule", &m).kind, K::LegNumber);
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_G_Q_Q~"]["rows"][0]["network"] =
            json!("TG(leg(1),sum(1),leg(2))*delta[W.F](sum(1),leg(3))")
    });
    assert_eq!(
        refused("a summed label on slots that are not dual", &m).kind,
        K::SummedLabelNotDual
    );
    let m = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] = json!(
            "epsA(leg(1),leg(2),leg(3)) - epsA(leg(2),leg(1),leg(3)) - 2*epsA(leg(1),leg(2),leg(3))"
        );
    });
    assert_eq!(
        refused("a zero row (its canonical form)", &m).kind,
        K::ZeroRow
    );
    let m = with(&base, |m| {
        rule_mut(m, "S0_W_W_W_W")["couplings"] = json!([["GC_9", null], [null, null]])
    });
    assert_eq!(
        refused("an empty coupling row", &m).kind,
        K::EmptyCouplingRow
    );
}

#[test]
fn a_source_and_its_target_g() {
    let m = with(&fixture(COLOUR_SECTOR), |m| {
        block_mut(m)["particles"]["src_Ubar"]["slots"] = json!(["G.Fbar"])
    });
    assert_eq!(
        refused("1 (g): a source with its target's slot, not the dual", &m).kind,
        K::SourceSlots
    );
}

// ------------------------------------------------------------ antiparticles

#[test]
fn antiparticles_14_1() {
    let base = port_with(&[
        "S0_G_Q_Qbar",
        "S0_gh_G_Q_src_Qbarbar",
        "S0_gh_G_Qbar_src_Qbar",
    ]);
    let v = accepted("the partners omitted", &base);
    assert_eq!(v.particles["Q~"].slots, ["G.Fbar", "W.Fbar"]);
    assert_eq!(v.particles["src_Qbar~"].slots, ["G.Fbar", "W.Fbar"]);
    assert_eq!(v.particles["src_Qbar~"].source_of.as_deref(), Some("Q"));
    assert_eq!(
        v.particles["Q~"].chirality, v.particles["Q"].chirality,
        "the tag is inherited"
    );
    assert!(!v.particles["Q~"].written);
    let good = with(&base, |m| {
        block_mut(m)["particles"]["Q~"] = json!({"slots": ["G.Fbar", "W.Fbar"], "chirality": "L"});
        block_mut(m)["particles"]["src_Qbar~"] =
            json!({"slots": ["G.Fbar", "W.Fbar"], "source_of": "Q"});
    });
    accepted("correct explicit partners", &good);
    let m = with(&good, |m| {
        block_mut(m)["particles"]["Q~"]["slots"] = json!(["G.Fbar", "W.F"])
    });
    assert_eq!(
        refused("a partner with a slot that is not the dual", &m).kind,
        K::PartnerSlots
    );
    let m = with(&good, |m| {
        block_mut(m)["particles"]["src_Qbar~"]["source_of"] = json!("Q~")
    });
    assert_eq!(
        refused("a source against the wrong conjugate", &m).kind,
        K::PartnerSource
    );
    let m = with(&good, |m| {
        block_mut(m)["particles"]["Q~"]["chirality"] = json!("R")
    });
    assert_eq!(
        refused("two written tags that differ", &m).kind,
        K::PartnerChirality
    );
    // the charge of a written partner is the opposite one, for a grading with a modulus up to the modulus: the
    // triality of colour
    let m = with(&base, |m| {
        grading_mut(m, "Y")["charges"]["Q~"] = json!("1/6")
    });
    assert_eq!(
        refused("equal instead of opposite charges", &m).kind,
        K::PartnerCharge
    );
    let triality = |anti: i64| {
        with(&base, |m| {
            block_mut(m)["gradings"]
                .as_array_mut()
                .unwrap()
                .push(json!({
                "name": "triality", "modulus": 3, "charges": {"Q": 1, "Q~": anti, "src_Qbar": 1}}))
        })
    };
    accepted("charges 1 and 2 modulo 3", &triality(2));
    assert_eq!(
        refused("charges 1 and 1 modulo 3", &triality(1)).kind,
        K::PartnerCharge
    );
    let m = with(&base, |m| {
        block_mut(m)["particles"]
            .as_object_mut()
            .unwrap()
            .remove("Q");
    });
    let r = refused(
        "a particle covered neither by itself nor by its partner",
        &m,
    );
    assert_eq!(r.kind, K::ParticleUncovered);
    let mut t = mj();
    let mut b = trivial_block(&t);
    b["particles"].as_object_mut().unwrap().remove("B");
    set_block(&mut t, b);
    assert_eq!(
        refused("the trivial block with one particle uncovered", &t).kind,
        K::ParticleUncovered
    );
}

// ------------------------------------------------------------------- orders

#[test]
fn orders_14_2() {
    let ins = free_coefficients_model();
    accepted("free coefficients with orders on the tensors", &ins);
    let c1 = coupling_of(&ins, "deltaS1_W_gh_W_gh_Wbar");
    let m = with(&ins, |m| {
        let p = m["parameters"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|p| p["name"] == "c1")
            .unwrap();
        p.as_object_mut().unwrap().remove("value");
    });
    assert_eq!(refused("its default removed", &m).kind, K::Format2);
    let m = with(&ins, |m| {
        coupling_mut(m, &c1)
            .as_object_mut()
            .unwrap()
            .remove("laurent");
    });
    assert_eq!(
        refused("its Laurent payload removed", &m).kind,
        K::Format2
    );
    let row = "c1*TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(1))";
    let m = with(&ins, |m| {
        block_mut(m)["rules"]["deltaS1_W_W"]["rows"][0]["network"] = json!(row)
    });
    assert_eq!(
        refused("a row parameter without parameter_orders", &m).kind,
        K::RowParameter
    );
    let m = with(&ins, |m| {
        block_mut(m)["rules"]["deltaS1_W_W"]["rows"][0]["network"] = json!(row);
        block_mut(m)["parameter_orders"] = json!({"c1": []});
    });
    accepted(
        "a row parameter with an empty parameter_orders entry",
        &m,
    );
    let m = with(&ins, |m| {
        block_mut(m)["rules"]["deltaS1_W_W"]["rows"][0]["network"] = json!(row);
        block_mut(m)["parameter_orders"] = json!({"c1": [["GW", 1]]});
    });
    assert_eq!(
        refused(
            "plant: a row parameter's order raised by one (check 1)",
            &m
        )
        .kind,
        K::PhysicalOrders
    );
    let m = with(&ins, |m| tensor_mut(m, "TW")["orders"] = json!([["GW", 2]]));
    assert_eq!(
        refused("plant: a tensor's order raised by one (check 1)", &m).kind,
        K::PhysicalOrders
    );
    let m = with(&ins, |m| {
        let c = coupling_mut(m, &c1);
        c["orders"] = json!([["GW", 3], ["CT", 1]]);
    });
    assert_eq!(
        refused("plant: CTPOLE dropped (format 2's own check)", &m).kind,
        K::Format2
    );
    let sw = Switches {
        skip_format2: true,
        ..Switches::default()
    };
    let r = check_with(&m, Level::Schema, &sw).expect_err("check 2");
    println!(
        "plant: CTPOLE dropped, format 2's parser skipped: refused [{}] {}",
        r.name(),
        r.context
    );
    assert_eq!(r.kind, K::BookkeepingOrders);
    let m = with(&ins, |m| {
        tensor_mut(m, "TW")["orders"] = json!([["GW", 1], ["CT", 1]])
    });
    assert_eq!(
        refused("a bookkeeping order on a tensor", &m).kind,
        K::UnknownOrder
    );
    // a mixed rule: the parts of order g'^2 and g_s^2 of the pole term of the quark doublet as ONE rule
    let two = port_with(&["deltaS1_Q_Qbar_1", "deltaS1_Q_Qbar_2"]);
    accepted("the two parts as two rules", &two);
    let m = with(&two, |m| {
        let second = rule_mut(m, "deltaS1_Q_Qbar_2")["couplings"][0].clone();
        let mut one = rule_mut(m, "deltaS1_Q_Qbar_1").clone();
        one["color_structures"] = json!(["lab(41)", "lab(42)"]);
        one["couplings"] = json!([one["couplings"][0].clone(), second]);
        keep_rules(m, vec![one]);
        let rules = block_mut(m)["rules"].as_object_mut().unwrap();
        let row =
            |label: i64, e: &Value| json!({"label": label, "network": e["rows"][0]["network"]});
        let rows = [
            row(41, &rules["deltaS1_Q_Qbar_1"]),
            row(42, &rules["deltaS1_Q_Qbar_2"]),
        ];
        rules.remove("deltaS1_Q_Qbar_2");
        rules["deltaS1_Q_Qbar_1"] = json!({"rank": 2, "rows": rows});
    });
    // format 2 itself refuses a ct_singular rule whose couplings carry different orders ...
    assert_eq!(refused("the two parts as ONE rule", &m).kind, K::Format2);
    // ... and our check 1 refuses it behind format 2's parser
    let sw = Switches {
        skip_format2: true,
        ..Switches::default()
    };
    let r = check_with(&m, Level::Schema, &sw).expect_err("check 1");
    println!(
        "two parts as one rule, format 2's parser skipped: refused [{}] {}",
        r.name(),
        r.context
    );
    assert_eq!(r.kind, K::PhysicalOrders);
    // the order kind source
    let mut t = mj();
    let tb = trivial_block(&t);
    set_block(&mut t, tb);
    accepted("MJ (SRC bookkeeping) with the trivial block", &t);
    // orders on the tensors do not hold the order of a source: it is bookkeeping, and counted as a physical order it is
    // missing in the products of the first source rule
    let src = with(&fixture(COLOUR_SECTOR), |m| {
        for t in ["TG", "fG"] {
            tensor_mut(m, t)["orders"] = json!([["GG", 1]]);
        }
    });
    let sources = src["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["role"] == "source")
        .count();
    assert_eq!(sources, 5, "five source rules");
    accepted(
        "the colour sector with orders on its tensors, SRC of kind source on its five source rules",
        &src,
    );
    let sw = Switches {
        source_physical: true,
        ..Switches::default()
    };
    let r = check_with(&src, Level::Schema, &sw).expect_err("source counted physical");
    println!(
        "plant: source counted physical: refused [{}] {}",
        r.name(),
        r.context
    );
    assert_eq!(r.kind, K::PhysicalOrders);
    assert!(r.context.contains("rule S0_G_gh_G_src_G"), "{}", r.context);
}

// --------------------------------------------------------------------- rank

#[test]
fn rank_14_3_and_both_forms_14_29() {
    let ins = free_coefficients_model();
    let v = accepted("free coefficients", &ins);
    assert_eq!(
        v.exact_rank("deltaS1_W_gh_W_gh_Wbar").unwrap(),
        3,
        "three independent networks on one Lorentz column"
    );
    assert_eq!(
        v.exact_rank("deltaS1_W_W").unwrap(),
        1,
        "two coefficients on one common network"
    );
    let e = v.expand_rule("deltaS1_W_gh_W_gh_Wbar").unwrap();
    for c in ["c1", "c2", "c3"] {
        let n = e
            .entries
            .keys()
            .filter(|(_, _, _, m)| m.keys().any(|k| k == c))
            .count();
        println!("{c} occurs in {n} coordinate(s) of the re-expansion of deltaS1_W_gh_W_gh_Wbar");
        assert_eq!(n, 1, "{c} occurs once");
    }
    // equal numerical defaults change nothing
    let eq = with(&ins, |m| {
        for p in m["parameters"].as_array_mut().unwrap() {
            if ["c1", "c2", "c3"].contains(&p["name"].as_str().unwrap()) {
                p["value"] = json!([2, 0]);
            }
        }
    });
    assert_eq!(
        accepted("equal defaults", &eq)
            .exact_rank("deltaS1_W_gh_W_gh_Wbar")
            .unwrap(),
        3
    );
    // the two row forms for the four-W tree
    let exact = multiplet_model(false);
    let ve = admitted("S0_W_W_W_W at its exact rank (2 rows)", &exact);
    assert_eq!(ve.exact_rank("S0_W_W_W_W").unwrap(), 2);
    let written = as_written_four_w(&exact, "2");
    let vw = admitted(
        "S0_W_W_W_W as written (6 rows: direction x column)",
        &written,
    );
    assert_eq!(vw.block.as_ref().unwrap().rules["S0_W_W_W_W"].rank, 6);
    assert!(
        same_rule(&ve, "S0_W_W_W_W", &vw, "S0_W_W_W_W").unwrap(),
        "both forms re-expand to one rule"
    );
    let plant = as_written_four_w(&exact, "3");
    let vp = admitted("the as-written form with one coefficient 2 -> 3", &plant);
    assert!(
        !same_rule(&ve, "S0_W_W_W_W", &vp, "S0_W_W_W_W").unwrap(),
        "plant: a basis that differs in one coefficient"
    );
    println!(
        "plant: a basis whose re-expansion differs in one coefficient: refused by same_rule"
    );
}

/// The four-W tree in the form "rows as written": each row one delta pairing x
/// one Lorentz column, from the exact rows `(2 s - t - u) L2 + (2 t - s - u)
/// L3` times `GC_9`; `two` is the factor written for the two `2`s (the plant
/// changes one).
fn as_written_four_w(model: &Value, two: &str) -> Value {
    with(model, |m| {
        let gc9 = coupling_mut(m, "GC_9").clone();
        let expr = gc9["expression"].as_str().unwrap().to_owned();
        for (name, factor) in [("GC_9_x2", "2"), ("GC_9_m1", "-1"), ("GC_9_x3", "3")] {
            let mut c = gc9.clone();
            c["name"] = json!(name);
            c["expression"] = json!(format!("({factor})*({expr})"));
            m["couplings"].as_array_mut().unwrap().push(c);
        }
        let first = if two == "3" { "GC_9_x3" } else { "GC_9_x2" };
        let s = "delta[W.A](leg(1),leg(2))*delta[W.A](leg(3),leg(4))";
        let t = "delta[W.A](leg(1),leg(3))*delta[W.A](leg(2),leg(4))";
        let u = "delta[W.A](leg(1),leg(4))*delta[W.A](leg(2),leg(3))";
        let rows = [
            (s, 0, first),
            (t, 0, "GC_9_m1"),
            (u, 0, "GC_9_m1"),
            (t, 1, "GC_9_x2"),
            (s, 1, "GC_9_m1"),
            (u, 1, "GC_9_m1"),
        ];
        let r = rule_mut(m, "S0_W_W_W_W");
        r["color_structures"] = json!(
            (0..6)
                .map(|k| format!("lab({})", 111 + k))
                .collect::<Vec<_>>()
        );
        r["couplings"] = json!(
            rows.iter()
                .map(|(_, col, c)| if *col == 0 {
                    json!([c, null])
                } else {
                    json!([null, c])
                })
                .collect::<Vec<_>>()
        );
        block_mut(m)["rules"]["S0_W_W_W_W"] = json!({"rank": 6, "rows": rows.iter().enumerate().map(|(k, (n, _, _))| json!({"label": 111 + k, "network": n})).collect::<Vec<_>>()});
    })
}

#[test]
fn over_complete_forms() {
    let exact = component_colour_declared();
    admitted("the four-gluon rule on two independent directions", &exact);
    let mut mjform = exact.clone();
    four_gluon_as_mj(&mut mjform);
    let r = refused(
        "plant: the four-gluon rule with MJ's three dependent colour rows",
        &mjform,
    );
    assert_eq!(r.kind, K::DependentDirections);
    assert!(r.context.contains("by value"), "{}", r.context);
    let novalues = with(&mjform, |m| {
        block_mut(m).as_object_mut().unwrap().remove("values");
    });
    let r = refused(
        "the same without values (one row on two columns)",
        &novalues,
    );
    assert_eq!(r.kind, K::OverCompleteShape);
}

// -------------------------------------------------------------- conjugation

#[test]
fn conjugation_structure_14_4() {
    let base = generations_model();
    let v = accepted("the leptons: the conjugate of yE_dag derived", &base);
    let adjoint = v
        .conjugations
        .iter()
        .find(|c| c.tensor == "yE_dag")
        .unwrap();
    assert_eq!(
        (
            adjoint.target.as_str(),
            adjoint.perm.as_slice(),
            &adjoint.factor,
            adjoint.declared
        ),
        ("yE", &[1usize, 0][..], &Qi::one(), false)
    );
    println!(
        "yE_dag's conjugate derived as ({}, {:?}, {})",
        adjoint.target, adjoint.perm, adjoint.factor
    );
    let declare = |m: &mut Value, factor: &str| {
        tensor_mut(m, "yE_dag")["conjugate"] =
            json!({"tensor": "yE", "perm": [1, 0], "factor": factor})
    };
    accepted(
        "the same relation declared",
        &with(&base, |m| declare(m, "1")),
    );
    type Case = (&'static str, Box<dyn Fn(&mut Value)>, K);
    let cases: Vec<Case> = vec![
        (
            "a target that does not exist",
            Box::new(|m| tensor_mut(m, "yE")["conjugate"]["tensor"] = json!("Nope")),
            K::ConjugateTarget,
        ),
        (
            "a perm that is not a bijection",
            Box::new(|m| tensor_mut(m, "TG")["conjugate"]["perm"] = json!([0, 0, 1])),
            K::ConjugatePerm,
        ),
        (
            "a perm of the wrong length",
            Box::new(|m| tensor_mut(m, "TG")["conjugate"]["perm"] = json!([0, 1])),
            K::ConjugatePerm,
        ),
        (
            "a slot that is not the dual",
            Box::new(|m| tensor_mut(m, "TG")["conjugate"]["perm"] = json!([0, 1, 2])),
            K::ConjugateSlot,
        ),
        (
            "two declarations that do not name each other",
            Box::new(|m| {
                let mut y2 = tensor_mut(m, "yE").clone();
                y2["name"] = json!("yE2");
                block_mut(m)["tensors"].as_array_mut().unwrap().push(y2);
            }),
            K::ConjugateNotReciprocal,
        ),
        (
            "yE_dag's conjugate declared with the factor -1",
            Box::new(move |m| declare(m, "-1")),
            K::ConjugateNotReciprocal,
        ),
        (
            "TG its own conjugate with factor 2",
            Box::new(|m| tensor_mut(m, "TG")["conjugate"]["factor"] = json!("2")),
            K::ConjugateSelf,
        ),
    ];
    for (what, f, kind) in cases {
        let m = with(&base, |m| f(m));
        assert_eq!(
            refused(&format!("plant: {what}"), &m).kind,
            kind,
            "{what}"
        );
    }
}

// ---------------------------------------------------------------- operators

fn with_operators(m: &Value, delta1: Value) -> Value {
    with(
        m,
        |m| block_mut(m)["operators"] = json!({"S0": {"ghost_number": 0, "grassmann": "even", "mass_dimension": 4}, "Delta1": delta1}),
    )
}

#[test]
fn operators_14_5() {
    let base = fixture(COLOUR_SECTOR);
    let ok = with_operators(
        &base,
        json!({"ghost_number": 1, "grassmann": "odd", "mass_dimension": 5}),
    );
    accepted(
        "the colour sector with operators (S0: 0, even, 4; Delta1: 1, odd, 5)",
        &ok,
    );
    let m = with_operators(
        &base,
        json!({"ghost_number": 0, "grassmann": "even", "mass_dimension": 4}),
    );
    assert_eq!(
        refused("plant: Delta1 declared as an action term", &m).kind,
        K::OperatorGhostNumber
    );
    let m = with(&ok, |m| tensor_mut(m, "TG")["mass_dimension"] = json!(1));
    let r = refused("plant: TG of mass dimension 1", &m);
    assert_eq!(r.kind, K::OperatorMassDimension);
    assert!(r.context.contains("rule S0_G_U_Ubar"), "{}", r.context);
    // a tensor with a dimension: the matrix of the operator of dimension five
    let leptons = with_operators(
        &generations_model(),
        json!({"ghost_number": 1, "grassmann": "odd", "mass_dimension": 5}),
    );
    accepted("cLL of mass dimension -1", &leptons);
    let m = with(&leptons, |m| {
        tensor_mut(m, "cLL")["mass_dimension"] = json!(0)
    });
    let r = refused("plant: cLL of mass dimension 0", &m);
    assert_eq!(r.kind, K::OperatorMassDimension);
    assert!(r.context.contains("rule S0_L_L_H_H"), "{}", r.context);
    let m = with(&ok, |m| {
        block_mut(m)["operators"]["Delta1"]["grassmann"] = json!("even");
    });
    assert_eq!(
        refused("Delta1 of even parity", &m).kind,
        K::OperatorParity
    );
    let m =
        with(
            &ok,
            |m| {
                block_mut(m)["operators"]["S9"] =
                    json!({"ghost_number": 0, "grassmann": "even", "mass_dimension": 4})
            },
        );
    assert_eq!(
        refused("an operator format 2 does not have", &m).kind,
        K::UnknownOperator
    );
}

// ---------------------------------------------------------- gradings, groups

#[test]
fn grading_conservation_14_36_a() {
    let leptons = generations_model();
    accepted("lepton number conserved modulo 2", &leptons);
    // two lepton doublets and no antilepton: the sum of the charges is 2
    for modulus in [Value::Null, json!(3)] {
        let m = with(&leptons, |m| {
            grading_mut(m, "lepton")["modulus"] = modulus.clone()
        });
        let r = refused(&format!("lepton number, modulus {modulus}"), &m);
        assert_eq!(r.kind, K::GradingConservation);
        assert!(
            r.context.contains("rule S0_L_L_H_H") && r.context.contains("lepton"),
            "{}",
            r.context
        );
    }
    let m = with(&multiplet_model(false), |m| {
        block_mut(m)["gradings"][0]["charges"]["H"] = json!("1/3")
    });
    let r = refused("one hypercharge changed", &m);
    assert_eq!(r.kind, K::GradingConservation);
    assert!(
        r.context.contains("rule S0_Q_U~_H"),
        "the first rule that holds H: {}",
        r.context
    );
    let m = with(&leptons, |m| {
        grading_mut(m, "lepton")["modulus"] = json!(-2)
    });
    assert_eq!(refused("a grading modulus -2", &m).kind, K::GradingModulus);
    let m = with(&leptons, |m| {
        grading_mut(m, "lepton")["charges"]["L"] = json!("1/2")
    });
    assert_eq!(
        refused("a fractional charge with a modulus", &m).kind,
        K::GradingCharge
    );
}

#[test]
fn groups_and_a_cross_group_product() {
    let base = multiplet_model(false);
    let v = admitted("a cross-group product", &base);
    let cross = with(&base, |m| {
        block_mut(m)["rules"]["S0_W_Q_Q~"]["rows"][0]["network"] = json!(
            "(1/2*TW(leg(1),leg(3),leg(2)) + 1/2*TW(leg(1),leg(3),leg(2)))*(delta[G.F](leg(2),leg(3)))"
        );
    });
    let vc = admitted("a cross-group sum, expanded", &cross);
    assert_eq!(
        vc.block.as_ref().unwrap().rules["S0_W_Q_Q~"].rows[0].network,
        v.block.as_ref().unwrap().rules["S0_W_Q_Q~"].rows[0].network
    );
    let sg = v.space_group("G.Fbar").unwrap();
    println!(
        "space G.Fbar: group {}, label {}, rep {:?}",
        sg.group, sg.label, sg.rep
    );
    assert_eq!(sg.label, "Fbar");
    let m = with(&base, |m| {
        block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "X2", "slots": ["W.A", "G.A"]}))
    });
    assert_eq!(
        refused("a tensor with slots in two groups", &m).kind,
        K::TensorInTwoGroups
    );
    let sw = Switches {
        off: BTreeSet::from(["groups"]),
        ..Switches::default()
    };
    let m = with(&m, |m| {
        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] = json!(
            "epsA(leg(1),leg(2),sum(1))*X2(leg(3),sum(2))*fG(sum(2),sum(3),sum(4))*fG(sum(3),sum(4),sum(5))*delta[W.A](sum(5),sum(1))"
        );
    });
    let r = check_with(&m, Level::Schema, &sw).expect_err("P10");
    println!(
        "one group per factor (the group check switched off): refused [{}] {}",
        r.name(),
        r.context
    );
    assert!(
        matches!(r.kind, K::GroupSplit | K::SummedLabelNotDual),
        "{}",
        r.name()
    );
    let m = with(&base, |m| {
        let s = block_mut(m)["index_spaces"].as_array_mut().unwrap();
        s.push(json!({"name": "Fl", "dim": 3, "dual": "self"}));
    });
    assert_eq!(
        refused("a space in no group of a model that declares groups", &m).kind,
        K::SpaceOutsideGroups
    );
    let m = with(&base, |m| block_mut(m)["groups"][1]["n"] = json!(3));
    assert_eq!(
        refused("SU(3) on spaces of dimension 3 and 2", &m).kind,
        K::GroupDimension
    );
    let m = with(&base, |m| block_mut(m)["groups"][0]["kind"] = json!("SO"));
    let r = feynkit_renorm::index_model::IndexModel::read(block(&m)).unwrap_err();
    assert_eq!(r.kind, K::GroupKind);
}

#[test]
fn builtin_names_are_closed() {
    let m = with(&multiplet_model(false), |m| {
        block_mut(m)["values"]["sm_one_family"]["fG"] = json!({"builtin": "levi_bad"})
    });
    assert_eq!(
        refused("a builtin outside the closed list", &m).kind,
        K::UnknownBuiltin
    );
}

// --------------------------------------------------------- the mutation table

/// One mutant per check family: with the family switched off the plant of
/// that family is NOT refused by its name, so the test that asserts the
/// refusal fails (the mutant is caught).
#[test]
fn mutation_table() {
    let colour = fixture(COLOUR_SECTOR);
    let mult = multiplet_model(false);
    let ins = free_coefficients_model();
    type Plant = Box<dyn Fn() -> Value>;
    let rows: Vec<(&str, Plant, K)> = vec![
        (
            "spaces_dual",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        let s = block_mut(m)["index_spaces"]
                            .as_array_mut()
                            .unwrap()
                            .iter_mut()
                            .find(|s| s["name"] == "W.Fbar")
                            .unwrap();
                        s["dual"] = json!("W.A");
                    })
                }
            }),
            K::DualNotReciprocal,
        ),
        (
            "groups",
            Box::new({
                let m = multiplet_model(true);
                move || with(&m, |m| block_mut(m)["groups"][0]["spaces"] = json!({}))
            }),
            K::NativeGroupSpaces,
        ),
        (
            "gradings",
            Box::new({
                let m = mult.clone();
                move || with(&m, |m| grading_mut(m, "Y")["charges"]["Q~"] = json!("1/6"))
            }),
            K::PartnerCharge,
        ),
        (
            "tensors_symmetry",
            Box::new({
                let m = colour.clone();
                move || with(&m, |m| tensor_mut(m, "fG")["symmetric"] = json!([[0, 1]]))
            }),
            K::SymmetryOverlap,
        ),
        (
            "conjugate_dual_slot",
            Box::new({
                let m = colour.clone();
                move || {
                    with(&m, |m| {
                        tensor_mut(m, "TG")["conjugate"]["perm"] = json!([0, 1, 2]);
                    })
                }
            }),
            K::ConjugateSlot,
        ),
        (
            "conjugate_reciprocal",
            Box::new(|| {
                with(&generations_model(), |m| {
                    tensor_mut(m, "yE_dag")["conjugate"] =
                        json!({"tensor": "yE", "perm": [1, 0], "factor": "-1"})
                })
            }),
            K::ConjugateNotReciprocal,
        ),
        (
            "particles_coverage",
            Box::new({
                let m = colour.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["particles"]
                            .as_object_mut()
                            .unwrap()
                            .remove("G");
                    })
                }
            }),
            K::ParticleUncovered,
        ),
        (
            "particles_partner",
            Box::new({
                let m = colour.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["particles"]["U~"] =
                            json!({"slots": ["G.F"], "chirality": "R"})
                    })
                }
            }),
            K::PartnerSlots,
        ),
        (
            "sources",
            Box::new({
                let m = colour.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["particles"]["src_Ubar"]["slots"] = json!(["G.Fbar"])
                    })
                }
            }),
            K::SourceSlots,
        ),
        (
            "rules_coverage",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]
                            .as_object_mut()
                            .unwrap()
                            .remove("S0_W_W_W");
                    })
                }
            }),
            K::MissingRuleEntry,
        ),
        (
            "slot_space",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["S0_H_H_H~_H~"]["rows"][0]["network"] = json!(
                            "delta[W.F](leg(3),leg(1))*delta[W.F](leg(2),leg(4)) + delta[W.F](leg(1),leg(4))*delta[W.F](leg(2),leg(3))"
                        )
                    })
                }
            }),
            K::LegSlot,
        ),
        (
            "slot_use",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] =
                            json!("epsA(leg(1),leg(1),leg(3))")
                    })
                }
            }),
            K::SlotUse,
        ),
        (
            "summed_labels",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["S0_G_Q_Q~"]["rows"][0]["network"] =
                            json!("TG(leg(1),leg(3),sum(1))*delta[W.F](leg(2),sum(1))")
                    })
                }
            }),
            K::SummedLabelNotDual,
        ),
        (
            "labels",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["S0_W_W_W_W"]["rows"][0]["label"] = Value::Null
                    })
                }
            }),
            K::LabelRank,
        ),
        (
            "colour_structures",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        rule_mut(m, "S0_W_W_W_W")["color_structures"] =
                            json!(["lab(102)", "lab(101)"])
                    })
                }
            }),
            K::LabelRowMismatch,
        ),
        (
            "orders_check1",
            Box::new({
                let m = ins.clone();
                move || with(&m, |m| tensor_mut(m, "TW")["orders"] = json!([["GW", 2]]))
            }),
            K::PhysicalOrders,
        ),
        (
            "row_parameters",
            Box::new({
                let m = ins.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["deltaS1_W_W"]["rows"][0]["network"] =
                            json!("c1*TW(leg(1),sum(1),sum(2))*TW(leg(2),sum(2),sum(1))")
                    })
                }
            }),
            K::RowParameter,
        ),
        (
            "operators",
            Box::new({
                let m = colour.clone();
                move || {
                    with_operators(
                        &m,
                        json!({"ghost_number": 0, "grassmann": "even", "mass_dimension": 4}),
                    )
                }
            }),
            K::OperatorGhostNumber,
        ),
        (
            "native",
            Box::new(|| {
                with(&multiplet_model(true), |m| {
                    block_mut(m)["tensors"]
                        .as_array_mut()
                        .unwrap()
                        .push(json!({"name": "TGx", "slots": ["W.A"], "group": "G"}))
                })
            }),
            K::NativeTensor,
        ),
        (
            "lorentz",
            Box::new(|| {
                with(&fixture(COLOUR_SECTOR), |m| {
                    lorentz_mut(m, "L1")["structure"] =
                        json!("Fooo(idx(1,1),idx(1,2))*P(idx(1,3),2)");
                })
            }),
            K::LorentzHead,
        ),
        (
            "zero_row",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["rules"]["S0_W_W_W"]["rows"][0]["network"] =
                            json!("epsA(leg(1),leg(2),leg(3)) + epsA(leg(2),leg(1),leg(3))")
                    })
                }
            }),
            K::ZeroRow,
        ),
        (
            "grading_conservation",
            Box::new({
                let m = mult.clone();
                move || {
                    with(&m, |m| {
                        block_mut(m)["gradings"][0]["charges"]["H"] = json!("1/3")
                    })
                }
            }),
            K::GradingConservation,
        ),
        (
            "over_complete",
            Box::new(|| {
                let mut m = component_colour_declared();
                four_gluon_as_mj(&mut m);
                m
            }),
            K::DependentDirections,
        ),
    ];
    println!("| family switched off | plant | with the check | with the mutant |");
    for (family, plant, kind) in rows {
        let m = plant();
        let with_check = validate(&m).expect_err(family);
        assert_eq!(
            with_check.kind, kind,
            "{family}: the plant is refused by its check"
        );
        let sw = Switches {
            off: BTreeSet::from([family]),
            ..Switches::default()
        };
        let mutant = check_with(&m, Level::Schema, &sw);
        let shown = match &mutant {
            Ok(_) => "ACCEPTED".to_owned(),
            Err(r) => format!("refused [{}]", r.name()),
        };
        println!(
            "| {family} | {:?} | refused [{}] | {shown} |",
            kind,
            with_check.name()
        );
        assert!(
            mutant.as_ref().map_or_else(|r| r.kind != kind, |_| true),
            "{family}: the mutant still refuses by {kind:?}"
        );
    }
}

/// The test-only switch that skips format 2's parser cannot be reached from the entry points or the
/// CLI: both always run the parser.
#[test]
fn the_entry_points_and_the_cli_always_run_format_2s_parser() {
    let bad = with(&fixture(COLOUR_SECTOR), |m| {
        m["particles"][0]
            .as_object_mut()
            .unwrap()
            .remove("lepton_number");
    });
    assert_eq!(
        refused("validate: a particle without lepton_number", &bad).kind,
        K::Format2
    );
    assert_eq!(
        refused_run("admit_for_run: a particle without lepton_number", &bad).kind,
        K::Format2
    );
    let sw = Switches {
        skip_format2: true,
        ..Switches::default()
    };
    let _ = check_with(&bad, Level::Schema, &sw).expect("the switch skips the parser");
    let dir = std::env::temp_dir().join(format!("mu_index_cli_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("no_lepton_number.json");
    std::fs::write(&path, serde_json::to_vec(&bad).unwrap()).unwrap();
    let bin = env!("CARGO_BIN_EXE_feynkit-index-model");
    for level in ["schema", "run"] {
        let out = std::process::Command::new(bin)
            .args(["check", path.to_str().unwrap(), "--level", level])
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        println!(
            "CLI --level {level}: exit {:?}: {}",
            out.status.code(),
            err.trim()
        );
        assert_eq!(out.status.code(), Some(1));
        assert!(err.starts_with("REFUSE format2_parser"));
    }
    for flag in ["--skip-format2", "--skip_format2", "--switch"] {
        let out = std::process::Command::new(bin)
            .args(["check", path.to_str().unwrap(), "--level", "schema", flag])
            .output()
            .unwrap();
        println!("CLI {flag}: exit {:?}", out.status.code());
        assert_eq!(
            out.status.code(),
            Some(2),
            "{flag} is refused as a usage error"
        );
    }
    let out = std::process::Command::new(bin)
        .args(["check", path.to_str().unwrap()])
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2), "--level is required");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Bare integer Lorentz indices: the schema admits them (format 2's form, lowered by the
/// generator); a run refuses them by name.
#[test]
fn bare_integer_indices_schema_yes_run_no() {
    let m = with(&fixture(COLOUR_SECTOR), |m| {
        lorentz_mut(m, "L7")["structure"] = json!("Gamma(1,2,3)");
    });
    accepted("a bare-integer structure, schema", &m);
    let r = refused_run("a bare-integer structure, run", &m);
    assert_eq!(r.kind, K::NotRunnableIndex);
    assert!(r.context.contains("rule S0_G_U_Ubar"), "{}", r.context);
}

// ------------------------------------------------- the Levi-Civita vertex at the run level

/// Eight structures with `Epsilon` in the qualified form (the four-dimensional tensor, four barred slots), made for this
/// test from the format's convention, each with the number of vector legs of its rule.
const LISTED_EPSILON: [(&str, usize); 8] = [
    (
        "P(Bar(dummy(7)),3)*Epsilon(Bar(idx(1,2)),Bar(dummy(7)),Bar(idx(1,1)),Bar(idx(1,3)))",
        3,
    ),
    (
        "-P(Bar(dummy(3)),2)*Epsilon(Bar(idx(1,1)),Bar(idx(1,3)),Bar(dummy(3)),Bar(idx(1,2)))",
        3,
    ),
    (
        "Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))",
        4,
    ),
    (
        "P(Bar(dummy(5)),4)*Epsilon(Bar(idx(1,3)),Bar(idx(1,2)),Bar(dummy(5)),Bar(idx(1,1)))",
        4,
    ),
    (
        "P(Bar(dummy(2)),3)*P(Bar(dummy(4)),1)*Epsilon(Bar(idx(1,2)),Bar(dummy(4)),Bar(idx(1,3)),Bar(dummy(2)))",
        3,
    ),
    (
        "-P(Bar(dummy(6)),3)*P(Bar(dummy(1)),2)*Epsilon(Bar(idx(1,3)),Bar(dummy(6)),Bar(dummy(1)),Bar(idx(1,1)))",
        3,
    ),
    (
        "-P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(dummy(2)))",
        4,
    ),
    (
        "P(Bar(dummy(9)),1)*P(Bar(dummy(8)),2)*Epsilon(Bar(idx(1,1)),Bar(dummy(8)),Bar(dummy(9)),Bar(idx(1,2)))",
        3,
    ),
];

/// The spins of legs that are all vectors (format 2's `2s + 1 = 3`), the first `n` of them for a rule of `n` legs.
const VECTORS: [i64; 5] = [3; 5];

/// The qualified form of a Levi-Civita vertex at the level `run`: every listed structure is admitted with its
/// legs (alone, scaled and summed); every departure from the form is refused BY NAME with the condition it fails; a
/// run checks the structures of the rules AND the declarations no rule uses.
#[test]
fn levi_civita_vertices_at_the_run_level() {
    use feynkit_renorm::index_model::lorentz::{LorentzLevel, check_levi_civita, check_structure};
    for (s, legs) in LISTED_EPSILON {
        assert_eq!(
            check_levi_civita(s, "listed", Some(&VECTORS[..legs])),
            Ok(true),
            "{s}"
        );
        assert_eq!(
            check_structure(s, LorentzLevel::Run, "listed"),
            Ok(()),
            "{s}"
        );
        let sum = format!("2*({s})-1/3*({s})+({s})^1");
        assert_eq!(
            check_levi_civita(&sum, "sum", Some(&VECTORS[..legs])),
            Ok(true),
            "{sum}"
        );
    }
    // a structure without the head keeps its path (not parsed further by the Levi-Civita rule)
    assert_eq!(
        check_levi_civita("Metric(idx(1,1),idx(1,2))", "metric", Some(&VECTORS[..2])),
        Ok(false)
    );
    let one = LISTED_EPSILON[3].0; // P(Bar(dummy(5)),4)*Epsilon(Bar(idx(1,3)),Bar(idx(1,2)),Bar(dummy(5)),Bar(idx(1,1)))
    let four = LISTED_EPSILON[2].0; // Epsilon(Bar(idx(1,2)),Bar(idx(1,4)),Bar(idx(1,1)),Bar(idx(1,3)))
    // (what, structure, legs, refusal, a part of its context)
    let cases: Vec<(&str, String, Option<usize>, K, &str)> = vec![
        (
            "hatted index",
            one.replacen("Bar(idx(1,2))", "Hat(idx(1,2))", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "index 2 of Epsilon",
        ),
        (
            "full index",
            one.replacen("Bar(idx(1,2))", "idx(1,2)", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "index 2 of Epsilon",
        ),
        (
            "hatted dummy",
            one.replacen("Bar(dummy(5)),Bar(idx", "Hat(dummy(5)),Bar(idx", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "index 3 of Epsilon",
        ),
        (
            "bare integer",
            four.replacen("Bar(idx(1,4))", "Bar(4)", 1),
            Some(4),
            K::NotRunnableIndex,
            "bare integer",
        ),
        (
            "leg beyond the rule",
            four.to_owned(),
            Some(3),
            K::NotRunnableEpsilon,
            "leg in 1..=3",
        ),
        (
            "shift 0",
            one.replacen("idx(1,1)", "idx(0,1)", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "index 4 of Epsilon",
        ),
        (
            "leg 0",
            one.replacen("idx(1,1)", "idx(1,0)", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "index 4 of Epsilon",
        ),
        (
            "dummy 0",
            one.replace("dummy(5)", "dummy(0)"),
            Some(4),
            K::NotRunnableEpsilon,
            "index 3 of Epsilon",
        ),
        (
            "repeated label",
            one.replacen("Bar(idx(1,2))", "Bar(idx(1,1))", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "repeats idx(1,1)",
        ),
        (
            "dummy on a full slot",
            one.replacen("P(Bar(dummy(5)),4)", "P(dummy(5),4)", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "the dummy dummy(5)",
        ),
        (
            "dummy on a hatted slot",
            one.replacen("P(Bar(dummy(5)),4)", "P(Hat(dummy(5)),4)", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "the dummy dummy(5)",
        ),
        (
            "dummy not contracted",
            one.replacen("P(Bar(dummy(5)),4)*", "", 1),
            Some(4),
            K::NotRunnableEpsilon,
            "the dummy dummy(5)",
        ),
        (
            "dummy three times",
            format!("{one}*P(Bar(dummy(5)),3)"),
            Some(4),
            K::NotRunnableEpsilon,
            "the dummy dummy(5)",
        ),
        (
            "open index twice",
            format!("{one}*P(Bar(idx(1,1)),2)"),
            Some(4),
            K::NotRunnableEpsilon,
            "the open index idx(1,1)",
        ),
        (
            "a square",
            format!("({four})^2"),
            Some(4),
            K::NotRunnableEpsilon,
            "2 Levi-Civita tensors",
        ),
        (
            "a product",
            format!("({four})*({four})"),
            Some(4),
            K::NotRunnableEpsilon,
            "2 Levi-Civita tensors",
        ),
        (
            "a pair with a zero coefficient",
            format!("{four}+0*({four})^2"),
            Some(4),
            K::NotRunnableEpsilon,
            "2 Levi-Civita tensors",
        ),
        (
            "a denominator",
            format!("1/({four})"),
            Some(4),
            K::NotRunnableEpsilon,
            "denominator",
        ),
        (
            "an exponent",
            format!("2^({four})"),
            Some(4),
            K::NotRunnableEpsilon,
            "exponent",
        ),
        (
            "a fractional power",
            format!("({four})^(1/2)"),
            Some(4),
            K::NotRunnableEpsilon,
            "power",
        ),
        (
            "three indices",
            "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)))".to_owned(),
            Some(4),
            K::LorentzArity,
            "Epsilon with 3 arguments",
        ),
        (
            "five indices",
            "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)),Bar(idx(1,5)))"
                .to_owned(),
            Some(5),
            K::LorentzArity,
            "Epsilon with 5 arguments",
        ),
    ];
    for (what, s, legs, kind, part) in &cases {
        let r = check_levi_civita(s, what, legs.map(|n| &VECTORS[..n])).expect_err(what);
        println!("{what}: refused [{}] {}", r.name(), r.context);
        assert_eq!(r.kind, *kind, "{what}: {s}: {}", r.context);
        assert!(r.context.contains(part), "{what}: {}", r.context);
        // the bound-free check of a structure refuses every case but the leg bound
        if *what != "leg beyond the rule" {
            assert_eq!(
                check_structure(s, LorentzLevel::Run, what)
                    .unwrap_err()
                    .kind,
                *kind,
                "{what}"
            );
        }
    }
    assert_eq!(check_structure(four, LorentzLevel::Run, "no bound"), Ok(()));

    // whole models: listed structures in rules of three and four legs
    let base = fixture(COLOUR_SECTOR);
    let m = with(&base, |m| {
        lorentz_mut(m, "L1")["structure"] = json!(LISTED_EPSILON[0].0);
        lorentz_mut(m, "L2")["structure"] = json!(LISTED_EPSILON[2].0);
    });
    accepted("two listed Epsilon structures, schema", &m);
    admitted("two listed Epsilon structures, run", &m);
    // a structure of four legs in a rule of three: the leg bound of the rule
    let m = with(&base, |m| {
        lorentz_mut(m, "L1")["structure"] = json!(LISTED_EPSILON[6].0);
    });
    let r = refused_run("a four-leg Epsilon in a three-leg rule", &m);
    assert_eq!(r.kind, K::NotRunnableEpsilon);
    assert!(
        r.context.contains("rule S0_G_G_G") && r.context.contains("leg in 1..=3"),
        "{}",
        r.context
    );
    // a declaration no rule uses: checked with the bound of its spins
    let declare = |structure: &str, spins: Value| {
        with(&base, |m| {
            m["lorentz_structures"].as_array_mut().unwrap().push(json!({
                "name": "L_EPS_UNUSED",
                "spins": spins,
                "structure": structure,
            }));
        })
    };
    admitted(
        "a qualified unused declaration",
        &declare(LISTED_EPSILON[2].0, json!([3, 3, 3, 3])),
    );
    // a hatted index: refused by format 2's parser at the schema level, naming the declaration
    let r = refused(
        "an unused declaration with a hatted index",
        &declare(
            &four.replacen("Bar(idx(1,1))", "Hat(idx(1,1))", 1),
            json!([3, 3, 3, 3]),
        ),
    );
    assert_eq!(r.kind, K::Format2);
    assert!(
        r.context.contains("L_EPS_UNUSED") && r.context.contains("takes no hatted index"),
        "{}",
        r.context
    );
    for (what, m, part) in [
        (
            "an unused declaration beyond its spins",
            declare(four, json!([3, 3, 3])),
            "leg in 1..=3",
        ),
        (
            "an unused declaration with a pair",
            declare(&format!("({four})^2"), json!([3, 3, 3, 3])),
            "2 Levi-Civita tensors",
        ),
    ] {
        let r = refused_run(what, &m);
        assert_eq!(r.kind, K::NotRunnableEpsilon, "{what}");
        assert!(
            r.context
                .contains("Lorentz structure L_EPS_UNUSED (used by no rule)")
                && r.context.contains(part),
            "{what}: {}",
            r.context
        );
    }
}

/// A product term with `Epsilon` is admitted for a run only when EVERY reader of the vertex takes it (the generator's
/// four-dimensional and split lowering, the deciding reader `model_values`, `rules_min`, `dirac_basis`): its calls are
/// `Epsilon`, `P` with its leg, `Metric` between indices of one space, `Gamma`, `Gamma5`, `ProjM`, `ProjP` and
/// `Identity`; a momentum's leg is a leg of the rule; an open index is slot 1 of a leg that has it (a Lorentz index on
/// a vector leg, a spinor index on a fermion leg, by the spins of the rule's particles); a power of a call has an
/// exponent from 1 to 4, so that no zero power hides a form the run refuses. Every case is a whole model that format
/// 2's parser accepts (`validate`), so the run admission is the guard: refused by name (`not_runnable_epsilon`) naming
/// the condition and the rule. The controls in the same rules are admitted. Every outcome is collected before the test
/// fails.
#[test]
fn levi_civita_terms_that_every_reader_takes() {
    use feynkit_renorm::index_model::admit_for_run;
    let colour = fixture(COLOUR_SECTOR);
    let higgs = port_with(&["S0_W_H_Hbar"]);
    let eps3 = "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(dummy(1)))";
    let four = "Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(idx(1,3)),Bar(idx(1,4)))";
    let three_momenta = "P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)*P(Bar(dummy(3)),3)";
    let all_dummies = "Epsilon(Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)),Bar(dummy(4)))";
    // (what, Lorentz structure, its rule, text, None = admitted / Some(a part of the refusal))
    let cases: Vec<(&str, &str, &str, String, Option<&str>)> = vec![
        // controls
        ("a barred momentum partner", "L1", "S0_G_G_G", format!("-P(Bar(dummy(1)),2)*{eps3}"), None),
        (
            "a barred metric partner",
            "L2",
            "S0_G_G_G_G",
            format!("Metric(Bar(dummy(1)),Bar(idx(1,4)))*{eps3}"),
            None,
        ),
        ("a first power", "L2", "S0_G_G_G_G", format!("({four})^1"), None),
        ("a number to the power zero", "L2", "S0_G_G_G_G", format!("2^0*{four}"), None),
        (
            "open indices of a vector and of a vector source",
            "L5",
            "S0_G_gh_G_src_G",
            "P(Bar(dummy(1)),2)*P(Bar(dummy(2)),3)*Epsilon(Bar(idx(1,1)),Bar(idx(1,3)),Bar(dummy(1)),Bar(dummy(2)))"
                .to_owned(),
            None,
        ),
        (
            "a barred gamma partner on the fermion legs",
            "L7",
            "S0_G_U_Ubar",
            "Epsilon(Bar(idx(1,1)),Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)))*P(Bar(dummy(1)),2)*P(Bar(dummy(2)),3)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))"
                .to_owned(),
            None,
        ),
        // A zero power hides a form the run refuses
        (
            "a hatted tensor to the power 0",
            "L2",
            "S0_G_G_G_G",
            format!("{}^0", four.replacen("Bar(idx(1,1))", "Hat(idx(1,1))", 1)),
            Some("from 1 to 4"),
        ),
        ("a squared tensor to the power 0", "L2", "S0_G_G_G_G", format!("(({four})^2)^0"), Some("from 1 to 4")),
        (
            "a full tensor to the power 0",
            "L2",
            "S0_G_G_G_G",
            "Epsilon(idx(1,1),idx(1,2),idx(1,3),idx(1,4))^0".to_owned(),
            Some("from 1 to 4"),
        ),
        // A momentum without its leg, or of a leg the rule does not have
        ("P without its leg", "L1", "S0_G_G_G", format!("-P(Bar(dummy(1)))*{eps3}"), Some("P without its leg")),
        ("P of leg 0", "L1", "S0_G_G_G", format!("-P(Bar(dummy(1)),0)*{eps3}"), Some("P of leg 0")),
        ("P of leg 4 in a three-leg rule", "L1", "S0_G_G_G", format!("-P(Bar(dummy(1)),4)*{eps3}"), Some("P of leg 4")),
        ("P of leg 99", "L1", "S0_G_G_G", format!("-P(Bar(dummy(1)),99)*{eps3}"), Some("P of leg 99")),
        // A metric between two spaces; IdentityL
        (
            "a metric from the barred dummy to a full index",
            "L2",
            "S0_G_G_G_G",
            format!("Metric(Bar(dummy(1)),idx(1,4))*{eps3}"),
            Some("a metric between"),
        ),
        (
            "a metric from the barred dummy to a hatted index",
            "L2",
            "S0_G_G_G_G",
            format!("Metric(Bar(dummy(1)),Hat(idx(1,4)))*{eps3}"),
            Some("a metric between"),
        ),
        (
            "IdentityL as the partner",
            "L2",
            "S0_G_G_G_G",
            format!("IdentityL(Bar(dummy(1)),Bar(idx(1,4)))*{eps3}"),
            Some("IdentityL in a product term with Epsilon"),
        ),
        // An open index on a leg without that slot, or another slot of a vector leg
        (
            "an open Lorentz index of a ghost leg",
            "L4",
            "S0_G_gh_G_gh_Gbar",
            "P(Bar(dummy(1)),3)*P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(dummy(1)),Bar(dummy(2)))"
                .to_owned(),
            Some("not a vector"),
        ),
        (
            "an open Lorentz index of a scalar leg",
            "L15",
            "S0_W_H_Hbar",
            "P(Bar(dummy(1)),3)*P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(dummy(1)),Bar(dummy(2)))"
                .to_owned(),
            Some("not a vector"),
        ),
        (
            "an open Lorentz index of a fermion leg",
            "L7",
            "S0_G_U_Ubar",
            "P(Bar(dummy(1)),3)*P(Bar(dummy(2)),1)*Epsilon(Bar(idx(1,1)),Bar(idx(1,2)),Bar(dummy(1)),Bar(dummy(2)))"
                .to_owned(),
            Some("not a vector"),
        ),
        ("slot 2 of a vector leg", "L2", "S0_G_G_G_G", four.replacen("idx(1,1)", "idx(2,1)", 1), Some("index 1 of Epsilon")),
        // a head or an index another reader does not take
        (
            "PSlash beside the tensor",
            "L7",
            "S0_G_U_Ubar",
            format!("{all_dummies}*{three_momenta}*P(Bar(dummy(4)),1)*PSlash(idx(1,3),idx(1,2),2)"),
            Some("PSlash in a product term with Epsilon"),
        ),
        (
            "a spinor index of a vector leg",
            "L7",
            "S0_G_U_Ubar",
            format!("{all_dummies}*{three_momenta}*Gamma(Bar(dummy(4)),idx(1,1),idx(1,3))"),
            Some("not a fermion"),
        ),
    ];
    let mut bad = Vec::new();
    for (what, l, rule, text, want) in &cases {
        let base = if *rule == "S0_W_H_Hbar" {
            &higgs
        } else {
            &colour
        };
        let m = with(base, |m| {
            lorentz_mut(m, l)["structure"] = json!(text);
        });
        if let Err(r) = validate(&m) {
            bad.push(format!(
                "{what}: format 2 / the schema refused [{}] {}",
                r.name(),
                r.context
            ));
            continue;
        }
        match (admit_for_run(&m), want) {
            (Ok(_), None) => println!("{what}: admitted"),
            (Ok(_), Some(part)) => bad.push(format!(
                "{what}: ADMITTED for a run ({text}); expected a refusal naming {part:?}"
            )),
            (Err(r), None) => bad.push(format!("{what}: refused [{}] {}", r.name(), r.context)),
            (Err(r), Some(part)) => {
                println!("{what}: refused [{}] {}", r.name(), r.context);
                if r.kind != K::NotRunnableEpsilon
                    || !r.context.contains(part)
                    || !r
                        .context
                        .contains(&format!("rule {rule}, Lorentz structure {l}"))
                {
                    bad.push(format!(
                        "{what}: refused otherwise [{}] {}",
                        r.name(),
                        r.context
                    ));
                }
            }
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {} cases: {bad:#?}",
        bad.len(),
        cases.len()
    );
}
