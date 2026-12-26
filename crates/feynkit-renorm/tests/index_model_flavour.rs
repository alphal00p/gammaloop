//! The group kind `flavour` of the index-model block: the five generation spaces of the N_g model (`gen.Q`,
//! `gen.U`, `gen.D`, `gen.L`, `gen.E`, duals `...bar`, dimension `"N_g"`) in ONE group, the Yukawa matrices
//! as tensors across its spaces, no component copy per generation. Every refusal is asserted by NAME on a
//! model that differs from the accepted one by exactly the planted defect.

mod index_model_support;

use feynkit_renorm::index_model::{IndexModel, RefusalKind as K};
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

fn fl_mut(m: &mut Value) -> &mut Value {
    block_mut(m)["groups"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|g| g["name"] == "Fl")
        .unwrap()
}

fn times(m: &mut Value, rule: &str, factor: &str) {
    for row in block_mut(m)["rules"][rule]["rows"].as_array_mut().unwrap() {
        let net = row["network"].as_str().unwrap().to_owned();
        row["network"] = json!(format!("({net})*{factor}"));
    }
}

/// The test multiplet model (declared colour) with the five generation spaces in one `flavour` group `Fl`, the
/// six Yukawa tensors (`y_x` on `(row = barred leg, column = unbarred leg)`, its adjoint `y_x_dag` the
/// conjugate, no tables), the generation slot LAST on `Q` and `U`, and every quark row times its generation
/// tensor: `delta[gen.Q]` on a `Q Q~` pair, `y_u_dag` on the `Q U~` pair of `S0_Q_U~_H`.
fn flavour_model() -> Value {
    with(&multiplet_model(false), |m| {
        let b = block_mut(m);
        let mut labels = serde_json::Map::new();
        for f in ["Q", "U", "D", "L", "E"] {
            b["index_spaces"].as_array_mut().unwrap().extend([
                json!({"name": format!("gen.{f}"), "dim": "N_g", "dual": format!("gen.{f}bar")}),
                json!({"name": format!("gen.{f}bar"), "dim": "N_g", "dual": format!("gen.{f}")}),
            ]);
            labels.insert(f.into(), json!(format!("gen.{f}")));
            labels.insert(format!("{f}bar"), json!(format!("gen.{f}bar")));
        }
        b["groups"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "Fl", "kind": "flavour", "spaces": labels}));
        for (y, row, col) in [("y_u", "Q", "U"), ("y_d", "Q", "D"), ("y_e", "L", "E")] {
            b["tensors"].as_array_mut().unwrap().extend([
                json!({"name": y, "slots": [format!("gen.{row}bar"), format!("gen.{col}")],
                       "conjugate": {"tensor": format!("{y}_dag"), "perm": [1, 0], "factor": "1"}, "group": "Fl"}),
                json!({"name": format!("{y}_dag"), "slots": [format!("gen.{col}bar"), format!("gen.{row}")], "group": "Fl"}),
            ]);
        }
        for (p, s) in [("Q", "gen.Q"), ("U", "gen.U")] {
            b["particles"][p]["slots"]
                .as_array_mut()
                .unwrap()
                .push(json!(s));
        }
        for rule in ["S0_W_Q_Q~", "Delta1_gh_W_Q_Q~", "S0_G_Q_Q~"] {
            times(m, rule, "delta[gen.Q](leg(2),leg(3))");
        }
        times(m, "S0_Q_U~_H", "y_u_dag(leg(2),leg(1))");
    })
}

#[test]
fn five_generation_spaces_in_one_flavour_group_are_accepted() {
    let m = flavour_model();
    accepted("five generation spaces, one flavour group", &m);
    let v = admitted("five generation spaces, one flavour group", &m);
    let sg = v.space_group("gen.Ubar").expect("gen.Ubar has a group");
    println!(
        "space gen.Ubar: group {}, label {}, factor {:?}, rep {:?}",
        sg.group, sg.label, sg.factor, sg.rep
    );
    assert_eq!(
        (sg.group.as_str(), sg.label.as_str()),
        ("Fl", "Ubar"),
        "the flavour group and the field label"
    );
    assert!(
        sg.factor.is_none() && sg.rep.is_none(),
        "a flavour space is no gauge representation"
    );
    // the reader and the writer keep the kind
    let read = IndexModel::read(block(&m)).expect("the block reads");
    let written = read.write();
    let fl = written["groups"]
        .as_array()
        .unwrap()
        .iter()
        .find(|g| g["name"] == "Fl")
        .expect("Fl written");
    assert_eq!(fl["kind"], json!("flavour"));
    assert_eq!(
        IndexModel::read(&written).expect("the written block reads"),
        read
    );
}

#[test]
fn a_yukawa_tensor_on_the_wrong_field_is_refused() {
    let base = flavour_model();
    // only y_u's column on gen.D: its conjugate y_u_dag (gen.Ubar, gen.Q) is no longer its adjoint
    let m = with(&base, |m| {
        tensor_mut(m, "y_u")["slots"] = json!(["gen.Qbar", "gen.D"])
    });
    assert_eq!(
        refused("y_u with a slot on gen.D", &m).kind,
        K::ConjugateSlot
    );
    // y_u and its adjoint both moved to gen.D: the vertex Q U~ H has no leg in gen.Dbar
    let m = with(&base, |m| {
        tensor_mut(m, "y_u")["slots"] = json!(["gen.Qbar", "gen.D"]);
        tensor_mut(m, "y_u_dag")["slots"] = json!(["gen.Dbar", "gen.Q"]);
    });
    let r = refused("y_u and y_u_dag on gen.D, the row on the U~ leg", &m);
    assert!(
        r.context.contains("S0_Q_U~_H"),
        "the refusal names the rule: {}",
        r.context
    );
    assert_eq!(r.kind, K::LegSlot);
}

#[test]
fn a_flavour_space_whose_dual_is_not_its_pair_is_refused() {
    let base = flavour_model();
    // the pairs Q and U cross: gen.Q's pair is gen.Ubar, whose dual is gen.U
    let m = with(&base, |m| {
        let s = &mut fl_mut(m)["spaces"];
        s["Qbar"] = json!("gen.Ubar");
        s["Ubar"] = json!("gen.Qbar");
    });
    assert_eq!(
        refused("a flavour space whose dual is not its pair", &m).kind,
        K::FlavourPair
    );
    // a pair of one space
    let m = with(&base, |m| {
        block_mut(m)["index_spaces"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "gen.N", "dim": "N_g", "dual": "self"}));
        let s = &mut fl_mut(m)["spaces"];
        s["N"] = json!("gen.N");
        s["Nbar"] = json!("gen.N");
    });
    assert_eq!(
        refused("a flavour pair of one self-dual space", &m).kind,
        K::FlavourPair
    );
    // the dual of a flavour space is checked as for every space
    let m = with(&base, |m| {
        let s = block_mut(m)["index_spaces"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .find(|s| s["name"] == "gen.Ebar")
            .unwrap();
        s["dim"] = json!(3);
    });
    assert_eq!(
        refused("gen.E of dimension N_g, its dual 3", &m).kind,
        K::DualDimension
    );
}

#[test]
fn a_tensor_mixing_a_flavour_and_a_gauge_space_is_refused() {
    let m = with(&flavour_model(), |m| {
        block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "X", "slots": ["gen.Q", "G.F"]}));
    });
    assert_eq!(
        refused("a tensor on gen.Q and G.F", &m).kind,
        K::TensorInTwoGroups
    );
    let m = with(&flavour_model(), |m| {
        block_mut(m)["tensors"]
            .as_array_mut()
            .unwrap()
            .push(json!({"name": "X", "slots": ["gen.Q", "G.F"], "group": "Fl"}));
    });
    assert_eq!(
        refused("a tensor of group Fl on gen.Q and G.F", &m).kind,
        K::TensorGroup
    );
}

#[test]
fn a_flavour_space_in_two_groups_is_refused() {
    let m = with(&flavour_model(), |m| {
        block_mut(m)["groups"].as_array_mut().unwrap().push(
            json!({"name": "Fl2", "kind": "flavour", "spaces": {"Q": "gen.Q", "Qbar": "gen.Qbar"}}),
        );
    });
    assert_eq!(
        refused("gen.Q in the flavour groups Fl and Fl2", &m).kind,
        K::SpaceInTwoGroups
    );
    let m = with(&flavour_model(), |m| {
        block_mut(m)["groups"].as_array_mut().unwrap().push(
            json!({"name": "X", "kind": "explicit", "spaces": {"F": "gen.L", "Fbar": "gen.Lbar"}}),
        );
    });
    assert_eq!(
        refused("gen.L in the flavour group Fl and an explicit group", &m).kind,
        K::SpaceInTwoGroups
    );
}

/// A planted defect of the flavour group (applied to the group `Fl`).
type Plant = Box<dyn Fn(&mut Value)>;

#[test]
fn the_shape_of_a_flavour_group_is_checked() {
    let base = flavour_model();
    let contexts = [
        "has no n",
        "has no heads",
        "label E without its pair Ebar",
        "label Ebar without its pair E",
        "space label F (",
        "space label Ebarbar (",
        "space gen.X is not declared",
    ];
    let cases: Vec<(&str, Plant, K)> = vec![
        (
            "a flavour group with n",
            Box::new(|g: &mut Value| g["n"] = json!(3)),
            K::GroupN,
        ),
        (
            "a flavour group with heads",
            Box::new(|g: &mut Value| g["heads"] = json!({"generator": "y_u"})),
            K::GroupHead,
        ),
        (
            "a label without its pair",
            Box::new(|g: &mut Value| {
                g["spaces"].as_object_mut().unwrap().remove("Ebar");
            }),
            K::GroupSpaceLabel,
        ),
        (
            "a barred label without its stem",
            Box::new(|g: &mut Value| {
                g["spaces"].as_object_mut().unwrap().remove("E");
            }),
            K::GroupSpaceLabel,
        ),
        (
            "the gauge labels F, Fbar in a flavour group",
            Box::new(|g: &mut Value| {
                let s = g["spaces"].as_object_mut().unwrap();
                let (e, eb) = (s.remove("E").unwrap(), s.remove("Ebar").unwrap());
                s.insert("F".into(), e);
                s.insert("Fbar".into(), eb);
            }),
            K::GroupSpaceLabel,
        ),
        (
            "a label Xbarbar",
            Box::new(|g: &mut Value| g["spaces"]["Ebarbar"] = json!("gen.Ebar")),
            K::GroupSpaceLabel,
        ),
        (
            "an undeclared space",
            Box::new(|g: &mut Value| g["spaces"]["E"] = json!("gen.X")),
            K::UnknownSpace,
        ),
    ];
    assert_eq!(cases.len(), contexts.len());
    for ((what, plant, want), context) in cases.into_iter().zip(contexts) {
        let mut m = base.clone();
        plant(fl_mut(&mut m));
        let r = refused(what, &m);
        assert_eq!(r.kind, want, "{what}: {}", r.context);
        assert!(
            r.context.contains(context),
            "{what}: the check that fires: {}",
            r.context
        );
        assert!(
            r.context.contains("group Fl"),
            "{what}: the refusal is the flavour group's: {}",
            r.context
        );
    }
}
