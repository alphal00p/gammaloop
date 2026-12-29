//! The propagator of a line in the model file against the denominator that the mass of its particle asks for
//! ([`unsupported_propagator`]), and that every entry into the forest under the BMHV scheme asks for it.

use eyre::{Result, eyre};
use serde_json::Value;
use symbolica::atom::{Atom, AtomCore};

use super::{
    BmhvDirectSettings, BmhvSchemeSettings, DirectOption, LorentzError, UvLorentzScheme, unsupported_propagator,
};
use crate::{
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    processes::AmplitudeGraph,
    uv::{
        ApproximationType, RenormalizationPrescriptionSettings, UVOrchestrator, UVgenerationSettings,
        evaluation::{ForestRequest, evaluate_forest},
        settings::VakintSettings,
    },
};

const TOY: &str = include_str!("../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json");
const CHIRAL_QED: &str = include_str!("../../tests/resources/uv_bmhv/chiral_qed/chiral_qed_model.json");
/// Two inner lines of the particle `M`, edges 4 and 5.
const MASSIVE: &str = include_str!("../../tests/resources/uv_bmhv/records/graph_a_massive_child.dot");
/// The self-energy of the fermion at one loop; the photon is edge 3, between the half-edges 4 and 5.
const SELF_ENERGY: &str = include_str!("../../tests/resources/uv_bmhv/chiral_qed/sigma1.dot");

fn entry<'a>(model: &'a mut Value, list: &str, key: &str, name: &str) -> &'a mut Value {
    let entries = model[list].as_array_mut().expect(list);
    entries.iter_mut().find(|entry| entry[key] == name).expect(name)
}

fn changed(text: &str, change: impl FnOnce(&mut Value)) -> Result<Model> {
    let mut model: Value = serde_json::from_str(text)?;
    change(&mut model);
    Model::from_json(&model.to_string()).map_err(|error| eyre!("{error:?}"))
}

/// The toy with `denominator` for the particle `name`.
fn toy(name: &str, denominator: &str) -> Result<Model> {
    changed(TOY, |model| entry(model, "propagators", "particle", name)["denominator"] = denominator.into())
}

fn without_propagators(names: &[&str]) -> Result<Model> {
    changed(TOY, |model| {
        let entries = model["propagators"].as_array_mut().unwrap();
        entries.retain(|entry| !names.iter().any(|name| entry["particle"] == *name));
    })
}

fn line_of(name: &str, model: &Model) -> Result<(), LorentzError> {
    unsupported_propagator("edge 4".into(), model.particle(name).expect(name), model)
}

/// What the file has and what the mass asks for, of the refusal.
fn refused(name: &str, model: &Model) -> (String, String) {
    match line_of(name, model) {
        Err(LorentzError::UnsupportedPropagator { site, particle, found, required }) => {
            assert_eq!((site.as_str(), particle.as_str()), ("edge 4", name));
            (found, required)
        }
        other => panic!("{name}: {other:?}"),
    }
}

/// A mass parameter with the name of the momentum is refused, whatever factor stands before the denominator: `P(1)^2`
/// and the square of the parameter `P` would be one square, and a factor two would cancel with both.
#[test]
fn a_mass_with_the_name_of_the_momentum_is_refused() -> Result<()> {
    test_initialise()?;
    for denominator in ["2*(P(1)^2-Mass(id)^2)", "P(1)^2-Mass(id)^2", "2*P(1)^2-2*P^2"] {
        let model = changed(TOY, |model| {
            entry(model, "parameters", "name", "MM")["name"] = "P".into();
            entry(model, "particles", "name", "M")["mass"] = "P".into();
            entry(model, "propagators", "particle", "M")["denominator"] = denominator.into();
        })?;
        let (found, _) = refused("M", &model);
        assert!(found.contains("a parameter with the name P of the momentum"), "{denominator}: {found}");
    }
    Ok(())
}

/// The denominator of the particle's mass passes in every spelling, with an index or without one and with the width
/// beside it, and so does the squared mass that a particle declares. Another power, another mass, a mass that only the
/// file has or only the particle has, another sign, a factor, a momentum of another name, and a momentum whose indices
/// are not contracted, that stands for another line, or whose argument is no index are refused.
#[test]
fn only_the_denominator_of_the_particles_mass_passes() -> Result<()> {
    test_initialise()?;
    for denominator in [
        "(P(idx(1,1)))^2-MM^2",
        "P^2-MM^2",
        "P(1)*P(1)-MM^2",
        "P(idx(1,2))*P(idx(1,2))-MM^2",
        "P(dummy(1),idx(1,1))^2-MM^2",
        "P('mu',id)*P('mu',id)-Mass(id)*Mass(id)",
        "-(MM-P(1))*(MM+P(1))",
    ] {
        assert_eq!(line_of("M", &toy("M", denominator)?), Ok(()), "{denominator}");
    }
    for denominator in [
        "((P(idx(1,1)))^2)^2",
        "((P(idx(1,1)))^2-MM^2)^2",
        "(P(idx(1,1)))^2-gX^2",
        "(P(idx(1,1)))^2",
        "(P(idx(1,1)))^2+MM^2",
        "2*((P(idx(1,1)))^2-MM^2)",
        "(Q(idx(1,1)))^2-MM^2",
        "P(idx(1,1))-MM",
        "P(idx(1,1))*P(idx(1,2))-MM^2",
        "P(1,2)^2-MM^2",
        "P(1+Q)^2-MM^2",
        "P*P(1)-MM^2",
        "-(MM-P(1))*(MM+P(2))",
    ] {
        let (found, required) = refused("M", &toy("M", denominator)?);
        assert!(found.starts_with("the denominator ") && found.ends_with(" in M_prop"), "{denominator}: {found}");
        assert!(required.contains("P^2") && required.contains("MM^2"), "{denominator}: {required}");
    }
    // the particle is massless: its mass asks for `P^2`, whatever mass the file has
    assert_eq!(refused("H", &toy("H", "(P(idx(1,1)))^2-MM^2")?).1, "P^2");

    let with_width = |width: &str| {
        changed(TOY, |model| {
            entry(model, "particles", "name", "M")["width"] = "gX".into();
            entry(model, "propagators", "particle", "M")["denominator"] = format!("(P(idx(1,1)))^2-MM^2{width}").into();
        })
    };
    assert_eq!(line_of("M", &with_width("+1𝑖*MM*gX")?), Ok(()));
    refused("M", &with_width("+1𝑖*MM*MM")?);

    let declared = changed(TOY, |model| {
        let particle = entry(model, "particles", "name", "M");
        particle["mass"] = "ZERO".into();
        particle["mass_squared"] = "MM".into();
        entry(model, "propagators", "particle", "M")["denominator"] = "(P(idx(1,1)))^2-MM".into();
    })?;
    assert_eq!(line_of("M", &declared), Ok(()));
    Ok(())
}

/// The mass is compared by the name of its parameter. An internal parameter passes under its name and not as its
/// definition, and one with the value 0 is a mass like any other. An internal parameter that is defined as zero is no
/// mass, neither of the particle nor in the denominator of the file: the reader of the model puts zero for it.
#[test]
fn a_mass_counts_by_the_name_of_its_parameter() -> Result<()> {
    test_initialise()?;
    let with = |nature: &str, expression: Value, value: f64, denominator: &str| {
        changed(TOY, |model| {
            let mass = entry(model, "parameters", "name", "MM");
            mass["nature"] = nature.into();
            mass["expression"] = expression;
            mass["value"] = serde_json::json!([value, 0.0]);
            entry(model, "propagators", "particle", "M")["denominator"] = denominator.into();
        })
    };
    let defined = || Value::from("gX*gA");
    assert_eq!(line_of("M", &with("internal", defined(), 1.0, "P(1)^2-MM^2")?), Ok(()));
    refused("M", &with("internal", defined(), 1.0, "P(1)^2-gX^2*gA^2")?);
    assert_eq!(line_of("M", &with("external", Value::Null, 0.0, "P(1)^2-MM^2")?), Ok(()));
    refused("M", &with("external", Value::Null, 0.0, "P(1)^2")?);
    for denominator in ["P(1)^2", "P(1)^2-MM^2"] {
        assert_eq!(line_of("M", &with("internal", "0".into(), 0.0, denominator)?), Ok(()), "{denominator}");
    }
    assert_eq!(refused("M", &with("internal", "0".into(), 0.0, "P(1)^2-gX^2")?).1, "P^2");
    Ok(())
}

/// A vector in a general gauge, `(g k^2 - k k)/(k^2)^2`: the particle by itself, and as the inner line of a self-energy
/// whose numerator has the same `g k^2 - k k`. The line would be written with it and `1/k^2`, a wrong value; the graph is
/// refused by both methods. In the Feynman gauge the same graph is admitted.
#[test]
fn the_propagator_of_a_general_gauge_is_refused() -> Result<()> {
    test_initialise()?;
    let model = changed(CHIRAL_QED, |model| {
        let photon = entry(model, "propagators", "particle", "A");
        photon["numerator"] =
            "1𝑖*(P(idx(1,1))*P(idx(1,2))-Metric(idx(1,1),idx(1,2))*P(dummy(1))*P(dummy(1)))".into();
        photon["denominator"] = "((P(idx(1,1)))^2)^2".into();
    })?;
    let (found, required) = refused("A", &model);
    assert!(found.contains("^4") && found.ends_with(" in A_prop"), "{found}");
    assert_eq!(required, "P^2");

    let [left, right] = [4, 5].map(|n| format!("spenso::mink(UFO::d,hedge({n}))"));
    let metric = format!("spenso::g({left},{right})");
    let momentum = "Q(3,spenso::mink(UFO::d,edge(3,1)))";
    let numerator = format!("1𝑖*(Q(3,{left})*Q(3,{right})-{metric}*{momentum}*{momentum})");
    let text = SELF_ENERGY.replace(&format!("-1𝑖*{metric}"), &numerator);
    assert!(text.contains(&numerator));
    let graph = |text: &str, model: &Model| graph_of(text, model, |_| "V_AFF".to_owned());
    let feynman = changed(CHIRAL_QED, |_| ())?;
    let tagged = settings(UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()));
    for (what, settings) in [("direct", direct(DirectOption::A)), ("tagged", tagged)] {
        settings.lorentz_scheme.admit_graph(&graph(SELF_ENERGY, &feynman)?, &feynman, &settings)?;
        let error = evaluate_forest(&mut graph(&text, &model)?, &model, &settings, &ForestRequest::default()).err();
        let error = error.ok_or_else(|| eyre!("{what}: a value for a line that is not in the file"))?;
        match error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>()) {
            Some(LorentzError::UnsupportedPropagator { site, particle, found, .. }) => {
                assert_eq!((site.as_str(), particle.as_str()), ("edge 3", "A"), "{what}");
                assert!(found.contains("^4") && found.ends_with(" in A_prop"), "{what}: {found}");
            }
            _ => panic!("{what}: {error:?}"),
        }
    }
    Ok(())
}

const SLASH: &str = "PSlash(idx(1,2),idx(1,1))";
/// The momentum that comes in at the first end of the line, which is minus the momentum of the line.
const SLASH_OF_AN_END: &str = "Gamma(dummy(1),idx(1,2),idx(1,1))*P(dummy(1),idx(1,1))";

/// The model [`CHIRAL_QED`] with a mass `MF` for the fermion, and with `slash` and `mass` in the numerator of its line.
fn massive_fermion(slash: &str, mass: &str) -> Result<Model> {
    changed(CHIRAL_QED, |model| {
        let mut parameter = entry(model, "parameters", "name", "ee").clone();
        parameter["name"] = "MF".into();
        parameter["lhacode"] = serde_json::json!([9]);
        model["parameters"].as_array_mut().unwrap().push(parameter);
        for name in ["psi", "psi~"] {
            entry(model, "particles", "name", name)["mass"] = "MF".into();
            entry(model, "propagators", "particle", name)["denominator"] = "P(1)^2-MF^2".into();
        }
        entry(model, "propagators", "particle", "psi")["numerator"] =
            format!("1𝑖*({slash}+{mass}*Identity(idx(1,2),idx(1,1)))").into();
    })
}

/// The self-energy of the fermion of [`massive_fermion`], which couples to both chiralities here, with the numerator
/// `i*(sign*slash + mass)` of its inner line.
fn massive_self_energy(sign: &str, mass: &str, model: &Model) -> Result<Graph> {
    let slash = "Q(2,spenso::mink(UFO::d,edge(2,1)))*spenso::gamma(spenso::bis(4,hedge(3)),spenso::bis(4,hedge(2)),spenso::mink(UFO::d,edge(2,1)))";
    let line = format!("1𝑖*({sign}{slash}+{mass}*spenso::g(spenso::bis(4,hedge(3)),spenso::bis(4,hedge(2))))");
    let text = SELF_ENERGY.replace("spenso::projp(", "spenso::g(").replace(&format!("1𝑖*{slash}"), &line);
    assert!(text.contains(&line) && !text.contains("projp"), "{text}");
    graph_of(&text, model, |_| "V_AFF".to_owned())
}

/// `Mass(id)` in the numerator of the file is refused before anything is calculated, and so is a momentum that names the
/// end of the line. With the usual form the graph is admitted.
#[test]
fn mass_id_and_the_end_of_a_line_in_a_numerator_are_refused() -> Result<()> {
    test_initialise()?;
    let sound = massive_fermion(SLASH, "MF")?;
    let tagged = settings(UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()));
    for (what, settings) in [("direct", direct(DirectOption::A)), ("tagged", tagged)] {
        settings.lorentz_scheme.admit_graph(&massive_self_energy("", "UFO::MF", &sound)?, &sound, &settings)?;
        for (slash, mass, sign, in_graph, unread) in [
            (SLASH, "Mass(id)", "", "UFO::Mass(UFO::id)", "Mass(id)"),
            (SLASH_OF_AN_END, "MF", "-1*", "UFO::MF", "P(dummy(1),idx(1,1))"),
        ] {
            let model = massive_fermion(slash, mass)?;
            let mut graph = massive_self_energy(sign, in_graph, &model)?;
            let error = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default()).err();
            let error = error.ok_or_else(|| eyre!("{what}: a value with {unread} in the file"))?;
            match error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>()) {
                Some(LorentzError::UnreadPropagatorNumerator { site, particle, part, numerator, propagator }) => {
                    assert_eq!([site, particle, part, propagator], ["edge 2", "psi", unread, "psi_prop"], "{what}");
                    assert!(numerator.contains(unread), "{what}: {numerator}");
                }
                _ => panic!("{what}, {unread}: {error:?}"),
            }
        }
    }
    Ok(())
}

/// Why a momentum that names the end of the line is refused. The graph that is generated with it holds the slash with the
/// other sign, and the forest gives a value for it: the slash of the external momentum changes its sign, the mass does
/// not. In the usual form the pole is `slash(pbar) + 2 slash(phat) - 4 m`, up to a factor: with barred vertices
/// `gbar^mu gbar^nu gbar_mu = -2 gbar^nu`, `gbar^mu ghat^nu gbar_mu = -4 ghat^nu` and `gbar^mu gbar_mu = 4`.
#[test]
fn a_slash_of_the_end_of_a_line_changes_the_sign_of_the_pole() -> Result<()> {
    test_initialise()?;
    let model = massive_fermion(SLASH, "MF")?;
    let tagged = settings(UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()));
    let symbol = |name: &str| Atom::var(symbolica::symbol!(format!("uv_bmhv_test::{name}")));
    let mass = Atom::var(symbolica::symbol!("UFO::MF"));
    for (what, settings) in [("direct", direct(DirectOption::A)), ("tagged", tagged)] {
        let pole = |sign: &str| -> Result<Atom> {
            let mut graph = massive_self_energy(sign, "UFO::MF", &model)?;
            let evaluation = evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default())?;
            let terms = evaluation.keys.iter().map(|((tag, pole), value)| {
                value * symbol("tag").pow(Atom::num(i64::from(*tag))) * symbol("pole").pow(Atom::num(i64::from(*pole)))
            });
            Ok(terms.fold(Atom::Zero, |sum, term| sum + term).expand())
        };
        let massless = |value: &Atom| value.replace(mass.clone()).with(Atom::Zero).expand();
        let (usual, other) = (pole("")?, pole("-1*")?);
        if what == "direct" {
            let slash = |dimension: &str| {
                format!("gammalooprs::P(0,spenso::mink({dimension},spenso::d_0))*spenso::gamma(spenso::bis(4,gammalooprs::hedge(1)),spenso::bis(4,gammalooprs::hedge(0)),spenso::mink({dimension},spenso::d_0))")
            };
            let one = "spenso::g(spenso::bis(4,gammalooprs::hedge(0)),spenso::bis(4,gammalooprs::hedge(1)))";
            let text = format!("1𝑖/16*𝜋^(-2)*uv_bmhv_test::pole*({}+2*{}-4*UFO::MF*{one})", slash("4"), slash("UFO::dh"));
            let expected = Atom::parse(&text, "uv_bmhv_test", Default::default()).map_err(|error| eyre!("{error}"))?;
            assert!((&usual - expected).expand().is_zero(), "{}", usual.to_canonical_string());
        }
        assert!(!massless(&usual).is_zero() && massless(&usual) != usual, "{what}: {usual}");
        assert!((massless(&other) + massless(&usual)).expand().is_zero(), "{what}: {other}");
        assert_eq!((&other - massless(&other)).expand(), (&usual - massless(&usual)).expand(), "{what}");
    }
    Ok(())
}

/// A particle without a propagator of its own has the one of its antiparticle; without both it is refused.
#[test]
fn a_line_without_a_propagator_is_refused() -> Result<()> {
    test_initialise()?;
    assert_eq!(line_of("G~", &without_propagators(&["G~"])?), Ok(()));
    let neither = without_propagators(&["G", "G~"])?;
    for name in ["G", "G~"] {
        assert!(refused(name, &neither).0.starts_with("no propagator"), "{name}");
    }
    Ok(())
}

/// A particle and its antiparticle that both have an entry: each line is compared with the entry of its own name.
#[test]
fn a_line_is_compared_with_the_entry_of_its_own_name() -> Result<()> {
    test_initialise()?;
    let other = "((P(idx(1,1)))^2)^2";
    for (planted, sound) in [("G", "G~"), ("G~", "G")] {
        let model = toy(planted, other)?;
        assert!(refused(planted, &model).0.ends_with(&format!(" in {planted}_prop")), "{planted}");
        assert_eq!(line_of(sound, &model), Ok(()), "{sound}");
    }
    Ok(())
}

/// The graph of `text`. The reader drops the rule of a vertex that has a numerator; `rule` names it for each vertex.
fn graph_of(text: &str, model: &Model, rule: impl Fn(&str) -> String) -> Result<Graph> {
    let mut graphs: Vec<Graph> = text.into_finalized_runtime_graph(model)?;
    let mut graph = graphs.remove(0);
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        vertex.vertex_rule = Some(model.vertex_rule_id(&rule(&vertex.name.value))?);
    }
    Ok(graph)
}

/// The graph [`MASSIVE`] with its text changed by `change`; its vertex `vA` has the rule `V_A`.
fn massive(model: &Model, change: impl FnOnce(String) -> String) -> Result<Graph> {
    graph_of(&change(MASSIVE.to_owned()), model, |vertex| vertex.replacen('v', "V_", 1))
}

fn settings(lorentz_scheme: UvLorentzScheme) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme,
        orchestrator: UVOrchestrator::HedgePoset,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: VakintSettings { evaluation_methods: vec!["rustred".into()], ..Default::default() },
        ..Default::default()
    }
}

fn direct(direct_option: DirectOption) -> UVgenerationSettings {
    settings(UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
        direct_option,
        bmhv: BmhvSchemeSettings::default(),
        publication_manifest_sha256: None,
    }))
}

/// A graph may give a line a mass of its own, and the line is written with it. The model file is compared with the mass
/// of the particle all the same, and the text of the refusal speaks of that mass.
#[test]
fn a_mass_of_the_line_does_not_change_what_the_file_needs() -> Result<()> {
    test_initialise()?;
    let settings = direct(DirectOption::A);
    let massless = |text: String| {
        let changed = text.replace("particle=\"M\"", "mass=\"0\" particle=\"M\"");
        assert_eq!(changed.matches("mass=\"0\"").count(), 2, "both lines of `M`");
        changed
    };
    let sound = toy("M", "(P(idx(1,1)))^2-MM^2")?;
    let graph = massive(&sound, massless)?;
    let mass_of = |graph: &Graph, id: usize| {
        let line = graph.underlying.iter_edges().find(|(_, edge, _)| usize::from(*edge) == id);
        line.expect("the edge").2.data.particle.mass_atom(&sound)
    };
    assert!(mass_of(&graph, 4).is_zero() && mass_of(&graph, 5).is_zero());
    assert!(!mass_of(&massive(&sound, |text| text)?, 4).is_zero());
    settings.lorentz_scheme.admit_graph(&graph, &sound, &settings)?;

    let of_the_line = toy("M", "(P(idx(1,1)))^2")?;
    let refusal = settings.lorentz_scheme.admit_graph(&massive(&of_the_line, massless)?, &of_the_line, &settings);
    let text = refusal.unwrap_err().to_string();
    for part in [
        "edge 4",
        "for the particle M, whose own mass asks for the denominator",
        "MM^2",
        "a mass that the graph gives the line",
    ] {
        assert!(text.contains(part), "{part}: {text}");
    }
    Ok(())
}

/// No denominator is written for an outer line, so that nothing is asked of its particle.
#[test]
fn an_outer_line_is_not_compared() -> Result<()> {
    test_initialise()?;
    let settings = direct(DirectOption::A);
    let other = "((P(idx(1,1)))^2)^2";
    // `E` is the particle of an outer line only, `S` the one of an inner line
    let outer = toy("E", other)?;
    refused("E", &outer);
    settings.lorentz_scheme.admit_graph(&massive(&outer, |text| text)?, &outer, &settings)?;
    let inner = toy("S", other)?;
    assert!(settings.lorentz_scheme.admit_graph(&massive(&inner, |text| text)?, &inner, &settings).is_err());
    Ok(())
}

/// Every entry into the forest under the BMHV scheme refuses a graph with such a line. They join at two places, which
/// both call [`UvLorentzScheme::admit_graph`]: `evaluation::evaluate_forest_with_depth` (the command
/// `renormalize --records`, which the Python package `hepkit_renorm` runs and which reads the graphs from their stored
/// files, and `bmhv_order1`, the route of the crate `gammaloop-renorm-forest`) and `UVOrchestrator::renormalization_part`
/// (the command without `--records` and `AmplitudeGraph::renormalization_part`; the direct method is refused there
/// before). The two entries left, the three-dimensional integrands and the export of the forest, refuse the scheme as a
/// whole.
#[test]
fn every_entry_into_the_forest_refuses_such_a_line() -> Result<()> {
    test_initialise()?;
    let tagged = settings(UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()));
    let graph = |model: &Model| massive(model, |text| text);
    let refused = |what: &str, error: eyre::Report| {
        let found = error.chain().find_map(|cause| cause.downcast_ref::<LorentzError>());
        assert!(
            matches!(found, Some(LorentzError::UnsupportedPropagator { particle, .. }) if particle == "M"),
            "{what}: {error:?}"
        );
    };
    let sound = toy("M", "(P(idx(1,1)))^2-MM^2")?;
    let planted = toy("M", "((P(idx(1,1)))^2)^2")?;
    for (what, settings) in [
        ("direct, option A", direct(DirectOption::A)),
        ("direct, option C", direct(DirectOption::C)),
        ("tagged", tagged.clone()),
    ] {
        settings.lorentz_scheme.admit_graph(&graph(&sound)?, &sound, &settings)?;
        let error = evaluate_forest(&mut graph(&planted)?, &planted, &settings, &ForestRequest::default()).err();
        refused(what, error.ok_or_else(|| eyre!("{what}: a value for a line that is not in the file"))?);
    }
    let error = AmplitudeGraph::new(graph(&planted)?).renormalization_part(&planted, &tagged).err();
    refused("the library entry", error.ok_or_else(|| eyre!("the library entry: a value"))?);
    Ok(())
}

/// The models that come with GammaLoop and a generated model of `hepkit_renorm`: every line has the denominator of its
/// particle's mass. The file of the unbroken Standard Model in format version 1 has a mass for the Higgs doublet that
/// the particles do not have: it can be read, and only the lines of the doublet are refused.
#[test]
fn the_model_files_agree_with_the_masses_of_their_particles() -> Result<()> {
    test_initialise()?;
    let refused_lines = |path: &str| -> Result<(usize, Vec<String>)> {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..").join(path);
        let model = Model::from_json(&std::fs::read_to_string(&path)?).map_err(|error| eyre!("{path:?}: {error:?}"))?;
        let lines: Vec<_> = model.particles().iter().filter(|particle| particle.propagating).collect();
        let refused = lines
            .iter()
            .filter(|particle| unsupported_propagator("line".into(), particle, &model).is_err())
            .map(|particle| particle.name.clone())
            .collect();
        Ok((lines.len(), refused))
    };
    for path in [
        "assets/models/json/sm/sm.json",
        "assets/models/json/scalars/scalars.json",
        "assets/models/json/scalar_gravity/scalar_gravity.json",
        "python/hepkit_renorm/models/generated/sm_one_family_bmhv.json",
        "crates/gammalooprs/tests/resources/uv_bmhv/toy_two_loop/toy_model.json",
        "crates/gammalooprs/tests/resources/uv_bmhv/chiral_qed/chiral_qed_model.json",
    ] {
        let (lines, refused) = refused_lines(path)?;
        assert!(lines > 0 && refused.is_empty(), "{path}: {refused:?} of {lines}");
    }
    let (_, refused) = refused_lines("python/hepkit_renorm/tests/data/sm_unbroken_bmhv.json")?;
    assert_eq!(refused, ["H1", "H1~", "H2", "H2~"]);
    Ok(())
}

/// The refusal says what the file has, what the mass of the particle asks for and that another form is not supported.
#[test]
fn the_refusal_says_what_stands_in_the_file_and_what_the_mass_asks_for() -> Result<()> {
    test_initialise()?;
    let text = line_of("H", &toy("H", "((P(idx(1,1)))^2)^2")?).unwrap_err().to_string();
    for part in [
        "edge 4",
        "for the particle H",
        "(P(idx(1,1)))^4 in H_prop",
        "the denominator P^2, alone or with the width term",
        "is not supported",
    ] {
        assert!(text.contains(part), "{part}: {text}");
    }
    Ok(())
}
