//! The canonical keys of GammaLoop's UV forest under the BMHV scheme
//! (`gammalooprs::uv::evaluation::evaluate_forest`).
//!
//! The root of the forest multiplies its vertex embeddings after the pole part
//! is taken, so in the model's own form of a graph (an open Lorentz slot of the
//! full dimension met by `PiBar` at a barred vertex) the keys hold embedding
//! pairs `PiBar(a, x) PiBar(b, x)` whose dummy labels depend on the run, and
//! two terms equal as values may stand apart: an auxiliary-mass term that
//! cancels as a value is then left twice with opposite signs. Under the BMHV
//! scheme `evaluate_forest` returns the keys in Idenso's canonical form,
//! evaluates the check flags on them, and keeps the keys as the assembly wrote
//! them beside them at `RecordLevel::ElementsAndNumerators`. (A key whose raw
//! form holds a cancelling auxiliary-mass term is tested on synthetic keys in
//! `uv::lorentz_bmhv_tests`.)
//!
//! Graph: the one-loop photon self-energy of the chiral-QED model of
//! `uv_bmhv_chiral_qed.rs` (the model fixture of
//! `tests/resources/uv_bmhv/chiral_qed/`) in the model's form
//! (`tests/resources/uv_bmhv/canonical_keys/pi1_pibar.dot`: the external photon
//! slots full, embedded by `PiBar` at the vertices), a copy with every vertex
//! dummy renamed (`pi1_pibar_relabelled.dot`), and the engine's form with
//! barred slots (`chiral_qed/pi1.dot`, whose value
//! `uv_bmhv_chiral_qed.rs` verifies).
//!
//! Two input graphs (slow, ignored by default), generated in process by
//! `feynkit-generator` from the repository's one-family BMHV model
//! (`python/hepkit_renorm/models/generated/sm_one_family_bmhv.json`) with two
//! loops of tree rules, split Lorentz spaces and Wick signs: a graph with the
//! legs `B B`, a quark loop with a scalar line, on which the check flags C1
//! have to be read from the canonical keys and not from the raw ones; and a
//! graph with the legs `B gh_B`, a fermion loop with a breaking vertex, with
//! the loop-momentum rule on: the trace with `gamma5` puts a Levi-Civita tensor
//! of a loop momentum into the parent's local Taylor step, which needs the
//! boundary momenta written in components after the integration.

use std::{collections::BTreeMap, sync::Arc};

#[path = "helpers/barred_lines.rs"]
mod barred_lines;
#[path = "helpers/by_value.rs"]
mod by_value;

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, Process, VertexSelector,
};
use feynkit_graph::FeynmanDiagram;
use feynkit_model::VertexRole;
use gammalooprs::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::{Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{
            ForestEvaluation, ForestRequest, KeyForm, LaurentKeys, RecordLevel, evaluate_forest,
        },
        records::ForestChecks,
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol},
    function, symbol,
};

const MODEL: &str = include_str!("resources/uv_bmhv/chiral_qed/chiral_qed_model.json");
const PI1_ENGINE: &str = include_str!("resources/uv_bmhv/chiral_qed/pi1.dot");
const PI1_MODEL: &str = include_str!("resources/uv_bmhv/canonical_keys/pi1_pibar.dot");
const PI1_RELABELLED: &str =
    include_str!("resources/uv_bmhv/canonical_keys/pi1_pibar_relabelled.dot");
/// The repository's one-family BMHV model of the Standard Model (the vertex
/// rules of the slice of two-loop classes).
const ONE_FAMILY: &str =
    include_str!("../../../python/hepkit_renorm/models/generated/sm_one_family_bmhv.json");

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

/// The vertex rule named by each vertex's `int_id`, as `Graph::from_feynkit`
/// would set it (GammaLoop's DOT reader drops `int_id` when a vertex has an
/// explicit `num`; the same helper as in `uv_bmhv_chiral_qed.rs`).
fn attach_vertex_rules(graph: &mut Graph, dot: &str, model: &Model) {
    let mut rules = std::collections::HashMap::new();
    for line in dot.lines() {
        let line = line.trim();
        let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
            continue;
        };
        if line[..open].contains("->") {
            continue;
        }
        let rest = &line[start + 8..];
        let end = rest.find('"').expect("a closed int_id");
        rules.insert(line[..open].trim().to_owned(), rest[..end].to_owned());
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(
                model
                    .vertex_rule_id(rule)
                    .expect("a rule of the chiral-QED model"),
            );
        }
    }
}

/// Bookkeeping B*: the BMHV scheme with the model's symbols, the pole part
/// everywhere, RustRed only (the settings of `uv_bmhv_chiral_qed.rs`).
fn bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            max_split_gammas: 1000,
            ..Default::default()
        }),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: VakintSettings {
            evaluation_methods: vec!["rustred".into()],
            ..Default::default()
        },
        ..Default::default()
    }
}

fn model() -> Model {
    Model::from_json(MODEL).expect("the chiral-QED model loads")
}

fn evaluate(dot: &str) -> ForestEvaluation {
    evaluate_with(dot, &bmhv())
}

fn evaluate_with(dot: &str, settings: &UVgenerationSettings) -> ForestEvaluation {
    let model = model();
    let mut graphs: Vec<Graph> = dot
        .into_finalized_runtime_graph(&model)
        .expect("the graph parses");
    assert_eq!(graphs.len(), 1);
    let mut graph = graphs.remove(0);
    attach_vertex_rules(&mut graph, dot, &model);
    evaluate_forest(
        &mut graph,
        &model,
        settings,
        &ForestRequest {
            records: RecordLevel::ElementsAndNumerators,
        },
    )
    .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"))
}

/// The open photon slots (hedges 0 and 1) contracted with the test vectors
/// `u`, `v` of dimension `dimension` (full for the model's form, where the
/// embedding takes their barred part; barred for the engine's form), then
/// Idenso's BMHV algebra and dot products.
fn closed(keys: &LaurentKeys, dimension: Atom) -> BTreeMap<(u32, u32), Atom> {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).expect("two distinct dimensions");
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    // Test vectors: GammaLoop's external-momentum head with ids no graph uses.
    let vector = |id: i64, hedge: i64| {
        function!(
            GS.external_mom,
            Atom::num(id),
            Minkowski {}
                .to_symbolic([dimension.clone(), function!(GS.hedgeaind, Atom::num(hedge))])
        )
    };
    keys.iter()
        .map(|(key, value)| {
            let contracted = (value * vector(91, 0) * vector(92, 1)).expand();
            let reduced = SymbolicTensor::infer_indexed(
                cooking
                    .try_cook(contracted.as_view())
                    .expect("the key cooks"),
            )
            .and_then(|tensor| tensor.simplify_algebra(&algebra))
            .and_then(|tensor| tensor.to_dots())
            .unwrap_or_else(|error| panic!("the BMHV algebra: {error:?}"));
            (
                *key,
                cooking.uncook(reduced.expression().as_view()).expand(),
            )
        })
        .collect()
}

/// Two evaluations of the model's form and one of a copy with every vertex
/// dummy renamed give equal keys as expressions; the keys are the engine's
/// form's keys (the same graph with barred slots) once the slots are closed.
#[test]
fn relabelled_copies_of_a_graph_have_equal_keys() {
    test_initialise().unwrap();
    let first = evaluate(PI1_MODEL);
    let second = evaluate(PI1_MODEL);
    let relabelled = evaluate(PI1_RELABELLED);
    assert!(!first.keys.is_empty());
    assert_eq!(first.keys, second.keys, "two runs of the same graph");
    assert_eq!(first.keys, relabelled.keys, "a copy with renamed dummies");
    let engine = evaluate_with(PI1_ENGINE, &barred_lines::with_barred_lines(bmhv()));
    // By value: the written keys (building blocks, an output form) equal the
    // raw keys of the same evaluation through the engine's functions; the
    // two forms of the graph are then compared on their raw keys, closed with
    // the test vectors (the test's own reduction, independent of the written
    // form).
    let model = model();
    for (what, evaluation) in [("model form", &first), ("engine form", &engine)] {
        by_value::assert_keys(
            &bmhv(),
            &model,
            &evaluation.keys,
            evaluation.raw_keys.as_ref().expect("the raw keys"),
            &format!("{what}: written against raw keys"),
        );
    }
    let model_closed = closed(first.raw_keys.as_ref().unwrap(), Atom::var(GS.dim));
    let engine_closed = closed(engine.raw_keys.as_ref().unwrap(), Atom::num(4));
    assert_eq!(
        model_closed.keys().collect::<Vec<_>>(),
        engine_closed.keys().collect::<Vec<_>>()
    );
    for (key, value) in &model_closed {
        assert!(
            (value - &engine_closed[key]).expand().is_zero(),
            "key {key:?}: model form {value}, engine form {}",
            engine_closed[key]
        );
    }
}

/// The check flags are those of the canonical keys, the record names their form
/// (`key_form`, `bmhv_blocks/2`), and the raw keys that
/// `RecordLevel::ElementsAndNumerators` keeps beside them are the same values
/// (by value through the engine's functions, `helpers/by_value.rs`).
#[test]
fn the_checks_read_the_canonical_keys() {
    test_initialise().unwrap();
    let evaluation = evaluate(PI1_MODEL);
    // A FORMAT pin on purpose: the record names the written form of its keys.
    assert_eq!(evaluation.key_form, KeyForm::BMHV_BLOCKS);
    assert_eq!(evaluation.key_form.label(), "bmhv_blocks/2");
    assert!(evaluation.checks.is_clean(), "{:?}", evaluation.checks);
    assert_eq!(evaluation.checks, ForestChecks::of_keys(&evaluation.keys));
    let raw = evaluation
        .raw_keys
        .as_ref()
        .expect("the raw keys at RecordLevel::ElementsAndNumerators");
    assert!(!evaluation.keys.is_empty());
    by_value::assert_keys(
        &bmhv(),
        &model(),
        &evaluation.keys,
        raw,
        "canonical against raw keys",
    );
}

/// The two-loop graphs of a leg class of the one-family model built from tree
/// rules only (`ghost` breaking vertices, no rule of loop order one or more),
/// with the slice's generation options, in the generator's order: the
/// particles of the class in leg order (`fields`), an antiparticle (negative
/// PDG code) as the outgoing particle.
fn two_loop_graphs(fields: &[&str], ghost: usize) -> (Model, Vec<FeynmanDiagram>) {
    let data: serde_json::Value = serde_json::from_str(ONE_FAMILY).expect("the model is JSON");
    let reverse = &data["extensions"]["hepkit_renorm"]["reverse_map"]["particles"];
    let pdg = |field: &str| -> i64 {
        let names: Vec<i64> = reverse
            .as_object()
            .expect("the reverse map of the particles")
            .values()
            .filter(|record| record["field"] == field)
            .map(|record| record["pdg_code"].as_i64().expect("a PDG code"))
            .collect();
        assert_eq!(names.len(), 1, "one written particle of field {field}");
        names[0]
    };
    let legs: Vec<(usize, i64)> = fields.iter().map(|field| pdg(field)).enumerate().collect();
    let incoming: Vec<(usize, i64)> = legs.iter().copied().filter(|(_, code)| *code > 0).collect();
    let outgoing: Vec<(usize, i64)> = legs.iter().copied().filter(|(_, code)| *code < 0).collect();
    let order: Vec<usize> = incoming
        .iter()
        .chain(&outgoing)
        .map(|(position, _)| *position)
        .collect();
    let mut leg_order: Vec<usize> = (0..order.len()).collect();
    leg_order.sort_by_key(|external| order[*external]);
    let vetoed = data["vertex_rules"]
        .as_array()
        .expect("the vertex rules")
        .iter()
        .filter(|rule| rule["loop_order"].as_u64().unwrap_or(0) >= 1)
        .map(|rule| VertexSelector::Name(rule["name"].as_str().unwrap().to_owned()))
        .collect();
    let options = GenerationOptions::default()
        .with_loop_count(2, 2)
        .unwrap()
        .allow_self_loops(true)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((2, 2)))
        .with_graph_filter(GenerationFilter::RoleCounts(BTreeMap::from([(
            VertexRole::Breaking,
            (ghost, Some(ghost)),
        )])))
        .with_graph_filter(GenerationFilter::VertexVeto(vetoed))
        .lorentz_spaces(LorentzSpaces::Split)
        .grassmann_signs(GrassmannSignMode::Wick)
        .grassmann_leg_order(leg_order)
        .projector(Atom::num(1))
        .threads(1);
    let model = Model::from_json(ONE_FAMILY).expect("the one-family model loads");
    let diagrams = Process::new(
        incoming.iter().map(|(_, code)| *code),
        outgoing.iter().map(|(_, code)| -*code),
    )
    .generate_diagrams(Arc::new(model.clone()), &options)
    .expect("generation")
    .diagrams;
    (model, diagrams)
}

/// The sorted names of the vertex rules of `graph`.
fn rules(model: &Model, graph: &Graph) -> Vec<String> {
    let mut names: Vec<String> = graph
        .underlying
        .iter_nodes()
        .map(|(_, _, vertex)| {
            let id = vertex.vertex_rule.expect("FeynKit sets every vertex rule");
            model.vertex_rule_by_id(id).unwrap().name.clone()
        })
        .collect();
    names.sort();
    names
}

/// A compact vector (`q(mink(D))`, a multiple or a sum of such) inside a
/// tensor head that is not linear, written in components with a fresh dummy,
/// so that Spenso reads it (the root's momentum replacement can leave
/// `PiBar(a, -P(0, mink(4)))` in a raw key). The test's own copy, independent
/// of the engine's.
fn in_components(value: &Atom) -> Atom {
    let minkowski = Minkowski::selfless_symbol();
    let compact = |view: AtomView<'_>| -> bool {
        let AtomView::Fun(function) = view else {
            return false;
        };
        function.get_symbol().has_tag(&SPENSO_TAG.rank1)
            && matches!(function.iter().last(), Some(AtomView::Fun(slot))
                if slot.get_symbol() == minkowski && slot.get_nargs() == 1)
    };
    let scalar = |view: AtomView<'_>| -> bool {
        let mut found = false;
        view.visitor(&mut |part| {
            if let AtomView::Fun(function) = part
                && function.get_symbol() == minkowski
            {
                found = true;
            }
            !found
        });
        !found
    };
    let term = |view: AtomView<'_>| -> bool {
        match view {
            AtomView::Mul(product) => {
                let mut vectors = 0;
                for factor in product.iter() {
                    if compact(factor) {
                        vectors += 1;
                    } else if !scalar(factor) {
                        return false;
                    }
                }
                vectors == 1
            }
            view => compact(view),
        }
    };
    let vector = |view: AtomView<'_>| -> bool {
        match view {
            AtomView::Add(sum) => sum.iter().all(term),
            view => term(view),
        }
    };
    let mut next = 0;
    value.replace_map(|view, _, out| {
        let AtomView::Fun(function) = view else {
            return;
        };
        let head = function.get_symbol();
        if !head.has_tag(&SPENSO_TAG.tensor)
            || head.has_tag(&SPENSO_TAG.rank1)
            || head.is_linear()
            || head == SPENSO_TAG.dot
            || !function.iter().any(vector)
        {
            return;
        }
        let mut components = Atom::num(1);
        let mut builder = FunctionBuilder::new(head);
        for argument in function.iter() {
            if !vector(argument) {
                builder = builder.add_arg(argument.to_owned());
                continue;
            }
            next += 1;
            let label = symbol!(format!("uv_bmhv_canonical_keys_test::k{next}"));
            let mut dimension = None;
            let indexed = argument.replace_map(|part, _, slot| {
                if let AtomView::Fun(representation) = part
                    && representation.get_symbol() == minkowski
                    && representation.get_nargs() == 1
                {
                    dimension = Some(representation.get(0).to_owned());
                    **slot = function!(minkowski, representation.get(0), Atom::var(label));
                }
            });
            builder = builder.add_arg(function!(minkowski, dimension.unwrap(), Atom::var(label)));
            components *= indexed;
        }
        **out = builder.finish() * components;
    })
}

/// A value reduction of the test's own: compact vectors in components,
/// Idenso's BMHV algebra, dot products, dummies canonical. Zero exactly when
/// the value is zero.
fn reduced(value: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).expect("two distinct dimensions");
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let components = in_components(&value.expand()).expand();
    let simplified = SymbolicTensor::infer_indexed(
        cooking
            .try_cook(components.as_view())
            .expect("the value cooks"),
    )
    .and_then(|tensor| tensor.simplify_algebra(&algebra))
    .and_then(|tensor| tensor.to_dots())
    .unwrap_or_else(|error| panic!("the BMHV algebra: {error:?}"));
    let expanded = simplified.expression().expand();
    let canonized = SymbolicTensor::infer_indexed(expanded)
        .unwrap_or_else(|error| panic!("the tensor of the value: {error:?}"))
        .canonize()
        .unwrap_or_else(|error| panic!("the canonical dummies: {error:?}"));
    cooking.uncook(canonized.expression().as_view()).expand()
}

/// The terms of `value` that raise a flag of C1: an auxiliary mass or a
/// logarithm.
fn flagged_terms(value: &Atom) -> Atom {
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    let flagged: Vec<AtomView<'_>> = terms
        .into_iter()
        .filter(|term| {
            let mut logarithm = false;
            term.visitor(&mut |part| {
                if let AtomView::Fun(function) = part
                    && function.get_symbol() == Symbol::LOG
                {
                    logarithm = true;
                }
                !logarithm
            });
            logarithm
                || term.contains_symbol(GS.m_uv_vacuum)
                || term.contains_symbol(GS.m_uv_expansion)
        })
        .collect();
    if flagged.is_empty() {
        Atom::Zero
    } else {
        Atom::add_many(&flagged)
    }
}

/// C1 has to read the canonical keys. The input is chosen so that the raw keys
/// hold terms in pairs that differ by the labels of their embedding pairs (a
/// quark loop with a scalar line, taken by its number in the generator's
/// list). Asked: the flagged terms of the raw keys cancel by value (the test's
/// own reduction), and the flags of the evaluation are those of the canonical
/// keys.
#[test]
#[ignore = "slow: a two-loop graph of the Standard Model (about half a minute)"]
fn the_checks_of_a_standard_model_graph_read_its_canonical_keys() {
    test_initialise().unwrap();
    let (model, diagrams) = two_loop_graphs(&["B", "B"], 0);
    assert_eq!(diagrams.len(), 259, "the graphs of the generator, from which the input is taken");
    let mut graph = diagrams[176]
        .to_gamma_loop_graph(None, true)
        .expect("the diagram converts");
    assert_eq!(
        rules(&model, &graph),
        [
            "S0_B_H2_H2bar",
            "S0_B_Q2_Q2bar",
            "S0_Q2_Dbar_H2bar",
            "S0_Q2bar_D_H2"
        ]
    );
    let evaluation = evaluate_forest(
        &mut graph,
        &model,
        &bmhv(),
        &ForestRequest {
            records: RecordLevel::ElementsAndNumerators,
        },
    )
    .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"));
    let raw = evaluation
        .raw_keys
        .as_ref()
        .expect("the raw keys at RecordLevel::ElementsAndNumerators");
    let raw_checks = ForestChecks::of_keys(raw);
    assert!(
        raw_checks.auxiliary_mass && raw_checks.logarithm,
        "the raw keys of this input have to raise C1: {raw_checks:?}"
    );
    // A FORMAT pin on purpose: the record names the written form of its keys.
    assert_eq!(evaluation.key_form, KeyForm::BMHV_BLOCKS);
    assert!(evaluation.checks.is_clean(), "{:?}", evaluation.checks);
    assert_eq!(evaluation.checks, ForestChecks::of_keys(&evaluation.keys));
    assert!(evaluation.keys.keys().all(|key| raw.contains_key(key)));
    let mut flagged_keys = 0;
    for (key, value) in raw {
        let flagged = flagged_terms(value);
        flagged_keys += usize::from(!flagged.is_zero());
        let left = reduced(&flagged);
        assert!(
            left.is_zero(),
            "key {key:?}: the flagged terms of the raw key do not cancel by value: {left}"
        );
    }
    // Raw and canonical keys equal by value through the engine's functions
    // (the canonical keys are written in building blocks, an output form).
    by_value::assert_keys(
        &bmhv(),
        &model,
        &evaluation.keys,
        raw,
        "raw and canonical keys",
    );
    assert!(flagged_keys >= 1, "no flagged term in the raw keys");
}

/// A fermion loop with a breaking vertex, with the loop-momentum rule on: the
/// trace with `gamma5` leaves a child's pole with a Levi-Civita tensor of a
/// boundary momentum that the rule routes through a loop. The local Taylor step
/// cannot expand the tensor of a compact momentum ("cannot series expand
/// epsilon(Q(6,mink(4))/t, ..)"), so the boundary momenta have to be written in
/// components after the integration. Asked: keys, and clean check flags and
/// witness C12.
#[test]
#[ignore = "slow: a two-loop graph of the Standard Model (about a minute and a half)"]
fn a_levi_civita_tensor_of_a_loop_momentum_reaches_the_taylor_step() {
    test_initialise().unwrap();
    let (model, diagrams) = two_loop_graphs(&["B", "gh_B"], 1);
    assert_eq!(
        diagrams.len(),
        117,
        "the graphs of the generator, from which the input is taken"
    );
    let mut graph = diagrams[66]
        .to_gamma_loop_graph(None, true)
        .expect("the diagram converts");
    let names = rules(&model, &graph);
    assert!(
        names.iter().any(|name| name.starts_with("Delta1_gh_B")),
        "a breaking vertex: {names:?}"
    );
    let mut settings = bmhv();
    if let UvLorentzScheme::Bmhv(scheme) = &mut settings.lorentz_scheme {
        scheme.loop_momentum_rule = true;
    }
    let evaluation = evaluate_forest(
        &mut graph,
        &model,
        &settings,
        &ForestRequest {
            records: RecordLevel::Elements,
        },
    )
    .unwrap_or_else(|error| panic!("evaluate_forest: {error:?}"));
    assert!(!evaluation.keys.is_empty());
    assert!(evaluation.checks.is_clean(), "{:?}", evaluation.checks);
    assert!(evaluation.c12.is_clean(), "{:?}", evaluation.c12);
}
