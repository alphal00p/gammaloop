//! Typed Lorentz index spaces and the selection by loop order and role.
//!
//! The model is the version-2 example of the format specification
//! (`feynkit-model/tests/fixtures/schema_v2_example.json`): a gluon with the
//! two-point singular counterterm of the report (unwrapped, barred and hatted
//! structures) and the finite barred counterterm, a quark with a barred
//! left-handed gauge coupling, the ghost, BRST sources and the breaking
//! vertex `Delta_1` with hatted momenta.

use std::collections::BTreeSet;

use feynkit_amplitude::AmplitudeOptions;
use feynkit_generator::{
    GenerationError, GenerationFilter, GenerationOptions, GenerationResult, LorentzSpaces,
    NumeratorGrouping, Process, VertexSelector,
};
use feynkit_graph::DiagramId;
use feynkit_model::{Model, VertexRole};
use idenso::color::ColorSimplifySettings;
use idenso::dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings, LorentzSpace};
use idenso::tensor::AlgebraSettings;
use idenso::{CookMode, CookSettings};
use serde_json::{Value, json};
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::dimension::Dimension;
use symbolica::atom::{AtomCore, AtomView};
use symbolica::symbol;

fn example_definition() -> Value {
    serde_json::from_str(include_str!(
        "../../feynkit-model/tests/fixtures/schema_v2_example.json"
    ))
    .unwrap()
}

fn example_model() -> Model {
    Model::from_json(&example_definition().to_string()).unwrap()
}

/// The example with one Lorentz structure replaced.
fn with_structure(name: &str, structure: &str) -> Model {
    let mut definition = example_definition();
    let entry = definition["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|entry| entry["name"] == name)
        .unwrap();
    entry["structure"] = json!(structure);
    Model::from_json(&definition.to_string()).unwrap()
}

fn generate(
    model: &Model,
    incoming: &[&str],
    outgoing: &[&str],
    options: &GenerationOptions,
) -> Result<GenerationResult, GenerationError> {
    Process::new(incoming.iter().copied(), outgoing.iter().copied())
        .generate_diagrams(model.clone(), options)
}

fn orders(entries: &[(&str, usize)]) -> GenerationFilter {
    GenerationFilter::CouplingOrders(
        entries
            .iter()
            .map(|(name, value)| ((*name).to_owned(), (*value, Some(*value))))
            .collect(),
    )
}

fn split() -> GenerationOptions {
    GenerationOptions::default()
        .threads(1)
        .lorentz_spaces(LorentzSpaces::Split)
}

/// The canonical string of an expression without the symbol attributes, so
/// `spenso::{...}::mink(4,...)` reads `spenso::mink(4,...)`.
/// The canonical text of an expression with its cooked index labels decoded
/// (diagram numerators keep Idenso's reversible index encoding) and without
/// symbol attribute lists.
fn plain(expression: &impl AtomCore) -> String {
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let mut text = cooking
        .uncook(expression.as_atom_view())
        .to_canonical_string();
    while let Some(start) = text.find("::{") {
        let end = start + text[start..].find("}::").expect("closed attribute list");
        text.replace_range(start..end + 1, "");
    }
    text
}

fn printed(result: &GenerationResult) -> Vec<String> {
    result
        .diagrams
        .iter()
        .map(|diagram| plain(diagram.numerator().expression()))
        .collect()
}

fn ids(result: &GenerationResult) -> BTreeSet<DiagramId> {
    result.diagrams.iter().map(|diagram| diagram.id()).collect()
}

fn mink(dimension: &str, owner: &str) -> String {
    format!("spenso::mink({dimension},gammalooprs::{owner}(")
}

#[test]
fn four_dimensional_lowering_reads_barred_indices_as_unwrapped_ones() {
    // The barred gauge coupling gammabar^mu P_L lowers exactly as gamma^mu
    // P_L by default: the wrapped leg index is localized and contracts with
    // the gluon line (version-1 readers left it unlocalized).
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap()
        .with_graph_filter(orders(&[("QCD", 2), ("CT", 0)]));
    let barred = generate(&example_model(), &["G"], &["G"], &options).unwrap();
    let unwrapped = with_structure(
        "FFV_L_BAR",
        "Gamma(idx(1,3),idx(1,1),dummy(1))*ProjM(dummy(1),idx(1,2))",
    );
    let unwrapped = generate(&unwrapped, &["G"], &["G"], &options).unwrap();
    assert!(!barred.diagrams.is_empty());
    assert_eq!(printed(&barred), printed(&unwrapped));
    assert!(
        printed(&barred)
            .iter()
            .all(|numerator| !numerator.contains("Bar"))
    );
}

#[test]
fn default_lowering_and_options_are_those_of_version_one() {
    let model =
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let options = GenerationOptions::default()
        .threads(1)
        .with_loop_count(1, 1)
        .unwrap();
    let explicit = options
        .clone()
        .lorentz_spaces(LorentzSpaces::FourDimensional);
    for (incoming, outgoing) in [(["e+", "e-"], ["mu+", "mu-"]), (["g", "g"], ["g", "g"])] {
        let default = generate(&model, &incoming, &outgoing, &options).unwrap();
        let four = generate(&model, &incoming, &outgoing, &explicit).unwrap();
        assert_eq!(printed(&default), printed(&four));
        assert_eq!(default.lorentz_spaces, LorentzSpaces::FourDimensional);
    }
    // The persisted options keep their version-1 JSON at the default.
    let json = serde_json::to_value(&options).unwrap();
    assert!(json.get("lorentz_spaces").is_none());
    let json = serde_json::to_value(split()).unwrap();
    assert_eq!(json["lorentz_spaces"], "split");
    let decoded: GenerationOptions = serde_json::from_value(json).unwrap();
    assert_eq!(decoded.lorentz_space_mode(), LorentzSpaces::Split);
}

#[test]
fn hatted_indices_need_split_spaces() {
    let options = GenerationOptions::default()
        .threads(1)
        .with_graph_filter(orders(&[("CT", 1)]));
    let error = generate(&example_model(), &["G"], &["G"], &options).unwrap_err();
    assert!(
        error.to_string().contains("hatted index"),
        "unexpected error: {error}"
    );
}

#[test]
fn split_spaces_lower_full_barred_and_hatted_slots() {
    let model = example_model();
    let full = mink("UFO::d", "hedge");
    let result = generate(
        &model,
        &["G"],
        &["G"],
        &split().with_graph_filter(orders(&[("CT", 1), ("CTPOLE", 1)])),
    )
    .unwrap();
    let [numerator] = <[String; 1]>::try_from(printed(&result)).unwrap();
    // Unwrapped slots are d-dimensional, also on the legs.
    assert!(
        numerator.contains(&format!("spenso::g({full}0,1)),{full}1,1)))")),
        "{numerator}"
    );
    // Barred leg indices enter through PiBar from the full leg slot; barred
    // and hatted dummies are four- and (d-4)-dimensional.
    assert!(numerator.contains(&format!(
        "spenso::PiBar({full}0,1)),{}",
        mink("4", "vertex")
    )));
    assert!(numerator.contains(&format!("gammalooprs::Q(0,{}", mink("4", "vertex"))));
    assert!(numerator.contains(&format!("gammalooprs::Q(0,{}", mink("UFO::dh", "vertex"))));
    // No leg slot is four-dimensional: promoting mink(4) afterwards would
    // change the barred structures.
    assert!(!numerator.contains(&mink("4", "hedge")));
    assert!(!numerator.contains("PiHat"));
    // The external polarisations are full.
    let projector = plain(result.diagrams[0].projector().expression());
    assert!(projector.contains(&full), "{projector}");
    assert!(!projector.contains(&mink("4", "hedge")), "{projector}");

    // The breaking vertex Delta_1: hatted slash of an incoming momentum.
    let result = generate(
        &model,
        &["ghG", "Q"],
        &["Q"],
        &split().with_graph_filter(orders(&[("DELTA", 1)])),
    )
    .unwrap();
    let [numerator] = <[String; 1]>::try_from(printed(&result)).unwrap();
    let hat = mink("UFO::dh", "vertex");
    assert!(
        numerator.contains(&format!("gammalooprs::Q(1,{hat}")),
        "{numerator}"
    );
    assert!(
        numerator.contains(&format!("gammalooprs::Q(2,{hat}")),
        "{numerator}"
    );
    assert!(numerator.contains(&format!("spenso::bis(4,gammalooprs::vertex(0,1)),{hat}")));
    assert!(!numerator.contains("spenso::mink(4"));
}

#[test]
fn hatted_leg_indices_are_embedded_through_pihat() {
    let model = with_structure(
        "VV_HAT",
        "Metric(Hat(idx(1,1)),Hat(idx(1,2)))*P(Bar(dummy(1)),1)*P(Bar(dummy(1)),1)",
    );
    let options = split()
        .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
            "CT1_GG".to_owned(),
        )]))
        .with_graph_filter(orders(&[("CT", 1)]));
    let result = generate(&model, &["G"], &["G"], &options).unwrap();
    let [numerator] = <[String; 1]>::try_from(printed(&result)).unwrap();
    let full = mink("UFO::d", "hedge");
    let hat = mink("UFO::dh", "vertex");
    assert!(
        numerator.contains(&format!("spenso::PiHat({full}0,1)),{hat}")),
        "{numerator}"
    );
    assert!(numerator.contains(&format!("spenso::PiHat({full}1,1)),{hat}")));
}

#[test]
fn split_spaces_need_the_declared_dimensions() {
    let standard =
        Model::from_json(include_str!("../../feynkit-model/tests/fixtures/sm.json")).unwrap();
    let error = generate(&standard, &["e+", "e-"], &["mu+", "mu-"], &split()).unwrap_err();
    assert!(matches!(
        error,
        GenerationError::SplitLorentzSpacesWithoutDimension { .. }
    ));

    let mut definition = example_definition();
    definition["regularization"]
        .as_object_mut()
        .unwrap()
        .remove("hat_dimension");
    let model = Model::from_json(&definition.to_string()).unwrap();
    // Without hatted slots the model lowers; a hatted slot is an error.
    let tree = split().with_graph_filter(orders(&[("QCD", 1)]));
    assert_eq!(
        generate(&model, &["Q"], &["Q", "G"], &tree)
            .unwrap()
            .diagrams
            .len(),
        1
    );
    let error = generate(
        &model,
        &["G"],
        &["G"],
        &split().with_graph_filter(orders(&[("CT", 1)])),
    )
    .unwrap_err();
    assert!(error.to_string().contains("hat_dimension"), "{error}");
}

#[test]
fn split_metrics_between_spaces_are_rejected() {
    let model = with_structure("VV_L_BAR", "Metric(Bar(idx(1,1)),idx(1,2))");
    let options = split().with_graph_filter(orders(&[("CT", 1), ("CTFIN", 1)]));
    let error = generate(&model, &["G"], &["G"], &options).unwrap_err();
    assert!(
        error.to_string().contains("different index spaces"),
        "{error}"
    );
    // In four dimensions both spaces are the same.
    let options = GenerationOptions::default()
        .threads(1)
        .with_graph_filter(orders(&[("CT", 1), ("CTFIN", 1)]));
    assert_eq!(
        generate(&model, &["G"], &["G"], &options)
            .unwrap()
            .diagrams
            .len(),
        1
    );
}

#[test]
fn split_numerators_are_not_promoted_or_sampled() {
    let model = example_model();
    let tree = split().with_graph_filter(orders(&[("QCD", 1)]));
    let result = generate(&model, &["Q"], &["Q", "G"], &tree).unwrap();
    let promoted = AmplitudeOptions {
        dimension: Dimension::from(symbol!("UFO::d")),
        ..AmplitudeOptions::default()
    };
    assert!(matches!(
        result.clone().into_amplitude(promoted),
        Err(GenerationError::UnsupportedSplitLorentzSpaces { .. })
    ));
    assert!(result.into_amplitude(AmplitudeOptions::default()).is_ok());
    let grouped = tree.numerator_grouping(NumeratorGrouping::Identical(Default::default()));
    assert!(matches!(
        generate(&model, &["Q"], &["Q", "G"], &grouped),
        Err(GenerationError::UnsupportedSplitLorentzSpaces { .. })
    ));
}

#[test]
fn total_loop_order_selects_loops_and_counterterm_insertions() {
    let model = example_model();
    let base = GenerationOptions::default()
        .threads(1)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .lorentz_spaces(LorentzSpaces::Split);
    // Loops 0 and 1 at total loop order 1: the one-loop graphs and the tree
    // graphs with one order-1 counterterm, without a vertex bound.
    let total = base
        .clone()
        .with_loop_count(0, 1)
        .unwrap()
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 1)))
        .with_graph_filter(orders(&[("QCD", 2), ("SRC", 0), ("DELTA", 0)]));
    let selected = generate(&model, &["G"], &["G"], &total).unwrap();
    let one_loop = base
        .clone()
        .with_loop_count(1, 1)
        .unwrap()
        .with_graph_filter(orders(&[("QCD", 2), ("CT", 0), ("SRC", 0), ("DELTA", 0)]));
    let one_loop = generate(&model, &["G"], &["G"], &one_loop).unwrap();
    let counterterms = base
        .clone()
        .with_graph_filter(orders(&[("QCD", 2), ("CT", 1)]));
    let counterterms = generate(&model, &["G"], &["G"], &counterterms).unwrap();
    assert_eq!(counterterms.diagrams.len(), 2, "CT1_GG and FCT1_GG");
    assert!(!one_loop.diagrams.is_empty());
    let expected: BTreeSet<DiagramId> =
        ids(&one_loop).union(&ids(&counterterms)).copied().collect();
    assert_eq!(ids(&selected), expected);
    // Two-loop graphs cannot reach total loop order 1 and are not enumerated.
    let wider = base
        .clone()
        .with_loop_count(0, 2)
        .unwrap()
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 1)))
        .with_graph_filter(orders(&[("QCD", 2), ("SRC", 0), ("DELTA", 0)]));
    assert_eq!(
        ids(&generate(&model, &["G"], &["G"], &wider).unwrap()),
        expected
    );

    // Total loop order 0 removes the counterterm rules before enumeration.
    let tree = base
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((0, 0)))
        .with_graph_filter(orders(&[("QCD", 2)]));
    assert!(
        generate(&model, &["G"], &["G"], &tree)
            .unwrap()
            .diagrams
            .is_empty()
    );
}

#[test]
fn role_counts_select_exactly_one_breaking_vertex() {
    let model = example_model();
    let base = split().with_loop_count(0, 1).unwrap();
    let breaking = base
        .clone()
        .with_graph_filter(GenerationFilter::RoleCounts(
            [(VertexRole::Breaking, (1, Some(1)))].into(),
        ))
        .with_graph_filter(orders(&[("QCD", 3), ("CT", 0)]));
    let by_role = generate(&model, &["ghG", "Q"], &["Q"], &breaking).unwrap();
    let by_order = base.with_graph_filter(orders(&[("QCD", 3), ("CT", 0), ("DELTA", 1)]));
    let by_order = generate(&model, &["ghG", "Q"], &["Q"], &by_order).unwrap();
    assert!(by_role.diagrams.len() > 1, "tree and one-loop insertions");
    assert_eq!(ids(&by_role), ids(&by_order));

    // A role with maximum zero is removed before enumeration.
    let finite_only = split()
        .with_graph_filter(GenerationFilter::RoleCounts(
            [(VertexRole::CtSingular, (0, Some(0)))].into(),
        ))
        .with_graph_filter(orders(&[("CT", 1)]));
    let result = generate(&model, &["G"], &["G"], &finite_only).unwrap();
    assert_eq!(result.diagrams.len(), 1);
    assert!(printed(&result)[0].contains("GC_FCT1_GG_L"));

    let invalid = split().with_graph_filter(GenerationFilter::RoleCounts(
        [(VertexRole::Source, (2, Some(1)))].into(),
    ));
    assert!(matches!(
        generate(&model, &["G"], &["G"], &invalid),
        Err(GenerationError::InvalidFilterRange { .. })
    ));
}

/// The BMHV spaces of a model's regularisation block.
fn bmhv_spaces(model: &Model) -> BmhvSpaces {
    let regularization = model.regularization().unwrap();
    BmhvSpaces::new(
        regularization.dimension.unwrap(),
        regularization.hat_dimension.unwrap(),
    )
    .unwrap()
}

/// Every word of a BMHV result is canonical: traces are evaluated, and a chain
/// that mixes spaces or carries gamma5 or a projector lists its barred
/// matrices, then its hatted ones, then at most one chiral matrix.
fn assert_canonical(expression: AtomView<'_>, spaces: &BmhvSpaces) {
    expression.visitor(&mut |node| {
        let AtomView::Fun(function) = node else {
            return true;
        };
        assert_ne!(function.get_symbol(), SPENSO_TAG.trace, "unevaluated trace in {expression}");
        // Spinor chains only; colour chains share the head.
        let spinor = |endpoint: Option<AtomView<'_>>| {
            matches!(endpoint, Some(AtomView::Fun(rep)) if rep.get_symbol().get_stripped_name() == "bis")
        };
        if function.get_symbol() != SPENSO_TAG.chain || !spinor(function.iter().next()) {
            return true;
        }
        // 0: barred, 1: hatted, 2: full, 3: chiral.
        let ranks: Vec<u8> = function
            .iter()
            .skip(2)
            .map(|factor| {
                let AtomView::Fun(matrix) = factor else {
                    panic!("unexpected chain factor {factor}");
                };
                if matrix.get_symbol() == AGS.gamma {
                    let argument = matrix.iter().nth(2).unwrap();
                    let space = spaces
                        .vector_space(argument)
                        .or_else(|| {
                            let AtomView::Fun(slot) = argument else { return None };
                            spaces.space(slot.iter().next()?)
                        })
                        .unwrap_or_else(|| panic!("unknown space of {factor}"));
                    match space {
                        LorentzSpace::Bar => 0,
                        LorentzSpace::Hat => 1,
                        LorentzSpace::Full => 2,
                    }
                } else if [AGS.gamma5, AGS.projp, AGS.projm].contains(&matrix.get_symbol()) {
                    3
                } else {
                    panic!("unexpected chain factor {factor}");
                }
            })
            .collect();
        let mixed = ranks.contains(&3) || (ranks.contains(&2) && ranks.iter().any(|r| *r < 2));
        if mixed || ranks.iter().any(|r| *r < 2) {
            assert!(!ranks.contains(&2), "full matrix in a BMHV word: {node}");
            assert!(ranks.is_sorted(), "non-canonical order: {node}");
            assert!(ranks.iter().filter(|r| **r == 3).count() <= 1, "two chiral matrices: {node}");
        }
        false
    });
}

#[test]
fn split_numerators_simplify_to_canonical_bmhv_form() {
    let model = example_model();
    let spaces = bmhv_spaces(&model);
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces))),
        color: Some(ColorSimplifySettings::default()),
        epsilon: true,
        ..Default::default()
    };
    let one_loop = split().with_loop_count(1, 1).unwrap();
    let cases = [
        // Delta_1: hatted slashes of the quark momenta with both projectors.
        (
            vec!["ghG", "Q"],
            vec!["Q"],
            split().with_graph_filter(orders(&[("DELTA", 1)])),
        ),
        // The two-point counterterms: full, barred and hatted structures,
        // barred and hatted leg indices through PiBar and PiHat.
        (
            vec!["G"],
            vec!["G"],
            split().with_graph_filter(orders(&[("CT", 1), ("CTPOLE", 1)])),
        ),
        // One loop with the barred chiral gauge coupling: quark loop, gluon and
        // ghost loops of the gluon self-energy.
        (
            vec!["G"],
            vec!["G"],
            one_loop.with_graph_filter(orders(&[("QCD", 2), ("CT", 0)])),
        ),
    ];
    let mut diagrams = 0;
    let mut embedded = 0;
    for (incoming, outgoing, options) in cases {
        let result = generate(&model, &incoming, &outgoing, &options).unwrap();
        assert!(!result.diagrams.is_empty());
        for diagram in &result.diagrams {
            let numerator = diagram.numerator();
            numerator.expression().visitor(&mut |node| {
                if let AtomView::Fun(function) = node
                    && [BMHV.bar, BMHV.hat].contains(&function.get_symbol())
                {
                    embedded += 1;
                }
                true
            });
            let simplified = numerator.simplify_algebra(&settings).unwrap();
            assert_canonical(simplified.expression().as_view(), &spaces);
            // The canonical form is a fixed point of the scheme.
            assert_eq!(simplified.simplify_algebra(&settings).unwrap(), simplified);
            diagrams += 1;
        }
    }
    assert!(diagrams >= 4, "{diagrams} diagrams");
    assert!(embedded > 0, "no embedding tensor in the split numerators");
}
