//! Gluon self-energies through GammaLoop's UV forest under the BMHV scheme (the
//! embedding of the loop momenta).
//!
//! a numerator whose summands carry the same free Lorentz indices, on a metric
//! in one summand and on vectors in another (`g^{ab} k.p` and `k^a p^b`,
//! present in every gluon self-energy), was refused by the embedding of split
//! loop momenta ("tensor summands do not have compatible tensor interfaces"):
//! the boundary wrote the metric with Vakint's head, which the embedding hid
//! behind an index-free alias. The unit tests of the embedding are in
//! `src/uv/lorentz_embed_tests.rs`; here are the graphs.
//!
//! Two forms of the built-in Standard Model are used, generated in process by
//! `feynkit-generator` with gluon, ghost and quark vertices only:
//! - four-dimensional slots (`LorentzSpaces::FourDimensional`), read by the
//!   scheme as barred: every loop momentum contracted with a vertex is split,
//!   so the embedding runs on every graph (the form of the refused case). The
//!   indices of the lines stand in dimension 4 as well: refused by name
//!   (`LorentzError::BarredLineIndex`) unless `barred_line_indices` is set;
//! - split spaces (`LorentzSpaces::Split`, the model given a `regularization`
//!   block in process): full slots in `d`, the d-dimensional theory.
//!
//! What is asserted: the graphs once refused are admitted; on the barred
//! one-loop graphs the physical projection of every BMHV key equals the
//! conventional key, and the class sum is the one-loop `Z_3` of Feynman gauge,
//! `(5/3) C_A` in units of `i g_s^2 / (16 pi^2)` times `(p^2 g^{ab} - p^a p^b)
//! delta^{AB}`; on the two-loop gluon self-energies of pure Yang-Mills in split
//! spaces every BMHV key equals the conventional one graph by graph (no hatted
//! object exists there, so the two schemes compute the same integrand) and no
//! key carries the tag.

use std::sync::Arc;

#[path = "helpers/by_value.rs"]
mod by_value;

use feynkit_generator::{
    GenerationFilter, GenerationOptions, LorentzSpaces, NumeratorGrouping, Process, VertexSelector,
};
use gammalooprs::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_},
    uv::{
        ApproximationType, BmhvSchemeSettings, BmhvSymbols, LorentzError,
        RenormalizationPrescriptionSettings, UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestEvaluation, ForestRequest, LaurentKeys, evaluate_forest},
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use linnet::half_edge::involution::EdgeIndex;
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

const SM: &str = include_str!("../../../assets/models/json/sm/sm.json");

/// The gluon, ghost and three- and four-gluon vertices of the built-in model.
const YANG_MILLS: [&str; 3] = ["V_35", "V_36", "V_37"];

/// The built-in model as it is (four-dimensional slots, no `regularization`
/// block) or with a `regularization` block (so that split spaces are known).
fn sm(regularized: bool) -> Model {
    let mut data: serde_json::Value = serde_json::from_str(SM).expect("the model is JSON");
    if regularized {
        data["schema_version"] = serde_json::json!(2);
        data["regularization"] = serde_json::json!({
            "scheme": "BMHV",
            "epsilon": "eps",
            "evanescent_tag": "eta",
            "dimension": "d",
            "hat_dimension": "dh",
            "renormalization_scale": "mu",
            "renormalization_scheme": "MSbar"
        });
    }
    Model::from_json(&data.to_string()).expect("the model loads")
}

/// The one-particle-irreducible gluon self-energies with `loops` loops and the
/// vertices `vertices` only.
fn gluon_self_energies(
    model: &Model,
    spaces: LorentzSpaces,
    vertices: &[&str],
    loops: usize,
    self_loops: bool,
) -> Vec<Graph> {
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)
        .unwrap()
        .allow_self_loops(self_loops)
        .projector(Atom::num(1))
        .numerator_grouping(NumeratorGrouping::None)
        .lorentz_spaces(spaces)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .with_graph_filter(GenerationFilter::VertexAllow(
            vertices
                .iter()
                .map(|name| VertexSelector::Name((*name).into()))
                .collect(),
        ))
        .threads(1);
    Process::new([21_i64], [21_i64])
        .generate_diagrams(Arc::new(model.clone()), &options)
        .expect("generation")
        .diagrams
        .into_iter()
        .map(|diagram| diagram.to_gamma_loop_graph(None, true).expect("a graph"))
        .collect()
}

fn pole_part() -> RenormalizationPrescriptionSettings {
    RenormalizationPrescriptionSettings {
        log_divergent: ApproximationType::PolePart,
        massive_power_divergent: ApproximationType::PolePart,
        massless_power_divergent: ApproximationType::PolePart,
        ..Default::default()
    }
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

/// The BMHV scheme; for the model without a `regularization` block (`named`)
/// the symbols are named and the barred lines of its four-dimensional slots
/// are admitted.
fn bmhv(named: bool) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: named.then(|| BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            barred_line_indices: named,
            ..Default::default()
        }),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn conventional() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn evaluate(graph: &Graph, model: &Model, settings: &UVgenerationSettings) -> ForestEvaluation {
    let mut graph = graph.clone();
    evaluate_forest(&mut graph, model, settings, &ForestRequest::default())
        .unwrap_or_else(|error| panic!("the forest refused a gluon self-energy: {error:?}"))
}

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

/// A canonical form for comparisons (Idenso's BMHV algebra, dot products,
/// canonical dummies), as in the slice of the Standard Model.
fn canonical(value: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).unwrap();
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let simplified =
        SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view()).unwrap())
            .unwrap()
            .simplify_algebra(&algebra)
            .unwrap()
            .to_dots()
            .unwrap()
            .canonize()
            .unwrap();
    cooking.uncook(simplified.expression().as_view()).expand()
}

/// The generator's factor heads (`AutG`, the fermion signs) by their values,
/// the strong couplings by their expressions (`GC_10 = -G`, `GC_11 = i G`,
/// `GC_12 = i G^2`).
fn with_values(value: &Atom) -> Atom {
    let mut value = value.clone();
    for head in [
        "AutG",
        "ExternalFermionOrderingSign",
        "InternalFermionLoopSign",
    ] {
        value = value
            .replace(function!(
                symbol!(format!("feynkit_generator_factor::{head}")),
                W_.x_
            ))
            .with(W_.x_);
    }
    let g = Atom::var(ufo("G"));
    let i = Atom::i();
    for (name, coupling) in [
        ("GC_10", -g.clone()),
        ("GC_11", &i * &g),
        ("GC_12", &i * g.pow(Atom::num(2))),
    ] {
        value = value.replace(Atom::var(ufo(name))).with(coupling);
    }
    value.expand()
}

/// Whether `value` has a Minkowski slot of the hatted dimension or a hatted
/// embedding `PiHat`.
fn hatted(value: AtomView<'_>) -> bool {
    let minkowski = Minkowski::selfless_symbol();
    let hat = Atom::var(ufo("dh"));
    let mut found = false;
    value.visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && ((function.get_symbol() == minkowski
                && function.iter().next() == Some(hat.as_view()))
                || function.get_symbol().get_stripped_name() == "PiHat")
        {
            found = true;
        }
        !found
    });
    found
}

/// The physical projection of a key: generator factors and couplings by their
/// values, terms with a hatted object dropped, full slots read in four
/// dimensions, then the canonical form (`PiBar` between four-dimensional
/// slots is the barred metric).
fn physical(value: &Atom) -> Atom {
    physical_terms(&with_values(&canonical(value)))
}

/// [`physical`] of a value already written term by term in the split basis
/// (a canonical key, e.g. the engine's keys decoded from their building
/// blocks): no canonical form before the projection.
fn physical_terms(value: &Atom) -> Atom {
    let value = value.expand();
    let terms: Vec<Atom> = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ => vec![value.clone()],
    };
    let mut kept = Atom::Zero;
    for term in terms {
        if !hatted(term.as_view()) {
            kept += term;
        }
    }
    let minkowski = Minkowski::selfless_symbol();
    for full in [Atom::var(GS.dim), Atom::var(ufo("d"))] {
        kept = kept
            .replace(function!(minkowski, full, W_.x___))
            .with(function!(minkowski, 4, W_.x___));
    }
    canonical(&kept)
}

/// The coefficients `(a, b)` of `value = a p^2 g^{ab} delta^{AB} + b p^a p^b
/// delta^{AB}` (a physical, canonical value) in units of
/// `i (16 pi^2)^-loops G^(2 loops)`, with `C_A` kept as `cas(2, coad(8))`;
/// panics on any other structure.
fn transverse_coefficients(value: &Atom, loops: i64) -> (Atom, Atom) {
    let gm = Atom::var(symbol!("uv_bmhv_gluon::GM"));
    let dc = Atom::var(symbol!("uv_bmhv_gluon::DC"));
    let p2 = Atom::var(symbol!("uv_bmhv_gluon::P2"));
    let pp = Atom::var(symbol!("uv_bmhv_gluon::PP"));
    let bar = |label: Atom| Minkowski {}.new_rep(4).to_symbolic([label]);
    let momentum = |label: Atom| function!(GS.external_mom, W_.n_, bar(label));
    let value = value
        .replace(function!(
            ETS.metric,
            bar(Atom::var(W_.x_)),
            bar(Atom::var(W_.y_))
        ))
        .with(gm.clone())
        .replace(function!(ETS.metric, W_.x_, W_.y_))
        .with(dc.clone())
        .replace(momentum(Atom::var(W_.x_)).pow(Atom::num(2)))
        .with(p2.clone())
        .replace(momentum(Atom::var(W_.x_)) * momentum(Atom::var(W_.y_)))
        .with(pp.clone())
        .replace(function!(
            GS.external_mom,
            W_.n_,
            Minkowski {}.new_rep(4).to_symbolic([])
        ))
        .with(Atom::Zero)
        .expand();
    let unit = Atom::i()
        * (Atom::num(16) * Atom::var(GS.pi).pow(Atom::num(2))).pow(Atom::num(-loops))
        * Atom::var(ufo("G")).pow(Atom::num(2 * loops));
    let scaled = (value / unit).expand();
    let a = scaled.coefficient(&(&p2 * &gm * &dc)).expand();
    let b = scaled.coefficient(&(&pp * &dc)).expand();
    let rest = (&scaled - &a * &p2 * &gm * &dc - &b * &pp * &dc).expand();
    assert!(rest.is_zero(), "a structure other than the gluon's: {rest}");
    (a, b)
}

fn casimir_adjoint() -> Atom {
    function!(
        symbol!("spenso::cas"),
        2,
        function!(symbol!("spenso::coad"), 8)
    )
}

/// The generator's factor heads by their values (the couplings kept: the
/// engine writes them in the model's input parameters, `helpers/by_value.rs`
/// converts the reference's coupling symbols the same way).
fn generator_heads(value: &Atom) -> Atom {
    let mut value = value.clone();
    for head in [
        "AutG",
        "ExternalFermionOrderingSign",
        "InternalFermionLoopSign",
    ] {
        value = value
            .replace(function!(
                symbol!(format!("feynkit_generator_factor::{head}")),
                W_.x_
            ))
            .with(W_.x_);
    }
    value.expand()
}

/// The BMHV keys `left` against the conventional keys `right` BY VALUE
/// through the engine's functions: key by key, the reference brought into
/// the engine's key form and the difference zero in its canonical form;
/// with `project`, both four-dimensional projections
/// (`by_value::four_dimensional`: hatted building blocks dropped).
fn assert_keys_equal(
    model: &Model,
    settings: &UVgenerationSettings,
    left: &LaurentKeys,
    right: &LaurentKeys,
    project: bool,
    what: &str,
) {
    let keys: std::collections::BTreeSet<_> = left.keys().chain(right.keys()).collect();
    for key in keys {
        let take =
            |keys: &LaurentKeys| generator_heads(&keys.get(key).cloned().unwrap_or(Atom::Zero));
        if project {
            // The physical projections by the test's own reduction
            // (`physical`: hatted objects dropped, open slots in four
            // dimensions, Idenso's canonical form): the BMHV key decoded from
            // the engine's building blocks (`by_value::decoded`; the written
            // key mixes barred and full open slots of one leg, which the
            // engine's canonical form does not take back), the reference's
            // couplings written in the input parameters by the engine.
            let bmhv = physical_terms(&with_values(&by_value::decoded(&take(left), ufo("dh"))));
            // The engine writes group invariants as numbers for the model's
            // gauge group (`blocks::numeric_group_invariants`, key form
            // `bmhv_blocks/2`): the reference through the same step.
            let group = gammalooprs::uv::blocks::ColourGroup::of_model(model)
                .unwrap()
                .expect("the model's gauge group");
            let reference = physical(
                &gammalooprs::uv::blocks::numeric_group_invariants(
                    &gammalooprs::uv::blocks::couplings_written_in_parameters(model, &take(right))
                        .unwrap(),
                    group,
                )
                .unwrap(),
            );
            let difference = canonical(&(&bmhv - &reference));
            assert!(
                difference.is_zero(),
                "{what}: key {key:?} physical projections differ by {difference}\n  BMHV {bmhv}\n  conventional {reference}"
            );
        } else {
            by_value::assert_value(
                settings,
                model,
                &take(left),
                &take(right),
                &format!("{what}: key {key:?} BMHV against conventional"),
            );
        }
    }
}

/// The smallest such graph: the one-loop gluon self-energy with two three-gluon
/// vertices in barred slots was refused by the embedding. Every one-loop
/// Yang-Mills graph in barred slots is admitted; the physical projection of
/// each BMHV key equals the conventional key of the same graph; the BMHV keys
/// are local; the class sum is the one-loop `Z_3` of Feynman gauge, `(5/3)
/// C_A`, transverse.
#[test]
fn bmhv_one_loop_gluon_self_energies_in_barred_slots() {
    test_initialise().unwrap();
    let model = sm(false);
    let graphs = gluon_self_energies(&model, LorentzSpaces::FourDimensional, &YANG_MILLS, 1, true);
    assert_eq!(graphs.len(), 3, "ghost loop, gluon loop, gluon tadpole");
    let mut sum = Atom::Zero;
    for (index, graph) in graphs.iter().enumerate() {
        let scheme = evaluate(graph, &model, &bmhv(true));
        let reference = evaluate(graph, &model, &conventional());
        assert!(
            !(scheme.checks.auxiliary_mass
                || scheme.checks.logarithm
                || scheme.checks.master_constant
                || scheme.checks.float),
            "graph {index}: {:?}",
            scheme.checks
        );
        assert_keys_equal(
            &model,
            &bmhv(true),
            &scheme.keys,
            &reference.keys,
            true,
            &format!("graph {index}"),
        );
        assert!(
            scheme.keys.keys().all(|key| *key == (0, 1)),
            "graph {index}: keys {:?}",
            scheme.keys.keys().collect::<Vec<_>>()
        );
        // The class sum of the physical projections, read on the reference
        // keys (full objects, which `transverse_coefficients` parses): equal
        // by value to the BMHV projections, asserted just above.
        for value in reference.keys.values() {
            sum += physical(value);
        }
    }
    let (a, b) = transverse_coefficients(&canonical(&sum), 1);
    let expected = Atom::num((5, 3)) * casimir_adjoint();
    assert!((&a - &expected).expand().is_zero(), "one-loop Z_3: {a}");
    assert!(
        (&b + &expected).expand().is_zero(),
        "one-loop Z_3, p^a p^b: {b}"
    );
}

/// The one-loop Yang-Mills graphs in split spaces are admitted without
/// `barred_line_indices`; every BMHV key equals the conventional key of the
/// same graph.
/// A control: the graphs were admitted and had these keys before the refusal of a barred index of a line.
#[test]
fn bmhv_one_loop_gluon_self_energies_in_split_spaces() {
    test_initialise().unwrap();
    let model = sm(true);
    let graphs = gluon_self_energies(&model, LorentzSpaces::Split, &YANG_MILLS, 1, true);
    assert_eq!(graphs.len(), 3, "ghost loop, gluon loop, gluon tadpole");
    for (index, graph) in graphs.iter().enumerate() {
        assert_keys_equal(
            &model,
            &bmhv(false),
            &evaluate(graph, &model, &bmhv(false)).keys,
            &evaluate(graph, &model, &conventional()).keys,
            false,
            &format!("graph {index}"),
        );
    }
}

/// The refusal of `graph`, which must be a [`LorentzError`].
fn refusal(graph: &Graph, model: &Model, settings: &UVgenerationSettings) -> LorentzError {
    let mut graph = graph.clone();
    match evaluate_forest(&mut graph, model, settings, &ForestRequest::default()) {
        Ok(evaluation) => panic!("admitted with keys {:?}", evaluation.keys),
        Err(error) => error
            .chain()
            .find_map(|cause| cause.downcast_ref::<LorentzError>())
            .unwrap_or_else(|| panic!("not a LorentzError: {error:?}"))
            .clone(),
    }
}

/// The one-loop Yang-Mills graphs in split spaces, every line index in the full
/// dimension, with one index of the propagator of line 2 (half-edges 2 and 3;
/// the lines 0 and 1 are the external legs) moved to dimension 4: the refusal
/// names the line and the slot. The ghost loop has no Lorentz index on its
/// lines. The graphs in four-dimensional slots are refused at their first
/// vertex.
#[test]
fn bmhv_refuses_a_line_index_in_dimension_four_by_name() {
    test_initialise().unwrap();
    let model = sm(true);
    let slot =
        |dimension: Atom| Minkowski {}.to_symbolic([dimension, function!(GS.hedgeaind, 2, 1)]);
    let (full, barred) = (slot(Atom::var(ufo("d"))), slot(Atom::num(4)));
    let expected = LorentzError::BarredLineIndex {
        site: "edge 2".into(),
        slot: barred.to_canonical_string(),
    };
    let mut planted = 0;
    for mut graph in gluon_self_energies(&model, LorentzSpaces::Split, &YANG_MILLS, 1, true) {
        let numerator = &mut graph.underlying[EdgeIndex::from(2)].num.value;
        if !numerator.contains(full.as_view()) {
            continue;
        }
        *numerator = numerator.replace(full.clone()).with(barred.clone());
        assert_eq!(refusal(&graph, &model, &bmhv(false)), expected);
        planted += 1;
    }
    assert_eq!(planted, 2, "gluon loop and gluon tadpole");

    let model = sm(false);
    let mut settings = bmhv(true);
    settings
        .lorentz_scheme
        .bmhv_settings_mut()
        .expect("the BMHV scheme")
        .barred_line_indices = false;
    let graphs = gluon_self_energies(&model, LorentzSpaces::FourDimensional, &YANG_MILLS, 1, true);
    let mut sites: Vec<String> = graphs
        .iter()
        .map(|graph| match refusal(graph, &model, &settings) {
            LorentzError::BarredLineIndex { site, .. } => site,
            other => panic!("refused for another reason: {other}"),
        })
        .collect();
    sites.sort();
    assert_eq!(sites, ["vertex V_35", "vertex V_36", "vertex V_37"]);
}

/// The one-loop Yang-Mills graphs in split spaces with a factor at line 2 that the scheme does not read: the inverse of a
/// scalar product, and a declared scalar with an embedding. The refusal names the line, the place and the part.
#[test]
fn bmhv_refuses_a_tensor_in_a_scalar_or_in_a_denominator_by_name() {
    test_initialise().unwrap();
    let model = sm(true);
    let d = Atom::var(ufo("d"));
    let momentum = function!(GS.emr_mom, 2, Minkowski {}.to_symbolic([d.clone()]));
    let slot = Minkowski {}.to_symbolic([d, Atom::var(symbol!("uv_bmhv_gluon::a"))]);
    let factors = [
        (
            "a denominator, or a power that is no natural number",
            function!(SPENSO_TAG.dot, &momentum, &momentum).pow(-1),
        ),
        (
            "the data of a scalar",
            function!(
                symbol!("uv_bmhv_gluon::F"; Scalar),
                function!(BMHV.hat, &slot, &slot)
            ),
        ),
    ];
    for (place, factor) in &factors {
        let graphs = gluon_self_energies(&model, LorentzSpaces::Split, &YANG_MILLS, 1, true);
        assert!(!graphs.is_empty());
        for mut graph in graphs {
            let numerator = &mut graph.underlying[EdgeIndex::from(2)].num.value;
            *numerator = &*numerator * factor;
            let expected = LorentzError::UnreadTensor {
                site: "edge 2".into(),
                place,
                part: factor.to_canonical_string(),
            };
            assert_eq!(refusal(&graph, &model, &bmhv(false)), expected);
        }
    }
}

/// A colour index in the data of a declared scalar, `F(T(coad(8, c), coad(8, c)))`, in the numerator of a vertex is refused
/// by the admission too. The algebra behind it would refuse the index, but the steps between them give a summed index
/// another name wherever it stands.
#[test]
fn bmhv_refuses_a_colour_index_in_the_data_of_a_scalar_by_name() {
    test_initialise().unwrap();
    let model = sm(true);
    let c = idenso::coad!(8, symbol!("uv_bmhv_gluon::c"));
    let tensor = SPENSO_TAG.tensor_symbol("uv_bmhv_gluon::T");
    let factor = function!(
        symbol!("uv_bmhv_gluon::F"; Scalar),
        function!(tensor, &c, &c)
    );
    let graphs = gluon_self_energies(&model, LorentzSpaces::Split, &["V_36"], 1, false);
    assert_eq!(graphs.len(), 1);
    let mut graph = graphs[0].clone();
    let (_, _, vertex) = graph.underlying.iter_nodes_mut().next().expect("a vertex");
    vertex.num.value = &vertex.num.value * &factor;
    let expected = LorentzError::UnreadTensor {
        site: "vertex V_36".into(),
        place: "the data of a scalar",
        part: factor.to_canonical_string(),
    };
    assert_eq!(refusal(&graph, &model, &bmhv(false)), expected);
}

/// A scalar product in the data of a declared scalar, in each weight of the graph: the admission of the numerators does not
/// read the weights, the test of the weights finds the tensor in the data.
#[test]
fn bmhv_refuses_a_tensor_in_a_scalar_of_a_weight_by_name() {
    test_initialise().unwrap();
    let model = sm(true);
    let momentum = function!(
        GS.external_mom,
        0,
        Minkowski {}.to_symbolic([Atom::var(ufo("d"))])
    );
    let factor = function!(
        symbol!("uv_bmhv_gluon::F"; Scalar),
        function!(SPENSO_TAG.dot, &momentum, &momentum)
    );
    let graphs = gluon_self_energies(&model, LorentzSpaces::Split, &["V_36"], 1, false);
    for weight in ["projector", "numerator_prefactor", "overall_factor"] {
        let mut graph = graphs[0].clone();
        let place = match weight {
            "projector" => &mut graph.global_prefactor.projector,
            "numerator_prefactor" => &mut graph.global_prefactor.num,
            _ => &mut graph.overall_factor,
        };
        *place = &*place * &factor;
        let expected = LorentzError::DimensionInPrefactor {
            weight: weight.into(),
            class: "tensor".into(),
        };
        assert_eq!(refusal(&graph, &model, &bmhv(false)), expected);
    }
}

/// The recorded case: the two-loop gluon self-energies with four three-gluon
/// vertices only (no self loops) in barred slots, a gluon bubble inside a gluon
/// loop. Both were refused by the embedding; both are admitted now, with local
/// keys at `eta^0` and `eps^-1`, `eps^-2`.
#[test]
#[ignore = "slow: two-loop gluon forests under the BMHV scheme"]
fn bmhv_two_loop_three_gluon_self_energies_in_barred_slots() {
    test_initialise().unwrap();
    let model = sm(false);
    let graphs = gluon_self_energies(&model, LorentzSpaces::FourDimensional, &["V_36"], 2, false);
    assert_eq!(graphs.len(), 2);
    for (index, graph) in graphs.iter().enumerate() {
        let scheme = evaluate(graph, &model, &bmhv(true));
        assert!(
            !(scheme.checks.auxiliary_mass
                || scheme.checks.logarithm
                || scheme.checks.master_constant
                || scheme.checks.float),
            "graph {index}: {:?}",
            scheme.checks
        );
        assert!(
            scheme.keys.contains_key(&(0, 2)) && scheme.keys.contains_key(&(0, 1)),
            "graph {index}: keys {:?}",
            scheme.keys.keys().collect::<Vec<_>>()
        );
    }
}

/// The two-loop gluon self-energies of pure Yang-Mills (gluon and ghost loops,
/// three- and four-gluon vertices, self loops included: 16 graphs) in split
/// spaces: every slot is full, so no hatted object exists and the BMHV forest
/// computes the conventional integrand. Every key equals the conventional one
/// graph by graph, exactly, and no key carries the tag.
#[test]
#[ignore = "slow: 16 two-loop gluon forests in two schemes"]
fn bmhv_equals_conventional_on_two_loop_yang_mills_gluon_self_energies() {
    test_initialise().unwrap();
    let model = sm(true);
    let graphs = gluon_self_energies(&model, LorentzSpaces::Split, &YANG_MILLS, 2, true);
    assert_eq!(graphs.len(), 16);
    for (index, graph) in graphs.iter().enumerate() {
        let scheme = evaluate(graph, &model, &bmhv(false));
        let reference = evaluate(graph, &model, &conventional());
        // Keys are written without zero keys (`canonical_keys`).
        for key in scheme.keys.keys() {
            assert!(key.0 == 0, "graph {index}: tagged key {key:?}");
        }
        assert_keys_equal(
            &model,
            &bmhv(false),
            &scheme.keys,
            &reference.keys,
            false,
            &format!("graph {index}"),
        );
    }
}

/// Two-loop gluon self-energies of QCD with one quark flavour in split spaces
/// whose forest met it (a quark loop inside a gluon loop, and a quark loop with
/// a gluon across it, positions 14 and 19 of the generation): admitted, keys
/// local.
#[test]
#[ignore = "slow: two-loop quark-loop forests under the BMHV scheme"]
fn bmhv_two_loop_quark_loop_gluon_self_energies_are_admitted() {
    test_initialise().unwrap();
    let model = sm(true);
    let graphs = gluon_self_energies(
        &model,
        LorentzSpaces::Split,
        &["V_35", "V_36", "V_37", "V_74"],
        2,
        true,
    );
    assert_eq!(graphs.len(), 23);
    for index in [14, 19] {
        let scheme = evaluate(&graphs[index], &model, &bmhv(false));
        assert!(
            !(scheme.checks.auxiliary_mass
                || scheme.checks.logarithm
                || scheme.checks.master_constant
                || scheme.checks.float),
            "graph {index}: {:?}",
            scheme.checks
        );
    }
}
