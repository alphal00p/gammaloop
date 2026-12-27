//! Lib tests of the records of the forest evaluation: the diagnostic setting
//! `root_extra_taylor_order` (reaches the Taylor step of the root only, leaves
//! the default settings' text unchanged, refused by the counterterm cache),
//! the depth margin of the wood and of a BMHV node, the check flags, the
//! capabilities, the numerator record at tag zero, the degree of the elements
//! of one-loop QED graphs, and the depth convergence of two pinned QCD
//! forests.

use std::{collections::BTreeMap, path::PathBuf, sync::Arc};

use eyre::{Result, eyre};
use idenso::representations::Bispinor;
use linnet::half_edge::subgraph::{SuBitGraph, SubSetLike, SubSetOps};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder},
    function, parse, symbol,
};

use crate::{
    finalized_runtime_dot,
    graph::{Graph, feynman_graph::FeynmanGraph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    utils::{GS, W_, load_generic_model},
    uv::{
        ApproximationType, BmhvSchemeSettings, BmhvSymbols, LorentzError,
        RenormalizationPrescriptionSettings, Spinney, UVgenerationSettings, UltravioletGraph,
        UvLorentzScheme,
        approx::{
            CutStructure, UVCtx,
            local_4d::{Full4dCts, root_extra_taylor_order, uv_limit},
        },
        evaluation::{
            ElementRecord, ForestRequest, LaurentKeys, evaluate_forest, evaluate_forest_with_depth,
        },
        admission::{AdmissionContext, Ghost, Scheme, ValidatedLoops, master_constants_found_in},
        hedge_poset::{ForestNode, Wood as HedgePosetWood},
        lorentz::LorentzCtx,
        orchestrator::apply_depth_margin,
        records::{
            C12Case, C12Check, C12Failure, C12Witness, ForestChecks, c12_witness, capabilities,
            capabilities_of, checks_on_canonical_keys,
        },
        rstar::CountertermCache,
        settings::{CTIdentifier, VakintSettings},
    },
};

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

fn pole_part() -> RenormalizationPrescriptionSettings {
    RenormalizationPrescriptionSettings {
        log_divergent: ApproximationType::PolePart,
        massive_power_divergent: ApproximationType::PolePart,
        massless_power_divergent: ApproximationType::PolePart,
        ..Default::default()
    }
}

/// BMHV with the toy model's `regularization` block.
fn toy_bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings::default()),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

/// BMHV with symbols named in the settings (models without a
/// `regularization` block).
fn named_bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: Some(BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            ..Default::default()
        }),
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn conventional_pole_part() -> UVgenerationSettings {
    UVgenerationSettings {
        renormalization_prescription: pole_part(),
        vakint: rustred(),
        ..Default::default()
    }
}

fn resource(path: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/resources/uv_bmhv")
        .join(path)
}

fn toy_model() -> Result<Model> {
    Ok(Model::from_json(&std::fs::read_to_string(resource(
        "toy_two_loop/toy_model.json",
    ))?)?)
}

/// A toy DOT graph with the vertex rules of its `int_id`s restored (the DOT
/// reader drops them when a vertex has a `num`).
fn toy_graph(path: &str, model: &Model) -> Result<Graph> {
    let dot = std::fs::read_to_string(resource(path))?;
    let mut graphs: Vec<Graph> = dot.as_str().into_finalized_runtime_graph(model)?;
    let mut graph = graphs.remove(0);
    let mut rules = BTreeMap::new();
    for line in dot.lines() {
        let line = line.trim();
        let (Some(open), Some(start)) = (line.find(" ["), line.find("int_id=\"")) else {
            continue;
        };
        if line[..open].contains("->") {
            continue;
        }
        let rest = &line[start + 8..];
        rules.insert(
            line[..open].trim().to_owned(),
            rest[..rest.find('"').unwrap()].to_owned(),
        );
    }
    for (_, _, vertex) in graph.underlying.iter_nodes_mut() {
        if let Some(rule) = rules.get(&vertex.name.value) {
            vertex.vertex_rule = Some(model.vertex_rule_id(rule)?);
        }
    }
    Ok(graph)
}

fn edge_ids(graph: &Graph, subgraph: &SuBitGraph) -> Vec<usize> {
    let mut edges: Vec<usize> = graph
        .underlying
        .iter_edges_of(subgraph)
        .filter(|(pair, _, _)| pair.is_paired())
        .map(|(_, edge, _)| usize::from(edge))
        .collect();
    edges.sort_unstable();
    edges
}

/// The local counterterm of one node (`current` over `given`) of the toy's
/// graph (a) under `settings`.
fn local_counterterm(
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
    current: &Spinney,
    given: &Spinney,
) -> Result<(Atom, i64)> {
    let ctx = UVCtx::new(graph, model, settings);
    let current = ForestNode {
        spinney: current,
        topo_order: 0,
    };
    let given = ForestNode {
        spinney: given,
        topo_order: 0,
    };
    let local = uv_limit(
        &Full4dCts::from_counterterm_product(Atom::one(), 0),
        &ctx,
        &current,
        &given,
        &current,
        &given,
    )?;
    Ok((
        local.atom().expand(),
        root_extra_taylor_order(&ctx, &current),
    ))
}

/// (iii-a) `root_extra_taylor_order` reaches the two truncations of the
/// Taylor step (the truncated contraction and the series) at the root only:
/// on graph (a) of the toy the child's local counterterm is the same at
/// orders 0 and 2, the root's gains the terms of soft weight up to two more.
#[test]
fn root_extra_taylor_order_reaches_the_root_only() -> Result<()> {
    test_initialise()?;
    let model = toy_model()?;
    let graph = toy_graph("toy_two_loop/graph_a.dot", &model)?;
    let root = graph.full_filter();
    let catalogue =
        graph.classified_spinneys(&root, &model, &toy_bmhv(), &graph.loop_momentum_basis)?;
    let child = catalogue
        .iter()
        .find(|spinney| edge_ids(&graph, spinney.filter()) == [4, 5])
        .ok_or_else(|| eyre!("graph (a) has its child"))?;
    let whole = catalogue
        .iter()
        .find(|spinney| graph.n_loops(spinney.filter()) == 2)
        .ok_or_else(|| eyre!("graph (a) is divergent"))?;
    let empty = Spinney::empty(&graph);
    let order = |extra: u32| UVgenerationSettings {
        root_extra_taylor_order: extra,
        ..toy_bmhv()
    };
    let (child_0, child_extra_0) = local_counterterm(&graph, &model, &order(0), child, &empty)?;
    let (child_2, child_extra_2) = local_counterterm(&graph, &model, &order(2), child, &empty)?;
    assert_eq!(
        (child_extra_0, child_extra_2),
        (0, 0),
        "a child is not the root"
    );
    assert!(!child_0.is_zero());
    assert_eq!(
        (&child_2 - &child_0).expand(),
        Atom::Zero,
        "the child is unchanged by the root's extra order"
    );
    let (root_0, root_extra_0) = local_counterterm(&graph, &model, &order(0), whole, &empty)?;
    let (root_2, root_extra_2) = local_counterterm(&graph, &model, &order(2), whole, &empty)?;
    assert_eq!(
        (root_extra_0, root_extra_2),
        (0, 2),
        "the root takes the setting"
    );
    assert!(
        !(&root_2 - &root_0).expand().is_zero(),
        "the root's local counterterm gains the extra orders"
    );
    Ok(())
}

/// The derived `Debug` text of the settings as it was before the Lorentz
/// scheme and the diagnostic order existed (the mirror of the base's struct).
mod base {
    use crate::uv::{
        RenormalizationPrescriptionSettings, UVOrchestrator,
        settings::{FinalIntegrandDimension, VakintSettings},
    };

    #[derive(Debug)]
    #[allow(dead_code)]
    pub(super) struct UVgenerationSettings {
        pub softct: bool,
        pub generate_integrated: bool,
        pub subtract_uv: bool,
        pub final_integrand: FinalIntegrandDimension,
        pub add_marker: bool,
        pub keep_marker: bool,
        pub inner_products: bool,
        pub orchestrator: UVOrchestrator,
        pub renormalization_prescription: RenormalizationPrescriptionSettings,
        pub vakint: VakintSettings,
    }
}

fn base_mirror(settings: &UVgenerationSettings) -> base::UVgenerationSettings {
    base::UVgenerationSettings {
        softct: settings.softct,
        generate_integrated: settings.generate_integrated,
        subtract_uv: settings.subtract_uv,
        final_integrand: settings.final_integrand.clone(),
        add_marker: settings.add_marker,
        keep_marker: settings.keep_marker,
        inner_products: settings.inner_products,
        orchestrator: settings.orchestrator,
        renormalization_prescription: settings.renormalization_prescription.clone(),
        vakint: settings.vakint.clone(),
    }
}

/// The new field leaves the serialisation and the `Debug` text (a cache key
/// of R*) of every settings object with its default value unchanged: the
/// `Debug` text equals the derived text of the fields that existed before
/// it (and before the Lorentz scheme), in both forms; a non-zero order is
/// named in both and round-trips through serde.
#[test]
fn the_diagnostic_order_leaves_the_default_settings_text_unchanged() -> Result<()> {
    test_initialise()?;
    for settings in [UVgenerationSettings::default(), conventional_pole_part()] {
        assert_eq!(
            format!("{settings:?}"),
            format!("{:?}", base_mirror(&settings))
        );
        assert_eq!(
            format!("{settings:#?}"),
            format!("{:#?}", base_mirror(&settings))
        );
        let json = serde_json::to_string(&settings)?;
        assert!(!json.contains("root_extra_taylor_order"), "{json}");
    }
    let diagnostic = UVgenerationSettings {
        root_extra_taylor_order: 2,
        ..conventional_pole_part()
    };
    assert!(format!("{diagnostic:?}").ends_with(", root_extra_taylor_order: 2 }"));
    let json = serde_json::to_string(&diagnostic)?;
    assert!(json.contains("\"root_extra_taylor_order\":2"), "{json}");
    let back: UVgenerationSettings = serde_json::from_str(&json)?;
    assert_eq!(back, diagnostic);
    Ok(())
}

fn scalar_sunrise(model: &Model) -> Result<Graph> {
    let graph: Graph = finalized_runtime_dot!(
        digraph sunrise {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=3 sink="{ufo_order:0}"];
            B:1 -> e [id=4 source="{ufo_order:0}"];
            A -> B [id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:3}" sink="{ufo_order:3}"];
        }, model
    )?;
    Ok(graph)
}

/// The one-loop bubble and the three-loop banana of the scalar model (the forms of `uv::tests`),
/// beside [`scalar_sunrise`].
fn scalar_bubble_and_banana(model: &Model) -> Result<(Graph, Graph)> {
    let bubble: Graph = finalized_runtime_dot!(
        digraph bubble {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=3 sink="{ufo_order:0}"];
            B:1 -> e [id=2 source="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=0 source="{ufo_order:2}" sink="{ufo_order:2}"];
        }, model
    )?;
    let banana: Graph = finalized_runtime_dot!(
        digraph banana {
            graph [projector=1];
            node [num=1];
            edge [particle="scalar_1" num=1];
            e [style=invis];
            e -> A:0 [id=5 sink="{ufo_order:0}"];
            B:1 -> e [id=4 source="{ufo_order:0}"];
            A -> B [id=1 lmb_id=0 source="{ufo_order:1}" sink="{ufo_order:1}"];
            A -> B [id=2 lmb_id=1 source="{ufo_order:2}" sink="{ufo_order:2}"];
            A -> B [id=3 lmb_id=2 source="{ufo_order:3}" sink="{ufo_order:3}"];
            A -> B [id=0 source="{ufo_order:4}" sink="{ufo_order:4}"];
        }, model
    )?;
    Ok((bubble, banana))
}

/// C1 takes the VALIDATED loop count from the graph itself (`ValidatedLoops::of_graph`), never from a key, a text
/// or a store header, and under the tagged ghost-zero context admits `zeta(3)` only at (L = 3, (0, 1)): the
/// three-loop banana admits it in its simple pole `(0, 1)` and nowhere else; the two-loop sunrise and the one-loop
/// bubble admit it nowhere; without a context nothing is admitted.
#[test]
fn c1_reads_the_validated_loop_count_of_the_graph() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let (bubble, banana) = scalar_bubble_and_banana(&model)?;
    let sunrise = scalar_sunrise(&model)?;
    let zeta3 = &parse!("records_test::p^2") * symbolica::transcendental::zeta().call(3);
    for (name, graph, loops) in [("bubble", &bubble, 1), ("sunrise", &sunrise, 2), ("banana", &banana, 3)] {
        let validated = ValidatedLoops::of_graph(graph)?;
        assert_eq!(validated.get(), loops, "{name}");
        let ctx = Some(AdmissionContext::stated(Scheme::Tagged, validated.get(), Ghost::Zero));
        for r in 0..=1 {
            for k in 1..=3 {
                let keys = LaurentKeys::from([((r, k), zeta3.clone())]);
                assert_eq!(
                    ForestChecks::of_keys_in(&keys, false, ctx).master_constant,
                    (loops, r, k) != (3, 0, 1),
                    "{name}: zeta(3) at ({r}, {k})"
                );
                assert!(ForestChecks::of_keys(&keys).master_constant, "{name}: no context, ({r}, {k})");
            }
        }
    }
    Ok(())
}

/// The canonical keys (the evidence field computed on the keys as written): `checks` and
/// `master_constants_found` read the SAME canonical keys. A master constant on terms that cancel as values (the
/// canonical form removes them) raises no flag there and is not listed, although the keys as written raise the
/// flag and hold it.
#[test]
fn master_constants_found_reads_the_canonical_keys_that_checks_reads() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let dh = symbol!("UFO::dh");
    let index = |name: &str| Atom::var(symbol!(&format!("uv_records::{name}")));
    let hat = |name: &str| Minkowski {}.new_rep(dh).to_symbolic([index(name)]);
    let q = |slot: Atom| function!(GS.emr_mom, 3, slot);
    let cancelling = q(hat("a")) * q(hat("a")) - q(hat("b")) * q(hat("b"));
    let zeta3 = symbolica::transcendental::zeta().call(3);
    let keys = LaurentKeys::from([((1, 1), &zeta3 * &cancelling)]);
    let two = Some(AdmissionContext::stated(Scheme::Tagged, 2, Ghost::One));
    let read = |_: u32, k: u32| k >= 1;
    assert!(ForestChecks::of_keys_in(&keys, false, two).master_constant, "precondition: flagged as written");
    assert!(!master_constants_found_in(&keys, read).is_empty(), "precondition: listed as written");
    let canonical = lorentz.canonical_keys(&keys)?;
    assert!(
        master_constants_found_in(&canonical, read).is_empty(),
        "precondition: the canonical form removes the terms: {canonical:?}"
    );
    let mut fallbacks = 0;
    let (checks, found) = checks_on_canonical_keys(&lorentz, &keys, two, &mut fallbacks);
    assert_eq!(fallbacks, 0, "the canonical form was computed");
    assert!(checks.is_clean(), "{checks:?}");
    assert!(found.is_empty(), "the evidence field reads the canonical keys: {found:?}");
    Ok(())
}

/// The validated loop count (`ValidatedLoops::of_graph`, the count C1 admits by and the record's `loops`) is the
/// full filter's cycle number on the bubble, the sunrise and the three-loop banana; a graph whose loop momentum
/// basis lacks a loop edge is refused by name, both counts named.
#[test]
fn the_validated_loops_or_refused_by_name() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let (bubble, banana) = scalar_bubble_and_banana(&model)?;
    let sunrise = scalar_sunrise(&model)?;
    for (name, graph, loops) in [("bubble", &bubble, 1), ("sunrise", &sunrise, 2), ("banana", &banana, 3)] {
        assert_eq!(ValidatedLoops::of_graph(graph).map(ValidatedLoops::get), Ok(loops), "{name}");
        assert_eq!(graph.loop_momentum_basis.loop_edges.len(), loops as usize, "{name}");
    }
    let mut short = banana.clone();
    short.loop_momentum_basis.loop_edges.pop();
    let differ = ValidatedLoops::of_graph(&short).unwrap_err();
    assert_eq!((differ.typed, differ.basis), (3, 2));
    let text = differ.to_string();
    assert!(
        text.contains("typed loop count 3") && text.contains("(2 loop edges)") && text.contains("(refused)"),
        "{text}"
    );
    Ok(())
}

/// The counterterm cache refuses a non-zero `root_extra_taylor_order` by
/// name under the conventional scheme too (a child filled "as root" would be
/// over-expanded), before any lookup.
#[test]
fn the_counterterm_cache_refuses_a_root_extra_taylor_order() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_sunrise(&model)?;
    let support = graph
        .no_dummy()
        .subtract(&graph.external_filter::<SuBitGraph>());
    let vakint = vakint::Vakint::new()?;
    let cache = CountertermCache::default();
    let settings = UVgenerationSettings {
        root_extra_taylor_order: 2,
        ..conventional_pole_part()
    };
    let error = cache
        .counterterm(&graph, &support, &model, &vakint, &settings)
        .unwrap_err();
    assert_eq!(
        error.downcast_ref::<LorentzError>(),
        Some(&LorentzError::CacheNeedsRootTaylorOrderZero(2))
    );
    assert_eq!(cache.stats().misses, 0, "the refusal precedes every lookup");
    Ok(())
}

/// (iv) The depth margin reaches the wood's Vakint settings: conventional
/// `L + 1 + margin` terms, BMHV `L + margin`; a BMHV node asks for the wood's
/// number less its children's loops, a conventional node for the wood's.
#[test]
fn the_depth_margin_reaches_the_wood() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let graph = scalar_sunrise(&model)?;
    let settings = conventional_pole_part();
    let shipped = HedgePosetWood::new(CutStructure::empty(&graph), &graph, &model, &settings)?
        .vakint_settings
        .number_of_terms_in_epsilon_expansion;
    assert_eq!(shipped, 3, "the wood's own depth: two loops plus one");
    for (scheme, margin, expected) in [
        (conventional_pole_part(), 0, 3),
        (conventional_pole_part(), 1, 4),
        (named_bmhv(), 0, 2),
        (named_bmhv(), 1, 3),
        (named_bmhv(), 2, 4),
    ] {
        let mut vakint = settings.vakint.true_settings();
        vakint.number_of_terms_in_epsilon_expansion = shipped;
        apply_depth_margin(&mut vakint, &scheme, margin);
        assert_eq!(
            vakint.number_of_terms_in_epsilon_expansion,
            expected,
            "{} margin {margin}",
            scheme.lorentz_scheme.name()
        );
    }
    let mut wood = settings.vakint.true_settings();
    wood.number_of_terms_in_epsilon_expansion = 4;
    let bmhv = LorentzCtx::new(&named_bmhv(), &model)?;
    let node = bmhv
        .node_vakint_settings(&wood, 1)
        .ok_or_else(|| eyre!("a BMHV node has its own depth"))?;
    assert_eq!(node.number_of_terms_in_epsilon_expansion, 3);
    assert!(
        LorentzCtx::new(&settings, &model)?
            .node_vakint_settings(&wood, 1)
            .is_none()
    );
    Ok(())
}

/// (vii) The check flags fire on synthetic pole keys (an auxiliary mass, a
/// floating-point number, a RustRed constant, a logarithm, `EulerGamma`) and
/// not on a finite key or a local pole key; the capabilities of the shipped
/// data are three loops.
#[test]
fn checks_and_capabilities() -> Result<()> {
    test_initialise()?;
    let keys = |key: (u32, u32), value: Atom| LaurentKeys::from([(key, value)]);
    let local = keys((1, 2), parse!("p^2/72 + pi^2"));
    assert!(ForestChecks::of_keys(&local).is_clean());
    let mass = keys((1, 1), Atom::var(GS.m_uv_vacuum).pow(2));
    assert!(ForestChecks::of_keys(&mass).auxiliary_mass);
    let expansion = keys((0, 1), Atom::var(GS.m_uv_expansion).pow(2));
    assert!(ForestChecks::of_keys(&expansion).auxiliary_mass);
    let float = keys(
        (0, 1),
        Atom::num(symbolica::domains::float::Float::parse("0.5", Some(64)).unwrap()),
    );
    assert!(ForestChecks::of_keys(&float).float, "{float:?}");
    let constant = keys(
        (0, 2),
        function!(symbol!("vakint::RustRedConstant"), Atom::num(3)),
    );
    assert!(ForestChecks::of_keys(&constant).master_constant);
    let euler = keys((1, 1), Atom::var(symbol!("vakint::EulerGamma")));
    assert!(ForestChecks::of_keys(&euler).master_constant);
    // mu_join (k1): the FUNCTION heads of Vakint's exact constants in a pole key are master constants (the
    // integration test records_disjoint_pair_under_the_role_rule holds vakint::HI in its pole key (r 1, k 1)); a
    // finite key is not read; Symbolica's sqrt (a head of the model's couplings) is not a master constant
    let s = &vakint::symbols::S;
    let point = Atom::var(s.om1);
    for head in crate::uv::records::vakint_constant_heads() {
        let value = function!(head, Atom::num(2), point.clone()) * parse!("p^2");
        assert!(
            ForestChecks::of_keys(&keys((1, 1), value.clone())).master_constant,
            "{head:?} in a pole key"
        );
        assert!(
            ForestChecks::of_keys(&keys((1, 0), value)).is_clean(),
            "{head:?} in a finite key"
        );
    }
    let coupling = keys((0, 1), parse!("sqrt(2)*p^2"));
    assert!(ForestChecks::of_keys(&coupling).is_clean(), "sqrt of a coupling");
    let log = keys((1, 1), parse!("log(mUVx)"));
    assert!(ForestChecks::of_keys(&log).logarithm);
    let finite = keys((0, 0), parse!("log(mUVx)"));
    assert!(
        ForestChecks::of_keys(&finite).is_clean(),
        "finite keys are not read"
    );

    assert_eq!(capabilities()?.max_vacuum_loops, 3);
    assert_eq!(capabilities_of(&vakint::Vakint::new()?).max_vacuum_loops, 3);
    // Derived from Vakint's data, not typed in: an engine that forbids vacuum
    // data reaches no vacuum integral.
    let mut forbidden = vakint::Vakint::new()?;
    forbidden.forbid_vacuum_data()?;
    assert_eq!(capabilities_of(&forbidden).max_vacuum_loops, 0);
    Ok(())
}

/// (ii) The numerator record at tag zero drops every hatted term and keeps a
/// "full minus barred" structure: `qhat^2 -> 0`, `q^2 - qbar^2` stays.
#[test]
fn the_numerator_record_at_tag_zero() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let hatted = parse!(
        "Q(3,spenso::mink(UFO::dh,uv_records::a))*Q(3,spenso::mink(UFO::dh,uv_records::a))*Q(1,spenso::mink(UFO::d,uv_records::b))*Q(3,spenso::mink(UFO::d,uv_records::b))"
    );
    assert_eq!(lorentz.numerator_at_tag_zero(hatted)?, Atom::Zero);
    let full_minus_barred = parse!(
        "Q(3,spenso::mink(UFO::d,uv_records::a))*Q(3,spenso::mink(UFO::d,uv_records::a))-Q(3,spenso::mink(4,uv_records::a))*Q(3,spenso::mink(4,uv_records::a))"
    );
    let record = lorentz.numerator_at_tag_zero(full_minus_barred.clone())?;
    assert!(!record.is_zero(), "full minus barred survives: {record}");
    // Under the tag rule the full space is V = V_4 + V_h + V_r with
    // dim V_r = d - 4 - dh = 2 (eta - eps) (the three subspaces of the tag
    // rule; an inadmissible stored form): "full
    // minus barred" is the hatted part plus a V_r part, and the V_r part is
    // not in the hatted ideal (it does not vanish at eta = 0). Only on the
    // diagonal eta = eps is q^2 - qbar^2 = qhat^2. So the V_r part alone, a
    // pure full square and a pure barred square all give a non-zero record.
    let hatted_square =
        parse!("Q(3,spenso::mink(UFO::dh,uv_records::a))*Q(3,spenso::mink(UFO::dh,uv_records::a))");
    let full_square =
        parse!("Q(3,spenso::mink(UFO::d,uv_records::a))*Q(3,spenso::mink(UFO::d,uv_records::a))");
    let barred_square =
        parse!("Q(3,spenso::mink(4,uv_records::a))*Q(3,spenso::mink(4,uv_records::a))");
    for (what, numerator) in [
        ("the V_r part", &full_minus_barred - &hatted_square),
        ("a full square", full_square),
        ("a barred square", barred_square),
    ] {
        let record = lorentz.numerator_at_tag_zero(numerator)?;
        assert!(!record.is_zero(), "{what} survives: {record}");
    }
    // Why the record does not use Idenso's physical projection: it maps the
    // full space onto the barred one, and the "full minus barred" structure
    // then vanishes (the check would be blind to it).
    let spaces = idenso::dirac::BmhvSpaces::new(GS.dim, symbol!("UFO::dh"))?;
    let dotted = crate::uv::approx::integrated::simplify(
        &lorentz.numerator_dimensions(full_minus_barred),
        &idenso::tensor::AlgebraSettings::default(),
    )?;
    let projected = spaces.physical_projection(&idenso::tensor::SymbolicTensor::infer(dotted)?)?;
    assert!(
        projected.expression().expand().is_zero(),
        "the physical projection of full minus barred: {}",
        projected.expression()
    );
    let trace = parse!(
        "spenso::g(spenso::mink(UFO::dh,uv_records::a),spenso::mink(UFO::dh,uv_records::a))"
    );
    assert_eq!(
        lorentz.numerator_at_tag_zero(trace)?,
        Atom::Zero,
        "a closed hatted trace is -2 eta, zero at tag zero"
    );
    Ok(())
}

/// One-loop two-point graphs of the Standard Model generated with one vertex
/// rule (FeynKit), the first `count` of them.
fn one_loop_graphs(
    model: &Model,
    particle: impl Into<feynkit_generator::ParticleSelector> + Clone,
    rule: &str,
    loops: usize,
    count: usize,
) -> Result<Vec<Graph>> {
    use crate::feyngen::feynkit::FeynmanDiagramGammaLoopExt;
    use feynkit_generator::{
        GenerationFilter, GenerationOptions, NumeratorGrouping, Process, VertexSelector,
    };
    let options = GenerationOptions::default()
        .with_loop_count(loops, loops)?
        .max_vertices(2 * loops)
        .allow_self_loops(false)
        .projector(Atom::one())
        .numerator_grouping(NumeratorGrouping::None)
        .with_graph_filter(GenerationFilter::VertexAllow(vec![VertexSelector::Name(
            rule.into(),
        )]))
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .threads(1);
    let generated = Process::new([particle.clone()], [particle])
        .generate_diagrams(Arc::new(model.clone()), &options)?;
    let mut graphs = Vec::new();
    for diagram in generated.diagrams.into_iter().take(count) {
        graphs.push(diagram.to_gamma_loop_graph(None, true)?);
    }
    Ok(graphs)
}

/// (x) The QED one-loop set (photon and electron self-energies of the
/// Standard Model, one QED vertex rule): every element's degree, counted on
/// the numerator mapped by the BMHV scheme (split slots kept), equals the
/// package's power counting (the generator's degree attributes) and the
/// conventional degree.
#[test]
fn qed_one_loop_degrees_equal_the_package() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let mut checked = 0;
    for particle in [22_i64, 11] {
        for graph in one_loop_graphs(&model, particle, "V_98", 1, 4)? {
            let root = graph.full_filter();
            for spinney in graph.spinneys(&root) {
                if spinney.filter.is_empty() {
                    continue;
                }
                let split = graph.compute_dod_with(&spinney.filter, &|numerator| {
                    lorentz.numerator_dimensions(numerator)
                });
                let package = graph.local_dod(&spinney.filter);
                let conventional = graph.compute_dod(&spinney.filter);
                eprintln!(
                    "QED {particle} {:?}: split {split}, package {package}, conventional {conventional}",
                    edge_ids(&graph, &spinney.filter)
                );
                assert_eq!(split, package, "{particle}: degree with split slots");
                assert_eq!(conventional, package, "{particle}: conventional degree");
                checked += 1;
            }
        }
    }
    assert!(
        checked >= 2,
        "the QED one-loop set is not empty ({checked})"
    );
    Ok(())
}

fn pole_keys(keys: &LaurentKeys) -> LaurentKeys {
    keys.iter()
        .filter(|((_, k), _)| *k >= 1)
        .map(|(key, value)| (*key, value.expand()))
        .collect()
}

fn assert_same_poles(
    name: &str,
    graph: &Graph,
    model: &Model,
    settings: &UVgenerationSettings,
) -> Result<()> {
    let mut results = Vec::new();
    for margin in [0, 1] {
        let mut graph = graph.clone();
        let evaluation = evaluate_forest_with_depth(
            &mut graph,
            model,
            settings,
            &ForestRequest::default(),
            margin,
        )?;
        eprintln!(
            "TIMING {name} [{}] depth margin {margin}: {:.1} s, {} forest nodes",
            settings.lorentz_scheme.name(),
            evaluation.stats.wall_seconds,
            evaluation.stats.forest_nodes
        );
        results.push(pole_keys(&evaluation.keys));
    }
    assert!(!results[0].is_empty(), "{name}: no pole");
    assert_eq!(
        results[0].keys().collect::<Vec<_>>(),
        results[1].keys().collect::<Vec<_>>(),
        "{name}: the pole keys"
    );
    for (key, value) in &results[0] {
        assert!(
            (value - &results[1][key]).expand().is_zero(),
            "{name}: pole key {key:?} differs between depth margins 0 and 1"
        );
    }
    Ok(())
}

/// The first two-point graph of `rule` accepted by `accept`.
fn self_energy(
    model: &Model,
    particle: impl Into<feynkit_generator::ParticleSelector> + Clone,
    loops: usize,
    rule: &str,
    accept: impl Fn(&Graph) -> bool,
) -> Result<Graph> {
    one_loop_graphs(model, particle, rule, loops, usize::MAX)?
        .into_iter()
        .find(|graph| accept(graph))
        .ok_or_else(|| eyre!("no {loops}-loop self-energy with vertex {rule}"))
}

/// (iv) Depth convergence of the two-loop gluon self-energy with a nested
/// one-loop child (`V_36`, a pinned forest), conventional pole part
/// (the built-in model writes four-dimensional slots, which the BMHV scheme
/// would read as barred): depth margins 0 and 1 give the same pole keys.
#[test]
#[ignore = "slow: two-loop gluon forest twice (about two minutes)"]
fn depth_convergence_two_loop_gluon() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph = self_energy(&model, 21_i64, 2, "V_36", |graph| {
        let mut endpoints = std::collections::BTreeSet::new();
        graph.iter_edges().any(|(pair, _, _)| {
            let linnet::half_edge::involution::HedgePair::Paired { source, sink } = pair else {
                return false;
            };
            let a = graph.node_id(source);
            let b = graph.node_id(sink);
            !endpoints.insert((a.min(b), a.max(b)))
        })
    })?;
    assert_same_poles("two-loop gluon", &graph, &model, &conventional_pole_part())
}

/// (iv) Depth convergence of a three-loop QCD ghost self-energy (`V_35`,
/// nested gluon chords), conventional pole part.
#[test]
#[ignore = "slow: three-loop ghost forest twice"]
fn depth_convergence_three_loop_ghost() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let graph = self_energy(&model, "ghG", 3, "V_35", |_| true)?;
    assert_same_poles(
        "three-loop ghost",
        &graph,
        &model,
        &conventional_pole_part(),
    )
}

/// (viii) The two-loop gluon self-energy of the depth check under the BMHV
/// scheme (symbols named in the settings): the timing row of the cost table,
/// or the refusal that stops it, printed for the report (not asserted: the
/// built-in model writes four-dimensional Lorentz slots, which the scheme
/// reads as barred; `barred_line_indices` admits them).
#[test]
#[ignore = "slow: two-loop gluon forest under the BMHV scheme"]
fn bmhv_two_loop_gluon_timing_row() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let mut graph = self_energy(&model, 21_i64, 2, "V_36", |graph| {
        let mut endpoints = std::collections::BTreeSet::new();
        graph.iter_edges().any(|(pair, _, _)| {
            let linnet::half_edge::involution::HedgePair::Paired { source, sink } = pair else {
                return false;
            };
            let a = graph.node_id(source);
            let b = graph.node_id(sink);
            !endpoints.insert((a.min(b), a.max(b)))
        })
    })?;
    let mut settings = named_bmhv();
    settings
        .lorentz_scheme
        .bmhv_settings_mut()
        .expect("the BMHV scheme")
        .barred_line_indices = true;
    let started = std::time::Instant::now();
    match evaluate_forest(&mut graph, &model, &settings, &ForestRequest::default()) {
        Ok(evaluation) => eprintln!(
            "TIMING two-loop gluon [bmhv]: {:.1} s, {} forest nodes, {} keys, checks {:?}",
            evaluation.stats.wall_seconds,
            evaluation.stats.forest_nodes,
            evaluation.keys.len(),
            evaluation.checks
        ),
        Err(error) => eprintln!(
            "TIMING two-loop gluon [bmhv]: refused after {:.1} s: {error}",
            started.elapsed().as_secs_f64()
        ),
    }
    Ok(())
}

/// The reading of C12 (i) in the graph's independent external momenta
/// (`root_in_independent_momenta` of `records::c12_witness`) for synthetic
/// records written without a dependent external momentum: the whole graph's
/// element value as recorded (the value the witness reads, before the mass
/// identification); an error when `elements` has no ghost-zero element with
/// the whole graph's support `internal`.
fn as_recorded<'a>(
    elements: &'a [ElementRecord],
    internal: &'a [usize],
) -> impl Fn() -> Result<LaurentKeys> + 'a {
    move || {
        elements
            .iter()
            .find(|element| element.ghost_number == 0 && element.support == internal)
            .and_then(|element| {
                element
                    .value_before_mass_identification
                    .clone()
                    .or_else(|| element.value.clone())
            })
            .ok_or_else(|| eyre!("no value of the whole graph"))
    }
}

/// The projection of C12 (ii) (`LorentzCtx::hatted_part`) and the witness
/// (`records::c12_witness`) on synthetic values. A hatted part is seen also
/// when no hatted slot is written: a child re-written on `W` through full Dirac
/// matrices (`tr(Qslash Qslash)/4 = Qbar^2 + Qhat^2`), which a detector of
/// `mink(dh)` slots and `dh` symbols misses, is listed; so is an embedding
/// `PiHat`. Not listed: an ordinary child in place with a full square beside a
/// barred one (`(Q^2 - Qbar^2) gbar`, the evanescent pole of of an ordinary
/// sector, in `V`), hatted terms that cancel as values under different dummy
/// labels, and a full word between opposite chiral projectors (its hatted part
/// vanishes exactly).
#[test]
fn c12_projects_onto_the_hatted_part() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let dh = symbol!("UFO::dh");
    let index = |name: &str| Atom::var(symbol!(&format!("uv_records::{name}")));
    let full = |name: &str| Minkowski {}.new_rep(GS.dim).to_symbolic([index(name)]);
    let bar = |name: &str| Minkowski {}.new_rep(4).to_symbolic([index(name)]);
    let hat = |name: &str| Minkowski {}.new_rep(dh).to_symbolic([index(name)]);
    let q = |slot: Atom| function!(GS.emr_mom, 3, slot);
    let spin = Bispinor {}.new_rep(4).to_symbolic([]);
    let projector = |symbol| {
        FunctionBuilder::new(symbol)
            .add_arg(Atom::var(SPENSO_TAG.chain_in))
            .add_arg(Atom::var(SPENSO_TAG.chain_out))
            .finish()
    };
    let barred_square = q(bar("c")) * q(bar("c"));
    // A child written on W through full Dirac matrices: no hatted slot, no dh.
    let w_square = spenso::trace!(
        spin.clone(),
        idenso::gamma!(full("a")),
        idenso::gamma!(full("b"))
    ) * q(full("a"))
        * q(full("b"))
        / Atom::num(4);
    let w_child = &w_square - &barred_square;
    assert!(
        !w_child.contains_symbol(dh) && !w_child.contains_symbol(idenso::dirac::BMHV.hat),
        "the W-form child holds no hatted slot as written: {w_child}"
    );
    let embedded = spenso::network::library::symbolic::ETS.metric_literal(hat("y"), hat("z"))
        * function!(idenso::dirac::BMHV.hat, full("a"), hat("y"))
        * function!(idenso::dirac::BMHV.hat, full("b"), hat("z"))
        * q(full("a"))
        * q(full("b"));
    let hatted_square = q(hat("a")) * q(hat("a"));
    for (what, value) in [
        ("an explicit hatted square", hatted_square.clone()),
        (
            "a child written on W through full Dirac matrices",
            w_child.clone(),
        ),
        ("a hatted square through the embeddings", embedded),
    ] {
        let part = lorentz.hatted_part(&value)?;
        assert!(!part.is_zero(), "{what}: no hatted part found in {value}");
    }
    let in_place = (q(full("a")) * q(full("a")) - &barred_square)
        * spenso::network::library::symbolic::ETS.metric_literal(bar("m"), bar("n"));
    let cancelling = &hatted_square - q(hat("b")) * q(hat("b"));
    let projected = spenso::trace!(
        spin.clone(),
        projector(idenso::dirac::AGS.projm),
        idenso::gamma!(full("a")),
        projector(idenso::dirac::AGS.projp),
        idenso::gamma!(full("b"))
    ) * q(full("a"))
        * q(full("b"));
    for (what, value) in [
        ("an ordinary child in place, (Q^2 - Qbar^2) gbar", in_place),
        ("hatted terms that cancel as values", cancelling.clone()),
        ("a full word between opposite projectors", projected),
    ] {
        let part = lorentz.hatted_part(&value)?;
        assert!(part.is_zero(), "{what}: hatted part {part} of {value}");
    }

    // The witness on synthetic records of a ghost-one parent.
    let record = |support: Vec<usize>, ghost_number: u8, keys: LaurentKeys| ElementRecord {
        loops: 1,
        dod: 2,
        ghost_number,
        ct_identifier: CTIdentifier::with_vertex_roles([]),
        prescription: Some(ApproximationType::PolePart),
        value: Some(keys.clone()),
        value_before_mass_identification: Some(keys.clone()),
        value_symbolic_colour: Some(keys),
        support,
    };
    let pole = |value: &Atom| LaurentKeys::from([((0, 1), value.clone())]);
    let in_place = q(full("a")) * q(full("a")) - &barred_square;
    let internal = vec![1, 2, 3, 4, 5, 6, 7, 8];
    let elements = vec![
        record(vec![1, 2], 0, pole(&in_place)),
        record(vec![3, 4], 0, pole(&w_child)),
        record(vec![5, 6], 1, pole(&hatted_square)),
        record(
            vec![7, 8],
            0,
            LaurentKeys::from([((1, 1), in_place.clone())]),
        ),
        // A tag and a hatted object on terms that cancel as values.
        record(
            vec![9, 10],
            0,
            LaurentKeys::from([((1, 1), cancelling.clone())]),
        ),
        record(internal.clone(), 1, pole(&hatted_square)),
    ];
    // The keys before the building-block split, as the forest hands them to
    // the witness (here: the synthetic values themselves).
    let before_of = |elements: &[ElementRecord]| -> BTreeMap<Vec<usize>, LaurentKeys> {
        elements
            .iter()
            .filter_map(|e| Some((e.support.clone(), e.value.clone()?)))
            .collect()
    };
    let tagged_graph = LaurentKeys::from([((1, 2), in_place.clone())]);
    let mut fallbacks = 0;
    let witness = c12_witness(
        &lorentz,
        &tagged_graph,
        &internal,
        &elements,
        &before_of(&elements),
        as_recorded(&elements, &internal),
        false,
        &mut fallbacks,
    );
    assert_eq!(witness.hatted_ordinary_children, vec![vec![3, 4]]);
    assert_eq!(
        witness.tagged_ordinary,
        vec![vec![7, 8]],
        "a ghost-one root is not listed"
    );
    // the record's witness: computed, (i) not applicable (ghost-one root), the
    // four ordinary proper children with a value examined, each failure with
    // its check, support and key
    assert!(witness.computed && !witness.graph_ordinary && !witness.is_vacuous());
    assert_eq!(witness.ordinary_children_examined, 4);
    assert_eq!(
        witness.failures,
        vec![
            C12Failure {
                check: C12Check::ChildHatted,
                support: vec![3, 4],
                key: Some((0, 1))
            },
            C12Failure {
                check: C12Check::ChildTagged,
                support: vec![7, 8],
                key: Some((1, 1))
            },
        ]
    );
    // An ordinary root with a tagged key is listed last; the same records with
    // the child in place only are clean.
    let mut ordinary = elements.clone();
    ordinary[5].ghost_number = 0;
    ordinary[5].value = None;
    ordinary[5].value_before_mass_identification = None;
    let witness = c12_witness(
        &lorentz,
        &tagged_graph,
        &internal,
        &ordinary,
        &before_of(&ordinary),
        as_recorded(&ordinary, &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(witness.tagged_ordinary, vec![vec![7, 8], internal.clone()]);
    assert!(witness.graph_ordinary);
    assert_eq!(
        witness.failures.last(),
        Some(&C12Failure {
            check: C12Check::GraphTagged,
            support: internal.clone(),
            key: Some((1, 2))
        })
    );
    let clean = vec![record(vec![1, 2], 0, pole(&in_place))];
    let witness = c12_witness(
        &lorentz,
        &pole(&in_place),
        &internal,
        &clean,
        &before_of(&clean),
        as_recorded(&clean, &internal),
        true,
        &mut fallbacks,
    );
    assert!(witness.is_clean(), "{witness:?}");
    // C12 on the written form: the element records hold the keys in building
    // blocks, where the in-place pole `(Q^2 - Qbar^2) gbar` is `Qhat^2 gbar`,
    // the same value as the child re-written on W. The witness reads the keys
    // before the split: clean in place, listed on W; a child without its keys
    // before the split is listed (fail closed).
    let gbar = spenso::network::library::symbolic::ETS.metric_literal(bar("m"), bar("n"));
    let in_place_pole = pole(&(&in_place * &gbar));
    let w_pole = pole(&(&w_child * &gbar));
    let blocks_in_place = lorentz.canonical_keys(&in_place_pole)?;
    let blocks_w = lorentz.canonical_keys(&w_pole)?;
    assert!(
        !lorentz.hatted_part(&blocks_in_place[&(0, 1)])?.is_zero(),
        "the written in-place pole holds a hatted object: {blocks_in_place:?}"
    );
    assert_eq!(
        blocks_in_place, blocks_w,
        "one value once written in blocks"
    );
    let written = |keys: &LaurentKeys| {
        let mut element = record(vec![1, 2], 0, keys.clone());
        element.value_before_mass_identification = Some(keys.clone());
        vec![element]
    };
    let before = |keys: &LaurentKeys| BTreeMap::from([(vec![1, 2], keys.clone())]);
    let witness = c12_witness(
        &lorentz,
        &LaurentKeys::new(),
        &internal,
        &written(&blocks_in_place),
        &before(&in_place_pole),
        // no element with the whole graph's support in `written`: (i) reads the graph's keys
        as_recorded(&[], &internal),
        true,
        &mut fallbacks,
    );
    assert!(
        witness.is_clean(),
        "in place, read before the split: {witness:?}"
    );
    let witness = c12_witness(
        &lorentz,
        &LaurentKeys::new(),
        &internal,
        &written(&blocks_w),
        &before(&w_pole),
        as_recorded(&[], &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(witness.hatted_ordinary_children, vec![vec![1, 2]], "on W");
    let witness = c12_witness(
        &lorentz,
        &LaurentKeys::new(),
        &internal,
        &written(&blocks_in_place),
        &BTreeMap::new(),
        as_recorded(&[], &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(
        witness.hatted_ordinary_children,
        vec![vec![1, 2]],
        "no keys before the split: listed"
    );
    // The verdict does not depend on how the keys are written: the same
    // children with their barred and hatted parts as uncollapsed products of
    // an embedding and a full vector (`Q^a PiBar(a, x) Q_x` for `Qbar^2`,
    // `Q^a PiHat(a, y) Q_y` for `Qhat^2`) are read through the scheme's
    // algebra and give the same verdicts.
    let barred_by_projector =
        q(full("a")) * function!(idenso::dirac::BMHV.bar, full("a"), bar("x")) * q(bar("x"));
    let hatted_by_projector =
        q(full("a")) * function!(idenso::dirac::BMHV.hat, full("a"), hat("y")) * q(hat("y"));
    for (what, value, listed) in [
        (
            "in place, barred square as a projector product",
            (q(full("a")) * q(full("a")) - &barred_by_projector) * &gbar,
            false,
        ),
        (
            "on W, hatted square as a projector product",
            &hatted_by_projector * &gbar,
            true,
        ),
    ] {
        let keys = pole(&value);
        let witness = c12_witness(
            &lorentz,
            &LaurentKeys::new(),
            &internal,
            &written(&lorentz.canonical_keys(&keys)?),
            &before(&keys),
            as_recorded(&[], &internal),
            true,
            &mut fallbacks,
        );
        assert_eq!(
            !witness.hatted_ordinary_children.is_empty(),
            listed,
            "{what}: {witness:?}"
        );
    }
    // C1 reads canonical keys: a logarithm on terms that cancel as values
    // raises no flag (the keys as written raise one); a genuine one does.
    let log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(symbol!("uv_records::x"))
    );
    let cancelling_log = LaurentKeys::from([((0, 1), &log * &cancelling)]);
    assert!(ForestChecks::of_keys(&cancelling_log).logarithm);
    assert!(checks_on_canonical_keys(&lorentz, &cancelling_log, None, &mut fallbacks).0.is_clean());
    let genuine_log = LaurentKeys::from([((0, 1), &log * &hatted_square)]);
    assert!(checks_on_canonical_keys(&lorentz, &genuine_log, None, &mut fallbacks).0.logarithm);
    assert_eq!(fallbacks, 0, "every canonical form was computed");
    // Without a canonical form (a hatted trace the algebra closes into a
    // scalar dh, refused) the flags of the keys as written are kept and the
    // fallback is counted; the element is listed by C12.
    let hatted_trace = spenso::network::library::symbolic::ETS.metric_literal(hat("a"), hat("a"));
    let refused = LaurentKeys::from([((0, 1), &log * &hatted_trace)]);
    assert!(lorentz.canonical_keys(&refused).is_err());
    assert!(checks_on_canonical_keys(&lorentz, &refused, None, &mut fallbacks).0.logarithm);
    assert_eq!(fallbacks, 1);
    let tagged_refused = vec![record(
        vec![1, 2],
        0,
        LaurentKeys::from([((1, 1), hatted_trace.clone())]),
    )];
    let witness = c12_witness(
        &lorentz,
        &pole(&in_place),
        &internal,
        &tagged_refused,
        &before_of(&tagged_refused),
        as_recorded(&tagged_refused, &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(witness.tagged_ordinary, vec![vec![1, 2]]);
    assert_eq!(witness.hatted_ordinary_children, vec![vec![1, 2]]);
    // The tag fell back; the hatted part is read on the algebra's result (a
    // scalar dh is the hatted dimension: listed without a fallback).
    assert_eq!(fallbacks, 2);
    // The conventional scheme has no hatted space and no tag.
    let conventional = LorentzCtx::new(&UVgenerationSettings::default(), &model)?;
    assert!(conventional.hatted_part(&hatted_square)?.is_zero());
    Ok(())
}

/// Every check of the witness C12 states its name and its case, exhaustively
/// over the type (a new check does not compile here until both are stated),
/// and the witness answers per case: a check of a proper child never makes
/// (i) fail, the whole graph's never makes (ii) fail.
#[test]
fn c12_checks_state_their_name_and_case() {
    let mut names = std::collections::BTreeSet::new();
    for &check in C12Check::ALL {
        let (name, case) = match check {
            C12Check::GraphTagged => ("i", C12Case::WholeGraph),
            C12Check::ChildTagged => ("ii_tag", C12Case::ProperChild),
            C12Check::ChildNoCanonicalForm => ("ii_no_canonical_form", C12Case::ProperChild),
            C12Check::ChildNoKeysBeforeSplit => ("ii_no_keys_before_split", C12Case::ProperChild),
            C12Check::ChildHatted => ("ii_hatted", C12Case::ProperChild),
        };
        assert_eq!(check.name(), name, "{check:?}");
        assert_eq!(check.case(), case, "{check:?}");
        assert!(names.insert(name), "{name} names two checks");
        let witness = C12Witness {
            computed: true,
            graph_ordinary: true,
            ordinary_children_examined: 1,
            failures: vec![C12Failure {
                check,
                support: vec![6, 7],
                key: Some((0, 1)),
            }],
            ..Default::default()
        };
        assert_eq!(
            witness.fails(C12Case::WholeGraph),
            case == C12Case::WholeGraph,
            "{name}: (i)"
        );
        assert_eq!(
            witness.fails(C12Case::ProperChild),
            case == C12Case::ProperChild,
            "{name}: (ii)"
        );
    }
    assert_eq!(names.len(), 5);
    let clean = C12Witness::default();
    assert!(!clean.fails(C12Case::WholeGraph) && !clean.fails(C12Case::ProperChild));
}

/// (i) of C12 applies to every ordinary (ghost-zero) graph, whether or not the whole graph is an element of its
/// forest (it is one only with a local dod >= 0): (a) an ordinary graph without a root element is examined on its
/// keys, clean with keys `(0, k)` only, failing on a key `r >= 1` named by the failure; (b) a ghost-one graph, with
/// or without a ghost-one root element, is not examined (`graph_ordinary` false: the record writes
/// `not_applicable`); a ghost-zero root element makes (i) apply even when the graph's ghost number says one (fail
/// closed). The record's flags follow from `graph_ordinary` and `fails` (`c12_json`, tested in gammaloop-api).
#[test]
fn c12_case_i_applies_to_every_ordinary_graph() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let index = |name: &str| Atom::var(symbol!(&format!("uv_records::{name}")));
    let full = |name: &str| Minkowski {}.new_rep(GS.dim).to_symbolic([index(name)]);
    let bar = |name: &str| Minkowski {}.new_rep(4).to_symbolic([index(name)]);
    let q = |slot: Atom| function!(GS.emr_mom, 3, slot);
    let in_place = q(full("a")) * q(full("a")) - q(bar("c")) * q(bar("c"));
    let record = |support: Vec<usize>, ghost_number: u8, keys: LaurentKeys| ElementRecord {
        loops: 1,
        dod: 2,
        ghost_number,
        ct_identifier: CTIdentifier::with_vertex_roles([]),
        prescription: Some(ApproximationType::PolePart),
        value: Some(keys.clone()),
        value_before_mass_identification: Some(keys.clone()),
        value_symbolic_colour: Some(keys),
        support,
    };
    let before_of = |elements: &[ElementRecord]| -> BTreeMap<Vec<usize>, LaurentKeys> {
        elements
            .iter()
            .filter_map(|e| Some((e.support.clone(), e.value.clone()?)))
            .collect()
    };
    let internal = vec![1, 2, 3, 4];
    // the whole graph is no element (local dod < 0): one ordinary proper child
    let child = vec![record(
        vec![1, 2],
        0,
        LaurentKeys::from([((0, 1), in_place.clone())]),
    )];
    let untagged = LaurentKeys::from([((0, 1), in_place.clone()), ((0, 2), in_place.clone())]);
    let tagged = LaurentKeys::from([((0, 1), in_place.clone()), ((1, 2), in_place.clone())]);
    let mut fallbacks = 0;
    let witness = |graph_keys: &LaurentKeys,
                   elements: &[ElementRecord],
                   graph_ordinary: bool,
                   fallbacks: &mut usize| {
        c12_witness(
            &lorentz,
            graph_keys,
            &internal,
            elements,
            &before_of(elements),
            as_recorded(elements, &internal),
            graph_ordinary,
            fallbacks,
        )
    };
    // (a) an ordinary graph without a root element
    let clean = witness(&untagged, &child, true, &mut fallbacks);
    assert!(clean.graph_ordinary, "(i) applies: {clean:?}");
    assert!(clean.is_clean() && clean.failures.is_empty(), "{clean:?}");
    assert!(!clean.fails(C12Case::WholeGraph) && !clean.fails(C12Case::ProperChild));
    let failing = witness(&tagged, &child, true, &mut fallbacks);
    assert!(failing.graph_ordinary, "(i) applies: {failing:?}");
    assert_eq!(
        failing.failures,
        vec![C12Failure {
            check: C12Check::GraphTagged,
            support: internal.clone(),
            key: Some((1, 2))
        }]
    );
    assert_eq!(failing.tagged_ordinary, vec![internal.clone()]);
    assert!(failing.fails(C12Case::WholeGraph) && !failing.fails(C12Case::ProperChild));
    // (b) a ghost-one graph, without and with its (ghost-one) root element: (i) is not examined
    let with_root = [
        child.clone(),
        vec![record(internal.clone(), 1, tagged.clone())],
    ]
    .concat();
    for (what, elements) in [
        ("without a root element", &child),
        ("with a ghost-one root element", &with_root),
    ] {
        let ghost_one = witness(&tagged, elements, false, &mut fallbacks);
        assert!(!ghost_one.graph_ordinary, "{what}: {ghost_one:?}");
        assert!(
            ghost_one.is_clean() && !ghost_one.fails(C12Case::WholeGraph),
            "{what}: {ghost_one:?}"
        );
        assert_eq!(ghost_one.ordinary_children_examined, 1, "{what}");
    }
    // fail closed: a ghost-zero root element makes (i) apply whatever the graph's ghost number says
    let ordinary_root = [
        child.clone(),
        vec![record(internal.clone(), 0, tagged.clone())],
    ]
    .concat();
    let closed = witness(&untagged, &ordinary_root, false, &mut fallbacks);
    assert!(closed.graph_ordinary, "{closed:?}");
    assert!(
        closed.fails(C12Case::WholeGraph),
        "the root element's value is read: {closed:?}"
    );
    assert_eq!(fallbacks, 0);
    Ok(())
}

/// C12 (i) reads a tag of the whole graph's element value, found in the momenta of the graph's
/// external edges, again in the graph's independent external momenta (`root_in_independent_momenta`
/// of `records::c12_witness`) and drops it only when it is zero there. Synthetic records of a
/// two-point graph (external edges 0 and 1, internal edges 2 to 5); its dependent momentum is
/// eliminated as `Q(1) = s Q(0)` for both orientations `s = 1, -1`, on the value before its
/// canonical form, as the engine eliminates it for the graph's keys. (E) A tag antisymmetric in the
/// two momenta, `Q1bar^a Q0bar^b - Q0bar^a Q1bar^b` (the structure of `eps(mu, nu, Q1bar, Q0bar)`),
/// is zero in both orientations: the root holds no tag and (i) reads the graph's keys, where a tag
/// is still found. (S) A symmetric tag survives with its key as found in edge momenta, as does a
/// tag that survives only at another key: the record is that of the reading in edge momenta. (R) A
/// reading that fails, or whose keys have no canonical form, keeps the tag and counts one fallback.
/// (M, D) No root element, a root without a value, a root without a tag as written or in canonical
/// form, a root without a canonical form (key `None`, as before, with its fallback) and a ghost-one
/// root never ask for the reading. (P) Proper children are not read again: an antisymmetric child
/// stays listed by (ii). (I) The verdict does not depend on the orientation, the order of the
/// element records, or how a zero is written (terms that cancel under different dummy labels).
#[test]
fn c12_case_i_reads_the_root_in_independent_external_momenta() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let dh = symbol!("UFO::dh");
    let index = |name: &str| Atom::var(symbol!(&format!("uv_records::{name}")));
    let bar = |name: &str| Minkowski {}.new_rep(4).to_symbolic([index(name)]);
    let hat = |name: &str| Minkowski {}.new_rep(dh).to_symbolic([index(name)]);
    let q0 = |slot: Atom| function!(GS.emr_mom, 0, slot);
    let q1 = |slot: Atom| function!(GS.emr_mom, 1, slot);
    // the keys with the dependent external momentum eliminated, `Q(1) = sign Q(0)`, canonical
    let conserved = |keys: &LaurentKeys, sign: i64| -> Result<LaurentKeys> {
        let rule = [symbolica::id::Replacement::new(
            function!(GS.emr_mom, 1, Atom::var(W_.x___)).to_pattern(),
            (function!(GS.emr_mom, 0, Atom::var(W_.x___)) * Atom::num(sign)).to_pattern(),
        )];
        lorentz.canonical_keys(
            &keys
                .iter()
                .map(|(key, value)| (*key, value.replace_multiple(&rule).expand()))
                .collect::<LaurentKeys>(),
        )
    };
    let antisymmetric = q1(bar("a")) * q0(bar("b")) - q0(bar("a")) * q1(bar("b"));
    let symmetric = q1(bar("a")) * q0(bar("b")) + q0(bar("a")) * q1(bar("b"));
    let plain = q0(bar("a")) * q0(bar("b"));
    // zero as a value, not as written: the same square under two dummy labels
    let cancelling = q0(bar("c")) * q0(bar("c")) - q0(bar("d")) * q0(bar("d"));
    let hatted_trace = spenso::network::library::symbolic::ETS.metric_literal(hat("e"), hat("e"));
    let no_canonical_form = LaurentKeys::from([((1, 1), hatted_trace)]);
    assert!(lorentz.canonical_keys(&no_canonical_form).is_err());
    let record = |support: Vec<usize>, ghost_number: u8, keys: LaurentKeys| ElementRecord {
        loops: 2,
        dod: 2,
        ghost_number,
        ct_identifier: CTIdentifier::with_vertex_roles([]),
        prescription: Some(ApproximationType::PolePart),
        value: Some(keys.clone()),
        value_before_mass_identification: Some(keys.clone()),
        value_symbolic_colour: Some(keys),
        support,
    };
    let before_of = |elements: &[ElementRecord]| -> BTreeMap<Vec<usize>, LaurentKeys> {
        elements
            .iter()
            .filter_map(|e| Some((e.support.clone(), e.value.clone()?)))
            .collect()
    };
    let internal = vec![2, 3, 4, 5];
    let witness = |graph_keys: &LaurentKeys,
                   elements: &[ElementRecord],
                   reading: &dyn Fn() -> Result<LaurentKeys>,
                   graph_ordinary: bool,
                   fallbacks: &mut usize| {
        c12_witness(
            &lorentz,
            graph_keys,
            &internal,
            elements,
            &before_of(elements),
            reading,
            graph_ordinary,
            fallbacks,
        )
    };
    let root_failure = |key: Option<(u32, u32)>| C12Failure {
        check: C12Check::GraphTagged,
        support: internal.clone(),
        key,
    };
    let tagged = |tag: &Atom| LaurentKeys::from([((0, 1), plain.clone()), ((1, 1), tag.clone())]);
    let untagged_graph = LaurentKeys::from([((0, 1), plain.clone())]);
    let tagged_graph = LaurentKeys::from([((0, 1), plain.clone()), ((1, 2), plain.clone())]);
    let asked = std::cell::Cell::new(0usize);
    let never = || -> Result<LaurentKeys> {
        asked.set(asked.get() + 1);
        Err(eyre!(
            "the reading in independent external momenta was asked for"
        ))
    };
    let mut fallbacks = 0;

    // (E) zero by momentum conservation; read as recorded (in edge momenta) the root fails
    let artifact = tagged(&antisymmetric);
    let edge_artifact = vec![record(internal.clone(), 0, artifact.clone())];
    let in_edge_momenta = witness(
        &untagged_graph,
        &edge_artifact,
        &as_recorded(&edge_artifact, &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(in_edge_momenta.failures, vec![root_failure(Some((1, 1)))]);
    assert_eq!(in_edge_momenta.tagged_ordinary, vec![internal.clone()]);
    for sign in [1, -1] {
        let reading = || conserved(&artifact, sign);
        let eliminated = witness(
            &untagged_graph,
            &edge_artifact,
            &reading,
            true,
            &mut fallbacks,
        );
        assert!(
            eliminated.computed && eliminated.graph_ordinary,
            "{sign}: {eliminated:?}"
        );
        assert!(
            eliminated.is_clean() && eliminated.failures.is_empty(),
            "{sign}: {eliminated:?}"
        );
        assert!(
            !eliminated.fails(C12Case::WholeGraph),
            "{sign}: {eliminated:?}"
        );
        let graph_tag = witness(
            &tagged_graph,
            &edge_artifact,
            &reading,
            true,
            &mut fallbacks,
        );
        assert_eq!(
            graph_tag.failures,
            vec![root_failure(Some((1, 2)))],
            "{sign}"
        );
        assert_eq!(graph_tag.tagged_ordinary, vec![internal.clone()], "{sign}");
    }
    // (I) a zero written as terms that cancel only under the scheme's dummy labelling
    let written_zero =
        || -> Result<LaurentKeys> { Ok(LaurentKeys::from([((1, 1), cancelling.clone())])) };
    let relabelled = witness(
        &untagged_graph,
        &edge_artifact,
        &written_zero,
        true,
        &mut fallbacks,
    );
    assert!(
        relabelled.is_clean() && relabelled.failures.is_empty(),
        "{relabelled:?}"
    );
    assert_eq!(fallbacks, 0);

    // (S) a tag that survives keeps the record of the reading in edge momenta
    let genuine = tagged(&symmetric);
    let edge_genuine = vec![record(internal.clone(), 0, genuine.clone())];
    let as_written = witness(
        &untagged_graph,
        &edge_genuine,
        &as_recorded(&edge_genuine, &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(as_written.failures, vec![root_failure(Some((1, 1)))]);
    for sign in [1, -1] {
        let kept = witness(
            &untagged_graph,
            &edge_genuine,
            &|| conserved(&genuine, sign),
            true,
            &mut fallbacks,
        );
        assert_eq!(kept, as_written, "{sign}");
    }
    let elsewhere = LaurentKeys::from([
        ((0, 1), plain.clone()),
        ((1, 1), antisymmetric.clone()),
        ((1, 2), symmetric.clone()),
    ]);
    let edge_elsewhere = vec![record(internal.clone(), 0, elsewhere.clone())];
    let kept = witness(
        &untagged_graph,
        &edge_elsewhere,
        &|| conserved(&elsewhere, 1),
        true,
        &mut fallbacks,
    );
    assert_eq!(
        kept.failures,
        vec![root_failure(Some((1, 1)))],
        "the key as found"
    );
    assert_eq!(fallbacks, 0);

    // (R) a reading that fails, or without a canonical form, keeps the tag: fail closed, counted
    let failing = || -> Result<LaurentKeys> { Err(eyre!("refused")) };
    let refused = witness(
        &untagged_graph,
        &edge_artifact,
        &failing,
        true,
        &mut fallbacks,
    );
    assert_eq!(refused, in_edge_momenta, "an error keeps the tag as found");
    assert_eq!(fallbacks, 1);
    let undecidable = || -> Result<LaurentKeys> { Ok(no_canonical_form.clone()) };
    let undecided = witness(
        &untagged_graph,
        &edge_artifact,
        &undecidable,
        true,
        &mut fallbacks,
    );
    assert_eq!(
        undecided, in_edge_momenta,
        "no canonical form keeps the tag as found"
    );
    assert_eq!(fallbacks, 2);

    // (M, D) the reading is never asked for without a tag of a ghost-zero root as found
    let child = vec![record(vec![2, 3], 0, untagged_graph.clone())];
    let mut valueless = record(internal.clone(), 0, artifact.clone());
    valueless.value = None;
    valueless.value_before_mass_identification = None;
    let cancelling_root =
        LaurentKeys::from([((0, 1), plain.clone()), ((1, 1), cancelling.clone())]);
    for (what, elements) in [
        ("no root element", child),
        ("a root without a value", vec![valueless]),
        (
            "a root without a tag",
            vec![record(internal.clone(), 0, untagged_graph.clone())],
        ),
        (
            "a root whose tag cancels as a value",
            vec![record(internal.clone(), 0, cancelling_root)],
        ),
    ] {
        let clean = witness(&untagged_graph, &elements, &never, true, &mut fallbacks);
        assert!(
            clean.is_clean() && clean.failures.is_empty(),
            "{what}: {clean:?}"
        );
        let graph_tag = witness(&tagged_graph, &elements, &never, true, &mut fallbacks);
        assert_eq!(
            graph_tag.failures,
            vec![root_failure(Some((1, 2)))],
            "{what}"
        );
    }
    let undecided_root = vec![record(internal.clone(), 0, no_canonical_form.clone())];
    let closed = witness(
        &untagged_graph,
        &undecided_root,
        &never,
        true,
        &mut fallbacks,
    );
    assert_eq!(
        closed.failures,
        vec![root_failure(None)],
        "fail closed as before"
    );
    assert_eq!(fallbacks, 3);
    let ghost_one_root = vec![record(internal.clone(), 1, artifact.clone())];
    let ghost_one = witness(
        &tagged_graph,
        &ghost_one_root,
        &never,
        false,
        &mut fallbacks,
    );
    assert!(
        !ghost_one.graph_ordinary && ghost_one.is_clean(),
        "{ghost_one:?}"
    );
    assert_eq!(
        asked.get(),
        0,
        "the reading was asked for without a tag of the root"
    );

    // (P, I) proper children keep their reading (ii); the order of the records changes nothing
    let antisymmetric_child = vec![record(vec![2, 3], 0, tagged(&antisymmetric))];
    let with_child = [antisymmetric_child, edge_artifact].concat();
    let before = witness(
        &untagged_graph,
        &with_child,
        &as_recorded(&with_child, &internal),
        true,
        &mut fallbacks,
    );
    assert_eq!(
        before.failures,
        vec![
            C12Failure {
                check: C12Check::ChildTagged,
                support: vec![2, 3],
                key: Some((1, 1))
            },
            root_failure(Some((1, 1))),
        ]
    );
    let reading = || conserved(&artifact, 1);
    let after = witness(&untagged_graph, &with_child, &reading, true, &mut fallbacks);
    assert_eq!(after.failures, before.failures[..1].to_vec());
    assert_eq!(after.tagged_ordinary, vec![vec![2, 3]]);
    assert_eq!(
        after.hatted_ordinary_children,
        before.hatted_ordinary_children
    );
    assert_eq!(
        after.ordinary_children_examined,
        before.ordinary_children_examined
    );
    assert!(after.fails(C12Case::ProperChild) && !after.fails(C12Case::WholeGraph));
    let reversed: Vec<ElementRecord> = with_child.iter().rev().cloned().collect();
    let reordered = witness(&untagged_graph, &reversed, &reading, true, &mut fallbacks);
    assert_eq!(reordered, after);
    assert_eq!(fallbacks, 3);
    Ok(())
}

/// The four-dimensional external space on graph (a) of the toy: its external momentum
/// `Q(1)` enters a vertex rule (contracted with the loop momentum of line 3) and the routing of the lines. The keys
/// of the option are `P_ext` of the full keys (the graph's own projector), key by key, by value.
#[test]
fn four_dimensional_external_space_is_the_projection_of_the_full_keys() -> Result<()> {
    use crate::uv::external_space::ExternalSpace;
    test_initialise()?;
    let model = toy_model()?;
    let graph = toy_graph("toy_two_loop/graph_a.dot", &model)?;
    let full = toy_bmhv();
    let mut four = toy_bmhv();
    let UvLorentzScheme::Bmhv(scheme) = &mut four.lorentz_scheme else {
        unreachable!()
    };
    scheme.external_space = ExternalSpace::FourDimensional;
    let off = evaluate_forest(&mut graph.clone(), &model, &full, &ForestRequest::default())?;
    let on = evaluate_forest(&mut graph.clone(), &model, &four, &ForestRequest::default())?;
    let projector = crate::uv::lorentz::LorentzCtx::new(&four, &model)?
        .external_projector(&graph)
        .ok_or_else(|| eyre!("no projector under the four-dimensional external space"))?;
    let (projected, dropped) = projector.project_keys(&off.keys)?;
    eprintln!(
        "graph (a): full keys {:?}, dropped by P_ext {dropped}, four-dimensional keys {:?}",
        off.keys.keys().collect::<Vec<_>>(),
        on.keys.keys().collect::<Vec<_>>()
    );
    let all: std::collections::BTreeSet<_> = projected.keys().chain(on.keys.keys()).copied().collect();
    assert!(!all.is_empty(), "graph (a) has keys");
    for key in all {
        let a = projected.get(&key).cloned().unwrap_or(Atom::Zero);
        let b = on.keys.get(&key).cloned().unwrap_or(Atom::Zero);
        let difference = crate::uv::lorentz::canonical_keys_of(
            &full,
            &model,
            &LaurentKeys::from([((0, 0), (&a - &b).expand())]),
        )?;
        assert!(difference.is_empty(), "key {key:?}: P_ext(full) = {a}\nfour-dimensional = {b}");
    }
    Ok(())
}

/// C12 (i) must see tags that survive only while the masses are distinct. For three external
/// momenta, check both signs and cancellation through the same raw-element reader as the forest.
#[test]
fn c12_case_i_keeps_mass_and_three_point_evidence() -> Result<()> {
    use crate::uv::evaluation::{KeyValueGuard, independent_element_keys};
    use symbolica::id::Replacement;

    test_initialise()?;
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let dimensions = lorentz.scalar_dimensions();
    let guard = KeyValueGuard::of(&lorentz, &model);
    let read = |raw: &Atom, rules: &[Replacement]| {
        independent_element_keys(
            &lorentz,
            raw,
            rules,
            &dimensions,
            guard.as_ref(),
            None,
            "C12 root value control",
        )
    };
    let eta = Atom::var(lorentz.evanescent_tag().expect("tagged BMHV"));
    let pole = eta / Atom::var(GS.dim_epsilon);
    let index = |s: &str| Atom::var(symbol!(&format!("uv_records::{s}")));
    let bar = |s: &str| Minkowski {}.new_rep(4).to_symbolic([index(s)]);
    let q = |i: i64, slot: Atom| function!(GS.emr_mom, i, slot);
    let p = |i: i64| function!(GS.external_mom, i, Atom::var(W_.x___));
    let replace = |i: i64, expr: Atom| {
        Replacement::new(q(i, Atom::var(W_.x___)).to_pattern(), expr.to_pattern())
    };
    let rules = [replace(0, p(0)), replace(1, p(1)), replace(2, -p(0) - p(1))];
    let internal = vec![3, 4, 5];
    let check = |raw: &Atom, survives: bool| -> Result<()> {
        let edge_keys = read(raw, &[])?;
        assert!(edge_keys.get(&(1, 1)).is_some_and(|v| !v.is_zero()));
        let identified = raw
            .replace(GS.m_uv_expansion)
            .with(Atom::var(GS.m_uv_vacuum));
        let root = ElementRecord {
            support: internal.clone(),
            loops: 1,
            dod: 2,
            ghost_number: 0,
            ct_identifier: CTIdentifier::with_vertex_roles([]),
            prescription: Some(ApproximationType::PolePart),
            value: Some(read(&identified, &[])?),
            value_before_mass_identification: Some(edge_keys),
            value_symbolic_colour: None,
        };
        let calls = std::cell::Cell::new(0usize);
        let mut fallbacks = 0;
        // No graph tag can rescue a lost root tag in this control.
        let witness = c12_witness(
            &lorentz,
            &LaurentKeys::new(),
            &internal,
            &[root],
            &BTreeMap::new(),
            || {
                calls.set(calls.get() + 1);
                read(raw, &rules)
            },
            true,
            &mut fallbacks,
        );
        assert_eq!(calls.get(), 1);
        assert_eq!(fallbacks, 0);
        assert!(witness.computed && witness.graph_ordinary);
        if survives {
            assert_eq!(witness.tagged_ordinary, vec![internal.clone()]);
            assert_eq!(
                witness.failures,
                vec![C12Failure {
                    check: C12Check::GraphTagged,
                    support: internal.clone(),
                    key: Some((1, 1)),
                }]
            );
        } else {
            assert!(witness.is_clean() && witness.tagged_ordinary.is_empty());
        }
        Ok(())
    };
    let mass = Atom::var(GS.m_uv_vacuum).pow(2) - Atom::var(GS.m_uv_expansion).pow(2);
    let separated = &pole * mass * q(0, bar("a")) * q(0, bar("a"));
    let identified = separated
        .replace(GS.m_uv_expansion)
        .with(Atom::var(GS.m_uv_vacuum));
    assert!(read(&identified, &rules)?.is_empty());
    check(&separated, true)?;

    let eps = function!(
        *idenso::epsilon::EPSILON_SYMBOL,
        bar("mu"),
        bar("nu"),
        bar("a"),
        bar("b")
    );
    let term = |i, j| &pole * &eps * q(i, bar("a")) * q(j, bar("b"));
    let first = term(0, 2);
    let expected = read(&(-term(0, 1)), &rules)?;
    assert!(expected.get(&(1, 1)).is_some_and(|v| !v.is_zero()));
    assert_eq!(read(&first, &rules)?, expected);
    check(&first, true)?;
    check(&(first + term(1, 2)), false)
}
