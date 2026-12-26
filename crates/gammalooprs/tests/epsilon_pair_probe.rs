//! epsilon_pair probe: a synthetic, test-only, opt-in check (every test is ignored by default and
//! run by name). It asks whether a file-convention Levi-Civita tensor in a vertex (`Epsilon` with four
//! barred slots, the UFO sign `Epsilon = -eps` with `eps^{0123} = +1`) and a closed Dirac trace
//! with `gamma5` in the SAME integrand go through GammaLoop's normal paths together. Those paths are
//! FeynKit generation with split Lorentz spaces, `to_gamma_loop_graph`, the BMHV admission, the UV
//! forest with RustRed (closed traces first, both prefactor routes), the canonical keys and the key
//! writer (`keys_in_building_blocks`, checked by value against the raw keys).
//!
//! The toy is the chiral-QED fixture of `uv_bmhv_chiral_qed.rs`, changed IN MEMORY only. It gets a
//! parameter `cE`, one coupling, `V_AFF`'s lorentz structure restated, and one finite-counterterm
//! vertex `V_EPS` (A, psi, psi~) holding the Levi-Civita tensor. The graph is the one-loop photon
//! self-energy with one `V_EPS` and one `V_AFF` (`gbar^mu P_R`). The fermion loop's trace holds
//! `gamma5`, and the vertex holds `Epsilon`, in one integrand. No Standard-Model claim, no production use.
//!
//! The expected values and every control were frozen before the first evaluation. The units and the
//! closure of the photon slots follow `uv_bmhv_chiral_qed.rs` and `uv_bmhv_canonical_keys.rs` (their
//! helpers are restated here). Not reached: the end reader of feynkit-renorm (class records,
//! fingerprints), which needs a port model. Also not reached: two loops and ghost number one.
//!
//! The tests named `epsilon_pair_written_*` read the WRITTEN keys (`evaluation.keys`, key forms
//! `bmhv_blocks/2` and `bmhv_direct/1`) with a decoder of this file that undoes the building blocks by
//! their documented definitions, and compare the coefficients with the analytic value per graph and
//! summed, beside the route and clean evidence of each evaluation. The key writer never decides that
//! equality. The other tests work on the raw projection and check by value through the writer. Planted
//! copies show what the by-value check through the writer cannot see. Every test stays opt-in.
//!
//! The direct evidence is read per sub-option. Both options at ghost 0 carry `not_requested`. Option A
//! carries no option-C counts and no integral-request census. Option C carries both, as
//! `evaluate_forest_with_depth` writes them (the census runs for every option-C graph; the readout is
//! filled from it after `direct_readout`): the readout must equal the graph's own census rebuilt here
//! field by field, with no fallback, the ghost-one root counts at their default, and integral requests
//! recorded at the top. Missing, exchanged and corrupted census evidence is planted on copies of actual
//! evaluations of both options.

#[path = "helpers/by_value.rs"]
mod by_value;

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, NumeratorGrouping,
    Process, VertexSelector,
};
use feynkit_renorm::{
    exact::PrimeField,
    fingerprint::Representation,
    index_model::lorentz::{LorentzLevel, check_levi_civita, check_structure},
};
use gammalooprs::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::Graph,
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        blocks::{
            couplings_written_in_parameters, gbar_symbol, ghat_symbol, levi_civita_symbol,
            pbar_symbol, phat_symbol, qbar_symbol,
        },
        evaluation::{
            ConstantCertificate, DirectReadout, ForestEvaluation, ForestRequest, IntegralRequests,
            KeyForm, LaurentKeys, OptionCReadout, RecordLevel, RootChannels, evaluate_forest,
            integral_request_census_asked,
        },
        lorentz::{BmhvDirectSettings, DirectOption},
        settings::VakintSettings,
    },
};
use idenso::{
    CookMode, CookSettings,
    dirac::{AGS, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    epsilon::EPSILON_SYMBOL,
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

// --- the vertices (each control changes ONE string) --------------------------------------------

/// `V_AFF` of the fixture: `gbar^mu P_R` (the fixture's `VFF_BAR_R`, restated).
const AFF_R: &str = "ProjP(dummy(1),idx(1,2))*Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))";
/// Control L: `gbar^mu P_L`.
const AFF_L: &str = "ProjM(dummy(1),idx(1,2))*Gamma(Bar(idx(1,1)),idx(1,3),dummy(1))";
/// Control V: the vector current `gbar^mu`.
const AFF_V: &str = "Gamma(Bar(idx(1,1)),idx(1,3),idx(1,2))";

/// C0: `Epsilon(mu, a, b, s) p_a k_b gbar_s` in the file convention (p the photon, leg 1; k the psi, leg 2).
const EPS_C0: &str = "Epsilon(Bar(idx(1,1)),Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";
/// Control S: the sign of the file's tensor flipped.
const EPS_S: &str = "(-1)*Epsilon(Bar(idx(1,1)),Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";
/// Control O: slots 2 and 3 swapped (odd).
const EPS_O: &str = "Epsilon(Bar(idx(1,1)),Bar(dummy(2)),Bar(dummy(1)),Bar(dummy(3)))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";
/// Control Pi: slots 1 <-> 2 and 3 <-> 4 swapped (a paired interchange, even).
const EPS_PI: &str = "Epsilon(Bar(dummy(1)),Bar(idx(1,1)),Bar(dummy(3)),Bar(dummy(2)))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";
/// Control R1: Lorentz dummies 1 <-> 3 renamed.
const EPS_R1: &str = "Epsilon(Bar(idx(1,1)),Bar(dummy(3)),Bar(dummy(2)),Bar(dummy(1)))*P(Bar(dummy(3)),1)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(1)),idx(1,3),idx(1,2))";
/// Control R2: Lorentz dummies (1, 2, 3) -> (7, 5, 9).
const EPS_R2: &str = "Epsilon(Bar(idx(1,1)),Bar(dummy(7)),Bar(dummy(5)),Bar(dummy(9)))*P(Bar(dummy(7)),1)*P(Bar(dummy(5)),2)*Gamma(Bar(dummy(9)),idx(1,3),idx(1,2))";
/// Control Z: `eps p p` (zero identically).
const EPS_Z: &str = "Epsilon(Bar(idx(1,1)),Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),1)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";

/// Control A: C0's vertex without a Levi-Civita tensor (Chisholm, `eps^{0123} = +1`):
/// `-eps^{mu a b s} gamma_s = i (g^mu g^a g^b - g^{mu a} g^b + g^{mu b} g^a - g^{a b} g^mu) g5` with
/// `g5 = P_R - P_L`; the factor `i` is in the coupling `GC_ANCHOR = i cE ee`. Written out in eight
/// products (no parentheses).
fn anchor() -> String {
    let terms = [
        (
            1,
            "Gamma(Bar(idx(1,1)),idx(1,3),dummy(4))*Gamma(Bar(dummy(1)),dummy(4),dummy(5))*Gamma(Bar(dummy(2)),dummy(5),dummy(6))*P(Bar(dummy(1)),1)*P(Bar(dummy(2)),2)",
        ),
        (
            -1,
            "P(Bar(idx(1,1)),1)*Gamma(Bar(dummy(2)),idx(1,3),dummy(6))*P(Bar(dummy(2)),2)",
        ),
        (
            1,
            "P(Bar(idx(1,1)),2)*Gamma(Bar(dummy(1)),idx(1,3),dummy(6))*P(Bar(dummy(1)),1)",
        ),
        (
            -1,
            "P(Bar(dummy(1)),1)*P(Bar(dummy(1)),2)*Gamma(Bar(idx(1,1)),idx(1,3),dummy(6))",
        ),
    ];
    let mut out = String::new();
    for (sign, term) in terms {
        for (projector_sign, projector) in [(1, "ProjP"), (-1, "ProjM")] {
            out.push(if sign * projector_sign > 0 { '+' } else { '-' });
            out.push_str(term);
            out.push_str(&format!("*{projector}(dummy(6),idx(1,2))"));
        }
    }
    out.trim_start_matches('+').to_owned()
}

/// One probe: `V_AFF`'s structure and, unless `None`, `V_EPS`'s structure with its coupling
/// (`GC_EPS = cE ee` or `GC_ANCHOR = i cE ee`).
struct Variant {
    name: &'static str,
    aff: &'static str,
    eps: Option<(String, &'static str)>,
}

impl Variant {
    fn new(name: &'static str, aff: &'static str, eps: &str, coupling: &'static str) -> Self {
        Self {
            name,
            aff,
            eps: Some((eps.to_owned(), coupling)),
        }
    }

    /// The vertex rules of each graph, sorted; the total loop order (loops plus vertex orders); the
    /// number of generated graphs with those rules (two with `V_EPS`: it sits on the incoming or on
    /// the outgoing photon; one for `V_AFF x V_AFF`).
    fn rules(&self) -> (Vec<&'static str>, usize, usize) {
        if self.eps.is_some() {
            (vec!["V_AFF", "V_EPS"], 2, 2)
        } else {
            (vec!["V_AFF", "V_AFF"], 1, 1)
        }
    }
}

fn c0() -> Variant {
    Variant::new("C0", AFF_R, EPS_C0, "GC_EPS")
}

// --- the toy model (in memory) -----------------------------------------------------------------

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

fn toy_model(variant: &Variant) -> Model {
    use serde_json::json;
    let mut value: serde_json::Value = serde_json::from_str(MODEL).expect("the fixture is JSON");
    value["parameters"]
        .as_array_mut()
        .expect("the parameters")
        .push(json!({
            "name": "cE", "lhablock": "CHIRALQED", "lhacode": [5], "nature": "external",
            "parameter_type": "real", "value": [1.0, 0.0], "expression": null
        }));
    value["lorentz_structures"]
        .as_array_mut()
        .expect("the lorentz structures")
        .push(json!({"name": "VFF_PAIR_AFF", "spins": [3, 2, 2], "structure": variant.aff}));
    let mut restated = 0;
    for rule in value["vertex_rules"]
        .as_array_mut()
        .expect("the vertex rules")
    {
        if rule["name"] == "V_AFF" {
            rule["lorentz_structures"] = json!(["VFF_PAIR_AFF"]);
            restated += 1;
        }
    }
    assert_eq!(restated, 1, "the fixture has one V_AFF");
    if let Some((structure, coupling)) = &variant.eps {
        let expression = match *coupling {
            "GC_EPS" => "cE*ee",
            "GC_ANCHOR" => "1\u{1d456}*cE*ee",
            other => panic!("unknown coupling {other}"),
        };
        value["couplings"]
            .as_array_mut()
            .expect("the couplings")
            .push(json!({
                "name": coupling, "expression": expression,
                "orders": [["CT", 1], ["CTFIN", 1], ["QED", 1]], "value": null
            }));
        value["lorentz_structures"]
            .as_array_mut()
            .expect("the lorentz structures")
            .push(json!({"name": "VFF_PAIR_EPS", "spins": [3, 2, 2], "structure": structure}));
        value["operators"]
            .as_array_mut()
            .expect("the operators")
            .push(json!({
                "name": "DeltaS1_EPS", "loop_order": 1, "role": "ct_finite",
                "description": "synthetic epsilon_pair probe vertex (test only, no physics claim)"
            }));
        value["vertex_rules"]
            .as_array_mut()
            .expect("the vertex rules")
            .push(json!({
                "name": "V_EPS", "particles": ["A", "psi", "psi~"], "color_structures": ["1"],
                "lorentz_structures": ["VFF_PAIR_EPS"], "couplings": [[coupling]],
                "loop_order": 1, "role": "ct_finite", "operator": "DeltaS1_EPS"
            }));
    }
    Model::from_json(&value.to_string())
        .unwrap_or_else(|error| panic!("{}: the toy model loads: {error:?}", variant.name))
}

// --- settings and units (as in uv_bmhv_chiral_qed.rs) -------------------------------------------

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        ..Default::default()
    }
}

/// Bookkeeping B*: the BMHV scheme with the model's symbols, the pole part everywhere, RustRed only,
/// the prefactor route `open_slot_threshold` (default 5: the open-slot route; 0: contract first).
fn bmhv_with(open_slot_threshold: usize) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            open_slot_threshold,
            ..Default::default()
        }),
        renormalization_prescription: RenormalizationPrescriptionSettings {
            log_divergent: ApproximationType::PolePart,
            massive_power_divergent: ApproximationType::PolePart,
            massless_power_divergent: ApproximationType::PolePart,
            ..Default::default()
        },
        vakint: rustred(),
        ..Default::default()
    }
}

fn bmhv() -> UVgenerationSettings {
    bmhv_with(BmhvSchemeSettings::default().open_slot_threshold)
}

/// The direct method with B*'s fields (ghost 0: the same keys as B*).
fn direct(option: DirectOption) -> UVgenerationSettings {
    let UvLorentzScheme::Bmhv(scheme) = bmhv().lorentz_scheme else {
        unreachable!("bmhv() is the tagged method")
    };
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: option,
            publication_manifest_sha256: None,
            bmhv: scheme,
        }),
        ..bmhv()
    }
}

/// The per-loop factor `c` (Vakint's `MSbar` over `FMFTandMATAD` normalisation at one loop and
/// `mu = 1`, its `epsilon^0` coefficient, times GammaLoop's additional normalisation), as in
/// `uv_bmhv_chiral_qed.rs`.
fn per_loop_factor() -> Atom {
    let settings = rustred();
    let parse = |text: &str| Atom::parse(text, "vakint", Default::default()).unwrap();
    let bind = |atom: Atom| {
        atom.replace(parse("n_loops"))
            .with(Atom::num(1))
            .replace(parse("log_mu_sq"))
            .with(Atom::Zero)
    };
    let msbar = bind(parse(
        &vakint::LoopNormalizationFactor::MSbar.to_expression(),
    ));
    let reference = bind(parse(
        &vakint::LoopNormalizationFactor::FMFTandMATAD.to_expression(),
    ));
    let eps = parse("eps");
    let AtomView::Var(eps) = eps.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(eps.get_symbol(), Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
    let mut leading = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            leading = coefficient.clone();
        }
    }
    (leading * parse(&settings.additional_normalization)).expand()
}

/// Keys over the Minkowski value at one loop: `-c = i/(16 pi^2)`.
fn units_one_loop() -> Atom {
    (-per_loop_factor()).expand()
}

// --- generation and evaluation ------------------------------------------------------------------

fn count(value: &Atom, head: Symbol) -> usize {
    let mut n = 0;
    value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == head
        {
            n += 1;
        }
        true
    });
    n
}

fn chiral(value: &Atom) -> usize {
    count(value, AGS.projp) + count(value, AGS.projm) + count(value, AGS.gamma5)
}

/// One generated graph and its forest evaluation.
struct Single {
    rules: Vec<String>,
    /// Per vertex: (rule, `EPSILON_SYMBOL` heads, chiral heads) in its numerator before the forest.
    vertex_heads: Vec<(String, usize, usize)>,
    /// The vertex numerators before the forest (diagnostics).
    numerators: Vec<Atom>,
    evaluation: ForestEvaluation,
}

/// The generated graphs of `variant` with its vertex rules, in generation order.
struct Probe {
    model: Model,
    generated: usize,
    graphs: Vec<Single>,
}

fn generate(variant: &Variant, model: &Model) -> (usize, Vec<(Graph, Vec<String>)>) {
    let (rules, total, expected) = variant.rules();
    let allowed: BTreeSet<&str> = rules.iter().copied().collect();
    let options = GenerationOptions::default()
        .with_loop_count(1, 1)
        .unwrap()
        .allow_self_loops(true)
        .projector(Atom::num(1))
        .numerator_grouping(NumeratorGrouping::None)
        .lorentz_spaces(LorentzSpaces::Split)
        .grassmann_signs(GrassmannSignMode::Wick)
        .with_graph_filter(GenerationFilter::LoopOneParticleIrreducible)
        .with_graph_filter(GenerationFilter::TotalLoopOrderRange((total, total)))
        .with_graph_filter(GenerationFilter::VertexAllow(
            allowed
                .iter()
                .map(|name| VertexSelector::Name((*name).into()))
                .collect(),
        ))
        .threads(1);
    let diagrams = Process::new([9401_i64], [9401_i64])
        .generate_diagrams(Arc::new(model.clone()), &options)
        .unwrap_or_else(|error| panic!("{}: generation: {error:?}", variant.name))
        .diagrams;
    let generated = diagrams.len();
    let mut matching = Vec::new();
    for diagram in diagrams {
        let graph = diagram
            .to_gamma_loop_graph(None, true)
            .unwrap_or_else(|error| panic!("{}: to_gamma_loop_graph: {error:?}", variant.name));
        let mut names: Vec<String> = graph
            .underlying
            .iter_nodes()
            .map(|(_, _, vertex)| {
                let id = vertex.vertex_rule.expect("FeynKit sets every vertex rule");
                model.vertex_rule_by_id(id).unwrap().name.clone()
            })
            .collect();
        names.sort();
        if names == rules {
            matching.push((graph, names));
        }
    }
    assert_eq!(
        matching.len(),
        expected,
        "{}: generated graphs with the vertex rules {rules:?} ({generated} generated)",
        variant.name
    );
    (generated, matching)
}

fn probe(variant: &Variant, settings: &UVgenerationSettings) -> Probe {
    let model = toy_model(variant);
    let (generated, matching) = generate(variant, &model);
    let graphs = matching
        .into_iter()
        .enumerate()
        .map(|(index, (mut graph, rules))| {
            let mut vertex_heads = Vec::new();
            let mut numerators = Vec::new();
            for (_, _, vertex) in graph.underlying.iter_nodes() {
                let id = vertex.vertex_rule.expect("FeynKit sets every vertex rule");
                let name = model.vertex_rule_by_id(id).unwrap().name.clone();
                let numerator = vertex.num.value.clone();
                vertex_heads.push((name, count(&numerator, *EPSILON_SYMBOL), chiral(&numerator)));
                numerators.push(numerator);
            }
            let evaluation = evaluate_forest(
                &mut graph,
                &model,
                settings,
                &ForestRequest {
                    records: RecordLevel::ElementsAndNumerators,
                },
            )
            .unwrap_or_else(|error| {
                panic!("{} graph {index}: evaluate_forest: {error:?}", variant.name)
            });
            Single {
                rules,
                vertex_heads,
                numerators,
                evaluation,
            }
        })
        .collect();
    Probe {
        model,
        generated,
        graphs,
    }
}

/// At most `limit` characters of a canonical form (diagnostics only).
fn short(value: &Atom, limit: usize) -> String {
    let text = value.to_canonical_string();
    if text.chars().count() <= limit {
        text
    } else {
        format!(
            "{}... [{} chars]",
            text.chars().take(limit).collect::<String>(),
            text.len()
        )
    }
}

/// The forms the probe reads: vertex numerators, raw keys and their free slots (truncated).
fn dump(what: &str, single: &Single) {
    for (index, numerator) in single.numerators.iter().enumerate() {
        println!(
            "EPSILON_PAIR DUMP {what} vertex {index}: {}",
            short(numerator, 1500)
        );
    }
    if let Some(raw) = &single.evaluation.raw_keys {
        for (key, value) in raw {
            println!(
                "EPSILON_PAIR DUMP {what} raw key {key:?}: {}",
                short(value, 2500)
            );
        }
        let slots: Vec<String> = free_slots(raw)
            .iter()
            .map(|(dimension, label)| format!("mink({dimension}, {label})"))
            .collect();
        println!("EPSILON_PAIR DUMP {what} free slots: {slots:?}");
    }
}

// --- closing the photon slots -------------------------------------------------------------------

const V: i64 = 91;
const U: i64 = 92;

/// The free Minkowski slots of `keys`: the `(dimension, label)` of every `mink(dimension, label)`
/// whose label occurs once in a term, over every term of every key (the open photon slots after the
/// integration, whatever their labels).
fn free_slots(keys: &LaurentKeys) -> Vec<(Atom, Atom)> {
    let minkowski = Minkowski::selfless_symbol();
    let mut free: BTreeMap<String, (Atom, Atom)> = BTreeMap::new();
    for value in keys.values() {
        let expanded = value.expand();
        let terms: Vec<AtomView<'_>> = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().collect(),
            view => vec![view],
        };
        for term in terms {
            let mut seen: BTreeMap<String, (usize, Atom, Atom)> = BTreeMap::new();
            term.visitor(&mut |part| {
                if let AtomView::Fun(function) = part
                    && function.get_symbol() == minkowski
                    && function.get_nargs() == 2
                {
                    let label = function.get(1).to_owned();
                    let entry = seen.entry(label.to_canonical_string()).or_insert((
                        0,
                        function.get(0).to_owned(),
                        label,
                    ));
                    entry.0 += 1;
                }
                true
            });
            for (name, (n, dimension, label)) in seen {
                if n == 1 {
                    free.entry(name).or_insert((dimension, label));
                }
            }
        }
    }
    free.into_values().collect()
}

/// A test vector `P(id)` on the slot `mink(dimension, label)`.
fn slot_vector(id: i64, (dimension, label): &(Atom, Atom)) -> Atom {
    function!(
        GS.external_mom,
        Atom::num(id),
        Minkowski {}.to_symbolic([dimension.clone(), label.clone()])
    )
}

/// `uv_bmhv_canonical_keys.rs`'s `in_components`, restated: a compact vector inside a tensor head
/// that is not linear, written in components with a fresh dummy, so that Spenso reads it.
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
            let label = symbol!(format!("epsilon_pair_probe::k{next}"));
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

/// Idenso's BMHV algebra with the Levi-Civita contraction on, then dot products (the test's own
/// reduction, as in the chiral-QED and canonical-keys tests).
fn reduce(expression: &Atom) -> Atom {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh")).expect("two distinct dimensions");
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let components = in_components(&expression.expand()).expand();
    let cooked = cooking
        .try_cook(components.as_view())
        .expect("the expression cooks");
    let simplified = SymbolicTensor::infer_indexed(cooked)
        .and_then(|tensor| tensor.simplify_algebra(&settings))
        .and_then(|tensor| tensor.to_dots())
        .unwrap_or_else(|error| panic!("the BMHV algebra: {error:?} on {expression}"));
    cooking.uncook(simplified.expression().as_view()).expand()
}

/// The raw keys with their two free slots closed by `u` and `v` (in the order of [`free_slots`]; the
/// observables are symmetric in `u` and `v`).
fn closed(keys: &LaurentKeys, what: &str) -> BTreeMap<(u32, u32), Atom> {
    if keys.values().all(|value| value.expand().is_zero()) {
        return keys.keys().map(|key| (*key, Atom::Zero)).collect();
    }
    let slots = free_slots(keys);
    assert_eq!(
        slots.len(),
        2,
        "{what}: the free Minkowski slots of the keys are {:?}, expected the two photon slots",
        slots
            .iter()
            .map(|(dimension, label)| format!("mink({dimension}, {label})"))
            .collect::<Vec<_>>()
    );
    keys.iter()
        .map(|(key, value)| {
            let contracted =
                (value * slot_vector(U, &slots[0]) * slot_vector(V, &slots[1])).expand();
            (*key, reduce(&contracted))
        })
        .collect()
}

fn momentum(id: i64, dimension: Atom) -> Atom {
    function!(
        GS.external_mom,
        Atom::num(id),
        Minkowski {}.to_symbolic([dimension])
    )
}

fn dot(a: &Atom, b: &Atom) -> Atom {
    function!(SPENSO_TAG.dot, a, b)
}

fn inv(name: &str) -> Atom {
    Atom::var(symbol!(format!("probe_inv::{name}")))
}

/// The scalar products as `up`, `vp`, `uv` (barred), `pb2`, `ph2` (`p = P(0)`, the full square
/// `pb2 + ph2`).
fn read_invariants(value: &Atom) -> Atom {
    let bar = |id| momentum(id, Atom::num(4));
    let mut value = value.clone();
    for ((a, b), name) in [
        ((U, 0), "up"),
        ((V, 0), "vp"),
        ((U, V), "uv"),
        ((0, 0), "pb2"),
    ] {
        value = value
            .replace(dot(&bar(a), &bar(b)))
            .with(inv(name))
            .replace(dot(&bar(b), &bar(a)))
            .with(inv(name));
    }
    let hat = momentum(0, Atom::var(ufo("dh")));
    let full = momentum(0, Atom::var(GS.dim));
    value
        .replace(dot(&hat, &hat))
        .with(inv("ph2"))
        .replace(dot(&full, &full))
        .with(inv("pb2") + inv("ph2"))
        .expand()
}

/// Closed keys of one graph in units `i/(16 pi^2)`, couplings in the model's parameters.
fn projected(model: &Model, single: &Single, what: &str) -> BTreeMap<(u32, u32), Atom> {
    let raw = single
        .evaluation
        .raw_keys
        .as_ref()
        .unwrap_or_else(|| panic!("{what}: no raw keys at RecordLevel::ElementsAndNumerators"));
    let units = units_one_loop();
    closed(raw, what)
        .into_iter()
        .map(|(key, value)| {
            let in_parameters = couplings_written_in_parameters(model, &value)
                .unwrap_or_else(|error| panic!("{what}: couplings in parameters: {error:?}"));
            (key, (read_invariants(&in_parameters) / &units).expand())
        })
        .collect()
}

/// The key-by-key sum of the graphs' projected keys (the class value).
fn summed(values: &[BTreeMap<(u32, u32), Atom>]) -> BTreeMap<(u32, u32), Atom> {
    let mut out: BTreeMap<(u32, u32), Atom> = BTreeMap::new();
    for value in values {
        for (key, coefficient) in value {
            let entry = out.entry(*key).or_insert(Atom::Zero);
            *entry = (&*entry + coefficient).expand();
        }
    }
    out
}

/// Every graph of a probe projected, with one evidence line each.
fn projected_all(what: &str, probe: &Probe) -> Vec<BTreeMap<(u32, u32), Atom>> {
    probe
        .graphs
        .iter()
        .enumerate()
        .map(|(index, single)| {
            let name = format!("{what}[{index}]");
            let value = projected(&probe.model, single, &name);
            report(&name, probe, single, &value);
            value
        })
        .collect()
}

/// What a projected value must not hold.
fn leftovers(value: &Atom) -> Vec<String> {
    let mut out = Vec::new();
    for (name, head) in [
        ("Idenso epsilon", *EPSILON_SYMBOL),
        ("levi_civita", levi_civita_symbol()),
        ("gamma", AGS.gamma),
        ("gamma5", AGS.gamma5),
        ("projp", AGS.projp),
        ("projm", AGS.projm),
    ] {
        let n = count(value, head);
        if n > 0 {
            out.push(format!("{name} x{n}"));
        }
    }
    for symbol in [GS.m_uv_vacuum, GS.m_uv_expansion] {
        if value.contains_symbol(symbol) {
            out.push("auxiliary mass".to_owned());
        }
    }
    let text = value.to_canonical_string();
    for word in [
        "log",
        "zeta",
        "EulerGamma",
        "RustRed",
        "feynkit_generator",
        "mink",
        "bis",
        "GC_",
    ] {
        if text.contains(word) {
            out.push(format!("{word} left"));
        }
    }
    out
}

/// The differences of `actual` from `sign` times `expected`, key by key (a missing key is zero).
fn differences(
    actual: &BTreeMap<(u32, u32), Atom>,
    expected: &BTreeMap<(u32, u32), Atom>,
    sign: i64,
    what: &str,
) -> Vec<String> {
    let keys: BTreeSet<(u32, u32)> = actual.keys().chain(expected.keys()).copied().collect();
    let mut out = Vec::new();
    for key in keys {
        let a = actual.get(&key).cloned().unwrap_or(Atom::Zero);
        let e = expected.get(&key).cloned().unwrap_or(Atom::Zero);
        let difference = (&a - &(Atom::num(sign) * &e)).expand();
        if !difference.is_zero() {
            out.push(format!(
                "{what}: key {key:?}: actual {a}; expected {sign} x ({e}); difference {difference}"
            ));
        }
        for leftover in leftovers(&a) {
            out.push(format!("{what}: key {key:?}: {leftover}"));
        }
    }
    out
}

/// The written keys equal the raw keys by value through the engine's own key writer, per graph.
fn written_equals_raw(probe: &Probe, settings: &UVgenerationSettings, what: &str) {
    for (index, single) in probe.graphs.iter().enumerate() {
        let raw = single
            .evaluation
            .raw_keys
            .as_ref()
            .unwrap_or_else(|| panic!("{what}[{index}]: no raw keys"));
        by_value::assert_keys(
            settings,
            &probe.model,
            &single.evaluation.keys,
            raw,
            &format!("{what}[{index}]: written keys against raw keys"),
        );
    }
}

/// One line of evidence per graph (counts; the (0,1) value is short).
fn report(what: &str, probe: &Probe, single: &Single, projected: &BTreeMap<(u32, u32), Atom>) {
    let written_lc: usize = single
        .evaluation
        .keys
        .values()
        .map(|value| count(value, levi_civita_symbol()))
        .sum();
    let raw_eps: usize = single
        .evaluation
        .raw_keys
        .as_ref()
        .map(|keys| {
            keys.values()
                .map(|value| count(value, *EPSILON_SYMBOL))
                .sum()
        })
        .unwrap_or(0);
    let numerator_eps: usize = single
        .evaluation
        .numerators_at_tag_zero
        .iter()
        .map(|(_, numerator)| count(numerator, *EPSILON_SYMBOL))
        .sum();
    let numerator_chiral: usize = single
        .evaluation
        .numerators_at_tag_zero
        .iter()
        .map(|(_, numerator)| chiral(numerator))
        .sum();
    println!(
        "EPSILON_PAIR {what}: generated {} graph(s), rules {:?}, vertex heads (rule, eps, chiral) {:?}; \
         numerators at tag zero {} (eps heads {numerator_eps}, chiral heads {numerator_chiral}); \
         written keys {:?} (levi_civita heads {written_lc}); raw eps heads {raw_eps}; \
         projected (0,1) = {}",
        probe.generated,
        single.rules,
        single.vertex_heads,
        single.evaluation.numerators_at_tag_zero.len(),
        single.evaluation.keys.keys().collect::<Vec<_>>(),
        projected.get(&(0, 1)).cloned().unwrap_or(Atom::Zero),
    );
}

// --- the frozen predictions ---------------------------------------------------------------------

/// C0 (and A), per graph: `key(0,1)/units = R = (cE ee^2/3)(pb2 + ph2)(up vp - uv pb2)`, every
/// other key zero; scaled by `factor` (2 for the sum of the two graphs).
fn expected_c0(factor: i64) -> BTreeMap<(u32, u32), Atom> {
    let ce = Atom::var(ufo("cE"));
    let ee = Atom::var(ufo("ee"));
    let value = Atom::num(factor) * ce * ee.pow(2_i64) / Atom::num(3)
        * (inv("pb2") + inv("ph2"))
        * (inv("up") * inv("vp") - inv("uv") * inv("pb2"));
    BTreeMap::from([((0, 1), value.expand())])
}

/// N: `ee^2` times the fixture's `one_loop.pi1` = `(-2/3 pb2 - 1/3 ph2) uv + 2/3 up vp`.
fn expected_n() -> BTreeMap<(u32, u32), Atom> {
    let ee = Atom::var(ufo("ee"));
    let value = ee.pow(2_i64)
        * ((Atom::num(-2) / Atom::num(3) * inv("pb2") - Atom::num(1) / Atom::num(3) * inv("ph2"))
            * inv("uv")
            + Atom::num(2) / Atom::num(3) * inv("up") * inv("vp"));
    BTreeMap::from([((0, 1), value.expand())])
}

fn assert_none(problems: Vec<String>) {
    for problem in &problems {
        println!("EPSILON_PAIR MISMATCH {problem}");
    }
    assert!(
        problems.is_empty(),
        "{} mismatch(es), listed above",
        problems.len()
    );
}

/// Each generated C0 graph holds the file tensor at `V_EPS` and a chiral projector at `V_AFF`, in one
/// integrand.
fn joint_problems(probe: &Probe) -> Vec<String> {
    let mut out = Vec::new();
    for (index, single) in probe.graphs.iter().enumerate() {
        let at = |rule: &str| -> (usize, usize) {
            single
                .vertex_heads
                .iter()
                .filter(|(name, _, _)| name == rule)
                .fold((0, 0), |(e, c), (_, eps, chi)| (e + eps, c + chi))
        };
        let (eps_v, chiral_v) = at("V_EPS");
        let (eps_a, chiral_a) = at("V_AFF");
        if !(eps_v >= 1 && chiral_v == 0 && eps_a == 0 && chiral_a >= 1) {
            out.push(format!(
                "joint[{index}]: V_EPS heads eps {eps_v} chiral {chiral_v}; V_AFF heads eps {eps_a} chiral {chiral_a}"
            ));
        }
    }
    out
}

// --- the tests ----------------------------------------------------------------------------------

/// The component anchor, in the readout's explicit representation (`D = 4`, `GF(p)`): Clifford with
/// `g = diag(+,-,-,-)`, `g5 = i g0 g1 g2 g3`, `eps^{0123} = +1`, `tr[g^a g^b g^c g^d g5] = -4i eps^{abcd}`,
/// and Chisholm as control A uses it, for all `mu, a, b`.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_component_anchor() {
    type M = Vec<Vec<u64>>;
    let rep = Representation::new(PrimeField::standard(), 4).unwrap();
    let f = rep.field().clone();
    let n = rep.spinor_dim();
    let zero = || -> M { vec![vec![0; n]; n] };
    let mul = |a: &M, b: &M| -> M {
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| (0..n).fold(0, |s, k| f.add(s, f.mul(a[i][k], b[k][j]))))
                    .collect()
            })
            .collect()
    };
    let add = |a: &M, b: &M| -> M {
        (0..n)
            .map(|i| (0..n).map(|j| f.add(a[i][j], b[i][j])).collect())
            .collect()
    };
    let scale = |s: u64, a: &M| -> M {
        (0..n)
            .map(|i| (0..n).map(|j| f.mul(s, a[i][j])).collect())
            .collect()
    };
    let neg = |x: u64| f.sub(0, x);
    let metric = |mu: usize, nu: usize| -> u64 {
        if mu != nu {
            0
        } else if mu == 0 {
            1
        } else {
            neg(1)
        }
    };
    let mut unit = zero();
    for (a, row) in unit.iter_mut().enumerate() {
        row[a] = 1;
    }
    let g: Vec<M> = (0..4)
        .map(|mu| {
            (0..n)
                .map(|a| (0..n).map(|b| rep.gamma().get(&[mu, a, b])).collect())
                .collect()
        })
        .collect();
    let g5: M = (0..n)
        .map(|a| (0..n).map(|b| rep.gamma5().get(&[a, b])).collect())
        .collect();
    let i = rep.i();
    let mut problems = Vec::new();
    for mu in 0..4 {
        for nu in 0..4 {
            let anticommutator = add(&mul(&g[mu], &g[nu]), &mul(&g[nu], &g[mu]));
            if anticommutator != scale(f.mul(2, metric(mu, nu)), &unit) {
                problems.push(format!("Clifford {mu}{nu}"));
            }
        }
    }
    if g5 != scale(i, &mul(&mul(&mul(&g[0], &g[1]), &g[2]), &g[3])) {
        problems.push("g5 != i g0 g1 g2 g3".to_owned());
    }
    if rep.eps().get(&[0, 1, 2, 3]) != 1 {
        problems.push("eps^{0123} != +1".to_owned());
    }
    let minus_4i = neg(f.mul(4, i));
    for c in 0..256usize {
        let ix = [c / 64, (c / 16) % 4, (c / 4) % 4, c % 4];
        let m = mul(
            &mul(&mul(&mul(&g[ix[0]], &g[ix[1]]), &g[ix[2]]), &g[ix[3]]),
            &g5,
        );
        let trace = (0..n).fold(0, |s, k| f.add(s, m[k][k]));
        if trace != f.mul(minus_4i, rep.eps().get(&ix)) {
            problems.push(format!("trace {ix:?}"));
        }
    }
    let mut chisholm = 0;
    for mu in 0..4 {
        for a in 0..4 {
            for b in 0..4 {
                let mut lhs = zero();
                for s in 0..4 {
                    let coefficient = neg(f.mul(rep.eps().get(&[mu, a, b, s]), metric(s, s)));
                    lhs = add(&lhs, &scale(coefficient, &g[s]));
                }
                let mut combination = mul(&mul(&g[mu], &g[a]), &g[b]);
                combination = add(&combination, &scale(neg(metric(mu, a)), &g[b]));
                combination = add(&combination, &scale(metric(mu, b), &g[a]));
                combination = add(&combination, &scale(neg(metric(a, b)), &g[mu]));
                let rhs = scale(i, &mul(&combination, &g5));
                if lhs != rhs {
                    problems.push(format!("Chisholm {mu}{a}{b}"));
                }
                chisholm += 1;
            }
        }
    }
    println!(
        "EPSILON_PAIR component anchor: spinor dim {n}, p = {}, Clifford 16, trace 256, Chisholm {chisholm}, \
         problems {}",
        PrimeField::standard().p(),
        problems.len()
    );
    assert_none(problems);
}

/// The probe's lorentz texts in the index model at the level `run` (`check_structure`, whose
/// signature is the same at the pinned head and in the shared tree; the rule-aware
/// `check_levi_civita` changed its leg argument in the shared tree and is not called): the
/// qualified file-convention Levi-Civita structures and the anchor pass; a hatted open slot is
/// refused.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_legality() {
    let mut problems = Vec::new();
    let hatted = EPS_C0.replacen("Bar(idx(1,1))", "Hat(idx(1,1))", 1);
    let anchor = anchor();
    for (what, text, legal) in [
        ("C0", EPS_C0, true),
        ("O", EPS_O, true),
        ("Pi", EPS_PI, true),
        ("R1", EPS_R1, true),
        ("R2", EPS_R2, true),
        ("Z", EPS_Z, true),
        ("A", anchor.as_str(), true),
        ("HAT", hatted.as_str(), false),
    ] {
        let verdict =
            check_structure(text, LorentzLevel::Run, what).map_err(|refusal| refusal.name());
        println!("EPSILON_PAIR legality {what}: {verdict:?}");
        if verdict.is_ok() != legal {
            problems.push(format!("{what}: {verdict:?}, expected legal = {legal}"));
        }
    }
    assert_none(problems);
}

/// The one-loop units: `c = -i/(16 pi^2)`, so keys over the Minkowski value are `i/(16 pi^2)`.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_units() {
    test_initialise().unwrap();
    let pi_squared = Atom::parse("𝜋^2", "vakint", Default::default()).unwrap();
    let expected = (Atom::i() / (Atom::num(16) * pi_squared)).expand();
    let difference = (&units_one_loop() - &expected).expand();
    assert!(
        difference.is_zero(),
        "units: {} against {expected}",
        units_one_loop()
    );
}

/// Prints the problems found so far (they are asserted at the end of the test, after the key-writer
/// check, so that one run shows both).
fn noted(problems: Vec<String>) -> Vec<String> {
    for problem in &problems {
        println!("EPSILON_PAIR MISMATCH {problem}");
    }
    problems
}

/// N: the generated `V_AFF x V_AFF` bubble (no Levi-Civita tensor) equals `ee^2` times the verified
/// fixture value `one_loop.pi1` (normalisation, loop sign and slot closure of generated graphs).
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_n_vector_bubble() {
    test_initialise().unwrap();
    let variant = Variant {
        name: "N",
        aff: AFF_R,
        eps: None,
    };
    let probe = probe(&variant, &bmhv());
    dump("N[0]", &probe.graphs[0]);
    let values = projected_all("N", &probe);
    let problems = noted(differences(&values[0], &expected_n(), 1, "N[0]"));
    written_equals_raw(&probe, &bmhv(), "N");
    assert_none(problems);
}

/// C0: the file tensor and the chiral trace in one generated integrand, per graph and summed,
/// against the frozen value.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_c0_joint() {
    test_initialise().unwrap();
    let probe = probe(&c0(), &bmhv());
    for (index, single) in probe.graphs.iter().enumerate() {
        dump(&format!("C0[{index}]"), single);
    }
    let mut problems = joint_problems(&probe);
    let values = projected_all("C0", &probe);
    for (index, value) in values.iter().enumerate() {
        problems.extend(differences(
            value,
            &expected_c0(1),
            1,
            &format!("C0[{index}]"),
        ));
    }
    problems.extend(differences(
        &summed(&values),
        &expected_c0(2),
        1,
        "C0 summed",
    ));
    let problems = noted(problems);
    written_equals_raw(&probe, &bmhv(), "C0");
    assert_none(problems);
}

/// A: the same vertex without a Levi-Civita tensor (Chisholm, `g5 = P_R - P_L`) gives C0's value,
/// against the frozen value and against C0's evaluation (per graph and summed).
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_anchor_equals_c0() {
    test_initialise().unwrap();
    let reference = projected_all("C0", &probe(&c0(), &bmhv()));
    let variant = Variant::new("A", AFF_R, &anchor(), "GC_ANCHOR");
    let probe = probe(&variant, &bmhv());
    let mut problems = Vec::new();
    for (index, single) in probe.graphs.iter().enumerate() {
        let eps_heads: usize = single.vertex_heads.iter().map(|(_, eps, _)| eps).sum();
        if eps_heads != 0 {
            problems.push(format!(
                "A[{index}]: {eps_heads} Levi-Civita heads in the vertices"
            ));
        }
    }
    let values = projected_all("A", &probe);
    for (index, value) in values.iter().enumerate() {
        let what = format!("A[{index}]");
        problems.extend(differences(
            value,
            &expected_c0(1),
            1,
            &format!("{what} against the frozen value"),
        ));
        problems.extend(differences(
            value,
            &reference[index],
            1,
            &format!("{what} against C0[{index}]"),
        ));
    }
    problems.extend(differences(
        &summed(&values),
        &summed(&reference),
        1,
        "A summed against C0 summed",
    ));
    let problems = noted(problems);
    written_equals_raw(&probe, &bmhv(), "A");
    assert_none(problems);
}

/// Sign, permutation, renaming and chirality controls against C0's evaluation (ratios +1 or -1),
/// per graph (generation order) and summed.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_controls_signs() {
    test_initialise().unwrap();
    let reference = projected_all("C0", &probe(&c0(), &bmhv()));
    let reference_sum = summed(&reference);
    let controls = [
        (Variant::new("S", AFF_R, EPS_S, "GC_EPS"), -1),
        (Variant::new("O", AFF_R, EPS_O, "GC_EPS"), -1),
        (Variant::new("Pi", AFF_R, EPS_PI, "GC_EPS"), 1),
        (Variant::new("R1", AFF_R, EPS_R1, "GC_EPS"), 1),
        (Variant::new("R2", AFF_R, EPS_R2, "GC_EPS"), 1),
        (Variant::new("L", AFF_L, EPS_C0, "GC_EPS"), -1),
        (Variant::new("SL", AFF_L, EPS_S, "GC_EPS"), 1),
    ];
    let mut problems = Vec::new();
    for (variant, sign) in &controls {
        let probe = probe(variant, &bmhv());
        let values = projected_all(variant.name, &probe);
        let mut found = Vec::new();
        for (index, value) in values.iter().enumerate() {
            found.extend(differences(
                value,
                &reference[index],
                *sign,
                &format!("{}[{index}]", variant.name),
            ));
        }
        found.extend(differences(
            &summed(&values),
            &reference_sum,
            *sign,
            &format!("{} summed", variant.name),
        ));
        println!(
            "EPSILON_PAIR control {} (predicted {sign:+} x C0): {}",
            variant.name,
            if found.is_empty() {
                "as predicted"
            } else {
                "MISMATCH"
            }
        );
        problems.extend(found);
    }
    assert_none(problems);
}

/// Correct zeros: no `gamma5` in the trace (V) and `eps p p` (Z) give every key zero in every graph.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_controls_zeros() {
    test_initialise().unwrap();
    let mut problems = Vec::new();
    for variant in [
        Variant::new("V", AFF_V, EPS_C0, "GC_EPS"),
        Variant::new("Z", AFF_R, EPS_Z, "GC_EPS"),
    ] {
        let probe = probe(&variant, &bmhv());
        let values = projected_all(variant.name, &probe);
        for (index, single) in probe.graphs.iter().enumerate() {
            let raw = single.evaluation.raw_keys.as_ref();
            println!(
                "EPSILON_PAIR control {}[{index}]: raw keys {} ({} nonzero before the closure)",
                variant.name,
                raw.map(|keys| keys.len()).unwrap_or(0),
                raw.map(|keys| keys.values().filter(|v| !v.expand().is_zero()).count())
                    .unwrap_or(0)
            );
            problems.extend(differences(
                &values[index],
                &BTreeMap::new(),
                1,
                &format!("{}[{index}]", variant.name),
            ));
        }
    }
    assert_none(problems);
}

/// Route T0: contract first (`open_slot_threshold = 0`) gives the open-slot route's value, per graph.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_route_contract_first() {
    test_initialise().unwrap();
    let open = probe(&c0(), &bmhv());
    let first = probe(&c0(), &bmhv_with(0));
    let reference = projected_all("C0", &open);
    let values = projected_all("T0", &first);
    let mut problems = Vec::new();
    for (index, value) in values.iter().enumerate() {
        problems.extend(differences(
            value,
            &reference[index],
            1,
            &format!("T0[{index}]"),
        ));
    }
    let problems = noted(problems);
    for (index, (routed, reference)) in first.graphs.iter().zip(&open.graphs).enumerate() {
        by_value::assert_keys(
            &bmhv(),
            &first.model,
            &routed.evaluation.keys,
            &reference.evaluation.keys,
            &format!("T0[{index}]: written keys against C0's"),
        );
    }
    written_equals_raw(&first, &bmhv_with(0), "T0");
    assert_none(problems);
}

fn route_direct(option: DirectOption, what: &str) {
    test_initialise().unwrap();
    let reference = probe(&c0(), &bmhv());
    let settings = direct(option);
    let routed = probe(&c0(), &settings);
    let mut problems = Vec::new();
    for (index, single) in routed.graphs.iter().enumerate() {
        println!(
            "EPSILON_PAIR {what}[{index}]: written keys {:?}, raw keys {}",
            single.evaluation.keys.keys().collect::<Vec<_>>(),
            if single.evaluation.raw_keys.is_some() {
                "present"
            } else {
                "absent"
            }
        );
        if single.evaluation.raw_keys.is_some() {
            let name = format!("{what}[{index}]");
            let value = projected(&routed.model, single, &name);
            report(&name, &routed, single, &value);
            problems.extend(differences(&value, &expected_c0(1), 1, &name));
        }
    }
    let problems = noted(problems);
    for (index, (single, base)) in routed.graphs.iter().zip(&reference.graphs).enumerate() {
        by_value::assert_keys(
            &bmhv(),
            &routed.model,
            &single.evaluation.keys,
            &base.evaluation.keys,
            &format!("{what}[{index}]: written keys against B*'s"),
        );
    }
    assert_none(problems);
}

/// Route DA: the direct method, option A, at ghost 0 gives B*'s keys.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_route_direct_a() {
    route_direct(DirectOption::A, "DA");
}

/// Route DC: the direct method, option C, at ghost 0 gives B*'s keys.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_route_direct_c() {
    route_direct(DirectOption::C, "DC");
}

// --- the written keys, decoded independently (loader_qualification revision) --------------------
//
// The key writer (`uv::blocks`, module documentation) writes a full external object by its barred
// and hatted parts: `pbar(i, mink(d, mu))`, `phat(i, mink(d, mu))`, `gbar(mink(d, mu), mink(d, nu))`,
// `ghat(..)`, a full square `dot(P(i, mink(4)), P(i, mink(4))) + dot(P(i, mink(dh)), P(i, mink(dh)))`,
// couplings in the model's input parameters. The decoder below undoes exactly these blocks by plain
// replacements: the two free slots closed with `u` and `v` (`pbar -> up, vp`; `phat -> uph, vph`;
// `gbar -> uv`; `ghat -> uvh`), the squares named `pb2` and `ph2`, the units `i/(16 pi^2)` divided
// out. Anything else left (a head, a symbol other than the invariants, `cE` and `ee`) is a form the
// decoder does not read: it is a fault, never a zero. It calls neither the key writer, nor the
// coupling map, nor `by_value`, nor Idenso.

/// The written representation a key map is read in. The decoder is declared for these two forms only.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Written {
    /// Bookkeeping B* (`UvLorentzScheme::Bmhv`): `bmhv_blocks/2`, keys `(r, k)`.
    Tagged,
    /// The direct method with its sub-option: `bmhv_direct/1`, keys `(0, k)`.
    Direct(DirectOption),
}

impl Written {
    fn form(self) -> KeyForm {
        match self {
            Self::Tagged => KeyForm::BMHV_BLOCKS,
            Self::Direct(_) => KeyForm::BMHV_DIRECT,
        }
    }

    /// The label (name and version) the decoder was written against.
    fn label(self) -> &'static str {
        match self {
            Self::Tagged => "bmhv_blocks/2",
            Self::Direct(_) => "bmhv_direct/1",
        }
    }
}

/// What a check found wrong (planted copies assert these by kind).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Fault {
    /// The key form is not the representation's, or a key does not fit the form.
    Representation,
    /// A route or clean-evidence field (C1 flags, uncovered sites, C12, fallbacks, direct readout).
    Evidence,
    /// No raw keys at `RecordLevel::ElementsAndNumerators`.
    RawAbsent,
    /// A raw key of a zero control that does not expand to zero (before any reduction of the test).
    RawNonzero,
    /// The kind of a zero differs from the prediction.
    ZeroKind,
    /// A predicted key that is not written (never read as zero).
    MissingKey,
    /// A written key that is not predicted.
    UnexpectedKey,
    /// A written key without exactly two free slots of the full dimension.
    Slots,
    /// A written key the decoder cannot read completely.
    Unsupported,
    /// A decoded value that differs from the analytic one.
    Value,
    /// The coefficient of `ph2` (the hatted part of the full square) differs from the analytic one.
    Hatted,
    /// A decoded value that is not symmetric under `u <-> v`.
    Symmetry,
}

#[derive(Debug, Clone)]
struct Problem {
    fault: Fault,
    text: String,
}

fn problem(fault: Fault, text: String) -> Problem {
    Problem { fault, text }
}

fn faults(problems: &[Problem]) -> BTreeSet<Fault> {
    problems.iter().map(|found| found.fault).collect()
}

/// Prints the written-key problems (asserted later, so that one run shows the old checks too).
fn noted_written(problems: Vec<Problem>) -> Vec<Problem> {
    for found in &problems {
        println!(
            "EPSILON_PAIR WRITTEN MISMATCH [{:?}] {}",
            found.fault, found.text
        );
    }
    problems
}

fn assert_written(problems: Vec<Problem>) {
    assert!(
        problems.is_empty(),
        "{} written-key problem(s), listed above",
        problems.len()
    );
}

fn inv_symbol(name: &str) -> Symbol {
    symbol!(format!("probe_inv::{name}"))
}

fn hat_dimension() -> Atom {
    Atom::var(ufo("dh"))
}

/// The one-loop units written out, `i/(16 pi^2)` (the value `epsilon_pair_units` checks
/// `units_one_loop` against), so that the decoder reads no normalisation of Vakint.
fn units_literal() -> Atom {
    let pi_squared = Atom::parse("𝜋^2", "vakint", Default::default()).unwrap();
    (Atom::i() / (Atom::num(16) * pi_squared)).expand()
}

/// The free full slots of a written value: every `mink(dimension, label)` atom, as written, whose
/// label occurs once in a term; with its dimension.
fn written_free_slots(value: &Atom) -> Vec<(Atom, Atom)> {
    let minkowski = Minkowski::selfless_symbol();
    let mut free: BTreeMap<String, (Atom, Atom)> = BTreeMap::new();
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    for term in terms {
        let mut seen: BTreeMap<String, (usize, Atom, Atom)> = BTreeMap::new();
        term.visitor(&mut |part| {
            if let AtomView::Fun(function) = part
                && function.get_symbol() == minkowski
                && function.get_nargs() == 2
            {
                let label = function.get(1).to_owned();
                let entry = seen.entry(label.to_canonical_string()).or_insert((
                    0,
                    part.to_owned(),
                    function.get(0).to_owned(),
                ));
                entry.0 += 1;
            }
            true
        });
        for (name, (n, slot, dimension)) in seen {
            if n == 1 {
                free.entry(name).or_insert((slot, dimension));
            }
        }
    }
    free.into_values().collect()
}

/// `value` with the slot `u` closed by `u` and the slot `v` by `v`, and the squares named.
fn closed_written(value: &Atom, u: &Atom, v: &Atom) -> Atom {
    let p = Atom::num(0);
    let bar = momentum(0, Atom::num(4));
    let hat = momentum(0, hat_dimension());
    value
        .replace(function!(pbar_symbol(), &p, u))
        .with(inv("up"))
        .replace(function!(pbar_symbol(), &p, v))
        .with(inv("vp"))
        .replace(function!(phat_symbol(), &p, u))
        .with(inv("uph"))
        .replace(function!(phat_symbol(), &p, v))
        .with(inv("vph"))
        .replace(function!(gbar_symbol(), u, v))
        .with(inv("uv"))
        .replace(function!(gbar_symbol(), v, u))
        .with(inv("uv"))
        .replace(function!(ghat_symbol(), u, v))
        .with(inv("uvh"))
        .replace(function!(ghat_symbol(), v, u))
        .with(inv("uvh"))
        .replace(dot(&bar, &bar))
        .with(inv("pb2"))
        .replace(dot(&hat, &hat))
        .with(inv("ph2"))
        .expand()
}

/// What the decoder did not read: every head, and every symbol other than the invariants, `cE` and
/// `ee`.
fn foreign_parts(value: &Atom) -> Vec<String> {
    let allowed: Vec<Symbol> = ["up", "vp", "uv", "pb2", "ph2", "uph", "vph", "uvh"]
        .iter()
        .map(|name| inv_symbol(name))
        .chain([ufo("cE"), ufo("ee")])
        .collect();
    let mut out = BTreeSet::new();
    value.as_view().visitor(&mut |part| {
        match part {
            AtomView::Fun(function) => {
                out.insert(format!("head {}", function.get_symbol().get_name()));
            }
            AtomView::Var(variable) if !allowed.contains(&variable.get_symbol()) => {
                out.insert(format!("symbol {}", variable.get_symbol().get_name()));
            }
            _ => {}
        }
        true
    });
    out.into_iter().collect()
}

/// One written key value decoded independently, in units `i/(16 pi^2)`: exactly two free slots of
/// the full dimension, nothing left unread, symmetric under `u <-> v`.
fn decode_written(value: &Atom, what: &str) -> Result<Atom, Problem> {
    let slots = written_free_slots(value);
    let full = Atom::var(GS.dim);
    if slots.len() != 2 || slots.iter().any(|(_, dimension)| *dimension != full) {
        let listed: Vec<String> = slots
            .iter()
            .map(|(slot, _)| slot.to_canonical_string())
            .collect();
        return Err(problem(
            Fault::Slots,
            format!("{what}: free slots {listed:?}, expected two of dimension {full}"),
        ));
    }
    let units = units_literal();
    let decoded = (closed_written(value, &slots[0].0, &slots[1].0) / &units).expand();
    let foreign = foreign_parts(&decoded);
    if !foreign.is_empty() {
        return Err(problem(
            Fault::Unsupported,
            format!("{what}: not read by the decoder: {foreign:?}"),
        ));
    }
    let swapped = (closed_written(value, &slots[1].0, &slots[0].0) / &units).expand();
    if !(&decoded - &swapped).expand().is_zero() {
        return Err(problem(
            Fault::Symmetry,
            format!("{what}: not symmetric under u <-> v: {decoded} against {swapped}"),
        ));
    }
    Ok(decoded)
}

/// A decoded value against the analytic one: the value, and the coefficient of `ph2` separately.
fn compared(actual: &Atom, expected: &Atom, what: &str) -> Vec<Problem> {
    let mut out = Vec::new();
    if !(actual - expected).expand().is_zero() {
        out.push(problem(
            Fault::Value,
            format!("{what}: decoded {actual}; analytic {expected}"),
        ));
    }
    let ph2 = inv_symbol("ph2");
    let (a, e) = (
        actual.derivative(ph2).expand(),
        expected.derivative(ph2).expand(),
    );
    if !(&a - &e).expand().is_zero() {
        out.push(problem(
            Fault::Hatted,
            format!("{what}: ph2 coefficient decoded {a}; analytic {e}"),
        ));
    }
    out
}

/// Decoded keys against analytic keys, key by key (a key on one side only is a fault).
fn compared_maps(
    actual: &BTreeMap<(u32, u32), Atom>,
    expected: &BTreeMap<(u32, u32), Atom>,
    what: &str,
) -> Vec<Problem> {
    let mut out = Vec::new();
    let keys: BTreeSet<(u32, u32)> = actual.keys().chain(expected.keys()).copied().collect();
    for key in keys {
        let name = format!("{what} key {key:?}");
        match (actual.get(&key), expected.get(&key)) {
            (Some(a), Some(e)) => out.extend(compared(a, e, &name)),
            (None, Some(_)) => out.push(problem(
                Fault::MissingKey,
                format!("{name}: predicted, not decoded"),
            )),
            (Some(a), None) if !a.expand().is_zero() => out.push(problem(
                Fault::UnexpectedKey,
                format!("{name}: decoded {a}, not predicted"),
            )),
            _ => {}
        }
    }
    out
}

/// `keys` times `sign`.
fn scaled(keys: &BTreeMap<(u32, u32), Atom>, sign: i64) -> BTreeMap<(u32, u32), Atom> {
    keys.iter()
        .map(|(key, value)| (*key, (Atom::num(sign) * value).expand()))
        .collect()
}

/// The written keys of one evaluation against the analytic keys: the form declared for the
/// representation (otherwise nothing is decoded), the key set exactly, each predicted key decoded
/// and compared. Returns the problems and the decoded keys.
fn written_problems(
    keys: &LaurentKeys,
    form: KeyForm,
    written: Written,
    expected: &BTreeMap<(u32, u32), Atom>,
    what: &str,
) -> (Vec<Problem>, BTreeMap<(u32, u32), Atom>) {
    let mut out = Vec::new();
    let mut decoded = BTreeMap::new();
    if form != written.form() || form.label() != written.label() {
        out.push(problem(
            Fault::Representation,
            format!(
                "{what}: written form {}; the decoder is declared for {} here",
                form.label(),
                written.label()
            ),
        ));
        return (out, decoded);
    }
    for key in keys.keys() {
        if matches!(written, Written::Direct(_)) && key.0 != 0 {
            out.push(problem(
                Fault::Representation,
                format!("{what}: key {key:?} carries a tag in the direct form"),
            ));
        }
        if !expected.contains_key(key) {
            out.push(problem(
                Fault::UnexpectedKey,
                format!("{what}: written key {key:?} is not predicted"),
            ));
        }
    }
    for (key, analytic) in expected {
        let Some(value) = keys.get(key) else {
            out.push(problem(
                Fault::MissingKey,
                format!("{what}: predicted key {key:?} is not written"),
            ));
            continue;
        };
        let name = format!("{what} key {key:?}");
        match decode_written(value, &name) {
            Ok(value) => {
                out.extend(compared(&value, analytic, &name));
                decoded.insert(*key, value);
            }
            Err(found) => out.push(found),
        }
    }
    (out, decoded)
}

/// The integral-request evidence of one direct evaluation under its declared sub-option. Nobody asked
/// for the census on this thread (the probe never does), so option A carries no option-C counts and
/// no census. Option C carries both: the counts equal the graph's own census rebuilt here field by
/// field (`OptionCReadout::from_census`, not called), no fallback, the ghost-one root counts at their
/// default (ghost 0: the root channels are added only at a ghost-one root under option C), at least
/// one scalar request, and every request at the graph's top (one loop: the only integrated node of
/// the forest is the top). The largest master order depends on the memo of the process and is
/// compared only through the rebuild.
fn census_problems(
    evaluation: &ForestEvaluation,
    readout: &DirectReadout,
    option: DirectOption,
    what: &str,
) -> Vec<Problem> {
    let mut out = Vec::new();
    let evidence = |text: String| problem(Fault::Evidence, format!("{what}: {text}"));
    if integral_request_census_asked() {
        out.push(evidence(
            "the integral-request census is asked for on this thread".to_owned(),
        ));
    }
    let requests = evaluation.integral_requests.as_ref();
    match option {
        DirectOption::A => {
            if let Some(counts) = &readout.option_c {
                out.push(evidence(format!(
                    "option C counts {counts:?} under option A"
                )));
            }
            if requests.is_some() {
                out.push(evidence(
                    "an integral-request census under option A".to_owned(),
                ));
            }
        }
        DirectOption::C => {
            let (Some(counts), Some(requests)) = (readout.option_c.as_ref(), requests) else {
                out.push(evidence(format!(
                    "option C: counts present {}, census present {}",
                    readout.option_c.is_some(),
                    requests.is_some()
                )));
                return out;
            };
            let rebuilt = OptionCReadout {
                fallbacks: requests.root.fallbacks,
                root: requests.root,
                scalar_order_max: requests.scalar.values().copied().max(),
                root_scalar_order_max: requests.root_scalar.values().copied().max(),
                master_order_max: requests.master_order_max,
            };
            if *counts != rebuilt {
                out.push(evidence(format!(
                    "option C counts {counts:?}; the census gives {rebuilt:?}"
                )));
            }
            if counts.fallbacks != 0 || requests.root.fallbacks != 0 {
                out.push(evidence(format!(
                    "option C: {} fallback(s) in the counts, {} in the census",
                    counts.fallbacks, requests.root.fallbacks
                )));
            }
            if counts.root != RootChannels::default() || requests.root != RootChannels::default() {
                out.push(evidence(format!(
                    "option C: ghost-one root counts {:?} / census {:?} at ghost 0",
                    counts.root, requests.root
                )));
            }
            if requests.scalar.is_empty() {
                out.push(evidence(
                    "option C: no scalar integral requested".to_owned(),
                ));
            }
            if requests.root_scalar != requests.scalar {
                out.push(evidence(format!(
                    "option C: {} scalar request(s), {} at the top, not the same requests",
                    requests.scalar.len(),
                    requests.root_scalar.len()
                )));
            }
        }
    }
    out
}

/// The route and clean evidence of one evaluation under its actual API: the representation's key
/// form, the direct readout (ghost 0: `not_requested`; the census by sub-option, `census_problems`)
/// or none and no census (B*), C1 clean,
/// nothing uncovered, no canonical fallback, the direct element checks clean, raw keys present, C12
/// computed and clean on an ordinary graph and the numerator record (tagged), no numerator record
/// (direct: not produced there).
fn evidence_problems(evaluation: &ForestEvaluation, written: Written, what: &str) -> Vec<Problem> {
    let mut out = Vec::new();
    let evidence = |text: String| problem(Fault::Evidence, format!("{what}: {text}"));
    if evaluation.key_form != written.form() || evaluation.key_form.label() != written.label() {
        out.push(problem(
            Fault::Representation,
            format!(
                "{what}: key form {} where {} is declared",
                evaluation.key_form.label(),
                written.label()
            ),
        ));
    }
    match (written, &evaluation.direct) {
        (Written::Tagged, None) => {}
        (Written::Direct(option), Some(readout)) => {
            if readout.option != option {
                out.push(evidence(format!(
                    "direct option {:?}, expected {option:?}",
                    readout.option
                )));
            }
            if readout.constant != ConstantCertificate::NotRequested {
                out.push(evidence(format!(
                    "constant certificate {}, expected not_requested at ghost 0",
                    readout.constant.label()
                )));
            }
            out.extend(census_problems(evaluation, readout, option, what));
        }
        (Written::Tagged, Some(readout)) => {
            out.push(evidence(format!("a direct readout {readout:?} under B*")));
        }
        (Written::Direct(_), None) => {
            out.push(evidence(
                "no direct readout under the direct method".to_owned(),
            ));
        }
    }
    if matches!(written, Written::Tagged) && evaluation.integral_requests.is_some() {
        out.push(evidence("an integral-request census under B*".to_owned()));
    }
    if !evaluation.checks.is_clean() {
        out.push(evidence(format!("C1 flags {:?}", evaluation.checks)));
    }
    if !evaluation.uncovered.is_empty() {
        out.push(evidence(format!(
            "{} site(s) uncovered by the key writer",
            evaluation.uncovered.len()
        )));
    }
    if evaluation.stats.canonical_fallbacks != 0 {
        out.push(evidence(format!(
            "{} canonical fallback(s)",
            evaluation.stats.canonical_fallbacks
        )));
    }
    if !evaluation
        .direct_element_checks
        .iter()
        .all(|checks| checks.is_clean())
    {
        out.push(evidence("a direct element check is not clean".to_owned()));
    }
    if evaluation.raw_keys.is_none() {
        out.push(problem(
            Fault::RawAbsent,
            format!("{what}: no raw keys at RecordLevel::ElementsAndNumerators"),
        ));
    }
    match written {
        Written::Tagged => {
            let c12 = &evaluation.c12;
            if !(c12.computed && c12.graph_ordinary && c12.is_clean() && c12.failures.is_empty()) {
                out.push(evidence(format!(
                    "C12 computed {}, ordinary {}, tagged {:?}, hatted children {:?}, {} failure(s)",
                    c12.computed,
                    c12.graph_ordinary,
                    c12.tagged_ordinary,
                    c12.hatted_ordinary_children,
                    c12.failures.len()
                )));
            }
            if evaluation.numerators_at_tag_zero.is_empty() {
                out.push(evidence("no numerator record at tag zero".to_owned()));
            }
        }
        Written::Direct(_) => {
            if !evaluation.numerators_at_tag_zero.is_empty() {
                out.push(evidence(
                    "a numerator record under the direct method".to_owned(),
                ));
            }
        }
    }
    out
}

/// Evidence and written keys of one evaluation (the planted copies are read through this).
fn evaluation_problems(
    evaluation: &ForestEvaluation,
    written: Written,
    expected: &BTreeMap<(u32, u32), Atom>,
    what: &str,
) -> Vec<Problem> {
    let mut out = evidence_problems(evaluation, written, what);
    out.extend(
        written_problems(
            &evaluation.keys,
            evaluation.key_form,
            written,
            expected,
            what,
        )
        .0,
    );
    out
}

/// One evidence line per graph for the written keys.
fn written_report(what: &str, single: &Single, decoded: &BTreeMap<(u32, u32), Atom>) {
    let evaluation = &single.evaluation;
    let at = decoded.get(&(0, 1)).cloned().unwrap_or(Atom::Zero);
    println!(
        "EPSILON_PAIR WRITTEN {what}: form {}, written keys {:?}, raw keys {}, C1 clean {}, \
         uncovered {}, C12 computed {} clean {}, direct {:?}, numerator records {}; \
         decoded (0,1) = {at}; ph2 coefficient = {}",
        evaluation.key_form.label(),
        evaluation.keys.keys().collect::<Vec<_>>(),
        match &evaluation.raw_keys {
            Some(raw) => format!("present ({} key(s))", raw.len()),
            None => "absent".to_owned(),
        },
        evaluation.checks.is_clean(),
        evaluation.uncovered.len(),
        evaluation.c12.computed,
        evaluation.c12.is_clean(),
        evaluation.direct,
        evaluation.numerators_at_tag_zero.len(),
        at.derivative(inv_symbol("ph2")).expand(),
    );
}

type WrittenKeys = BTreeMap<(u32, u32), Atom>;

/// Every graph of `probe` under `written`: evidence and written keys against `per_graph`, the
/// decoded sum against `sum`. Returns the problems and the decoded keys per graph.
fn written_all(
    what: &str,
    probe: &Probe,
    written: Written,
    per_graph: &BTreeMap<(u32, u32), Atom>,
    sum: &BTreeMap<(u32, u32), Atom>,
) -> (Vec<Problem>, Vec<WrittenKeys>) {
    let mut out = Vec::new();
    let mut decoded = Vec::new();
    for (index, single) in probe.graphs.iter().enumerate() {
        let name = format!("{what}[{index}]");
        out.extend(evidence_problems(&single.evaluation, written, &name));
        let (found, keys) = written_problems(
            &single.evaluation.keys,
            single.evaluation.key_form,
            written,
            per_graph,
            &name,
        );
        written_report(&name, single, &keys);
        out.extend(found);
        decoded.push(keys);
    }
    out.extend(compared_maps(
        &summed(&decoded),
        sum,
        &format!("{what} summed"),
    ));
    (out, decoded)
}

/// A zero control's raw keys, read before any reduction of this file: every value zero by
/// expansion alone (their presence is an evidence check).
fn raw_zero_problems(single: &Single, what: &str) -> Vec<Problem> {
    let Some(raw) = &single.evaluation.raw_keys else {
        return Vec::new();
    };
    raw.iter()
        .filter(|(_, value)| !value.expand().is_zero())
        .map(|(key, value)| {
            problem(
                Fault::RawNonzero,
                format!("{what}: raw key {key:?} = {}", short(value, 400)),
            )
        })
        .collect()
}

/// The kind of a zero: `before_integration` = the whole graph's numerator at tag zero (the first
/// record) is zero (Z, `eps p p`); otherwise it is nonzero and the zero is an evaluated one (V).
fn zero_kind_problems(single: &Single, before_integration: bool, what: &str) -> Vec<Problem> {
    let Some((_, numerator)) = single.evaluation.numerators_at_tag_zero.first() else {
        return vec![problem(
            Fault::Evidence,
            format!("{what}: no numerator record at tag zero"),
        )];
    };
    let zero = numerator.expand().is_zero();
    println!(
        "EPSILON_PAIR WRITTEN {what}: numerator at tag zero is zero: {zero} (predicted {before_integration})"
    );
    if zero == before_integration {
        Vec::new()
    } else {
        vec![problem(
            Fault::ZeroKind,
            format!("{what}: numerator at tag zero zero = {zero}, predicted {before_integration}"),
        )]
    }
}

/// `value` without its hatted terms (every term holding the hatted dimension or a hatted block):
/// the planted defect "a lost ph2".
fn drop_hatted(value: &Atom) -> Atom {
    let hatted = [ufo("dh"), phat_symbol(), ghat_symbol()];
    let expanded = value.expand();
    let terms: Vec<AtomView<'_>> = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().collect(),
        view => vec![view],
    };
    let mut kept = Atom::Zero;
    for term in terms {
        let owned = term.to_owned();
        if !hatted.iter().any(|symbol| owned.contains_symbol(*symbol)) {
            kept = &kept + &owned;
        }
    }
    kept.expand()
}

/// The old fallback's rule (`helpers/by_value.rs`, `verdict`), with its key-form function as a
/// parameter: equal when the expanded difference is zero or `form(difference)` is zero. With the
/// engine's own writer it is the rule the eleven tests above use.
fn old_rule_equal(
    model: &Model,
    form: &dyn Fn(&Atom) -> Atom,
    actual: &Atom,
    expected: &Atom,
) -> bool {
    let expected = couplings_written_in_parameters(model, expected)
        .unwrap_or_else(|error| panic!("couplings in parameters: {error:?}"));
    let difference = (actual - &expected).expand();
    difference.is_zero() || form(&difference).is_zero()
}

/// [`old_rule_equal`] on every key of either map (a missing key is zero there, as in `by_value`).
fn old_rule_keys(
    model: &Model,
    form: &dyn Fn(&Atom) -> Atom,
    actual: &LaurentKeys,
    expected: &LaurentKeys,
) -> bool {
    let keys: BTreeSet<(u32, u32)> = actual.keys().chain(expected.keys()).copied().collect();
    keys.into_iter().all(|key| {
        let zero = Atom::Zero;
        old_rule_equal(
            model,
            form,
            actual.get(&key).unwrap_or(&zero),
            expected.get(&key).unwrap_or(&zero),
        )
    })
}

/// A planted copy must raise every fault in `wanted`; one line either way.
fn planted(label: &str, found: &[Problem], wanted: &[Fault], failures: &mut Vec<String>) {
    let got = faults(found);
    let caught = !found.is_empty() && wanted.iter().all(|fault| got.contains(fault));
    println!(
        "EPSILON_PAIR PLANTED {label}: faults {got:?}; wanted {wanted:?}: {}",
        if caught { "caught" } else { "NOT CAUGHT" }
    );
    if !caught {
        failures.push(format!("{label}: faults {got:?}, wanted {wanted:?}"));
    }
}

/// A planted copy must raise `fault` with a text that names `part` (the rule meant to catch it, not
/// another one); one line either way.
fn planted_because(
    label: &str,
    found: &[Problem],
    fault: Fault,
    part: &str,
    failures: &mut Vec<String>,
) {
    let caught = found
        .iter()
        .any(|one| one.fault == fault && one.text.contains(part));
    println!(
        "EPSILON_PAIR PLANTED {label}: faults {:?}; wanted {fault:?} naming {part:?}: {}",
        faults(found),
        if caught { "caught" } else { "NOT CAUGHT" }
    );
    if !caught {
        failures.push(format!(
            "{label}: faults {:?}, wanted {fault:?} naming {part:?}",
            faults(found)
        ));
    }
}

/// A copy of `original` changed by `change` (planted census evidence).
fn census_plant(
    original: &ForestEvaluation,
    change: impl FnOnce(&mut ForestEvaluation),
) -> ForestEvaluation {
    let mut copy = original.clone();
    change(&mut copy);
    copy
}

/// `change` on the option-C counts of `evaluation`, if it has any.
fn on_counts(evaluation: &mut ForestEvaluation, change: impl FnOnce(&mut OptionCReadout)) {
    if let Some(counts) = evaluation
        .direct
        .as_mut()
        .and_then(|readout| readout.option_c.as_mut())
    {
        change(counts);
    }
}

/// `change` on the integral-request census of `evaluation`, if it has one.
fn on_census(evaluation: &mut ForestEvaluation, change: impl FnOnce(&mut IntegralRequests)) {
    if let Some(requests) = evaluation.integral_requests.as_mut() {
        change(requests);
    }
}

/// A planted copy of census evidence must differ from the original in its readout or census.
fn census_changed(
    label: &str,
    planted: &ForestEvaluation,
    original: &ForestEvaluation,
    failures: &mut Vec<String>,
) {
    if planted.direct == original.direct && planted.integral_requests == original.integral_requests
    {
        failures.push(format!("{label}: the plant changed nothing"));
    }
}

/// A planted copy of keys must differ from the original (an unchanged mutation proves nothing).
fn changed(label: &str, planted: &LaurentKeys, original: &LaurentKeys, failures: &mut Vec<String>) {
    if planted == original {
        failures.push(format!("{label}: the plant changed nothing"));
    }
}

/// A slot `mink(dimension, label)` of this file.
fn test_slot(dimension: Atom, name: &str) -> Atom {
    Minkowski {}.to_symbolic([
        dimension,
        Atom::var(symbol!(format!("epsilon_pair_probe::{name}"))),
    ])
}

/// R written BY HAND in the documented form `bmhv_blocks/2`, with the units:
/// `units (cE ee^2/3) (pb2 + ph2) (pbar(0,a) pbar(0,b) - gbar(a,b) pb2)`.
fn handwritten_r(a: &Atom, b: &Atom) -> Atom {
    let p = Atom::num(0);
    let bar = momentum(0, Atom::num(4));
    let hat = momentum(0, hat_dimension());
    let pb2 = dot(&bar, &bar);
    let ph2 = dot(&hat, &hat);
    let c = Atom::var(ufo("cE")) * Atom::var(ufo("ee")).pow(2_i64) / Atom::num(3);
    let open = function!(pbar_symbol(), &p, a) * function!(pbar_symbol(), &p, b)
        - function!(gbar_symbol(), a, b) * &pb2;
    (units_literal() * c * (&pb2 + &ph2) * open).expand()
}

/// The decoder itself, without the engine: R written by hand in the documented form decodes to the
/// analytic R; each planted change is caught by kind (lost ph2, missing key, sign, extra key, a block
/// foreign to graph keys, the wrong form, a tag in the direct form, a slot of dimension 4, missing
/// units, hatted slots, an asymmetric term).
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_decoder_controls() {
    test_initialise().unwrap();
    let r = expected_c0(1);
    let (a, b) = (
        test_slot(Atom::var(GS.dim), "a"),
        test_slot(Atom::var(GS.dim), "b"),
    );
    let value = handwritten_r(&a, &b);
    let keys: LaurentKeys = BTreeMap::from([((0, 1), value.clone())]);
    let tagged = |keys: &LaurentKeys, expected: &BTreeMap<(u32, u32), Atom>| {
        written_problems(
            keys,
            KeyForm::BMHV_BLOCKS,
            Written::Tagged,
            expected,
            "hand",
        )
        .0
    };
    let mut failures = Vec::new();
    let positive = tagged(&keys, &r);
    println!(
        "EPSILON_PAIR PLANTED hand-written R: faults {:?}",
        faults(&positive)
    );
    if !positive.is_empty() {
        failures.push(format!("hand-written R: {:?}", faults(&positive)));
    }
    let direct = written_problems(
        &keys,
        KeyForm::BMHV_DIRECT,
        Written::Direct(DirectOption::A),
        &r,
        "hand direct",
    )
    .0;
    if !direct.is_empty() {
        failures.push(format!(
            "hand-written R, direct form: {:?}",
            faults(&direct)
        ));
    }
    let with = |key: (u32, u32), value: Atom| -> LaurentKeys { BTreeMap::from([(key, value)]) };
    let p = Atom::num(0);
    let bar = momentum(0, Atom::num(4));
    let c = Atom::var(ufo("cE")) * Atom::var(ufo("ee")).pow(2_i64) / Atom::num(3);
    let asymmetric = units_literal()
        * &c
        * dot(&bar, &bar)
        * function!(pbar_symbol(), &p, &a)
        * function!(phat_symbol(), &p, &b);
    let plants: Vec<(&str, LaurentKeys, Vec<Fault>)> = vec![
        (
            "lost ph2",
            with((0, 1), drop_hatted(&value)),
            vec![Fault::Value, Fault::Hatted],
        ),
        ("missing key", LaurentKeys::new(), vec![Fault::MissingKey]),
        (
            "signed change",
            with((0, 1), (Atom::num(-1) * &value).expand()),
            vec![Fault::Value, Fault::Hatted],
        ),
        (
            "extra key (0,2)",
            BTreeMap::from([((0, 1), value.clone()), ((0, 2), value.clone())]),
            vec![Fault::UnexpectedKey],
        ),
        (
            "edge-momentum block",
            with(
                (0, 1),
                value
                    .replace(function!(pbar_symbol(), &p, &a))
                    .with(function!(qbar_symbol(), Atom::num(1), &a)),
            ),
            vec![Fault::Unsupported],
        ),
        (
            "slot of dimension 4",
            with((0, 1), handwritten_r(&test_slot(Atom::num(4), "a"), &b)),
            vec![Fault::Slots],
        ),
        (
            "no units",
            with((0, 1), (value.clone() / &units_literal()).expand()),
            vec![Fault::Unsupported],
        ),
        (
            "hatted slots",
            with(
                (0, 1),
                value
                    .replace(function!(pbar_symbol(), &p, &a))
                    .with(function!(phat_symbol(), &p, &a))
                    .replace(function!(pbar_symbol(), &p, &b))
                    .with(function!(phat_symbol(), &p, &b)),
            ),
            vec![Fault::Value],
        ),
        (
            "asymmetric term",
            with((0, 1), (&value + &asymmetric).expand()),
            vec![Fault::Symmetry],
        ),
    ];
    for (label, planted_keys, wanted) in &plants {
        changed(label, planted_keys, &keys, &mut failures);
        planted(label, &tagged(planted_keys, &r), wanted, &mut failures);
    }
    let negative = tagged(
        &with((0, 1), (Atom::num(-1) * &value).expand()),
        &scaled(&r, -1),
    );
    if !negative.is_empty() {
        failures.push(format!("signed change against -R: {:?}", faults(&negative)));
    }
    for (label, form, written) in [
        (
            "canonical form read as B*",
            KeyForm::BMHV_CANONICAL,
            Written::Tagged,
        ),
        (
            "direct form read as B*",
            KeyForm::BMHV_DIRECT,
            Written::Tagged,
        ),
        (
            "B* form read as direct",
            KeyForm::BMHV_BLOCKS,
            Written::Direct(DirectOption::C),
        ),
    ] {
        let found = written_problems(&keys, form, written, &r, label).0;
        planted(label, &found, &[Fault::Representation], &mut failures);
    }
    let tagged_in_direct = BTreeMap::from([((0, 1), value.clone()), ((1, 1), value.clone())]);
    let found = written_problems(
        &tagged_in_direct,
        KeyForm::BMHV_DIRECT,
        Written::Direct(DirectOption::A),
        &r,
        "a tag in the direct form",
    )
    .0;
    planted(
        "a tag in the direct form",
        &found,
        &[Fault::Representation, Fault::UnexpectedKey],
        &mut failures,
    );
    for failure in &failures {
        println!("EPSILON_PAIR PLANTED FAILURE {failure}");
    }
    assert!(
        failures.is_empty(),
        "{} decoder control(s) failed",
        failures.len()
    );
}

/// N, written: the generated `V_AFF x V_AFF` bubble's written keys decode to `ee^2` times the
/// fixture's `one_loop.pi1` (its hatted term `-1/3 ph2 uv` included); the old checks beside.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_n_vector_bubble() {
    test_initialise().unwrap();
    let variant = Variant {
        name: "N",
        aff: AFF_R,
        eps: None,
    };
    let probe = probe(&variant, &bmhv());
    let values = projected_all("N", &probe);
    let raw = noted(differences(&values[0], &expected_n(), 1, "N[0]"));
    let (written, _) = written_all("N", &probe, Written::Tagged, &expected_n(), &expected_n());
    let written = noted_written(written);
    written_equals_raw(&probe, &bmhv(), "N");
    assert_none(raw);
    assert_written(written);
}

/// C0, written: per labelled graph R and summed 2R, the ph2 coefficient, the evidence; the old raw
/// checks beside.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_c0_joint() {
    test_initialise().unwrap();
    let probe = probe(&c0(), &bmhv());
    let mut raw = joint_problems(&probe);
    let values = projected_all("C0", &probe);
    for (index, value) in values.iter().enumerate() {
        raw.extend(differences(
            value,
            &expected_c0(1),
            1,
            &format!("C0[{index}]"),
        ));
    }
    raw.extend(differences(
        &summed(&values),
        &expected_c0(2),
        1,
        "C0 summed",
    ));
    let raw = noted(raw);
    let (written, _) = written_all(
        "C0",
        &probe,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    let written = noted_written(written);
    written_equals_raw(&probe, &bmhv(), "C0");
    assert_none(raw);
    assert_written(written);
}

/// A, written: the epsilon-free anchor's written keys decode to R per graph and 2R summed, and to
/// C0's decoded keys per graph.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_anchor() {
    test_initialise().unwrap();
    let reference = probe(&c0(), &bmhv());
    let variant = Variant::new("A", AFF_R, &anchor(), "GC_ANCHOR");
    let probe = probe(&variant, &bmhv());
    let mut raw = Vec::new();
    for (index, single) in probe.graphs.iter().enumerate() {
        let eps_heads: usize = single.vertex_heads.iter().map(|(_, eps, _)| eps).sum();
        if eps_heads != 0 {
            raw.push(format!(
                "A[{index}]: {eps_heads} Levi-Civita heads in the vertices"
            ));
        }
    }
    let values = projected_all("A", &probe);
    for (index, value) in values.iter().enumerate() {
        raw.extend(differences(
            value,
            &expected_c0(1),
            1,
            &format!("A[{index}]"),
        ));
    }
    let raw = noted(raw);
    let (mut written, decoded) = written_all(
        "A",
        &probe,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    let (found, decoded_c0) = written_all(
        "A's C0",
        &reference,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    written.extend(found);
    for (index, (anchor, c0)) in decoded.iter().zip(&decoded_c0).enumerate() {
        written.extend(compared_maps(
            anchor,
            c0,
            &format!("A[{index}] against C0[{index}]"),
        ));
    }
    let written = noted_written(written);
    written_equals_raw(&probe, &bmhv(), "A");
    assert_none(raw);
    assert_written(written);
}

/// Sign, permutation, renaming and chirality controls, written: each decodes to its sign times the
/// ANALYTIC R per graph and summed (not only to C0's evaluation); the old raw ratios beside.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_controls_signs() {
    test_initialise().unwrap();
    let reference = projected_all("C0", &probe(&c0(), &bmhv()));
    let reference_sum = summed(&reference);
    let controls = [
        (Variant::new("S", AFF_R, EPS_S, "GC_EPS"), -1),
        (Variant::new("O", AFF_R, EPS_O, "GC_EPS"), -1),
        (Variant::new("Pi", AFF_R, EPS_PI, "GC_EPS"), 1),
        (Variant::new("R1", AFF_R, EPS_R1, "GC_EPS"), 1),
        (Variant::new("R2", AFF_R, EPS_R2, "GC_EPS"), 1),
        (Variant::new("L", AFF_L, EPS_C0, "GC_EPS"), -1),
        (Variant::new("SL", AFF_L, EPS_S, "GC_EPS"), 1),
    ];
    let (mut raw, mut written) = (Vec::new(), Vec::new());
    for (variant, sign) in &controls {
        let probe = probe(variant, &bmhv());
        let values = projected_all(variant.name, &probe);
        for (index, value) in values.iter().enumerate() {
            raw.extend(differences(
                value,
                &reference[index],
                *sign,
                &format!("{}[{index}]", variant.name),
            ));
        }
        raw.extend(differences(
            &summed(&values),
            &reference_sum,
            *sign,
            &format!("{} summed", variant.name),
        ));
        let (found, _) = written_all(
            variant.name,
            &probe,
            Written::Tagged,
            &scaled(&expected_c0(1), *sign),
            &scaled(&expected_c0(2), *sign),
        );
        println!(
            "EPSILON_PAIR WRITTEN control {} (predicted {sign:+} x R): {}",
            variant.name,
            if found.is_empty() {
                "as predicted"
            } else {
                "MISMATCH"
            }
        );
        written.extend(found);
        written_equals_raw(&probe, &bmhv(), variant.name);
    }
    let raw = noted(raw);
    let written = noted_written(written);
    assert_none(raw);
    assert_written(written);
}

/// Zeros, written: V (an evaluated zero: a nonzero numerator at tag zero) and Z (zero before the
/// integration: `eps p p`): raw keys present and zero by expansion before any reduction of this
/// file, an empty written map, clean evidence; the old projection beside.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_controls_zeros() {
    test_initialise().unwrap();
    let (mut raw, mut written) = (Vec::new(), Vec::new());
    for (variant, before_integration) in [
        (Variant::new("V", AFF_V, EPS_C0, "GC_EPS"), false),
        (Variant::new("Z", AFF_R, EPS_Z, "GC_EPS"), true),
    ] {
        let probe = probe(&variant, &bmhv());
        for (index, single) in probe.graphs.iter().enumerate() {
            let name = format!("{}[{index}]", variant.name);
            written.extend(raw_zero_problems(single, &name));
            written.extend(zero_kind_problems(single, before_integration, &name));
        }
        let (found, _) = written_all(
            variant.name,
            &probe,
            Written::Tagged,
            &BTreeMap::new(),
            &BTreeMap::new(),
        );
        written.extend(found);
        let values = projected_all(variant.name, &probe);
        for (index, value) in values.iter().enumerate() {
            raw.extend(differences(
                value,
                &BTreeMap::new(),
                1,
                &format!("{}[{index}]", variant.name),
            ));
        }
    }
    let raw = noted(raw);
    let written = noted_written(written);
    assert_none(raw);
    assert_written(written);
}

/// T0, written: contract first decodes to R per graph and 2R summed and to the open-slot route's
/// decoded keys; the old checks beside. (Which route ran inside the engine has no public record:
/// not asserted.)
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_route_contract_first() {
    test_initialise().unwrap();
    let open = probe(&c0(), &bmhv());
    let first = probe(&c0(), &bmhv_with(0));
    let reference = projected_all("C0", &open);
    let values = projected_all("T0", &first);
    let mut raw = Vec::new();
    for (index, value) in values.iter().enumerate() {
        raw.extend(differences(
            value,
            &reference[index],
            1,
            &format!("T0[{index}]"),
        ));
    }
    let raw = noted(raw);
    let (mut written, decoded) = written_all(
        "T0",
        &first,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    let (found, decoded_open) = written_all(
        "T0's C0",
        &open,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    written.extend(found);
    for (index, (routed, base)) in decoded.iter().zip(&decoded_open).enumerate() {
        written.extend(compared_maps(
            routed,
            base,
            &format!("T0[{index}] against C0[{index}]"),
        ));
    }
    let written = noted_written(written);
    written_equals_raw(&first, &bmhv_with(0), "T0");
    assert_none(raw);
    assert_written(written);
}

fn written_route_direct(option: DirectOption, what: &str) {
    test_initialise().unwrap();
    let reference = probe(&c0(), &bmhv());
    let routed = probe(&c0(), &direct(option));
    let mut raw = Vec::new();
    for (index, single) in routed.graphs.iter().enumerate() {
        let name = format!("{what}[{index}]");
        if single.evaluation.raw_keys.is_none() {
            raw.push(format!("{name}: no raw keys"));
            continue;
        }
        let value = projected(&routed.model, single, &name);
        report(&name, &routed, single, &value);
        raw.extend(differences(&value, &expected_c0(1), 1, &name));
    }
    let raw = noted(raw);
    let (mut written, decoded) = written_all(
        what,
        &routed,
        Written::Direct(option),
        &expected_c0(1),
        &expected_c0(2),
    );
    let (found, decoded_b) = written_all(
        &format!("{what}'s B*"),
        &reference,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    written.extend(found);
    for (index, (routed_keys, base)) in decoded.iter().zip(&decoded_b).enumerate() {
        written.extend(compared_maps(
            routed_keys,
            base,
            &format!("{what}[{index}] against B*[{index}]"),
        ));
        println!(
            "EPSILON_PAIR WRITTEN {what}[{index}]: written keys identical to B*'s as expressions: {} \
             (predicted true; not asserted)",
            routed.graphs[index].evaluation.keys == reference.graphs[index].evaluation.keys
        );
    }
    let written = noted_written(written);
    for (index, (single, base)) in routed.graphs.iter().zip(&reference.graphs).enumerate() {
        by_value::assert_keys(
            &bmhv(),
            &routed.model,
            &single.evaluation.keys,
            &base.evaluation.keys,
            &format!("{what}[{index}]: written keys against B*'s"),
        );
    }
    assert_none(raw);
    assert_written(written);
}

/// DA, written: the direct form `bmhv_direct/1`, the readout (option A, `not_requested`, no option-C
/// counts, no integral-request census), raw keys REQUIRED, R per graph and 2R summed, B*'s decoded
/// keys.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_route_direct_a() {
    written_route_direct(DirectOption::A, "DA");
}

/// DC, written: as DA with option C, whose readout carries the option-C counts and the evaluation the
/// census they come from (`census_problems`: equal to the census rebuilt, no fallback, the ghost-one
/// root counts at their default, requests present and at the top).
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_route_direct_c() {
    written_route_direct(DirectOption::C, "DC");
}

/// Planted copies of actual evaluations (C0 graph 0 under B*, under option A, under option C): each
/// change is caught by kind, and a key writer that loses the hatted square passes the by-value rule
/// but not the independent decoder. The census evidence: a rule that knows no census must refuse the
/// actual DC[0] that the rule in use accepts; option C's counts and census planted on DA[0], and on
/// DC[0] missing, exchanged with DA[0]'s, relabelled, corrupted in the counts only and in counts and
/// census alike (fallback, ghost-one root count, orders, empty, away from the top), each caught by
/// the rule meant for it; a census planted under B* is caught.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_planted_engine_copies() {
    test_initialise().unwrap();
    let r = expected_c0(1);
    let base = probe(&c0(), &bmhv());
    let original = &base.graphs[0].evaluation;
    let mut failures = Vec::new();
    let baseline = evaluation_problems(original, Written::Tagged, &r, "C0[0]");
    if !baseline.is_empty() {
        failures.push(format!("C0[0] unplanted: {:?}", faults(&baseline)));
    }
    let with_keys = |change: &dyn Fn(&mut LaurentKeys)| -> ForestEvaluation {
        let mut copy = original.clone();
        change(&mut copy.keys);
        copy
    };
    let at = original.keys.get(&(0, 1)).cloned().unwrap_or(Atom::Zero);
    let key_plants: Vec<(&str, ForestEvaluation, Vec<Fault>)> = vec![
        (
            "C0[0] lost ph2",
            with_keys(&|keys: &mut LaurentKeys| {
                keys.insert((0, 1), drop_hatted(&at));
            }),
            vec![Fault::Value, Fault::Hatted],
        ),
        (
            "C0[0] missing key",
            with_keys(&|keys: &mut LaurentKeys| {
                keys.remove(&(0, 1));
            }),
            vec![Fault::MissingKey],
        ),
        (
            "C0[0] signed change",
            with_keys(&|keys: &mut LaurentKeys| {
                keys.insert((0, 1), (Atom::num(-1) * &at).expand());
            }),
            vec![Fault::Value, Fault::Hatted],
        ),
        (
            "C0[0] extra key (1,1)",
            with_keys(&|keys: &mut LaurentKeys| {
                keys.insert((1, 1), at.clone());
            }),
            vec![Fault::UnexpectedKey],
        ),
    ];
    for (label, copy, wanted) in &key_plants {
        changed(label, &copy.keys, &original.keys, &mut failures);
        planted(
            label,
            &evaluation_problems(copy, Written::Tagged, &r, label),
            wanted,
            &mut failures,
        );
    }
    let signed = &key_plants[2].1;
    let against_minus = evaluation_problems(signed, Written::Tagged, &scaled(&r, -1), "-R");
    if !against_minus.is_empty() {
        failures.push(format!(
            "signed copy against -R: {:?}",
            faults(&against_minus)
        ));
    }
    let evidence_plants: Vec<(&str, ForestEvaluation, Vec<Fault>)> = vec![
        (
            "C0[0] canonical key form",
            {
                let mut copy = original.clone();
                copy.key_form = KeyForm::BMHV_CANONICAL;
                copy
            },
            vec![Fault::Representation],
        ),
        (
            "C0[0] raw keys absent",
            {
                let mut copy = original.clone();
                copy.raw_keys = None;
                copy
            },
            vec![Fault::RawAbsent],
        ),
        (
            "C0[0] a C1 flag",
            {
                let mut copy = original.clone();
                copy.checks.logarithm = true;
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "C0[0] a C12 tagged support",
            {
                let mut copy = original.clone();
                copy.c12.tagged_ordinary.push(vec![0]);
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "C0[0] C12 not computed",
            {
                let mut copy = original.clone();
                copy.c12.computed = false;
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "C0[0] a canonical fallback",
            {
                let mut copy = original.clone();
                copy.stats.canonical_fallbacks = 1;
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "C0[0] a direct readout under B*",
            {
                let mut copy = original.clone();
                copy.direct = Some(DirectReadout {
                    option: DirectOption::A,
                    constant: ConstantCertificate::NotRequested,
                    option_c: None,
                });
                copy
            },
            vec![Fault::Evidence],
        ),
    ];
    for (label, copy, wanted) in &evidence_plants {
        planted(
            label,
            &evaluation_problems(copy, Written::Tagged, &r, label),
            wanted,
            &mut failures,
        );
    }

    // the direct route (option A, graph 0)
    let routed = probe(&c0(), &direct(DirectOption::A));
    let direct_original = &routed.graphs[0].evaluation;
    let direct_a = Written::Direct(DirectOption::A);
    let direct_baseline = evaluation_problems(direct_original, direct_a, &r, "DA[0]");
    if !direct_baseline.is_empty() {
        failures.push(format!("DA[0] unplanted: {:?}", faults(&direct_baseline)));
    }
    let direct_plants: Vec<(&str, ForestEvaluation, Vec<Fault>)> = vec![
        (
            "DA[0] no direct readout",
            {
                let mut copy = direct_original.clone();
                copy.direct = None;
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "DA[0] option C in the readout",
            {
                let mut copy = direct_original.clone();
                if let Some(readout) = copy.direct.as_mut() {
                    readout.option = DirectOption::C;
                }
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "DA[0] a complete constant at ghost 0",
            {
                let mut copy = direct_original.clone();
                if let Some(readout) = copy.direct.as_mut() {
                    readout.constant = ConstantCertificate::Complete;
                }
                copy
            },
            vec![Fault::Evidence],
        ),
        (
            "DA[0] the B* key form",
            {
                let mut copy = direct_original.clone();
                copy.key_form = KeyForm::BMHV_BLOCKS;
                copy
            },
            vec![Fault::Representation],
        ),
        (
            "DA[0] a tagged key",
            {
                let mut copy = direct_original.clone();
                let value = copy.keys.get(&(0, 1)).cloned().unwrap_or(Atom::Zero);
                copy.keys.insert((1, 1), value);
                copy
            },
            vec![Fault::Representation, Fault::UnexpectedKey],
        ),
    ];
    for (label, copy, wanted) in &direct_plants {
        planted(
            label,
            &evaluation_problems(copy, direct_a, &r, label),
            wanted,
            &mut failures,
        );
    }

    // The integral-request evidence by sub-option, on actual evaluations of both options (graph 0);
    // the census is never asked for on this thread
    let routed_c = probe(&c0(), &direct(DirectOption::C));
    let c_original = &routed_c.graphs[0].evaluation;
    let direct_c = Written::Direct(DirectOption::C);
    let c_baseline = evaluation_problems(c_original, direct_c, &r, "DC[0]");
    if !c_baseline.is_empty() {
        failures.push(format!("DC[0] unplanted: {:?}", faults(&c_baseline)));
    }
    // the first revision's rule (no option-C counts at ghost 0, whatever the option): it must
    // accept the actual DA[0] and refuse the actual DC[0], which the revised rule accepts
    let first_rule =
        |evaluation: &ForestEvaluation| evaluation.direct.is_some_and(|d| d.option_c.is_none());
    let first_on_a = first_rule(direct_original);
    let first_on_c = first_rule(c_original);
    let census = c_original.integral_requests.as_ref();
    println!(
        "EPSILON_PAIR PLANTED census: DC[0] readout {:?}; census present {}, {} scalar request(s), \
         {} at the top, master order {:?}; DA[0] census present {}; first revision's rule accepts \
         DA[0] {first_on_a}, DC[0] {first_on_c} (predicted true, false); revised evidence on DC[0] \
         {:?} (predicted empty)",
        c_original.direct,
        census.is_some(),
        census.map_or(0, |requests| requests.scalar.len()),
        census.map_or(0, |requests| requests.root_scalar.len()),
        census.and_then(|requests| requests.master_order_max),
        direct_original.integral_requests.is_some(),
        faults(&c_baseline)
    );
    if !first_on_a {
        failures.push("the first revision's rule refuses the actual DA[0]".to_owned());
    }
    if first_on_c {
        failures.push(
            "the first revision's rule accepts the actual DC[0]: F1 is not discriminated"
                .to_owned(),
        );
    }
    let c_counts = c_original.direct.and_then(|readout| readout.option_c);
    let c_census = c_original.integral_requests.clone();
    let on_a: Vec<(&str, ForestEvaluation, &str)> = vec![
        (
            "DA[0] DC[0]'s option-C counts",
            census_plant(direct_original, |copy| {
                if let Some(readout) = copy.direct.as_mut() {
                    readout.option_c = c_counts;
                }
            }),
            "under option A",
        ),
        (
            "DA[0] DC[0]'s census",
            census_plant(direct_original, |copy| {
                copy.integral_requests = c_census.clone();
            }),
            "census under option A",
        ),
        (
            "DA[0] DC[0]'s counts and census",
            census_plant(direct_original, |copy| {
                if let Some(readout) = copy.direct.as_mut() {
                    readout.option_c = c_counts;
                }
                copy.integral_requests = c_census.clone();
            }),
            "under option A",
        ),
    ];
    for (label, copy, part) in &on_a {
        census_changed(label, copy, direct_original, &mut failures);
        planted_because(
            label,
            &evaluation_problems(copy, direct_a, &r, label),
            Fault::Evidence,
            part,
            &mut failures,
        );
    }
    let on_c: Vec<(&str, ForestEvaluation, &str)> = vec![
        (
            "DC[0] option-C counts missing",
            census_plant(c_original, |copy| {
                if let Some(readout) = copy.direct.as_mut() {
                    readout.option_c = None;
                }
            }),
            "counts present false",
        ),
        (
            "DC[0] census missing",
            census_plant(c_original, |copy| copy.integral_requests = None),
            "census present false",
        ),
        (
            "DC[0] DA[0]'s readout and census",
            census_plant(c_original, |copy| {
                copy.direct = direct_original.direct;
                copy.integral_requests = direct_original.integral_requests.clone();
            }),
            "counts present false",
        ),
        (
            "DC[0] labelled option A",
            census_plant(c_original, |copy| {
                if let Some(readout) = copy.direct.as_mut() {
                    readout.option = DirectOption::A;
                }
            }),
            "expected C",
        ),
        (
            "DC[0] a fallback in the counts",
            census_plant(c_original, |copy| {
                on_counts(copy, |counts| counts.fallbacks += 1)
            }),
            "the census gives",
        ),
        (
            "DC[0] a ghost-one root count in the counts",
            census_plant(c_original, |copy| {
                on_counts(copy, |counts| counts.root.certified += 1)
            }),
            "the census gives",
        ),
        (
            "DC[0] a fallback in counts and census alike",
            census_plant(c_original, |copy| {
                on_census(copy, |requests| requests.root.fallbacks += 1);
                on_counts(copy, |counts| {
                    counts.fallbacks += 1;
                    counts.root.fallbacks += 1;
                });
            }),
            "fallback(s) in the counts",
        ),
        (
            "DC[0] a ghost-one root count in counts and census alike",
            census_plant(c_original, |copy| {
                on_census(copy, |requests| requests.root.certified += 1);
                on_counts(copy, |counts| counts.root.certified += 1);
            }),
            "ghost-one root counts",
        ),
        (
            "DC[0] a shifted scalar order in the counts",
            census_plant(c_original, |copy| {
                on_counts(copy, |counts| {
                    counts.scalar_order_max = Some(counts.scalar_order_max.map_or(0, |o| o + 1));
                })
            }),
            "the census gives",
        ),
        (
            "DC[0] a shifted master order in the counts",
            census_plant(c_original, |copy| {
                on_counts(copy, |counts| {
                    counts.master_order_max =
                        Some(counts.master_order_max.map_or((0, 0), |(o, b)| (o + 1, b)));
                })
            }),
            "the census gives",
        ),
        (
            "DC[0] an empty census, counts alike",
            census_plant(c_original, |copy| {
                on_census(copy, |requests| {
                    requests.scalar.clear();
                    requests.root_scalar.clear();
                });
                on_counts(copy, |counts| {
                    counts.scalar_order_max = None;
                    counts.root_scalar_order_max = None;
                });
            }),
            "no scalar integral requested",
        ),
        (
            "DC[0] requests away from the top, counts alike",
            census_plant(c_original, |copy| {
                on_census(copy, |requests| requests.root_scalar.clear());
                on_counts(copy, |counts| counts.root_scalar_order_max = None);
            }),
            "not the same requests",
        ),
        (
            "DC[0] a complete constant at ghost 0",
            census_plant(c_original, |copy| {
                if let Some(readout) = copy.direct.as_mut() {
                    readout.constant = ConstantCertificate::Complete;
                }
            }),
            "expected not_requested",
        ),
    ];
    for (label, copy, part) in &on_c {
        census_changed(label, copy, c_original, &mut failures);
        planted_because(
            label,
            &evaluation_problems(copy, direct_c, &r, label),
            Fault::Evidence,
            part,
            &mut failures,
        );
    }
    // the census under B*: none on the actual C0[0], one planted
    let tagged_census = census_plant(original, |copy| copy.integral_requests = c_census.clone());
    census_changed(
        "C0[0] DC[0]'s census under B*",
        &tagged_census,
        original,
        &mut failures,
    );
    planted_because(
        "C0[0] DC[0]'s census under B*",
        &evaluation_problems(&tagged_census, Written::Tagged, &r, "C0[0] census"),
        Fault::Evidence,
        "census under B*",
        &mut failures,
    );

    // the defect the old fallback cannot see: a key writer that loses the hatted square
    // (D = drop_hatted after the writer), applied to the output AND inside the old rule
    let settings = bmhv();
    let writer = |value: &Atom| by_value::in_engine_form(&settings, &base.model, value);
    let lossy = |value: &Atom| drop_hatted(&writer(value));
    let raw = original
        .raw_keys
        .as_ref()
        .expect("C0[0]: raw keys at ElementsAndNumerators");
    let mut lossy_output = original.keys.clone();
    lossy_output.insert((0, 1), drop_hatted(&at));
    changed(
        "C0[0] lossy writer output",
        &lossy_output,
        &original.keys,
        &mut failures,
    );
    let old_on_actual = old_rule_keys(&base.model, &writer, &original.keys, raw);
    let old_lossy_blind = old_rule_keys(&base.model, &lossy, &lossy_output, raw);
    let old_true_sees_output = !old_rule_keys(&base.model, &writer, &lossy_output, raw);
    let new_sees = written_problems(
        &lossy_output,
        KeyForm::BMHV_BLOCKS,
        Written::Tagged,
        &r,
        "lossy",
    )
    .0;
    println!(
        "EPSILON_PAIR PLANTED lossy key writer: old rule on the actual keys {old_on_actual}; old rule \
         with the lossy writer accepts its output {old_lossy_blind}; old rule with the true writer \
         rejects that output {old_true_sees_output}; independent decoder faults {:?}",
        faults(&new_sees)
    );
    if !old_on_actual {
        failures.push("the old rule refuses the actual written keys".to_owned());
    }
    if !old_lossy_blind {
        failures.push("the lossy writer's output is NOT invisible to the old rule".to_owned());
    }
    if !old_true_sees_output {
        failures.push("the old rule with the true writer accepts the lossy output".to_owned());
    }
    planted(
        "lossy key writer, independent decoder",
        &new_sees,
        &[Fault::Value, Fault::Hatted],
        &mut failures,
    );
    for failure in &failures {
        println!("EPSILON_PAIR PLANTED FAILURE {failure}");
    }
    assert!(
        failures.is_empty(),
        "{} planted control(s) failed",
        failures.len()
    );
}

/// The probe's texts under the RULE-AWARE check with the legs of `V_EPS` (A, psi, psi~: spins 3, 2,
/// 2), the sign control S included: the qualified texts pass, the anchor holds no tensor, and a
/// hatted slot, two tensors, a momentum without its leg, of leg 0 and of leg 4, and an open index of
/// the tensor on a fermion leg are refused by name. Written against `check_levi_civita(text, ctx,
/// Option<&[i64]>)`.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_legality_rule_aware() {
    let legs: &[i64] = &[3, 2, 2];
    let anchor = anchor();
    let hatted = EPS_C0.replacen("Bar(idx(1,1))", "Hat(idx(1,1))", 1);
    let two = format!("({EPS_C0})^2");
    let no_leg = EPS_C0.replacen("P(Bar(dummy(1)),1)", "P(Bar(dummy(1)))", 1);
    let leg_zero = EPS_C0.replacen("P(Bar(dummy(1)),1)", "P(Bar(dummy(1)),0)", 1);
    let beyond = EPS_C0.replacen("P(Bar(dummy(2)),2)", "P(Bar(dummy(2)),4)", 1);
    let fermion_slot = EPS_C0.replacen("Epsilon(Bar(idx(1,1))", "Epsilon(Bar(idx(1,2))", 1);
    let cases: [(&str, &str, Result<bool, &str>); 14] = [
        ("C0", EPS_C0, Ok(true)),
        ("S", EPS_S, Ok(true)),
        ("O", EPS_O, Ok(true)),
        ("Pi", EPS_PI, Ok(true)),
        ("R1", EPS_R1, Ok(true)),
        ("R2", EPS_R2, Ok(true)),
        ("Z", EPS_Z, Ok(true)),
        ("A", anchor.as_str(), Ok(false)),
        ("HAT", hatted.as_str(), Err("index 1 of Epsilon is not Bar")),
        ("two tensors", two.as_str(), Err("2 Levi-Civita tensors")),
        (
            "P without its leg",
            no_leg.as_str(),
            Err("P without its leg"),
        ),
        ("P of leg 0", leg_zero.as_str(), Err("P of leg 0")),
        ("P of leg 4", beyond.as_str(), Err("P of leg 4")),
        ("fermion slot", fermion_slot.as_str(), Err("not a vector")),
    ];
    let mut problems = Vec::new();
    for (what, text, expected) in cases {
        let verdict = check_levi_civita(text, what, Some(legs));
        println!(
            "EPSILON_PAIR legality (rule-aware) {what}: {:?}",
            verdict.as_ref().map_err(|refusal| refusal.name())
        );
        let fits = match (&verdict, expected) {
            (Ok(found), Ok(wanted)) => *found == wanted,
            (Err(refusal), Err(part)) => {
                refusal.name() == "not_runnable_epsilon" && refusal.context.contains(part)
            }
            _ => false,
        };
        if !fits {
            problems.push(format!("{what}: {verdict:?}, expected {expected:?}"));
        }
    }
    assert_none(problems);
}

// --- C12 case (i) and the external edge momenta (diagnostic, area epsilon_written_c12) ----------
//
// The witness C12 reads case (i) on the whole graph's ELEMENT value
// (`value_before_mass_identification`), and the engine records element values in the momenta of the
// graph's external EDGES. Only the graph keys and
// `ForestEvaluation::keys_before_mass_identification` (that value with the forest's momentum
// replacements, the graph's projector, prefactor and overall factor) are written in the graph's
// independent external momenta. The test below reads the evanescent tag (keys `r >= 1`) in all
// three with the engine's public key writer (`canonical_keys_of`). A tag that is in the element
// value only, never in the momentum-conserved assembly nor in the graph keys, is a tag of the edge
// momenta. The twin MC writes C0's vertex by momentum conservation at `V_EPS`, without the photon's
// momentum. It has the same value and no external edge momentum at the vertex. The C12 record is
// printed and checked for consistency only. The native evidence, C12 clean included, is asserted
// where the reading is momentum-faithful: C0[1] and both graphs of the twin.

use gammalooprs::uv::{lorentz::canonical_keys_of, records::C12Check};

/// MC: C0's vertex by momentum conservation at `V_EPS` (UFO momenta incoming, `P1 + P2 + P3 = 0`):
/// `eps(mu, a, b, s) P1_a P2_b = -eps(mu, a, b, s) P3_a P2_b`. No external momentum at the vertex.
const EPS_MC: &str = "(-1)*Epsilon(Bar(idx(1,1)),Bar(dummy(1)),Bar(dummy(2)),Bar(dummy(3)))*P(Bar(dummy(1)),3)*P(Bar(dummy(2)),2)*Gamma(Bar(dummy(3)),idx(1,3),idx(1,2))";

/// Where the evanescent tag of one evaluation is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TagReading {
    /// No key `r >= 1` in the root element value, the momentum-conserved assembly or the graph
    /// keys.
    Clean,
    /// A key `r >= 1` in the root element value (external edge momenta) only.
    EdgeMomentaOnly,
    /// A key `r >= 1` in the momentum-conserved assembly or in the graph keys.
    Survives,
    /// A key `r >= 1` in the root element value, and no momentum-conserved assembly to read.
    Unavailable,
}

/// The tag of one evaluation, read in three places, with the root's support.
struct TagPlaces {
    kind: TagReading,
    root_support: Option<Vec<usize>>,
    in_root: BTreeSet<(u32, u32)>,
    in_assembly: Option<BTreeSet<(u32, u32)>>,
    in_graph: BTreeSet<(u32, u32)>,
}

/// The keys `r >= 1` of `keys` with a non-zero value after the engine's key writer (B*).
fn tag_keys(model: &Model, keys: &LaurentKeys) -> BTreeSet<(u32, u32)> {
    if !keys
        .iter()
        .any(|((r, _), value)| *r >= 1 && !value.expand().is_zero())
    {
        return BTreeSet::new();
    }
    canonical_keys_of(&bmhv(), model, keys)
        .unwrap_or_else(|error| panic!("the key writer on keys with a tag: {error:?}"))
        .into_iter()
        .filter(|((r, _), value)| *r >= 1 && !value.expand().is_zero())
        .map(|(key, _)| key)
        .collect()
}

/// The whole graph's element (ghost zero, the largest support) and its value before the mass
/// identification (else its value): what C12 case (i) reads.
fn root_value(evaluation: &ForestEvaluation) -> Option<(&[usize], &LaurentKeys)> {
    let root = evaluation
        .elements
        .iter()
        .filter(|element| element.ghost_number == 0)
        .max_by_key(|element| element.support.len())?;
    let value = root
        .value_before_mass_identification
        .as_ref()
        .or(root.value.as_ref())?;
    Some((root.support.as_slice(), value))
}

/// [`root_value`], mutable (planted copies).
fn root_value_mut(evaluation: &mut ForestEvaluation) -> Option<&mut LaurentKeys> {
    let root = evaluation
        .elements
        .iter_mut()
        .filter(|element| element.ghost_number == 0)
        .max_by_key(|element| element.support.len())?;
    if root.value_before_mass_identification.is_some() {
        root.value_before_mass_identification.as_mut()
    } else {
        root.value.as_mut()
    }
}

fn tag_places(model: &Model, evaluation: &ForestEvaluation) -> TagPlaces {
    let root = root_value(evaluation);
    let in_root = root
        .map(|(_, value)| tag_keys(model, value))
        .unwrap_or_default();
    let in_assembly = evaluation
        .keys_before_mass_identification
        .as_ref()
        .map(|keys| tag_keys(model, keys));
    let in_graph = tag_keys(model, &evaluation.keys);
    let kind = match &in_assembly {
        Some(assembly) if !assembly.is_empty() => TagReading::Survives,
        _ if !in_graph.is_empty() => TagReading::Survives,
        _ if in_root.is_empty() => TagReading::Clean,
        Some(_) => TagReading::EdgeMomentaOnly,
        None => TagReading::Unavailable,
    };
    TagPlaces {
        kind,
        root_support: root.map(|(support, _)| support.to_vec()),
        in_root,
        in_assembly,
        in_graph,
    }
}

/// One evidence line per evaluation, the C12 record beside the reading.
fn tag_line(what: &str, evaluation: &ForestEvaluation, found: &TagPlaces) {
    let c12 = &evaluation.c12;
    let failures: Vec<String> = c12
        .failures
        .iter()
        .map(|failure| {
            format!(
                "{} {:?} {:?}",
                failure.check.name(),
                failure.support,
                failure.key
            )
        })
        .collect();
    println!(
        "EPSILON_PAIR C12DIAG {what}: reading {:?}; root support {:?}; tags in the root element \
         value {:?}, in the momentum-conserved assembly {:?}, in the graph keys {:?}; momentum \
         eliminated {:?}; C12 computed {} ordinary {} tagged {:?} hatted {:?} \
         failures {failures:?}",
        found.kind,
        found.root_support,
        found.in_root,
        found.in_assembly,
        found.in_graph,
        evaluation.momentum_eliminated,
        c12.computed,
        c12.graph_ordinary,
        c12.tagged_ordinary,
        c12.hatted_ordinary_children,
    );
}

/// The C12 record against the tag places: computed on an ordinary graph, no hatted child, and
/// every failure case (i) on the root's support with a key the root element value carries (what
/// C12 reads). Printed: whether the record names a tag and whether the root element value holds
/// one.
fn record_problems(what: &str, evaluation: &ForestEvaluation, found: &TagPlaces) -> Vec<String> {
    let c12 = &evaluation.c12;
    let mut out = Vec::new();
    if !(c12.computed && c12.graph_ordinary) {
        out.push(format!(
            "{what}: C12 computed {}, ordinary {}",
            c12.computed, c12.graph_ordinary
        ));
    }
    if !c12.hatted_ordinary_children.is_empty() {
        out.push(format!(
            "{what}: hatted children {:?}",
            c12.hatted_ordinary_children
        ));
    }
    for failure in &c12.failures {
        let fits = failure.check == C12Check::GraphTagged
            && Some(&failure.support) == found.root_support.as_ref()
            && failure.key.is_some_and(|key| found.in_root.contains(&key));
        if !fits {
            out.push(format!(
                "{what}: C12 failure {} {:?} {:?} is not a tag of the root element value",
                failure.check.name(),
                failure.support,
                failure.key
            ));
        }
    }
    for support in &c12.tagged_ordinary {
        if Some(support) != found.root_support.as_ref() {
            out.push(format!(
                "{what}: C12 tagged support {support:?} is not the root's"
            ));
        }
    }
    println!(
        "EPSILON_PAIR C12DIAG {what}: the record names a tag {}; the root element value holds \
         one {}",
        !c12.failures.is_empty(),
        !found.in_root.is_empty()
    );
    out
}

/// `variant` under B*: per graph, the tag places against `wanted` and the record's consistency.
fn tag_probe(variant: &Variant, wanted: [TagReading; 2], failures: &mut Vec<String>) -> Probe {
    let probe = probe(variant, &bmhv());
    if probe.graphs.len() != wanted.len() {
        failures.push(format!(
            "{}: {} graph(s), predicted {}",
            variant.name,
            probe.graphs.len(),
            wanted.len()
        ));
    }
    for (index, (single, wanted)) in probe.graphs.iter().zip(wanted).enumerate() {
        let what = format!("{}[{index}]", variant.name);
        let found = tag_places(&probe.model, &single.evaluation);
        tag_line(&what, &single.evaluation, &found);
        let witness = &single.evaluation.c12;
        if !witness.is_clean()
            || !witness.failures.is_empty()
            || single.evaluation.stats.canonical_fallbacks != 0
        {
            failures.push(format!(
                "{what}: expected clean C12 without a fallback, found {witness:?}, fallbacks {}",
                single.evaluation.stats.canonical_fallbacks
            ));
        }
        if found.kind != wanted {
            failures.push(format!(
                "{what}: reading {:?}, predicted {wanted:?}",
                found.kind
            ));
        }
        failures.extend(record_problems(&what, &single.evaluation, &found));
    }
    probe
}

/// A planted copy differs from its original in the graph keys, the momentum-conserved assembly or
/// the root element value.
fn plant_changed(copy: &ForestEvaluation, original: &ForestEvaluation) -> bool {
    copy.keys != original.keys
        || copy.keys_before_mass_identification != original.keys_before_mass_identification
        || root_value(copy) != root_value(original)
}

/// C12 DIAGNOSTIC (case (i) and the external edge momenta), opt-in. Predictions written down before
/// the first run. C0[0], A[0] and V[0] read EdgeMomentaOnly, and C0[1], A[1] and V[1] read Clean.
/// Both graphs of the twin MC read Clean, pass the rule-aware check, carry the native evidence (C12
/// clean included) and decode to R per graph, 2R summed and C0's decoded keys per graph. C0[1]
/// carries the native evidence. Planted copies: a tag in the assembly or in the graph keys reads
/// Survives and never EdgeMomentaOnly. No assembly reads Unavailable. The root without its tag
/// reads Clean. C0[0]'s tag planted in C0[1]'s root value reads EdgeMomentaOnly, and in its root
/// value and assembly reads Survives.
#[test]
#[ignore = "opt-in epsilon_pair probe: run by name"]
fn epsilon_pair_written_c12_edge_momenta() {
    test_initialise().unwrap();
    let mut failures = Vec::new();
    let legs: &[i64] = &[3, 2, 2];
    let legal = check_levi_civita(EPS_MC, "MC", Some(legs));
    println!(
        "EPSILON_PAIR C12DIAG legality (rule-aware) MC: {:?}",
        legal.as_ref().map_err(|refusal| refusal.name())
    );
    if !matches!(legal, Ok(true)) {
        failures.push(format!(
            "MC: rule-aware check {legal:?}, predicted Ok(true)"
        ));
    }

    let edge_then_clean = [TagReading::EdgeMomentaOnly, TagReading::Clean];
    let base = tag_probe(&c0(), edge_then_clean, &mut failures);
    tag_probe(
        &Variant::new("A", AFF_R, &anchor(), "GC_ANCHOR"),
        edge_then_clean,
        &mut failures,
    );
    tag_probe(
        &Variant::new("V", AFF_V, EPS_C0, "GC_EPS"),
        edge_then_clean,
        &mut failures,
    );
    let twin = tag_probe(
        &Variant::new("MC", AFF_R, EPS_MC, "GC_EPS"),
        [TagReading::Clean, TagReading::Clean],
        &mut failures,
    );

    // the native evidence where the reading is momentum-faithful, and the values
    let mut native: Vec<Problem> = Vec::new();
    if base.graphs.len() == 2 {
        native.extend(evidence_problems(
            &base.graphs[1].evaluation,
            Written::Tagged,
            "C0[1]",
        ));
    }
    let (found, decoded_twin) = written_all(
        "MC",
        &twin,
        Written::Tagged,
        &expected_c0(1),
        &expected_c0(2),
    );
    native.extend(found);
    let mut decoded_base = Vec::new();
    for (index, single) in base.graphs.iter().enumerate() {
        let (found, keys) = written_problems(
            &single.evaluation.keys,
            single.evaluation.key_form,
            Written::Tagged,
            &expected_c0(1),
            &format!("C0[{index}] (values only)"),
        );
        native.extend(found);
        decoded_base.push(keys);
    }
    if decoded_twin.len() != decoded_base.len() {
        failures.push(format!(
            "MC decoded {} graph(s), C0 {}",
            decoded_twin.len(),
            decoded_base.len()
        ));
    }
    for (index, (routed, reference)) in decoded_twin.iter().zip(&decoded_base).enumerate() {
        native.extend(compared_maps(
            routed,
            reference,
            &format!("MC[{index}] against C0[{index}]"),
        ));
    }
    let native = noted_written(native);
    if !native.is_empty() {
        failures.push(format!(
            "{} native problem(s) where the reading is momentum-faithful",
            native.len()
        ));
    }

    // planted copies: the reading follows the data, never the graph index
    if base.graphs.len() == 2 {
        let model = &base.model;
        let zero = &base.graphs[0].evaluation;
        let one = &base.graphs[1].evaluation;
        let tag = root_value(zero).and_then(|(_, value)| {
            value
                .iter()
                .find(|((r, _), value)| *r >= 1 && !value.is_zero())
                .map(|(key, value)| (*key, value.clone()))
        });
        match tag {
            None => failures.push("C0[0]: no tagged key in the root element value".to_owned()),
            Some((key, value)) => {
                let plants: Vec<(&str, &ForestEvaluation, ForestEvaluation, TagReading)> = vec![
                    (
                        "C0[0] the tag in the momentum-conserved assembly",
                        zero,
                        {
                            let mut copy = zero.clone();
                            if let Some(keys) = copy.keys_before_mass_identification.as_mut() {
                                keys.insert(key, value.clone());
                            }
                            copy
                        },
                        TagReading::Survives,
                    ),
                    (
                        "C0[0] the tag in the graph keys",
                        zero,
                        {
                            let mut copy = zero.clone();
                            copy.keys.insert(key, value.clone());
                            copy
                        },
                        TagReading::Survives,
                    ),
                    (
                        "C0[0] no momentum-conserved assembly",
                        zero,
                        {
                            let mut copy = zero.clone();
                            copy.keys_before_mass_identification = None;
                            copy
                        },
                        TagReading::Unavailable,
                    ),
                    (
                        "C0[0] the root element value without its tag",
                        zero,
                        {
                            let mut copy = zero.clone();
                            if let Some(keys) = root_value_mut(&mut copy) {
                                keys.retain(|(r, _), _| *r == 0);
                            }
                            copy
                        },
                        TagReading::Clean,
                    ),
                    (
                        "C0[1] C0[0]'s tag in its root element value",
                        one,
                        {
                            let mut copy = one.clone();
                            if let Some(keys) = root_value_mut(&mut copy) {
                                keys.insert(key, value.clone());
                            }
                            copy
                        },
                        TagReading::EdgeMomentaOnly,
                    ),
                    (
                        "C0[1] C0[0]'s tag in its root element value and its assembly",
                        one,
                        {
                            let mut copy = one.clone();
                            if let Some(keys) = root_value_mut(&mut copy) {
                                keys.insert(key, value.clone());
                            }
                            if let Some(keys) = copy.keys_before_mass_identification.as_mut() {
                                keys.insert(key, value.clone());
                            }
                            copy
                        },
                        TagReading::Survives,
                    ),
                ];
                for (label, original, copy, wanted) in &plants {
                    if !plant_changed(copy, original) {
                        failures.push(format!("{label}: the plant changed nothing"));
                    }
                    let found = tag_places(model, copy).kind;
                    println!(
                        "EPSILON_PAIR C12DIAG PLANTED {label}: reading {found:?}; wanted \
                         {wanted:?}: {}",
                        if found == *wanted {
                            "caught"
                        } else {
                            "NOT CAUGHT"
                        }
                    );
                    if found != *wanted {
                        failures.push(format!("{label}: reading {found:?}, wanted {wanted:?}"));
                    }
                }
            }
        }
    }
    for failure in &failures {
        println!("EPSILON_PAIR C12DIAG FAILURE {failure}");
    }
    assert!(
        failures.is_empty(),
        "{} C12 diagnostic check(s) failed",
        failures.len()
    );
}
