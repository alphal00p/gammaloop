//! Physical NNLO massive-bottom forward-scattering wood inventory.
//!
//! The forward graphs and their Cutkosky cuts come from canonical FeynKit
//! generation. Cuts sharing one energy surface are grouped as in production,
//! so a self-energy between two cut-equivalent propagators is its own
//! uncut component.
use super::*;
use std::num::NonZeroU32;
use std::sync::Arc;

use feynkit_generator::{
    Loops, NumeratorOptions, Orders, Process, Request, Restrict, Run, TopologyRules, Veto,
};
use serde_json::{Value, json};

use crate::debug_tags;
use crate::graph::cuts::ResidueSelector;
use crate::initialisation;
use crate::model::{InputParamCard, ModelGammaLoopExt};
use crate::uv::{
    CTIdentifier, CTRenormalizationRule, RenormalizationPrescriptionSettings,
    RenormalizationPreset, RenormalizationRole, SchemeInventory,
};

/// Massive bottom quark; massless `u`, `d`, `s` and `c`.
pub(in crate::uv) fn bottom_model() -> Result<Model> {
    let mut restriction: Value = serde_json::from_str(include_str!(
        "../../../../assets/models/json/sm/restrict_light_quarks_massless.json"
    ))?;
    for name in ["MU", "MD", "MS", "MC", "ymu", "ymd", "yms", "ymc"] {
        restriction[name] = json!([0.0, 0.0]);
    }
    restriction["MB"] = json!([4.89, 0.0]);
    let mut model = utils::load_generic_model("sm");
    model.simplify(&mut InputParamCard::from_str(
        restriction.to_string(),
        "json",
    )?)?;
    Ok(model)
}

fn nnlo_forward_graphs(model: &Model) -> Result<Vec<Graph>> {
    let request = Request::cross_section(Process::new(["a"], ["b", "b~"]), Loops::forward(3..=3))
        .with_orders(
            Orders::new()
                .exact("QCD", 4)
                .exact("QED", 2)
                .perturbative("QCD", 2),
        )
        .with_restrict(Restrict::new().exclude_particles(["t"]))
        .with_topology(
            TopologyRules::new()
                .with_self_loops(false)
                .with_tadpoles(Veto::all())
                .with_snails(Veto::massless()),
        );
    generated_graphs(request, model)
}

/// Canonical FeynKit graphs of `request` with nonzero colour.
pub(in crate::uv) fn generated_graphs(request: Request, model: &Model) -> Result<Vec<Graph>> {
    let run = Run::default();
    let generated = request.generate(Arc::new(model.clone()), &run)?.build(
        &NumeratorOptions::default().with_zero_color_filter(true),
        &run,
    )?;
    generated
        .diagrams()
        .iter()
        .map(|diagram| Graph::from_feynkit(diagram, None, true))
        .collect()
}

/// The wildcard heavy-bottom rule: every bottom two-point component is OS,
/// whatever its internal content; `ir_gluon` also makes gluon two-point
/// components IR.
pub(in crate::uv) fn bottom_os_settings(projected: bool, ir_gluon: bool) -> UVgenerationSettings {
    let mut overrides = vec![CTRenormalizationRule::new(
        CTIdentifier::new(vec![-5, 5], None),
        ApproximationType::OS,
    )];
    if ir_gluon {
        overrides.push(CTRenormalizationRule::new(
            CTIdentifier::new(vec![21, 21], None),
            ApproximationType::IR,
        ));
    }
    UVgenerationSettings {
        generate_integrated: true,
        local_uv_cts_from_expanded_4d_integrands: projected,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            overrides,
            ..Default::default()
        },
        ..Default::default()
    }
}

/// Group physical cuts by their energy surface: equal momentum magnitudes.
fn cut_groups(graph: &Graph) -> Vec<SuBitGraph> {
    let mut groups: BTreeMap<Vec<Vec<i8>>, SuBitGraph> = BTreeMap::new();
    for cut in &graph.finalized_cuts {
        let union = cut.cut.as_subgraph();
        let mut key = graph
            .paired_edges(&union)
            .into_iter()
            .map(|edge| {
                let signature = &graph.loop_momentum_basis.edge_signatures[edge];
                let signs = signature
                    .internal
                    .iter()
                    .chain(signature.external.iter())
                    .map(|sign| i8::from(*sign))
                    .collect::<Vec<_>>();
                let negated = signs.iter().map(|sign| -sign).collect::<Vec<_>>();
                signs.max(negated)
            })
            .collect::<Vec<_>>();
        key.sort();
        groups
            .entry(key)
            .and_modify(|existing| *existing = existing.union(&union))
            .or_insert(union);
    }
    groups.into_values().collect()
}

/// Loop counts of the uncut connected pieces, e.g. `[0, 2]` for a two-loop
/// virtual and `[0, 1, 1]` for an isolated self-energy beside a vertex.
fn cut_class(graph: &Graph, uncut: &SuBitGraph) -> Vec<usize> {
    let mut loops = graph
        .underlying
        .connected_components(uncut)
        .iter()
        .map(|component| graph.n_loops(component))
        .collect::<Vec<_>>();
    loops.sort();
    loops
}

/// How validation treats the wood of one cut group.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Outcome {
    Admitted,
    MixedOnShellPolicy(MixedOnShellPolicyRejection),
    DirectThreeDUncertifiedOnShellHistory,
}

fn validation_outcome(
    graph: &Graph,
    union: &SuBitGraph,
    settings: &UVgenerationSettings,
) -> Outcome {
    let cuts = CutStructure {
        cuts: vec![CutSet {
            residue_selector: ResidueSelector {
                lu: None,
                left_th_cut: None,
                right_th_cut: None,
            },
            union: union.clone(),
            canonicalize_external_shifts: false,
        }],
    };
    match validate_local_counterterm_schemes(graph, &cuts, settings) {
        Ok(_) => Outcome::Admitted,
        Err(LocalCountertermValidationError::MixedOnShellPolicy { reason, .. }) => {
            Outcome::MixedOnShellPolicy(reason)
        }
        Err(LocalCountertermValidationError::DirectThreeDUncertifiedOnShellHistory { .. }) => {
            Outcome::DirectThreeDUncertifiedOnShellHistory
        }
        Err(error) => panic!("{}: unexpected wood rejection: {error}", graph.name),
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
struct Occurrence {
    cut_groups: usize,
    cut_classes: BTreeSet<Vec<usize>>,
    direct: BTreeSet<Outcome>,
    projected: BTreeSet<Outcome>,
}

/// Every mixed relation of an OS component with another component in the
/// physical NNLO massive-bottom forward graphs, keyed by its labels. `settings`
/// maps the projected-4D flag to the settings of that route.
fn inventory(
    graphs: &[Graph],
    settings: impl Fn(bool) -> UVgenerationSettings,
) -> Result<BTreeMap<String, Occurrence>> {
    let label = |spinney: &Spinney| {
        spinney
            .class()
            .expect("a connected component is classified")
            .label(spinney.renormalization_scheme)
    };
    let [direct, projected] = [false, true].map(settings);
    let mut patterns: BTreeMap<String, Occurrence> = BTreeMap::new();
    for graph in graphs {
        let mut uncut = graph.full_filter();
        uncut.subtract_with(&graph.initial_state_cut.left);
        for union in cut_groups(graph) {
            let subgraph = uncut.subtract(&union);
            let spinneys = graph.classified_spinneys(
                &subgraph,
                &graph.model,
                &projected,
                &graph.loop_momentum_basis,
            )?;
            let connected = spinneys
                .iter()
                .filter(|spinney| spinney.n_components() == 1)
                .collect::<Vec<_>>();
            if !connected
                .iter()
                .any(|spinney| spinney.renormalization_scheme == ApproximationType::OS)
            {
                continue;
            }
            let mut relations = BTreeSet::new();
            for (index, left) in connected.iter().enumerate() {
                for right in &connected[index + 1..] {
                    let (a, b) = (label(left), label(right));
                    if left.filter().includes(right.filter()) {
                        relations.insert(format!("nested {a} > {b}"));
                    } else if right.filter().includes(left.filter()) {
                        relations.insert(format!("nested {b} > {a}"));
                    } else if !left.filter().intersects(right.filter())
                        && spinneys.iter().any(|union| {
                            union.n_components() > 1
                                && union.filter() == &left.filter().union(right.filter())
                        })
                    {
                        let (a, b) = if a <= b { (a, b) } else { (b, a) };
                        relations.insert(format!("disjoint {a} | {b}"));
                    }
                }
            }
            relations.retain(|relation| relation.contains("OS["));
            if relations.is_empty() {
                relations.extend(
                    connected
                        .iter()
                        .map(|spinney| format!("single {}", label(spinney))),
                );
            }
            let class = cut_class(graph, &subgraph);
            let direct_outcome = validation_outcome(graph, &union, &direct);
            let projected_outcome = validation_outcome(graph, &union, &projected);
            for relation in relations {
                let occurrence = patterns.entry(relation).or_default();
                occurrence.cut_groups += 1;
                occurrence.cut_classes.insert(class.clone());
                occurrence.direct.insert(direct_outcome);
                occurrence.projected.insert(projected_outcome);
            }
        }
    }
    Ok(patterns)
}

/// The NNLO massive-bottom woods generated by FeynKit for gamma* -> b b~.
/// Photon current only, massless u/d/s/c, gluons and ghosts; no top quark.
#[test]
fn nnlo_massive_bottom_mixed_os_woods_match_the_projected_admission() -> Result<()> {
    initialisation::test_initialise()?;
    let model = bottom_model()?;
    let graphs = nnlo_forward_graphs(&model)?;
    let mut summary = Vec::new();
    for ir_gluon in [false, true] {
        let patterns = inventory(&graphs, |projected| bottom_os_settings(projected, ir_gluon))?;
        summary.extend(
            patterns
                .into_iter()
                .map(|(relation, occurrence)| (ir_gluon, relation, occurrence)),
        );
    }
    debug_tags!(#uv, #inspect;
        stage = "nnlo_massive_bottom_os_wood_inventory",
        forward_graphs = graphs.len(), file.summary = ?summary,
        "Mixed OS relations of the physical NNLO massive-bottom forward graphs"
    );
    assert_eq!(graphs.len(), 70, "nonzero-colour NNLO forward graphs");
    let direct_disjoint =
        Outcome::MixedOnShellPolicy(MixedOnShellPolicyRejection::DirectThreeDDisconnectedNonOs);
    let direct_parent =
        Outcome::MixedOnShellPolicy(MixedOnShellPolicyRejection::DirectThreeDMuvOverOs);
    let direct_child =
        Outcome::MixedOnShellPolicy(MixedOnShellPolicyRejection::DirectThreeDOsOverMuv);
    let mut expected = Vec::new();
    for ir_gluon in [false, true] {
        let gluon = if ir_gluon {
            ("IR", Outcome::DirectThreeDUncertifiedOnShellHistory)
        } else {
            ("MUV", direct_child)
        };
        let mut rows: Vec<(String, usize, &[&[usize]], Outcome)> = vec![
            (
                "disjoint MUV[d0 L1 {5, 22}] | OS[d1 L1 {5}]".to_owned(),
                4,
                &[&[0, 1, 1], &[1, 1]],
                direct_disjoint,
            ),
            (
                "disjoint OS[d1 L1 {5}] | OS[d1 L1 {5}]".to_owned(),
                3,
                &[&[0, 1, 1]],
                Outcome::Admitted,
            ),
            (
                "nested MUV[d0 L2 {5, 22}] > OS[d1 L1 {5}]".to_owned(),
                4,
                &[&[0, 2], &[2]],
                direct_parent,
            ),
            (
                format!("nested OS[d1 L2 {{5}}] > {}[d2 L1 {{21}}]", gluon.0),
                14,
                &[&[0, 2]],
                gluon.1,
            ),
            (
                "nested OS[d1 L2 {5}] > MUV[d0 L1 {5, 21}]".to_owned(),
                4,
                &[&[0, 2]],
                direct_child,
            ),
            (
                "nested OS[d1 L2 {5}] > OS[d1 L1 {5}]".to_owned(),
                2,
                &[&[0, 2]],
                Outcome::Admitted,
            ),
            (
                "single OS[d1 L1 {5}]".to_owned(),
                16,
                &[&[0, 0, 1], &[0, 1]],
                Outcome::Admitted,
            ),
        ];
        rows.sort();
        expected.extend(
            rows.into_iter()
                .map(|(relation, cut_groups, classes, direct)| {
                    (
                        ir_gluon,
                        relation,
                        Occurrence {
                            cut_groups,
                            cut_classes: classes.iter().map(|class| class.to_vec()).collect(),
                            direct: BTreeSet::from([direct]),
                            projected: BTreeSet::from([Outcome::Admitted]),
                        },
                    )
                }),
        );
    }
    // No positive-degree MUV parent over OS, disjoint OS/IR pair or PolePart
    // component occurs; every actual mixed relation is projected-admitted.
    assert_eq!(summary, expected);
    Ok(())
}

/// The preset alone covers the process: every component of every cut group has
/// a prescription from Eq. 4.26 and every wood is admitted. Over all 300 cut
/// groups the manual bottom and gluon rules give each component the same
/// scheme, except for the linear photon-gluon-gluon vertex. They leave it to
/// the `MUV` default, whereas `V_1` of Eq. 4.26 is soft improved.
#[test]
fn nnlo_massive_bottom_woods_need_no_overrides_with_the_qcd_hybrid_preset() -> Result<()> {
    initialisation::test_initialise()?;
    let graphs = nnlo_forward_graphs(&bottom_model()?)?;
    assert_eq!(graphs.len(), 70, "nonzero-colour NNLO forward graphs");
    let preset = |projected| UVgenerationSettings {
        local_uv_cts_from_expanded_4d_integrands: projected,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            preset: RenormalizationPreset::QcdHybrid,
            ..Default::default()
        },
        ..Default::default()
    };
    let settings = preset(true);
    let manual_rules = bottom_os_settings(true, true);

    let mut process = SchemeInventory::default();
    let mut differences = BTreeMap::<_, usize>::new();
    let mut groups = 0;
    for graph in &graphs {
        let mut uncut = graph.full_filter();
        uncut.subtract_with(&graph.initial_state_cut.left);
        for union in cut_groups(graph) {
            let subgraph = uncut.subtract(&union);
            let selected = graph.uv_scheme_inventory(&subgraph, &settings)?;
            let manual = graph.uv_scheme_inventory(&subgraph, &manual_rules)?;
            assert_eq!(selected.components.len(), manual.components.len());
            for (component, by_hand) in selected.components.iter().zip(&manual.components) {
                assert_eq!(component.edges, by_hand.edges);
                assert_eq!(component.class, by_hand.class);
                if component.resolution.scheme != by_hand.resolution.scheme {
                    *differences
                        .entry(
                            [component, by_hand].map(|component| {
                                component.class.label(component.resolution.scheme)
                            }),
                        )
                        .or_default() += 1;
                }
            }
            process.merge(selected);
            assert_eq!(
                validation_outcome(graph, &union, &settings),
                Outcome::Admitted,
                "{}",
                graph.name
            );
            groups += 1;
        }
    }
    let mut roles = BTreeMap::<_, BTreeSet<_>>::new();
    for component in &process.components {
        roles
            .entry(component.class.role)
            .or_default()
            .insert(component.class.label(component.resolution.scheme));
    }
    debug_tags!(#uv, #inspect;
        stage = "nnlo_massive_bottom_qcd_hybrid_inventory",
        groups, file.roles = ?roles, file.components = %process,
        "Schemes of the NNLO massive-bottom components under the QCD hybrid preset"
    );
    assert_eq!(process.unsupported().count(), 0, "{process}");
    let labels = |labels: &[&str]| labels.iter().map(|label| (*label).to_owned()).collect();
    assert_eq!(
        (groups, process.components.len(), roles),
        (
            300,
            266,
            BTreeMap::from([
                (
                    RenormalizationRole::Logarithmic,
                    labels(&[
                        "MUV[d0 L1 {5, 21}]",
                        "MUV[d0 L1 {5, 22}]",
                        "MUV[d0 L2 {5, 22}]",
                    ]),
                ),
                (
                    RenormalizationRole::LinearVertex,
                    labels(&["IR[d1 L1 {21, 22}]"]),
                ),
                (
                    RenormalizationRole::MasslessGaugeSelfEnergy,
                    labels(&["IR[d2 L1 {21}]"]),
                ),
                (
                    RenormalizationRole::MassiveQuarkSelfEnergy {
                        quark: NonZeroU32::new(5).expect("the bottom code"),
                    },
                    labels(&["OS[d1 L1 {5}]", "OS[d1 L2 {5}]"]),
                ),
            ])
        )
    );

    assert_eq!(
        differences,
        BTreeMap::from([(
            ["IR[d1 L1 {21, 22}]", "MUV[d1 L1 {21, 22}]"].map(str::to_owned),
            60
        )])
    );

    // `inventory` keeps only the cut groups with an OS component. Nesting and
    // admission of those woods are compared here.
    let summary = |patterns: BTreeMap<String, Occurrence>| {
        patterns
            .into_iter()
            .map(|(relation, occurrence)| {
                (
                    relation,
                    occurrence.cut_groups,
                    occurrence.direct,
                    occurrence.projected,
                )
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(
        summary(inventory(&graphs, preset)?),
        summary(inventory(&graphs, |projected| bottom_os_settings(
            projected, true
        ))?),
        "the preset and the manual rules must give the same OS relations"
    );
    Ok(())
}
