//! Physical NNLO massive-bottom forward-scattering wood inventory.
//!
//! The forward graphs and their Cutkosky cuts come from canonical FeynKit
//! generation. Cuts sharing one energy surface are grouped as in production,
//! so a self-energy between two cut-equivalent propagators is its own
//! uncut component.
use super::*;
use crate::graph::cuts::ResidueSelector;
use crate::initialisation::test_initialise;
use crate::model::{InputParamCard, ModelGammaLoopExt};
use crate::utils;
use crate::uv::{
    ApproximationType, CTIdentifier, CTRenormalizationRule, RenormalizationPrescriptionSettings,
    Spinney,
};
use feynkit_generator::{
    GenerationFilter, GenerationOptions, Process, SnailFilterOptions, TadpoleFilterOptions,
};
use linnet::half_edge::subgraph::SuBitGraph;
use std::collections::BTreeSet;

fn bottom_model() -> Result<Model> {
    let mut restriction: serde_json::Value = serde_json::from_str(include_str!(
        "../../../../assets/models/json/sm/restrict_light_quarks_massless.json"
    ))?;
    for name in ["MU", "MD", "MS", "MC", "ymu", "ymd", "yms", "ymc"] {
        restriction[name] = serde_json::json!([0.0, 0.0]);
    }
    restriction["MB"] = serde_json::json!([4.89, 0.0]);
    let mut model = utils::load_generic_model("sm");
    model.simplify(&mut InputParamCard::from_str(
        restriction.to_string(),
        "json",
    )?)?;
    Ok(model)
}

fn nnlo_forward_graphs(model: &Model) -> Result<Vec<Graph>> {
    let options = GenerationOptions::default()
        .with_loop_count(3, 3)?
        .with_graph_filter(GenerationFilter::CouplingOrders(BTreeMap::from([
            ("QCD".to_owned(), (4, Some(4))),
            ("QED".to_owned(), (2, Some(2))),
        ])))
        .with_graph_filter(GenerationFilter::PerturbativeOrders(BTreeMap::from([(
            "QCD".to_owned(),
            2,
        )])))
        .with_graph_filter(GenerationFilter::ParticleVeto(vec!["t".into()]))
        .with_graph_filter(GenerationFilter::Tadpoles(TadpoleFilterOptions {
            veto_attached_to_massive: true,
            veto_attached_to_massless: true,
            only_scaleless: false,
        }))
        .with_graph_filter(GenerationFilter::ZeroSnails(SnailFilterOptions::default()))
        .filter_zero_color(true);
    let generated =
        Process::new(["a"], ["b", "b~"]).generate_cross_section(model.clone(), &options)?;
    generated
        .diagrams
        .iter()
        .map(|diagram| Graph::from_feynkit(diagram, None, true))
        .collect()
}

/// The wildcard heavy-bottom rule: every bottom two-point component is OS,
/// whatever its internal content; `ir_gluon` also makes gluon two-point
/// components IR.
pub(in crate::uv) fn bottom_os_settings(projected: bool, ir_gluon: bool) -> UVgenerationSettings {
    let mut overrides = vec![CTRenormalizationRule::new(
        CTIdentifier::new(BTreeSet::from([-5, 5]), None),
        ApproximationType::OS,
    )];
    if ir_gluon {
        // Boundary identifiers are signed by flow, so one gluon two-point
        // component can have any of these three external sets.
        for gluons in [vec![-21, 21], vec![21], vec![-21]] {
            overrides.push(CTRenormalizationRule::new(
                CTIdentifier::new(gluons.into_iter().collect(), None),
                ApproximationType::IR,
            ));
        }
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

/// Scheme, degree, loops and the unsigned boundary particles of a component.
fn label(graph: &Graph, spinney: &Spinney) -> String {
    let boundary = graph
        .ct_identifier(spinney.filter(), &graph.model)
        .external_pdg_set
        .into_iter()
        .map(isize::abs)
        .collect::<BTreeSet<_>>();
    format!(
        "{}[d{} L{} {boundary:?}]",
        spinney.renormalization_scheme,
        spinney.dod,
        graph.n_loops(spinney.filter()),
    )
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

fn validation_outcome(
    graph: &Graph,
    union: &SuBitGraph,
    settings: &UVgenerationSettings,
) -> String {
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
        Ok(_) => "admitted".to_owned(),
        Err(error) => {
            let message = error.to_string();
            match message.split_once("scheme policy: ") {
                Some((_, reason)) => reason.to_owned(),
                None => message
                    .split_once(": ")
                    .map_or(message.as_str(), |(_, reason)| reason)
                    .split_once(" component ")
                    .map_or(message.clone(), |(prefix, _)| prefix.to_owned()),
            }
        }
    }
}

#[derive(Default)]
struct Occurrence {
    cut_groups: usize,
    cut_classes: BTreeSet<Vec<usize>>,
    direct: BTreeSet<String>,
    projected: BTreeSet<String>,
}

/// Every mixed relation of an OS component with another component in the
/// physical NNLO massive-bottom forward graphs, keyed by its labels.
fn inventory(graphs: &[Graph], ir_gluon: bool) -> Result<BTreeMap<String, Occurrence>> {
    let direct = bottom_os_settings(false, ir_gluon);
    let projected = bottom_os_settings(true, ir_gluon);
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
                    let (a, b) = (label(graph, left), label(graph, right));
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
                        .map(|spinney| format!("single {}", label(graph, spinney))),
                );
            }
            let class = cut_class(graph, &subgraph);
            let direct_outcome = validation_outcome(graph, &union, &direct);
            let projected_outcome = validation_outcome(graph, &union, &projected);
            for relation in relations {
                let occurrence = patterns.entry(relation).or_default();
                occurrence.cut_groups += 1;
                occurrence.cut_classes.insert(class.clone());
                occurrence.direct.insert(direct_outcome.clone());
                occurrence.projected.insert(projected_outcome.clone());
            }
        }
    }
    Ok(patterns)
}

/// The NNLO massive-bottom woods generated by FeynKit for gamma* -> b b~.
/// Photon current only, massless u/d/s/c, gluons and ghosts; no top quark.
#[test]
fn nnlo_massive_bottom_mixed_os_woods_match_the_projected_admission() -> Result<()> {
    test_initialise()?;
    let model = bottom_model()?;
    let graphs = nnlo_forward_graphs(&model)?;
    let mut summary = Vec::new();
    for ir_gluon in [false, true] {
        let patterns = inventory(&graphs, ir_gluon)?;
        for (relation, occurrence) in &patterns {
            summary.push(format!(
                "ir_gluon={ir_gluon} | {relation} | cut groups {} | classes {:?} | direct {:?} | projected {:?}",
                occurrence.cut_groups,
                occurrence.cut_classes,
                occurrence.direct,
                occurrence.projected,
            ));
        }
    }
    crate::debug_tags!(#uv, #inspect;
        stage = "nnlo_massive_bottom_os_wood_inventory",
        forward_graphs = graphs.len(), file.summary = ?summary,
        "Mixed OS relations of the physical NNLO massive-bottom forward graphs"
    );
    assert_eq!(graphs.len(), 70, "nonzero-colour NNLO forward graphs");
    let direct_disjoint =
        "direct 3D disjoint replay supports only OS factors; use the projected-4D route";
    let direct_parent = "direct 3D OS replay has no MUV parent history; use the projected-4D route";
    let direct_child = "direct 3D OS replay has no MUV child prefix; use the projected-4D route";
    let mut expected = Vec::new();
    for ir_gluon in [false, true] {
        let gluon = if ir_gluon {
            ("IR", "direct 3D on-shell/OS")
        } else {
            ("MUV", direct_child)
        };
        let mut rows = vec![
            (
                "disjoint MUV[d0 L1 {5, 22}] | OS[d1 L1 {5}]".to_owned(),
                4,
                "[[0, 1, 1], [1, 1]]",
                direct_disjoint,
            ),
            (
                "disjoint OS[d1 L1 {5}] | OS[d1 L1 {5}]".to_owned(),
                3,
                "[[0, 1, 1]]",
                "admitted",
            ),
            (
                "nested MUV[d0 L2 {5, 22}] > OS[d1 L1 {5}]".to_owned(),
                4,
                "[[0, 2], [2]]",
                direct_parent,
            ),
            (
                format!("nested OS[d1 L2 {{5}}] > {}[d2 L1 {{21}}]", gluon.0),
                14,
                "[[0, 2]]",
                gluon.1,
            ),
            (
                "nested OS[d1 L2 {5}] > MUV[d0 L1 {5, 21}]".to_owned(),
                4,
                "[[0, 2]]",
                direct_child,
            ),
            (
                "nested OS[d1 L2 {5}] > OS[d1 L1 {5}]".to_owned(),
                2,
                "[[0, 2]]",
                "admitted",
            ),
            (
                "single OS[d1 L1 {5}]".to_owned(),
                16,
                "[[0, 0, 1], [0, 1]]",
                "admitted",
            ),
        ];
        rows.sort();
        expected.extend(rows.into_iter().map(|(relation, groups, classes, direct)| {
            format!(
                "ir_gluon={ir_gluon} | {relation} | cut groups {groups} | classes {{{}}} | direct {{\"{direct}\"}} | projected {{\"admitted\"}}",
                &classes[1..classes.len() - 1],
            )
        }));
    }
    // No positive-degree MUV parent over OS, disjoint OS/IR pair or PolePart
    // component occurs; every actual mixed relation is projected-admitted.
    assert_eq!(summary, expected);
    Ok(())
}
