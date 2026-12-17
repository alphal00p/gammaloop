//! Physical NNLO and N3LO massive-bottom OS wood inventories.
//!
//! The NNLO forward graphs and their Cutkosky cuts come from canonical FeynKit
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
    Bridges, Loops, NumeratorOptions, Orders, Process, Request, Restrict, Run, TopologyRules, Veto,
};
use linnet::half_edge::subgraph::SuBitGraph;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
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

/// The production cut structure of one cut group.
fn group_cuts(graph: &Graph, union: &SuBitGraph) -> CutStructure {
    CutStructure::new(
        vec![CutSet {
            residue_selector: ResidueSelector {
                lu: None,
                left_th_cut: None,
                right_th_cut: None,
            },
            union: union.clone(),
            canonicalize_external_shifts: false,
        }],
        &graph.finalized_cuts,
    )
}

fn validation_outcome(
    graph: &Graph,
    union: &SuBitGraph,
    settings: &UVgenerationSettings,
) -> String {
    match validate_local_counterterm_schemes(graph, &group_cuts(graph, union), settings) {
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

/// One production forest history: its members, their nesting and quotient
/// ranks. `>` is an immediate nesting, `>>` skips a classified component
/// between parent and child, and `+` joins disjoint factors.
struct ForestHistory<'a> {
    graph: &'a Graph,
    members: Vec<&'a Spinney>,
    classified: &'a [&'a Spinney],
}

impl ForestHistory<'_> {
    fn parent(&self, child: &Spinney) -> Option<&Spinney> {
        self.members
            .iter()
            .copied()
            .filter(|parent| {
                parent.filter() != child.filter() && parent.filter().includes(child.filter())
            })
            .min_by_key(|parent| self.graph.n_loops(parent.filter()))
    }

    fn children(&self, parent: Option<&Spinney>) -> Vec<&Spinney> {
        self.members
            .iter()
            .copied()
            .filter(|member| {
                self.parent(member).map(Spinney::filter) == parent.map(Spinney::filter)
            })
            .collect()
    }

    /// Scheme, degree, loops over surviving quotient loops and the unsigned
    /// boundary particles, e.g. `MUV[d2 L2/1 {21}]`.
    fn describe(&self, member: &Spinney) -> String {
        let children = self.children(Some(member));
        let contracted = children
            .iter()
            .map(|child| self.graph.n_loops(child.filter()))
            .sum::<usize>();
        let loops = self.graph.n_loops(member.filter());
        let label = label(self.graph, member).replacen(
            &format!(" L{loops} "),
            &format!(" L{loops}/{} ", loops - contracted),
            1,
        );
        if children.is_empty() {
            return label;
        }
        let mut parts = children
            .iter()
            .map(|child| {
                let skipped = self.classified.iter().any(|middle| {
                    middle.filter() != member.filter()
                        && middle.filter() != child.filter()
                        && member.filter().includes(middle.filter())
                        && middle.filter().includes(child.filter())
                });
                (skipped, self.describe(child))
            })
            .collect::<Vec<_>>();
        parts.sort();
        let arrow = |skipped: bool| if skipped { ">>" } else { ">" };
        match parts.as_slice() {
            [(skipped, child)] => format!("{label} {} {child}", arrow(*skipped)),
            _ => format!(
                "{label} > ({})",
                parts
                    .iter()
                    .map(|(skipped, child)| format!("{}{child}", if *skipped { ">>" } else { "" }))
                    .collect::<Vec<_>>()
                    .join(" + ")
            ),
        }
    }

    fn describe_forest(&self) -> String {
        let mut roots = self
            .children(None)
            .into_iter()
            .map(|root| self.describe(root))
            .collect::<Vec<_>>();
        roots.sort();
        roots.join(" + ")
    }
}

#[derive(Default)]
struct CensusRow {
    cut_groups: usize,
    live_ranks: BTreeSet<usize>,
    direct: BTreeSet<String>,
    projected: BTreeSet<String>,
}

/// Every production forest history containing an OS member, from the
/// hedge-poset unfolding of each cut group, with that group's admission.
fn forest_census(graphs: &[Graph], ir_gluon: bool) -> Result<BTreeMap<String, CensusRow>> {
    let direct = bottom_os_settings(false, ir_gluon);
    let projected = bottom_os_settings(true, ir_gluon);
    let generation = GenerationSettings {
        uv: projected.clone(),
        ..Default::default()
    };
    // Graphs are independent; each yields its (history, live rank, direct,
    // projected) entries per cut group.
    let entries = graphs
        .par_iter()
        .map(|graph| -> Result<Vec<CensusEntry>> {
            let mut entries = Vec::new();
            let mut uncut = graph.full_filter();
            uncut.subtract_with(&graph.initial_state_cut.left);
            for union in census_groups(graph) {
                let subgraph = uncut.subtract(&union);
                let spinneys = graph.classified_spinneys(
                    &subgraph,
                    &graph.model,
                    &projected,
                    &graph.loop_momentum_basis,
                )?;
                let classified = spinneys
                    .iter()
                    .filter(|spinney| spinney.n_components() == 1)
                    .collect::<Vec<_>>();
                if !classified
                    .iter()
                    .any(|spinney| spinney.renormalization_scheme == ApproximationType::OS)
                {
                    continue;
                }
                let forests = HedgePosetWood::new(
                    group_cuts(graph, &union),
                    graph,
                    &graph.model,
                    &generation,
                )?
                .unfold();
                let mut histories = BTreeMap::<String, usize>::new();
                for (_, _, operation) in forests.graph.iter_nodes() {
                    let mut members = Vec::new();
                    for op in operation
                        .key
                        .iter_levels_top_down()
                        .flat_map(|level| level.iter_leaf_ops())
                    {
                        for component in graph.underlying.connected_components(&op.order) {
                            let component = InternalSubGraph::cleaned_filter_optimist(
                                component,
                                graph.as_ref(),
                            )
                            .filter;
                            let member = classified
                                .iter()
                                .copied()
                                .find(|spinney| spinney.filter() == &component)
                                .ok_or_else(|| {
                                    eyre!(
                                        "forest operation is not a classified connected component"
                                    )
                                })?;
                            if !members
                                .iter()
                                .any(|known: &&Spinney| known.filter() == member.filter())
                            {
                                members.push(member);
                            }
                        }
                    }
                    if !members
                        .iter()
                        .any(|member| member.renormalization_scheme == ApproximationType::OS)
                    {
                        continue;
                    }
                    let history = ForestHistory {
                        graph,
                        members,
                        classified: &classified,
                    };
                    let live = graph.n_loops(&subgraph)
                        - history
                            .children(None)
                            .iter()
                            .map(|root| graph.n_loops(root.filter()))
                            .sum::<usize>();
                    histories.insert(history.describe_forest(), live);
                }
                // Several direct-3D reasons can apply; which is reported first depends
                // on the classification order, so only its admission is recorded.
                let direct_outcome = match validation_outcome(graph, &union, &direct).as_str() {
                    "admitted" => "admitted",
                    _ => "rejected",
                }
                .to_owned();
                let projected_outcome = validation_outcome(graph, &union, &projected);
                for (history, live) in histories {
                    entries.push(CensusEntry {
                        history,
                        live,
                        direct: direct_outcome.clone(),
                        projected: projected_outcome.clone(),
                    });
                }
            }
            Ok(entries)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut rows: BTreeMap<String, CensusRow> = BTreeMap::new();
    for entry in entries.into_iter().flatten() {
        let row = rows.entry(entry.history).or_default();
        row.cut_groups += 1;
        row.live_ranks.insert(entry.live);
        row.direct.insert(entry.direct);
        row.projected.insert(entry.projected);
    }
    Ok(rows)
}

struct CensusEntry {
    history: String,
    live: usize,
    direct: String,
    projected: String,
}

/// QCD building blocks at fixed loop order, generated by FeynKit with the
/// census particle set: massive b, the representative massless d, gluons
/// and ghosts. `irreducible` keeps only one-particle-irreducible graphs.
fn building_blocks(
    model: &Model,
    process: Process,
    loops: usize,
    qed: usize,
    irreducible: bool,
) -> Result<Vec<Graph>> {
    let request = Request::amplitude(process, Loops::total(loops..=loops))
        .with_orders(Orders::new().exact("QCD", 2 * loops).exact("QED", qed))
        .with_restrict(Restrict::new().exclude_particles(["t", "u", "s", "c"]))
        .with_topology(
            TopologyRules::new()
                .with_bridges(if irreducible {
                    Bridges::OnePIInLoops
                } else {
                    Bridges::Any
                })
                .with_self_loops(false)
                .with_tadpoles(Veto::all())
                .with_snails(Veto::massless()),
        );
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

/// The production cut groups of a forward graph; an amplitude building
/// block has none and is classified as one uncut domain.
fn census_groups(graph: &Graph) -> Vec<SuBitGraph> {
    if graph.finalized_cuts.is_empty() {
        vec![graph.empty_subgraph()]
    } else {
        cut_groups(graph)
    }
}

/// The N3LO massive-bottom OS forest census on its building blocks.
///
/// Every uncut component of an alpha_s^3 forward graph of gamma* -> b b~
/// lies on one side of a cut with at most three virtual loops; a gluon
/// self-energy there has at most two. The census therefore unfolds the
/// production forests of the b two-point function at three loops (with
/// one-particle-reducible self-energy chains), the gluon two-point function
/// at two loops and the 1PI gamma* b b~ vertex at three loops. Direct
/// four-forward-loop generation does not complete within the test budget.
#[test]
fn n3lo_massive_bottom_os_forest_census_matches_the_projected_admission() -> Result<()> {
    test_initialise()?;
    let model = bottom_model()?;
    let blocks = [
        ("b two-point L3", Process::new(["b"], ["b"]), 3, 0, false),
        ("g two-point L2", Process::new(["g"], ["g"]), 2, 0, true),
        (
            "gamma b b~ vertex L3",
            Process::new(["a"], ["b", "b~"]),
            3,
            1,
            true,
        ),
    ];
    let mut summary = Vec::new();
    let mut graph_counts = Vec::new();
    for (block, process, loops, qed, irreducible) in blocks {
        let graphs = building_blocks(&model, process, loops, qed, irreducible)?;
        graph_counts.push((block, graphs.len()));
        for ir_gluon in [false, true] {
            for (history, row) in forest_census(&graphs, ir_gluon)? {
                summary.push(format!(
                    "{block} | ir_gluon={ir_gluon} | {history} | groups {} | live {:?} | direct {:?} | projected {:?}",
                    row.cut_groups, row.live_ranks, row.direct, row.projected,
                ));
            }
        }
    }
    crate::debug_tags!(#uv, #inspect;
        stage = "n3lo_massive_bottom_os_forest_census",
        file.graph_counts = ?graph_counts, file.summary = ?summary,
        "Production OS forest histories of the N3LO massive-bottom building blocks"
    );
    let table = format!("{graph_counts:?}\n{}", summary.join("\n"));
    insta::assert_snapshot!("n3lo_massive_bottom_os_forest_census", table);
    let rows = |pattern: &str| {
        summary
            .iter()
            .filter(|row| row.contains(pattern))
            .collect::<Vec<_>>()
    };
    // The new positive-degree witness is admitted under the default gluon
    // prescription; its IR partner is the existing Ward-certified history.
    for (ir_gluon, scheme) in [(false, "MUV"), (true, "IR")] {
        let witness = rows(&format!(
            "ir_gluon={ir_gluon} | {scheme}[d2 L2/1 {{21}}] > OS[d1 L1/1 {{5}}] |"
        ));
        assert!(
            !witness.is_empty(),
            "the two-loop gluon bubble over OS occurs"
        );
        assert!(
            witness
                .iter()
                .all(|row| row.ends_with("projected {\"admitted\"}"))
        );
    }
    // Full three-member chains, skipped-middle histories and 1+1+1 unions.
    assert!(!rows("OS[d1 L3/1 {5}] > MUV[d2 L2/1 {21}] > OS[d1 L1/1 {5}]").is_empty());
    assert!(!rows(">> OS[d1 L1/1 {5}]").is_empty());
    assert!(!rows("OS[d1 L1/1 {5}] + OS[d1 L1/1 {5}] + OS[d1 L1/1 {5}]").is_empty());
    // The second positive-degree class, the degree-one gamma g g bottom
    // triangle over OS, carries the vector-triangle parity certificate, so the
    // projected route admits every history.
    assert!(!rows("MUV[d1 L2/1 {21, 22}] > OS[d1 L1/1 {5}]").is_empty());
    for row in &summary {
        let (_, projected) = row
            .rsplit_once("projected ")
            .expect("every census row has a projected outcome");
        assert_eq!(
            projected, "{\"admitted\"}",
            "unexpected projected rejection: {row}"
        );
    }
    Ok(())
}

/// The massless-quark recipe of the N3LO Z* masters: the default `MUV` for
/// massless power-divergent components, with `IR` rules for the gluon and
/// ghost two-point identifiers. Boundary identifiers are signed by flow, so
/// each two-point component has one of three external sets.
fn massless_quark_muv_settings(projected: bool) -> UVgenerationSettings {
    let overrides = [21, 9_000_005]
        .into_iter()
        .flat_map(|pdg| [vec![-pdg, pdg], vec![pdg], vec![-pdg]])
        .map(|boundary| {
            CTRenormalizationRule::new(
                CTIdentifier::new(boundary.into_iter().collect(), None),
                ApproximationType::IR,
            )
        })
        .collect();
    UVgenerationSettings {
        generate_integrated: true,
        local_uv_cts_from_expanded_4d_integrands: projected,
        renormalization_prescription: RenormalizationPrescriptionSettings {
            massless_power_divergent: ApproximationType::MUV,
            overrides,
            ..Default::default()
        },
        ..Default::default()
    }
}

/// Scheme and degree of each connected component of `graph`, keyed by its
/// sorted edge ids.
fn classified_components(
    graph: &Graph,
    settings: &UVgenerationSettings,
) -> Result<BTreeMap<Vec<usize>, (ApproximationType, i32)>> {
    let mut uncut = graph.full_filter();
    uncut.subtract_with(&graph.initial_state_cut.left);
    Ok(graph
        .classified_spinneys(&uncut, &graph.model, settings, &graph.loop_momentum_basis)?
        .iter()
        .filter(|spinney| spinney.n_components() == 1)
        .map(|spinney| {
            let edges = graph
                .paired_edges(spinney.filter())
                .into_iter()
                .map(|edge| edge.0)
                .collect();
            (edges, (spinney.renormalization_scheme, spinney.dod))
        })
        .collect())
}

/// Under the massless-quark recipe a degree-one massless quark self-energy is
/// an ordinary MUV component, whose vacuum counterterm needs no soft branch, in
/// a closed massless-quark triangle and in a gluon self-energy; the gluon
/// two-point parent stays IR. Both routes admit the woods.
#[test]
fn massless_quark_self_energies_stay_muv_beside_ir_gluon_two_point_rules() -> Result<()> {
    test_initialise()?;
    let model = utils::load_generic_model("sm");
    let import = |source: &str| -> Result<Graph> {
        let mut graphs = Graph::from_dot(&source.replace("particle=t", "particle=d"), &model)?;
        assert_eq!(graphs.len(), 1);
        Ok(graphs.remove(0))
    };
    let triangle = import(include_str!(
        "../../../../tests/resources/graphs/local_muv_z_triangle_with_os_top_self_energy.dot"
    ))?;
    let gluon_self_energy = import(include_str!(
        "../../../../tests/resources/graphs/paper_appendix_b1_nested_gluon_self_energy.dot"
    ))?;
    for (graph, expected) in [
        (
            &triangle,
            vec![
                (vec![4, 8], (ApproximationType::MUV, 1)),
                (vec![3, 4, 5, 6, 7, 8], (ApproximationType::MUV, 1)),
            ],
        ),
        (
            &gluon_self_energy,
            vec![
                (vec![3, 4], (ApproximationType::MUV, 1)),
                (vec![2, 3, 4, 5, 6], (ApproximationType::IR, 2)),
            ],
        ),
    ] {
        for projected in [false, true] {
            let settings = massless_quark_muv_settings(projected);
            let components = classified_components(graph, &settings)?;
            for (edges, scheme) in &expected {
                assert_eq!(
                    components.get(edges),
                    Some(scheme),
                    "{}: component {edges:?} in {components:?}",
                    graph.name
                );
            }
            assert!(
                !validate_local_counterterm_schemes(graph, &CutStructure::empty(graph), &settings)?,
                "{}: admitted without a massive OS frame",
                graph.name
            );
        }
    }
    Ok(())
}
