//! The order-1 route of the BMHV forest at component level, as a library: the
//! generation of one class's graphs (`feynkit-generator`, from a format-2
//! model text; one written particle per leg, every component tuple, one loop,
//! total loop order 1, exactly `g` breaking vertices at ghost number `g`,
//! one-particle irreducible unless asked otherwise, self loops allowed, split
//! Lorentz spaces, projector `1`, the Wick sign in the class leg order), the
//! multiplet key of a graph, the external legs, and the per-graph forest
//! evaluation under `Bmhv` with its record (raw keys, and keys in the port's
//! canonical form of summed labels, records version 2:
//! `feynkit_renorm::summed_labels::{canonical_keys, KEY_FORM}`; the run's loop
//! ratio, the engine's checks and C12 flags).
//!
//! One copy: the runner test `tests/uv_bmhv_order1.rs` and the driver's forest
//! back-end (`gammaloop-renorm-forest`) both call it; the records they write
//! are read by `feynkit_renorm::forest_keys::RecordSource`. Nothing here reads
//! the environment: the model text, the route settings and the 1PI filter are
//! parameters.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
    time::Instant,
};

use crate::{
    feyngen::feynkit::FeynmanDiagramGammaLoopExt,
    graph::{Graph, edge::PossibleParticle},
    model::Model,
    utils::GS,
    uv::{
        ApproximationType, BmhvSchemeSettings, RenormalizationPrescriptionSettings,
        UVgenerationSettings, UvLorentzScheme,
        evaluation::{ForestRequest, LaurentKeys, RecordLevel, evaluate_forest_with_depth},
        settings::VakintSettings,
    },
};
use feynkit_generator::{GenerationOptions, GrassmannSignMode, Process};
use feynkit_graph::FeynmanDiagram;
use feynkit_renorm::group_graphs::{self, Scheme};
use idenso::{
    CookMode, CookSettings,
    dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
    tensor::{AlgebraSettings, SymbolicTensor},
};
use linnet::half_edge::involution::{Flow, HedgePair};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};

/// The written particles and rules of the model file (its reverse map).
pub struct Written {
    /// particle -> (field, PDG code, ghost number)
    particles: BTreeMap<String, (String, i64, i64)>,
    /// particle -> its antiparticle
    antiname: BTreeMap<String, String>,
    /// rule -> loop order
    rules: BTreeMap<String, u64>,
    /// rule -> (entry, multiplet fields)
    vertices: BTreeMap<String, (String, Vec<String>)>,
    /// The scheme's data of the file: the one generation entry
    /// (`feynkit_renorm::group_graphs`) reads its selection rules from it.
    pub scheme: Scheme,
}

pub fn written(model_text: &str) -> Written {
    let data: serde_json::Value = serde_json::from_str(model_text).expect("the model file is JSON");
    let ghost: BTreeMap<String, i64> = data["particles"]
        .as_array()
        .expect("particles")
        .iter()
        .map(|p| {
            (
                p["name"].as_str().unwrap().to_owned(),
                p["ghost_number"].as_i64().expect("a ghost number"),
            )
        })
        .collect();
    let reverse = &data["extensions"]["hepkit_renorm"]["reverse_map"]["particles"];
    let particles = reverse
        .as_object()
        .expect("the reverse map of the particles")
        .iter()
        .map(|(name, record)| {
            (
                name.clone(),
                (
                    record["field"].as_str().unwrap().to_owned(),
                    record["pdg_code"].as_i64().unwrap(),
                    *ghost
                        .get(name)
                        .unwrap_or_else(|| panic!("no ghost number of particle {name}")),
                ),
            )
        })
        .collect();
    let rules = data["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|rule| {
            (
                rule["name"].as_str().unwrap().to_owned(),
                rule["loop_order"].as_u64().unwrap_or(0),
            )
        })
        .collect();
    let antiname = reverse
        .as_object()
        .unwrap()
        .iter()
        .map(|(name, record)| {
            (
                name.clone(),
                record["antiname"].as_str().unwrap().to_owned(),
            )
        })
        .collect();
    let vertices = data["extensions"]["hepkit_renorm"]["reverse_map"]["vertices"]
        .as_object()
        .expect("the reverse map of the vertices")
        .iter()
        .map(|(name, record)| {
            (
                name.clone(),
                (
                    record["entry"].as_str().unwrap().to_owned(),
                    record["fields"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|f| f.as_str().unwrap().to_owned())
                        .collect(),
                ),
            )
        })
        .collect();
    let scheme =
        Scheme::from_text(model_text).unwrap_or_else(|e| panic!("the model's scheme data: {e}"));
    Written {
        particles,
        antiname,
        rules,
        vertices,
        scheme,
    }
}

/// The multiplet-level key of a one-loop component diagram, canonical under
/// the relabelling of its vertices: every vertex by its entry and multiplet
/// fields (the written file's reverse map), every external leg by its class
/// leg and vertex, every internal line by its multiplet field and, for a
/// directed line, its direction (an antiparticle along `a -> b` read as the
/// particle along `b -> a`). Equal keys: the same labelled multiplet-level
/// graph (the counting of `enumeration_counts.json`).
pub fn multiplet_key(
    written: &Written,
    model: &Model,
    diagram: &FeynmanDiagram,
    position: &[usize],
) -> String {
    let mut vids = Vec::new();
    let mut labels = Vec::new();
    for (id, vertex) in diagram.vertices() {
        let rule = vertex.interaction.expect("a vertex rule");
        let name = model.vertex_rule_by_id(rule).unwrap().name.clone();
        let (entry, fields) = &written.vertices[&name];
        vids.push(id.0);
        labels.push(format!("{entry}:{}", fields.join(",")));
    }
    let index = |v: usize| {
        vids.iter()
            .position(|x| *x == v)
            .expect("a vertex of the diagram")
    };
    let mut externals: Vec<(usize, usize)> = Vec::new();
    let mut lines: Vec<(usize, usize, String, bool)> = Vec::new();
    for (_, ends, edge) in diagram.edges() {
        let particle = model
            .particle_by_id(edge.particle)
            .unwrap()
            .name
            .to_string();
        if let Some(leg) = &edge.external {
            let v = ends
                .source
                .or(ends.target)
                .expect("an external edge has one vertex");
            externals.push((position[leg.index], index(v.0)));
            continue;
        }
        let (a, b) = (
            index(ends.source.expect("an internal edge").0),
            index(ends.target.expect("an internal edge").0),
        );
        let anti = &written.antiname[&particle];
        let (field, pdg) = (
            &written.particles[&particle].0,
            written.particles[&particle].1,
        );
        if anti == &particle {
            lines.push((a.min(b), a.max(b), field.clone(), false));
        } else if pdg > 0 {
            lines.push((a, b, field.clone(), true));
        } else {
            lines.push((b, a, written.particles[anti].0.clone(), true));
        }
    }
    externals.sort();
    let n = labels.len();
    let mut best: Option<String> = None;
    let mut perm: Vec<usize> = (0..n).collect();
    loop {
        // perm[old] = new
        let mut vl = vec![String::new(); n];
        for (old, new) in perm.iter().enumerate() {
            vl[*new] = labels[old].clone();
        }
        let ex: Vec<(usize, usize)> = externals.iter().map(|(l, v)| (*l, perm[*v])).collect();
        let mut ln: Vec<(usize, usize, String)> = lines
            .iter()
            .map(|(a, b, f, directed)| {
                let (x, y) = (perm[*a], perm[*b]);
                if *directed {
                    (x, y, f.clone())
                } else {
                    (x.min(y), x.max(y), f.clone())
                }
            })
            .collect();
        ln.sort();
        let key = format!("{vl:?}|{ex:?}|{ln:?}");
        if best.as_ref().is_none_or(|b| key < *b) {
            best = Some(key);
        }
        // next permutation
        let mut i = n;
        while i > 1 && perm[i - 2] >= perm[i - 1] {
            i -= 1;
        }
        if i <= 1 {
            break;
        }
        let mut j = n - 1;
        while perm[j] <= perm[i - 2] {
            j -= 1;
        }
        perm.swap(i - 2, j);
        perm[i - 1..].reverse();
    }
    best.unwrap_or_default()
}

pub fn model(model_text: &str) -> eyre::Result<Model> {
    Model::from_json(model_text).map_err(|e| eyre::eyre!("the model does not load: {e}"))
}

/// Every choice of written particles for the fields of a class, in leg order.
pub fn component_tuples(written: &Written, fields: &[String]) -> Vec<Vec<String>> {
    let mut tuples = vec![Vec::new()];
    for field in fields {
        let names: Vec<&String> = written
            .particles
            .iter()
            .filter(|(_, (f, _, _))| f == field)
            .map(|(name, _)| name)
            .collect();
        assert!(!names.is_empty(), "no written particle of field {field}");
        tuples = tuples
            .into_iter()
            .flat_map(|tuple| {
                names.iter().map(move |name| {
                    let mut next = tuple.clone();
                    next.push((*name).clone());
                    next
                })
            })
            .collect();
    }
    tuples
}

/// The ghost number of a class, from the written particles of its first
/// component tuple (read from the file, never from a name).
pub fn ghost_number(written: &Written, tuple: &[String]) -> usize {
    let g: i64 = tuple.iter().map(|p| written.particles[p].2).sum();
    usize::try_from(g).unwrap_or_else(|_| panic!("ghost number {g} of {tuple:?}"))
}

/// The process of a component tuple and the Wick-sign leg order: a leg of an
/// antiparticle (negative PDG code) is the outgoing particle. Also returns
/// `position[i]`, the class leg of external index `i`.
pub fn process(written: &Written, tuple: &[String]) -> (Process, Vec<usize>, Vec<usize>) {
    written
        .scheme
        .process(tuple)
        .unwrap_or_else(|e| panic!("the process of {tuple:?}: {e}"))
}

/// The generation options of the route (module documentation).
pub fn options(written: &Written, ghost: usize, leg_order: Vec<usize>) -> GenerationOptions {
    options_with(written, ghost, leg_order, true)
}

/// [`options`] with the one-particle-irreducible filter on or off (off: the
/// diagnosis of a class without diagrams, the one-point graphs).
pub fn options_with(
    written: &Written,
    ghost: usize,
    leg_order: Vec<usize>,
    one_particle_irreducible: bool,
) -> GenerationOptions {
    group_graphs::options(
        &written.scheme,
        1,
        1,
        ghost,
        leg_order,
        one_particle_irreducible,
    )
}

/// The diagrams of one component tuple, with the class leg of each external
/// index.
pub fn generate(
    written: &Written,
    model: &Model,
    ghost: usize,
    tuple: &[String],
) -> (Vec<FeynmanDiagram>, Vec<usize>) {
    generate_with(written, model, ghost, tuple, true)
}

/// [`generate`] with the one-particle-irreducible filter on or off.
pub fn generate_with(
    written: &Written,
    model: &Model,
    ghost: usize,
    tuple: &[String],
    one_particle_irreducible: bool,
) -> (Vec<FeynmanDiagram>, Vec<usize>) {
    let (process, leg_order, position) = process(written, tuple);
    let options = options_with(written, ghost, leg_order, one_particle_irreducible);
    assert_eq!(options.grassmann_sign_mode(), GrassmannSignMode::Wick);
    let diagrams = process
        .generate_diagrams(Arc::new(model.clone()), &options)
        .unwrap_or_else(|error| panic!("generation of {tuple:?}: {error}"))
        .diagrams;
    (diagrams, position)
}

fn rustred() -> VakintSettings {
    VakintSettings {
        evaluation_methods: vec!["rustred".into()],
        n_cores: 1,
        ..Default::default()
    }
}

/// The route's settings (the run configuration's `[backend]`): the split guard's limit (the slice's
/// 100000 by default) and the loop-momentum rule (ON for production runs).
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize)]
pub struct RouteSettings {
    pub max_split_gammas: usize,
    pub loop_momentum_rule: bool,
}

pub fn bmhv(route: RouteSettings) -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            max_split_gammas: route.max_split_gammas,
            loop_momentum_rule: route.loop_momentum_rule,
            ..BmhvSchemeSettings::default()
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

fn ufo(name: &str) -> Symbol {
    symbol!(format!("UFO::{name}"))
}

/// The per-loop ratio `m/c` from Vakint's normalisations and the run's settings (as the slice
/// computes it).
pub fn loop_ratio(settings: &VakintSettings) -> Atom {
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
    let epsilon = parse("eps");
    let AtomView::Var(epsilon) = epsilon.as_view() else {
        unreachable!("eps is a symbol")
    };
    let series = (msbar / reference)
        .series(epsilon.get_symbol(), Atom::Zero, 2)
        .expect("the normalisation ratio has a series");
    let mut m = Atom::Zero;
    for (power, coefficient) in series.terms() {
        if power == 0 {
            m = coefficient.clone();
        }
    }
    let c = (&m * parse(&settings.additional_normalization)).expand();
    (m / c).expand()
}

pub fn keys_text(keys: &LaurentKeys) -> BTreeMap<String, String> {
    keys.iter()
        .map(|((r, k), value)| (format!("{r},{k}"), value.to_canonical_string()))
        .collect()
}

/// The slice's canonical form of a key (Idenso's BMHV algebra, dots,
/// canonical dummies).
pub fn canonical(value: &Atom) -> eyre::Result<Atom> {
    let spaces = BmhvSpaces::new(GS.dim, ufo("dh"))?;
    let algebra = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let simplified = SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view())?)?
        .simplify_algebra(&algebra)?
        .to_dots()?
        .canonize()?;
    Ok(cooking.uncook(simplified.expression().as_view()).expand())
}

pub fn canonical_keys(keys: &LaurentKeys) -> eyre::Result<LaurentKeys> {
    let mut out = LaurentKeys::new();
    for (key, value) in keys {
        let value = canonical(value)?;
        if !value.is_zero() {
            out.insert(*key, value);
        }
    }
    Ok(out)
}

/// The keys of a record as the one writer writes them (records version 2):
/// the slice's canonical form, then the port's canonical form of summed
/// labels (`feynkit_renorm::summed_labels::canonical_keys`), `key_form` =
/// `summed_labels::KEY_FORM`; when a form fails, the raw keys with
/// `key_form = "raw"` and the error. Every route that writes forest records
/// (order 1 here, the two-loop slice) writes its keys through this.
pub struct RecordKeys {
    /// The keys written.
    pub keys: LaurentKeys,
    /// `summed_labels::KEY_FORM`, or `"raw"`.
    pub form: &'static str,
    /// Why the canonical forms failed (with `"raw"`).
    pub error: Option<String>,
}

/// [`RecordKeys`] of a graph's raw keys.
pub fn record_keys(raw: &LaurentKeys) -> RecordKeys {
    let canonical = canonical_keys(raw).and_then(|keys| {
        feynkit_renorm::summed_labels::canonical_keys(&keys)
            .map_err(|e| eyre::eyre!("summed labels: {e}"))
    });
    match canonical {
        Ok(keys) => RecordKeys {
            keys,
            form: feynkit_renorm::summed_labels::KEY_FORM,
            error: None,
        },
        Err(error) => RecordKeys {
            keys: raw.clone(),
            form: "raw",
            error: Some(format!("{error:?}")),
        },
    }
}

/// Writes [`RecordKeys`] into a record: `keys`, `key_form` and, when raw,
/// `canonical_error`.
pub fn write_record_keys(record: &mut serde_json::Value, keys: &RecordKeys) {
    record["keys"] = serde_json::json!(keys_text(&keys.keys));
    record["key_form"] = serde_json::json!(keys.form);
    if let Some(e) = &keys.error {
        record["canonical_error"] = serde_json::json!(e);
    }
}

/// The external legs of a converted graph in the order of GammaLoop's
/// external momenta `P(n)`: edge, half-edge, flow, particle and the class
/// leg (0-based) of the FeynKit edge with that id. Refuses (panics with the
/// graph's name) when an edge is not an external edge of the diagram or its
/// particle is not the tuple's particle at that leg.
pub fn legs(
    diagram: &FeynmanDiagram,
    graph: &Graph,
    model: &Model,
    tuple: &[String],
    position: &[usize],
) -> serde_json::Value {
    let external: BTreeMap<usize, usize> = diagram
        .edges()
        .filter_map(|(id, _, edge)| edge.external.as_ref().map(|leg| (id.0, leg.index)))
        .collect();
    let mut seen = BTreeSet::new();
    let out: Vec<serde_json::Value> = graph
        .loop_momentum_basis
        .ext_edges
        .iter()
        .enumerate()
        .map(|(momentum, edge)| {
            let (data, pair) = &graph.underlying[edge];
            let (hedge, flow) = match pair {
                HedgePair::Unpaired { hedge, flow } => (hedge.0, *flow),
                other => panic!(
                    "{}: external momentum {momentum} on a paired edge {other:?}",
                    diagram.name()
                ),
            };
            let id = usize::from(*edge);
            let index = *external.get(&id).unwrap_or_else(|| {
                panic!(
                    "{}: edge {id} is not external in the diagram",
                    diagram.name()
                )
            });
            let leg = position[index];
            let particle = match &data.particle {
                PossibleParticle::Particle(particle)
                | PossibleParticle::MassOverriddenParticle { particle, .. } => model
                    .particle_by_id(*particle)
                    .map(|p| p.name.to_string())
                    .ok(),
                PossibleParticle::JustMass { .. } => None,
            };
            seen.insert(leg);
            serde_json::json!({
                "momentum": momentum,
                "edge": id,
                "hedge": hedge,
                "flow": if flow == Flow::Sink { "sink" } else { "source" },
                "particle": particle,
                "leg": leg,
                "tuple_particle": tuple[leg],
            })
        })
        .collect();
    assert_eq!(seen.len(), tuple.len(), "{}: legs {seen:?}", diagram.name());
    serde_json::Value::Array(out)
}

/// One generated graph of a class: its component tuple, ghost number, index
/// among the tuple's diagrams, the diagram and the class leg of each external
/// index.
pub struct ClassGraph {
    pub tuple: Vec<String>,
    pub ghost: usize,
    pub index: usize,
    pub diagram: FeynmanDiagram,
    pub position: Vec<usize>,
}

/// The graphs of a class in the runner's order (positions), and the fields
/// without a written particle (then no diagram exists).
pub fn class_graphs(
    written: &Written,
    model: &Model,
    fields: &[String],
) -> (Vec<ClassGraph>, Vec<String>) {
    class_graphs_with(written, model, fields, true)
}

/// [`class_graphs`] with the one-particle-irreducible filter on or off.
pub fn class_graphs_with(
    written: &Written,
    model: &Model,
    fields: &[String],
    one_particle_irreducible: bool,
) -> (Vec<ClassGraph>, Vec<String>) {
    let no_particle: Vec<String> = fields
        .iter()
        .filter(|f| !written.particles.values().any(|(g, _, _)| g == *f))
        .cloned()
        .collect();
    let tuples = if no_particle.is_empty() {
        component_tuples(written, fields)
    } else {
        Vec::new()
    };
    let mut graphs = Vec::new();
    for tuple in tuples {
        let ghost = ghost_number(written, &tuple);
        let (diagrams, position) =
            generate_with(written, model, ghost, &tuple, one_particle_irreducible);
        for (index, diagram) in diagrams.into_iter().enumerate() {
            graphs.push(ClassGraph {
                tuple: tuple.clone(),
                ghost,
                index,
                diagram,
                position: position.clone(),
            });
        }
    }
    (graphs, no_particle)
}

/// The runner's `graphs.json` of a class.
pub fn listing(
    written: &Written,
    model: &Model,
    fields: &[String],
    graphs: &[ClassGraph],
    no_particle: &[String],
    generation_seconds: f64,
) -> serde_json::Value {
    let name = fields.join(" ");
    let mut keys = BTreeSet::new();
    let list: Vec<serde_json::Value> = graphs
        .iter()
        .enumerate()
        .map(|(p, g)| {
            let key = multiplet_key(written, model, &g.diagram, &g.position);
            keys.insert(key.clone());
            serde_json::json!({"position": p, "particles": g.tuple, "ghost": g.ghost,
                               "index": g.index, "name": g.diagram.name(), "multiplet_key": key})
        })
        .collect();
    serde_json::json!({
        "class": name, "fields": fields, "graphs": list,
        "multiplet_graphs": keys.len(),
        "fields_without_particle": no_particle,
        "generation_seconds": generation_seconds,
        "grassmann_sign_mode": "Wick",
    })
}

/// The forest evaluation of one graph and its record (the runner's record,
/// field for field).
#[allow(clippy::too_many_arguments)]
pub fn evaluate_graph(
    written: &Written,
    model: &Model,
    settings: &UVgenerationSettings,
    route: RouteSettings,
    ratio: &str,
    fields: &[String],
    position: usize,
    g: &ClassGraph,
) -> eyre::Result<serde_json::Value> {
    let name = fields.join(" ");
    let t_convert = Instant::now();
    let mut graph = g
        .diagram
        .to_gamma_loop_graph(None, true)
        .map_err(|e| eyre::eyre!("{name} graph {position}: the diagram does not convert: {e}"))?;
    let convert_seconds = t_convert.elapsed().as_secs_f64();
    let mut rules: Vec<String> = Vec::new();
    for (_, _, vertex) in graph.underlying.iter_nodes() {
        let id = vertex
            .vertex_rule
            .ok_or_else(|| eyre::eyre!("{name} graph {position}: a vertex without a rule"))?;
        rules.push(
            model
                .vertex_rule_by_id(id)
                .map_err(|e| eyre::eyre!("{e}"))?
                .name
                .clone(),
        );
    }
    rules.sort();
    // No loop graph holds a vertex of deltaS<L>, Sq<L> or bd_* (by name), and at order 1 no vertex
    // of loop order >= 1 at all
    for rule in &rules {
        let entry = &written.vertices[rule].0;
        if entry.starts_with("deltaS")
            || entry.starts_with("Sq")
            || entry.starts_with("bd_")
            || written.rules[rule] != 0
        {
            return Err(eyre::eyre!(
                "{name} graph {position}: vertex {rule} of entry {entry}"
            ));
        }
    }
    // the loop count of the record, read from the graph (the reader divides each record by its
    // own N_L); at order 1 anything but one loop is refused
    let loops = graph
        .underlying
        .cyclotomatic_number(&graph.underlying.full_filter());
    if loops != 1 {
        return Err(eyre::eyre!(
            "{name} graph {position}: {loops} loops at order 1"
        ));
    }
    let legs = legs(&g.diagram, &graph, model, &g.tuple, &g.position);
    let t_forest = Instant::now();
    let result = evaluate_forest_with_depth(
        &mut graph,
        model,
        settings,
        &ForestRequest {
            records: RecordLevel::Elements,
        },
        0,
    );
    let forest_seconds = t_forest.elapsed().as_secs_f64();
    let mut record = serde_json::json!({
        "class": name,
        "fields": fields,
        "particles": g.tuple,
        "ghost_number": g.ghost,
        "loops": loops,
        "order": 1,
        "index": g.index,
        "position": position,
        "scheme": "bmhv",
        "loop_momentum_rule": route.loop_momentum_rule,
        "max_split_gammas": route.max_split_gammas,
        "grassmann_sign_mode": "Wick",
        "loop_ratio": ratio,
        "name": g.diagram.name(),
        "vertex_rules": rules,
        "legs": legs,
        "convert_seconds": convert_seconds,
        "forest_seconds": forest_seconds,
    });
    match result {
        Ok(evaluation) => {
            let t_canonical = Instant::now();
            // records version 2: the one key writer
            let keys = record_keys(&evaluation.keys);
            record["canonical_seconds"] = serde_json::json!(t_canonical.elapsed().as_secs_f64());
            record["raw_keys"] = serde_json::json!(keys_text(&evaluation.keys));
            write_record_keys(&mut record, &keys);
            let flags = &evaluation.checks;
            record["engine_checks"] = serde_json::json!({
                "auxiliary_mass": flags.auxiliary_mass,
                "logarithm": flags.logarithm,
                "master_constant": flags.master_constant,
                "float": flags.float,
                "clean": flags.is_clean(),
                "canonical_fallbacks": evaluation.stats.canonical_fallbacks,
            });
            record["engine_c12"] = serde_json::json!({
                "tagged_ordinary": evaluation.c12.tagged_ordinary,
                "hatted_ordinary_children": evaluation.c12.hatted_ordinary_children,
                "clean": evaluation.c12.is_clean(),
            });
            record["status"] = serde_json::json!("ok");
        }
        Err(error) => {
            record["keys"] = serde_json::json!({});
            record["status"] = serde_json::json!("refused");
            record["error"] = serde_json::json!(format!("{error:?}"));
        }
    }
    Ok(record)
}

#[cfg(test)]
mod tests {
    use super::*;

    // the one key writer writes records version 2 (verification 4, m4: the slice's
    // two-loop route writes its keys through it too)
    #[test]
    fn the_key_writer_writes_records_version_2() {
        crate::initialisation::test_initialise().unwrap();
        let x = Atom::var(symbol!("x"));
        let square = Atom::num((3, 7)) * &x * &x;
        let raw: LaurentKeys = [((0, 1), square.clone()), ((1, 2), Atom::num(-1) * &x)].into_iter().collect();
        let written = record_keys(&raw);
        assert_eq!(written.form, feynkit_renorm::summed_labels::KEY_FORM);
        assert!(written.error.is_none());
        let mut record = serde_json::json!({});
        write_record_keys(&mut record, &written);
        assert_eq!(record["key_form"], feynkit_renorm::summed_labels::KEY_FORM);
        let keys = record["keys"].as_object().unwrap();
        assert_eq!(keys.len(), 2);
        for (key, value) in [("0,1", square), ("1,2", Atom::num(-1) * &x)] {
            let text = keys[key].as_str().unwrap();
            let read = Atom::parse(text, "gammalooprs", Default::default()).unwrap();
            assert!((read - value).expand().is_zero(), "{key}: {text}");
        }
        assert!(record.get("canonical_error").is_none());
    }
}
