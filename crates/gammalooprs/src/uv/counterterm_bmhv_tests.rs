//! The BMHV counterterm certificate and its key kind.
//!
//! What the certificate must separate: slots of the full, the barred and the
//! hatted space; vertex roles; compute parameters; a massive and a massless
//! boundary; the two orientations of a closed fermion loop with `gamma5`. What it must identify: relabelled internal lines and
//! vertices, and one child under parents with different global prefactors
//! and projectors. Its model part is the sub-model of the lines and vertex
//! rules it uses, so the next loop order's model, which adds counterterm
//! vertices, keeps every key. Its portable bytes are the same in every
//! process of the test binary.

use eyre::{Result, eyre};
use idenso::{dirac::AGS, representations::Bispinor};
use linnet::half_edge::{
    NodeIndex,
    involution::{EdgeIndex, HedgePair},
};
use sha2::{Digest, Sha256};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, Symbol},
    function, symbol,
};

use super::{CountertermCache, KIND_BMHV_CHILD, KeyKind};
use crate::{
    graph::{Autogen, Graph, parse::IntoFinalizedRuntimeGraph},
    initialisation::test_initialise,
    model::Model,
    numerator::aind::Aind,
    utils::{GS, load_generic_model},
    uv::{
        counterterm_identity::{
            BmhvCertificate, CountertermIdentity,
            tests::{bubble, support},
        },
        delta_store,
    },
};

/// The hatted dimension of these tests (the scheme's own symbol is a setting
/// of a later change; the certificate keeps any dimension as written).
fn hatted() -> Atom {
    Atom::var(symbol!("uv_bmhv_certificate_test_dh"))
}

fn full() -> BmhvCertificate {
    BmhvCertificate::new(GS.dim)
}

/// The vertex of the external line `edge`.
fn vertex_of(graph: &Graph, edge: usize) -> NodeIndex {
    graph
        .iter_edges()
        .find_map(|(pair, id, _)| match pair {
            HedgePair::Unpaired { hedge, .. } if usize::from(id) == edge => {
                Some(graph.underlying.node_id(hedge))
            }
            _ => None,
        })
        .expect("an external line")
}

/// Ports on the two external lines `e`: `Q(e, port) Q(e, dummy) * 2` at the
/// first vertex and `* 3` at the second, the dummy index contracted between
/// them. The space of the first port and of the dummy pair are chosen; the
/// second port is in the full space.
fn decorate_spaces(
    graph: &mut Graph,
    external: [usize; 2],
    dummy: usize,
    port_space: Atom,
    dummy_space: Atom,
) -> [Aind; 2] {
    let mut ports = Vec::new();
    for (position, edge) in external.into_iter().enumerate() {
        let vertex = vertex_of(graph, edge);
        let hedge = graph
            .iter_edges()
            .find_map(|(pair, id, _)| match pair {
                HedgePair::Unpaired { hedge, .. } if usize::from(id) == edge => Some(hedge),
                _ => None,
            })
            .unwrap();
        let port = Aind::Hedge(hedge.0 as u16, 1);
        let port_space = if position == 0 {
            port_space.clone()
        } else {
            Atom::var(GS.dim)
        };
        let vector = |space: Atom, index: Aind| {
            function!(
                GS.emr_mom,
                edge as i64,
                Minkowski {}.to_symbolic([space, Atom::from(index)])
            )
        };
        graph.underlying[vertex].num = Autogen::explicit(
            vector(port_space, port)
                * vector(dummy_space.clone(), Aind::Dummy(dummy))
                * (position as i64 + 2),
        );
        ports.push(port);
    }
    [ports[0], ports[1]]
}

fn child(
    graph: &Graph,
    model: &Model,
    certificate: &BmhvCertificate,
) -> Result<CountertermIdentity> {
    CountertermIdentity::for_bmhv_child(graph, &support(graph), model, certificate)
}

/// The open two-port tensor of the identity tests on the external line
/// `edge`.
fn tensor(edge: usize, ports: [Aind; 2]) -> Atom {
    let mink = Minkowski {}.new_rep(GS.dim);
    let q = function!(GS.emr_mom, edge as i64, mink.to_symbolic([]));
    function!(
        GS.emr_mom,
        edge as i64,
        mink.to_symbolic([Atom::from(ports[0])])
    ) * function!(
        GS.emr_mom,
        edge as i64,
        mink.to_symbolic([Atom::from(ports[1])])
    ) * function!(Symbol::LOG, function!(SPENSO_TAG.dot, &q, &q))
        / Atom::var(GS.dim_epsilon)
}

#[test]
fn bmhv_child_keeps_full_barred_and_hatted_slots_apart() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let d = || Atom::var(GS.dim);
    let mut keys = Vec::new();
    // (space of one port, space of one contracted index)
    for (port, dummy) in [
        (d(), d()),
        (d(), Atom::num(4)),
        (d(), hatted()),
        (Atom::num(4), d()),
        (hatted(), d()),
    ] {
        let mut graph = bubble(&model, false)?;
        let ports = decorate_spaces(&mut graph, [2, 3], 400, port, dummy);
        let identity = child(&graph, &model, &full())?;
        // The open tensor still restores through the ports of each space.
        let value = tensor(2, ports);
        assert_eq!(
            identity.restore_delta(&identity.canonicalize_delta(&value)?)?,
            value
        );
        keys.push(identity.key);
    }
    for (i, first) in keys.iter().enumerate() {
        for second in &keys[i + 1..] {
            assert_ne!(
                first, second,
                "one slot in another space must change the key"
            );
        }
    }
    Ok(())
}

#[test]
fn bmhv_child_separates_vertex_roles_and_follows_relabelling() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut first = bubble(&model, false)?;
    let mut second = bubble(&model, true)?;
    decorate_spaces(
        &mut first,
        [2, 3],
        400,
        Atom::var(GS.dim),
        Atom::var(GS.dim),
    );
    decorate_spaces(
        &mut second,
        [0, 1],
        900,
        Atom::var(GS.dim),
        Atom::var(GS.dim),
    );
    // The vertex with the factor 2 in each labelling, and the other one.
    let (a, b) = (vertex_of(&first, 2), vertex_of(&first, 3));
    let (a2, b2) = (vertex_of(&second, 0), vertex_of(&second, 1));
    let keys = [
        full(),
        full().with_role(a, "tree"),
        full().with_role(a, "breaking"),
        full().with_role(b, "tree"),
        full().with_role(a, "tree").with_role(b, "tree"),
    ]
    .iter()
    .map(|certificate| Ok(child(&first, &model, certificate)?.key))
    .collect::<Result<Vec<_>>>()?;
    for (i, key) in keys.iter().enumerate() {
        for other in &keys[i + 1..] {
            assert_ne!(key, other, "a vertex role belongs to the key");
        }
    }
    assert_eq!(
        keys[1],
        child(&second, &model, &full().with_role(a2, "tree"))?.key
    );
    assert_eq!(
        keys[4],
        child(
            &second,
            &model,
            &full().with_role(a2, "tree").with_role(b2, "tree")
        )?
        .key
    );
    Ok(())
}

#[test]
fn bmhv_child_separates_compute_parameters_in_any_order() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut first = bubble(&model, false)?;
    let mut second = bubble(&model, true)?;
    decorate_spaces(&mut first, [2, 3], 400, Atom::var(GS.dim), Atom::num(4));
    decorate_spaces(&mut second, [0, 1], 900, Atom::var(GS.dim), Atom::num(4));
    let both = |target: &str, window: &str| {
        full()
            .with_compute_parameter("target", target)
            .with_compute_parameter("window", window)
    };
    let keys = [full(), both("2", "1"), both("3", "1"), both("2", "0")]
        .iter()
        .map(|certificate| Ok(child(&first, &model, certificate)?.key))
        .collect::<Result<Vec<_>>>()?;
    for (i, key) in keys.iter().enumerate() {
        for other in &keys[i + 1..] {
            assert_ne!(key, other, "each compute parameter belongs to the key");
        }
    }
    let reordered = full()
        .with_compute_parameter("window", "1")
        .with_compute_parameter("target", "2");
    assert_eq!(
        child(&second, &model, &reordered)?.key,
        keys[1],
        "the order in which parameters are given is not in the key"
    );
    // A name and a value are kept apart from their neighbours.
    assert_ne!(
        child(&first, &model, &full().with_compute_parameter("a", "b c=d"))?.key,
        child(
            &first,
            &model,
            &full()
                .with_compute_parameter("a", "b")
                .with_compute_parameter("c", "d")
        )?
        .key
    );
    Ok(())
}

/// The spinney classification reads whether a boundary line is massive (a
/// mass override included), while the key has no boundary mass: the key
/// keeps that one bit.
#[test]
fn bmhv_child_separates_a_massive_from_a_massless_boundary() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let massless = bubble(&model, false)?;
    let mut massive = massless.clone();
    for edge in [2, 3] {
        let data = &mut massive.underlying[EdgeIndex::from(edge)];
        data.particle = data
            .particle
            .clone()
            .override_mass(Some(Atom::var(symbol!("uv_bmhv_boundary_mass"))));
    }
    let mut other_mass = massless.clone();
    for edge in [2, 3] {
        let data = &mut other_mass.underlying[EdgeIndex::from(edge)];
        data.particle = data
            .particle
            .clone()
            .override_mass(Some(Atom::var(symbol!("uv_bmhv_other_boundary_mass"))));
    }
    let key = |graph: &Graph| Ok::<_, eyre::Report>(child(graph, &model, &full())?.key);
    assert_ne!(key(&massless)?, key(&massive)?);
    assert_eq!(
        key(&massive)?,
        key(&other_mass)?,
        "only whether a boundary line is massive"
    );
    Ok(())
}

/// A closed top loop with three photon legs; the first vertex carries
/// `gamma5`, the others the factors 2 and 3, so no symmetry maps the loop
/// onto its reverse. `names` and `ids` relabel vertices and lines.
fn chiral_triangle(
    model: &Model,
    reversed: bool,
    names: [&str; 3],
    ids: [usize; 6],
) -> Result<Graph> {
    let mut lines = (0..3)
        .map(|i| {
            format!(
                "e -> {}:{i} [id={} particle=\"a\" dod=-2 sink=\"{{ufo_order:2}}\"];",
                names[i], ids[i]
            )
        })
        .collect::<Vec<_>>();
    for i in 0..3 {
        let (from, to) = if reversed {
            (names[(i + 1) % 3], names[i])
        } else {
            (names[i], names[(i + 1) % 3])
        };
        let lmb = if i == 2 { " lmb_id=0" } else { "" };
        lines.push(format!(
            "{from} -> {to} [id={} particle=\"t\" dod=-1{lmb} source=\"{{ufo_order:0}}\" sink=\"{{ufo_order:1}}\"];",
            ids[3 + i]
        ));
    }
    if ids[0] != 0 {
        lines.reverse();
    }
    let dot = format!(
        "digraph G {{ graph [projector=1]; node [num=1]; edge [num=1]; e [style=invis]; {} }}",
        lines.join(" ")
    );
    let mut graph: Graph = dot.as_str().into_finalized_runtime_graph(model)?;
    let bis = Bispinor {}.new_rep(4);
    for (name, factor) in names.into_iter().zip([0, 2, 3]) {
        let vertex = graph
            .underlying
            .iter_nodes()
            .find_map(|(vertex, _, data)| (data.name.value == name).then_some(vertex))
            .ok_or_else(|| eyre!("no vertex {name}"))?;
        let owner = usize::from(vertex) as u16;
        graph.underlying[vertex].num = Autogen::explicit(if factor == 0 {
            function!(
                AGS.gamma5,
                bis.to_symbolic([Atom::from(Aind::Vertex(owner, 0))]),
                bis.to_symbolic([Atom::from(Aind::Vertex(owner, 1))])
            )
        } else {
            Atom::num(factor)
        });
    }
    Ok(graph)
}

#[test]
fn bmhv_child_keeps_the_orientation_of_a_loop_with_gamma5() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    let names = ["A1", "A2", "A3"];
    let ids = [0, 1, 2, 3, 4, 5];
    let forward = child(
        &chiral_triangle(&model, false, names, ids)?,
        &model,
        &full(),
    )?;
    let reversed = child(&chiral_triangle(&model, true, names, ids)?, &model, &full())?;
    assert_ne!(
        forward.key, reversed.key,
        "a chiral loop is not its reverse"
    );
    let relabelled = child(
        &chiral_triangle(&model, false, ["C", "A", "B"], [5, 3, 4, 2, 0, 1])?,
        &model,
        &full(),
    )?;
    assert_eq!(forward.key, relabelled.key, "relabelling keeps the key");
    Ok(())
}

#[test]
fn bmhv_child_is_independent_of_the_parent_prefactor_and_projector() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut first = bubble(&model, false)?;
    let mut second = bubble(&model, true)?;
    let first_ports = decorate_spaces(&mut first, [2, 3], 400, Atom::var(GS.dim), Atom::num(4));
    let second_ports = decorate_spaces(&mut second, [0, 1], 900, Atom::var(GS.dim), Atom::num(4));
    // The two parents already differ in their projectors (7 and 19).
    second.global_prefactor.num = Atom::num(5) * Atom::var(symbol!("uv_bmhv_parent_factor"));
    let one = child(&first, &model, &full())?;
    let other = child(&second, &model, &full())?;
    assert_eq!(one.key, other.key);
    let stored = one.canonicalize_delta(&tensor(2, first_ports))?;
    assert_eq!(other.restore_delta(&stored)?, tensor(0, second_ports));
    // The portable certificate of today includes the parent's prefactor and
    // projector; a root includes its own, which is all that tells it from a
    // child.
    let insertion =
        |graph: &Graph| CountertermIdentity::for_insertion(graph, &support(graph), &model);
    assert_ne!(insertion(&first)?.key, insertion(&second)?.key);
    assert_ne!(one.key, insertion(&first)?.key);
    let root =
        |graph: &Graph| CountertermIdentity::for_bmhv_root(graph, &support(graph), &model, &full());
    assert_ne!(root(&first)?.key, root(&second)?.key);
    assert_ne!(root(&first)?.key, one.key);
    Ok(())
}

/// The built-in model `name` with `edit` applied to its JSON form.
fn edited(name: &str, edit: impl FnOnce(&mut serde_json::Value)) -> Result<Model> {
    let mut json: serde_json::Value = serde_json::from_str(
        &load_generic_model(name)
            .to_json()
            .map_err(|error| eyre!("{error}"))?,
    )?;
    edit(&mut json);
    Model::from_json(&json.to_string()).map_err(|error| eyre!("{error}"))
}

fn edited_sm(edit: impl FnOnce(&mut serde_json::Value)) -> Result<Model> {
    edited("sm", edit)
}

#[test]
fn bmhv_child_refuses_a_self_conjugate_fermion_line() -> Result<()> {
    test_initialise()?;
    // A spin-1/2 particle that is its own antiparticle: the certificate
    // would drop the orientation of its lines.
    let model = edited("scalars", |json| {
        let mut chi = json["particles"][1].clone();
        for (field, value) in [
            ("name", "chi"),
            ("antiname", "chi"),
            ("texname", "chi"),
            ("antitexname", "chi"),
        ] {
            chi[field] = value.into();
        }
        chi["pdg_code"] = 9_000_101.into();
        chi["spin"] = 2.into();
        chi["propagator"] = serde_json::Value::Null;
        json["particles"].as_array_mut().unwrap().push(chi);
    })?;
    let graph: Graph = "digraph G { graph [projector=1]; node [num=1]; edge [particle=\"chi\" num=1]; \
        e [style=invis]; e -> A:0 [id=2 sink=\"{ufo_order:0}\"]; B:1 -> e [id=3 source=\"{ufo_order:0}\"]; \
        A -> B [id=0 source=\"{ufo_order:1}\" sink=\"{ufo_order:1}\"]; \
        A -> B [id=1 lmb_id=0 source=\"{ufo_order:2}\" sink=\"{ufo_order:2}\"]; }"
        .into_finalized_runtime_graph(&model)?;
    let refusal = child(&graph, &model, &full()).err().expect("a refusal");
    assert!(
        refusal.to_string().contains("self-conjugate fermion"),
        "{refusal}"
    );
    Ok(())
}

fn named<'a>(
    json: &'a mut serde_json::Value,
    table: &str,
    name: &str,
) -> &'a mut serde_json::Value {
    json[table]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|record| record["name"] == name)
        .unwrap()
}

#[test]
fn bmhv_sub_model_is_shared_by_two_orders_and_follows_rules_and_couplings() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("sm");
    // The triangle's vertices as the photon-top rule `V_134` (coupling `GC_2`).
    let mut graph = chiral_triangle(&model, false, ["A1", "A2", "A3"], [0, 1, 2, 3, 4, 5])?;
    let rule = model
        .vertex_rule_id("V_134")
        .map_err(|error| eyre!("{error}"))?;
    let vertices = graph
        .underlying
        .iter_nodes()
        .map(|(vertex, _, _)| vertex)
        .collect::<Vec<_>>();
    for vertex in vertices {
        graph.underlying[vertex].vertex_rule = Some(rule);
    }
    // The next order: a counterterm vertex with the same lines, its own
    // coupling and parameter, appended as a model writer appends them.
    let next_order = edited_sm(|json| {
        json["parameters"]
            .as_array_mut()
            .unwrap()
            .push(serde_json::json!({
                "name": "dZ_ct", "lhablock": null, "lhacode": null, "nature": "internal",
                "parameter_type": "real", "value": [0.0, 0.0], "expression": "0"
            }));
        let mut coupling = named(json, "couplings", "GC_2").clone();
        coupling["name"] = "GC_ct".into();
        coupling["expression"] = "dZ_ct*ee".into();
        json["couplings"].as_array_mut().unwrap().push(coupling);
        let mut vertex = named(json, "vertex_rules", "V_134").clone();
        vertex["name"] = "V_ct".into();
        vertex["couplings"] = serde_json::json!([["GC_ct"]]);
        json["vertex_rules"].as_array_mut().unwrap().push(vertex);
    })?;
    let other_rule = edited_sm(|json| {
        named(json, "vertex_rules", "V_134")["lorentz_structures"] = serde_json::json!(["FFV2"]);
    })?;
    let other_coupling = edited_sm(|json| {
        let coupling = named(json, "couplings", "GC_2");
        coupling["value"] = serde_json::json!([0.0, 0.5]);
    })?;
    let unused_coupling = edited_sm(|json| {
        let coupling = named(json, "couplings", "GC_11");
        coupling["value"] = serde_json::json!([0.0, 0.5]);
    })?;
    let key = |model: &Model| child(&graph, model, &full()).map(|identity| identity.key);
    let base = key(&model)?;
    assert_ne!(next_order.fingerprint(), model.fingerprint());
    assert_eq!(
        key(&next_order)?,
        base,
        "the next order keeps the child's key"
    );
    assert_eq!(key(&unused_coupling)?, base);
    let (base_model, base_bytes) = base.portable_bytes().unwrap();
    for changed in [&other_rule, &other_coupling] {
        let (changed_model, changed_bytes) = key(changed)?.portable_bytes().unwrap();
        assert_eq!(changed_bytes, base_bytes, "the change is in the model only");
        assert_ne!(
            changed_model, base_model,
            "a used rule or coupling belongs to the key"
        );
    }
    assert_ne!(base_model, *model.fingerprint().as_bytes());
    Ok(())
}

/// The BMHV certificates whose portable bytes are compared across processes.
fn portable_samples() -> Result<Vec<(String, String)>> {
    test_initialise()?;
    let scalars = load_generic_model("scalars");
    let sm = load_generic_model("sm");
    let mut bubble_graph = bubble(&scalars, false)?;
    decorate_spaces(&mut bubble_graph, [2, 3], 400, Atom::num(4), hatted());
    let triangle = chiral_triangle(&sm, false, ["A1", "A2", "A3"], [0, 1, 2, 3, 4, 5])?;
    let roles = full().with_role(vertex_of(&triangle, 0), "breaking");
    let samples = [
        ("bubble child", child(&bubble_graph, &scalars, &full())?),
        ("chiral triangle child", child(&triangle, &sm, &roles)?),
        (
            "bubble child with compute parameters",
            child(
                &bubble_graph,
                &scalars,
                &full()
                    .with_compute_parameter("target", "3")
                    .with_compute_parameter("window", "1"),
            )?,
        ),
    ];
    Ok(samples
        .into_iter()
        .map(|(name, identity)| {
            let (model, bytes) = identity.key.portable_bytes().expect("portable colours");
            let mut hash = Sha256::new();
            hash.update(model);
            hash.update(&bytes);
            (name.to_owned(), delta_store::hex(&hash.finalize()))
        })
        .collect())
}

/// Prints the samples; [`bmhv_portable_bytes_are_pinned_and_the_same_in_every_process`]
/// runs it in a second process.
#[test]
fn bmhv_portable_bytes_print() -> Result<()> {
    for (name, sha) in portable_samples()? {
        println!("BMHV_PORTABLE {name}={sha}");
    }
    Ok(())
}

#[test]
fn bmhv_portable_bytes_are_pinned_and_the_same_in_every_process() -> Result<()> {
    let here = portable_samples()?;
    assert_eq!(here, portable_samples()?, "repeated in one process");
    let output = std::process::Command::new(std::env::current_exe()?)
        .args([
            "--exact",
            "uv::counterterm_cache::bmhv_tests::bmhv_portable_bytes_print",
            "--nocapture",
        ])
        .output()?;
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let there = String::from_utf8(output.stdout)?
        .lines()
        .filter_map(|line| line.strip_prefix("BMHV_PORTABLE "))
        .filter_map(|line| line.split_once('='))
        .map(|(name, sha)| (name.to_owned(), sha.to_owned()))
        .collect::<Vec<_>>();
    assert_eq!(here, there, "another process");
    // Produced by this code in two separate runs. A change of the BMHV
    // certificate takes a new version of its store kind and new values here.
    // The root certificate is not pinned: it is never stored.
    const PINNED: [(&str, &str); 3] = [
        (
            "bubble child",
            "a86631682babb02f367e9d59a8c9f475e5e9f7899b2180801d5fcb885ef032c4",
        ),
        (
            "chiral triangle child",
            "1b736b75de5ccbb0841fa8cd60fcfb89fecee3233126ecfdeccbb62604c02f96",
        ),
        (
            "bubble child with compute parameters",
            "2ee2ebdae2efbf29f8b006d8044f73c02fd5e4cb1ba36ca927378748c1c2e285",
        ),
    ];
    assert_eq!(
        here,
        PINNED.map(|(name, sha)| (name.to_owned(), sha.to_owned()))
    );
    Ok(())
}

#[test]
fn bmhv_child_lookup_is_its_own_kind_and_transports_its_value() -> Result<()> {
    test_initialise()?;
    let model = load_generic_model("scalars");
    let mut first = bubble(&model, false)?;
    let mut second = bubble(&model, true)?;
    let first_ports = decorate_spaces(&mut first, [2, 3], 400, Atom::var(GS.dim), Atom::num(4));
    let second_ports = decorate_spaces(&mut second, [0, 1], 900, Atom::var(GS.dim), Atom::num(4));
    let certificate = full().with_role(vertex_of(&first, 2), "tree");
    let other_certificate = full().with_role(vertex_of(&second, 0), "tree");
    let kind = KeyKind::BmhvChildDelta(&certificate);
    assert_eq!(kind.store_kind(), KIND_BMHV_CHILD);
    assert_eq!(KIND_BMHV_CHILD, "bmhv-child-delta/1");
    let cache = CountertermCache::default();
    let lookup = |graph: &Graph, kind: KeyKind, value: Option<Atom>| {
        cache.counterterm_with_kind(
            graph,
            &support(graph),
            &model,
            "settings".to_owned(),
            kind,
            || value.ok_or_else(|| eyre!("computed although the entry exists")),
        )
    };
    let filled = lookup(&first, kind, Some(tensor(2, first_ports)))?;
    assert_eq!(filled, tensor(2, first_ports));
    let hit = lookup(&second, KeyKind::BmhvChildDelta(&other_certificate), None)?;
    assert_eq!(hit, tensor(0, second_ports));
    assert_eq!(cache.stats().misses, 1);
    // The same support under today's key is another entry.
    let marker = Atom::var(symbol!("uv_bmhv_standard_entry"));
    assert_eq!(
        lookup(&first, KeyKind::Standard, Some(marker.clone()))?,
        marker
    );
    assert_eq!(cache.stats().misses, 2);
    Ok(())
}

/// The dispute texts of the BMHV child kind name the kind and its exact
/// comparison; those of the existing kinds read exactly as before.
#[test]
fn dispute_texts_name_the_exact_only_kind() {
    use super::{conflict_text, verify_mismatch_text};
    let key_sha = [0xab; 32];
    let graph_sha = [0xcd; 32];
    let (key, graph) = ("ab".repeat(32), "cd".repeat(32));
    let verify = |kind| {
        verify_mismatch_text(
            kind, &key_sha, &graph_sha, "bubble", "{0,1}", 2, "build-a", "run-a", "x+y", "x",
        )
    };
    let conflict = |kind| conflict_text(kind, &key_sha, "bubble", "{0,1}", 2, "build-a", "run-a");
    let verify_before = format!(
        "DELTA_STORE_VERIFY_MISMATCH key_sha={key} graph_sha={graph} graph=bubble support={{0,1}} loops=2 writer_build=build-a writer_run_id=run-a\nstored(transported): x+y\nfresh: x"
    );
    let conflict_before = format!(
        "DELTA_STORE_DISPUTE key_sha={key} graph=bubble support={{0,1}} loops=2 stored_build=build-a stored_run_id=run-a"
    );
    for kind in [
        KeyKind::Standard,
        KeyKind::RstarChildDelta,
        KeyKind::BareInsertion,
        KeyKind::RenormalizedInsertion,
    ] {
        let kind = kind.store_kind();
        assert_eq!(verify(kind), verify_before, "{kind}");
        assert_eq!(conflict(kind), conflict_before, "{kind}");
    }
    let note = " kind=bmhv-child-delta/1 verify=exact (values equal only up to momentum conservation disagree for this kind)";
    assert_eq!(
        verify(KIND_BMHV_CHILD),
        format!(
            "DELTA_STORE_VERIFY_MISMATCH key_sha={key} graph_sha={graph} graph=bubble support={{0,1}} loops=2 writer_build=build-a writer_run_id=run-a{note}\nstored(transported): x+y\nfresh: x"
        )
    );
    assert_eq!(
        conflict(KIND_BMHV_CHILD),
        format!("{conflict_before}{note}")
    );
}
