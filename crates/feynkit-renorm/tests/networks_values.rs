//! The DOT-only mode on a model with values: the colour sector of the one-family Standard Model (the gluon, its ghost
//! and one quark; rules `S0_G_G_G`, `S0_G_G_G_G`, `S0_G_gh_G_gh_Gbar`, `S0_G_U_Ubar`) with a group `G` = SU(2) or
//! SU(3) and builtin values. Graphs are generated in process (`generate_group`), built
//! (`NetModel::build_graph`), projected (`ClassProjector`). Checks: hand values of the one-loop self-energies; the
//! contraction against `index_model::values::evaluate` (brute force); completeness counts against known dimensions;
//! the three-quartic graph (rows exchanged between two occurrences change the coordinates) on su(2) and su(3); and
//! the planted controls: one spanning element removed (completeness refuses), a chosen element made non-invariant
//! (invariance refuses), a changed value on a class without invariant (the computed zero refuses), `source_slot`
//! off by one and two decorations swapped (the networks change).

use std::collections::BTreeMap;
use std::sync::Arc;

use feynkit_model::Model;
use feynkit_renorm::exact::PrimeField;
use feynkit_renorm::group_graphs::{GroupRequest, Scheme, generate_group};
use feynkit_renorm::index_model::values::{concrete_tables, evaluate};
use feynkit_renorm::index_model::{Head, Label, OpenLabel, Qi};
use feynkit_renorm::networks::build::{GraphNets, NetModel, Plant};
use feynkit_renorm::networks::contract::{Arr, contract};
use feynkit_renorm::networks::dotonly::class_legs;
use feynkit_renorm::networks::project::{ClassProjector, Knobs, null_space_dimension};
use serde_json::{Value, json};

mod sealed_support;

fn fixture() -> Value {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/index_model/sm_colour_sector.json");
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// The tree-level colour sector for the group SU(n). At n = 2 the symmetric tensor `dG` is zero: it is left out, no rule
/// has it.
fn su_model(n: u64) -> String {
    let mut v = fixture();
    let keep_p = ["G", "gh_G", "gh_G~", "U", "U~"];
    let keep_r = ["S0_G_G_G", "S0_G_G_G_G", "S0_G_gh_G_gh_Gbar", "S0_G_U_Ubar"];
    let retain = |list: &mut Value, key: &str, keep: &[&str]| {
        list.as_array_mut()
            .unwrap()
            .retain(|x| keep.contains(&x[key].as_str().unwrap_or("")));
    };
    let retain_keys = |map: &mut Value, keep: &[&str]| {
        map.as_object_mut().unwrap().retain(|k, _| keep.contains(&k.as_str()));
    };
    retain(&mut v["particles"], "name", &keep_p);
    retain(&mut v["vertex_rules"], "name", &keep_r);
    retain(&mut v["propagators"], "particle", &keep_p);
    retain(&mut v["operators"], "name", &["S0"]);
    for op in v["operators"].as_array_mut().unwrap() {
        op["vertex_rules"]
            .as_array_mut()
            .unwrap()
            .retain(|r| keep_r.contains(&r.as_str().unwrap()));
    }
    v["gauge_groups"][0]["n"] = json!(n);
    let h = &mut v["extensions"]["hepkit_renorm"];
    retain_keys(&mut h["operators"], &["S0"]);
    retain_keys(&mut h["reverse_map"]["particles"], &keep_p);
    retain_keys(&mut h["reverse_map"]["vertices"], &keep_r);
    let im = &mut h["index_model"];
    retain_keys(&mut im["particles"], &["G", "gh_G", "U"]);
    retain_keys(&mut im["rules"], &keep_r);
    retain(&mut im["tensors"], "name", &["fG", "TG"]);
    for sp in im["index_spaces"].as_array_mut().unwrap() {
        sp["dim"] = if sp["name"] == "G.A" { json!(n * n - 1) } else { json!(n) };
    }
    for g in im["gradings"].as_array_mut().unwrap() {
        retain_keys(&mut g["charges"], &["U"]);
    }
    im["groups"][0]["n"] = json!(n);
    im["groups"][0]["heads"].as_object_mut().unwrap().remove("dsym");
    im["values"] = json!({format!("su{n}"): {"fG": {"builtin": "structure"}, "TG": {"builtin": "generator_F"}}});
    serde_json::to_string_pretty(&v).unwrap()
}

fn dots(text: &str, fields: &[&str], order: usize) -> Vec<String> {
    let scheme = Scheme::from_text(text).unwrap();
    let model = Arc::new(Model::from_json(text).unwrap());
    let g = generate_group(&model, &scheme, &GroupRequest::fields(order, fields)).unwrap();
    g.graphs.into_iter().map(|g| g.dot).collect()
}

/// A class built in pieces of its graph files gives the bytes of the class built at once; files whose order is not that
/// of their graphs are refused in more than one piece, and nothing is left behind.
#[test]
fn a_class_in_pieces_gives_the_same_bytes() {
    use feynkit_renorm::networks::dotonly::run_class_in_pieces;
    let m = NetModel::from_text(&su_model(3)).unwrap();
    let dir = std::env::temp_dir().join(format!("pieces_{}", std::process::id()));
    let (dots, wrong) = (dir.join("dots"), dir.join("wrong"));
    std::fs::create_dir_all(&dots).unwrap();
    std::fs::create_dir_all(&wrong).unwrap();
    let scheme = Scheme::from_text(&m.text).unwrap();
    let mut g = generate_group(&m.model, &scheme, &GroupRequest::fields(2, &["G", "G"])).unwrap().graphs;
    g.sort_by(|a, b| a.id.cmp(&b.id));
    assert!(g.len() > 4, "{} graphs", g.len());
    for (k, x) in g.iter().enumerate() {
        std::fs::write(dots.join(format!("{}.dot", x.id)), &x.dot).unwrap();
        std::fs::write(wrong.join(format!("{:04}.dot", g.len() - k)), &x.dot).unwrap();
    }
    let run = |from: &std::path::Path, to: &str, piece: usize| {
        let out = dir.join(to);
        let c = run_class_in_pieces(&m, "G_G", from, &out, Some("su3"), piece);
        let read = |n: &str| std::fs::read(out.join("G_G").join(n)).ok();
        (c.line, c.basis_primes, read("networks.jsonl"), read("coordinates.jsonl"), out)
    };
    let whole = run(&dots, "whole", g.len());
    assert!(whole.0.status == "generated" && whole.2.is_some() && whole.3.is_some(), "{:?}", whole.0.refusal);
    for piece in [1, 2, g.len() - 1] {
        let p = run(&dots, &format!("p{piece}"), piece);
        assert_eq!((&p.0, &p.1, &p.2, &p.3), (&whole.0, &whole.1, &whole.2, &whole.3), "pieces of {piece}");
    }
    let sorted = run(&wrong, "sorted", g.len());
    assert_eq!((&sorted.0, &sorted.2, &sorted.3), (&whole.0, &whole.2, &whole.3), "one piece is sorted by its graphs");
    let r = run(&wrong, "refused", 2);
    assert_eq!(r.0.refusal.as_ref().map(|r| r.name.as_str()), Some("file_order"));
    assert_eq!(std::fs::read_dir(r.4.join("G_G")).unwrap().count(), 0, "no partial file");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The networks mode on sealed chunks writes the bytes it writes from the graphs' files, a class without graphs
/// included; a chunk with other bytes refuses its class, another model or class refuses the run.
#[test]
fn sealed_chunks_give_the_bytes_of_the_graph_files() {
    use feynkit_renorm::group_graphs::sha256_hex;
    use feynkit_renorm::group_plan::sealed::{Chunk, Seal, networks};
    use feynkit_renorm::networks::dotonly::{Options, run};
    let m = NetModel::from_text(&su_model(3)).unwrap();
    let dir = std::env::temp_dir().join(format!("sealed_networks_{}", std::process::id()));
    let scheme = Scheme::from_text(&m.text).unwrap();
    let mut g = generate_group(&m.model, &scheme, &GroupRequest::fields(2, &["G", "G"])).unwrap().graphs;
    g.sort_by(|a, b| a.id.cmp(&b.id));
    let files: Vec<sealed_support::File> = g.iter().map(|x| (x.id.clone(), x.dot.clone())).collect();
    for class in ["G_G", "U_Ubar"] {
        std::fs::create_dir_all(dir.join("dots").join(class)).unwrap();
    }
    for (id, text) in &files {
        std::fs::write(dir.join("dots/G_G").join(format!("{id}.dot")), text).unwrap();
    }
    let chunks = files.chunks(3).map(<[_]>::to_vec).collect();
    let classes = [("G_G", "1", 0, chunks), ("U_Ubar", "1", 0, vec![])];
    let (seal, table) = sealed_support::seal_files(&dir, &m.scheme.model_sha256, &classes);
    let seal = Seal::read(&seal, &sha256_hex(seal.as_bytes())).unwrap();
    let table = seal.chunks(&table, &sha256_hex(table.as_bytes())).unwrap();
    let options = |out: &str, classes: &[&str]| Options {
        dots: dir.join("dots"),
        out: dir.join(out),
        classes: classes.iter().map(|c| (*c).to_owned()).collect(),
        concrete_model: Some("su3".into()),
        record_primes: true,
    };
    let bytes = |out: &str| {
        ["class_bases.jsonl", "G_G/networks.jsonl", "G_G/coordinates.jsonl"].map(|f| std::fs::read(dir.join(out).join(f)).ok())
    };
    let tree = dir.join("tree");
    let from_files = run(&m, &options("files", &[])).unwrap();
    assert_eq!(from_files.iter().map(|l| l.status.as_str()).collect::<Vec<_>>(), ["generated", "no_graphs"]);
    assert_eq!(networks(&m, &options("sealed", &[]), &seal, &table, &tree).unwrap(), from_files);
    assert!(bytes("files").iter().all(Option::is_some));
    assert_eq!(bytes("sealed"), bytes("files"));

    let mut other = table.clone();
    other.get_mut("G_G").unwrap()[1].sha256 = "0".repeat(64);
    let l = networks(&m, &options("other", &["G_G"]), &seal, &other, &tree).unwrap();
    let r = l[0].refusal.as_ref().unwrap();
    assert!(r.name == "sealed_chunk" && r.detail.contains("G_G chunk 1"), "{r:?}");
    assert_eq!(bytes("other")[1..], [None, None], "no file of a refused class");
    // a file with the graph of another one, and a chunk of no graph that no table has admitted
    let refused = |out: &str, files: &[sealed_support::File], graphs: usize| {
        let (dir, packed) = (dir.join(out), sealed_support::pack(files));
        std::fs::create_dir_all(dir.join("tree/G_G")).unwrap();
        std::fs::write(dir.join("tree/G_G/L3.tar.zst"), &packed).unwrap();
        let chunk = Chunk { offset: 0, length: packed.len() as u64, graphs, sha256: sha256_hex(&packed) };
        let l = networks(&m, &options(out, &["G_G"]), &seal, &BTreeMap::from([("G_G".to_owned(), vec![chunk])]), &dir.join("tree")).unwrap();
        l[0].refusal.clone().unwrap()
    };
    let r = refused("renamed", &[(files[0].0.clone(), files[1].1.clone())], 1);
    assert!(r.name == "sealed_chunk" && r.detail.contains("another name"), "{r:?}");
    assert_eq!(refused("empty", &[], 0).name, "empty_piece");
    let refusal = |m: &NetModel, class: &str| networks(m, &options("none", &[class]), &seal, &table, &tree).unwrap_err().name;
    assert_eq!(refusal(&m, "gh_G_gh_G~"), "sealed_class");
    assert_eq!(refusal(&NetModel::from_text(&su_model(2)).unwrap(), "G_G"), "sealed_model");
    assert!(!dir.join("none").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

fn build(m: &NetModel, fields: &[&str], order: usize) -> Vec<GraphNets> {
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let class = f.join("_");
    let mut out: Vec<GraphNets> = dots(&m.text, fields, order)
        .iter()
        .map(|d| m.build_graph(&class, &f, d).unwrap())
        .collect();
    out.sort_by(|a, b| a.graph.cmp(&b.graph));
    out
}

fn projector<'a>(m: &'a NetModel, fields: &[&str], graphs: &[GraphNets], n: u64, knobs: Knobs) -> ClassProjector<'a> {
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&f, graphs).unwrap();
    ClassProjector::with_knobs(m, &f.join("_"), &legs, &format!("su{n}"), knobs).unwrap()
}

#[test]
fn one_loop_self_energies_by_hand() {
    for n in [2u64, 3] {
        let m = NetModel::from_text(&su_model(n)).unwrap();
        let gs = build(&m, &["G", "G"], 1);
        let p = projector(&m, &["G", "G"], &gs, n, Knobs::default());
        assert_eq!(p.basis.elements.len(), 1);
        // B_0 = Tr(T^a T^b) = delta^{ab}/2: normalisation (n^2 - 1)/4
        assert_eq!(p.basis.elements[0].normalisation, Qi::real(symbolica::domains::rational::Rational::new((n * n - 1) as i64, 4)));
        let ca = n as i64;
        for g in &gs {
            let rules: Vec<&str> = g.vertices.iter().map(|(_, r, _)| r.as_str()).collect();
            for c in p.coordinates(g).unwrap() {
                let v = &c.coordinates[0].value;
                println!("su({n}) {} {rules:?} labels {:?}: {}", g.graph, c.labels, v);
                if rules.iter().all(|r| *r == "S0_G_U_Ubar") {
                    assert_eq!(*v, Qi::one(), "fermion loop: Tr(T^a T^b) = 1 B_0");
                } else if rules.iter().all(|r| *r == "S0_G_gh_G_gh_Gbar" || *r == "S0_G_G_G") {
                    // f^{acd} f^{bcd} = C_A delta^{ab} = 2 C_A B_0, up to the orientation of the loop
                    assert!(*v == Qi::int(2 * ca) || *v == Qi::int(-2 * ca), "gauge or ghost loop {v}");
                }
            }
        }
    }
}

#[test]
fn contraction_agrees_with_brute_force_evaluation() {
    let m = NetModel::from_text(&su_model(2)).unwrap();
    let field = PrimeField::standard();
    let tables = concrete_tables(m.block(), "su2", &field).unwrap();
    let decl = feynkit_renorm::index_model::canon::Declarations::from_model(m.block());
    let mut checked = 0;
    for fields in [&["G", "G"][..], &["G", "G", "G"][..]] {
        for g in build(&m, fields, 2) {
            for d in &g.decorations {
                let open: Vec<(OpenLabel, String)> = g
                    .legs
                    .iter()
                    .flat_map(|l| {
                        l.slots
                            .iter()
                            .enumerate()
                            .map(move |(s, x)| (OpenLabel { leg: l.leg, slot: s as u32 }, x.space.clone()))
                    })
                    .collect();
                let brute = evaluate(&tables, &decl, &d.canonical.to_explicit(), &open).unwrap();
                // ours: the sum over terms of coefficient x contraction
                let labels: Vec<Label> = open.iter().map(|(o, _)| Label::Open(*o)).collect();
                let mut ours = Arr::zeros(&brute.shape);
                for t in &d.canonical.terms {
                    let factors = t
                        .factors
                        .iter()
                        .map(|f| {
                            let arr = match &f.head {
                                Head::Tensor(name) => {
                                    let x = &tables.plus[name];
                                    Arr { dims: x.shape.clone(), data: x.data.clone() }
                                }
                                Head::Delta(s) => {
                                    let n = tables.dims[s];
                                    let mut a = Arr::zeros(&[n, n]);
                                    (0..n).for_each(|k| a.data[k * n + k] = 1);
                                    a
                                }
                            };
                            (arr, f.args.clone())
                        })
                        .collect();
                    let c = contract(&field, factors, &labels).unwrap();
                    let coef = feynkit_renorm::index_model::values::qi_image(&field, &t.coef, false).unwrap();
                    let coef = field.mul(coef, t.dims.number % field.p());
                    for (x, y) in ours.data.iter_mut().zip(&c.data) {
                        *x = field.add(*x, field.mul(coef, *y));
                    }
                }
                assert_eq!(ours.data, brute.data, "graph {} labels {:?}", g.graph, d.labels);
                checked += 1;
            }
        }
    }
    println!("contraction = brute force on {checked} decorations (su(2), G G and G G G at two loops)");
    assert!(checked > 50);
}

#[test]
fn completeness_counts() {
    // dimension of the invariant tensors: SU(2) A^2 1, A^3 1, A^4 3; SU(3) A^2 1, A^3 2, A^4 8
    let field = PrimeField::standard();
    for (n, k, want) in [(2u32, 2usize, 1usize), (2, 3, 1), (2, 4, 3), (3, 2, 1), (3, 3, 2), (3, 4, 8)] {
        let f = feynkit_renorm::groups::GaugeFactor::new("G", &format!("SU({n})"), "g").unwrap();
        let reps = vec![feynkit_renorm::groups::Rep::Adjoint; k];
        let w = null_space_dimension(&f, &reps, &field).unwrap();
        assert_eq!(w, want, "SU({n}) A^{k}");
        if n.pow(2 * k as u32) <= 9 * 512 {
            assert_eq!(f.invariant_tensors(&reps, &field).unwrap().len(), want, "invariant_tensors SU({n}) A^{k}");
        }
    }
    // F Fbar A A: SU(2) 2, SU(3) 3
    use feynkit_renorm::groups::Rep::{Adjoint, Antifundamental, Fundamental};
    for (n, want) in [(2, 2), (3, 3)] {
        let f = feynkit_renorm::groups::GaugeFactor::new("G", &format!("SU({n})"), "g").unwrap();
        let reps = vec![Fundamental, Antifundamental, Adjoint, Adjoint];
        assert_eq!(null_space_dimension(&f, &reps, &field).unwrap(), want);
        assert_eq!(f.invariant_tensors(&reps, &field).unwrap().len(), want);
    }
    // the class bases of the model agree (rank = null space = character count), G G G G
    for (n, want) in [(2u64, 3usize), (3, 8)] {
        let m = NetModel::from_text(&su_model(n)).unwrap();
        let gs = build(&m, &["G", "G", "G", "G"], 2);
        let p = projector(&m, &["G", "G", "G", "G"], &gs, n, Knobs::default());
        let g = &p.basis.groups[0];
        assert_eq!((g.rank, g.null_space_dimension, g.invariant_count), (want, want, want));
        println!("su({n}) G G G G: spanning {}, chosen {:?}", g.spanning, g.chosen);
    }
}

/// The graphs whose vertices are three `S0_G_G_G_G`.
fn three_quartic(gs: &[GraphNets]) -> Vec<&GraphNets> {
    gs.iter()
        .filter(|g| g.vertices.len() == 3 && g.vertices.iter().all(|(_, r, _)| r == "S0_G_G_G_G"))
        .collect()
}

#[test]
fn three_quartic_graph_rows_exchanged_change_the_coordinates() {
    for n in [2u64, 3] {
        let m = NetModel::from_text(&su_model(n)).unwrap();
        let gs = build(&m, &["G", "G", "G", "G"], 2);
        let p = projector(&m, &["G", "G", "G", "G"], &gs, n, Knobs::default());
        let tq = three_quartic(&gs);
        assert!(!tq.is_empty(), "no three-quartic graph");
        let mut witnesses = 0;
        for g in &tq {
            let lines = p.coordinates(g).unwrap();
            let by: BTreeMap<Vec<(u64, i64)>, Vec<Qi>> = lines
                .iter()
                .map(|l| (l.labels.clone(), l.coordinates.iter().map(|c| c.value.clone()).collect()))
                .collect();
            // exchange the rows of two occurrences: (v: r1, w: r2) against (v: r2, w: r1), the third fixed
            for (labels, c) in &by {
                if labels.len() != 3 {
                    continue;
                }
                let (a, b) = (labels[0], labels[1]);
                if m.labels.as_ref().unwrap().rule_of(a.0 as i64) != m.labels.as_ref().unwrap().rule_of(b.0 as i64) {
                    continue;
                }
                // the row ids of one rule: swap the ids between the two vertices
                let mut other: Vec<(u64, i64)> = vec![(b.0, a.1), (a.0, b.1), labels[2]];
                other.sort();
                if other == *labels {
                    continue;
                }
                if let Some(d) = by.get(&other)
                    && d != c
                {
                    witnesses += 1;
                }
            }
            println!("su({n}) {}: {} decorations", g.graph, lines.len());
        }
        println!("su({n}): {witnesses} exchanges of rows between two occurrences change the coordinates");
        assert!(witnesses > 0);
    }
}

#[test]
fn planted_controls_fire() {
    let n = 2;
    let text = su_model(n);
    let m = NetModel::from_text(&text).unwrap();
    let gs = build(&m, &["G", "G", "G", "G"], 2);
    let fields: Vec<String> = ["G", "G", "G", "G"].iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&fields, &gs).unwrap();
    // one invariant removed from the basis: the completeness test refuses
    let e = ClassProjector::with_knobs(&m, "G_G_G_G", &legs, "su2", Knobs { drop_chosen: Some((0, 2)), ..Knobs::default() })
        .err()
        .expect("refused");
    println!("one invariant removed: {e}");
    assert_eq!(e.name, "basis_incomplete");
    // a chosen element made non-invariant: refused
    let e = ClassProjector::with_knobs(&m, "G_G_G_G", &legs, "su2", Knobs { perturb_chosen: Some((0, 1)), ..Knobs::default() })
        .err()
        .expect("refused");
    println!("a non-invariant element: {e}");
    assert_eq!(e.name, "basis_not_invariant");
    // rung Z's mechanism: class G (one adjoint leg, no invariant): every network a computed zero; a changed value
    // breaks it
    let ga = build(&m, &["G"], 2);
    assert!(!ga.is_empty());
    let la = class_legs(&["G".to_owned()], &ga).unwrap();
    let pa = ClassProjector::new(&m, "G", &la, "su2").unwrap();
    assert!(pa.basis.elements.is_empty());
    let mut zeros = 0;
    for g in &ga {
        for c in pa.coordinates(g).unwrap() {
            assert!(c.zero && c.coordinates.is_empty());
            zeros += 1;
        }
    }
    println!("class G: {} graphs, {zeros} decorations, every one a computed zero", ga.len());
    let structural = ga.iter().flat_map(|g| &g.decorations).filter(|d| d.canonical.is_zero()).count();
    println!("class G: {structural} of {zeros} decorations are already structural zeros of the canonical form");
    let mut broken = 0;
    for t in ["fG", "TG"] {
        let pz = ClassProjector::with_knobs(&m, "G", &la, "su2", Knobs { perturb_table: Some(t.into()), ..Knobs::default() })
            .unwrap();
        let b = ga.iter().filter(|g| pz.coordinates(g).is_err()).count();
        println!("class G with {t}'s first entry changed: {b} of {} graphs refused (residual)", ga.len());
        broken += b;
    }
    assert!(broken > 0);
    // source_slot off by one: the networks change (or the graph is refused)
    let mut mp = NetModel::from_text(&text).unwrap();
    mp.plant = Plant::SourceSlotOffByOne;
    let dts = dots(&text, &["G", "G", "G", "G"], 2);
    let mut changed = 0;
    for d in &dts {
        let a = m.build_graph("G_G_G_G", &fields, d).unwrap();
        match mp.build_graph("G_G_G_G", &fields, d) {
            Err(_) => changed += 1,
            Ok(b) => {
                let sa: Vec<String> = a.decorations.iter().map(|x| x.canonical.sha256()).collect();
                let sb: Vec<String> = b.decorations.iter().map(|x| x.canonical.sha256()).collect();
                if sa != sb {
                    changed += 1;
                }
            }
        }
    }
    println!("source_slot off by one: {changed} of {} graphs changed or refused", dts.len());
    assert!(changed > 0);
    // two decorations swapped: on the three-quartic graphs the networks change
    let mut ms = NetModel::from_text(&text).unwrap();
    ms.plant = Plant::SwapTwoDecorations;
    let mut swapped = 0;
    for g in three_quartic(&gs) {
        let d = dts
            .iter()
            .find(|d| d.contains(&format!("feynkit_name=\"{}\"", g.graph)))
            .expect("its DOT");
        let b = ms.build_graph("G_G_G_G", &fields, d).unwrap();
        for (x, y) in g.decorations.iter().zip(&b.decorations) {
            assert_eq!(x.labels, y.labels);
            if x.canonical.sha256() != y.canonical.sha256() {
                swapped += 1;
            }
        }
    }
    println!("two decorations swapped: {swapped} decorations of the three-quartic graphs changed");
    assert!(swapped > 0);
}

/// The model with the Lorentz structure of `S0_G_G_G`, a sum of six terms, as six structures: one tensor direction, six
/// Lorentz columns.
fn six_columns(text: &str) -> String {
    let mut v: Value = serde_json::from_str(text).unwrap();
    let r = v["vertex_rules"].as_array_mut().unwrap().iter_mut().find(|r| r["name"] == "S0_G_G_G").unwrap();
    let (name, coupling) = (r["lorentz_structures"][0].clone(), r["couplings"][0][0].clone());
    let names: Vec<String> = (1..=6).map(|k| format!("L_G_G_G_{k}")).collect();
    r["lorentz_structures"] = json!(names);
    r["couplings"] = json!([vec![coupling; 6]]);
    let structures = v["lorentz_structures"].as_array_mut().unwrap();
    let whole = structures.iter().find(|l| l["name"] == name).unwrap().clone();
    let sum = whole["structure"].as_str().unwrap();
    // no sum stands inside the brackets of this structure
    let terms: Vec<&str> = sum.split('+').collect();
    assert_eq!(terms.len(), 6, "{sum}");
    for (name, term) in names.iter().zip(&terms) {
        assert_eq!(term.matches('(').count(), term.matches(')').count(), "{term}");
        structures.push(json!({"name": name, "spins": whole["spins"], "structure": term}));
    }
    serde_json::to_string_pretty(&v).unwrap()
}

/// The basis form of `S0_G_G_G` with its [`six_columns`]: six rows, each the direction times one column, labelled
/// 11..16 (a rule with ONE row at the exact rank and SIX in the basis form).
fn basis_form(text: &str, scale_row: Option<(usize, i64)>) -> String {
    let mut v: Value = serde_json::from_str(text).unwrap();
    let rule = "S0_G_G_G";
    let rules = v["vertex_rules"].as_array_mut().unwrap();
    let r = rules.iter_mut().find(|r| r["name"] == rule).unwrap();
    let cols = r["couplings"][0].as_array().unwrap().clone();
    let n = cols.len();
    r["color_structures"] = json!((0..n).map(|k| format!("lab({})", 11 + k)).collect::<Vec<_>>());
    r["couplings"] = json!((0..n)
        .map(|k| (0..n).map(|c| if c == k { cols[c].clone() } else { Value::Null }).collect::<Vec<_>>())
        .collect::<Vec<_>>());
    let im = &mut v["extensions"]["hepkit_renorm"]["index_model"];
    let net = im["rules"][rule]["rows"][0]["network"].as_str().unwrap().to_owned();
    im["rules"][rule] = json!({"rank": n, "rows": (0..n).map(|k| {
        let network = match scale_row { Some((row, f)) if row == k => format!("{f}*{net}"), _ => net.clone() };
        json!({"label": 11 + k, "network": network})
    }).collect::<Vec<_>>()});
    serde_json::to_string_pretty(&v).unwrap()
}

#[test]
fn form_independence_and_its_plants() {
    use feynkit_renorm::networks::forms::FormCheck;
    let ta = six_columns(&su_model(2));
    let tb = basis_form(&ta, None);
    let a = NetModel::from_text(&ta).unwrap();
    let b = NetModel::from_text(&tb).unwrap();
    assert_eq!(b.block().rules["S0_G_G_G"].rows.len(), 6);
    let mut checked = 0;
    for (fields, order) in [(&["G", "G"][..], 1), (&["G", "G", "G"][..], 1), (&["G", "G"][..], 2)] {
        let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
        let class = f.join("_");
        let gs = build(&a, fields, order);
        let legs = class_legs(&f, &gs).unwrap();
        let fc = FormCheck::new(&a, &b, &class, &legs, "su2").unwrap();
        assert!(fc.multi.contains("S0_G_G_G") && fc.multi.contains("S0_G_G_G_G"));
        for d in dots(&ta, fields, order) {
            let (na, nb) = fc.check(&class, &f, &d).unwrap();
            assert!(nb >= na);
            checked += 1;
        }
    }
    println!("form independence: {checked} graphs equal between the exact-rank and the basis form of S0_G_G_G");
    // PLANT: one row's coefficient changed in ONE form
    let tc = basis_form(&ta, Some((2, 2)));
    let c = NetModel::from_text(&tc).unwrap();
    let f: Vec<String> = ["G", "G"].iter().map(|s| s.to_string()).collect();
    let gs = build(&a, &["G", "G"], 1);
    let legs = class_legs(&f, &gs).unwrap();
    let fc = FormCheck::new(&a, &c, "G_G", &legs, "su2").unwrap();
    let fails = dots(&ta, &["G", "G"], 1)
        .iter()
        .filter(|d| fc.check("G_G", &f, d).is_err_and(|e| e.name == "form_dependent"))
        .count();
    println!("one row's coefficient changed in the basis form: {fails} graphs form-dependent");
    assert!(fails > 0);
    // PLANT: the product restricted to the rules labelled in form A (S0_G_G_G has one row there, six in form B)
    let mut fr = FormCheck::new(&a, &b, "G_G", &legs, "su2").unwrap();
    fr.restrict_to_a = true;
    let fails = dots(&ta, &["G", "G"], 1)
        .iter()
        .filter(|d| fr.check("G_G", &f, d).is_err_and(|e| e.name == "form_dependent"))
        .count();
    println!("the product without the one-row-in-one-form rule: {fails} graphs form-dependent");
    assert!(fails > 0);
}

/// End to end on the DOT-only mode: the su(2) toy model with its groups and values removed runs in the NAMED
/// networks-only mode (every class line `mode: networks_only`, `arithmetic` and `heads.text` null, no
/// `coordinates.jsonl`, no basis); the same model WITH its values writes the coordinates and a line without `mode`.
#[test]
fn a_model_without_values_runs_networks_only_and_says_so() {
    use feynkit_renorm::networks::dotonly::{Options, run};
    use feynkit_renorm::networks::formats::{CLASS_LINE_MODE_KEY, ClassBasisLine};
    let mut bare: Value = serde_json::from_str(&su_model(2)).unwrap();
    let im = bare["extensions"]["hepkit_renorm"]["index_model"].as_object_mut().unwrap();
    im.remove("values");
    im.remove("groups");
    for t in im["tensors"].as_array_mut().unwrap() {
        t.as_object_mut().unwrap().remove("group");
    }
    let bare = serde_json::to_string_pretty(&bare).unwrap();
    let root = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("x11_networks_only");
    let _ = std::fs::remove_dir_all(&root);
    for (name, text, networks_only) in [("with_values", su_model(2), false), ("without_values", bare, true)] {
        let m = NetModel::from_text(&text).unwrap();
        let dots_dir = root.join(name).join("dots").join("G_G");
        std::fs::create_dir_all(&dots_dir).unwrap();
        for (k, d) in dots(&text, &["G", "G"], 1).iter().enumerate() {
            std::fs::write(dots_dir.join(format!("g{k}.dot")), d).unwrap();
        }
        let out = root.join(name).join("out");
        let opts = Options { dots: root.join(name).join("dots"), out: out.clone(), classes: vec!["G_G".into()], concrete_model: None, record_primes: false };
        let lines = run(&m, &opts).unwrap();
        assert_eq!(lines.len(), 1);
        let l = &lines[0];
        assert_eq!(l.status, "generated", "{name}");
        assert_eq!(l.networks_only, networks_only, "{name}");
        assert!(out.join("G_G").join("networks.jsonl").exists(), "{name}");
        assert_eq!(out.join("G_G").join("coordinates.jsonl").exists(), !networks_only, "{name}");
        assert_eq!(l.basis.is_none(), networks_only, "{name}");
        let text = std::fs::read_to_string(out.join("class_bases.jsonl")).unwrap();
        let v: Value = serde_json::from_str(text.lines().next().unwrap()).unwrap();
        assert_eq!(v.get(CLASS_LINE_MODE_KEY).is_some(), networks_only, "{name}");
        assert_eq!(v["arithmetic"].is_null(), networks_only, "{name}");
        assert_eq!(v["heads"]["text"].is_null(), networks_only, "{name}");
        assert_eq!(ClassBasisLine::read(&v).unwrap().networks_only, networks_only, "{name}");
    }
    let _ = std::fs::remove_dir_all(&root);
}

/// The request (8): `record_primes` writes the primes of each basis call into the class line (key `basis_primes`: the
/// selection's prime first, then each group's Gram reconstruction); without it the line's bytes are those of before;
/// the strict reader admits the key and refuses a malformed one.
#[test]
fn the_primes_of_each_basis_call_are_written_only_on_request() {
    use feynkit_renorm::networks::dotonly::{Options, run};
    use feynkit_renorm::networks::formats::{CLASS_LINE_PRIMES_KEY, ClassBasisLine};
    let text = su_model(2);
    let m = NetModel::from_text(&text).unwrap();
    let root = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("qb_basis_primes");
    let _ = std::fs::remove_dir_all(&root);
    let dots_dir = root.join("dots").join("G_G");
    std::fs::create_dir_all(&dots_dir).unwrap();
    for (k, d) in dots(&text, &["G", "G"], 1).iter().enumerate() {
        std::fs::write(dots_dir.join(format!("g{k}.dot")), d).unwrap();
    }
    let line = |record_primes: bool, out: &str| -> Value {
        let out = root.join(out);
        let opts = Options { dots: root.join("dots"), out: out.clone(), classes: vec!["G_G".into()], concrete_model: None, record_primes };
        run(&m, &opts).unwrap();
        serde_json::from_str(std::fs::read_to_string(out.join("class_bases.jsonl")).unwrap().lines().next().unwrap()).unwrap()
    };
    let without = line(false, "without");
    let with = line(true, "with");
    assert!(without.get(CLASS_LINE_PRIMES_KEY).is_none());
    let primes = with[CLASS_LINE_PRIMES_KEY].as_array().expect("the primes are written").clone();
    assert_eq!(primes[0]["call"], "select");
    assert_eq!(primes[0]["primes"], json!([PrimeField::standard().p()]));
    assert!(primes.iter().any(|c| c["call"].as_str().unwrap().starts_with("gram ")), "{primes:?}");
    let mut stripped = with.clone();
    stripped.as_object_mut().unwrap().remove(CLASS_LINE_PRIMES_KEY);
    assert_eq!(stripped, without, "the line is otherwise the same");
    assert_eq!(ClassBasisLine::read(&with).unwrap(), ClassBasisLine::read(&without).unwrap());
    let mut bad = with.clone();
    bad[CLASS_LINE_PRIMES_KEY][0]["primes"] = json!([]);
    assert!(ClassBasisLine::read(&bad).is_err(), "an empty list of primes is refused");
}
