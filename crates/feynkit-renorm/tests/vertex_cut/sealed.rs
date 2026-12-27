//! The sealed graph files of a cut plan (`feynkit_renorm::group_plan::sealed`): the check of every graph and the plan
//! against the seal. The archives are made here from the example's own three-loop graphs; a planted graph is sealed with
//! valid digests, so that only the check of the graph can find it.

use feynkit_renorm::group_graphs::sha256_hex;
use feynkit_renorm::group_plan::StageScope;
use feynkit_renorm::group_plan::plan3::BasisRef;
use feynkit_renorm::group_plan::sealed::{
    BREAKING_COUNT, Chunk, ClassForm, GRAPHS_SCHEMA, OUTER_LEGS, PARTICLE_ID, ROSTER_HEAD, RULE_ID, Seal, SealedClass,
    against_seal, check_sealed_graph, check_sealed_graphs,
};

#[path = "../sealed_support/mod.rs"]
mod sealed_support;

use super::*;
use sealed_support::{File, pack, seal_files, seal_packed};

fn files(graphs: &[GroupGraph]) -> Vec<File> {
    graphs.iter().map(|g| (g.id.clone(), g.dot.clone())).collect()
}

fn read(seal: &str, table: &str) -> Result<(Seal, BTreeMap<String, Vec<Chunk>>), String> {
    let s = Seal::read(seal, &sha256_hex(seal.as_bytes()))?;
    let t = s.chunks(table, &sha256_hex(table.as_bytes()))?;
    Ok((s, t))
}

fn temporary(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("sealed_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn form(class: &str, ghost: i32, legs: usize, scheme: &Scheme) -> Result<ClassForm, String> {
    ClassForm::new(class, &SealedClass { stage: "1".into(), ghost, legs, graphs: 1, chunks: 1 }, scheme)
}

#[test]
fn one_sealed_graph_states_itself_its_model_and_its_one_breaking_vertex() {
    let (scheme, model) = load();
    let f = model.fingerprint().to_string();
    let (zero, _) = graphs(Some(CUT), 3, &["Q", "Qbar"]);
    let (one, _) = graphs(Some(CUT), 3, &["ghG", "G"]);
    let (a, b) = (&zero[0], &one[0]);
    let (of_a, of_b) = (form("Q_Qbar", 0, 2, &scheme).unwrap(), form("ghG_G", 1, 2, &scheme).unwrap());
    let vertices = check_sealed_graph(&a.id, &a.dot, &of_a, &scheme, &model).unwrap();
    assert!(vertices.keys().eq(["S0"]) && vertices["S0"] >= 4, "{vertices:?}");
    assert_eq!(check_sealed_graph(&b.id, &b.dot, &of_b, &scheme, &model).unwrap()["Delta1"], 1);
    let refused = |id: &str, text: &str, of: &ClassForm| {
        let e = check_sealed_graph(id, text, of, &scheme, &model).unwrap_err();
        assert!(e.contains(id), "{e}");
        e
    };
    // the breaking vertex of ghost number one: a tree vertex in its place, and one too many
    let at = |r: &str| {
        let id = model.vertex_rules().iter().position(|x| x.name == r).unwrap();
        format!("interaction_id={id}, interaction=\"{r}\"")
    };
    let of = |operator: &str| scheme.rules.iter().find(|(_, r)| r.operator == operator && r.loop_order == 0).unwrap().0;
    let used = |g: &GroupGraph, operator: &str| {
        let rules = dot::parse(&g.dot).unwrap().nodes.into_iter().filter_map(|(_, mut a)| a.remove("interaction"));
        rules.into_iter().find(|r| scheme.rules[r].operator == operator).unwrap()
    };
    let other = |g: &GroupGraph, from: &str, to: &str| g.dot.replacen(&at(&used(g, from)), &at(of(to)), 1);
    assert!(refused(&b.id, &other(b, "Delta1", "S0"), &of_b).starts_with(BREAKING_COUNT));
    assert!(refused(&b.id, &other(b, "S0", "Delta1"), &of_b).starts_with(BREAKING_COUNT));
    assert!(refused(&a.id, &other(a, "S0", "Delta1"), &of_a).starts_with(BREAKING_COUNT));
    // of another operator, though of loop order zero
    let mut other = scheme.clone();
    other.rules.values_mut().filter(|r| r.operator == "Delta1").for_each(|r| r.operator = "a1".to_owned());
    assert!(check_sealed_graph(&b.id, &b.dot, &of_b, &other, &model).unwrap_err().starts_with(BREAKING_COUNT));
    // a counterterm by its role alone, its loop order zero
    let mut role = scheme.clone();
    role.rules.values_mut().filter(|r| r.operator == "Delta1").for_each(|r| r.role = feynkit_renorm::group_graphs::Role::CtFinite);
    assert!(check_sealed_graph(&b.id, &b.dot, &of_b, &role, &model).unwrap_err().starts_with(VERTEX_ABOVE_CUT));
    assert!(refused("Q_Qbar-0123456789abcdef", &a.dot, &of_a).contains("feynkit_name"));
    assert!(refused(&a.id, &a.dot.replace(&f, "0"), &of_a).contains("model_fingerprint"));
    // a name that is none of the class
    for id in ["Q_Qbar", "Q_Qbar-0", "Q_Qbar-0123456789abcdeF", "Q_Qbar-0123456789abcdef0", "G_Q_Qbar-0123456789abcdef", "Q-0123456789abcdef"] {
        assert!(refused(id, &a.dot, &of_a).contains("none of the class Q_Qbar"), "{id}");
    }
    // the id of a rule that is not the one of its name, or none
    let key = " interaction_id=";
    let at = a.dot.find(key).unwrap() + key.len();
    let digits = a.dot[at..].find(',').unwrap();
    for (id, says) in [("9999", RULE_ID), ("x", GENERATOR_FORM)] {
        let e = refused(&a.id, &format!("{}{id}{}", &a.dot[..at], &a.dot[at + digits..]), &of_a);
        assert!(e.starts_with(says), "{e}");
    }
    let next = (a.dot[at..at + digits].parse::<usize>().unwrap() + 1) % model.vertex_rules().len();
    let e = refused(&a.id, &format!("{}{next}{}", &a.dot[..at], &a.dot[at + digits..]), &of_a);
    assert!(e.starts_with(RULE_ID), "{e}");
}

/// FeynKit reads a line's particle from its `particle_id` alone, and the outer legs of a graph must be its class's.
#[test]
fn the_outer_legs_of_a_sealed_graph_are_those_of_its_class() {
    let (scheme, model) = load();
    let of = form("Q_Qbar", 0, 2, &scheme).unwrap();
    let as_one = |fields: &[&str]| {
        let id = "Q_Qbar-0123456789abcdef";
        let g = &graphs(Some(CUT), 3, fields).0[0];
        check_sealed_graph(id, &dot::set_graph_name(&g.dot, id).unwrap(), &of, &scheme, &model)
    };
    assert!(as_one(&["Q", "Qbar"]).is_ok());
    for fields in [&["G"][..], &["G", "G"], &["ghG", "ghGbar"]] {
        let e = as_one(fields).unwrap_err();
        assert!(e.starts_with(OUTER_LEGS), "{fields:?}: {e}");
    }
    let g = &graphs(Some(CUT), 3, &["Q", "Qbar"]).0[0];
    let index = |name: &str| model.particles().iter().position(|p| p.name == name).unwrap();
    let q = format!("particle_id={}, pdg=1001, particle=\"Q\", directed=true", index("Q"));
    let anti = format!("particle_id={}, pdg=-1001, particle=\"Q~\", directed=true", index("Q~"));
    let refused = |to: &str| {
        assert!(g.dot.contains(&q));
        check_sealed_graph(&g.id, &g.dot.replacen(&q, to, 1), &of, &scheme, &model).unwrap_err()
    };
    assert!(refused(&anti).starts_with(OUTER_LEGS), "the antiparticle comes in");
    for bad in [
        q.replace(&format!("particle_id={}", index("Q")), &format!("particle_id={}", index("G"))),
        q.replace(&format!("particle_id={}", index("Q")), "particle_id=9999"),
        q.replace("1001", "1002"),
        q.replace("\"Q\"", "\"X\""),
    ] {
        assert!(refused(&bad).starts_with(PARTICLE_ID), "{bad}");
    }
    let e = check_sealed_graph(&g.id, &g.dot.replacen(&format!("{q}, "), &format!("{}, ", q.replace("true", "false")), 1).replacen("dir=forward", "dir=none", 1), &of, &scheme, &model);
    assert!(e.unwrap_err().starts_with(PARTICLE_ID), "a line of Q without a direction");
    // the seal's row of a class: its legs and its ghost number are the fields'
    for (class, ghost, legs) in [("Q_Qbar", 0, 3), ("Q_Qbar", 1, 2), ("ghG", 1, 2), ("ghG_G", 0, 2), ("Q_X", 0, 2)] {
        let e = form(class, ghost, legs, &scheme).unwrap_err();
        assert!(e.contains(&format!("the class {class}: ")), "{e}");
    }
}

#[test]
fn every_sealed_graph_is_checked_and_a_planted_one_is_named() {
    let (scheme, model) = load();
    let (all, _) = graphs(None, 3, &["Q", "Qbar"]);
    let (above, good): (Vec<GroupGraph>, Vec<GroupGraph>) = all.into_iter().partition(|g| has_counterterm(&scheme, g));
    let (one, _) = graphs(Some(CUT), 3, &["ghG", "G"]);
    let (good, one, above) = (files(&good), files(&one), files(&above));
    let half = good.len() / 2;
    let split = |x: &[File]| vec![x[..half].to_vec(), x[half..].to_vec()];
    let dir = temporary("graphs");
    let check = |q: Vec<Vec<File>>| {
        let classes = [("Q_Qbar", "1", 0, q), ("ghG_G", "2a", 1, vec![one.clone()]), ("ghG_rhoG", "1", 0, vec![])];
        let (seal, table) = seal_files(&dir, &scheme.model_sha256, &classes);
        let (s, t) = read(&seal, &table).unwrap();
        let (v, roster) = check_sealed_graphs(&s, &t, &dir.join("tree"), &scheme, &model).unwrap();
        assert_eq!((v["verdict"] == "pass", v.get("roster").is_some()), (roster.is_some(), roster.is_some()));
        (v, roster, t)
    };
    let (v, roster, t) = check(split(&good));
    // the roster: the graphs of every chunk with the digests of their files, in the order of the chunk
    let roster = roster.unwrap();
    let row = |class: &str, k: usize, files: &[File]| {
        let lines: String = files.iter().map(|(id, text)| format!("{id}\t{}\n", sha256_hex(text.as_bytes()))).collect();
        format!("{class}\t{k}\t{}\t{}\t{}\n", t[class][k].sha256, files.len(), sha256_hex(lines.as_bytes()))
    };
    let want = [row("Q_Qbar", 0, &good[..half]), row("Q_Qbar", 1, &good[half..]), row("ghG_G", 0, &one)].concat();
    assert_eq!(roster, format!("{ROSTER_HEAD}{want}"));
    assert_eq!(v["roster"], json!({"sha256": sha256_hex(roster.as_bytes()), "chunks": 3, "graphs": good.len() + one.len()}));
    assert_eq!((&v["verdict"], &v["refusals_total"], &v["chunks"]), (&json!("pass"), &json!(0), &json!(3)));
    assert_eq!(v["graphs"], json!(good.len() + one.len()));
    let of = |class: &str| v["classes"].as_array().unwrap().iter().find(|c| c["class"] == class).unwrap().clone();
    assert_eq!(of("ghG_G")["vertices"]["Delta1"], json!(one.len()), "one per graph");
    assert!(of("Q_Qbar")["vertices"].get("Delta1").is_none());
    assert_eq!((&of("ghG_rhoG")["graphs"], &of("ghG_rhoG")["chunks"], &of("ghG_rhoG")["legs"]), (&json!(0), &json!(0), &json!(2)));

    let refused = |q: Vec<Vec<File>>, total: usize, says: &[&str]| {
        let v = check(q).0;
        assert_eq!((&v["verdict"], &v["refusals_total"]), (&json!("refused"), &json!(total)), "{}", v["refusals"]);
        for (r, s) in v["refusals"].as_array().unwrap().iter().zip(says) {
            assert!(r.as_str().unwrap().contains(s), "{s}: {r}");
        }
    };
    let with = |x: File| {
        let mut q = split(&good);
        q[1].push(x);
        q
    };
    // one counterterm graph among the good ones, in the second chunk; the count then lacks it
    let at = format!("Q_Qbar chunk 1: {VERTEX_ABOVE_CUT}: the graph {}", above[0].0);
    refused(with(above[0].clone()), 2, &[&at, "different graphs pass"]);
    refused(with(one[0].clone()), 2, &["none of the class", "different graphs pass"]);
    refused(with(good[0].clone()), 1, &["different graphs pass"]);

    // an archive whose bytes are not the table's, too short, or of another number of graphs
    let classes = [("Q_Qbar", "1", 0, split(&good))];
    let (seal, table) = seal_files(&dir, &scheme.model_sha256, &classes);
    let (s, mut t) = read(&seal, &table).unwrap();
    let archive = dir.join("tree/Q_Qbar/L3.tar.zst");
    let bytes = std::fs::read(&archive).unwrap();
    let first = |t: &BTreeMap<String, Vec<Chunk>>| {
        let (v, roster) = check_sealed_graphs(&s, t, &dir.join("tree"), &scheme, &model).unwrap();
        assert_eq!((&v["verdict"], roster), (&json!("refused"), None));
        v["refusals"][0].as_str().unwrap().to_owned()
    };
    let mut flipped = bytes.clone();
    *flipped.last_mut().unwrap() ^= 1;
    std::fs::write(&archive, flipped).unwrap();
    assert!(first(&t).starts_with("Q_Qbar chunk 1: its bytes have the sha256"));
    for bad in [&bytes[..bytes.len() - 1], &[&bytes[..], b"x"].concat()] {
        std::fs::write(&archive, bad).unwrap();
        assert!(first(&t).starts_with("Q_Qbar: its archive has"));
    }
    std::fs::write(&archive, &bytes).unwrap();
    t.get_mut("Q_Qbar").unwrap()[0].graphs += 1;
    assert!(first(&t).contains("the table says"));
    t.get_mut("Q_Qbar").unwrap()[0].graphs -= 1;
    std::fs::remove_file(&archive).unwrap();
    assert!(first(&t).starts_with("Q_Qbar: its archive has None bytes"));
    std::fs::write(&archive, &bytes).unwrap();
    // a class whose row says it has no graph, and which has an archive; a row of other legs
    let (seal, table) = seal_files(&dir, &scheme.model_sha256, &[("Q_Qbar", "1", 0, vec![])]);
    let (s, none) = read(&seal, &table).unwrap();
    std::fs::write(&archive, &bytes).unwrap();
    let v = check_sealed_graphs(&s, &none, &dir.join("tree"), &scheme, &model).unwrap().0;
    assert!(v["refusals"][0].as_str().unwrap().starts_with("Q_Qbar: its archive has"), "{v}");
    let mut legs = s.clone();
    legs.classes.get_mut("Q_Qbar").unwrap().legs = 3;
    let v = check_sealed_graphs(&legs, &none, &dir.join("tree"), &scheme, &model).unwrap().0;
    assert!(v["refusals"][0].as_str().unwrap().contains("the class Q_Qbar: 2 legs"), "{v}");
    // another model than the seal's: no verdict at all
    let mut foreign = s.clone();
    foreign.model_sha256 = PIN.to_owned();
    assert!(check_sealed_graphs(&foreign, &t, &dir, &scheme, &model).unwrap_err().contains(PIN));
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A chunk holds its graph files and nothing else, and no byte of it makes the check panic.
#[test]
fn a_chunk_with_anything_but_its_graph_files_is_refused() {
    let (scheme, model) = load();
    let good = files(&graphs(Some(CUT), 3, &["Q", "Qbar"]).0[..2]);
    let dir = temporary("chunk");
    let check = |packed: Vec<u8>| {
        let (seal, table) = seal_packed(&dir, &scheme.model_sha256, &[("Q_Qbar", "1", 0, vec![(packed, 2)])]);
        let (s, t) = read(&seal, &table).unwrap();
        let v = check_sealed_graphs(&s, &t, &dir.join("tree"), &scheme, &model).unwrap().0;
        (v["verdict"] == "pass", v["refusals"].to_string())
    };
    let zipped = |tar: &[u8]| zstd::encode_all(tar, 3).unwrap();
    let packed = pack(&good);
    let tar = zstd::decode_all(&packed[..]).unwrap();
    let end = tar.len() - 1024;
    assert!(check(packed.clone()).0 && check(zipped(&[&tar[..], &[0; 8192]].concat())).0);
    let member = |name: &[u8], kind: tar::EntryType, text: &[u8]| {
        let mut h = tar::Header::new_ustar();
        h.as_mut_bytes()[..name.len()].copy_from_slice(name);
        h.set_entry_type(kind);
        h.set_size(text.len() as u64);
        h.set_cksum();
        [&h.as_bytes()[..], text, &vec![0; text.len().next_multiple_of(512) - text.len()]].concat()
    };
    let with = |more: Vec<u8>| zipped(&[&tar[..end], &more[..], &[0; 1024]].concat());
    let name = format!("{}.dot", good[1].0);
    let regular = tar::EntryType::Regular;
    let odd = |c: &str| pack(&[good[0].clone(), (good[1].0.clone(), good[1].1.replacen("];", c, 1))]);
    for (what, bytes, says) in [
        ("a second frame", [&packed[..], &packed[..]].concat(), "one zstd frame"),
        ("bytes behind the frame", [&packed[..], b"x"].concat(), "one zstd frame"),
        ("no frame", b"x".to_vec(), "one zstd frame"),
        ("a file behind the end", zipped(&[&tar[..], &tar[..]].concat()), "does not end"),
        ("a byte behind the end", zipped(&[&tar[..], b"x"].concat()), "does not end"),
        ("no end", zipped(&tar[..end]), "does not end"),
        ("nothing", zipped(b""), "does not end"),
        ("a directory", with(member(b"d/", tar::EntryType::Directory, b"")), "no graph file"),
        ("a link", with(member(name.as_bytes(), tar::EntryType::Symlink, b"")), "no graph file"),
        ("a long name", with(member(b"././@LongLink", tar::EntryType::GNULongName, b"x.dot\0")), "no graph file"),
        ("attributes of the next file", with(member(b"x", tar::EntryType::XHeader, b"13 path=y.dot\n")), "no graph file"),
        ("another file", with(member(b"README", regular, b"x")), "no graph file"),
        ("a name of no letters", with(member(b"\xff\xa0.dot", regular, b"x")), "no graph file"),
        ("a text of no letters", with(member(name.as_bytes(), regular, b"digraph feynkit {\xa0")), "UTF-8"),
        ("a file more", with(member(name.as_bytes(), regular, good[1].1.as_bytes())), "it has 3 graphs"),
        ("one file twice", pack(&[good[0].clone(), good[0].clone()]), "1 different graphs pass"),
        ("a space of another kind", odd("\u{a0}];"), GENERATOR_FORM),
        ("a line of another kind", odd("\u{85}];"), GENERATOR_FORM),
        ("a letter with such a byte", odd("\u{2020}];"), GENERATOR_FORM),
    ] {
        let (pass, refusals) = check(bytes);
        assert!(!pass && refusals.contains(says), "{what}: {refusals}");
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_seal_and_the_chunk_table_must_belong_together() {
    let dir = temporary("table");
    let x = |n: usize| (0..n).map(|k| (format!("A_B-{k}"), String::new())).collect::<Vec<File>>();
    let classes = [("A_B", "1", 0, vec![x(2), x(3)]), ("A_C", "2b", 1, vec![x(1)]), ("A_D", "1", 0, vec![])];
    let (seal, table) = seal_files(&dir, "m", &classes);
    std::fs::remove_dir_all(&dir).unwrap();
    let (s, t) = read(&seal, &table).unwrap();
    assert_eq!((s.model_sha256.as_str(), s.classes.len(), t["A_B"].len(), t.contains_key("A_D")), ("m", 3, 2, false));
    assert_eq!(s.classes["A_C"], SealedClass { stage: "2b".into(), ghost: 1, legs: 2, graphs: 1, chunks: 1 });
    assert!(Seal::read(&seal, PIN).unwrap_err().contains(PIN));
    assert!(s.chunks(&table, PIN).unwrap_err().contains(PIN));
    for (from, to) in [("seal 1", "seal 2"), ("#model\tm\tfile\n", ""), ("\n#end\t3", "\n#end\t2"), ("#end\t3 classes\n", ""),
                       ("\tL3\t", "\tL4\t"), ("A_C\t2b\t1\t2\t1\t", "A_C\t2b\t1\t2\tone\t"), ("A_D\t", "A_C\t")] {
        assert_eq!(seal.matches(from).count(), 1, "{from:?}");
        let bad = seal.replace(from, to);
        assert!(Seal::read(&bad, &sha256_hex(bad.as_bytes())).is_err(), "{from:?} -> {to:?}");
    }
    let second = table.lines().find(|l| l.starts_with("A_B\t1")).unwrap();
    for (from, to) in [("chunks 1\n", "chunks 2\n"), (s.sha256.as_str(), PIN), ("#part\tL3", "#part\tL12"), ("#end\t3", "#end\t4"),
                       ("A_B\t1\t", "A_B\t2\t"), ("A_C\t0\t0\t", "A_C\t0\t1\t"), ("A_C\t0", "A_E\t0"), ("A_C\t0", "A_D\t0"),
                       (second, "A_B\t1\t9\t9\t3\tx"), (second, "A_B\t1")] {
        assert_eq!(table.matches(from).count(), 1, "{from:?}");
        let bad = table.replace(from, to);
        assert!(s.chunks(&bad, &sha256_hex(bad.as_bytes())).is_err(), "{from:?} -> {to:?}");
    }
    let refused = |rows: &[&str]| {
        let kept = table.lines().filter(|l| !l.starts_with("A_B"));
        let bad = kept.flat_map(|l| if l.starts_with("A_C") { [rows, &[l]].concat() } else { vec![l] }).collect::<Vec<_>>().join("\n") + "\n";
        s.chunks(&bad, &sha256_hex(bad.as_bytes())).unwrap_err()
    };
    let (max, half) = (u64::MAX, usize::MAX / 2 + 1);
    // the graphs of a chunk are not those of the seal; their number, or the place of the next chunk, is too large
    assert!(refused(&["A_B\t0\t0\t9\t2\tx", "A_B\t1\t9\t9\t4\tx"]).contains("in the seal"));
    assert!(refused(&[&format!("A_B\t0\t0\t9\t{half}\tx"), &format!("A_B\t1\t9\t9\t{}\tx", half + 5)]).contains("in the seal"));
    assert!(refused(&[&format!("A_B\t0\t0\t{max}\t2\tx"), "A_B\t1\t8\t9\t3\tx"]).contains("does not follow"));
    assert!(refused(&["A_B\t0\t0\t9\t2\tx", &format!("A_B\t1\t9\t{max}\t3\tx")]).contains("too long"));
    assert!(refused(&["A_B\t0\t0\t9\t5\tx", "A_B\t1\t9\t9\t0\tx"]).contains("has no graph"));
}

type Table = BTreeMap<String, Vec<Chunk>>;

/// The verdict on the graphs of `seal`, whose chunk table has the digest `T`.
fn verdict_on(seal: &Seal, model_sha256: &str) -> Value {
    let rows = seal.classes.iter().map(|(class, s)| {
        json!({"class": class, "stage": s.stage, "ghost": s.ghost, "legs": s.legs, "graphs": s.graphs, "chunks": s.chunks,
               "vertices": {"S0": 1}})
    });
    let sum = |of: fn(&SealedClass) -> usize| seal.classes.values().map(of).sum::<usize>();
    let mut v = json!({
        "schema": GRAPHS_SCHEMA, "verdict": "pass", "order": 3, "model_sha256": model_sha256, "model_fingerprint": "fp",
        "seal_sha256": seal.sha256, "chunks_sha256": "T", "graphs": sum(|s| s.graphs), "chunks": sum(|s| s.chunks),
        "refusals_total": 0, "classes": rows.collect::<Vec<_>>(),
    });
    CUT.stamp(&mut v);
    state_roster(&mut v, &table_of(seal), &roster_of(&table_of(seal)));
    v
}

/// The roster of a table, with one digest for the graph files of every chunk.
fn roster_of(table: &Table) -> String {
    let rows = table.iter().flat_map(|(class, of)| of.iter().enumerate().map(move |(k, c)| (class, k, c)));
    rows.fold(ROSTER_HEAD.to_owned(), |s, (class, k, c)| format!("{s}{class}\t{k}\t{}\t{}\t{}\n", c.sha256, c.graphs, "a".repeat(64)))
}

/// Writes the statement on `roster` into the verdict `v`, as the command does.
fn state_roster(v: &mut Value, table: &Table, roster: &str) {
    let graphs: usize = table.values().flatten().map(|c| c.graphs).sum();
    let chunks: usize = table.values().map(Vec::len).sum();
    v["roster"] = json!({"file": "roster.tsv", "sha256": sha256_hex(roster.as_bytes()), "chunks": chunks, "graphs": graphs});
}

/// The chunk table of `seal`: every chunk of a class of 256 graphs but its last.
fn table_of(seal: &Seal) -> Table {
    let chunk = |graphs| Chunk { offset: 0, length: 1, graphs, sha256: "x".into() };
    let of = |s: &SealedClass| (0..s.chunks).map(|k| chunk(if k + 1 < s.chunks { 256 } else { s.graphs - 256 * k })).collect();
    seal.classes.iter().filter(|(_, s)| s.chunks > 0).map(|(c, s)| (c.clone(), of(s))).collect()
}

/// A complete plan of two classes in the scope (one of them empty) and one outside, and its seal.
fn sealed_plan() -> (Plan3, Seal) {
    let mut p = plan(CUT, 3, BTreeMap::from([(3, 600)]));
    p.header.stage_scope = StageScope::Stages12;
    p.header.class_bases_sha256 = Some("cb".into());
    p.classes[0].status = Some(ClassStatus::Generated);
    p.classes[0].basis = Some(BasisRef { id: "b".into(), sha256: "s".into(), dimension: 1 });
    let mut empty = class(Some(BTreeMap::from([(3, 0)])));
    (empty.id, empty.stage, empty.status) = ("Q_Qbar_src".into(), Some("2a".into()), Some(ClassStatus::ProvedEmpty));
    empty.proof = Some(json!({"route": "no-loop-vertex"}));
    let mut outside = class(None);
    (outside.id, outside.stage) = ("G_G".into(), Some("5".into()));
    p.classes.extend([empty, outside]);
    let row = |stage: &str, graphs, chunks| SealedClass { stage: stage.into(), ghost: 0, legs: 2, graphs, chunks };
    let classes = BTreeMap::from([("Q_Qbar".to_owned(), row("1", 600, 3)), ("Q_Qbar_src".to_owned(), row("2a", 0, 0))]);
    let seal = Seal { sha256: PIN.into(), model_sha256: "m".into(), classes };
    (p, seal)
}

/// The differences of `p` from its seal `s` and from `again`, with the table and the verdict that belong to `s`.
fn differences_of(p: &Plan3, again: &Plan3, s: &Seal) -> Vec<Value> {
    let (table, graphs) = (table_of(s), verdict_on(s, &p.header.model_sha256));
    let v = against_seal(p, again, s, (&table, "T"), (&graphs, &roster_of(&table))).unwrap();
    let d = v["differences"].as_array().unwrap().clone();
    assert_eq!(v["verdict"], if d.is_empty() { "pass" } else { "refused" });
    d
}

#[test]
fn a_plan_equals_its_seal_class_by_class() {
    let (p, seal) = sealed_plan();
    let (table, graphs) = (table_of(&seal), verdict_on(&seal, "m"));
    let roster = roster_of(&table);
    assert_eq!(table["Q_Qbar"].iter().map(|c| c.graphs).collect::<Vec<_>>(), [256, 256, 88]);
    let v = against_seal(&p, &p, &seal, (&table, "T"), (&graphs, &roster)).unwrap();
    assert_eq!((&v["verdict"], &v["differences"]), (&json!("pass"), &json!([])));
    assert_eq!((&v["classes"], &v["graphs"], &v["chunks"], &v["pending_outside_the_scope"]), (&json!(2), &json!(600), &json!(3), &json!(1)));
    assert_eq!((&v["chunks_sha256"], &v["class_bases_sha256"]), (&json!("T"), &json!("cb")));
    assert_eq!(v["roster_sha256"], sha256_hex(roster.as_bytes()));
    assert_eq!(v["zeros"], json!([{"class": "Q_Qbar_src", "graphs": 0, "route": "no-loop-vertex"}]));
    assert_eq!(v["stages"]["2a"], json!({"classes": 1, "without_graphs": 1, "graphs": 0, "chunks": 0}));
    let one = |p: &Plan3, s: &Seal| {
        let d = differences_of(p, p, s);
        assert_eq!(d.len(), 1, "{d:?}");
        d[0].clone()
    };
    // one change of the seal at a time, with the verdict of the changed seal
    let changes: [(&str, fn(&mut SealedClass)); 7] = [
        ("Q_Qbar", |c| c.graphs += 1),
        ("Q_Qbar", |c| (c.graphs, c.chunks) = (512, 2)),
        ("Q_Qbar", |c| c.stage = "2b".into()),
        ("Q_Qbar", |c| c.ghost = 1),
        ("Q_Qbar", |c| c.legs = 3),
        ("Q_Qbar", |c| (c.graphs, c.chunks) = (0, 0)),
        ("Q_Qbar_src", |c| (c.graphs, c.chunks) = (1, 1)),
    ];
    for (k, (class, change)) in changes.into_iter().enumerate() {
        let mut s = seal.clone();
        change(s.classes.get_mut(class).unwrap());
        assert_eq!(one(&p, &s)["class"], class, "change {k}");
    }
    let mut s = seal.clone();
    s.classes.insert("G_G".into(), s.classes["Q_Qbar"].clone());
    assert_eq!(one(&p, &s)["difference"], "not in the plan's scope");
    let mut s = seal.clone();
    s.classes.remove("Q_Qbar_src");
    assert_eq!(one(&p, &s)["difference"], "not in the seal");
    let mut s = seal.clone();
    s.model_sha256 = "n".into();
    assert_eq!(one(&p, &s)["model"], json!({"plan": "m", "seal": "n"}));
    // a refused class in the scope, any status outside it
    let status = |k: usize, s: ClassStatus| {
        let mut q = p.clone();
        q.classes[k].status = Some(s);
        q
    };
    assert_eq!(one(&status(0, ClassStatus::Refused), &seal)["plan"]["status"], "refused");
    assert_eq!(one(&status(1, ClassStatus::Refused), &seal)["plan"]["status"], "refused");
    assert_eq!(one(&status(2, ClassStatus::Refused), &seal)["status"], "refused");
    let mut bare = p.clone();
    bare.classes[0].basis = None;
    assert_eq!(one(&bare, &seal)["plan"]["basis"], false);
    // a plan that is not complete, of another order, or without the cut: nothing is compared
    let error = |f: fn(&mut Plan3)| {
        let mut q = p.clone();
        f(&mut q);
        against_seal(&q, &p, &seal, (&table, "T"), (&graphs, &roster)).unwrap_err()
    };
    assert!(error(|q| q.classes[1].status = None).contains("not complete"));
    assert!(error(|q| q.header.class_bases_sha256 = None).contains("not complete"));
    assert!(error(|q| q.header.order = 2).contains("order 2"));
    assert!(error(|q| (q.header.vertex_cut, q.classes[2].status) = (VertexCut::Uncut, Some(ClassStatus::Refused))).contains("Uncut"));
    assert!(error(|q| q.header.vertex_cut = VertexCut::Counterterms).contains("Counterterms"));
}

/// The verdict on the graphs is taken only if every statement of it is that of the seal, of the table and of the plan's
/// model; the chunks of the table have the plan's size.
#[test]
fn the_verdict_on_the_graphs_and_the_chunk_table_belong_to_the_seal() {
    let (p, seal) = sealed_plan();
    let (table, graphs) = (table_of(&seal), verdict_on(&seal, "m"));
    let differences = |table: &Table, g: &Value| {
        let v = against_seal(&p, &p, &seal, (table, "T"), (g, &roster_of(table))).unwrap();
        v["differences"].as_array().unwrap().clone()
    };
    let other = json!("x");
    let keys = ["schema", "verdict", "order", "model_sha256", "model_fingerprint", "seal_sha256", "chunks_sha256", "graphs", "chunks",
                "refusals_total", MAX_VERTEX_LOOP_ORDER_FIELD];
    for key in keys {
        let mut g = graphs.clone();
        g[key] = other.clone();
        let mut gone = graphs.clone();
        gone.as_object_mut().unwrap().remove(key);
        for (g, have) in [(g, &other), (gone, &Value::Null)] {
            assert_eq!(differences(&table, &g), [json!({"sealed_graphs": {key: have}, "wanted": graphs[key]})]);
        }
    }
    for key in ["stage", "ghost", "legs", "graphs", "chunks"] {
        let mut g = graphs.clone();
        g["classes"][1][key] = other.clone();
        let d = differences(&table, &g);
        assert!(d.len() == 1 && d[0]["sealed_graphs"]["class"] == "Q_Qbar_src" && d[0]["wanted"][key] == graphs["classes"][1][key], "{d:?}");
    }
    let mut g = graphs.clone();
    g["classes"].as_array_mut().unwrap().push(json!({"class": "more"}));
    assert_eq!(differences(&table, &g), [json!({"sealed_graphs": {"classes": 3}, "wanted": 2})]);
    // the sizes 256, 256, 88 of the plan's rule; other sizes of the same number
    for (sizes, good) in [([256, 256, 88], true), ([255, 256, 89], false), ([256, 87, 257], false), ([172, 172, 256], false)] {
        let mut t = table.clone();
        t.get_mut("Q_Qbar").unwrap().iter_mut().zip(sizes).for_each(|(c, n)| c.graphs = n);
        let mut g = graphs.clone();
        state_roster(&mut g, &t, &roster_of(&t));
        let d = differences(&t, &g);
        assert!(if good { d.is_empty() } else { d.len() == 1 && d[0]["chunks_of"] == "Q_Qbar" }, "{sizes:?}: {d:?}");
    }
}

/// The roster is the one that the verdict states, and its rows are those of the chunk table.
#[test]
fn the_roster_belongs_to_the_verdict_and_to_the_chunk_table() {
    let (p, seal) = sealed_plan();
    let (table, graphs) = (table_of(&seal), verdict_on(&seal, "m"));
    let roster = roster_of(&table);
    let differences = |g: &Value, roster: &str| {
        let v = against_seal(&p, &p, &seal, (&table, "T"), (g, roster)).unwrap();
        let d = v["differences"].as_array().unwrap().clone();
        assert_eq!(v["verdict"], if d.is_empty() { "pass" } else { "refused" });
        d
    };
    assert_eq!(differences(&graphs, &roster), Vec::<Value>::new());
    // one statement of the verdict on it
    let mut wanted = graphs["roster"].clone();
    wanted.as_object_mut().unwrap().remove("file");
    for key in ["sha256", "chunks", "graphs"] {
        let (mut g, mut gone) = (graphs.clone(), graphs.clone());
        g["roster"][key] = json!("x");
        gone["roster"].as_object_mut().unwrap().remove(key);
        for g in [g, gone] {
            let d = differences(&g, &roster);
            assert!(d.len() == 1 && d[0]["sealed_graphs"]["roster"].is_object() && d[0]["wanted"] == wanted, "{key}: {d:?}");
        }
    }
    let mut none = graphs.clone();
    none.as_object_mut().unwrap().remove("roster");
    assert_eq!(differences(&none, &roster), [json!({"sealed_graphs": {"roster": null}, "wanted": wanted})]);
    // the text of the roster changed, and nothing else: its digest is not the stated one
    let other = roster.replacen(&"a".repeat(64), &"b".repeat(64), 1);
    let d = differences(&graphs, &other);
    assert!(d.len() == 1 && d[0]["sealed_graphs"]["roster"]["sha256"] == wanted["sha256"], "{d:?}");
    // a roster that the verdict states, of other chunks: the first row that is not the table's
    let rows: Vec<&str> = roster.lines().skip(1).collect();
    let text = |rows: &[&str]| format!("{ROSTER_HEAD}{}\n", rows.join("\n"));
    assert_eq!((rows.len(), text(&rows)), (3, roster.clone()));
    let digest = rows[1].replacen("\tx\t", "\ty\t", 1);
    let count = rows[1].replacen("\t256\t", "\t255\t", 1);
    let short = &rows[1][..rows[1].len() - 1];
    let more = format!("Q_Qbar\t3\tx\t1\t{}", "a".repeat(64));
    let plants: [(&str, String, Value); 9] = [
        ("another chunk", text(&[rows[0], &digest, rows[2]]), json!(1)),
        ("another number of graphs", text(&[rows[0], &count, rows[2]]), json!(1)),
        ("no digest of the graph files", text(&[rows[0], short, rows[2]]), json!(1)),
        ("a row missing", text(&[rows[0], rows[2]]), json!(1)),
        ("the last row missing", text(&rows[..2]), json!(2)),
        ("two rows exchanged", text(&[rows[1], rows[0], rows[2]]), json!(0)),
        ("a row more", text(&[rows[0], rows[1], rows[2], &more]), Value::Null),
        ("no head", rows.join("\n") + "\n", json!(0)),
        ("no end of the last line", roster.trim_end().to_owned(), json!(2)),
    ];
    for (what, planted, chunk) in plants {
        let mut g = graphs.clone();
        state_roster(&mut g, &table, &planted);
        let d = differences(&g, &planted);
        assert!(d.len() == 1 && d[0]["roster"].is_object() && d[0]["roster"]["chunk"] == chunk, "{what}: {d:?}");
    }
}

/// A plan that its own reader takes and that agrees with the seal in every class, but is not the one its inputs give.
#[test]
fn a_plan_is_the_one_that_its_inputs_give() {
    let (p, seal) = sealed_plan();
    let changes: [(&str, &str, fn(&mut Plan3)); 14] = [
        ("header", "model", |q| q.header.model_fingerprint = "x".into()),
        ("header", "index_model_sha256", |q| q.header.index_model_sha256 = "x".into()),
        ("header", "class_bases_sha256", |q| q.header.class_bases_sha256 = Some("x".into())),
        ("header", "port_model", |q| q.header.port_model = "sm".into()),
        ("header", "stages", |q| q.header.stages = json!({})),
        ("header", "model_admission_sha256", |q| q.header.model_admission_sha256 = Some(PIN.into())),
        ("Q_Qbar", "basis", |q| q.classes[0].basis.as_mut().unwrap().dimension = 2),
        ("Q_Qbar", "basis", |q| q.classes[0].basis.as_mut().unwrap().id = "x".into()),
        ("Q_Qbar", "basis", |q| q.classes[0].basis.as_mut().unwrap().sha256 = "x".into()),
        ("Q_Qbar", "legs", |q| q.classes[0].legs[0].antiparticle = true),
        ("Q_Qbar_src", "proof", |q| q.classes[1].proof = Some(json!({"route": "no-vertex"}))),
        ("G_G", "stage", |q| q.classes[2].stage = Some("4".into())),
        ("G_G", "id", |q| drop(q.classes.pop())),
        ("groups", "order", |q| q.classes.swap(0, 1)),
    ];
    for (k, (at, key, change)) in changes.into_iter().enumerate() {
        let mut q = p.clone();
        change(&mut q);
        let mut graphs = verdict_on(&seal, "m");
        graphs["model_fingerprint"] = json!(q.header.model_fingerprint);
        let table = table_of(&seal);
        let v = against_seal(&q, &p, &seal, (&table, "T"), (&graphs, &roster_of(&table))).unwrap();
        let d = v["differences"].as_array().unwrap();
        assert!(v["verdict"] == "refused" && d.len() == 1 && d[0]["in"] == at && d[0]["key"] == key, "change {k}: {d:?}");
    }
    // counted graphs of a class outside the scope
    let mut q = p.clone();
    q.classes[2].graphs = Some(BTreeMap::from([(3, 999)]));
    let keys: Vec<Value> = differences_of(&q, &p, &seal).iter().map(|d| json!([d["in"], d["key"]])).collect();
    assert_eq!(keys, [json!(["G_G", "chunks"]), json!(["G_G", "graphs"])]);
    // a class more than the inputs give
    let mut q = p.clone();
    q.classes.push(class(None));
    (q.classes[3].id, q.classes[3].stage) = ("G_ghG".into(), Some("5".into()));
    assert_eq!(differences_of(&q, &p, &seal), [json!({"in": "G_ghG", "key": "id", "plan": "G_ghG", "made_again": null})]);
}

/// The labels of the stages are words: a plan that words them in another way is the plan of its inputs, and the verdict
/// says that it did not compare them. The ids, their order, the table and the stage of every class are compared.
#[test]
fn the_labels_of_the_stages_are_not_compared_and_the_verdict_says_so() {
    let (mut again, seal) = sealed_plan();
    again.header.stages = json!({"file_sha256": "t", "order": ["1", "2a", "5"], "rule": "r",
                                 "labels": {"1": "one", "2a": "two", "5": "five"}});
    let (table, graphs) = (table_of(&seal), verdict_on(&seal, "m"));
    let verdict = |q: &Plan3| against_seal(q, &again, &seal, (&table, "T"), (&graphs, &roster_of(&table))).unwrap();
    let changed = |f: &dyn Fn(&mut Plan3)| {
        let mut q = again.clone();
        f(&mut q);
        assert!(q.to_json() != again.to_json(), "the change is one");
        verdict(&q)
    };
    let words = changed(&|q| q.header.stages["labels"] = json!({"1": "first", "2a": "another", "5": "last"}));
    for v in [verdict(&again), words] {
        assert_eq!((&v["verdict"], &v["differences"]), (&json!("pass"), &json!([])));
        assert_eq!(v["not_checked"], "the labels of the stages");
    }
    let stages: [(&str, &dyn Fn(&mut Value)); 8] = [
        ("another id in the order", &|s| s["order"][1] = json!("2b")),
        ("another order", &|s| s["order"] = json!(["2a", "1", "5"])),
        ("another table", &|s| s["file_sha256"] = json!("u")),
        ("a label of another stage", &|s| s["labels"] = json!({"1": "one", "2b": "two", "5": "five"})),
        ("a label more", &|s| s["labels"]["7"] = json!("seven")),
        ("a stage without a label", &|s| s["labels"] = json!({"1": "one", "2a": "two"})),
        ("a label that is no text", &|s| s["labels"]["1"] = json!(1)),
        ("no labels", &|s| drop(s.as_object_mut().unwrap().remove("labels"))),
    ];
    for (what, change) in stages {
        let v = changed(&|q| change(&mut q.header.stages));
        let d = v["differences"].as_array().unwrap();
        assert!(v["verdict"] == "refused" && d.len() == 1 && d[0]["in"] == "header" && d[0]["key"] == "stages", "{what}: {d:?}");
    }
    // a class in another stage, with other labels: outside the scope the plan made anew finds it, inside it the seal does too
    for (k, stage, found) in [(2, "4", vec!["G_G"]), (0, "2a", vec!["Q_Qbar", "Q_Qbar"])] {
        let v = changed(&|q| {
            q.header.stages["labels"] = json!({"1": "first", "2a": "another", "5": "last"});
            q.classes[k].stage = Some(stage.into());
        });
        let at = |d: &Value| d["in"].as_str().or(d["class"].as_str()).unwrap().to_owned();
        assert_eq!((&v["verdict"], v["differences"].as_array().unwrap().iter().map(at).collect::<Vec<_>>()), (&json!("refused"), found.iter().map(|s| (*s).to_owned()).collect()));
    }
}

/// The command: a passed verdict writes the counts into a new directory, a refused one writes none.
#[test]
fn the_command_writes_counts_only_with_a_passed_verdict() {
    let (scheme, _) = load();
    let (all, _) = graphs(None, 3, &["Q", "Qbar"]);
    let (above, good): (Vec<GroupGraph>, Vec<GroupGraph>) = all.into_iter().partition(|g| has_counterterm(&scheme, g));
    let (good, above) = (files(&good), files(&above));
    let dir = temporary("command");
    let at = |n: &str| dir.join(n).display().to_string();
    std::fs::write(at("model.json"), model_text()).unwrap();
    let run = |chunk: Vec<File>, counts: &str| {
        let classes = [("Q_Qbar", "1", 0, vec![chunk]), ("ghG_rhoG", "1", 0, vec![])];
        let (seal, table) = seal_files(&dir, &scheme.model_sha256, &classes);
        std::fs::write(at("seal"), &seal).unwrap();
        std::fs::write(at("table"), &table).unwrap();
        let (a, b) = (sha256_hex(seal.as_bytes()), sha256_hex(table.as_bytes()));
        let r = tool(&["check-sealed-graphs", "--model", &at("model.json"), "--seal", &at("seal"), "--seal-sha256", &a, "--chunks",
                       &at("table"), "--chunks-sha256", &b, "--tree", &at("tree"), "--counts", &at(counts), "--out", &at("v.json"),
                       "--jobs", "2"]);
        let v: Value = serde_json::from_str(&std::fs::read_to_string(at("v.json")).unwrap()).unwrap();
        (r, v)
    };
    let ((code, e), v) = run(good.clone(), "counts");
    assert_eq!((code, &v["verdict"]), (Some(0), &json!("pass")), "{e}");
    let roster = std::fs::read_to_string(at("roster.tsv")).unwrap();
    assert_eq!(v["roster"], json!({"file": "roster.tsv", "sha256": sha256_hex(roster.as_bytes()), "chunks": 1, "graphs": good.len()}));
    assert_eq!(roster.lines().count(), 2);
    let names: Vec<_> = std::fs::read_dir(at("counts")).unwrap().map(|e| e.unwrap().file_name()).collect();
    assert_eq!(names, ["Q_Qbar.json"], "a class without graphs is the planner's");
    let count: Value = serde_json::from_str(&std::fs::read_to_string(at("counts/Q_Qbar.json")).unwrap()).unwrap();
    assert_eq!(VertexCut::read_stamp(&count), Ok(CUT));
    assert_eq!((&count["id"], &count["order"], &count["per_loops"]), (&json!("Q_Qbar"), &json!(3), &json!({"3": good.len()})));
    assert!(run(good.clone(), "counts").0.1.contains("new directory"));
    assert!(run(good.clone(), "again").0.1.contains("new file"), "the roster is there");
    std::fs::remove_file(at("roster.tsv")).unwrap();
    let ((code, e), v) = run([good, vec![above[0].clone()]].concat(), "more");
    assert!(code == Some(2) && e.contains(&above[0].0) && v["verdict"] == "refused", "{e}");
    assert!(!dir.join("more").exists() && !dir.join("roster.tsv").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}
