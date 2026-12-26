//! The one form of a graph's text that the vertex check admits (`feynkit_renorm::group_plan::generator_dot`): what it
//! reads is what FeynKit reads, and a text with any other token, attribute or value is refused.

use feynkit_graph::FeynmanDiagram;
use feynkit_renorm::group_plan::generator_dot::{GENERATOR_FORM, read};

use super::*;

/// The byte positions of `text` outside its strings.
fn outside(text: &str) -> Vec<usize> {
    let (mut quoted, mut before, mut out) = (false, ' ', Vec::new());
    for (i, c) in text.char_indices() {
        if !quoted {
            out.push(i);
        }
        if c == '"' && before != '\\' {
            quoted = !quoted;
        }
        before = c;
    }
    out
}

/// The attributes of `text`, each from its `", "` (the first of a list from its `[`) up to the next one.
fn attributes(text: &str) -> Vec<(usize, usize)> {
    let ends: Vec<usize> = outside(text).into_iter().filter(|i| [", ", "["].iter().any(|s| text[*i..].starts_with(s)) || text[*i..].starts_with("];")).collect();
    ends.windows(2).filter(|w| !text[w[0]..].starts_with("];")).map(|w| (w[0], w[1])).collect()
}

fn put(text: &str, at: usize, what: &str) -> String {
    format!("{}{what}{}", &text[..at], &text[at..])
}

#[test]
fn it_reads_what_feynkit_reads() {
    let (_, model) = load();
    let mut outer = 0;
    for (order, fields) in [(3, &["Q", "Qbar"][..]), (2, &["ghG", "Q", "Qbar"]), (2, &["G", "G"])] {
        for g in graphs(None, order, fields).0 {
            let ours = read(&g.dot).unwrap_or_else(|e| panic!("{}: {e}", g.id));
            let theirs = FeynmanDiagram::from_dot(model.clone(), &g.dot).unwrap();
            assert_eq!((&*ours.name, &*ours.model_fingerprint), (theirs.name(), model.fingerprint().to_string().as_str()));
            assert_eq!(ours.loop_lines, theirs.loop_count());
            let rules: Vec<(usize, &str)> = theirs
                .vertices()
                .map(|(_, v)| v.interaction.unwrap())
                .map(|r| (r.index(), model.vertex_rule_by_id(r).unwrap().name.as_str()))
                .collect();
            assert_eq!(ours.vertices.iter().map(|(i, r)| (*i, &**r)).collect::<Vec<_>>(), rules);
            assert_eq!(ours.lines.len(), theirs.edges().count());
            for (l, (_, ends, e)) in ours.lines.iter().zip(theirs.edges()) {
                assert_eq!((l.from, l.to), (ends.source.map(|v| v.0), ends.target.map(|v| v.0)));
                let p = model.particle_by_id(e.particle).unwrap();
                assert_eq!((l.particle.0, l.particle.1, &*l.particle.2, l.directed), (e.particle.index(), p.pdg_code, p.name.as_str(), e.directed));
                assert_eq!(l.from.is_none() || l.to.is_none(), e.external.is_some());
                assert!(!e.is_dummy && e.propagator_power == 1);
                outer += usize::from(e.external.is_some());
            }
        }
    }
    assert!(outer > 0);
}

#[test]
fn no_token_more_or_less_and_no_byte_of_another_kind() {
    let (scheme, _) = load();
    for (order, fields) in [(3, &["Q", "Qbar"][..]), (2, &["ghG", "G"])] {
        let all = graphs(Some(CUT), order, fields).0;
        let text = &all[0].dot;
        read(text).unwrap();
        for at in outside(text) {
            for c in [" ", "\n", ";", ",", "\"", "x", "0", "/**/", "//\n", "#\n", "\u{85}", "\u{a0}", "\u{2020}", "\u{feff}", "\0"] {
                let bad = put(text, at, c);
                // a digit more makes another number of a slot, a rule or a particle, which this reader does not judge
                let number = c == "0" && text[..at].ends_with(|c: char| c.is_ascii_digit());
                assert!(number || read(&bad).is_err(), "{c:?} at {at}: {:?}", &bad[at.saturating_sub(30)..at]);
                let _ = dot::parse(&bad); // the other reader does not panic
            }
        }
        let attributes = attributes(text);
        assert!(attributes.len() > 60, "{}", attributes.len());
        for (k, &(a, b)) in attributes.iter().enumerate() {
            let one = &text[a..b];
            let without = format!("{}{}", &text[..a], &text[b..]);
            // the interface of a numerator is written where it has one
            assert_eq!(read(&without).is_ok(), one.starts_with(", num_interface="), "without {one:.60}");
            let twice = put(text, b, &one.replacen('[', ", ", 1));
            assert!(read(&twice).unwrap_err().contains("where the generator writes"), "twice {one:.60}");
            if let Some(&(c, d)) = attributes.get(k + 1).filter(|n| n.0 == b && one.starts_with(", ")) {
                assert!(read(&format!("{}{}{one}{}", &text[..a], &text[c..d], &text[d..])).is_err(), "swapped {one:.60}");
            }
        }
        // cut off anywhere, with something behind it, or nothing at all
        for at in outside(text) {
            assert!(read(&text[..at]).is_err());
        }
        for more in ["\n", " ", "}", "x", text.as_str()] {
            assert!(read(&format!("{text}{more}")).unwrap_err().contains("the end of the file"), "{more:.20}");
        }
        assert!(CUT.check_dot("g", "", &scheme, order, 0).unwrap_err().starts_with(GENERATOR_FORM));
    }
}

/// The texts in which FeynKit reads another graph than a reader that skips what it does not know: a counterterm behind
/// a comment, in a default, in an attribute that stands twice, in a node that only its style or its missing rule makes
/// the end of a line, and a line that no loop count has.
#[test]
fn a_text_that_hides_something_is_refused_by_what_stands_there() {
    let (scheme, model) = load();
    let all = graphs(None, 3, &["Q", "Qbar"]).0;
    let good = &all.iter().find(|g| !has_counterterm(&scheme, g)).unwrap().dot;
    let bad = &all.iter().find(|g| has_counterterm(&scheme, g)).unwrap().dot;
    let ct = scheme.rules.iter().find(|(_, r)| r.loop_order == 1).unwrap().0;
    let id = model.vertex_rules().iter().position(|r| r.name == *ct).unwrap();
    let n = read(good).unwrap().vertices.len();
    let change = |from: &str, to: &str| {
        assert!(good.contains(from), "{from}");
        good.replacen(from, to, 1)
    };
    let one_line = good.replace('\n', " ");
    let e = read(good).unwrap().lines.len();
    let line = good.lines().find(|l| l.contains("external=\"null\"")).unwrap();
    let dummy = format!("  v0 -> v0 [id={e}, {}", line.split_once(", ").unwrap().1.replace("is_dummy=false", "is_dummy=true"));
    let cases = [
        ("a comment before the graph", format!("/* {good} */ {bad}"), "/*"),
        ("a comment to the end of the line", format!("// {one_line}\n{bad}"), "//"),
        ("a line for a preprocessor", format!("# {one_line}\n{bad}"), "#"),
        ("a comment inside", change("\n  v0 [", "\n  /* v0 */ v0 ["), "/*"),
        ("a default for nodes", change("\n  v0 [", &format!("\n  node [interaction_id={id}];\n  v0 [")), "node"),
        ("a default for lines", change("\n  v0 [", "\n  edge [is_dummy=true];\n  v0 ["), "edge"),
        ("a node with a quoted name", change("\n  ext0 [", &format!("\n  \"node\" [id={n}, interaction_id={id}, interaction=\"{ct}\"];\n  ext0 [")), "\\\"node"),
        ("a subgraph", change("\n  v0 [", "\n  subgraph s { v0 }\n  v0 ["), "subgraph"),
        ("a statement of the graph", change("\n  v0 [", "\n  cuts=x;\n  v0 ["), "cuts=x"),
        ("a rule that stands twice", change(" interaction_id=", &format!(" interaction_id={id}, interaction_id=")), "interaction_id"),
        ("two lists", change("];\n  v1 [", &format!("] [interaction_id={id}];\n  v1 [")), "] ["),
        ("no closing brace", good.strip_suffix("}\n").unwrap().to_owned(), "\"\""),
        ("an open string", format!("{}\"", good.strip_suffix("];\n}\n").unwrap()), "\\\""),
        ("a second graph", format!("{good}{bad}"), "digraph"),
        ("strict", format!("strict {good}"), "strict"),
        ("another name", change("digraph feynkit", "digraph"), "digraph"),
        ("lines that end otherwise", good.replace('\n', "\r\n"), "\\r"),
        ("a node with an id and no name of its rule", change("\n  ext0 [", &format!("\n  v{n} [id={n}, feynkit_name=\"v{n}\", interaction_id={id}, numerator=\"1\"];\n  ext0 [")), "numerator"),
        ("a node that is no end of a line", change("\n  ext0 [", &format!("\n  v_ct [id={n}, interaction_id={id}];\n  ext0 [")), "v_ct"),
        ("a hidden vertex", change("\n  v0 [", "\n  v0 [style=invis, "), "style=invis"),
        ("an end that is not hidden", change("ext0 [style=invis]", "ext0 [id=9]"), "id=9"),
        ("a hidden end with a rule", change("ext0 [style=invis]", &format!("ext0 [style=invis, interaction_id={id}]")), "interaction_id"),
        ("an end without its statement", change("  ext0 [style=invis];\n", ""), "0 -> v"),
        ("an end behind its line", change("  ext0 [style=invis];\n", "").replace("}\n", "  ext0 [style=invis];\n}\n"), "0 -> v"),
        ("a line that is no propagator", change("is_dummy=false", "is_dummy=true"), "is_dummy=true"),
        ("a dummy line more", change("\n}\n", &format!("\n{dummy}\n}}\n")), "is_dummy=true"),
        ("an external that is null for JSON only", change("external=\"null\"", "external=\" null\""), " null"),
        ("an inner line called external", change("external=\"null\"", "external=\"{}\""), "{}"),
        ("an outer line called inner", change("external=\"{", "external=\"null\", x=\"{"), "null"),
        ("another number of the outer line", change("\\\"index\\\":0", "\\\"index\\\":1"), "index"),
        ("two powers", change("power=1", "power=2"), "power=2"),
        ("another direction", change("dir=forward", "dir=back"), "dir=back"),
        ("a vertex that is not there", change(line, &line.replacen('v', "v9", 1)), "v9"),
        ("a number in another form", change("id=0,", "id=00,"), "id=00"),
        ("a sign", change("symmetry_factor=", "symmetry_factor=+"), "+"),
        ("a string that linnet decodes", change("projector=\"1\"", "projector=\"__linnet_hex_id_31\""), "__linnet_hex_id_"),
        ("a backslash before the end of a string", change("projector=\"1\"", "projector=\"1\\\\\""), "\\\\"),
        ("a line end in a string", change("projector=\"1\"", "projector=\"1\n\""), "\\n"),
        ("another JSON of the same value", change("\\\"loop_edges\\\":", "\\\"loop_edges\\\": "), "tree_edges"),
        ("a cut", change("cuts=\"[]\"", "cuts=\"[1]\""), "cuts"),
    ];
    for (what, text, says) in cases {
        let e = CUT.check_dot("g", &text, &scheme, 3, 0).expect_err(what);
        assert!(e.starts_with(GENERATOR_FORM) && e.contains("the graph g") && e.contains(says), "{what}: {e}");
    }
    // the lines with a loop momentum are stated three times, and they are as many as the loops
    for (from, to) in [(", lmb_id=2", ""), (", lmb_id=2", ", lmb_id=3"), (", lmb_id=2", ", lmb_id=1"), ("loop_momentum_edges=\"", "loop_momentum_edges=\"0,"), ("loop_edges\\\":[", "loop_edges\\\":[0,")] {
        let e = CUT.check_dot("g", &change(from, to), &scheme, 3, 0).unwrap_err();
        assert!(e.starts_with(GENERATOR_FORM), "{from} {to}: {e}");
    }
}

/// A made-up graph in the generator's form: `n` vertices of the rule `rule`, one outer line at `v0`, then `lines`, the
/// first `loops` of them with a loop momentum.
pub fn written(rule: &str, n: usize, lines: &[(usize, usize)], loops: usize) -> String {
    let edges = (1..=loops).map(|e| e.to_string()).collect::<Vec<_>>().join(",");
    let mut out = format!(
        "digraph feynkit {{\n  graph [feynkit_name=\"g\", model_fingerprint=\"f\", symmetry_factor=1, overall_factor=\"1\", \
         numerator=\"1\", numerator_prefactor=\"1\", projector=\"1\", loop_momentum_edges=\"{edges}\", \
         loop_momentum_basis=\"{{\\\"tree_edges\\\":[],\\\"loop_edges\\\":[{edges}],\\\"external_edges\\\":[],\
         \\\"dependent_externals\\\":[],\\\"edge_signatures\\\":{{}}}}\", half_edge_order=\"[]\", cuts=\"[]\", \
         topology_threshold_candidates=\"[]\"];\n"
    );
    for v in 0..n {
        out += &format!("  v{v} [id={v}, feynkit_name=\"v{v}\", interaction_id=0, interaction=\"{rule}\", numerator=\"1\"];\n");
    }
    let line = |ends: String, e: usize, external: &str, lmb: String| {
        format!(
            "  {ends} [id={e}, particle_id=0, pdg=21, particle=\"G\", directed=false, source_slot=0, target_slot=0, power=1, \
             dir=none, external=\"{external}\", is_dummy=false, numerator=\"1\"{lmb}];\n"
        )
    };
    let leg = r#"{\"name\":\"ext0\",\"index\":0,\"state\":\"incoming\",\"connection\":0}"#;
    out += &format!("  ext0 [style=invis];\n{}", line("ext0 -> v0".into(), 0, leg, String::new()));
    for (k, (a, b)) in lines.iter().enumerate() {
        let lmb = if k < loops { format!(", lmb_id={k}") } else { String::new() };
        out += &line(format!("v{a} -> v{b}"), k + 1, "null", lmb);
    }
    out + "}\n"
}

#[test]
fn a_graph_in_parts_or_with_other_loops_than_it_states_is_refused() {
    let (scheme, _) = load();
    let rule = scheme.rules.iter().find(|(_, r)| r.operator == "S0").unwrap().0;
    let check = |n: usize, lines: &[(usize, usize)], loops: usize| CUT.check_dot("g", &written(rule, n, lines, loops), &scheme, 3, 0);
    let whole = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)];
    assert_eq!(check(4, &whole, 3), Ok(()));
    assert_eq!(check(1, &[(0, 0); 3], 3), Ok(()), "lines from a vertex to itself");
    for (n, lines, loops, says) in [
        (4, &[(0, 1), (0, 1), (0, 1), (2, 3), (2, 3), (2, 3)][..], 3, "2 parts"),
        (5, &whole, 3, "2 parts"),
        (2, &[(0, 0), (0, 0), (0, 0), (1, 1)], 3, "2 parts"),
        (0, &[], 0, "GeneratorForm"),
        (4, &whole, 2, "it has 3 loops and 2 lines with a loop momentum"),
        (4, &whole, 4, "it has 3 loops and 4 lines with a loop momentum"),
    ] {
        let e = check(n, lines, loops).unwrap_err();
        assert!(e.contains(says) && (says == GENERATOR_FORM || e.starts_with(NOT_ONE_GRAPH)), "{lines:?}: {e}");
    }
    let e = check(4, &whole[..5], 2).unwrap_err();
    assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains("2 integration loops"), "{e}");
}

/// A rule of bookkeeping A is never inserted, whatever loop order and role the model gives it.
#[test]
fn a_vertex_of_bookkeeping_a_is_refused() {
    let (mut scheme, _) = load();
    let g = &graphs(Some(CUT), 2, &["Q", "Qbar"]).0[0];
    assert_eq!(CUT.check_dot(&g.id, &g.dot, &scheme, 2, 0), Ok(()));
    scheme.rules.values_mut().for_each(|r| r.bookkeeping = feynkit_renorm::group_graphs::Bookkeeping::A);
    let e = CUT.check_dot(&g.id, &g.dot, &scheme, 2, 0).unwrap_err();
    assert!(e.starts_with(VERTEX_ABOVE_CUT) && e.contains("bookkeeping A"), "{e}");
}
