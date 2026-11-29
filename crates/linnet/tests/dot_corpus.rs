//! Reads every DOT file of the repository's GammaLoop fixtures and examples.
//! Each must parse to the node, edge and half-edge counts pinned in a snapshot,
//! and both DOT writers must write each graph as DOT that reads back to a graph
//! with the same content, which is a fixed point of writing and reading.

use std::collections::BTreeSet;
use std::env;
use std::fmt::Write;
use std::fs;
use std::path::{Path, PathBuf};

use linnet::parser::set::DotGraphSet;
use linnet::parser::DotGraph;

/// Directories, relative to the workspace root, whose `.dot` files form the
/// corpus. Nix provides them through linnet's runtime test sources.
const CORPUS: &[&str] = &[
    "crates/gammalooprs/tests/fixtures",
    "crates/linnest/examples",
    "examples/cli",
    "examples/notebooks/fixtures",
    "tests/resources/graphs",
];
const MODEL_PROJECTOR_CORPORA: &[&str] = &[
    "examples/cli/epem_a_ttxh/NNLO/graphs",
    "tests/resources/graphs/ir_safe_thresholds",
];

fn dot_files(dir: &Path, files: &mut Vec<PathBuf>) {
    let entries = fs::read_dir(dir).unwrap_or_else(|error| panic!("{}: {error}", dir.display()));
    for entry in entries {
        let path = entry.unwrap().path();
        if path.is_dir() {
            dot_files(&path, files);
        } else if path.extension().is_some_and(|extension| extension == "dot") {
            files.push(path);
        }
    }
}

/// The node and edge statements of a graph, independent of its indices.
fn content(graph: &DotGraph) -> (Vec<String>, Vec<String>) {
    let mut nodes: Vec<String> = (graph.iter_nodes())
        .map(|(_, _, node)| format!("{:?} {:?}", node.name, node.statements))
        .collect();
    let mut edges: Vec<String> = (graph.iter_edges())
        .map(|(_, _, edge)| format!("{:?}", edge.data.statements))
        .collect();
    nodes.sort();
    edges.sort();
    (nodes, edges)
}

/// Model projectors name one-based slots `hedge(h,k)`. A projector written only
/// with one-argument slots `hedge(h)`, as earlier compact files are, names slot one
/// with each; mixing the two spellings is ambiguous.
fn check_model_projector_slots(graph: &DotGraph, path: &str) {
    let projector = graph
        .global_data
        .statements
        .get("projector")
        .unwrap_or_else(|| panic!("{path}: missing model projector"));
    let mut spellings = BTreeSet::new();
    for call in projector
        .split("hedge")
        .skip(1)
        .filter_map(|tail| tail.trim_start().strip_prefix('('))
    {
        let arguments = call
            .split_once(')')
            .map(|(arguments, _)| arguments.split(',').map(str::trim).collect::<Vec<_>>());
        let valid = match arguments.as_deref() {
            Some([half_edge]) => half_edge.parse::<usize>().is_ok(),
            Some([half_edge, slot]) => {
                half_edge.parse::<usize>().is_ok() && slot.parse::<u16>().is_ok_and(|slot| slot > 0)
            }
            _ => false,
        };
        assert!(
            valid,
            "{path}: expected a one-based local slot in hedge({call}"
        );
        spellings.insert(arguments.map(|arguments| arguments.len()));
    }
    assert!(
        spellings.len() <= 1,
        "{path}: the projector mixes one- and two-argument slots"
    );
}

#[test]
fn repository_dot_files_parse_and_round_trip_through_both_writers() {
    let root = env::var_os("GAMMALOOP_WORKSPACE_ROOT")
        .or_else(|| env::var_os("NEXTEST_WORKSPACE_ROOT"))
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../.."));
    let mut files = Vec::new();
    for dir in CORPUS {
        dot_files(&root.join(dir), &mut files);
    }
    files.sort();
    assert!(files.len() >= 600, "found only {} DOT files", files.len());

    let mut graphs = 0;
    // A line per file with the nodes/edges/half-edges of each graph: the round
    // trip below cannot tell a parse that is consistently wrong.
    let mut counts = String::new();
    for file in &files {
        let name = file.strip_prefix(&root).unwrap().to_str().unwrap();
        let parsed = DotGraphSet::from_file(file);
        let set = parsed.unwrap_or_else(|error| panic!("{name}: {error}"));
        let uses_model_projector = MODEL_PROJECTOR_CORPORA
            .iter()
            .any(|directory| Path::new(name).starts_with(directory));
        write!(counts, "{name}").unwrap();
        for graph in set {
            if uses_model_projector {
                check_model_projector_slots(&graph, name);
            }
            graphs += 1;
            let sizes = (graph.n_live(), graph.n_edges(), graph.n_hedges());
            write!(counts, " {}/{}/{}", sizes.0, sizes.1, sizes.2).unwrap();
            let written = graph.debug_dot();
            let read = DotGraph::from_string(&written)
                .unwrap_or_else(|error| panic!("{name}: {error}\n{written}"));
            assert_eq!(
                (read.n_live(), read.n_edges(), read.n_hedges()),
                sizes,
                "{name}"
            );
            assert_eq!(read.global_data, graph.global_data, "{name}");
            assert_eq!(content(&read), content(&graph), "{name}");
            assert_eq!(read, read.clone().back_and_forth_dot(), "{name}");

            let mut io = Vec::new();
            graph.write_io(&mut io).unwrap();
            let read_io = DotGraph::from_string(String::from_utf8(io).unwrap())
                .unwrap_or_else(|error| panic!("{name}: {error}"));
            assert_eq!(read_io, read, "{name}: the two writers disagree");
        }
        counts.push('\n');
    }
    assert!(graphs >= 850, "read only {graphs} graphs");
    insta::assert_snapshot!("graph_counts", counts);
}
