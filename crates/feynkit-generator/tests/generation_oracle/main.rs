//! Differential oracles for diagram generation.
//!
//! Every successful case runs both class strategies with Named and Minimal output at
//! 1, 8 and 32 threads. The particle-only reference also certifies its historical row.
//! Each policy compares full canonical keys and physical payloads across threads; the policies
//! may differ only in names and optional source identities. Ungrouped references validate each
//! group source index.
//! The runs must agree exactly (diagram
//! set, |Aut|, overall factors, frames, numerators, ids, groups, names and output order), and their
//! [`census::Summary`] must equal the case's row below. Rows include a digest of the diagram ids,
//! which depend on the diagrams alone, not on the process that computes them
//! (`ids_do_not_depend_on_threads_or_symbol_registration` checks this across fresh processes). The
//! `phi` rows are fixed by independent oracles: OEIS A005967 counts the connected cubic vacuum
//! graphs, zero-dimensional field theory gives every sum of 1/|Aut|, and FeynGraph and Graphica
//! agree with every count and |Aut| multiset (Graphica alone for the phi^3 vacua at six and seven
//! loops, where FeynGraph did not finish). The other rows were recorded with this harness; their
//! counts reproduce the profile of the native generator (e.g. 15,253 and 686,501 diagrams for
//! gg->gg at two and three loops). `failing` cases fail on the base: each must fail at every thread
//! count with an error that contains the recorded fragments, so that a change neither hides nor
//! fixes one silently; a fix records the case's row instead. The fragments leave out diagram and
//! candidate numbers, because parallel runs report whichever failure they meet first.
//!
//! Heavy cases are ignored by default; `just generation-oracle-heavy` runs them. Environment:
//! `FEYNKIT_ORACLE_THREADS=1,8,32` sets the thread counts, `FEYNKIT_ORACLE_RECORD=1` prints each
//! case's row instead of comparing it. `FEYNKIT_ORACLE_DUMP=<dir>` explicitly captures full
//! JSON inventories and the historical text references. Normally only mismatches write full
//! inventories; successful comparisons use exact typed payloads in anonymous files.

mod cases;
mod census;
mod classes;
mod frame_certificate;
mod frames;

use feynkit_graph::symbols;
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::process::Command;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

use cases::{CASES, Case, REFERENCE};
use census::{Census, Scope, Summary};
use feynkit_generator::{
    BuiltDiagramSet, Classes, GenerationControl, GraphGroupingOptions, Grouping, Naming,
    NumeratorOptions, Run, Selection, Stage,
};
use feynkit_graph::{FeynmanDiagram, NumeratorInterface};
use feynkit_model::Model;
use idenso::{CookMode, CookSettings, CookSourceFilter};
use spenso::structure::representation::{Minkowski, RepName};
use spenso::{index_symbol, tensor_symbol};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, UserData};
use symbolica::domains::rational::Rational;
use symbolica::function;
use symbolica::state::State;

fn threads() -> Vec<usize> {
    env::var("FEYNKIT_ORACLE_THREADS").map_or(vec![1, 8, 32], |threads| {
        threads.split(',').map(|t| t.parse().unwrap()).collect()
    })
}

fn census(case: &Case, threads: usize) -> Census {
    census_with_naming(case, threads, Naming::prefix("D"), Classes::Auto)
}

fn census_with_naming(case: &Case, threads: usize, naming: Naming, classes: Classes) -> Census {
    let model = case.model();
    let request = case.request(&model);
    let run = Run::default().threads(threads).classes(classes);
    let result = request
        .generate(model.into(), &run)
        .and_then(|prepared| prepared.build(&case.numerators().with_naming(naming), &run))
        .and_then(|built| built.group(&case.grouping(), &run))
        .unwrap_or_else(|error| panic!("{}: {error}", case.name));
    assert!(result.report().completed, "{} did not complete", case.name);
    Census::of(&result)
}

/// A recorded [`Summary`], with the sums of 1/|Aut| and of the evaluated overall factors as
/// numerator and denominator in lowest terms.
struct Row {
    diagrams: usize,
    topologies: usize,
    assignments: usize,
    inverse_symmetry: (u64, u64),
    weights: (i64, i64),
    symmetry_factors: &'static [(u64, usize)],
    content: u64,
    numerators: u64,
    named: u64,
    ids: u64,
}

impl From<&Row> for Summary {
    fn from(row: &Row) -> Summary {
        Summary {
            diagrams: row.diagrams,
            topologies: row.topologies,
            assignments: row.assignments,
            inverse_symmetry: Rational::from(row.inverse_symmetry),
            weights: Rational::from(row.weights),
            symmetry_factors: row.symmetry_factors.to_vec(),
            content: row.content,
            numerators: row.numerators,
            named: row.named,
            ids: row.ids,
        }
    }
}

/// Run `name` at every thread count, require identical censuses and compare the summary with
/// `row`.
fn check(name: &str, tier: &str, row: Row) {
    let case = Case::named(name);
    // The particle-only reference is also the historical oracle; generation and the
    // Named/Minimal builds are shared with the full class/thread comparison matrix.
    let reference = classes::check(case);
    let numerators = case.numerators().with_naming(Naming::prefix("D"));
    // The source name/index assertion is specific to these selector-free fixtures.
    let serialized = serde_json::to_value(&numerators).unwrap();
    assert_eq!(
        serialized["naming"],
        serde_json::json!({"named": {"prefix": "D"}})
    );
    let serialized = serde_json::to_value(Selection::new()).unwrap();
    for field in ["selected_diagram_ids", "selected_diagram_names"] {
        assert!(serialized.get(field).unwrap().is_null(), "{name}: {field}");
    }
    for field in ["vetoed_diagram_ids", "vetoed_diagram_names"] {
        assert_eq!(serialized[field], serde_json::json!([]), "{name}: {field}");
    }
    if let Ok(directory) = env::var("FEYNKIT_ORACLE_DUMP") {
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(format!("{directory}/{name}.census"), reference.dump()).unwrap();
    }
    let summary = reference.summary();
    if env::var_os("FEYNKIT_ORACLE_RECORD").is_some() {
        println!("    {tier} {name}: {summary};");
    } else {
        let expected = Summary::from(&row);
        if summary != expected {
            reference.capture_failure(&reference, &format!("{name}: historical row"));
        }
        assert_eq!(
            summary, expected,
            "{name}: summary differs from its oracle row"
        );
    }
}

/// Run `name` at every thread count and require it to fail with an error containing every
/// fragment of `error`.
// No case fails at present: native tensor grouping evaluates the QCD, two-loop QED and SM
// grouping cases whose samples failed before, and their rows are recorded in the heavy tier.
#[allow(dead_code)]
fn fails(name: &str, error: &[&str]) {
    let case = Case::named(name);
    for count in threads() {
        for output in [Naming::prefix("D"), Naming::None] {
            let model = case.model();
            let run = Run::default().threads(count);
            let result = case
                .request(&model)
                .generate(model.into(), &run)
                .and_then(|prepared| {
                    prepared.build(&case.numerators().with_naming(output.clone()), &run)
                })
                .and_then(|built| built.group(&case.grouping(), &run));
            match result {
                Ok(_) => panic!(
                    "{name} generates at {count} threads ({output:?}): record its oracle row"
                ),
                Err(found) => {
                    let found = found.to_string();
                    assert!(
                        error.iter().all(|fragment| found.contains(fragment)),
                        "{name} at {count} threads ({output:?}) fails with {found:?}, not {error:?}"
                    );
                }
            }
        }
    }
}

macro_rules! oracle_test {
    (fast $name:ident $row:expr) => {
        #[test]
        #[allow(non_snake_case)]
        fn $name() {
            check(stringify!($name), "fast", $row);
        }
    };
    (heavy $name:ident $row:expr) => {
        #[test]
        #[ignore = "heavy oracle tier: run with `just generation-oracle-heavy`"]
        #[allow(non_snake_case)]
        fn $name() {
            check(stringify!($name), "heavy", $row);
        }
    };
    (failing $name:ident $error:expr) => {
        #[test]
        #[allow(non_snake_case)]
        fn $name() {
            fails(stringify!($name), $error);
        }
    };
}

macro_rules! oracle {
    ($($tier:ident $name:ident: $row:expr;)*) => {
        $(oracle_test!($tier $name $row);)*
        /// The cases of the oracle table.
        const ORACLE: &[&str] = &[$(stringify!($name)),*];
    };
}

oracle! {
    fast phi3_vac_L2: Row { diagrams: 2, topologies: 2, assignments: 2, inverse_symmetry: (5, 24), weights: (5, 24), symmetry_factors: &[(8, 1), (12, 1)], content: 0x75492f43d8fc3c82, numerators: 0xf818ded4decf2e81, named: 0x066c36fbb2e7cba6, ids: 0x84de875f268883b3 };
    fast phi3_vac_L3: Row { diagrams: 5, topologies: 5, assignments: 5, inverse_symmetry: (5, 16), weights: (5, 16), symmetry_factors: &[(8, 1), (16, 2), (24, 1), (48, 1)], content: 0x54ca4e63ab0c62fd, numerators: 0xaa97877126478b1a, named: 0xe1461100e440204c, ids: 0x03d775b39d3d1d6a };
    fast phi3_vac_L4: Row { diagrams: 17, topologies: 17, assignments: 17, inverse_symmetry: (1105, 1152), weights: (1105, 1152), symmetry_factors: &[(8, 3), (12, 1), (16, 5), (32, 4), (48, 2), (72, 1), (128, 1)], content: 0x7b4cd459d7bc1a0c, numerators: 0x7d649ade64818e41, named: 0x3c02c2a6679da767, ids: 0x79a4563b066f205d };
    fast phi3_vac_L5: Row { diagrams: 71, topologies: 71, assignments: 71, inverse_symmetry: (565, 128), weights: (565, 128), symmetry_factors: &[(4, 4), (8, 10), (12, 1), (16, 21), (32, 17), (48, 1), (64, 11), (96, 2), (128, 2), (256, 2)], content: 0x78f7d529862a12a8, numerators: 0x6d848bd898887500, named: 0x160d29fbeb1b8641, ids: 0x74084cf17998a627 };
    fast phi3_vac_L6: Row { diagrams: 388, topologies: 388, assignments: 388, inverse_symmetry: (82825, 3072), weights: (82825, 3072), symmetry_factors: &[(2, 6), (4, 25), (6, 2), (8, 60), (12, 1), (16, 88), (20, 2), (32, 89), (48, 5), (64, 67), (120, 1), (128, 27), (256, 6), (320, 2), (384, 2), (512, 4), (3072, 1)], content: 0xe012291e41427b03, numerators: 0xccd2d268f51c99e6, named: 0xcf13baf49af861a8, ids: 0x9cc74c2176b66c91 };
    fast phi3_vac_L7: Row { diagrams: 2592, topologies: 2592, assignments: 2592, inverse_symmetry: (19675, 96), weights: (19675, 96), symmetry_factors: &[(1, 5), (2, 70), (4, 219), (8, 408), (12, 4), (16, 529), (18, 1), (24, 3), (32, 524), (36, 1), (48, 6), (64, 425), (96, 6), (128, 246), (256, 103), (384, 3), (512, 22), (768, 2), (1024, 12), (2048, 2), (3072, 1)], content: 0x08a76811f8931455, numerators: 0x64b6e52a55ca9139, named: 0xd53cab502ff0b2a1, ids: 0x2b2ea5c92f8a3ccd };
    fast phi4_vac_L2: Row { diagrams: 1, topologies: 1, assignments: 1, inverse_symmetry: (1, 8), weights: (1, 8), symmetry_factors: &[(8, 1)], content: 0xaaf29483b37dfc2e, numerators: 0x9ee3522ae46a98c7, named: 0x9b4091ba687c38c2, ids: 0x5a02b59c625e1892 };
    fast phi4_vac_L3: Row { diagrams: 2, topologies: 2, assignments: 2, inverse_symmetry: (1, 12), weights: (1, 12), symmetry_factors: &[(16, 1), (48, 1)], content: 0x860fea0fe2959078, numerators: 0xf1dbbf34c9c784d2, named: 0xa22bffc660db5808, ids: 0x702bd41b8ab95dab };
    fast phi4_vac_L4: Row { diagrams: 4, topologies: 4, assignments: 4, inverse_symmetry: (11, 96), weights: (11, 96), symmetry_factors: &[(24, 1), (32, 1), (48, 2)], content: 0x7c9a015c48ce66f1, numerators: 0x89321207c7e09198, named: 0x2f8d97c1e73f9fc1, ids: 0xe52401e168c5a558 };
    fast phi4_vac_L5: Row { diagrams: 10, topologies: 10, assignments: 10, inverse_symmetry: (17, 72), weights: (17, 72), symmetry_factors: &[(16, 1), (32, 3), (48, 2), (64, 1), (128, 2), (144, 1)], content: 0xc84d3a9a80a7e93c, numerators: 0xfb17c8e5e01107ce, named: 0xdf5b01c4c739d6fc, ids: 0x42aadd336581d6f7 };
    fast phi4_vac_L6: Row { diagrams: 28, topologies: 28, assignments: 28, inverse_symmetry: (619, 960), weights: (619, 960), symmetry_factors: &[(16, 4), (32, 6), (48, 3), (64, 4), (96, 4), (120, 1), (128, 2), (144, 1), (288, 1), (320, 2)], content: 0xaa7cbaacc8b958dc, numerators: 0x2712de1422c359eb, named: 0x20b3e2dc1c9e938a, ids: 0x4f84d1516ff158e7 };
    fast phi4_vac_L7: Row { diagrams: 97, topologies: 97, assignments: 97, inverse_symmetry: (709, 324), weights: (709, 324), symmetry_factors: &[(8, 4), (16, 7), (24, 2), (32, 13), (48, 6), (64, 23), (96, 13), (128, 9), (144, 1), (192, 6), (256, 3), (288, 3), (384, 1), (576, 2), (768, 3), (1296, 1)], content: 0x6876ff8f305ca35f, numerators: 0x72c37493df5cad32, named: 0x66c604f0cfb9d187, ids: 0x4c34024b28a058f6 };
    fast phi34_2pt_L1: Row { diagrams: 3, topologies: 3, assignments: 3, inverse_symmetry: (3, 2), weights: (3, 2), symmetry_factors: &[(2, 3)], content: 0x78c9ff93a7a0c1ed, numerators: 0x954202b142bde800, named: 0xf7ef2e076d8426f3, ids: 0xb42518dd8435c78d };
    fast phi34_2pt_L2: Row { diagrams: 29, topologies: 29, assignments: 29, inverse_symmetry: (25, 3), weights: (25, 3), symmetry_factors: &[(2, 6), (4, 19), (6, 2), (8, 2)], content: 0xcd7bebf282a389a7, numerators: 0x2e563a2edf198f53, named: 0x7110cf09185c128c, ids: 0x810fc00388d8ca9d };
    fast phi34_2pt_L3: Row { diagrams: 351, topologies: 351, assignments: 351, inverse_symmetry: (1741, 24), weights: (1741, 24), symmetry_factors: &[(1, 2), (2, 36), (4, 125), (6, 3), (8, 141), (12, 22), (16, 21), (48, 1)], content: 0xcad0369a6ad0e609, numerators: 0x9a49e9aaae10c880, named: 0xe32f4421dfa881a4, ids: 0x937a9cdf6eada069 };
    fast phi34_2pt_L4: Row { diagrams: 5076, topologies: 5076, assignments: 5076, inverse_symmetry: (80299, 96), weights: (80299, 96), symmetry_factors: &[(1, 40), (2, 370), (4, 1180), (6, 13), (8, 1719), (12, 130), (16, 1157), (24, 216), (32, 211), (36, 5), (48, 13), (64, 5), (72, 2), (96, 13), (128, 2)], content: 0xb14dd9e709143bda, numerators: 0x84fab1bbe550b67a, named: 0xa08501feb637da25, ids: 0xcc6b33da098b9b08 };
    heavy phi34_2pt_L5: Row { diagrams: 84749, topologies: 84749, assignments: 84749, inverse_symmetry: (6869123, 576), weights: (6869123, 576), symmetry_factors: &[(1, 727), (2, 5060), (4, 15053), (6, 145), (8, 23639), (12, 1092), (16, 21069), (24, 2619), (32, 10408), (36, 27), (48, 2146), (64, 2057), (72, 115), (96, 296), (128, 108), (144, 22), (192, 130), (256, 22), (288, 7), (384, 7)], content: 0xad6afc0df417f26b, numerators: 0x3687bef3749d414c, named: 0x2ba64003a44a5415, ids: 0xf00b07bbc0263ebf };
    fast phi3_2pt_L1: Row { diagrams: 1, topologies: 1, assignments: 1, inverse_symmetry: (1, 2), weights: (1, 2), symmetry_factors: &[(2, 1)], content: 0x55e64ff2da4d1e0f, numerators: 0x316859ad4f714f0a, named: 0x284ca460b3985cfe, ids: 0x957a7b87ebcffb36 };
    fast phi3_2pt_tad_L2: Row { diagrams: 10, topologies: 10, assignments: 10, inverse_symmetry: (25, 8), weights: (25, 8), symmetry_factors: &[(2, 3), (4, 6), (8, 1)], content: 0x545153d6589cc2b7, numerators: 0x305722691bab7a7f, named: 0xc445443935c39384, ids: 0xba30d92e49c4b2fa };
    fast phi34_2pt_identical_L3: Row { diagrams: 72, topologies: 72, assignments: 72, inverse_symmetry: (71, 3), weights: (71, 3), symmetry_factors: &[(1, 2), (2, 24), (4, 32), (6, 1), (8, 10), (12, 3)], content: 0x6454c5db351b672c, numerators: 0xe64b2d72fd7c2e4e, named: 0x4a42dbba4affe049, ids: 0xee56a211744f234e };
    fast qed_eemm_L1: Row { diagrams: 17, topologies: 10, assignments: 17, inverse_symmetry: (17, 1), weights: (1, 1), symmetry_factors: &[(1, 17)], content: 0x88af671726540159, numerators: 0x3866ebfda57f6fb8, named: 0x43028a9ad93aa749, ids: 0x1dc5ec5f97f654ff };
    fast qed_eemm_L2: Row { diagrams: 357, topologies: 116, assignments: 357, inverse_symmetry: (357, 1), weights: (57, 1), symmetry_factors: &[(1, 357)], content: 0xd16c5d7d9783a00c, numerators: 0x5ebf9bd342bd6314, named: 0x346b21e92beaba31, ids: 0x566e38b1fd985ea0 };
    heavy qed_eemm_L3: Row { diagrams: 8724, topologies: 1245, assignments: 8724, inverse_symmetry: (8724, 1), weights: (-282, 1), symmetry_factors: &[(1, 8724)], content: 0x03fc3b8d254ed8be, numerators: 0xa35949f16e378ad3, named: 0x661d07aebc62dae1, ids: 0xb51f888639fdfb91 };
    fast qed_ee4f_L0: Row { diagrams: 6, topologies: 7, assignments: 6, inverse_symmetry: (6, 1), weights: (-6, 1), symmetry_factors: &[(1, 6)], content: 0x66f2c9719dc08f84, numerators: 0x1d107b2170d73cd2, named: 0x3bd1e698ebc5dd09, ids: 0xd5ff3aec66c9a52e };
    fast qed_ee4f_L1: Row { diagrams: 242, topologies: 304, assignments: 242, inverse_symmetry: (242, 1), weights: (10, 1), symmetry_factors: &[(1, 242)], content: 0x617b1d45e60bafc7, numerators: 0x318faa7626bd4a46, named: 0xd83f8ba5b698b986, ids: 0x8009b4ab595db4d2 };
    heavy qed_ee4f_L2: Row { diagrams: 8460, topologies: 7909, assignments: 8460, inverse_symmetry: (8460, 1), weights: (828, 1), symmetry_factors: &[(1, 8460)], content: 0x2b83b18b522b9b8a, numerators: 0x8c8ad7229b4ee767, named: 0x9ffdbc9c8b5864e4, ids: 0xea62a12dfd838cd6 };
    fast qed_eeaaa_L1: Row { diagrams: 384, topologies: 120, assignments: 384, inverse_symmetry: (384, 1), weights: (264, 1), symmetry_factors: &[(1, 384)], content: 0x6702a54dffda09e5, numerators: 0x689ec1e23d8765cc, named: 0xf189f8b00263d9bd, ids: 0x045b832925723c15 };
    heavy qed_eeaaa_L2: Row { diagrams: 16344, topologies: 1581, assignments: 16344, inverse_symmetry: (16344, 1), weights: (-4356, 1), symmetry_factors: &[(1, 16344)], content: 0x51d8376445158a3b, numerators: 0x537a65a9c797d70b, named: 0x5d5f16e150dd124d, ids: 0x6939a25e707794a1 };
    fast qed_eeaa_identical_L1: Row { diagrams: 66, topologies: 20, assignments: 66, inverse_symmetry: (66, 1), weights: (42, 1), symmetry_factors: &[(1, 66)], content: 0x97f302af5757f1f8, numerators: 0xd4bc3167bbfe6dde, named: 0xd6b55bb5beb75486, ids: 0x79a2cf2343cb733c };
    fast qed_eeaa_sign_L1: Row { diagrams: 48, topologies: 20, assignments: 66, inverse_symmetry: (48, 1), weights: (24, 1), symmetry_factors: &[(1, 48)], content: 0x1b80c9fa1ff714cf, numerators: 0x8bda6b00656b9bfc, named: 0x22fd0df0db11a770, ids: 0xb06d936af435481d };
    fast qed_eeaa_scalar_L1: Row { diagrams: 48, topologies: 20, assignments: 66, inverse_symmetry: (48, 1), weights: (24, 1), symmetry_factors: &[(1, 48)], content: 0x1b80c9fa1ff714cf, numerators: 0x8bda6b00656b9bfc, named: 0x22fd0df0db11a770, ids: 0xb06d936af435481d };
    fast qed_ee4f_identical_L1: Row { diagrams: 242, topologies: 304, assignments: 242, inverse_symmetry: (242, 1), weights: (10, 1), symmetry_factors: &[(1, 242)], content: 0x617b1d45e60bafc7, numerators: 0x318faa7626bd4a46, named: 0xd83f8ba5b698b986, ids: 0x8009b4ab595db4d2 };
    fast qed_ee4f_sign_L1: Row { diagrams: 224, topologies: 304, assignments: 242, inverse_symmetry: (224, 1), weights: (-8, 1), symmetry_factors: &[(1, 224)], content: 0xac431a440e868111, numerators: 0x5aa376a8a03ede7d, named: 0x3bafc82f21bb8ad9, ids: 0x4d7b2538b8c686f5 };
    fast qed_ee4f_scalar_L1: Row { diagrams: 224, topologies: 304, assignments: 242, inverse_symmetry: (224, 1), weights: (-8, 1), symmetry_factors: &[(1, 224)], content: 0xac431a440e868111, numerators: 0x5aa376a8a03ede7d, named: 0x3bafc82f21bb8ad9, ids: 0x4d7b2538b8c686f5 };
    heavy qed_eemm_identical_L2: Row { diagrams: 348, topologies: 116, assignments: 357, inverse_symmetry: (348, 1), weights: (57, 1), symmetry_factors: &[(1, 348)], content: 0x4485709614bfe0d9, numerators: 0x2a0afe5fe6705dc7, named: 0xc7214f44d613ae46, ids: 0xa5953826d6302b2f };
    heavy qed_eemm_sign_L2: Row { diagrams: 312, topologies: 116, assignments: 357, inverse_symmetry: (312, 1), weights: (21, 1), symmetry_factors: &[(1, 312)], content: 0xc5360cb6f9d7e413, numerators: 0x6d7ddc98c456120b, named: 0x68cfe60bc105d7f5, ids: 0xe292899c57289190 };
    heavy qed_eemm_scalar_L2: Row { diagrams: 312, topologies: 116, assignments: 357, inverse_symmetry: (312, 1), weights: (21, 1), symmetry_factors: &[(1, 312)], content: 0xc5360cb6f9d7e413, numerators: 0x6d7ddc98c456120b, named: 0x68cfe60bc105d7f5, ids: 0xe292899c57289190 };
    heavy qed_eeaa_identical_L2: Row { diagrams: 1755, topologies: 176, assignments: 1818, inverse_symmetry: (1755, 1), weights: (-306, 1), symmetry_factors: &[(1, 1755)], content: 0x8351b3ea5e968195, numerators: 0x5bb4d863412c47df, named: 0x2bb64543e9487d90, ids: 0xdc46244e960d9a1d };
    heavy qed_eeaa_sign_L2: Row { diagrams: 999, topologies: 176, assignments: 1818, inverse_symmetry: (999, 1), weights: (-90, 1), symmetry_factors: &[(1, 999)], content: 0x3c592cbf406cde22, numerators: 0x9abd4fff2057303c, named: 0x23e0b0f899dc0308, ids: 0x7a5da2ab04c8fc81 };
    heavy qed_eeaa_scalar_L2: Row { diagrams: 999, topologies: 176, assignments: 1818, inverse_symmetry: (999, 1), weights: (-90, 1), symmetry_factors: &[(1, 999)], content: 0x3c592cbf406cde22, numerators: 0x9abd4fff2057303c, named: 0x23e0b0f899dc0308, ids: 0x7a5da2ab04c8fc81 };
    fast qed_ase_L3: Row { diagrams: 540, topologies: 10, assignments: 540, inverse_symmetry: (540, 1), weights: (270, 1), symmetry_factors: &[(1, 540)], content: 0x63854e31b86580fd, numerators: 0xb00d7563c33a85ae, named: 0xe9020f2459791f62, ids: 0x3bb77701c9a055a5 };
    heavy qed_ase_L4: Row { diagrams: 12285, topologies: 64, assignments: 12285, inverse_symmetry: (12285, 1), weights: (189, 1), symmetry_factors: &[(1, 12285)], content: 0x5b713868f60ec623, numerators: 0x7239a1017a75242a, named: 0xc54b216c87ef9aa2, ids: 0xa324ec8a029594ff };
    heavy qed_ase_L5: Row { diagrams: 322704, topologies: 519, assignments: 322704, inverse_symmetry: (322704, 1), weights: (-35478, 1), symmetry_factors: &[(1, 322704)], content: 0x511cabd7f8d70b65, numerators: 0x91688536d978a431, named: 0xffefbae154730d8e, ids: 0x4c86ab9e11bbc114 };
    fast qed_ese_L3: Row { diagrams: 172, topologies: 10, assignments: 172, inverse_symmetry: (172, 1), weights: (-10, 1), symmetry_factors: &[(1, 172)], content: 0xdd467113c7333d6f, numerators: 0x748ac9f03121aae8, named: 0xefeaddfd39ba99d3, ids: 0x2391d3c49b9fa520 };
    heavy qed_ese_L4: Row { diagrams: 3485, topologies: 64, assignments: 3485, inverse_symmetry: (3485, 1), weights: (-389, 1), symmetry_factors: &[(1, 3485)], content: 0x32d9e5cb0b5d366e, numerators: 0x1327d8e11732f3df, named: 0x597790dff753eb2a, ids: 0x4b5eec491dcd879a };
    fast qcd_gggg_L1: Row { diagrams: 314, topologies: 55, assignments: 314, inverse_symmetry: (294, 1), weights: (-224, 1), symmetry_factors: &[(1, 274), (2, 40)], content: 0x5589efce8dac4b10, numerators: 0x64819cc8df9f8457, named: 0x904d1e4fa5db8930, ids: 0x19ccb95e882bbda8 };
    heavy qcd_gggg_L2: Row { diagrams: 15253, topologies: 840, assignments: 15253, inverse_symmetry: (163229, 12), weights: (24377, 12), symmetry_factors: &[(1, 12086), (2, 2905), (4, 243), (6, 19)], content: 0xc3df8bb42155219d, numerators: 0xed78bbe59ad71b21, named: 0x4c7efc397c54a13f, ids: 0x2eac0a1111b9d2f9 };
    heavy qcd_gggg_L3: Row { diagrams: 686501, topologies: 14340, assignments: 686501, inverse_symmetry: (4715477, 8), weights: (1169243, 24), symmetry_factors: &[(1, 505145), (2, 157099), (4, 21237), (6, 1512), (8, 1277), (12, 231)], content: 0xbfcc378cb7bf2f09, numerators: 0x33c04d98409fa462, named: 0xe872f37eae017892, ids: 0xb37b49bc02c2fa26 };
    heavy qcd_ggggg_L1: Row { diagrams: 3075, topologies: 562, assignments: 3075, inverse_symmetry: (2895, 1), weights: (-2131, 1), symmetry_factors: &[(1, 2715), (2, 360)], content: 0x5d9d3829fa9f6a7d, numerators: 0x6af1a7a62d153fdb, named: 0x0e4596d97b1dbda4, ids: 0xa50aa7fed0d1ef87 };
    heavy qcd_ggggg_L2: Row { diagrams: 213390, topologies: 11685, assignments: 213390, inverse_symmetry: (765585, 4), weights: (131385, 4), symmetry_factors: &[(1, 170990), (2, 39280), (4, 2955), (6, 165)], content: 0x6767ccf69132de38, numerators: 0xb9a673a3d2a4af42, named: 0xa30204b0fc4fcbca, ids: 0x5c319a4b19971744 };
    fast qcd_uugg_L1: Row { diagrams: 99, topologies: 32, assignments: 99, inverse_symmetry: (94, 1), weights: (32, 1), symmetry_factors: &[(1, 89), (2, 10)], content: 0x33b844972326f737, numerators: 0x4932f73114433163, named: 0xe9a7ee375de6f606, ids: 0x683a0083a05158be };
    heavy qcd_uugg_L2: Row { diagrams: 3206, topologies: 457, assignments: 3206, inverse_symmetry: (17479, 6), weights: (1925, 6), symmetry_factors: &[(1, 2644), (2, 517), (4, 38), (6, 7)], content: 0x9832af97da94dbd2, numerators: 0x928b57e2de93e9b2, named: 0x4eee2068848bc1db, ids: 0x1ec12bf1529e303f };
    heavy qcd_uugg_L3: Row { diagrams: 114301, topologies: 7513, assignments: 114301, inverse_symmetry: (301202, 3), weights: (-17197, 6), symmetry_factors: &[(1, 88202), (2, 22904), (4, 2686), (6, 317), (8, 152), (12, 40)], content: 0x9432fa0a003fc794, numerators: 0xa37c261b5ab81a2b, named: 0xfd5c7d2836314cb7, ids: 0xe4ce63ab3f2d728a };
    fast qcd_uuuu_L2: Row { diagrams: 902, topologies: 230, assignments: 902, inverse_symmetry: (5057, 6), weights: (0, 1), symmetry_factors: &[(1, 788), (2, 106), (4, 6), (6, 2)], content: 0xf3254affe2650136, numerators: 0xb3a45c5e9abbf449, named: 0xd50d690ad0128c5c, ids: 0xf8751099f0ea8916 };
    fast qcd_gse_L3: Row { diagrams: 1219, topologies: 57, assignments: 1219, inverse_symmetry: (8553, 8), weights: (405, 8), symmetry_factors: &[(1, 940), (2, 241), (4, 31), (6, 1), (8, 5), (12, 1)], content: 0x43e2c03d0ddcf4d1, numerators: 0x71feb5ba0c9305a3, named: 0x27e5faff835043ec, ids: 0x558a5800bdfc6874 };
    heavy qcd_gse_L4: Row { diagrams: 35820, topologies: 666, assignments: 35820, inverse_symmetry: (1485389, 48), weights: (81159, 16), symmetry_factors: &[(1, 26801), (2, 7660), (4, 1140), (6, 83), (8, 112), (12, 14), (16, 9), (24, 1)], content: 0x4bffa26c554c174c, numerators: 0x0d2ced572977ae4d, named: 0xbd25d6bf601f99a0, ids: 0xf35f798de1eb9af6 };
    heavy qcd_gse_L5: Row { diagrams: 1267351, topologies: 9892, assignments: 1267351, inverse_symmetry: (308996023, 288), weights: (10378459, 288), symmetry_factors: &[(1, 910237), (2, 298126), (3, 14), (4, 49275), (6, 3114), (8, 5369), (12, 752), (16, 367), (24, 72), (32, 19), (36, 1), (48, 3), (72, 2)], content: 0x4b5acdd1d4e850b7, numerators: 0xfadfbeb3dabe2d3b, named: 0xfb62c8394c2f1907, ids: 0x895057e0154d8869 };
    heavy qcd_gse_all_L3: Row { diagrams: 2627, topologies: 72, assignments: 2627, inverse_symmetry: (4427, 2), weights: (1997, 6), symmetry_factors: &[(1, 1871), (2, 626), (4, 102), (6, 15), (8, 10), (12, 3)], content: 0x6b52ae23066e5db5, numerators: 0x8f9ebf306d3c237d, named: 0x79cae111974fc394, ids: 0x39d18f9226913964 };
    fast qcd_tad_L2: Row { diagrams: 125, topologies: 6, assignments: 125, inverse_symmetry: (2383, 24), weights: (1207, 24), symmetry_factors: &[(1, 77), (2, 42), (4, 4), (6, 1), (8, 1)], content: 0x643110e1e0436869, numerators: 0x2182d002f5588532, named: 0x3682ad2bef7e8907, ids: 0x5d1a73141b37b5ef };
    heavy qcd_tad_L3: Row { diagrams: 3490, topologies: 46, assignments: 3490, inverse_symmetry: (124199, 48), weights: (-30613, 48), symmetry_factors: &[(1, 1883), (2, 1247), (3, 7), (4, 271), (6, 29), (8, 43), (12, 5), (16, 4), (48, 1)], content: 0x928a721d193787c7, numerators: 0x969a39ce5c58b16f, named: 0xe7f788851336165c, ids: 0xa7f746480b1ecc18 };
    fast qcd_vac_L2: Row { diagrams: 45, topologies: 3, assignments: 45, inverse_symmetry: (191, 6), weights: (107, 6), symmetry_factors: &[(1, 21), (2, 21), (8, 2), (12, 1)], content: 0x2accde8f07c2ced8, numerators: 0x4d8e0a97556484ee, named: 0x59d4c7daa0883315, ids: 0xf3bf59ff814c96a1 };
    fast qcd_vac_L3: Row { diagrams: 649, topologies: 12, assignments: 649, inverse_symmetry: (2417, 6), weights: (-107, 1), symmetry_factors: &[(1, 231), (2, 287), (3, 7), (4, 84), (6, 14), (8, 18), (12, 1), (16, 4), (24, 1), (48, 2)], content: 0xb407706ecfa6f039, numerators: 0xc6eac1820d3d3ab7, named: 0x2112fe7f3e3ec16f, ids: 0x4a46bf7bd28feb58 };
    heavy qcd_vac_L4: Row { diagrams: 14017, topologies: 73, assignments: 14017, inverse_symmetry: (2597681, 288), weights: (284153, 288), symmetry_factors: &[(1, 5698), (2, 5383), (3, 154), (4, 1894), (6, 189), (8, 483), (12, 79), (16, 85), (24, 21), (32, 14), (48, 13), (72, 2), (128, 1), (384, 1)], content: 0x39984039ef0665b1, numerators: 0x1d29811dc3205779, named: 0xae16b31a96c8d24a, ids: 0xfd7cf5edf27cf381 };
    fast qcd_vac1pi_L4: Row { diagrams: 628, topologies: 26, assignments: 628, inverse_symmetry: (11465, 36), weights: (446, 9), symmetry_factors: &[(1, 154), (2, 217), (3, 56), (4, 101), (6, 28), (8, 48), (12, 8), (16, 8), (24, 2), (32, 2), (48, 3), (72, 1)], content: 0x1ae31d1e9df2fa7c, numerators: 0x8056df3a52c741ef, named: 0x9af9494af0a58f17, ids: 0xcb6b2d23d49573d1 };
    heavy qcd_vac1pi_L5: Row { diagrams: 9889, topologies: 166, assignments: 9889, inverse_symmetry: (7313267, 1152), weights: (227027, 1152), symmetry_factors: &[(1, 4165), (2, 3455), (4, 1494), (6, 49), (8, 472), (12, 46), (16, 159), (24, 11), (32, 22), (48, 6), (64, 4), (96, 2), (128, 3), (144, 1)], content: 0x25da5b1f7bcbb040, numerators: 0xf80bfb8fd9a54875, named: 0x4dfc72054c772df5, ids: 0x68f8fcac075cf35b };
    fast qcd_gggg_sym_L1: Row { diagrams: 123, topologies: 25, assignments: 123, inverse_symmetry: (147, 2), weights: (-224, 1), symmetry_factors: &[(1, 37), (2, 62), (4, 20), (8, 4)], content: 0x84b9e7a0bcfc09a1, numerators: 0xaeccb242d0aae73e, named: 0xcaf3ec65bb4b77c0, ids: 0xa797483cc898596b };
    heavy qcd_gggg_identical_L1: Row { diagrams: 314, topologies: 55, assignments: 314, inverse_symmetry: (294, 1), weights: (-224, 1), symmetry_factors: &[(1, 274), (2, 40)], content: 0x5589efce8dac4b10, numerators: 0x8b23170b9f0930ac, named: 0xa83f08da27fc45a4, ids: 0x19ccb95e882bbda8 };
    heavy qcd_gggg_sign_L1: Row { diagrams: 314, topologies: 55, assignments: 314, inverse_symmetry: (294, 1), weights: (-224, 1), symmetry_factors: &[(1, 274), (2, 40)], content: 0x5589efce8dac4b10, numerators: 0x8b23170b9f0930ac, named: 0xa83f08da27fc45a4, ids: 0x19ccb95e882bbda8 };
    heavy qcd_gggg_scalar_L1: Row { diagrams: 314, topologies: 55, assignments: 314, inverse_symmetry: (294, 1), weights: (-224, 1), symmetry_factors: &[(1, 274), (2, 40)], content: 0x5589efce8dac4b10, numerators: 0x8b23170b9f0930ac, named: 0xa83f08da27fc45a4, ids: 0x19ccb95e882bbda8 };
    fast qcd_gggg_ghost_filter_L1: Row { diagrams: 277, topologies: 55, assignments: 277, inverse_symmetry: (257, 1), weights: (-187, 1), symmetry_factors: &[(1, 237), (2, 40)], content: 0x90a1ce06e025a6f5, numerators: 0xd246d6953cccd7b2, named: 0xbd140c654dd3a59f, ids: 0xda3302c00009cd6d };
    fast qcd_gggg_ghost_veto_L1: Row { diagrams: 277, topologies: 55, assignments: 277, inverse_symmetry: (257, 1), weights: (-187, 1), symmetry_factors: &[(1, 237), (2, 40)], content: 0x90a1ce06e025a6f5, numerators: 0xd246d6953cccd7b2, named: 0xbd140c654dd3a59f, ids: 0xda3302c00009cd6d };
    fast ym_g6_L0: Row { diagrams: 220, topologies: 220, assignments: 220, inverse_symmetry: (220, 1), weights: (220, 1), symmetry_factors: &[(1, 220)], content: 0xe166545bc76a8cd8, numerators: 0xc742a6c3a2526c64, named: 0xa09f9df2d844b798, ids: 0x4a0b7e227d7ace53 };
    heavy ym_g7_L0: Row { diagrams: 2485, topologies: 2485, assignments: 2485, inverse_symmetry: (2485, 1), weights: (2485, 1), symmetry_factors: &[(1, 2485)], content: 0x057203fcdeaf182e, numerators: 0xdb59060eb8d155e8, named: 0x825ef5b96a66dc8d, ids: 0x54cd7d6e49c55438 };
    heavy ym_g8_L0: Row { diagrams: 34300, topologies: 34300, assignments: 34300, inverse_symmetry: (34300, 1), weights: (34300, 1), symmetry_factors: &[(1, 34300)], content: 0x0d8cd8312f854d8b, numerators: 0x4be08c2dd2eb4a1e, named: 0xe921e3ce642cddae, ids: 0xa9980ccebbd89562 };
    heavy ym_gse_L4: Row { diagrams: 2571, topologies: 666, assignments: 2571, inverse_symmetry: (81653, 48), weights: (-8113, 16), symmetry_factors: &[(1, 1139), (2, 889), (4, 402), (6, 17), (8, 100), (12, 14), (16, 9), (24, 1)], content: 0xf0b98dad15d745b1, numerators: 0x6bb69664d65cdbbc, named: 0x24757abcc9b9d2ec, ids: 0x0074f4d0f4b0cda4 };
    heavy ym_gse_L5: Row { diagrams: 53201, topologies: 9892, assignments: 53201, inverse_symmetry: (9957739, 288), weights: (-2104793, 288), symmetry_factors: &[(1, 22781), (2, 18577), (3, 2), (4, 8421), (6, 315), (8, 2411), (12, 248), (16, 349), (24, 72), (32, 19), (36, 1), (48, 3), (72, 2)], content: 0x8da6be7bb6b31c5b, numerators: 0xf988e70b630fac54, named: 0x81b24addd62ad96f, ids: 0x683c20a191922cf0 };
    fast ym_ggg_zero_color_L3: Row { diagrams: 1217, topologies: 469, assignments: 1340, inverse_symmetry: (3583, 4), weights: (-1161, 4), symmetry_factors: &[(1, 649), (2, 424), (4, 132), (6, 6), (8, 6)], content: 0x19b54d6ef892c24e, numerators: 0xae5ed16f90c02201, named: 0x4d11ccd9e7c3f68d, ids: 0x1ed193f8aeb76d2f };
    fast ym_vac_L5: Row { diagrams: 381, topologies: 91, assignments: 381, inverse_symmetry: (95437, 576), weights: (-19595, 576), symmetry_factors: &[(1, 82), (2, 110), (4, 73), (6, 4), (8, 54), (12, 9), (16, 28), (24, 3), (32, 8), (48, 4), (64, 2), (96, 1), (128, 2), (144, 1)], content: 0xf7c775391f48c05c, numerators: 0xf6c416d93938a0bc, named: 0xcc1071b23d780180, ids: 0x41ea11f42e0c80b0 };
    fast sm_eemm_L0: Row { diagrams: 4, topologies: 1, assignments: 4, inverse_symmetry: (4, 1), weights: (-4, 1), symmetry_factors: &[(1, 4)], content: 0x97af00ae91ef62c4, numerators: 0xc030c29958e57000, named: 0x28df99f11af66fba, ids: 0x91a782bcdd47cb2a };
    fast sm_eemm_L1: Row { diagrams: 464, topologies: 10, assignments: 464, inverse_symmetry: (925, 2), weights: (-205, 2), symmetry_factors: &[(1, 461), (2, 3)], content: 0x32024a5907d0fe7a, numerators: 0x1f962ecbd0199088, named: 0xe088f8b39ffe8929, ids: 0xa1e6a4f3cf7051f9 };
    heavy sm_eemm_L2: Row { diagrams: 81586, topologies: 160, assignments: 81586, inverse_symmetry: (486455, 6), weights: (26947, 6), symmetry_factors: &[(1, 80580), (2, 978), (4, 26), (6, 2)], content: 0xb858238d81f548bf, numerators: 0xd6b7c232c4c96640, named: 0xf7669cdbae2ed504, ids: 0xa7763c7a1fb23595 };
    heavy sm_eemm_identical_L1: Row { diagrams: 412, topologies: 10, assignments: 464, inverse_symmetry: (821, 2), weights: (-277, 2), symmetry_factors: &[(1, 409), (2, 3)], content: 0xb1581340d4b86f24, numerators: 0x21515b5976c706a1, named: 0xb60f369359601bab, ids: 0x406fcac875016fbb };
    heavy sm_eemm_sign_L1: Row { diagrams: 400, topologies: 10, assignments: 464, inverse_symmetry: (797, 2), weights: (-301, 2), symmetry_factors: &[(1, 397), (2, 3)], content: 0x3de986f3be431158, numerators: 0x9c6877c528487c8c, named: 0xb6f8b6c32f1dce1e, ids: 0xbc1c8afb96166bb3 };
    heavy sm_eemm_scalar_L1: Row { diagrams: 400, topologies: 10, assignments: 464, inverse_symmetry: (797, 2), weights: (-301, 2), symmetry_factors: &[(1, 397), (2, 3)], content: 0x3de986f3be431158, numerators: 0x9c6877c528487c8c, named: 0xb6f8b6c32f1dce1e, ids: 0xbc1c8afb96166bb3 };
    fast sm_ee4f_L0: Row { diagrams: 44, topologies: 7, assignments: 44, inverse_symmetry: (44, 1), weights: (-44, 1), symmetry_factors: &[(1, 44)], content: 0x3e3c8eedad8d3f82, numerators: 0x9f595431d746a8ed, named: 0x049e1aa93d1c2772, ids: 0x9190a3b6de2a021a };
    heavy sm_ee4f_L1: Row { diagrams: 15296, topologies: 322, assignments: 15296, inverse_symmetry: (15278, 1), weights: (-6946, 1), symmetry_factors: &[(1, 15260), (2, 36)], content: 0xe2b566a2ff0632d5, numerators: 0x04501e488fa99a50, named: 0x3a093a2587e658bd, ids: 0x26c8449dd7488b08 };
    fast sm_eeww_L0: Row { diagrams: 4, topologies: 2, assignments: 4, inverse_symmetry: (4, 1), weights: (-4, 1), symmetry_factors: &[(1, 4)], content: 0x7477c6f9f9a39d73, numerators: 0x0098a2a731e2a6fb, named: 0x48249b27b144364c, ids: 0xf65454f1b8b1a032 };
    fast sm_eeww_L1: Row { diagrams: 981, topologies: 23, assignments: 981, inverse_symmetry: (978, 1), weights: (60, 1), symmetry_factors: &[(1, 975), (2, 6)], content: 0x6cd8e6e28f862b37, numerators: 0x1512d7ec0e3d54fa, named: 0xcc0c4edea760d5c9, ids: 0xdf39ae7ba47e78e3 };
    fast sm_ggtt_L1: Row { diagrams: 417, topologies: 32, assignments: 417, inverse_symmetry: (412, 1), weights: (-50, 1), symmetry_factors: &[(1, 407), (2, 10)], content: 0x0d9ce0095c6333b5, numerators: 0xff2fe64f7679a6c7, named: 0x0ca4b550cf9ebd25, ids: 0x0145b791db58d872 };
    fast sm_ggttg_L0: Row { diagrams: 16, topologies: 16, assignments: 16, inverse_symmetry: (16, 1), weights: (16, 1), symmetry_factors: &[(1, 16)], content: 0xeb9e3621b43c55e4, numerators: 0xc5c10762f708dba0, named: 0x1e50e6944663b148, ids: 0xfaacbb5903d5fcab };
    heavy sm_ggttg_L1: Row { diagrams: 3444, topologies: 322, assignments: 3444, inverse_symmetry: (3394, 1), weights: (-664, 1), symmetry_factors: &[(1, 3344), (2, 100)], content: 0x0f3d97ecdbc07803, numerators: 0x22ed8b171c1c1fd2, named: 0x13493b34f3aee8eb, ids: 0xaac450e707cb326d };
    fast sm_hse_L1: Row { diagrams: 20, topologies: 1, assignments: 20, inverse_symmetry: (37, 2), weights: (-11, 2), symmetry_factors: &[(1, 17), (2, 3)], content: 0xf75c143048b477e4, numerators: 0x15ad0a8b14539ed5, named: 0xa285d2d65d8ee9d4, ids: 0x6de1b7fe0cca2268 };
    fast sm_hse_L2: Row { diagrams: 1452, topologies: 7, assignments: 1452, inverse_symmetry: (16823, 12), weights: (-7549, 12), symmetry_factors: &[(1, 1358), (2, 82), (4, 11), (6, 1)], content: 0x9786489eef80ecc1, numerators: 0x1925e356b9ecadde, named: 0x10744c9fd7a95b29, ids: 0xd23348e1347ccd2f };
    fast sm_ase_L2: Row { diagrams: 984, topologies: 7, assignments: 984, inverse_symmetry: (984, 1), weights: (-504, 1), symmetry_factors: &[(1, 984)], content: 0x7155c6ab903eef9c, numerators: 0x7156ca870cbc88e2, named: 0xa1e46ff14b627de1, ids: 0x3d7366dbbeb2ce7c };
    fast sm_eemm_qcd0_L1: Row { diagrams: 464, topologies: 10, assignments: 464, inverse_symmetry: (925, 2), weights: (-205, 2), symmetry_factors: &[(1, 461), (2, 3)], content: 0x32024a5907d0fe7a, numerators: 0x1f962ecbd0199088, named: 0xe088f8b39ffe8929, ids: 0xa1e6a4f3cf7051f9 };
    heavy sm_eemm_qcd0_L2: Row { diagrams: 80722, topologies: 160, assignments: 80722, inverse_symmetry: (481271, 6), weights: (28675, 6), symmetry_factors: &[(1, 79716), (2, 978), (4, 26), (6, 2)], content: 0x74afb5046a18d92d, numerators: 0x7be8b1ae6036f6c0, named: 0x03cd896a8f7ad2aa, ids: 0xdf426aac3f6d7f53 };
    fast sm_uudd_qed2_L1: Row { diagrams: 186, topologies: 17, assignments: 186, inverse_symmetry: (371, 2), weights: (-71, 2), symmetry_factors: &[(1, 185), (2, 1)], content: 0xc2be355dead4cad9, numerators: 0x6f813d7c28e2b78e, named: 0xec5735021659d1be, ids: 0x2087651fc4a2b3d4 };
    heavy sm_uudd_qed2_L2: Row { diagrams: 5461, topologies: 230, assignments: 5461, inverse_symmetry: (64169, 12), weights: (2803, 12), symmetry_factors: &[(1, 5236), (2, 221), (4, 3), (6, 1)], content: 0x9bfe72045f37142f, numerators: 0x8dd07baa70017f5c, named: 0xdada4f9094338015, ids: 0x8d40bb63c41eaa13 };
    fast ew_eemm_L1: Row { diagrams: 464, topologies: 10, assignments: 464, inverse_symmetry: (925, 2), weights: (-205, 2), symmetry_factors: &[(1, 461), (2, 3)], content: 0x0f8ece410453a834, numerators: 0xbab7063bbe4f516e, named: 0xd01e5908e249eec3, ids: 0x98f29369da185d5c };
    heavy ew_eemm_L2: Row { diagrams: 80722, topologies: 160, assignments: 80722, inverse_symmetry: (481271, 6), weights: (28675, 6), symmetry_factors: &[(1, 79716), (2, 978), (4, 26), (6, 2)], content: 0x77db78f8fc1fa24b, numerators: 0x0e37193fa8d3e4f3, named: 0x156bf7b516e462e3, ids: 0x58915abecd683c01 };
    fast ct_phi3_2pt_L1: Row { diagrams: 4, topologies: 1, assignments: 4, inverse_symmetry: (2, 1), weights: (2, 1), symmetry_factors: &[(2, 4)], content: 0x792c2689f9b727df, numerators: 0x094dd49c998c2915, named: 0x59fed4ad1262d0a7, ids: 0x247d40d238f195f1 };
    fast ct_qcd_gggg_L1: Row { diagrams: 1607, topologies: 55, assignments: 1607, inverse_symmetry: (2883, 2), weights: (-1549, 2), symmetry_factors: &[(1, 1276), (2, 331)], content: 0x762b4965ba414c96, numerators: 0x15e5be7d79f91362, named: 0xd1297574c1a2f594, ids: 0xcc8c4212ee546ab6 };
    fast ct_qcd_uugg_L1: Row { diagrams: 864, topologies: 32, assignments: 864, inverse_symmetry: (802, 1), weights: (-130, 1), symmetry_factors: &[(1, 740), (2, 124)], content: 0xda6120bec6bc2fba, numerators: 0x6943e75f0c6ffa6b, named: 0xcd803eade0fcba29, ids: 0xb3912abc03cca496 };
    fast ct_phi3_2pt_tad_L2: Row { diagrams: 148, topologies: 10, assignments: 148, inverse_symmetry: (50, 1), weights: (50, 1), symmetry_factors: &[(1, 4), (2, 44), (4, 92), (8, 8)], content: 0xf5122b0d42fad77e, numerators: 0xb1c2ba48ec6c4558, named: 0x2d384ebf47c64577, ids: 0x6cdf274d98c848ce };
    fast ct_phi3_vac_L2: Row { diagrams: 6, topologies: 2, assignments: 6, inverse_symmetry: (5, 6), weights: (5, 6), symmetry_factors: &[(4, 1), (6, 1), (8, 2), (12, 2)], content: 0x9dad3c92417664f1, numerators: 0xf57c18fe6786fb79, named: 0x0814e18440d40ff7, ids: 0x9e59d4664215d958 };
    fast ct_phi3_vac_L3: Row { diagrams: 42, topologies: 5, assignments: 42, inverse_symmetry: (5, 1), weights: (5, 1), symmetry_factors: &[(4, 7), (6, 2), (8, 17), (16, 10), (24, 2), (48, 4)], content: 0x59da4aa68524faa8, numerators: 0xcadc67ebf2b44f13, named: 0x45e1c5d3b0e14d48, ids: 0xceb477ab49af8581 };
    fast ct_phi3_vac_L4: Row { diagrams: 505, topologies: 17, assignments: 505, inverse_symmetry: (1105, 18), weights: (1105, 18), symmetry_factors: &[(1, 1), (2, 17), (4, 76), (6, 1), (8, 161), (12, 6), (16, 153), (24, 1), (32, 70), (36, 1), (48, 6), (64, 6), (72, 2), (128, 4)], content: 0xb78846c8c280e0f1, numerators: 0xc0711b1f8a34712b, named: 0xb5db103e0dc402b8, ids: 0xcd4c58688c00b527 };
    fast ct_qcd_vac_L2: Row { diagrams: 68, topologies: 3, assignments: 68, inverse_symmetry: (1103, 24), weights: (479, 24), symmetry_factors: &[(1, 29), (2, 32), (4, 1), (6, 1), (8, 3), (12, 2)], content: 0x03b72965f5ee406d, numerators: 0xb24bc71ff0ea4134, named: 0xaff30af9d3a7ec43, ids: 0xbc728af284e8f8c0 };
    fast ct_qcd_vac_L3: Row { diagrams: 1816, topologies: 12, assignments: 1816, inverse_symmetry: (6341, 6), weights: (-321, 2), symmetry_factors: &[(1, 549), (2, 826), (3, 16), (4, 293), (6, 34), (8, 74), (12, 4), (16, 13), (24, 2), (48, 5)], content: 0x3276c8f538ccd019, numerators: 0xfc65f46820dfcb55, named: 0x36a84cb0f6d034c1, ids: 0xcbc0eae08c7c2d9e };
    fast xs_qed_eemm_L1: Row { diagrams: 1, topologies: 17, assignments: 34, inverse_symmetry: (1, 1), weights: (-1, 1), symmetry_factors: &[(1, 1)], content: 0x831ae534b022fd0f, numerators: 0x414e2a7a954beae8, named: 0xf40bfdc791015105, ids: 0xedd739fe2aef9d55 };
    fast xs_qed_eemm_L2: Row { diagrams: 30, topologies: 157, assignments: 714, inverse_symmetry: (30, 1), weights: (4, 1), symmetry_factors: &[(1, 30)], content: 0xb9f837e5d32b7da2, numerators: 0xf889b37c1fd93143, named: 0xc07ce8249c551fe4, ids: 0xc6537de685c0ec01 };
    fast xs_qed_eemm_L3: Row { diagrams: 824, topologies: 1536, assignments: 17448, inverse_symmetry: (824, 1), weights: (94, 1), symmetry_factors: &[(1, 824)], content: 0xf4cf4eb58949379f, numerators: 0xba0abec98e1643f4, named: 0x8a09cdc7795946a1, ids: 0xc3905035e4cb6566 };
    fast xs_qed_eemm_identical_L2: Row { diagrams: 29, topologies: 157, assignments: 714, inverse_symmetry: (29, 1), weights: (4, 1), symmetry_factors: &[(1, 29)], content: 0x5d1fe7a117ff509c, numerators: 0xa60df38a6b8079e3, named: 0x27c858e2a7c13cf2, ids: 0xcd1abf37940d48cf };
    fast xs_qed_eemm_sign_L2: Row { diagrams: 25, topologies: 157, assignments: 714, inverse_symmetry: (25, 1), weights: (8, 1), symmetry_factors: &[(1, 25)], content: 0x63744d0fca0e8182, numerators: 0x3f07bb2036928774, named: 0xce4a836c8950763d, ids: 0x52893e0efe85f881 };
    fast xs_qed_eemm_scalar_L2: Row { diagrams: 25, topologies: 157, assignments: 714, inverse_symmetry: (25, 1), weights: (8, 1), symmetry_factors: &[(1, 25)], content: 0x63744d0fca0e8182, numerators: 0x3f07bb2036928774, named: 0xce4a836c8950763d, ids: 0x52893e0efe85f881 };
    fast xs_qed_eedd_L1: Row { diagrams: 1, topologies: 17, assignments: 34, inverse_symmetry: (1, 1), weights: (-1, 1), symmetry_factors: &[(1, 1)], content: 0xb467d6be7a12aefa, numerators: 0xd3ad2f3a0802b6ab, named: 0xdd30b2e206f30267, ids: 0x58ebcb07ba6255d3 };
    fast xs_qed_eedd_L2: Row { diagrams: 30, topologies: 157, assignments: 714, inverse_symmetry: (30, 1), weights: (4, 1), symmetry_factors: &[(1, 30)], content: 0x34da54b27fe87f5f, numerators: 0xb9ecaeaf07fc1409, named: 0x32f83101cc09f10e, ids: 0xfba0be1b20d86887 };
    fast xs_qcdqed_addx_canonical_scalar_lr_L3: Row { diagrams: 81, topologies: 25, assignments: 1410, inverse_symmetry: (159, 2), weights: (-2733, 2), symmetry_factors: &[(1, 78), (2, 3)], content: 0x69c8dc76fef90cff, numerators: 0x2171a3667ee5cd75, named: 0x4cda41364b139b0f, ids: 0xa1b36d1cbc7907b1 };
    fast xs_qed_eeaa_L2: Row { diagrams: 96, topologies: 157, assignments: 714, inverse_symmetry: (96, 1), weights: (-48, 1), symmetry_factors: &[(1, 96)], content: 0x0dd5a42e8eebc8fd, numerators: 0x9cb08607defc17ed, named: 0x366aa3718d18ebb7, ids: 0x9d68f748335a7cfd };
    fast xs_qed_aaee_L2: Row { diagrams: 248, topologies: 75, assignments: 3456, inverse_symmetry: (248, 1), weights: (176, 1), symmetry_factors: &[(1, 248)], content: 0xca5f6dd16652c733, numerators: 0x551e0aaef91b8ebd, named: 0xf9323234825da567, ids: 0x0ccc891930b8d526 };
    fast xs_qed_aaee_sym_L2: Row { diagrams: 124, topologies: 75, assignments: 3456, inverse_symmetry: (124, 1), weights: (176, 1), symmetry_factors: &[(1, 124)], content: 0x1349554251a19250, numerators: 0x00647b0e79ed45e4, named: 0x4dee215409cbdf25, ids: 0x91e367b69f3f8408 };
    fast xs_qed_aaee_lr_L2: Row { diagrams: 128, topologies: 75, assignments: 3456, inverse_symmetry: (128, 1), weights: (176, 1), symmetry_factors: &[(1, 128)], content: 0x63a10f4eb019363f, numerators: 0x0f26f20ce441db62, named: 0x1d83398457b6be45, ids: 0xd3cf07409ded84c8 };
    fast xs_qed_aaee_sym_lr_L2: Row { diagrams: 66, topologies: 75, assignments: 3456, inverse_symmetry: (66, 1), weights: (176, 1), symmetry_factors: &[(1, 66)], content: 0xf35464a1f9b137ab, numerators: 0x56962062d4992d47, named: 0x20fb8a9469c01eba, ids: 0x8733abfe98b4c565 };
    fast xs_qed_eeee_L1: Row { diagrams: 4, topologies: 17, assignments: 34, inverse_symmetry: (4, 1), weights: (0, 1), symmetry_factors: &[(1, 4)], content: 0x29f20710d0fbfbd6, numerators: 0x7734a2de85dd54c9, named: 0x7044ad165b20a02d, ids: 0xfe0da547942d4483 };
    fast xs_qed_eeee_L2: Row { diagrams: 120, topologies: 157, assignments: 714, inverse_symmetry: (120, 1), weights: (0, 1), symmetry_factors: &[(1, 120)], content: 0x39fb25e9a8dad79c, numerators: 0xefede5aa7ded4ee1, named: 0xf1065c757eb41000, ids: 0x3cd3ebae4a2c6d84 };
    fast xs_qed_eeee_1pi_L1: Row { diagrams: 1, topologies: 3, assignments: 4, inverse_symmetry: (1, 1), weights: (-1, 1), symmetry_factors: &[(1, 1)], content: 0x8686eb17d2b0f293, numerators: 0x1fa84d9ad4fdf0b0, named: 0xf5ac9fd01b9eabd7, ids: 0xf777e735b39d93bf };
    fast xs_qed_eeee_1pi_L2: Row { diagrams: 31, topologies: 36, assignments: 116, inverse_symmetry: (31, 1), weights: (13, 1), symmetry_factors: &[(1, 31)], content: 0xfb7f9ca3ebc6387f, numerators: 0x2b862f689f2f40b7, named: 0x9bcad8c60531e4d8, ids: 0x35c2245f6a859c80 };
    fast xs_sm_eemm_L1: Row { diagrams: 16, topologies: 17, assignments: 928, inverse_symmetry: (16, 1), weights: (-16, 1), symmetry_factors: &[(1, 16)], content: 0x9ad7451811ae86e7, numerators: 0x28f638cd79c6f105, named: 0x6aa241cf0ee01c70, ids: 0x27354d61e6800e7c };
    fast xs_sm_eemm_L2: Row { diagrams: 3392, topologies: 230, assignments: 163172, inverse_symmetry: (3380, 1), weights: (-628, 1), symmetry_factors: &[(1, 3368), (2, 24)], content: 0xaa0f6d7c7de52354, numerators: 0x89c1d21715e7ecc2, named: 0xc17cd11d35299b55, ids: 0x232d14193f0d1b4d };
    fast xs_sm_uudd_L1: Row { diagrams: 49, topologies: 17, assignments: 1652, inverse_symmetry: (49, 1), weights: (-9, 1), symmetry_factors: &[(1, 49)], content: 0x8d61c6602cd25421, numerators: 0xd659c5788c5a03d8, named: 0x7e4542338ac2388f, ids: 0x581466731d283192 };
    fast xs_qcd_gggg_L1: Row { diagrams: 10, topologies: 55, assignments: 314, inverse_symmetry: (8, 1), weights: (8, 1), symmetry_factors: &[(1, 6), (2, 4)], content: 0x2748a62442b0c3cc, numerators: 0xcd8de6d6e59f1c63, named: 0x17da1ea742d3ec86, ids: 0xe2e7018b7e154d23 };
    fast xs_qcd_gggg_sym_L1: Row { diagrams: 10, topologies: 55, assignments: 314, inverse_symmetry: (8, 1), weights: (8, 1), symmetry_factors: &[(1, 6), (2, 4)], content: 0x2748a62442b0c3cc, numerators: 0xcd8de6d6e59f1c63, named: 0x17da1ea742d3ec86, ids: 0xe2e7018b7e154d23 };
    fast xs_qcd_gggg_L2: Row { diagrams: 1228, topologies: 840, assignments: 15253, inverse_symmetry: (1040, 1), weights: (-808, 1), symmetry_factors: &[(1, 868), (2, 328), (4, 32)], content: 0xf115ea82cadfaf57, numerators: 0xf9433aaf493303dd, named: 0x9612c5c639e9eb3c, ids: 0x09059151749ab3a4 };
    fast xs_qcd_gguu_L1: Row { diagrams: 9, topologies: 55, assignments: 314, inverse_symmetry: (9, 1), weights: (-9, 1), symmetry_factors: &[(1, 9)], content: 0xc6a7c47bd2905b4d, numerators: 0xc636674a87ef4b69, named: 0x967e2026a5942757, ids: 0x2ddf4705c9d52678 };
    fast xs_qcd_gguu_L2: Row { diagrams: 558, topologies: 840, assignments: 15253, inverse_symmetry: (528, 1), weights: (210, 1), symmetry_factors: &[(1, 498), (2, 60)], content: 0x432631dcbba97715, numerators: 0x235e65e21bf5aed3, named: 0x8006fa426e96663c, ids: 0xef44682c6ce8403a };
    fast xs_qcd_gguu_sym_L1: Row { diagrams: 5, topologies: 55, assignments: 314, inverse_symmetry: (5, 1), weights: (-9, 1), symmetry_factors: &[(1, 5)], content: 0x09e371568eb58f32, numerators: 0xfa6132753102989a, named: 0x57bee2bf0f18e2c5, ids: 0xde71f8568766e9f4 };
    fast xs_qcd_gguu_1pi_L1: Row { diagrams: 4, topologies: 12, assignments: 54, inverse_symmetry: (4, 1), weights: (-4, 1), symmetry_factors: &[(1, 4)], content: 0xb8787afbc1ba43bd, numerators: 0xdf9c345056d3941f, named: 0x2dec9685df5b0e1c, ids: 0x822a3b576554f53b };
    fast sm_uudd_qcd2_qed2_L1: Row { diagrams: 168, topologies: 17, assignments: 168, inverse_symmetry: (168, 1), weights: (-32, 1), symmetry_factors: &[(1, 168)], content: 0xee30822506245d6f, numerators: 0xb2ee674f09c267dd, named: 0xac4f8482fcbf9e29, ids: 0xb151dae9858525cc };
    fast sm_uudd_qcd3_L1: Row { diagrams: 18, topologies: 10, assignments: 18, inverse_symmetry: (35, 2), weights: (-7, 2), symmetry_factors: &[(1, 17), (2, 1)], content: 0xb76a6c30de713663, numerators: 0x8cbde7475793d5fa, named: 0x9bb9a2a0c329ba0a, ids: 0x6540c51587a5e3b1 };
    fast sm_eemm_qed4_L0to1: Row { diagrams: 464, topologies: 10, assignments: 464, inverse_symmetry: (925, 2), weights: (-205, 2), symmetry_factors: &[(1, 461), (2, 3)], content: 0x32024a5907d0fe7a, numerators: 0x1f962ecbd0199088, named: 0xe088f8b39ffe8929, ids: 0xa1e6a4f3cf7051f9 };
    fast sm_eemm_floop0_L1: Row { diagrams: 317, topologies: 10, assignments: 317, inverse_symmetry: (631, 2), weights: (-499, 2), symmetry_factors: &[(1, 314), (2, 3)], content: 0x156e9a7d3ab82ece, numerators: 0x98cb91228097e922, named: 0x3356010bf4da4ed4, ids: 0x9daa1bb29c9c73ae };
    fast qcd_gggg_floop1_L1: Row { diagrams: 222, topologies: 55, assignments: 222, inverse_symmetry: (222, 1), weights: (-222, 1), symmetry_factors: &[(1, 222)], content: 0xb72175978408ff0d, numerators: 0x8d2696d91175cb05, named: 0x6534436d74177ab8, ids: 0x0c9a9ab09256e03e };
    fast qcd_gse_all_floop1_dfilter_L2: Row { diagrams: 55, topologies: 8, assignments: 55, inverse_symmetry: (95, 2), weights: (-55, 2), symmetry_factors: &[(1, 40), (2, 15)], content: 0x023e3076fdcd452c, numerators: 0x4442e72473c5a8d4, named: 0x52af04ab20671100, ids: 0x5f2bb4d18fa25f53 };
    fast sm_eemm_floop1_tfilter_L1: Row { diagrams: 131, topologies: 10, assignments: 131, inverse_symmetry: (131, 1), weights: (131, 1), symmetry_factors: &[(1, 131)], content: 0xe429b2e86ed27f62, numerators: 0xddae1a9f06d247cd, named: 0x62f39a67a32cde57, ids: 0x7163d47096d597d4 };
    fast qed_ase_floop2_L3: Row { diagrams: 405, topologies: 10, assignments: 405, inverse_symmetry: (405, 1), weights: (405, 1), symmetry_factors: &[(1, 405)], content: 0xcc52f406bf3b69a3, numerators: 0x1511366e93ba60c7, named: 0x385200bf743f5f22, ids: 0x6daf1e85e33ce62c };
    fast ctorder_qcd_gggg_L1: Row { diagrams: 544, topologies: 55, assignments: 544, inverse_symmetry: (492, 1), weights: (-292, 1), symmetry_factors: &[(1, 440), (2, 104)], content: 0x7c6df59b5530d1bb, numerators: 0xd2c824fd16daccf9, named: 0x469e75784d6787ef, ids: 0xeb5e38c9891720f9 };
    fast ctorder_qcd_uugg_L1: Row { diagrams: 268, topologies: 32, assignments: 268, inverse_symmetry: (251, 1), weights: (13, 1), symmetry_factors: &[(1, 234), (2, 34)], content: 0x48bb214770b0c2ff, numerators: 0x3a743bf033456b6f, named: 0x58e6b47dde75aa70, ids: 0x019e715c187af508 };
    fast ctorder_qcd_vac_L3: Row { diagrams: 1298, topologies: 12, assignments: 1298, inverse_symmetry: (18965, 24), weights: (-3859, 24), symmetry_factors: &[(1, 431), (2, 601), (3, 14), (4, 177), (6, 30), (8, 33), (12, 3), (16, 5), (24, 1), (48, 3)], content: 0x764333c2f8638072, numerators: 0x5cfcb7bc3387a0df, named: 0xe63e17d89f2ac9f8, ids: 0x74aeeea5e0eb56f4 };
    fast ctorder_phi3_vac_L4: Row { diagrams: 117, topologies: 17, assignments: 117, inverse_symmetry: (5525, 384), weights: (5525, 384), symmetry_factors: &[(2, 5), (4, 17), (8, 37), (12, 1), (16, 38), (32, 17), (64, 1), (128, 1)], content: 0x97fa220e063050c0, numerators: 0x1cb20ad83919649e, named: 0x042a0bd09417eaeb, ids: 0x7b8572ac486071f1 };
}

#[test]
fn oracle_rows_cover_every_case() {
    let cases: BTreeSet<_> = CASES.iter().map(|case| case.name).collect();
    let rows: BTreeSet<_> = ORACLE.iter().copied().collect();
    assert_eq!(cases, rows);
    assert_eq!(rows.len(), ORACLE.len(), "duplicate oracle rows");
    assert!(REFERENCE.iter().all(|name| cases.contains(name)));
}

fn is_ghost(model: &Model, diagram: &FeynmanDiagram) -> bool {
    diagram
        .edges()
        .any(|(_, _, edge)| model.particle_by_id(edge.particle).unwrap().is_ghost())
}

/// Fresh processes at each thread count register model and index owners in distinct orders.
/// Compare the original IDs and the complete graph, numerator and grouping payloads.
#[test]
fn ids_do_not_depend_on_threads_or_symbol_registration() {
    const CHILD: &str = "FEYNKIT_ORACLE_ID_CHILD";
    const RUN: [&str; 3] = ["qcd_uugg_L1", "sm_eemm_L1", "xs_qed_eemm_L2"];
    if let Ok(child) = env::var(CHILD) {
        let (threads, registration) = child.split_once(',').unwrap_or((&child, "ordinary"));
        // These names have no global initializer. Assert the actual registration order,
        // rather than assuming a preload changed the process-global symbol table.
        if registration == "reverse" {
            index_symbol!("feynkit_oracle_registration::b");
            index_symbol!("feynkit_oracle_registration::a");
            tensor_symbol!("feynkit_oracle_registration::B");
            tensor_symbol!("feynkit_oracle_registration::A");
        } else {
            index_symbol!("feynkit_oracle_registration::a");
            index_symbol!("feynkit_oracle_registration::b");
            tensor_symbol!("feynkit_oracle_registration::A");
            tensor_symbol!("feynkit_oracle_registration::B");
        }
        let a = index_symbol!("feynkit_oracle_registration::a");
        let b = index_symbol!("feynkit_oracle_registration::b");
        let first = tensor_symbol!("feynkit_oracle_registration::A");
        let second = tensor_symbol!("feynkit_oracle_registration::B");
        assert_eq!(a.get_id() < b.get_id(), registration != "reverse");
        assert_eq!(first.get_id() < second.get_id(), registration != "reverse");
        let vector = |head, index| {
            FunctionBuilder::new(head)
                .add_arg(Minkowski {}.new_rep(4).to_symbolic([Atom::var(index)]))
                .finish()
        };
        let tensor = NumeratorInterface::admit(vector(first, a) * vector(second, b), None).unwrap();
        let (expression, interface) = NumeratorInterface::export(&tensor);
        println!(
            "{CHILD} admitted {} {:?}",
            expression.to_canonical_string(),
            interface.map(|value| value.to_json())
        );
        if registration != "ordinary" {
            let mut owners = [
                symbols::hedge_index,
                symbols::vertex_index,
                symbols::edge_index,
            ];
            let mut models = [
                Model::phi_3_4,
                Model::yang_mills,
                Model::electroweak,
                Model::qcd_qed,
            ];
            if registration == "reverse" {
                owners.reverse();
                models.reverse();
            } else {
                assert_eq!(registration, "preload");
            }
            for owner in owners {
                owner();
            }
            for model in models {
                model();
            }
        }
        for name in RUN {
            let built = grouped(Case::named(name), threads.parse().unwrap());
            for diagram in built.iter() {
                println!(
                    "{CHILD} {name} {} {}",
                    diagram.name().expect("named oracle output"),
                    diagram.id().unwrap()
                );
            }
            let mut exact = Vec::new();
            Census::of(&built).write_exact_dump(&mut exact).unwrap();
            println!("{CHILD} {name} full {}", String::from_utf8(exact).unwrap());
        }
        return;
    }
    let test = "ids_do_not_depend_on_threads_or_symbol_registration";
    let reference = child_lines(test, CHILD, "1");
    assert!(reference.len() > 500);
    for threads in [1, 8, 32] {
        for registration in ["ordinary", "preload", "reverse"] {
            assert_eq!(
                child_lines(test, CHILD, &format!("{threads},{registration}")),
                reference,
                "threads={threads}, registration={registration}"
            );
        }
    }
}

/// Printed expressions follow Symbolica's symbol order, which must not depend on the generation
/// thread that first meets a coupling or an overall-factor head: fresh processes at 1 and at 32
/// threads print every numerator and overall factor identically. The test runs its own binary as
/// those processes.
#[test]
fn printed_numerators_do_not_depend_on_threads() {
    const CHILD: &str = "FEYNKIT_ORACLE_PRINT_CHILD";
    const RUN: [&str; 4] = [
        "qcd_uugg_L1",
        "sm_eemm_L1",
        "ym_ggg_zero_color_L3",
        "xs_qcdqed_addx_canonical_scalar_lr_L3",
    ];
    if let Ok(threads) = env::var(CHILD) {
        let threads = threads.parse().unwrap();
        for name in RUN {
            print_outputs(CHILD, name, &grouped(Case::named(name), threads));
        }
        print_outputs(
            CHILD,
            "ym_ggg_sampled_sign_subset_L3",
            &sampled_color_subset(threads),
        );
        return;
    }
    let test = "printed_numerators_do_not_depend_on_threads";
    let reference = child_lines(test, CHILD, "1");
    assert!(reference.len() > 500);
    for threads in [1, 8, 32] {
        assert_child_lines_eq(test, CHILD, &threads.to_string(), &reference);
    }
}

/// Cook the tensor-index payloads `owner(n, 1)` of the half-edge, edge and vertex owners for
/// `n < 64` in `order` (`generation` cooks none) and return the number of symbols registered
/// afterwards.
fn register_indices(order: &str) -> usize {
    let mut payloads = [
        symbols::hedge_index(),
        symbols::edge_index(),
        symbols::vertex_index(),
    ]
    .into_iter()
    .flat_map(|owner| (0..64).map(move |n| function!(owner, n, 1)))
    .collect::<Vec<_>>();
    match order {
        "generation" => payloads.clear(),
        "increasing" => {}
        "decreasing" => payloads.reverse(),
        "shuffled" => {
            // Fisher-Yates with a fixed linear congruential sequence.
            let mut state = 0x2545_f491_4f6c_dd1d_u64;
            for last in (1..payloads.len()).rev() {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                payloads.swap(last, (state >> 33) as usize % (last + 1));
            }
        }
        _ => panic!("unknown registration order {order}"),
    }
    // Native index cooking deliberately preserves Named indices after #209.
    // Explicit function encoding exercises the supported reversible aliases instead.
    let cooking = CookSettings::indices()
        .with_source_filter(CookSourceFilter::AnyFunction)
        .with_mode(CookMode::ReversibleEncoding);
    let mut registered = BTreeMap::new();
    for payload in &payloads {
        let AtomView::Fun(payload) = payload.as_view() else {
            unreachable!("index payloads are functions")
        };
        let cooked = cooking.cook_function(payload).unwrap();
        let AtomView::Var(variable) = cooked.as_view() else {
            panic!("cooked index must be a variable")
        };
        registered.insert(variable.get_symbol(), payload.as_view().to_owned());
        let head = tensor_symbol!("feynkit_oracle_registration::cooked_probe");
        let tensor = NumeratorInterface::admit(
            function!(head, Minkowski {}.new_rep(4).to_symbolic([cooked])),
            None,
        )
        .unwrap();
        assert_eq!(tensor.rank(), 1);
        assert_eq!(
            NumeratorInterface::export(&tensor).0,
            function!(
                head,
                Minkowski {}
                    .new_rep(4)
                    .to_symbolic([payload.as_view().to_owned()])
            )
        );
    }
    assert_eq!(
        registered.values().collect::<Vec<_>>(),
        payloads.iter().collect::<Vec<_>>(),
        "actual cooked index registration order"
    );
    State::symbol_iter().count()
}

/// Print the process-independent outputs of `name`, each line prefixed by
/// `prefix`: the zero-color count, every diagram's exported numerator and overall factor, and
/// every group's members with their ratios.
fn print_outputs(prefix: &str, name: &str, result: &BuiltDiagramSet) {
    println!(
        "{prefix} {name} zero {}",
        result.report().zero_numerator_count
    );
    for diagram in result.iter() {
        let (numerator, _) = NumeratorInterface::export(diagram.numerator().unwrap());
        println!(
            "{prefix} {name} {} {numerator} {}",
            diagram.name().expect("named oracle output"),
            diagram.overall_factor()
        );
    }
    let mut exact = Vec::new();
    Census::of(result).write_exact_dump(&mut exact).unwrap();
    println!("{prefix} {name} full {}", String::from_utf8(exact).unwrap());
    for group in result.groups() {
        let members = group
            .members
            .iter()
            .map(|member| format!("{}:{}", member.source_diagram, member.ratio))
            .collect::<Vec<_>>();
        println!("{prefix} {name} group {}", members.join(" "));
    }
}

/// A small witness from the full YM fixture keeps sampled-grouping registration checks cheap.
/// Seven pinned diagrams vanish by color algebra; the old grouped zero test misses some
/// under permuted registration. The other two pins exercise sampling of survivors.
/// Pins preserve the original visit-order witness identities through canonical naming.
/// The standalone filter is off, so only grouping can remove these seven zeros.
fn sampled_color_subset(threads: usize) -> BuiltDiagramSet {
    let case = Case::named("ym_ggg_zero_color_L3");
    let model = case.model();
    let run = Run::default().threads(threads);
    let built = case
        .request(&model)
        .generate(model.into(), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap()
        .select(
            &Selection::new().select_names([
                "D0748@0aaa8529eaf1bd62404d61bf3ad11db4",
                "D1278@8aae6d7167ee981f51ffbe98b51515bf",
                "D0738@159767ad78a3b1b9bef2ac106ce8e0a2",
                "D0834@bbd2935adc863bbc021341884daa3afb",
                "D0857@0fa589c1490a9b4580da630ca69296fc",
                "D1114@e9204c359f7b6cdf4ed240419617268e",
                "D1147@e5de5e382b63365f41648d065266d4f8",
                "D0747@1087e30c18a0c138a2ad5e77bf31ac54",
                "D0958@ea9e3d023c4b8bd5da1eac6253ba5dbc",
            ]),
            &run,
        )
        .unwrap();
    assert_eq!(built.len(), 9, "sampled color-zero witness selection");
    let result = built
        .group(&Grouping::UpToSign(GraphGroupingOptions::default()), &run)
        .unwrap();
    assert_eq!(result.report().zero_numerator_count.to_string(), "7");
    result
}

/// Symbolica orders terms by symbol registration, and the parallel build cooks the tensor indices
/// of half-edges, edges and vertices into symbols in the order its threads first meet them. The
/// zero-color proof (including sampled grouping with the filter off) and canonical numerator
/// grouping must not depend on that order: fresh
/// processes that register these indices first, in increasing, decreasing or shuffled order,
/// remove the same zero-color diagrams and form the same groups, with the same numerators and
/// ratios, as a process that registers them during generation. The test runs its own binary as
/// those processes.
fn check_index_registration_order(test: &str, order: &str, count: usize) {
    const CHILD: &str = "FEYNKIT_ORACLE_REGISTRATION_CHILD";
    const RUN: [&str; 2] = [
        "ym_ggg_zero_color_L3",
        "xs_qcdqed_addx_canonical_scalar_lr_L3",
    ];
    if let Ok(order) = env::var(CHILD) {
        let (order, count) = order.split_once(',').unwrap();
        let count = count.parse().unwrap();
        let registered = register_indices(order);
        for name in RUN {
            print_outputs(CHILD, name, &grouped(Case::named(name), count));
        }
        print_outputs(
            CHILD,
            "ym_ggg_sampled_sign_subset_L3",
            &sampled_color_subset(count),
        );
        // Generation must have met only pre-registered indices. Cooked index symbols keep their
        // payload; representation dimensions are native and never cooked.
        let cooked_later = State::symbol_iter()
            .skip(registered)
            .filter(|(_, name)| name.starts_with("idenso::cooked_"))
            .filter_map(|(symbol, _)| match symbol.get_data() {
                UserData::Atom(payload) => Some(payload.to_canonical_string()),
                _ => None,
            })
            .collect::<Vec<_>>();
        if order != "generation" {
            assert!(
                cooked_later.is_empty(),
                "{order}: generation cooked unregistered indices {cooked_later:?}"
            );
        }
        return;
    }
    // Each cell captures the same semantic reference in an independent fresh process.
    let reference = child_lines(test, CHILD, "generation,1");
    assert!(reference.len() > 100);
    assert_child_lines_eq(test, CHILD, &format!("{order},{count}"), &reference);
}

// One reference and one actual child per test fit the normal Nextest budget.
macro_rules! registration_cells {
    ($($name:ident: $order:literal, $count:literal;)*) => {
        $(
            #[test]
            fn $name() {
                check_index_registration_order(stringify!($name), $order, $count);
            }
        )*
    };
}

registration_cells! {
    outputs_do_not_depend_on_index_registration_order_generation_1: "generation", 1;
    outputs_do_not_depend_on_index_registration_order_increasing_1: "increasing", 1;
    outputs_do_not_depend_on_index_registration_order_decreasing_1: "decreasing", 1;
    outputs_do_not_depend_on_index_registration_order_shuffled_1: "shuffled", 1;
    outputs_do_not_depend_on_index_registration_order_generation_8: "generation", 8;
    outputs_do_not_depend_on_index_registration_order_increasing_8: "increasing", 8;
    outputs_do_not_depend_on_index_registration_order_decreasing_8: "decreasing", 8;
    outputs_do_not_depend_on_index_registration_order_shuffled_8: "shuffled", 8;
    outputs_do_not_depend_on_index_registration_order_generation_32: "generation", 32;
    outputs_do_not_depend_on_index_registration_order_increasing_32: "increasing", 32;
    outputs_do_not_depend_on_index_registration_order_decreasing_32: "decreasing", 32;
    outputs_do_not_depend_on_index_registration_order_shuffled_32: "shuffled", 32;
}

/// A child panic must fail the parent comparison, even before any payload is printed.
#[test]
#[should_panic(expected = "child")]
fn index_registration_child_failure_propagates() {
    child_lines(
        "outputs_do_not_depend_on_index_registration_order_generation_1",
        "FEYNKIT_ORACLE_REGISTRATION_CHILD",
        "generation,invalid-thread-count",
    );
}

/// The named and grouped diagrams of `case` at `threads` threads.
fn grouped(case: &Case, threads: usize) -> BuiltDiagramSet {
    let model = case.model();
    let observed = Arc::new(AtomicUsize::new(0));
    let sink = Arc::clone(&observed);
    let caller = thread::current().id();
    let run = Run::default().threads(threads).progress(move |progress| {
        if matches!(
            progress.stage,
            Stage::ZeroColor | Stage::Numerators | Stage::GroupingPreparation
        ) && progress.completed > 0usize.into()
        {
            if threads == 1 {
                assert_eq!(thread::current().id(), caller);
                assert!(rayon::current_thread_index().is_none());
            } else {
                assert_eq!(rayon::current_num_threads(), threads);
            }
            sink.fetch_add(1, Ordering::Relaxed);
        }
        GenerationControl::Continue
    });
    let result = case
        .request(&model)
        .generate(model.into(), &run)
        .unwrap()
        .build(&case.numerators().with_naming(Naming::prefix("D")), &run)
        .unwrap()
        .group(&case.grouping(), &run)
        .unwrap();
    assert!(
        observed.load(Ordering::Relaxed) > 0,
        "actual worker pool was not observed"
    );
    result
}

/// Run `test` of this binary in a fresh process with `variable=value` and return the lines it
/// prints that start with `variable`.
fn child_lines(test: &str, variable: &str, value: &str) -> Vec<String> {
    let output = Command::new(env::current_exe().unwrap())
        .args(["--exact", test, "--nocapture"])
        .env(variable, value)
        .output()
        .unwrap();
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert!(
        output.status.success(),
        "{value}: child {}: stdout/stderr (first4000 characters each):\n{}\n{}",
        output.status,
        stdout.chars().take(4000).collect::<String>(),
        String::from_utf8_lossy(&output.stderr)
            .chars()
            .take(4000)
            .collect::<String>()
    );
    stdout
        .lines()
        .filter(|line| line.starts_with(variable))
        .map(str::to_owned)
        .collect()
}

/// Report the first differing line without dumping all exported numerators.
fn assert_child_lines_eq(test: &str, variable: &str, value: &str, reference: &[String]) {
    let actual = child_lines(test, variable, value);
    for (index, (actual, expected)) in actual.iter().zip(reference).enumerate() {
        assert!(
            actual == expected,
            "{value}: line {index} differs (first 240 characters):\nactual: {}\nexpected: {}",
            actual.chars().take(240).collect::<String>(),
            expected.chars().take(240).collect::<String>()
        );
    }
    assert_eq!(actual.len(), reference.len(), "{value}: output line count");
}

/// A user filter pruning in flight, a particle veto and post-filtering the unfiltered diagrams
/// select the same ghost-free diagrams, with the same symmetry and overall factors, cuts and
/// numerators; only the names of the unfiltered run differ.
#[test]
fn in_flight_filters_select_like_vetoes_and_post_filtering() {
    let case = Case::named("qcd_gggg_L1");
    let model = case.model();
    let run = Run::default().threads(1);
    let all = case
        .request(&model)
        .generate(model.clone().into(), &run)
        .unwrap()
        .build(
            &NumeratorOptions::default().with_naming(Naming::prefix("D")),
            &run,
        )
        .unwrap()
        .group(&case.grouping(), &run)
        .unwrap();
    let ghost_free: BTreeSet<_> = all
        .iter()
        .filter(|diagram| !is_ghost(&model, diagram))
        .map(|diagram| diagram.id().unwrap())
        .collect();
    assert!(ghost_free.len() < all.len());
    let expected = Census::of(&all).restricted(|entry| ghost_free.contains(&entry.id));
    let filtered = census(Case::named("qcd_gggg_ghost_filter_L1"), 1);
    let vetoed = census(Case::named("qcd_gggg_ghost_veto_L1"), 1);
    expected.assert_same(&filtered, Scope::Content, "user filter vs post-filtering");
    filtered.assert_same(&vetoed, Scope::Content, "user filter vs particle veto");
}

/// Counterterm copies of vertex rules multiply the rule choices: colouring the `k` vertices of a
/// diagram with automorphism group `A` that use a duplicated rule in two ways gives orbits whose
/// stabilizers satisfy `sum 1/|Stab| = 2^k / |A|` (Burnside). The vacuum and tadpole cases have
/// automorphisms that move vertices with duplicated rules, so only the orbit-minimal rule choices
/// may survive.
#[test]
fn counterterm_copies_weight_every_rule_choice() {
    for (base, counterterms) in [
        ("phi3_2pt_L1", "ct_phi3_2pt_L1"),
        ("phi3_2pt_tad_L2", "ct_phi3_2pt_tad_L2"),
        ("phi3_vac_L2", "ct_phi3_vac_L2"),
        ("phi3_vac_L3", "ct_phi3_vac_L3"),
        ("phi3_vac_L4", "ct_phi3_vac_L4"),
        ("qcd_gggg_L1", "ct_qcd_gggg_L1"),
        ("qcd_uugg_L1", "ct_qcd_uugg_L1"),
        ("qcd_vac_L2", "ct_qcd_vac_L2"),
        ("qcd_vac_L3", "ct_qcd_vac_L3"),
    ] {
        let counterterms = Case::named(counterterms);
        let duplicated: BTreeSet<_> = counterterms
            .model()
            .vertex_rules()
            .iter()
            .filter_map(|rule| rule.name.strip_suffix("_CT").map(str::to_owned))
            .collect();
        let case = Case::named(base);
        let model = case.model();
        let run = Run::default().threads(1);
        let mut expected = Rational::zero();
        let generated = case
            .request(&model)
            .generate(model.clone().into(), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::prefix("D")),
                &run,
            )
            .unwrap()
            .group(&case.grouping(), &run)
            .unwrap();
        for diagram in generated.iter() {
            let k = diagram
                .vertices()
                .filter(|(_, vertex)| {
                    let rule = model
                        .vertex_rule_by_id(vertex.interaction.unwrap())
                        .unwrap();
                    duplicated.contains(&rule.name)
                })
                .count();
            expected += Rational::from((1 << k, diagram.symmetry_factor()));
        }
        let actual = census(counterterms, 1).summary().inverse_symmetry;
        assert_eq!(actual, expected, "{}", counterterms.name);
    }
}

/// Counterterm copies with their own `CT` order: the rule choices with `k` copies among the `m`
/// vertices of a base diagram (automorphism group `A`) that can take one form orbits with `sum
/// 1/|Stab| = C(m, k) / |A|` (Burnside on the `k`-subsets), so a range of the order keeps exactly
/// the orbit-minimal choices with `k` in range, where the bound on partial assignments cannot tell
/// a rule from its copy.
#[test]
fn counterterm_orders_select_rule_choices_by_count() {
    for (base, counterterms, range) in [
        ("qcd_gggg_L1", "ctorder_qcd_gggg_L1", 1..=1),
        ("qcd_uugg_L1", "ctorder_qcd_uugg_L1", 1..=1),
        ("qcd_vac_L3", "ctorder_qcd_vac_L3", 0..=1),
        ("phi3_vac_L4", "ctorder_phi3_vac_L4", 2..=2),
    ] {
        let counterterms = Case::named(counterterms);
        let duplicated: BTreeSet<_> = counterterms
            .model()
            .vertex_rules()
            .iter()
            .filter_map(|rule| rule.name.strip_suffix("_CT").map(str::to_owned))
            .collect();
        let case = Case::named(base);
        let model = case.model();
        let run = Run::default().threads(1);
        let binomial = |m: u64, k: u64| (0..k).fold(1, |c, i| c * (m - i) / (i + 1));
        let mut expected = Rational::zero();
        let generated = case
            .request(&model)
            .generate(model.clone().into(), &run)
            .unwrap()
            .build(
                &NumeratorOptions::default().with_naming(Naming::prefix("D")),
                &run,
            )
            .unwrap()
            .group(&case.grouping(), &run)
            .unwrap();
        for diagram in generated.iter() {
            let m = diagram
                .vertices()
                .filter(|(_, vertex)| {
                    let rule = model
                        .vertex_rule_by_id(vertex.interaction.unwrap())
                        .unwrap();
                    duplicated.contains(&rule.name)
                })
                .count() as u64;
            for k in range.clone().filter(|&k| k <= m) {
                expected += Rational::from((u128::from(binomial(m, k)), diagram.symmetry_factor()));
            }
        }
        let actual = census(counterterms, 1).summary().inverse_symmetry;
        assert_eq!(actual, expected, "{}", counterterms.name);
    }
}
