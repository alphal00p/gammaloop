//! The order-1 generation of `gammalooprs::uv::bmhv_order1`, now through the
//! one entry `feynkit_renorm::group_graphs`, gives the same diagrams (same
//! order, same DOT text) as the options the route had before (inlined here:
//! one loop, total loop order 1, `g` breaking vertices, every rule of loop
//! order >= 1 vetoed, split spaces, Wick sign, projector 1, one thread).

use std::collections::BTreeMap;
use std::sync::Arc;

use feynkit_generator::{
    GenerationFilter, GenerationOptions, GrassmannSignMode, LorentzSpaces, VertexSelector,
};
use feynkit_model::VertexRole;
use feynkit_renorm::group_graphs::canonical_dot;
use gammalooprs::uv::bmhv_order1::{
    component_tuples, generate_with, ghost_number, model, process, written,
};
use symbolica::atom::Atom;

const MODEL: &str = include_str!(
    "../../gammalooprs/tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
);

fn base_options(text: &str, ghost: usize, leg_order: Vec<usize>, opi: bool) -> GenerationOptions {
    let data: serde_json::Value = serde_json::from_str(text).unwrap();
    let vetoed: Vec<VertexSelector> = data["vertex_rules"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["loop_order"].as_u64().unwrap_or(0) >= 1)
        .map(|r| VertexSelector::Name(r["name"].as_str().unwrap().to_owned()))
        .collect();
    let mut o = GenerationOptions::default()
        .with_loop_count(1, 1)
        .unwrap()
        .allow_self_loops(true);
    if opi {
        o = o.with_graph_filter(GenerationFilter::LoopOneParticleIrreducible);
    }
    o.with_graph_filter(GenerationFilter::TotalLoopOrderRange((1, 1)))
        .with_graph_filter(GenerationFilter::RoleCounts(BTreeMap::from([(
            VertexRole::Breaking,
            (ghost, Some(ghost)),
        )])))
        .with_graph_filter(GenerationFilter::VertexVeto(vetoed))
        .lorentz_spaces(LorentzSpaces::Split)
        .grassmann_signs(GrassmannSignMode::Wick)
        .grassmann_leg_order(leg_order)
        .projector(Atom::one())
        .threads(1)
}

#[test]
fn order1_generation_is_unchanged() {
    let w = written(MODEL);
    let m = model(MODEL).unwrap();
    let mut total = 0;
    for class in [
        &["B", "B"][..],
        &["B", "gh_B"],
        &["W", "gh_W"],
        &["G", "G", "G"],
        &["gh_W", "L", "Lbar"],
        &["H", "Hdag"],
        &["gh_G", "Q", "src_Q"],
    ] {
        let fields: Vec<String> = class.iter().map(|s| (*s).to_owned()).collect();
        for tuple in component_tuples(&w, &fields) {
            let ghost = ghost_number(&w, &tuple);
            for opi in [true, false] {
                let (new, _) = generate_with(&w, &m, ghost, &tuple, opi);
                let (p, leg_order, _) = process(&w, &tuple);
                let old = p
                    .generate_diagrams(
                        Arc::new(m.clone()),
                        &base_options(MODEL, ghost, leg_order, opi),
                    )
                    .unwrap()
                    .diagrams;
                let dots = |d: &[feynkit_graph::FeynmanDiagram]| -> Vec<String> {
                    d.iter()
                        .map(|x| canonical_dot(&x.to_dot().unwrap()))
                        .collect()
                };
                assert_eq!(dots(&new), dots(&old), "{tuple:?} 1PI {opi}");
                total += new.len();
            }
        }
    }
    assert!(total > 100, "{total} diagrams compared");
}
