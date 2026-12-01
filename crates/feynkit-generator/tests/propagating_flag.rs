//! `propagating: false` alone does not make a particle external-only: the
//! generator restricts to external legs exactly the declared BRST sources
//! (`field_kind: "brst_source"`, which must also say `propagating: false`).
//! A model without declared field kinds (every version-1 model, such as the
//! base's background-field QCD fixture whose background gluon `B` says
//! `propagating: false`) is generated as on the base: `B` may run on internal
//! lines and its external legs carry their polarisation vectors.

use feynkit_generator::{GenerationOptions, Process};
use feynkit_graph::symbols;
use feynkit_model::Model;
use symbolica::atom::AtomCore;

fn qcd_background() -> Model {
    Model::from_json(include_str!("fixtures/orientation/qcd_l5/model.json")).unwrap()
}

fn native_model() -> Model {
    Model::from_json(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

#[test]
fn non_propagating_particle_without_a_declared_kind_is_not_external_only() {
    let model = qcd_background();
    let b = model.particle("B").unwrap();
    assert!(!b.is_propagating());
    assert!(!b.is_brst_source());
    assert!(!b.is_external_only());
    // The declared sources of the BMHV model stay external-only.
    let native = native_model();
    let sources = native
        .particles()
        .iter()
        .filter(|p| p.is_brst_source())
        .collect::<Vec<_>>();
    assert!(!sources.is_empty());
    assert!(
        sources
            .iter()
            .all(|p| p.is_external_only() && !p.is_propagating())
    );
    assert!(
        native
            .particles()
            .iter()
            .all(|p| p.is_external_only() == p.is_brst_source())
    );
}

#[test]
fn background_gluon_runs_on_internal_lines_as_on_the_base() {
    let model = qcd_background();
    let b = model.particle_id("B").unwrap();
    // Two loops, default options: the base's inventory (65 = 27 with an
    // internal B line + 38 without).
    let options = GenerationOptions::default()
        .with_loop_count(2, 2)
        .unwrap()
        .threads(4);
    let result = Process::new(["B"], ["B"])
        .generate_diagrams(model.clone(), &options)
        .unwrap();
    let internal_b = result
        .diagrams
        .iter()
        .filter(|d| {
            d.edges()
                .any(|(_, _, edge)| edge.external.is_none() && edge.particle == b)
        })
        .count();
    assert_eq!(result.diagrams.len(), 65);
    assert_eq!(internal_b, 27);
    // One loop: the external B legs carry epsilon / epsilonbar in the
    // automatic projector, as on the base.
    let one = Process::new(["B"], ["B"])
        .generate_diagrams(
            model,
            &GenerationOptions::default().with_loop_count(1, 1).unwrap(),
        )
        .unwrap();
    assert_eq!(one.diagrams.len(), 3);
    for diagram in &one.diagrams {
        let projector = diagram.projector().expression();
        assert!(projector.contains_symbol(symbols::epsilon()), "{projector}");
        assert!(
            projector.contains_symbol(symbols::epsilonbar()),
            "{projector}"
        );
    }
}
