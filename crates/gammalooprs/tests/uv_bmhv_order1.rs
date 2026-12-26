//! The generation of the one-loop graphs of the one-family Standard Model for
//! GammaLoop's UV forest under the BMHV scheme, at component level
//! (`gammalooprs::uv::bmhv_order1`, the module the renormalisation driver's
//! forest back-end calls too).
//!
//! The graphs are generated in process by `feynkit-generator` from the frozen
//! format-2 model
//! `resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json` (its
//! loop-order-0 rules are the tree model of the order-1 store: `S_0` and
//! `Delta_1`), one written particle per leg, every component tuple of a class,
//! one loop, total loop order 1 (every rule of loop order `>= 1` vetoed), exactly
//! `g` breaking vertices at ghost number `g`, one-particle irreducible, self loops
//! allowed, split Lorentz spaces, projector `1`, and the **Wick sign** in the
//! class leg order (pinned by [`the_generation_asks_for_the_wick_sign`]).

use feynkit_generator::GrassmannSignMode;
use gammalooprs::{
    initialisation::test_initialise,
    uv::bmhv_order1::{
        component_tuples, generate,
        ghost_number, model, options, process, written,
    },
};

const MODEL: &str =
    include_str!("resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json");

/// The route asks the generator for the Wick sign (the chain sign ignores the
/// declared Grassmann order of the written files): the options of every class
/// kind (ghost number 0 and 1, with fermion legs) are in `Wick` mode, and the
/// generator returns diagrams with them. Fails if the route is ever changed to
/// another mode.
#[test]
fn the_generation_asks_for_the_wick_sign() {
    test_initialise().unwrap();
    let written = written(MODEL);
    let model = model(MODEL).unwrap();
    for fields in [
        vec!["Q", "Qbar", "G"],
        vec!["gh_W", "L", "src_L"],
        vec!["B", "B"],
    ] {
        let fields: Vec<String> = fields.into_iter().map(str::to_owned).collect();
        let mut generated = 0;
        for tuple in component_tuples(&written, &fields) {
            let ghost = ghost_number(&written, &tuple);
            let (_, leg_order, _) = process(&written, &tuple);
            let opts = options(&written, ghost, leg_order.clone());
            assert_eq!(
                opts.grassmann_sign_mode(),
                GrassmannSignMode::Wick,
                "{tuple:?}"
            );
            assert_eq!(opts.grassmann_legs(), Some(&leg_order[..]), "{tuple:?}");
            generated += generate(&written, &model, ghost, &tuple).0.len();
        }
        assert!(generated > 0, "{fields:?}: no diagram generated");
    }
}
