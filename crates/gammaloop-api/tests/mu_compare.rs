//! Tests of `gammaloop-mu-compare` (`gammaloop_api::commands::mu_compare`).
//!
//! The pure functions run in every test run; a comparison of two routes on a class needs the records of both.


use symbolica::atom::AtomCore;

use feynkit_renorm::networks::formats::{ClassLeg, SlotInfo};
use gammaloop_api::commands::mu_compare::{
    D3Plant, Plant, colour_split, identical_permutations,
};

fn leg(k: u32, particle: &str, state: &str) -> ClassLeg {
    ClassLeg {
        leg: k,
        particle: particle.into(),
        state: state.into(),
        external_index: k - 1,
        slots: vec![SlotInfo { space: "W.A".into(), group: Some("W".into()), rep: Some("A".into()) }],
        graph: None,
        record: None,
    }
}

#[test]
fn identical_legs_are_those_of_one_field_and_one_state() {
    let ww = [leg(1, "W", "incoming"), leg(2, "W", "incoming")];
    assert_eq!(identical_permutations(&ww), vec![vec![0, 1], vec![1, 0]]);
    let wb = [leg(1, "W", "incoming"), leg(2, "B", "incoming")];
    assert_eq!(identical_permutations(&wb), vec![vec![0, 1]]);
    let qq = [leg(1, "Q", "incoming"), leg(2, "Q", "outgoing")];
    assert_eq!(identical_permutations(&qq), vec![vec![0, 1]]);
    let ggg = [leg(1, "G", "incoming"), leg(2, "G", "incoming"), leg(3, "G", "incoming")];
    assert_eq!(identical_permutations(&ggg).len(), 6);
}

#[test]
fn plants_are_named() {
    assert_eq!(Plant::from_name("none").unwrap(), Plant::None);
    assert_eq!(Plant::from_name("remap_eliminated").unwrap(), Plant::RemapEliminated);
    assert!(Plant::from_name("remap").is_err());
    assert_eq!(D3Plant::from_name("legs_exchanged").unwrap(), D3Plant::LegsExchanged);
    assert!(D3Plant::from_name("legs").is_err());
}

#[test]
fn a_colour_factor_is_split_from_the_rest_of_a_term() {
    gammalooprs::initialisation::test_initialise().expect("initialise");
    // a term with a colour factor, plus a colourless term
    let text = "(-17𝑖/250)*UFO::{}::g_s^4*gammalooprs::{spenso::tensor}::pbar(0,spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(0,1)))*gammalooprs::{spenso::tensor}::phat(0,spenso::{spenso::representation,spenso::self_dual}::mink(gammalooprs::{}::dim,gammalooprs::{spenso::index}::hedge(1,1)))*spenso::{symmetric,linear,real,spenso::tensor}::g(spenso::{spenso::representation,spenso::self_dual}::coad(8,gammalooprs::{spenso::index}::hedge(0,1)),spenso::{spenso::representation,spenso::self_dual}::coad(8,gammalooprs::{spenso::index}::hedge(1,1)))*𝜋^(-4)+3*UFO::{}::g_s^2";
    let v = gammaloop_api::commands::compare_records::parse_value(text).expect("parse");
    let parts = colour_split(&v);
    assert_eq!(parts.len(), 2);
    let with: Vec<_> = parts.iter().filter(|(_, c)| c.to_canonical_string().contains("coad")).collect();
    assert_eq!(with.len(), 1);
    assert!(!with[0].0.to_canonical_string().contains("coad"));
    assert!(parts.iter().any(|(_, c)| *c == symbolica::atom::Atom::num(1)));
}

mod sample_class;

