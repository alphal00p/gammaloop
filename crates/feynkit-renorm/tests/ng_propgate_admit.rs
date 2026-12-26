//! The propagator gate in THE ADMISSION (`m13_ng::admit`), on `sm_ng`. The gate is not run on an N_g model file (no
//! sm_ng store with an S0 entry exists). So an `sm_ng` admission carries no gate report, its statement is
//! `m13_ng::STATEMENT`'s three lines (`m13_ng::admission_statement`, the ONE statement function), and its key
//! `propagators` is the first line byte for byte. The gate entry `propagators::gate_on_admitted` refuses an `sm_ng`
//! port by name. (The one-family admission, which runs the gate, has no test in this repository; the gate itself is
//! tested in `tests/ng_propgate.rs`.) Statements of an admission: `m13_ng::STATEMENT`'s three lines.

mod m13ng_support;
mod ng_fits_support;

use feynkit_renorm::{
    m13_ng::{STATEMENT, admission_statement, port_model, propagators as pg, tagged_store},
    networks::build::NetModel,
    spec::Model,
    store::{OrderStore, Role, StoreEntry},
};
use m13ng_support::*;

/// The `DeltaS1 B Q Qbar` fixture `[y_d y_d^dag]`.
fn fixture() -> Fixture {
    let ng = ng_fits_support::sm_ng(1);
    let b = basis(&ng, 0, &["Qbar", "Q", "B"]);
    let e = b
        .elements
        .iter()
        .find(|e| e.flavour.as_ref().is_some_and(|x| x.to_string() == "[y_d y_d^dag]_(0,0)"))
        .expect("the element");
    let f = piece(&ng, &b, &e.name.clone(), 0);
    let mut store = OrderStore::for_model(&ng, 2).unwrap();
    store
        .add(StoreEntry::new("DeltaS1", 1, Role::CtFinite, [((0, 0), f)], "admit: B Q Qbar [y_d y_d^dag]").unwrap())
        .unwrap();
    write(Model::builtin("sm_one_family").unwrap(), ng, store)
}

/// THE ONE statement change: the three lines, byte for byte, each REPLACED by its named limits, the texts of the
/// orders (approved as proposed).
#[test]
fn admit_statement_bytes() {
    assert_eq!(
        STATEMENT,
        [
            "propagators: checked except on a port with a symbolic multiplicity (not run) and widths (not read); decided in four fixed public prime fields; a term crafted as a multiple of their product is not caught (M13-ng)",
            "spinor roles: checked except a label shared by a Lorentz slot and a spinor slot (M13-ng)",
            "two-leg source vertices of S0: checked except a term crafted against the fixed public sample stream (M13-ng)",
        ]
    );
    for (i, l) in STATEMENT.iter().enumerate() {
        println!("STATEMENT line {}: {l:?} sha256 {}", i + 1, feynkit_renorm::group_graphs::sha256_hex(l.as_bytes()));
    }
    assert_eq!(admission_statement(), STATEMENT.to_vec());
    assert_eq!(STATEMENT[0], pg::NOT_COMPARED);
    assert_eq!(
        pg::NOT_RUN_NG,
        "the propagator gate is not run on an N_g model file: no store of that model with an S0 entry exists"
    );
}

#[test]
fn admit_on_sm_ng_carries_no_gate_and_the_statement() {
    let fx = fixture();
    let a = fx.m13(&fx.text()).unwrap_or_else(|e| panic!("{}: {}", e.name, e.detail));
    println!("ADMIT OUTCOME sm_ng: ADMITTED groups {} digest {}; statement {:?}", a.values().groups, a.values().digest, a.statement());
    assert!(a.propagator_gate().is_none(), "the gate is not run on an N_g model file");
    assert_eq!(a.statement(), STATEMENT.as_slice());
    assert_eq!(a.propagators(), pg::NOT_COMPARED);
    // the gate entry itself refuses an sm_ng port by name
    let lower = fx.lower_text();
    let spec = port_model(&lower).expect("the port model");
    let store = tagged_store(&spec, &OrderStore::from_json(&spec, &lower).expect("the lower store")).expect("the tagged store");
    let s0 = store.entry("S0").and_then(|e| e.laurent.get(&(0, 0))).expect("S0");
    let m = NetModel::from_text(&fx.text()).unwrap_or_else(|e| panic!("{}", e.detail));
    let e = pg::gate_on_admitted(&spec, &m, s0, &a.values().expected_nonzero).expect_err("an sm_ng port");
    println!("ADMIT OUTCOME gate_on_admitted on sm_ng: REFUSED {}: {}", e.name, e.detail);
    assert_eq!(e.name, pg::INPUT);
    assert!(e.detail.contains(pg::NOT_RUN_NG), "{}", e.detail);
}
