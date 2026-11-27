//! lane-taylor: the R* expansion of a record (taylor_record.rs) on the real
//! records of vakint's fixtures. (1) Mode::Compensated is vakint's Taylor step
//! moved into R*: the value is EXACTLY the Taylor-step record's. (2) Mode::Top
//! is the class of the record's value without a power of the closing mass
//! (DESIGN §0): the top grade at the fixed mass. (3) the pre-expanded record
//! makes a byte-identical text round trip.

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
};
use vakint::{
    Vakint, VakintSettings,
    p_integral::factorized::{FactorizedKind, FactorizedNumerator, evaluate_factorized_closure},
};

use super::taylor_record::{Mode, expand};

macro_rules! fixture {
    ($name:literal) => {
        (
            $name,
            include_str!(concat!(
                "../../../../vakint/src/p_integral/stages/fixtures/factorized/",
                $name,
                ".record.txt"
            )),
        )
    };
}

const FIXTURES: &[(&str, &str)] = &[
    fixture!("q-L2-root2-q_L2_2-id1"),
    fixture!("Q-L2-root2-Q_L2_16-id1"),
    fixture!("Q-L2-root-Q_L2_17-id2"),
    fixture!("q-L2-root-q_L2_5-id2"),
    fixture!("qqQ-L2-root2-qqQ_L2_22-id1"),
    fixture!("q-L2-child-q_L2_2-id1"),
    fixture!("q-L3-child-q_L3_08-id2"),
    fixture!("Q-L2-ir-hard-Q_L2_17-id3"),
    fixture!("Q-L2-ir-hard0-Q_L2_11-id4"),
    fixture!("q-L3-ir-hard2-q_L3_03-id5"),
    fixture!("q-L3-root-q_L3_03-id4"),
    fixture!("B-L4-root-B_skeleton_L4_1-id1"),
];

fn settings() -> VakintSettings {
    use vakint::{EvaluationMethod, EvaluationOrder, LoopNormalizationFactor, RustRedEvaluationOptions, RustRedMasterMode};
    VakintSettings {
        evaluation_order: EvaluationOrder(vec![EvaluationMethod::RustRed(RustRedEvaluationOptions {
            master_mode: RustRedMasterMode::Symbolic,
        })]),
        integral_normalization_factor: LoopNormalizationFactor::MSbar,
        number_of_terms_in_epsilon_expansion: 3,
        use_dot_product_notation: true,
        n_cores: 1,
        epsilon_symbol: "gammalooprs::ε".into(),
        mu_r_sq_symbol: "gammalooprs::μᵣ²".into(),
        ..Default::default()
    }
}

fn epsilon() -> Symbol {
    symbolica::symbol!("gammalooprs::ε")
}

fn value(vakint: &Vakint, record: &FactorizedNumerator) -> Atom {
    evaluate_factorized_closure(vakint, &settings(), std::slice::from_ref(record), &[record.prefactor.total()])
        .unwrap_or_else(|e| panic!("{}: {e}", record.label))
        .value
        .expand()
}

fn read(name: &str, text: &str) -> FactorizedNumerator {
    FactorizedNumerator::from_text(text).unwrap_or_else(|e| panic!("{name}: {e}"))
}

fn expanded(name: &str, record: &FactorizedNumerator, mode: Mode) -> FactorizedNumerator {
    let mut out = record.clone();
    let survives = expand(&mut out, mode, epsilon()).unwrap_or_else(|e| panic!("{name}: {} {}", e.code, e.detail));
    assert!(survives, "{name}: the fixture has a surviving term");
    let text = out.to_text().unwrap_or_else(|e| panic!("{name}: {e}"));
    let back = FactorizedNumerator::from_text(&text).unwrap_or_else(|e| panic!("{name}: read back: {e}"));
    assert_eq!(back.to_text().unwrap(), text, "{name}: byte-identical round trip");
    back
}

fn has_taylor(record: &FactorizedNumerator) -> bool {
    matches!(&record.kind, FactorizedKind::Closure(spec) if spec.taylor.is_some())
}

#[test]
fn compensated_expansion_in_rstar_equals_vakints_taylor_step() {
    let vakint = Vakint::new().unwrap();
    for (name, text) in FIXTURES {
        let record = read(name, text);
        if !has_taylor(&record) {
            continue;
        }
        let ours = value(&vakint, &expanded(name, &record, Mode::Compensated));
        let theirs = value(&vakint, &record);
        assert!((&ours - &theirs).expand().is_zero(), "{name}: {ours} != {theirs}");
    }
}

/// The part of `value` without a power of `mass` (its logarithm hidden).
fn massless_class(value: &Atom, mass: &Atom) -> Atom {
    let log = function!(Symbol::LOG, mass.clone());
    let hidden = symbolica::symbol!("gammalooprs::taylor_test_log_mass");
    let v = value.replace(log.to_pattern()).with(Atom::var(hidden).to_pattern()).expand();
    let mut out = Atom::Zero;
    let summands = match v.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![v.clone()],
    };
    let Some(m) = mass.get_symbol() else { panic!("mass {mass} is not a symbol") };
    for t in summands {
        if !t.contains_symbol(m) {
            out += t;
        }
    }
    out.replace(Atom::var(hidden)).with(log).expand()
}

#[test]
fn top_expansion_is_the_massless_class_of_the_record() {
    let vakint = Vakint::new().unwrap();
    for (name, text) in FIXTURES {
        let record = read(name, text);
        let FactorizedKind::Closure(spec) = &record.kind else { continue };
        let Some(taylor) = &spec.taylor else { continue };
        if !taylor.compensate_mass {
            // a fixed-mass record (IR hard part): its classes are paired with the
            // soft coefficient's mass power by the caller, not visible here
            continue;
        }
        let mass = spec.auxiliary_mass_squared.clone();
        let top = value(&vakint, &expanded(name, &record, Mode::Top));
        let all = value(&vakint, &record);
        let class = massless_class(&all, &mass);
        assert!((&top - &class).expand().is_zero(), "{name}: top {top} != massless class {class}");
    }
}
