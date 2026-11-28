//! lane-taylor: the R* expansion of a record (taylor_record.rs) on real
//! records written BEFORE the Taylor step (testdata/taylor: vakint's fixtures
//! as they were at pre-removal/vakint-taylor, with the value vakint's own
//! Taylor step gave, stored there by the one-off generator of 860e68e6b5):
//! the top grade at the fixed mass is the class of that value without a
//! power of the closing mass (DESIGN §0), and the pre-expanded record makes a
//! byte-identical text round trip.

use symbolica::atom::{Atom, AtomCore, Symbol};
use vakint::p_integral::factorized::FactorizedKind;
use vakint::{
    Vakint, VakintSettings,
    p_integral::factorized::{FactorizedNumerator, evaluate_factorized_closure},
};

use super::taylor_record::fixtures::{massless_class, pre_step};
use super::taylor_record::{Mode, Step, expand};

macro_rules! fixture {
    ($name:literal) => {
        (
            $name,
            include_str!(concat!("testdata/taylor/", $name, ".record.txt")),
            include_str!(concat!("testdata/taylor/", $name, ".value.txt")),
        )
    };
}

const FIXTURES: &[(&str, &str, &str)] = &[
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

fn expanded(name: &str, record: &FactorizedNumerator, step: &Step) -> FactorizedNumerator {
    let mut out = record.clone();
    let survives = expand(&mut out, step, Mode::Top, epsilon()).unwrap_or_else(|e| panic!("{name}: {} {}", e.code, e.detail));
    assert!(survives, "{name}: the fixture has a surviving term");
    let text = out.to_text().unwrap_or_else(|e| panic!("{name}: {e}"));
    let back = FactorizedNumerator::from_text(&text).unwrap_or_else(|e| panic!("{name}: read back: {e}"));
    assert_eq!(back.to_text().unwrap(), text, "{name}: byte-identical round trip");
    back
}

#[test]
fn top_expansion_is_the_massless_class_of_the_record() {
    let vakint = Vakint::new().unwrap();
    for (name, text, stored) in FIXTURES {
        if text.contains("\tcompensate_mass=0\t") {
            // a fixed-mass record (IR hard part): its classes are paired with
            // the soft coefficient's mass power by the caller, not visible here
            continue;
        }
        let (record, step) = pre_step(text).unwrap_or_else(|e| panic!("{name}: {e}"));
        let step = step.unwrap_or_else(|| panic!("{name}: no Taylor step"));
        let vakint::p_integral::factorized::FactorizedKind::Closure(spec) = &record.kind else { panic!("{name}") };
        let mass = spec.auxiliary_mass_squared.clone();
        let top = value(&vakint, &expanded(name, &record, &step));
        let class = massless_class(&symbolica::parse!(stored.trim()), &mass);
        assert!((&top - &class).expand().is_zero(), "{name}: top {top} != massless class {class} of the stored value");
    }
}

/// R16-3 (review 16 finding 3, the reviewer's probe): a vertex of the real,
/// logarithmic qqQ L2 22 root record multiplied by a scalar named like one of
/// R*'s Taylor symbols (λ, the grade tag, a unit tag, an exponent) is REFUSED
/// before the expansion (λ would be set to zero in it); the same vertex times
/// a scalar of another name expands and keeps that scalar as a constant.
#[test]
fn a_record_naming_a_taylor_symbol_is_refused() {
    let (name, text, _) = FIXTURES.iter().find(|(n, _, _)| *n == "qqQ-L2-root2-qqQ_L2_22-id1").unwrap();
    let (base, step) = pre_step(text).unwrap();
    let step = step.expect("a Taylor step");
    for reserved in [
        "gammalooprs::rstar_taylor_lambda",
        "gammalooprs::rstar_taylor_grade",
        "gammalooprs::rstar_taylor_units_3",
        "gammalooprs::rstar_taylor_nu_3",
    ] {
        let mut record = base.clone();
        record.vertices[0].factor = &record.vertices[0].factor * Atom::var(symbolica::symbol!(reserved));
        match expand(&mut record, &step, Mode::Top, epsilon()) {
            Err(decline) => {
                assert_eq!(decline.code, "rstar_taylor", "{reserved}");
                assert!(decline.detail.contains(reserved), "{reserved}: {}", decline.detail);
            }
            Ok(survives) => panic!("{reserved}: expanded (survives = {survives}), expected a refusal"),
        }
    }
    let spectator = Atom::var(symbolica::symbol!("gammalooprs::taylor_test_spectator"));
    let mut record = base.clone();
    record.vertices[0].factor = &record.vertices[0].factor * &spectator;
    let out = expanded(name, &record, &step);
    let FactorizedKind::Closure(spec) = &out.kind else { panic!("{name}") };
    let numerator = &spec.expansion.as_ref().expect("pre-expanded").numerator;
    assert!(
        numerator.contains_symbol(symbolica::symbol!("gammalooprs::taylor_test_spectator"))
            || out.vertices[0].factor.contains_symbol(symbolica::symbol!("gammalooprs::taylor_test_spectator")),
        "the spectator is kept as a constant"
    );
}

/// R16-2 (review 16 finding 2): an exact zero is decided only independently of
/// every TRUNCATED coefficient. On the B L4 skeleton root (three `ins:` holes,
/// their two-point rows written out): (1) a hole whose truncated series reads
/// zero is REFUSED (a bounded zero, never dropped); (2) the same zero on an
/// ordinary vertex is an exact zero (`Ok(false)`); (3) the hole on the opaque
/// form (its coefficient a static scalar `gammalooprs::rsigma_*`) expands as
/// the written-out record does.
#[test]
fn a_hole_that_reads_zero_is_refused_not_dropped() {
    let (name, text, _) = FIXTURES.iter().find(|(n, _, _)| *n == "B-L4-root-B_skeleton_L4_1-id1").unwrap();
    let (base, step) = pre_step(text).unwrap();
    let step = step.expect("a Taylor step");
    let hole = base.insertions.first().expect("a hole insertion").vertex;
    assert!(base.vertex(hole).is_some_and(|v| v.rule.starts_with("ins:")), "{name}: the insertion is not at an ins: vertex");
    // (1) the hole's truncated series reads zero
    let mut zero_hole = base.clone();
    zero_hole.insertions[0].coefficient = Atom::Zero;
    match expand(&mut zero_hole, &step, Mode::Top, epsilon()) {
        Err(decline) => {
            assert_eq!(decline.code, "rstar_taylor_bounded_zero");
            assert!(decline.detail.contains("bounded zero"), "{}", decline.detail)
        }
        Ok(survives) => panic!("a zero hole was decided (survives = {survives}), expected a refusal"),
    }
    // (2) a zero ordinary vertex: an exact zero of the record
    let ordinary = base.vertices.iter().position(|v| !v.rule.starts_with("ins:")).expect("an ordinary vertex");
    let mut zero_vertex = base.clone();
    zero_vertex.vertices[ordinary].factor = Atom::Zero;
    assert_eq!(expand(&mut zero_vertex, &step, Mode::Top, epsilon()).map_err(|d| d.detail), Ok(false));
    // (3) the opaque form: the hole coefficient times a static scalar
    let mut opaque = base.clone();
    let scalar = Atom::var(symbolica::symbol!("gammalooprs::rsigma_r16test"));
    opaque.insertions[0].coefficient = &opaque.insertions[0].coefficient * &scalar;
    let out = expanded(name, &opaque, &step);
    let plain = expanded(name, &base, &step);
    let FactorizedKind::Closure(a) = &out.kind else { panic!() };
    let FactorizedKind::Closure(b) = &plain.kind else { panic!() };
    let (a, b) = (a.expansion.as_ref().unwrap(), b.expansion.as_ref().unwrap());
    assert_eq!(a.blocks, b.blocks, "the opaque form has the written-out form's blocks");
    assert_eq!(a.patterns.len(), b.patterns.len());
}

/// R16-2, an empty kept grade (no term of grade 2 survives) on twins of the B
/// L4 skeleton root: (1) a CONTACT (no line carries the external momentum, no
/// factor depends on it), (2) a record whose only momentum dependence is a
/// factor of pure grade 1, (3) a hole whose summands have different grade
/// supports ({0} and {1}). With the holes WRITTEN OUT (the fixture's form)
/// each is REFUSED as a bounded zero; on the owner's opaque form (every hole
/// summand a static scalar, lane-rows2's only form) each is an exact zero.
#[test]
fn an_empty_top_grade_is_an_exact_zero_only_on_the_opaque_form() {
    let (name, text, _) = FIXTURES.iter().find(|(n, _, _)| *n == "B-L4-root-B_skeleton_L4_1-id1").unwrap();
    let (base, step) = pre_step(text).unwrap();
    let step = step.expect("a Taylor step");
    let loops = base.loops();
    let mut contact = base.clone();
    for edge in contact.edges.iter_mut().filter(|e| !e.is_external()) {
        for c in edge.momentum[loops..].iter_mut() {
            *c = 0;
        }
        edge.factor = Atom::num(1);
    }
    for vertex in contact.vertices.iter_mut().filter(|v| !v.rule.starts_with("ins:")) {
        vertex.factor = Atom::num(1);
    }
    let leg = |h: i64| {
        symbolica::parse!(&format!(
            "gammalooprs::{{spenso::rank1,spenso::tensor,spenso::component-labels:subscript,spenso::tensor-label:q}}::Q(0,spenso::{{spenso::representation,spenso::self_dual}}::mink(gammalooprs::{{}}::dim,gammalooprs::{{spenso::index}}::hedge({h},1)))"
        ))
    };
    // (2) a factor of pure grade 1 (one leg momentum Q(0)) at an ordinary vertex
    let ordinary = contact.vertices.iter().position(|v| !v.rule.starts_with("ins:")).unwrap();
    let mut graded = contact.clone();
    graded.vertices[ordinary].factor = leg(90);
    // (3) one hole with summands of grades {0} and {1}
    let mut mixed = contact.clone();
    mixed.insertions[0].coefficient = &mixed.insertions[0].coefficient * (Atom::num(1) + leg(92));
    for (label, twin) in [("contact", &contact), ("pure grade 1", &graded), ("mixed hole", &mixed)] {
        let mut record = twin.clone();
        match expand(&mut record, &step, Mode::Top, epsilon()) {
            Err(decline) => assert_eq!(decline.code, "rstar_taylor_bounded_zero", "{label}: {}", decline.detail),
            Ok(survives) => panic!("{label}: decided (survives = {survives}) written out, expected the bounded-zero refusal"),
        }
        let mut opaque = twin.clone();
        for (i, insertion) in opaque.insertions.iter_mut().enumerate() {
            insertion.coefficient =
                &insertion.coefficient * Atom::var(symbolica::symbol!(format!("gammalooprs::rsigma_r16test{i}")));
        }
        assert_eq!(expand(&mut opaque, &step, Mode::Top, epsilon()).map_err(|d| d.detail), Ok(false), "{label}: the opaque form");
    }
}
