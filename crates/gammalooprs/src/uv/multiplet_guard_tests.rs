//! Tests of the guards of labelled runs, each with its planted control.

use std::collections::BTreeSet;

use serde_json::json;
use symbolica::atom::Atom;

use super::*;
use crate::uv::evaluation::LaurentKeys;

fn parse(text: &str) -> Atom {
    symbolica::try_parse!(text).expect("parses")
}

fn keys(entries: &[((u32, u32), &str)]) -> LaurentKeys {
    entries.iter().map(|(key, text)| (*key, parse(text))).collect()
}

/// A stand-in of the shape of the trivial block (the block of MJ itself is pinned in
/// [`the_fingerprint_of_the_trivial_block_of_mj_is_pinned`]).
const SMALL_BLOCK: &str = r#"{
  "format": "gamma5-index-model/1",
  "conventions": {},
  "index_spaces": [],
  "groups": [{"name": "G", "kind": "SU", "n": 3, "native": true}],
  "gradings": [],
  "tensors": [],
  "particles": {"b": {"slots": []}, "a": {"slots": []}},
  "rules": {}
}"#;

/// The canonical bytes and the fingerprint are pinned; keys reordered and whitespace changed give the same bytes;
/// PLANTED CONTROL: one character changed changes the fingerprint.
#[test]
fn the_fingerprint_is_the_sha256_of_the_canonical_bytes() {
    let block: Value = serde_json::from_str(SMALL_BLOCK).unwrap();
    let canonical = canonical_json(&block);
    assert_eq!(
        canonical,
        r#"{"conventions":{},"format":"gamma5-index-model/1","gradings":[],"groups":[{"kind":"SU","n":3,"name":"G","native":true}],"index_spaces":[],"particles":{"a":{"slots":[]},"b":{"slots":[]}},"rules":{},"tensors":[]}"#
    );
    let sha = index_model_sha256(&block);
    assert_eq!(sha.len(), 64);
    let reordered: Value = serde_json::from_str(
        r#"{"rules":{},"tensors":[],"particles":{"a":{"slots":[]},"b":{"slots":[]}},"index_spaces":[],
            "groups":[{"native":true,"n":3,"name":"G","kind":"SU"}],"gradings":[],"format":"gamma5-index-model/1",
            "conventions":{}}"#,
    )
    .unwrap();
    assert_eq!(index_model_sha256(&reordered), sha);
    let changed: Value = serde_json::from_str(&SMALL_BLOCK.replace("\"a\"", "\"c\"")).unwrap();
    assert_ne!(index_model_sha256(&changed), sha);
}

/// The trivial block on MJ, as `gammaloop-multiplet-guard trivial-block` writes it: its canonical bytes' sha256
/// is pinned.
#[test]
fn the_fingerprint_of_the_trivial_block_of_mj_is_pinned() {
    let block: Value = serde_json::from_str(include_str!("multiplet_guard_trivial_block_mj.json")).unwrap();
    assert_eq!(
        index_model_sha256(&block),
        include_str!("multiplet_guard_trivial_block_mj.sha256").trim()
    );
}

fn toy_model() -> Model {
    Model::from_json(include_str!(
        "../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
    ))
    .unwrap()
}

/// THE VALUE GUARD: an opaque head is refused by name (a planted `TG(1,2,3)`), a label of another form is
/// refused, a label `lab(int, int)`, the Lorentz-Dirac heads and `log` are admitted; colour heads only with a
/// colour group.
#[test]
fn the_value_guard_refuses_unknown_heads_by_name() {
    crate::initialisation::test_initialise().unwrap();
    let model = toy_model();
    let without_colour = HeadVocabulary::of(&model, false);
    let with_colour = HeadVocabulary::of(&model, true);
    let refused = |vocabulary: &HeadVocabulary, text: &str| vocabulary.refused_head(&parse(text));
    // PLANTED: an index-model tensor head that the generator let through
    let planted = refused(&without_colour, "UFO::TG(1,2,3)*UFO::x").expect("refused");
    assert_eq!(planted.head, "UFO::TG");
    assert!(refused(&with_colour, "UFO::TG(1,2,3)*UFO::x").is_some());
    // labels: only lab(<integer>, <integer>)
    assert_eq!(refused(&without_colour, "UFO::lab(101,3)*UFO::x"), None);
    for bad in ["UFO::lab(101)*UFO::x", "UFO::lab(UFO::x,3)", "UFO::lab(1,2,3)", "UFO::lab(1/2,3)"] {
        let head = refused(&without_colour, bad).expect(bad);
        assert_eq!(head.why, "a label that is not lab(<integer>, <integer>)", "{bad}");
    }
    // the written building blocks and log
    let blocks = format!(
        "{}(0,spenso::mink(4,1))*{}(1,spenso::mink(4,1))*log(UFO::x)",
        crate::uv::blocks::pbar_symbol().get_name(),
        crate::uv::blocks::pbar_symbol().get_name()
    );
    assert_eq!(refused(&without_colour, &blocks), None);
    // the engine's index label of an external leg: admitted ONLY as a slot's label;
    // PLANTED: outside a slot, or a slot with another label head, refused
    let hedge = GS.hedgeaind.get_name().to_owned();
    let pbar = crate::uv::blocks::pbar_symbol().get_name().to_owned();
    assert_eq!(
        refused(&without_colour, &format!("{pbar}(0,spenso::mink(4,{hedge}(0,1)))*{pbar}(1,spenso::mink(4,{hedge}(1,1)))")),
        None
    );
    // PLANTED: positions (a head admitted only where it may stand)
    for (bad, why) in [
        (format!("spenso::bis(4,{hedge}(2,1))*UFO::x"), "a slot outside a tensor argument"),
        (format!("log({pbar}(0,spenso::mink(4,1)))"), "a tensor where only a scalar or a slot label may stand"),
        (format!("{pbar}(UFO::lab(1,2),spenso::mink(4,1))"), "a label that is not a factor of a term"),
        (format!("{pbar}(0,spenso::mink(4,1)+spenso::mink(4,2))"), "a sum or a product inside a tensor argument"),
    ] {
        assert_eq!(refused(&without_colour, &bad).map(|r| r.why), Some(why), "{bad}");
    }
    assert_eq!(
        refused(&without_colour, &format!("{hedge}(0,1)*UFO::x")).map(|r| r.why),
        Some("the index label hedge outside a slot")
    );
    assert!(refused(&without_colour, &format!("{pbar}(0,spenso::mink(4,UFO::TG(1)))")).is_some());
    assert!(refused(&without_colour, &format!("{pbar}(0,spenso::mink(4,{hedge}(UFO::x,1)))")).is_some());
    // colour heads only with a colour group
    let colour = format!(
        "{}(spenso::coad(8,1),spenso::cof(3,2),spenso::dind(spenso::cof(3,3)))",
        idenso::color::CS.t.get_name()
    );
    assert!(refused(&without_colour, &colour).is_some());
    assert_eq!(refused(&with_colour, &colour), None);
}

/// mu_join (k): the guard admits what the ENGINE ITSELF writes: the index label `hedge` in its two forms
/// (`Aind::Hedge(i, 0)` is written `hedge(i)`, numerator/aind.rs) and the function heads of the integral evaluation's
/// exact constants as SCALAR functions only; everything else stays refused (both ways tested).
#[test]
fn the_engine_s_index_labels_and_integral_constants_are_admitted_where_they_stand() {
    crate::initialisation::test_initialise().unwrap();
    let vocabulary = HeadVocabulary::of(&toy_model(), false);
    let hedge = GS.hedgeaind.get_name().to_owned();
    let pbar = crate::uv::blocks::pbar_symbol().get_name().to_owned();
    let refused = |text: &str| vocabulary.refused_head(&parse(text)).map(|r| r.why);
    // the two written forms of the index label, in a slot of a tensor
    for label in [format!("{hedge}(1)"), format!("{hedge}(1,1)"), format!("{hedge}(2,3)")] {
        assert_eq!(refused(&format!("{pbar}(0,spenso::mink(4,{label}))*UFO::x")), None, "{label}");
    }
    // PLANTED: any other label in a slot, or a label outside a slot
    for label in [format!("{hedge}(UFO::x)"), format!("{hedge}(1,2,3)"), format!("{hedge}(1/2)")] {
        assert!(refused(&format!("{pbar}(0,spenso::mink(4,{label}))")).is_some(), "{label}");
    }
    assert_eq!(refused(&format!("{hedge}(1)*UFO::x")), Some("the index label hedge outside a slot"));
    // the integral constants: as a factor and inside a scalar function
    let point = Atom::var(vakint::symbols::S.om1);
    let tensor = parse(&format!("{pbar}(0,spenso::mink(4,1))"));
    for head in integral_constant_heads() {
        let constant = symbolica::function!(head, Atom::num(1), Atom::num(0), point.clone());
        assert_eq!(vocabulary.refused_head(&(&constant * &tensor)), None, "{head:?} as a factor");
        let inside_log = &symbolica::function!(Symbol::LOG, constant.clone()) * &tensor;
        assert_eq!(vocabulary.refused_head(&inside_log), None, "{head:?} inside log");
        // PLANTED: inside a tensor argument, or around a tensor
        let in_tensor = symbolica::function!(crate::uv::blocks::pbar_symbol(), constant.clone(), parse("spenso::mink(4,1)"));
        assert_eq!(
            vocabulary.refused_head(&in_tensor).map(|r| r.why),
            Some("a scalar function inside a tensor argument"),
            "{head:?} in a tensor argument"
        );
        let around = symbolica::function!(head, tensor.clone());
        if head == Symbol::SQRT {
            // Symbolica writes `sqrt(x)` as `x^(1/2)`: `sqrt` never stands as a function head around a tensor, so this
            // case cannot be built (a power is walked as its base and exponent, as before (k))
            assert!(!matches!(around.as_view(), AtomView::Fun(_)), "sqrt around a tensor is not a function");
            continue;
        }
        assert_eq!(
            vocabulary.refused_head(&around).map(|r| r.why),
            Some("a tensor where only a scalar or a slot label may stand"),
            "{head:?} around a tensor"
        );
    }
    // PLANTED: a head of the integral evaluation that is NOT one of its constants stays refused
    let other = &symbolica::function!(vakint::symbols::S.topo, Atom::num(1)) * &tensor;
    assert_eq!(
        vocabulary.refused_head(&other).map(|r| r.why),
        Some("a function head outside the vocabulary of key values")
    );
}

fn labelled_numerators() -> Vec<(String, Option<String>, Atom, bool)> {
    vec![
        (
            "vertex 3".into(),
            Some("S0_G_G_G_G".into()),
            parse("UFO::lab(101,3)*UFO::x+UFO::lab(102,3)*UFO::y"),
            true,
        ),
        (
            "vertex 5".into(),
            Some("S0_W_W_W_W".into()),
            parse("(UFO::lab(201,5)*UFO::z+UFO::lab(202,5)*UFO::w)*UFO::GC_1"),
            true,
        ),
        ("vertex 7".into(), None, parse("UFO::GC_2*UFO::v"), true),
        ("edge 0".into(), None, parse("UFO::m"), false),
    ]
}

fn input_of(numerators: &[(String, Option<String>, Atom, bool)]) -> Result<InputLabels, LabelError> {
    label_monomials_of_numerators(
        numerators
            .iter()
            .map(|(site, rule, atom, vertex)| (site.clone(), rule.clone(), atom, *vertex)),
    )
}

/// The input label monomials are the product of the occurrences' label sets; the unit for a graph without
/// labels; every violation of the input contract refused by name.
#[test]
fn the_input_monomials_are_read_from_the_numerators() {
    crate::initialisation::test_initialise().unwrap();
    let input = input_of(&labelled_numerators()).unwrap();
    assert_eq!(input.occurrences.len(), 2);
    assert_eq!(input.occurrences[&3].rule.as_deref(), Some("S0_G_G_G_G"));
    assert_eq!(input.occurrences[&5].labels, BTreeSet::from([201, 202]));
    let want: BTreeSet<Monomial> = [
        vec![(101, 3), (201, 5)],
        vec![(101, 3), (202, 5)],
        vec![(102, 3), (201, 5)],
        vec![(102, 3), (202, 5)],
    ]
    .into();
    assert_eq!(input.monomials, want);
    let free = input_of(&labelled_numerators()[2..]).unwrap();
    assert_eq!(free.monomials, BTreeSet::from([Vec::new()]));
    let name = |error: LabelError| format!("{error:?}").split([' ', '{']).next().unwrap().to_owned();
    let mut cases = labelled_numerators();
    cases[0].2 = parse("UFO::lab(101,3)*UFO::x+UFO::y");
    assert_eq!(name(input_of(&cases).unwrap_err()), "LabelOccurrence");
    let mut cases = labelled_numerators();
    cases[0].2 = parse("UFO::lab(101,3)*UFO::x+UFO::lab(102,4)*UFO::y");
    assert_eq!(name(input_of(&cases).unwrap_err()), "LabelOccurrence");
    let mut cases = labelled_numerators();
    cases[1].2 = parse("UFO::lab(201,3)*UFO::z");
    assert_eq!(name(input_of(&cases).unwrap_err()), "SharedOccurrenceInteger");
    let mut cases = labelled_numerators();
    cases[3].2 = parse("UFO::lab(9,9)*UFO::m");
    assert_eq!(name(input_of(&cases).unwrap_err()), "LabelOutsideVertex");
    let mut cases = labelled_numerators();
    cases[0].2 = parse("UFO::lab(101)*UFO::x");
    assert_eq!(name(input_of(&cases).unwrap_err()), "LabelInput");
    let mut cases = labelled_numerators();
    cases[0].2 = parse("UFO::lab(101,3)^2*UFO::x");
    assert_eq!(name(input_of(&cases).unwrap_err()), "LabelOccurrence");
}

/// THE POSITIVE DECISION: present monomials are not zero; an absent one is decided by its decoration evaluated
/// alone; PLANTED LOSS: an absent decoration that is NOT zero alone is refused (`LabelDecorationLost`); an error
/// alone refuses (`LabelDecorationUndecided`); a foreign monomial refuses (`LabelMonomialForeign`).
#[test]
fn an_absent_decoration_is_decided_by_its_own_evaluation() {
    crate::initialisation::test_initialise().unwrap();
    let input = input_of(&labelled_numerators()).unwrap();
    let graph_keys = keys(&[
        ((0, 1), "UFO::lab(101,3)*UFO::lab(201,5)*UFO::a+UFO::lab(102,3)*UFO::lab(202,5)*UFO::b"),
        ((0, 2), "UFO::lab(101,3)*UFO::lab(202,5)*UFO::c"),
    ]);
    // the absent monomial lab(102,3)*lab(201,5) is zero alone
    let mut asked = Vec::new();
    let decisions = decide_input_monomials("g", &input, &graph_keys, |monomial| {
        asked.push(monomial.clone());
        Ok(LaurentKeys::new())
    })
    .unwrap();
    assert_eq!(asked, vec![vec![(102, 3), (201, 5)]]);
    let by: Vec<(bool, DecidedBy)> = decisions.iter().map(|d| (d.all_keys_zero, d.decided_by)).collect();
    assert_eq!(
        by,
        vec![
            (false, DecidedBy::PresentInKeys),
            (false, DecidedBy::PresentInKeys),
            (true, DecidedBy::OwnEvaluation),
            (false, DecidedBy::PresentInKeys),
        ]
    );
    // PLANTED LOSS: the decoration is not zero alone
    let lost = decide_input_monomials("g", &input, &graph_keys, |_| Ok(keys(&[((0, 1), "UFO::d")])))
        .unwrap_err();
    assert!(matches!(lost, LabelError::LabelDecorationLost { .. }), "{lost}");
    let undecided = decide_input_monomials("g", &input, &graph_keys, |_| Err(eyre::eyre!("no value")))
        .unwrap_err();
    assert!(matches!(undecided, LabelError::LabelDecorationUndecided { .. }), "{undecided}");
    // foreign and doubled monomials
    for bad in [
        "UFO::lab(101,3)*UFO::a",
        "UFO::lab(101,3)*UFO::lab(102,3)*UFO::a",
        "UFO::lab(101,3)^2*UFO::lab(201,5)*UFO::a",
        "UFO::a",
    ] {
        let error = decide_input_monomials("g", &input, &keys(&[((0, 1), bad)]), |_| Ok(LaurentKeys::new()))
            .unwrap_err();
        assert!(matches!(error, LabelError::LabelMonomialForeign { .. }), "{bad}: {error}");
    }
    // one decoration: the graph's own evaluation decides, nothing is evaluated again
    let free = input_of(&labelled_numerators()[2..]).unwrap();
    for (graph_keys, zero) in [(LaurentKeys::new(), true), (keys(&[((0, 1), "UFO::a")]), false)] {
        let decisions = decide_input_monomials("g", &free, &graph_keys, |_| panic!("not asked")).unwrap();
        assert_eq!(decisions.len(), 1);
        assert_eq!((decisions[0].all_keys_zero, decisions[0].decided_by), (zero, DecidedBy::GraphEvaluation));
    }
}

/// The record fields and the monomial part of the integrity check: PLANTED: one decoration removed from the keys
/// is a missing monomial, refused; a zero-flagged monomial with a term in a key is refused.
#[test]
fn a_decoration_removed_from_a_record_is_seen() {
    crate::initialisation::test_initialise().unwrap();
    let input = input_of(&labelled_numerators()).unwrap();
    let graph_keys = keys(&[
        ((0, 1), "UFO::lab(101,3)*UFO::lab(201,5)*UFO::a+UFO::lab(102,3)*UFO::lab(202,5)*UFO::b"),
        ((0, 2), "UFO::lab(101,3)*UFO::lab(202,5)*UFO::c"),
    ]);
    let decisions = decide_input_monomials("g", &input, &graph_keys, |_| Ok(LaurentKeys::new())).unwrap();
    let present = key_monomials(&graph_keys).unwrap().into_keys().collect();
    let (occurrence_labels, input_monomials) = label_fields(&input, &present, &decisions);
    assert_eq!(
        occurrence_labels["vertices"][0],
        json!({"vertex": 3, "rule": "S0_G_G_G_G", "labels": [101, 102]})
    );
    assert_eq!(occurrence_labels["monomials"].as_array().unwrap().len(), 3);
    assert_eq!(
        input_monomials[2],
        json!({"labels": [[102, 3], [201, 5]], "all_keys_zero": true, "decided_by": "own_evaluation"})
    );
    let written = |keys: &LaurentKeys| {
        json!({
            "keys": keys.iter().map(|((r, k), v)| json!({"r": r, "k": k, "value": v.to_canonical_string()})).collect::<Vec<_>>(),
            "input_monomials": input_monomials,
        })
    };
    assert_eq!(record_monomials_agree(&written(&graph_keys)), Ok(()));
    // PLANTED: the decoration lab(101,3)*lab(202,5) removed (its only key dropped)
    let mut lost = graph_keys.clone();
    lost.remove(&(0, 2));
    let refusal = record_monomials_agree(&written(&lost)).unwrap_err();
    assert!(refusal.contains("missing [[(101, 3), (202, 5)]]"), "{refusal}");
    // PLANTED: a zero-flagged monomial with a term
    let mut flagged = graph_keys.clone();
    flagged.insert((1, 1), parse("UFO::lab(102,3)*UFO::lab(201,5)*UFO::e"));
    assert!(record_monomials_agree(&written(&flagged)).is_err());
}

/// The eliminated momentum must not stand in a key; PLANTED: a key holding it is refused by name.
#[test]
fn a_key_holding_the_eliminated_momentum_is_refused() {
    crate::initialisation::test_initialise().unwrap();
    let pbar = crate::uv::blocks::pbar_symbol().get_name().to_owned();
    let clean = keys(&[((0, 1), &format!("{pbar}(0,spenso::mink(4,1))*UFO::x"))]);
    assert_eq!(check_eliminated_momentum(&clean, 1), Ok(()));
    let planted = keys(&[((0, 1), &format!("{pbar}(1,spenso::mink(4,1))*UFO::x"))]);
    assert!(matches!(
        check_eliminated_momentum(&planted, 1),
        Err(LabelError::EliminatedMomentumInKey { momentum: 1, .. })
    ));
}

/// The planted test of the merged engine's colour-zero branch, at the key writer that now REPORTS what it leaves
/// uncovered (the record field `uncovered`): an opaque tensor on a `coad` slot is kept as written with its signature
/// named, or refused; NEVER zeroed. Control: the trace of one generator IS reduced to zero (a computed zero).
#[test]
fn an_opaque_head_on_an_adjoint_slot_is_named_never_zeroed() {
    use symbolica::{function, symbol};
    crate::initialisation::test_initialise().unwrap();
    let model = Model::from_json(include_str!(
        "../../tests/resources/uv_bmhv/sm_slice/sm_one_family_bmhv_bstar_insertions.json"
    ))
    .unwrap();
    let settings = crate::uv::bmhv_order1::bmhv(crate::uv::bmhv_order1::RouteSettings {
        max_split_gammas: crate::uv::BmhvSchemeSettings::default().max_split_gammas,
        loop_momentum_rule: false,
    });
    let lorentz = crate::uv::lorentz::LorentzCtx::new(&settings, &model).unwrap();
    let a0 = function!(
        symbol!("spenso::coad"),
        Atom::num(8),
        Atom::var(symbol!("gammalooprs::a0"))
    );
    let x = Atom::var(symbol!("gammalooprs::x_scalar"));
    let tensor = spenso::tensor_symbol!("gammalooprs::planted_adjoint_tensor");
    let planted: LaurentKeys = [((0, 1), &x * function!(tensor, &a0))].into_iter().collect();
    match lorentz.canonical_keys_reporting(&planted) {
        Ok((canonical, _, report)) => {
            assert!(
                canonical.get(&(0, 1)).is_some_and(|value| !value.is_zero()),
                "never zeroed: {canonical:?}"
            );
            assert_eq!(report.len(), 1, "{report:?}");
            assert_eq!(report[0].key, (0, 1));
            assert_eq!(report[0].colour, vec!["coad".to_owned()]);
        }
        Err(error) => {
            let text = format!("{error:#}");
            assert!(text.contains("planted_adjoint_tensor") || text.contains("coad"), "refused by name: {text}");
        }
    }
    // CONTROL: Tr(T^a) x is reduced to zero, and no report
    let label = Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(78));
    let row = function!(symbol!("spenso::cof"), Atom::num(3), &label);
    let col = function!(
        spenso::structure::abstract_index::AIND_SYMBOLS.dind,
        function!(symbol!("spenso::cof"), Atom::num(3), &label)
    );
    let trace: LaurentKeys = [((0, 1), &x * function!(idenso::color::CS.t, &a0, &row, &col))]
        .into_iter()
        .collect();
    let (canonical, _, report) = lorentz.canonical_keys_reporting(&trace).unwrap();
    assert!(canonical.is_empty(), "{canonical:?}");
    assert!(report.is_empty(), "{report:?}");
}

/// The index model's canonical bytes (`crates/feynkit-renorm/src/index_model.rs`, `canonical_json_bytes`),
/// copied VERBATIM for this comparison only: the two must agree byte for byte.
fn mu_index_canonical_json_bytes(value: &Value) -> Vec<u8> {
    fn write(value: &Value, out: &mut String) {
        match value {
            Value::Object(map) => {
                let mut keys: Vec<&String> = map.keys().collect();
                keys.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
                out.push('{');
                for (k, key) in keys.into_iter().enumerate() {
                    if k > 0 {
                        out.push(',');
                    }
                    out.push_str(&serde_json::to_string(key).expect("a string serialises"));
                    out.push(':');
                    write(&map[key], out);
                }
                out.push('}');
            }
            Value::Array(list) => {
                out.push('[');
                for (k, x) in list.iter().enumerate() {
                    if k > 0 {
                        out.push(',');
                    }
                    write(x, out);
                }
                out.push(']');
            }
            scalar => out.push_str(&serde_json::to_string(scalar).expect("a scalar serialises")),
        }
    }
    let mut out = String::new();
    write(value, &mut out);
    out.into_bytes()
}

/// The fingerprint against the index model's ONE function: the same bytes as its canonical form on the trivial block
/// and on a larger one, the block of the colour sector of the one-family Standard Model in `feynkit-renorm`'s tests
/// (`fixtures/index_model/sm_colour_sector.json`), whose expected sha256 is the one the index model gives for that
/// file (`index_model.rs` there).
#[test]
fn the_local_fingerprint_equals_mu_index_s() {
    let trivial: Value = serde_json::from_str(include_str!("multiplet_guard_trivial_block_mj.json")).unwrap();
    let colour: Value = serde_json::from_str(include_str!("multiplet_guard_colour_sector_block.json")).unwrap();
    for (name, block, pinned) in [
        (
            "the trivial block of MJ",
            &trivial,
            "c41f6c980ea67744ec1e161304169e574b03628fbe79dc7e68b69f0e19483434",
        ),
        (
            "the block of the colour sector",
            &colour,
            "3f36f6ccda43730cc69f88a7807f0dfbd6a1d159a35ee0f718786172520dce80",
        ),
    ] {
        assert_eq!(
            canonical_json(block).into_bytes(),
            mu_index_canonical_json_bytes(block),
            "{name}"
        );
        assert_eq!(index_model_sha256(block), pinned, "{name}");
    }
}
