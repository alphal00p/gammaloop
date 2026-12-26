//! The flavour factor of the reduction after the engine (steps 3 and 4) on the five-space test model of
//! `ng_flavour_support`: the model is admitted and its alphabet read; one-loop classes are generated and projected
//! with flavour factors (never refused `no_values` or `slot_without_group`), the coordinates lines carry the key
//! `flavour` and schema `/2`; the one-family model's lines carry neither (schema `/1`); the walk's refusals on
//! hand-made terms, each by name; the rotation plant refused by the producer (`flavour_not_canonical`) and a
//! non-canonical text refused by the reader.

mod ng_flavour_support;

use std::collections::BTreeSet;

use feynkit_renorm::index_model::{ExplicitFactor, ExplicitTerm, Head, Label, OpenLabel, Qi};
use feynkit_renorm::networks::build::{NetModel, Plant};
use feynkit_renorm::networks::dotonly::class_legs;
use feynkit_renorm::networks::flavour::{FlavourCtx, value_form};
use feynkit_renorm::networks::formats::CoordinatesLine;
use ng_flavour_support::*;
use serde_json::json;

#[test]
fn the_five_space_model_is_admitted_and_its_alphabet_read() {
    let m = model(&five_space());
    let a = feynkit_renorm::networks::flavour::alphabet(&m).unwrap().unwrap();
    assert_eq!(a.letters.len(), 6);
    assert_eq!(a.dimension_symbols().into_iter().collect::<Vec<_>>(), vec!["N_g".to_owned()]);
    assert!(feynkit_renorm::networks::flavour::alphabet(&model(&accepted())).unwrap().is_none());
}

#[test]
fn one_loop_classes_project_with_flavour_factors() {
    let m = model(&five_space());
    let (_, bb) = project(&m, &["B", "B"], "sm_one_family").unwrap();
    assert_eq!(flavours(&bb), BTreeSet::from(["1".to_owned(), "N_g^1".to_owned()]));
    let (_, hh) = project(&m, &["H", "Hdag"], "sm_one_family").unwrap();
    assert_eq!(
        flavours(&hh),
        ["1", "Tr(y_d y_d^dag)", "Tr(y_e y_e^dag)", "Tr(y_u y_u^dag)"].map(str::to_owned).into_iter().collect::<BTreeSet<String>>()
    );
    let (_, qq) = project(&m, &["Q", "Qbar"], "sm_one_family").unwrap();
    let fq = flavours(&qq);
    assert!(fq.contains("[1]_(0,0)") && fq.contains("[y_u y_u^dag]_(0,0)") && fq.contains("[y_d y_d^dag]_(0,0)"), "{fq:?}");
    let (_, quh) = project(&m, &["Q", "Ubar", "H"], "sm_one_family").unwrap();
    let fu = flavours(&quh);
    assert!(fu.contains("[y_u^dag]_(0,0)"), "{fu:?}");
    for f in fq.iter().chain(&fu) {
        assert!(f.starts_with('[') && f.ends_with("]_(0,0)"), "one chain, no trace at one loop: {f}");
    }
    // every line of a flavoured class: schema /2, a flavour key on every coordinate, read back in the model's form
    for (fields, lines) in [(&["B", "B"][..], &bb), (&["H", "Hdag"], &hh), (&["Q", "Qbar"], &qq), (&["Q", "Ubar", "H"], &quh)] {
        let w = words(&m, fields);
        assert!(w.is_some());
        for l in lines {
            let v = l.to_json();
            assert_eq!(v["schema"], "gamma5.multiplet.coordinates/2");
            assert!(v["coordinates"].as_array().unwrap().iter().all(|c| c.get("flavour").is_some()));
            assert_eq!(&CoordinatesLine::read(&v, value_form(&w)).unwrap(), l);
        }
    }
}

#[test]
fn the_one_family_model_has_no_flavour_key() {
    let m = model(&accepted());
    for fields in [&["B", "B"][..], &["H", "Hdag"], &["Q", "Ubar", "H"]] {
        let (_, lines) = project(&m, fields, "sm_one_family").unwrap();
        for l in &lines {
            let v = l.to_json();
            assert_eq!(v["schema"], "gamma5.multiplet.coordinates/1");
            assert!(v["coordinates"].as_array().unwrap().iter().all(|c| c.get("flavour").is_none()));
            assert!(l.coordinates.iter().all(|c| c.flavour.is_none()));
        }
    }
}

/// A canonical network without terms. With a flavour group (a fermion class with generation labels, Q Qbar) the line
/// carries NO coordinate (`coordinates: []`), `zero: true`, the residual statement intact (zero, its components,
/// evaluations = components x primes x embeddings, the two primes of the standard sequence), and it is read back
/// under the model's form `ValueForm::Flavoured` (before: one coordinate per element with the flavour "1", refused by
/// the reader on this class). Without a flavour group (the one-family model) the placeholder is unchanged: one zero
/// coordinate per basis element, no dimension factor, no flavour, read back under `ValueForm::Plain`.
#[test]
fn an_empty_network_of_a_flavoured_class_writes_no_coordinate_and_reads_back() {
    use feynkit_renorm::networks::formats::ValueForm;
    use feynkit_renorm::networks::project::ClassProjector;
    let empty = |m: &NetModel, fields: &[&str]| {
        let mut graphs = build(m, fields, 1);
        assert!(!graphs.is_empty(), "{fields:?}: no graphs");
        let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
        let legs = class_legs(&f, &graphs).unwrap();
        let p = ClassProjector::new(m, &f.join("_"), &legs, "sm_one_family").unwrap();
        let mut g = graphs.swap_remove(0);
        assert!(!g.decorations.is_empty());
        for d in &mut g.decorations {
            d.canonical.terms.clear();
        }
        let lines = p.coordinates(&g).unwrap_or_else(|e| panic!("{fields:?}: {} {}", e.name, e.detail));
        assert_eq!(lines.len(), g.decorations.len());
        (lines, p.basis.elements.len())
    };
    // with a flavour group
    let m = model(&five_space());
    let fields = &["Q", "Qbar"][..];
    let w = words(&m, fields);
    assert!(w.is_some(), "a flavoured class");
    let (lines, _) = empty(&m, fields);
    for l in &lines {
        assert!(l.coordinates.is_empty(), "{:?}", l.coordinates);
        assert!(l.zero && l.residual.zero);
        assert_eq!(l.primes.len(), 2, "no values: the reconstruction ends at its second prime");
        assert!(l.residual.components > 0 && l.residual.evaluations > 0);
        assert_eq!(l.residual.evaluations % (l.residual.components * l.primes.len() as u64), 0);
        let v = l.to_json();
        assert_eq!(v["schema"], "gamma5.multiplet.coordinates/2");
        assert_eq!(v["coordinates"], json!([]));
        assert_eq!(&CoordinatesLine::read(&v, value_form(&w)).unwrap(), l);
        assert!(matches!(value_form(&w), ValueForm::Flavoured(_)));
    }
    // without a flavour group: the placeholder unchanged
    let one = model(&accepted());
    let (lines, elements) = empty(&one, fields);
    for l in &lines {
        assert_eq!(l.coordinates.len(), elements, "one zero coordinate per element");
        assert!(l.coordinates.iter().enumerate().all(|(j, c)| c.j == j
            && c.dimension_factor.is_empty()
            && c.flavour.is_none()
            && c.value.is_zero()));
        assert!(l.zero && l.residual.zero);
        let v = l.to_json();
        assert_eq!(v["schema"], "gamma5.multiplet.coordinates/1");
        assert_eq!(&CoordinatesLine::read(&v, ValueForm::Plain).unwrap(), l);
    }
}

fn o(leg: u32, slot: u32) -> Label {
    Label::Open(OpenLabel { leg, slot })
}

fn fac(head: &str, args: Vec<Label>) -> ExplicitFactor {
    ExplicitFactor {
        head: match head.strip_prefix("delta:") {
            Some(s) => Head::Delta(s.to_owned()),
            None => Head::Tensor(head.to_owned()),
        },
        args,
    }
}

fn term(factors: Vec<ExplicitFactor>) -> ExplicitTerm {
    ExplicitTerm {
        coef: Qi::one(),
        params: Default::default(),
        dims: Default::default(),
        factors,
    }
}

#[test]
fn the_walk_refuses_by_name() {
    let m = model(&five_space());
    let graphs = build(&m, &["Q", "Qbar"], 1);
    let legs = class_legs(&["Q".into(), "Qbar".into()], &graphs).unwrap();
    let fc = FlavourCtx::new(&m, &legs, "Q_Qbar").unwrap().unwrap();
    // leg 1 = Q (G.F, W.F, gen.Q), leg 2 = Qbar (G.Fbar, W.Fbar, gen.Qbar)
    let gauge = || vec![fac("delta:G.F", vec![o(1, 0), o(2, 0)]), fac("delta:W.F", vec![o(1, 1), o(2, 1)])];
    let ok = term([gauge(), vec![fac("delta:gen.Q", vec![o(1, 2), o(2, 2)])]].concat());
    let s = fc.split(&m, &ok, "g").unwrap();
    assert_eq!(s.flavour.to_string(), "[1]_(0,0)");
    assert_eq!(s.gauge.factors.len(), 2);
    let e = fc.split(&m, &term(gauge()), "g").unwrap_err();
    assert_eq!(e.name, "flavour_labels", "{e:?}");
    // y_u on (Qbar, Q): its column is gen.U, the label's space gen.Q
    let bad = term([gauge(), vec![fac("y_u", vec![o(2, 2), o(1, 2)])]].concat());
    let e = fc.split(&m, &bad, "g").unwrap_err();
    assert_eq!(e.name, "flavour_type", "{e:?}");
    // a summed label between a flavour factor and a gauge factor
    let s1 = Label::Summed(1);
    let mixed = term(vec![
        fac("delta:G.F", vec![o(1, 0), o(2, 0)]),
        fac("TW", vec![s1, o(2, 1), o(1, 1)]),
        fac("y_u", vec![o(2, 2), s1]),
    ]);
    let e = fc.split(&m, &mixed, "g").unwrap_err();
    assert_eq!(e.name, "flavour_mixed_factor", "{e:?}");
    // a two-letter chain and a trace with N_g: the walk's factor
    let (s2, s3, s4) = (Label::Summed(2), Label::Summed(3), Label::Summed(4));
    let mut t = term([
        gauge(),
        vec![
            fac("y_d", vec![o(2, 2), s2]),
            fac("y_d_dag", vec![s2, o(1, 2)]),
            fac("y_e_dag", vec![s3, s4]),
            fac("y_e", vec![s4, s3]),
        ],
    ]
    .concat());
    t.dims.symbols.insert("N_g".into(), 2);
    let s = fc.split(&m, &t, "g").unwrap();
    assert_eq!(s.flavour.to_string(), "N_g^2 [y_d y_d^dag]_(0,0) Tr(y_e y_e^dag)");
    assert!(s.gauge.dims.symbols.is_empty());
}

#[test]
fn the_rotation_plant_and_a_non_canonical_text_are_refused() {
    let mut m = model(&five_space());
    // a trace off its smallest rotation (equal in value): the producer's canonical check refuses it
    m.plant = Plant::RotateFlavourTrace;
    let e = project(&m, &["H", "Hdag"], "sm_one_family").unwrap_err();
    assert!(e.starts_with("flavour_not_canonical "), "{e}");
    // a non-canonical text in a written line is refused by the reader
    m.plant = Plant::None;
    let (_, lines) = project(&m, &["H", "Hdag"], "sm_one_family").unwrap();
    let line = lines
        .iter()
        .find(|l| l.coordinates.iter().any(|c| c.flavour.as_deref() == Some("Tr(y_u y_u^dag)")))
        .unwrap();
    let mut v = line.to_json();
    for c in v["coordinates"].as_array_mut().unwrap() {
        if c["flavour"] == "Tr(y_u y_u^dag)" {
            c["flavour"] = json!("Tr(y_u^dag y_u)");
        }
    }
    let hw = words(&m, &["H", "Hdag"]);
    let e = CoordinatesLine::read(&v, value_form(&hw)).unwrap_err().to_string();
    assert!(e.contains("flavour_not_canonical"), "{e}");
    // a line with the flavour key under schema /1 is refused in the model's form
    let mut w = line.to_json();
    w["schema"] = json!("gamma5.multiplet.coordinates/1");
    let e = CoordinatesLine::read(&w, value_form(&hw)).unwrap_err().to_string();
    assert!(e.contains("flavour_schema") && e.contains("schema"), "{e}");
}

/// A hand-made flavour reading of a class (planted: the roles and spaces of its generation labels chosen by the test).
fn ctx_with(m: &NetModel, fields: &[&str], starts: &[(u32, &str)], ends: &[(u32, &str)]) -> FlavourCtx {
    let graphs = build(m, fields, 1);
    let f: Vec<String> = fields.iter().map(|s| s.to_string()).collect();
    let legs = class_legs(&f, &graphs).unwrap();
    let mut fc = FlavourCtx::new(m, &legs, &f.join("_")).unwrap().unwrap();
    fc.starts = starts.iter().map(|(l, s)| (OpenLabel { leg: *l, slot: 2 }, s.to_string())).collect();
    fc.ends = ends.iter().map(|(l, s)| (OpenLabel { leg: *l, slot: 2 }, s.to_string())).collect();
    fc
}

#[test]
fn every_reachable_refusal_of_the_walk_is_planted() {
    let m = model(&five_space());
    let gauge = || vec![fac("delta:G.F", vec![o(1, 0), o(2, 0)]), fac("delta:W.F", vec![o(1, 1), o(2, 1)])];
    let with = |extra: Vec<ExplicitFactor>| term([gauge(), extra].concat());
    let (s1, s2) = (Label::Summed(1), Label::Summed(2));
    let check = |fc: &FlavourCtx, t: &ExplicitTerm, name: &str, detail: &str| {
        let e = fc.split(&m, t, "g").unwrap_err();
        assert_eq!(e.name, name, "{e:?}");
        assert!(e.detail.contains(detail), "{e:?} (wanted {detail:?})");
    };
    let q = ctx_with(&m, &["Q", "Qbar"], &[(2, "gen.Qbar")], &[(1, "gen.Q")]);
    let id = || fac("delta:gen.Q", vec![o(1, 2), o(2, 2)]);
    check(&q, &with(vec![fac("delta:gen.Q", vec![o(1, 2), o(3, 2)])]), "flavour_labels", "is not a generation slot of the class");
    check(&q, &with(vec![id(), id()]), "flavour_labels", "used twice");
    check(&q, &with(vec![id(), fac("y_u", vec![s1, s2])]), "flavour_labels", "not used twice by the flavour factors");
    check(
        &q,
        &with(vec![fac("delta:gen.Q", vec![s1, o(2, 2)]), fac("delta:gen.Q", vec![o(1, 2), s1])]),
        "flavour_type",
        "a delta with a summed label",
    );
    // planted roles: the Q leg's label read as a second start, the delta then runs from a start to a start
    let two_starts = ctx_with(&m, &["Q", "Qbar"], &[(2, "gen.Qbar"), (1, "gen.Q")], &[]);
    check(&two_starts, &with(vec![id()]), "flavour_labels", "a path from a start to a start label");
    // planted roles: both labels ends, the delta lies off every chain
    let two_ends = ctx_with(&m, &["Q", "Qbar"], &[], &[(2, "gen.Qbar"), (1, "gen.Q")]);
    check(&two_ends, &with(vec![id()]), "flavour_labels", "a delta off the chains");
    // planted roles on Q Ubar H: a start label on a letter's column; then a cycle walk ending on an open label
    let t = term(vec![fac("y_u_dag", vec![o(2, 2), o(1, 2)])]);
    let qu = ctx_with(&m, &["Q", "Ubar", "H"], &[(1, "gen.Q")], &[(2, "gen.Ubar")]);
    check(&qu, &t, "flavour_type", "a start label on a letter's column");
    let qu_ends = ctx_with(&m, &["Q", "Ubar", "H"], &[], &[(2, "gen.Ubar"), (1, "gen.Q")]);
    check(&qu_ends, &t, "flavour_labels", "a path that ends on a label without a start");
    // planted spaces: two conjugate labels whose letters meet on their columns
    let qq = ctx_with(&m, &["Q", "Qbar"], &[(1, "gen.Qbar"), (2, "gen.Qbar")], &[]);
    let t = term(vec![fac("y_u", vec![o(1, 2), s1]), fac("y_d", vec![o(2, 2), s1])]);
    check(&qq, &t, "flavour_type", "a column met by");
}
