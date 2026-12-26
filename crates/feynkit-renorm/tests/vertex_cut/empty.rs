//! The proof that a class has no graph in ONE HALF of an order. A class may have graphs without a counterterm vertex
//! and none with one: the plan of the graphs with one then needs a proof for its own half, which no proof about the
//! whole order gives. At order two it is the route `one-loop-cycle` (`feynkit_renorm::one_loop_route`), whose own
//! count is compared here with the generator's.

use feynkit_renorm::empty_groups::RuleSet;
use feynkit_renorm::group_plan::plan3::{PlanLeg, ProofContext, decide, empty_proof};
use feynkit_renorm::one_loop_route::{CycleRules, ROUTE, search, search_under};

use super::*;

const HALF: VertexCut = VertexCut::Counterterms;

/// [`model_text`] with one more finite counterterm of loop order 1: the quark-gluon rule with these legs and with the
/// coupling of the example's finite counterterm.
fn with_counterterm(particles: [&str; 3]) -> String {
    let mut d: Value = serde_json::from_str(&model_text()).unwrap();
    let rules = d["vertex_rules"].as_array_mut().unwrap();
    let mut rule = rules.iter().find(|r| r["name"] == "V_QQG").unwrap().clone();
    let changes = [
        ("name", json!("FCT1_NEW")),
        ("operator", json!("Q_L_G")),
        ("role", json!("ct_finite")),
        ("loop_order", json!(1)),
        ("couplings", json!([["GC_FCT1_GG_L"]])),
    ];
    for (field, value) in changes {
        rule[field] = value;
    }
    rule["particles"] = json!(particles);
    rules.push(rule);
    d.to_string()
}

fn class_of(fields: &[(&str, &str)], ghost_number: i32) -> Plan3Class {
    let class_fields: Vec<String> = fields.iter().map(|(field, _)| (*field).to_owned()).collect();
    let leg = |(leg, (field, particle)): (u32, &(&str, &str))| PlanLeg {
        leg,
        field: (*field).into(),
        particle: (*particle).into(),
        antiparticle: particle.ends_with('~'),
        slots: Vec::new(),
    };
    let legs = (1..).zip(fields).map(leg).collect();
    Plan3Class { id: class_fields.join("_"), class_fields, ghost_number, legs, ..class(None) }
}

fn gluon_pair() -> Plan3Class {
    class_of(&[("G", "G"), ("G", "G")], 0)
}

/// What the proofs read, of one model file.
struct Read {
    scheme: Scheme,
    rules: RuleSet,
    cycle: CycleRules,
    port: feynkit_renorm::spec::Model,
}

impl Read {
    fn new(text: &str) -> Self {
        Self {
            scheme: Scheme::from_text(text).unwrap(),
            rules: RuleSet::from_text(text).unwrap(),
            cycle: CycleRules::from_text(text).unwrap(),
            port: feynkit_renorm::spec::Model::builtin("sm_one_family").unwrap(),
        }
    }

    fn ctx(&self) -> ProofContext<'_> {
        ProofContext { port: &self.port, scheme: &self.scheme, rules: &self.rules, cycle: Some(&self.cycle) }
    }
}

fn counted(text: &str, c: &Plan3Class, cut: VertexCut) -> BTreeMap<usize, usize> {
    let (scheme, model) = (Scheme::from_text(text).unwrap(), Arc::new(Model::from_json(text).unwrap()));
    match count_class(&model, &scheme, 2, c, cut) {
        GroupCount::Counted { per_loops, .. } => per_loops,
        GroupCount::Error { message, .. } => panic!("{}: {message}", c.id),
    }
}

/// With the example's counterterm of the gluon line alone, and with one more that has a leg outside the loop.
#[test]
fn the_route_counts_the_graphs_with_a_counterterm_vertex_as_the_generator_does() {
    let (g, q, qbar, gh, ghbar) = (("G", "G"), ("Q", "Q"), ("Qbar", "Q~"), ("ghG", "ghG"), ("ghGbar", "ghG~"));
    // the class, its ghost number, its number of graphs in the two models by hand (the gluon line of the loop carries
    // the first counterterm; one of the quark's vertices with a gluon is the second one)
    let classes: [(&[(&str, &str)], i32, Option<[usize; 2]>); 7] = [
        (&[g, g], 0, Some([0, 2])),
        (&[q, qbar], 0, Some([1, 3])),
        (&[q, qbar, g], 0, Some([1, 4])),
        (&[gh, ghbar], 0, Some([1, 1])),
        (&[gh, q, qbar], 1, None),
        (&[gh, g], 1, None),
        (&[q, q, qbar, qbar], 0, None),
    ];
    let mut with_a_breaking_vertex = 0;
    for (k, text) in [model_text(), with_counterterm(["Q~", "Q", "G"])].iter().enumerate() {
        let rules = CycleRules::from_text(text).unwrap();
        for (fields, ghost, by_hand) in classes {
            let c = class_of(fields, ghost);
            let found = search_under(&rules, &c.tuple(), (2, HALF), ghost as usize).unwrap();
            let generated: usize = counted(text, &c, HALF).values().sum();
            assert_eq!(found.graphs.len(), generated, "{} in the model {k}: {:?}", c.id, found.graphs);
            if let Some(n) = by_hand {
                assert_eq!(generated, n[k], "{} in the model {k}", c.id);
            }
            with_a_breaking_vertex += if ghost == 1 { generated } else { 0 };
        }
    }
    assert!(with_a_breaking_vertex > 0);
    // no other selection of an order above one is the route's
    let rules = CycleRules::from_text(&model_text()).unwrap();
    let c = gluon_pair();
    for of in [(2, VertexCut::Uncut), (2, CUT), (3, HALF), (1, HALF), (1, CUT)] {
        let e = search_under(&rules, &c.tuple(), of, 0).unwrap_err();
        assert!(e.starts_with("OrderNotOne"), "{of:?}: {e}");
    }
    assert!(search(&rules, &c.tuple(), 2, 0).unwrap_err().starts_with("OrderNotOne"));
}

/// The gluon's two-point class: six graphs of order two, none of them with a counterterm vertex. Its class in the plan
/// of the other half is decided, written, read and proved again; a proof that says less, or a model in which the class
/// has a graph, is refused.
#[test]
fn a_class_with_graphs_in_the_other_half_only_is_proved_empty() {
    let text = model_text();
    let read = Read::new(&text);
    let decided = |cut: VertexCut, per_loops: BTreeMap<usize, usize>| {
        let mut p = plan(cut, 2, BTreeMap::new());
        p.header.model_sha256.clone_from(&read.scheme.model_sha256);
        p.classes = vec![gluon_pair()];
        let count = GroupCount::Counted { per_loops, seconds: 0.0 };
        decide(&mut p.classes[0], &p.header, Some(&count), None, &read.ctx());
        p
    };
    assert_eq!(counted(&text, &gluon_pair(), VertexCut::Uncut), BTreeMap::from([(1, 0), (2, 6)]));
    let p = decided(HALF, counted(&text, &gluon_pair(), HALF));
    let c = &p.classes[0];
    assert_eq!((c.status, &c.graphs), (Some(ClassStatus::ProvedEmpty), &Some(BTreeMap::from([(1, 0)]))), "{:?}", c.refusal);
    let proof = c.proof.as_ref().unwrap();
    assert_eq!((&proof["route"], &proof["proof"]["order"], &proof["proof"]["graphs"]), (&json!(ROUTE), &json!(2), &json!(0)));
    let doc = p.to_json();
    let back = Plan3::read_with_cut(&doc.to_string()).unwrap();
    assert_eq!(back, p);
    assert_eq!(back.verify_proofs(&read.ctx()), Ok(1));
    // the same proof as one of order one: not the plan's
    let mut less = back;
    less.classes[0].proof.as_mut().unwrap()["proof"]["order"] = json!(1);
    assert!(less.verify_proofs(&read.ctx()).unwrap_err().contains("the re-run proof differs"));
    // the whole order has graphs of two loops, of which the route says nothing
    let whole = decided(VertexCut::Uncut, BTreeMap::from([(1, 0), (2, 0)]));
    let refusal = whole.classes[0].refusal.as_ref().unwrap();
    assert!(refusal.name == "undecided_empty" && refusal.detail.contains("OrderNotOne"), "{refusal:?}");
    // a counterterm on the quark loop: the class has graphs, whatever a count says
    let planted = Read::new(&with_counterterm(["Q~", "Q", "G"]));
    let e = empty_proof(&planted.ctx(), 2, HALF, &gluon_pair()).unwrap_err();
    assert!(e.contains("OneLoopGraphsFound: the route finds 2"), "{e}");
}

/// The half without a counterterm vertex (campaign A's): a proof about the whole order stands as it was; where a
/// counterterm breaks the quark number, the rules of loop order 0 alone prove this half empty, and say so.
#[test]
fn the_half_without_a_counterterm_vertex_is_proved_from_its_own_rules() {
    let pair = class_of(&[("Q", "Q"), ("Q", "Q")], 0);
    let read = Read::new(&model_text());
    let whole = empty_proof(&read.ctx(), 2, VertexCut::Uncut, &pair).unwrap();
    assert_eq!(whole["route"], "charge");
    for cut in [CUT, HALF] {
        assert_eq!(empty_proof(&read.ctx(), 2, cut, &pair).unwrap(), whole, "{}", cut.describe());
    }
    let broken = Read::new(&with_counterterm(["Q", "Q", "G"]));
    assert!(empty_proof(&broken.ctx(), 2, VertexCut::Uncut, &pair).is_err());
    let half = empty_proof(&broken.ctx(), 2, CUT, &pair).unwrap();
    assert_eq!(half["route"], "charge");
    assert_eq!(half["proof"]["rules"], "of loop order 0 only: the plan's graphs have no other vertex");
}
