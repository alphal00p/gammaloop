//! Equivalent writings of one model give the same amplitudes and cross sections.
//!
//! The couplings of a vertex rule with anticommuting legs are the coefficients
//! of the monomial with its odd fields in the order of `grassmann_order`, the
//! first field differentiated first. A rule that declares no order and has two
//! odd legs is meant in the order antiparticle, self-conjugate, particle,
//! whether the two are conjugates of each other or not. The same model can
//! then be written in other ways:
//!
//! 1. `grassmann_order` permuted, every coefficient of the rule's couplings
//!    multiplied by the sign of the permutation;
//! 2. `particles` permuted, the leg numbers of the Lorentz and colour
//!    structures and the positions in `grassmann_order` carried along;
//! 3. the lists in another order and the names changed throughout (PDG codes
//!    stay: their sign tells an antiparticle).
//!
//! The reference is the native-ghost fixture with the meant order declared on
//! every rule with two or more odd legs. Every writing must give the same
//! signed sum of tree diagrams (the same diagrams where the amplitude cannot
//! be built) and the same forward graphs of the cross section once the names
//! are undone; the names and the order of the diagrams may change. The sum
//! is compared without the BMHV index-space markers; a diagram or forward
//! graph keeps its markers and is compared as factor times numerator, without
//! its denominators. What differs at present is listed in
//! [`KNOWN_DIFFERENCES`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use feynkit_amplitude::AmplitudeOptions;
use feynkit_generator::{
    GenerationError, GenerationOptions, GrassmannSignMode, NumeratorGrouping, Process,
};
use feynkit_graph::expressions::evaluate_overall_factor;
use feynkit_graph::{
    DiagramEndpoint, DiagramHalfEdge, FeynmanDiagram, NumeratorInterface, symbols,
};
use feynkit_model::Model;
use idenso::IndexTooling;
use idenso::cook::{CookMode, CookSettings};
use idenso::tensor::{AlgebraSettings, ContractSettings, SymbolicTensor};
use serde_json::{Value, json};
use spenso::shadowing::TensorCollectFilter;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::slot::{SlotMatch, SlotMatcher};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::id::{ConditionResult, Replacement};
use symbolica::parser::ParseSettings;
use symbolica::printer::CanonicalOrderingSettings;
use symbolica::{function, symbol};

const QUARKS: &str = "Q1 Q1~ -> G G";
const GHOSTS: &str = "ghW1 W1 -> ghW2 W2";

/// A compared quantity: the process and what of it.
type Cell = (&'static str, &'static str);

/// The quark amplitude is compared as its signed sum. The amplitude of the
/// ghost process cannot be built at this commit (`Amplitude` expects a spin
/// slot on every external leg of spin other than 1, ghosts included), so its
/// tree diagrams are matched one to one, as the forward graphs are.
const CELLS: [Cell; 8] = [
    (QUARKS, "amplitude chain"),
    (QUARKS, "amplitude wick"),
    (QUARKS, "amplitude auto"),
    (GHOSTS, "diagrams chain"),
    (GHOSTS, "diagrams wick"),
    (GHOSTS, "diagrams auto"),
    (QUARKS, "cross section chain"),
    (QUARKS, "cross section auto"),
];

/// The (writing, process, quantity) that differ from the reference at this
/// commit. Everything else must agree. Remove an entry once it is repaired:
/// the test then fails until the entry is gone, and requires agreement there.
/// An entry says that the cell differs, not how.
const KNOWN_DIFFERENCES: &[(&str, &str, &str)] = &[];

/// The seeds of the three changes: each change draws from its own stream, so
/// that change 1 draws the same permutations alone and with the others. The
/// draws of changes 1 and 2 on the rules of the two processes are asserted.
const ORDER_SEED: u64 = 0x5EED_0000;
const LEG_SEED: u64 = 0x5EED_001A;
const NAME_SEED: u64 = 0x5EED_0003;

/// SplitMix64: a fixed pseudo-random stream without a new dependency.
struct Stream(u64);

impl Stream {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A permutation of `0..n` (Fisher-Yates): position `k` takes element `p[k]`.
    fn permutation(&mut self, n: usize) -> Vec<usize> {
        let mut permutation: Vec<usize> = (0..n).collect();
        for i in (1..n).rev() {
            let j = (self.next() % (i as u64 + 1)) as usize;
            permutation.swap(i, j);
        }
        permutation
    }
}

fn is_odd_permutation(permutation: &[usize]) -> bool {
    let mut inversions = 0;
    for i in 0..permutation.len() {
        for j in i + 1..permutation.len() {
            inversions += usize::from(permutation[i] > permutation[j]);
        }
    }
    inversions % 2 == 1
}

fn is_identity(permutation: &[usize]) -> bool {
    permutation.iter().enumerate().all(|(k, &p)| k == p)
}

fn s<E: std::fmt::Display>(error: E) -> String {
    error.to_string()
}

fn fixture() -> Value {
    serde_json::from_str(include_str!("fixtures/bmhv_native_v2.json")).unwrap()
}

fn rules_mut(definition: &mut Value) -> &mut Vec<Value> {
    definition["vertex_rules"].as_array_mut().unwrap()
}

fn strings(list: &Value) -> Vec<String> {
    list.as_array()
        .unwrap()
        .iter()
        .map(|item| item.as_str().unwrap().to_owned())
        .collect()
}

fn positions(list: &Value) -> Vec<usize> {
    list.as_array()
        .unwrap()
        .iter()
        .map(|item| item.as_u64().unwrap() as usize)
        .collect()
}

fn by_name(list: &Value) -> BTreeMap<String, Value> {
    list.as_array()
        .unwrap()
        .iter()
        .map(|item| (item["name"].as_str().unwrap().to_owned(), item.clone()))
        .collect()
}

fn text(value: &Value) -> String {
    value.as_str().unwrap().to_owned()
}

/// An expression of the model file, read as the model reads it.
fn parse(text: &str) -> Atom {
    Atom::parse(&text.replace("**", "^"), "UFO", ParseSettings::default())
        .unwrap_or_else(|error| panic!("{text}: {error}"))
}

/// An expression written as the model writes it.
fn export(atom: &Atom) -> String {
    atom.to_canonically_ordered_string(
        CanonicalOrderingSettings::new()
            .include_namespace(true)
            .include_attributes(false)
            .hide_namespace(Some("UFO")),
    )
}

fn particle_is_odd(model: &Model, name: &str) -> bool {
    let id = model
        .particle_id(name)
        .unwrap_or_else(|error| panic!("{name}: {error}"));
    model.particle_by_id(id).unwrap().is_grassmann_odd()
}

fn particle_is_anti(model: &Model, name: &str) -> bool {
    let id = model
        .particle_id(name)
        .unwrap_or_else(|error| panic!("{name}: {error}"));
    model.particle_by_id(id).unwrap().is_antiparticle()
}

fn odd_legs(model: &Model, rule: &Value) -> Vec<usize> {
    strings(&rule["particles"])
        .iter()
        .enumerate()
        .filter(|(_, name)| particle_is_odd(model, name))
        .map(|(position, _)| position)
        .collect()
}

/// The order of the odd legs a rule means: its declaration; otherwise, for two
/// odd legs, antiparticle, self-conjugate, particle; otherwise, and for two
/// legs of the same kind, the order of its legs.
fn meant_order(model: &Model, rule: &Value) -> Option<Vec<usize>> {
    if let Some(order) = rule.get("grassmann_order") {
        return Some(positions(order));
    }
    let odd = odd_legs(model, rule);
    if odd.len() < 2 {
        return None;
    }
    let legs = strings(&rule["particles"]);
    if let [first, second] = odd[..] {
        let step = |position: usize| {
            let name = &legs[position];
            if model.particle_is_self_conjugate(model.particle_id(name).unwrap()) {
                1
            } else if particle_is_anti(model, name) {
                0
            } else {
                2
            }
        };
        if step(second) < step(first) {
            return Some(vec![second, first]);
        }
    }
    Some(odd)
}

/// One writing of the model, with the reference name of every particle,
/// parameter and rule it renamed.
#[derive(Clone)]
struct Writing {
    label: &'static str,
    definition: Value,
    particles: BTreeMap<String, String>,
    parameters: BTreeMap<String, String>,
    rules: BTreeMap<String, String>,
}

impl Writing {
    fn new(label: &'static str, definition: Value) -> Self {
        Self {
            label,
            definition,
            particles: BTreeMap::new(),
            parameters: BTreeMap::new(),
            rules: BTreeMap::new(),
        }
    }

    fn named(&self, label: &'static str) -> Self {
        let mut writing = self.clone();
        writing.label = label;
        writing
    }

    fn model(&self) -> Arc<Model> {
        Arc::new(
            Model::from_json(&self.definition.to_string())
                .unwrap_or_else(|error| panic!("{}: {error}", self.label)),
        )
    }

    /// This writing's name of a reference particle.
    fn particle(&self, reference: &str) -> String {
        self.particles
            .iter()
            .find(|(_, name)| name.as_str() == reference)
            .map(|(this, _)| this.clone())
            .unwrap_or_else(|| reference.to_owned())
    }

    fn reference_particle(&self, name: &str) -> String {
        self.particles
            .get(name)
            .cloned()
            .unwrap_or_else(|| name.to_owned())
    }

    fn reference_parameter(&self, name: &str) -> String {
        self.parameters
            .get(name)
            .cloned()
            .unwrap_or_else(|| name.to_owned())
    }

    fn reference_rule(&self, name: &str) -> String {
        self.rules
            .get(name)
            .cloned()
            .unwrap_or_else(|| name.to_owned())
    }

    /// The reference names of the parameters in an expression.
    fn undo_names(&self, atom: &Atom) -> Atom {
        rename_parameters(atom, &self.parameters)
    }

    fn process(&self, process: &str) -> (Vec<String>, Vec<String>) {
        let (incoming, outgoing) = process.split_once("->").unwrap();
        let names = |side: &str| -> Vec<String> {
            side.split_whitespace()
                .map(|name| self.particle(name))
                .collect()
        };
        (names(incoming), names(outgoing))
    }
}

/// The parameters of an expression renamed by `names` (from the keys to the values).
fn rename_parameters(atom: &Atom, names: &BTreeMap<String, String>) -> Atom {
    let replacements: Vec<Replacement> = names
        .iter()
        .filter(|(from, to)| from != to)
        .map(|(from, to)| {
            Replacement::new(
                Atom::var(symbol!(&format!("UFO::{from}"))).to_pattern(),
                Atom::var(symbol!(&format!("UFO::{to}"))),
            )
        })
        .collect();
    if replacements.is_empty() {
        atom.clone()
    } else {
        atom.replace_multiple(&replacements)
    }
}

/// The reference: the fixture with the meant order declared on every rule
/// with two or more odd legs.
fn reference() -> Writing {
    let mut definition = fixture();
    let model = Model::from_json(&definition.to_string()).unwrap();
    for rule in rules_mut(&mut definition) {
        if let Some(order) = meant_order(&model, rule) {
            rule["grassmann_order"] = json!(order);
        }
    }
    Writing::new("reference", definition)
}

fn negate_numbers(value: &mut Value) {
    match value {
        Value::Number(number) => {
            *value = json!(-number.as_f64().unwrap());
        }
        Value::Array(items) => items.iter_mut().for_each(negate_numbers),
        Value::Object(entries) => entries.values_mut().for_each(negate_numbers),
        _ => {}
    }
}

fn negated_expression(text: &str) -> String {
    export(&(Atom::num(-1) * parse(text)))
}

/// A copy of a coupling with every coefficient negated, Laurent ones too.
fn negated_coupling(coupling: &Value, name: &str) -> Value {
    let mut copy = coupling.clone();
    copy["name"] = json!(name);
    copy["expression"] = json!(negated_expression(coupling["expression"].as_str().unwrap()));
    negate_numbers(&mut copy["value"]);
    if let Some(laurent) = copy.get_mut("laurent").filter(|laurent| !laurent.is_null()) {
        if let Some(terms) = laurent.get_mut("terms").and_then(Value::as_object_mut) {
            for term in terms.values_mut() {
                *term = json!(negated_expression(term.as_str().unwrap()));
            }
        }
        if let Some(values) = laurent.get_mut("values") {
            negate_numbers(values);
        }
    }
    copy
}

/// The rule's own negated copies of its couplings.
fn negate_couplings(rule: &mut Value, couplings: &BTreeMap<String, Value>, added: &mut Vec<Value>) {
    let rule_name = text(&rule["name"]);
    for row in rule["couplings"].as_array_mut().unwrap() {
        for cell in row.as_array_mut().unwrap() {
            let Some(name) = cell.as_str().map(str::to_owned) else {
                continue;
            };
            let copy = format!("{name}_{rule_name}");
            if !added
                .iter()
                .any(|coupling| coupling["name"] == copy.as_str())
            {
                added.push(negated_coupling(&couplings[&name], &copy));
            }
            *cell = json!(copy);
        }
    }
}

/// Change 1 on every rule with two or more odd legs: the declared order
/// permuted by `choose` (given the number of odd legs), the couplings negated
/// when the permutation is odd. Also returns the rules that were negated.
fn permute_orders(
    writing: &Writing,
    label: &'static str,
    mut choose: impl FnMut(usize) -> Vec<usize>,
) -> (Writing, Vec<String>) {
    let model = writing.model();
    let couplings = by_name(&writing.definition["couplings"]);
    let mut result = writing.named(label);
    let (mut added, mut negated) = (Vec::new(), Vec::new());
    for rule in rules_mut(&mut result.definition) {
        if odd_legs(&model, rule).len() < 2 {
            continue;
        }
        let name = text(&rule["name"]);
        let order = positions(
            rule.get("grassmann_order")
                .unwrap_or_else(|| panic!("{name} declares no order")),
        );
        let permutation = choose(order.len());
        rule["grassmann_order"] = json!(permutation.iter().map(|&k| order[k]).collect::<Vec<_>>());
        if is_odd_permutation(&permutation) {
            negate_couplings(rule, &couplings, &mut added);
            negated.push(name);
        }
    }
    result.definition["couplings"]
        .as_array_mut()
        .unwrap()
        .extend(added);
    (result, negated)
}

/// The leg numbers of a structure: tensor indices and momentum labels
/// separately, so that a planted error can move one without the other.
struct LegMap<'a> {
    index: &'a dyn Fn(i64) -> i64,
    momentum: &'a dyn Fn(i64) -> i64,
}

/// The number of index arguments of a tensor head of the model format.
fn index_arity(name: &str, arguments: usize) -> Option<usize> {
    match name {
        "UFO::Identity" | "UFO::IdentityL" | "UFO::Gamma5" | "UFO::ProjM" | "UFO::ProjP"
        | "UFO::C" | "UFO::Metric" => Some(2),
        "UFO::Gamma" | "UFO::T" | "UFO::f" | "UFO::d" | "UFO::EpsilonBar" | "UFO::T6"
        | "UFO::K6" | "UFO::K6Bar" => Some(3),
        "UFO::Sigma" => Some(4),
        // three colour indices or four Lorentz indices
        "UFO::Epsilon" if arguments == 3 || arguments == 4 => Some(arguments),
        "UFO::Epsilon" => Some(4),
        // index-space markers of the BMHV scheme around one index
        "bmhv::bar" | "bmhv::hat" => Some(1),
        _ => None,
    }
}

fn leg_number(view: AtomView, context: &str) -> i64 {
    match i64::try_from(view) {
        Ok(leg) if leg > 0 => leg,
        _ => panic!("{context}: {view} is not a leg number"),
    }
}

fn rebuild(head: Symbol, arguments: &[Atom]) -> Atom {
    let mut builder = FunctionBuilder::new(head);
    for argument in arguments {
        builder = builder.add_arg(argument);
    }
    builder.finish()
}

/// One index argument with its leg moved: a positive integer is a leg, a
/// negative one a summed index, `idx(shift, leg)` a leg, `dummy(k)` a summed
/// index, and the index-space wrappers hold one index.
fn relabel_index(view: AtomView, legs: &LegMap) -> Atom {
    if let Ok(number) = i64::try_from(view) {
        return match number {
            leg if leg > 0 => Atom::num((legs.index)(leg)),
            summed if summed < 0 => view.to_owned(),
            _ => panic!("index argument 0"),
        };
    }
    let AtomView::Fun(function) = view else {
        panic!("unknown index argument {view}");
    };
    let head = function.get_symbol();
    let arguments: Vec<AtomView> = function.iter().collect();
    match (head.get_name(), &arguments[..]) {
        ("UFO::idx", [shift, leg]) => {
            let leg = leg_number(*leg, "idx");
            rebuild(head, &[shift.to_owned(), Atom::num((legs.index)(leg))])
        }
        ("UFO::dummy", [_]) => view.to_owned(),
        ("UFO::Bar" | "UFO::Hat" | "bmhv::bar" | "bmhv::hat", [inner]) => {
            rebuild(head, &[relabel_index(*inner, legs)])
        }
        (name, _) => panic!(
            "unknown index head {name} with {} arguments",
            arguments.len()
        ),
    }
}

/// A Lorentz or colour structure with its leg numbers moved, on the parsed
/// expression: the argument positions of every tensor head are known, and an
/// unknown head is refused.
fn relabel_legs(view: AtomView, legs: &LegMap) -> Atom {
    match view {
        AtomView::Num(_) | AtomView::Var(_) => view.to_owned(),
        AtomView::Add(sum) => {
            let mut result = Atom::Zero;
            for term in sum.iter() {
                result = result + relabel_legs(term, legs);
            }
            result
        }
        AtomView::Mul(product) => {
            let mut result = Atom::num(1);
            for factor in product.iter() {
                result = result * relabel_legs(factor, legs);
            }
            result
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            relabel_legs(base, legs).pow(exponent)
        }
        AtomView::Fun(function) => {
            let head = function.get_symbol();
            let name = head.get_name();
            let arguments: Vec<AtomView> = function.iter().collect();
            let relabelled: Vec<Atom> = match name {
                "UFO::P" => match &arguments[..] {
                    [index, leg] => vec![
                        relabel_index(*index, legs),
                        Atom::num((legs.momentum)(leg_number(*leg, "P"))),
                    ],
                    _ => panic!(
                        "P with {} arguments: its momentum leg is implicit",
                        arguments.len()
                    ),
                },
                "UFO::PSlash" => match &arguments[..] {
                    [left, right, leg] => vec![
                        relabel_index(*left, legs),
                        relabel_index(*right, legs),
                        Atom::num((legs.momentum)(leg_number(*leg, "PSlash"))),
                    ],
                    _ => panic!(
                        "PSlash with {} arguments: its momentum leg is implicit",
                        arguments.len()
                    ),
                },
                _ => {
                    let Some(arity) = index_arity(name, arguments.len()) else {
                        panic!("unknown tensor head {name} in a structure");
                    };
                    assert_eq!(
                        arguments.len(),
                        arity,
                        "{name} with {} arguments",
                        arguments.len()
                    );
                    arguments
                        .iter()
                        .map(|argument| relabel_index(*argument, legs))
                        .collect()
                }
            };
            rebuild(head, &relabelled)
        }
    }
}

/// Change 2 on one rule: its legs in the order `permutation` gives (position
/// `k` takes leg `permutation[k]`), the leg numbers of its structures and the
/// positions of its declared order carried along. The rule gets its own copies
/// of its Lorentz structures. With `carry_momenta` false the momentum labels
/// stay behind (a planted error).
fn move_legs(
    rule: &mut Value,
    permutation: &[usize],
    structures: &BTreeMap<String, Value>,
    added: &mut Vec<Value>,
    carry_momenta: bool,
) {
    let name = text(&rule["name"]);
    let count = permutation.len();
    let mut inverse = vec![0; count];
    for (new, &old) in permutation.iter().enumerate() {
        inverse[old] = new;
    }
    let moved = |leg: i64| -> i64 {
        let old = usize::try_from(leg - 1)
            .ok()
            .filter(|&old| old < count)
            .unwrap_or_else(|| panic!("leg {leg} of {name}, which has {count} legs"));
        inverse[old] as i64 + 1
    };
    let kept = |leg: i64| leg;
    let momentum: &dyn Fn(i64) -> i64 = if carry_momenta { &moved } else { &kept };
    let legs = LegMap {
        index: &moved,
        momentum,
    };
    let particles = strings(&rule["particles"]);
    rule["particles"] = json!(
        permutation
            .iter()
            .map(|&old| particles[old].clone())
            .collect::<Vec<_>>()
    );
    let colours: Vec<String> = strings(&rule["color_structures"])
        .iter()
        .map(|colour| export(&relabel_legs(parse(colour).as_view(), &legs)))
        .collect();
    rule["color_structures"] = json!(colours);
    let mut lorentz = Vec::new();
    for structure in strings(&rule["lorentz_structures"]) {
        let copy = format!("{structure}_{name}");
        if !added
            .iter()
            .any(|existing| existing["name"] == copy.as_str())
        {
            let source = &structures[&structure];
            let spins = source["spins"].as_array().unwrap();
            added.push(json!({
                "name": copy,
                "spins": permutation.iter().map(|&old| spins[old].clone()).collect::<Vec<_>>(),
                "structure": export(&relabel_legs(
                    parse(source["structure"].as_str().unwrap()).as_view(),
                    &legs,
                )),
            }));
        }
        lorentz.push(copy);
    }
    rule["lorentz_structures"] = json!(lorentz);
    if let Some(order) = rule.get("grassmann_order").map(positions) {
        rule["grassmann_order"] = json!(order.iter().map(|&old| inverse[old]).collect::<Vec<_>>());
    }
}

/// Change 2 on every rule, the order of its legs drawn by `choose` (given the
/// number of legs). Also returns the permutation of every rule.
fn permute_legs(
    writing: &Writing,
    label: &'static str,
    mut choose: impl FnMut(usize) -> Vec<usize>,
) -> (Writing, BTreeMap<String, Vec<usize>>) {
    let structures = by_name(&writing.definition["lorentz_structures"]);
    let mut result = writing.named(label);
    let (mut added, mut draws) = (Vec::new(), BTreeMap::new());
    for rule in rules_mut(&mut result.definition) {
        let permutation = choose(rule["particles"].as_array().unwrap().len());
        draws.insert(text(&rule["name"]), permutation.clone());
        if !is_identity(&permutation) {
            move_legs(rule, &permutation, &structures, &mut added, true);
        }
    }
    result.definition["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .extend(added);
    (result, draws)
}

fn shuffled(stream: &mut Stream, list: &Value) -> Vec<Value> {
    let list = list.as_array().unwrap();
    stream
        .permutation(list.len())
        .into_iter()
        .map(|k| list[k].clone())
        .collect()
}

/// Change 3: particles, parameters, Lorentz structures, couplings, rules,
/// propagators and the structures and couplings of every rule in another
/// order, and their names changed, but for the zero parameter of the format.
/// The coupling orders, the model's name and a Laurent variable keep theirs.
fn rename_all(writing: &Writing, label: &'static str, stream: &mut Stream) -> Writing {
    let old = &writing.definition;
    let mut result = writing.named(label);

    let mut parameter_names = BTreeMap::new();
    let mut parameters = shuffled(stream, &old["parameters"]);
    for (k, parameter) in parameters.iter_mut().enumerate() {
        let name = text(&parameter["name"]);
        let new = if name == "ZERO" {
            name.clone()
        } else {
            format!("c{k}")
        };
        parameter["name"] = json!(new);
        parameter_names.insert(name, new);
    }
    let rename = |source: &str| export(&rename_parameters(&parse(source), &parameter_names));
    for parameter in &mut parameters {
        if let Some(expression) = parameter["expression"].as_str().map(str::to_owned) {
            parameter["expression"] = json!(rename(&expression));
        }
    }

    // A particle of positive PDG code names itself and its antiparticle, which
    // may have an entry of its own.
    let mut particle_names = BTreeMap::new();
    let mut particles = shuffled(stream, &old["particles"]);
    for (k, particle) in particles.iter().enumerate() {
        if particle["pdg_code"].as_i64().unwrap() > 0 {
            let (name, antiname) = (text(&particle["name"]), text(&particle["antiname"]));
            if antiname != name {
                particle_names.insert(antiname, format!("p{k}x"));
            }
            particle_names.insert(name, format!("p{k}"));
        }
    }
    for particle in &mut particles {
        for field in ["name", "antiname"] {
            let name = text(&particle[field]);
            let new = particle_names
                .get(&name)
                .unwrap_or_else(|| panic!("{name} has no particle of positive PDG code"));
            particle[field] = json!(new);
        }
        for field in ["mass", "width", "mass_squared"] {
            if let Some(parameter) = particle
                .get(field)
                .and_then(Value::as_str)
                .map(str::to_owned)
            {
                particle[field] = json!(parameter_names[&parameter]);
            }
        }
    }

    let mut lorentz_names = BTreeMap::new();
    let mut structures = shuffled(stream, &old["lorentz_structures"]);
    for (k, structure) in structures.iter_mut().enumerate() {
        lorentz_names.insert(text(&structure["name"]), format!("L{k}"));
        structure["name"] = json!(format!("L{k}"));
    }

    let mut coupling_names = BTreeMap::new();
    let mut couplings = shuffled(stream, &old["couplings"]);
    for (k, coupling) in couplings.iter_mut().enumerate() {
        coupling_names.insert(text(&coupling["name"]), format!("g{k}"));
        coupling["name"] = json!(format!("g{k}"));
        coupling["expression"] = json!(rename(coupling["expression"].as_str().unwrap()));
        if let Some(terms) = coupling
            .get_mut("laurent")
            .and_then(|laurent| laurent.get_mut("terms"))
            .and_then(Value::as_object_mut)
        {
            for term in terms.values_mut() {
                *term = json!(rename(term.as_str().unwrap()));
            }
        }
    }

    let mut rule_names = BTreeMap::new();
    let mut rules = shuffled(stream, &old["vertex_rules"]);
    for (k, rule) in rules.iter_mut().enumerate() {
        let new = format!("R{k}");
        rule_names.insert(new.clone(), writing.reference_rule(&text(&rule["name"])));
        rule["name"] = json!(new);
        rule["particles"] = json!(
            strings(&rule["particles"])
                .iter()
                .map(|name| particle_names[name].clone())
                .collect::<Vec<_>>()
        );
        let (colours, lorentz) = (
            strings(&rule["color_structures"]),
            strings(&rule["lorentz_structures"]),
        );
        let colour_order = stream.permutation(colours.len());
        let lorentz_order = stream.permutation(lorentz.len());
        let grid = rule["couplings"].clone();
        rule["color_structures"] = json!(
            colour_order
                .iter()
                .map(|&i| colours[i].clone())
                .collect::<Vec<_>>()
        );
        rule["lorentz_structures"] = json!(
            lorentz_order
                .iter()
                .map(|&j| lorentz_names[&lorentz[j]].clone())
                .collect::<Vec<_>>()
        );
        rule["couplings"] = json!(
            colour_order
                .iter()
                .map(|&i| lorentz_order
                    .iter()
                    .map(|&j| match grid[i][j].as_str() {
                        Some(coupling) => json!(coupling_names[coupling]),
                        None => Value::Null,
                    })
                    .collect::<Vec<_>>())
                .collect::<Vec<_>>()
        );
    }

    let mut propagators = shuffled(stream, &old["propagators"]);
    for (k, propagator) in propagators.iter_mut().enumerate() {
        propagator["name"] = json!(format!("prop{k}"));
        propagator["particle"] = json!(particle_names[&text(&propagator["particle"])]);
        for field in ["numerator", "denominator"] {
            if let Some(expression) = propagator[field].as_str().map(str::to_owned) {
                propagator[field] = json!(rename(&expression));
            }
        }
    }

    result.definition["parameters"] = json!(parameters);
    result.definition["particles"] = json!(particles);
    result.definition["lorentz_structures"] = json!(structures);
    result.definition["couplings"] = json!(couplings);
    result.definition["vertex_rules"] = json!(rules);
    result.definition["propagators"] = json!(propagators);
    result.particles = particle_names
        .iter()
        .map(|(old, new)| (new.clone(), writing.reference_particle(old)))
        .collect();
    result.parameters = parameter_names
        .iter()
        .map(|(old, new)| (new.clone(), writing.reference_parameter(old)))
        .collect();
    result.rules = rule_names;
    result
}

fn orders_permuted() -> (Writing, Vec<String>) {
    let mut stream = Stream(ORDER_SEED);
    permute_orders(&reference(), "orders permuted", |count| {
        stream.permutation(count)
    })
}

fn legs_permuted(
    writing: &Writing,
    label: &'static str,
) -> (Writing, BTreeMap<String, Vec<usize>>) {
    let mut stream = Stream(LEG_SEED);
    permute_legs(writing, label, |count| stream.permutation(count))
}

fn renamed(writing: &Writing, label: &'static str) -> Writing {
    rename_all(writing, label, &mut Stream(NAME_SEED))
}

/// A planted error: the quark-gluon rule's couplings negated, its order kept.
fn wrong_coupling_sign() -> Writing {
    let reference = reference();
    let couplings = by_name(&reference.definition["couplings"]);
    let mut result = reference.named("wrong coupling sign");
    let mut added = Vec::new();
    for rule in rules_mut(&mut result.definition) {
        if rule["name"] == "V_Q1Q1G" {
            negate_couplings(rule, &couplings, &mut added);
        }
    }
    assert_eq!(added.len(), 1);
    result.definition["couplings"]
        .as_array_mut()
        .unwrap()
        .extend(added);
    result
}

/// A planted error: the first two legs of the three-gluon rule exchanged in its
/// tensor indices but not in its momenta.
fn leg_not_carried() -> Writing {
    let reference = reference();
    let structures = by_name(&reference.definition["lorentz_structures"]);
    let mut result = reference.named("leg not carried");
    let mut added = Vec::new();
    for rule in rules_mut(&mut result.definition) {
        if rule["name"] == "V_GGG" {
            move_legs(rule, &[1, 0, 2], &structures, &mut added, false);
        }
    }
    assert_eq!(added.len(), 1);
    result.definition["lorentz_structures"]
        .as_array_mut()
        .unwrap()
        .extend(added);
    result
}

fn mode(name: &str) -> GrassmannSignMode {
    match name {
        "chain" => GrassmannSignMode::Chain,
        "wick" => GrassmannSignMode::Wick,
        "auto" => GrassmannSignMode::Auto,
        _ => panic!("unknown sign mode {name}"),
    }
}

fn tree_options(mode: GrassmannSignMode) -> GenerationOptions {
    GenerationOptions::default()
        .with_loop_count(0, 0)
        .unwrap()
        .threads(1)
        .max_vertices(2)
        .numerator_grouping(NumeratorGrouping::None)
        .grassmann_signs(mode)
}

/// Forward graphs of a two-to-two tree cross section: one loop, four vertices.
fn forward_options(mode: GrassmannSignMode) -> GenerationOptions {
    GenerationOptions::default()
        .with_loop_count(1, 1)
        .unwrap()
        .threads(1)
        .max_vertices(4)
        .numerator_grouping(NumeratorGrouping::None)
        .grassmann_signs(mode)
}

/// The contraction planner identifies equal factors by their text and gathers
/// them into powers. An index summed inside a bracket that also stands beside
/// the bracket, or a power of a bracket that holds a summed index, can then be
/// contracted to a wrong value without an error. What the tests hand to the
/// planner is checked first: no index may stand more than twice in one term,
/// sums multiplied out (a sum counts its largest term, a power multiplies). A
/// bracket holding a summed index raised to a power above one, or such an index
/// also beside its bracket, makes that index stand three times or more. An index
/// is the text of its label with the head of its representation: one label may
/// name slots of several representations.
fn planner_input_problem(view: AtomView) -> Option<String> {
    fn counts(view: AtomView, slots: &mut SlotMatcher) -> BTreeMap<String, usize> {
        let mut out = BTreeMap::new();
        let mut add = |inner: BTreeMap<String, usize>, times: usize, sum: bool| {
            for (name, n) in inner {
                let entry = out.entry(name).or_insert(0);
                *entry = if sum {
                    (*entry).max(n)
                } else {
                    *entry + n * times
                };
            }
        };
        match view {
            AtomView::Num(_) | AtomView::Var(_) => {}
            AtomView::Add(terms) => terms
                .iter()
                .for_each(|term| add(counts(term, slots), 1, true)),
            AtomView::Mul(factors) => factors
                .iter()
                .for_each(|factor| add(counts(factor, slots), 1, false)),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let times = i64::try_from(exponent).map_or(1, |k| k.unsigned_abs() as usize);
                add(counts(base, slots), times, false);
            }
            AtomView::Fun(function) => match slots.classify(view) {
                SlotMatch::Explicit(slot) if slot.is_concrete_index() => {}
                SlotMatch::Explicit(slot) => {
                    let head = slot.representation().head();
                    let name = format!("{}({})", head.get_stripped_name(), slot.index());
                    add(BTreeMap::from([(name, 1)]), 1, false);
                }
                SlotMatch::Opaque | SlotMatch::Other => function
                    .iter()
                    .for_each(|argument| add(counts(argument, slots), 1, false)),
            },
        }
        out
    }
    let (name, n) = counts(view, &mut SlotMatcher::default())
        .into_iter()
        .find(|(_, n)| *n > 2)?;
    Some(format!("the index {name} stands {n} times in one term"))
}

fn assert_planner_input(expression: &Atom, context: &str, stage: &str) {
    if let Some(problem) = planner_input_problem(expression.as_view()) {
        panic!("{context}: {stage} handed to the contraction is unsafe: {problem}");
    }
}

/// The canonical form of the amplitude tests; `context` names the writing and
/// the process for a refusal of the planner's input.
fn canonical_tensor(
    source: SymbolicTensor<PartialStructure>,
    context: &str,
) -> Result<SymbolicTensor<PartialStructure>, String> {
    assert_planner_input(source.expression(), context, "the source");
    let simplified = source
        .contract(ContractSettings::default().without_rank_one_tensors())
        .map_err(s)?
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(idenso::dirac::GammaSimplifySettings::default()),
            epsilon: true,
            ..Default::default()
        })
        .map_err(s)?;
    assert_planner_input(
        simplified.expression(),
        context,
        "the simplified expression",
    );
    let contracted = simplified
        .contract(ContractSettings {
            collect_chains: false,
            collect_traces: false,
            ..Default::default()
        })
        .map_err(s)?;
    let canonical = contracted
        .expression()
        .canonize::<AbstractIndex>(AbstractIndex::from)
        .map_err(s)?;
    SymbolicTensor::infer(canonical).map_err(s)
}

fn same(
    reference: &SymbolicTensor<PartialStructure>,
    other: &SymbolicTensor<PartialStructure>,
) -> Result<bool, String> {
    match other.coefficients_equal(reference, TensorCollectFilter::<0>::Tensors) {
        Ok(ConditionResult::True) => Ok(true),
        Ok(ConditionResult::False) => Ok(false),
        Ok(other) => Err(format!("comparison inconclusive: {other:?}")),
        Err(error) => Err(error.to_string()),
    }
}

/// The BMHV index-space markers removed, for the amplitude: at this commit
/// they are opaque factors of the numerator, and the amplitude's labels are
/// not mapped to the reference's. Diagrams and forward graphs keep them.
fn strip_markers(atom: &Atom) -> Atom {
    let mut result = atom.clone();
    for head in ["bmhv::bar", "bmhv::hat"] {
        let pattern = function!(symbol!(head), Atom::var(symbol!("x_")));
        result = result
            .replace(pattern.to_pattern())
            .with(Atom::one().to_pattern());
    }
    result
}

/// The signed sum of the tree diagrams of a process, canonical, with the
/// reference names, and for messages the evaluated factor of every diagram.
struct AmplitudeSum {
    sum: SymbolicTensor<PartialStructure>,
    ports: Vec<String>,
    factors: Vec<String>,
}

fn amplitude(
    writing: &Writing,
    model: &Arc<Model>,
    process: &str,
    mode: GrassmannSignMode,
) -> Result<AmplitudeSum, String> {
    let (incoming, outgoing) = writing.process(process);
    let generated = Process::new(
        incoming.iter().map(String::as_str),
        outgoing.iter().map(String::as_str),
    )
    .generate_diagrams(Arc::clone(model), &tree_options(mode))
    .map_err(s)?;
    if generated.diagrams.is_empty() {
        return Err("no diagrams".to_owned());
    }
    let factors = generated
        .diagrams
        .iter()
        .map(|diagram| {
            format!(
                "{}: {}",
                diagram.name(),
                evaluate_overall_factor(diagram.overall_factor().as_view())
            )
        })
        .collect();
    let amplitude = generated
        .into_amplitude(AmplitudeOptions::default())
        .map_err(s)?;
    let ports = amplitude
        .legs()
        .iter()
        .map(|leg| format!("{} {:?}", leg.index, leg.tensor_index))
        .collect();
    let expression = amplitude.expression().map_err(s)?;
    let renamed = writing.undo_names(&strip_markers(expression.expression()));
    let context = format!("{} {process} {mode:?}", writing.label);
    let sum = canonical_tensor(SymbolicTensor::infer(renamed).map_err(s)?, &context)?;
    Ok(AmplitudeSum {
        sum,
        ports,
        factors,
    })
}

/// An edge of a diagram or forward graph: its particle by reference name (the particle,
/// not the antiparticle; `reversed` when the edge carries the antiparticle),
/// its external leg, its stored endpoints and half-edges.
struct GraphEdge {
    id: usize,
    particle: String,
    reversed: bool,
    directed: bool,
    external: Option<(usize, String)>,
    ends: (Option<usize>, Option<usize>),
    hedges: (Option<usize>, Option<usize>),
}

/// A diagram or forward graph: its evaluated factor (for messages), its
/// vertices with their reference rule names, its edges, and the factor times
/// numerator, prefactor and projector with the couplings expanded, the
/// reference names and the labels uncooked.
struct Graph {
    name: String,
    factor: Atom,
    vertices: Vec<(usize, String)>,
    edges: Vec<GraphEdge>,
    expression: Atom,
    canonical: Option<SymbolicTensor<PartialStructure>>,
}

/// Cooked labels restored to their owners.
fn uncooked(atom: &Atom) -> Atom {
    let settings = CookSettings::indices().with_mode(CookMode::ReversibleEncoding);
    let mut current = atom.clone();
    for _ in 0..16 {
        let next = settings.uncook(current.as_view());
        if next == current {
            break;
        }
        current = next;
    }
    current
}

fn graph_data(writing: &Writing, model: &Model, diagram: &FeynmanDiagram) -> Result<Graph, String> {
    let mut vertices = Vec::new();
    for (id, vertex) in diagram.vertices() {
        let rule = match vertex.interaction {
            Some(rule) => writing.reference_rule(&model.vertex_rule_by_id(rule).map_err(s)?.name),
            None => "-".to_owned(),
        };
        vertices.push((id.0, rule));
    }
    let mut edges = Vec::new();
    for (id, ends, edge) in diagram.edges() {
        let particle = model.particle_by_id(edge.particle).map_err(s)?;
        let reversed = particle.is_antiparticle();
        let name = if reversed {
            model
                .particle_by_id(particle.antiparticle)
                .map_err(s)?
                .name
                .clone()
        } else {
            particle.name.clone()
        };
        let hedge = |endpoint| {
            diagram
                .half_edge_id(DiagramHalfEdge { edge: id, endpoint })
                .map(|hedge| hedge.0)
        };
        edges.push(GraphEdge {
            id: id.0,
            particle: writing.reference_particle(&name),
            reversed,
            directed: edge.directed,
            external: edge
                .external
                .as_ref()
                .map(|leg| (leg.index, format!("{:?}", leg.state))),
            ends: (ends.source.map(|v| v.0), ends.target.map(|v| v.0)),
            hedges: (
                hedge(DiagramEndpoint::Source),
                hedge(DiagramEndpoint::Target),
            ),
        });
    }
    // The factor stays in the compared product: a change of the declared order
    // may move a sign between the factor and the couplings.
    let factor = evaluate_overall_factor(diagram.overall_factor().as_view());
    let product = factor.clone()
        * diagram.numerator().expression().clone()
        * diagram.numerator_prefactor().expression().clone()
        * diagram.projector().expression().clone();
    let expression = writing.undo_names(&uncooked(&model.expand_couplings(&product)));
    Ok(Graph {
        name: diagram.name().to_owned(),
        factor,
        vertices,
        edges,
        expression,
        canonical: None,
    })
}

/// The tree diagrams of a process, or with `cross_section` its forward graphs.
fn graphs(
    writing: &Writing,
    model: &Arc<Model>,
    process: &str,
    mode: GrassmannSignMode,
    cross_section: bool,
) -> Result<Vec<Graph>, String> {
    let (incoming, outgoing) = writing.process(process);
    let generator = Process::new(
        incoming.iter().map(String::as_str),
        outgoing.iter().map(String::as_str),
    );
    let generated = if cross_section {
        generator.generate_cross_section(Arc::clone(model), &forward_options(mode))
    } else {
        generator.generate_diagrams(Arc::clone(model), &tree_options(mode))
    }
    .map_err(s)?;
    if generated.diagrams.is_empty() {
        return Err("no diagrams".to_owned());
    }
    generated
        .diagrams
        .iter()
        .map(|diagram| graph_data(writing, model, diagram))
        .collect()
}

fn canonical_graph(
    expression: &Atom,
    context: &str,
) -> Result<SymbolicTensor<PartialStructure>, String> {
    canonical_tensor(
        NumeratorInterface::admit(expression.clone(), None).map_err(s)?,
        context,
    )
}

/// The owners of one graph's labels in another: vertices, edges (with the
/// relative orientation) and half-edges.
#[derive(Default)]
struct Owners {
    vertices: BTreeMap<usize, usize>,
    edges: BTreeMap<usize, (usize, bool)>,
    hedges: BTreeMap<usize, usize>,
}

type Descriptor = (
    String,
    Option<(usize, String)>,
    Option<usize>,
    Option<usize>,
);

/// An edge as the matching sees it, its endpoints through `vertex`: the
/// particle runs from the first endpoint to the second; a self-conjugate
/// particle's endpoints are sorted.
fn descriptor(edge: &GraphEdge, vertex: &dyn Fn(Option<usize>) -> Option<usize>) -> Descriptor {
    let (mut from, mut to) = (vertex(edge.ends.0), vertex(edge.ends.1));
    if edge.reversed {
        std::mem::swap(&mut from, &mut to);
    }
    if !edge.directed && from > to {
        std::mem::swap(&mut from, &mut to);
    }
    (edge.particle.clone(), edge.external.clone(), from, to)
}

/// The vertex maps from `graph` onto `reference` that keep the reference rule.
fn vertex_maps(reference: &Graph, graph: &Graph) -> Vec<BTreeMap<usize, usize>> {
    fn extend(
        reference: &Graph,
        graph: &Graph,
        current: &mut BTreeMap<usize, usize>,
        maps: &mut Vec<BTreeMap<usize, usize>>,
    ) {
        let Some((vertex, rule)) = graph.vertices.get(current.len()) else {
            maps.push(current.clone());
            return;
        };
        for (image, image_rule) in &reference.vertices {
            if image_rule == rule && !current.values().any(|used| used == image) {
                current.insert(*vertex, *image);
                extend(reference, graph, current, maps);
                current.remove(vertex);
            }
        }
    }
    let mut maps = Vec::new();
    if reference.vertices.len() == graph.vertices.len() {
        extend(reference, graph, &mut BTreeMap::new(), &mut maps);
    }
    maps
}

fn permutations(items: &[usize]) -> Vec<Vec<usize>> {
    if items.len() <= 1 {
        return vec![items.to_vec()];
    }
    let mut result = Vec::new();
    for (k, &first) in items.iter().enumerate() {
        let mut rest = items.to_vec();
        rest.remove(k);
        for mut tail in permutations(&rest) {
            tail.insert(0, first);
            result.push(tail);
        }
    }
    result
}

/// The isomorphisms from `graph` onto `reference`: the vertices keep their
/// reference rule, the edges their reference particle, external leg and
/// endpoints. Parallel equal edges give one isomorphism per assignment.
fn isomorphisms(reference: &Graph, graph: &Graph) -> Vec<Owners> {
    let mut result = Vec::new();
    if reference.edges.len() != graph.edges.len() {
        return result;
    }
    let mut targets: Vec<(Descriptor, &GraphEdge)> = reference
        .edges
        .iter()
        .map(|edge| (descriptor(edge, &|v| v), edge))
        .collect();
    targets.sort_by(|a, b| a.0.cmp(&b.0));
    for vertex_map in vertex_maps(reference, graph) {
        let image = |v: Option<usize>| v.map(|v| vertex_map[&v]);
        let mut sources: Vec<(Descriptor, &GraphEdge)> = graph
            .edges
            .iter()
            .map(|edge| (descriptor(edge, &image), edge))
            .collect();
        sources.sort_by(|a, b| a.0.cmp(&b.0));
        if sources.iter().zip(&targets).any(|(a, b)| a.0 != b.0) {
            continue;
        }
        let mut pairings: Vec<Vec<usize>> = vec![(0..targets.len()).collect()];
        let mut start = 0;
        while start < targets.len() {
            let end = (start..targets.len())
                .find(|&k| targets[k].0 != targets[start].0)
                .unwrap_or(targets.len());
            if end - start > 1 {
                let group: Vec<usize> = (start..end).collect();
                pairings = pairings
                    .into_iter()
                    .flat_map(|pairing| {
                        permutations(&group).into_iter().map(move |order| {
                            let mut pairing = pairing.clone();
                            pairing[start..end].copy_from_slice(&order);
                            pairing
                        })
                    })
                    .collect();
            }
            start = end;
        }
        for pairing in pairings {
            let mut owners = Owners {
                vertices: vertex_map.clone(),
                ..Default::default()
            };
            for (k, (_, edge)) in sources.iter().enumerate() {
                let target = targets[pairing[k]].1;
                let aligned =
                    image(edge.ends.0) == target.ends.0 && image(edge.ends.1) == target.ends.1;
                owners.edges.insert(edge.id, (target.id, !aligned));
                let target_hedges = if aligned {
                    target.hedges
                } else {
                    (target.hedges.1, target.hedges.0)
                };
                for (from, to) in [
                    (edge.hedges.0, target_hedges.0),
                    (edge.hedges.1, target_hedges.1),
                ] {
                    if let (Some(from), Some(to)) = (from, to) {
                        owners.hedges.insert(from, to);
                    }
                }
            }
            result.push(owners);
        }
    }
    result
}

fn edge_heads() -> [Symbol; 9] {
    [
        symbols::edge_index(),
        symbols::momentum(),
        symbols::denominator(),
        symbols::u(),
        symbols::ubar(),
        symbols::v(),
        symbols::vbar(),
        symbols::epsilon(),
        symbols::epsilonbar(),
    ]
}

/// Owner labels (the first argument of the vertex, edge and half-edge heads)
/// moved to the reference graph; an edge momentum changes sign with the
/// orientation. Labels without an owner there are collected in `missing`.
fn relabel_owners(view: AtomView, owners: &Owners, missing: &mut BTreeSet<String>) -> Atom {
    match view {
        AtomView::Num(_) | AtomView::Var(_) => view.to_owned(),
        AtomView::Add(sum) => {
            let mut result = Atom::Zero;
            for term in sum.iter() {
                result = result + relabel_owners(term, owners, missing);
            }
            result
        }
        AtomView::Mul(product) => {
            let mut result = Atom::num(1);
            for factor in product.iter() {
                result = result * relabel_owners(factor, owners, missing);
            }
            result
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            relabel_owners(base, owners, missing)
                .pow(relabel_owners(exponent, owners, missing).as_view())
        }
        AtomView::Fun(function) => {
            let head = function.get_symbol();
            let mut arguments: Vec<Atom> = function
                .iter()
                .map(|argument| relabel_owners(argument, owners, missing))
                .collect();
            let mut negate = false;
            if let Some(owner) = function
                .iter()
                .next()
                .and_then(|argument| usize::try_from(argument).ok())
            {
                let image = if head == symbols::hedge_index() {
                    Some(owners.hedges.get(&owner).copied())
                } else if head == symbols::vertex_index() {
                    Some(owners.vertices.get(&owner).copied())
                } else if edge_heads().contains(&head) {
                    Some(owners.edges.get(&owner).map(|&(edge, flipped)| {
                        negate = flipped && head == symbols::momentum();
                        edge
                    }))
                } else {
                    None
                };
                match image {
                    Some(Some(new)) => arguments[0] = Atom::num(new as i64),
                    Some(None) => {
                        missing.insert(format!("{}({owner})", head.get_name()));
                    }
                    None => {}
                }
            }
            let rebuilt = rebuild(head, &arguments);
            if negate {
                Atom::num(-1) * rebuilt
            } else {
                rebuilt
            }
        }
    }
}

/// Whether some isomorphism carries the graph's expression onto the reference's.
fn equal_under_some(
    reference: &Graph,
    graph: &Graph,
    maps: &[Owners],
    context: &str,
) -> Result<bool, String> {
    let target = reference
        .canonical
        .as_ref()
        .expect("the reference graphs are canonical");
    let mut unmapped = None;
    for owners in maps {
        let mut missing = BTreeSet::new();
        let relabelled = relabel_owners(graph.expression.as_view(), owners, &mut missing);
        if !missing.is_empty() {
            unmapped = Some(format!(
                "{}: labels without counterpart {missing:?}",
                graph.name
            ));
            continue;
        }
        if same(target, &canonical_graph(&relabelled, context)?)? {
            return Ok(true);
        }
    }
    unmapped.map_or(Ok(false), Err)
}

enum Outcome {
    Amplitude(AmplitudeSum),
    Graphs(Vec<Graph>),
}

type Outcomes = BTreeMap<Cell, Result<Outcome, String>>;

fn outcomes(writing: &Writing) -> Outcomes {
    let model = writing.model();
    CELLS
        .iter()
        .map(|&(process, quantity)| {
            let (kind, sign_mode) = quantity.rsplit_once(' ').unwrap();
            let outcome = match kind {
                "amplitude" => {
                    amplitude(writing, &model, process, mode(sign_mode)).map(Outcome::Amplitude)
                }
                "diagrams" => {
                    graphs(writing, &model, process, mode(sign_mode), false).map(Outcome::Graphs)
                }
                "cross section" => {
                    graphs(writing, &model, process, mode(sign_mode), true).map(Outcome::Graphs)
                }
                _ => panic!("unknown quantity {quantity}"),
            };
            ((process, quantity), outcome)
        })
        .collect()
}

fn reference_outcomes() -> &'static Outcomes {
    static OUTCOMES: OnceLock<Outcomes> = OnceLock::new();
    OUTCOMES.get_or_init(|| {
        let mut outcomes = outcomes(&reference());
        for (cell, outcome) in &mut outcomes {
            match outcome {
                Ok(Outcome::Graphs(graphs)) => {
                    for graph in graphs {
                        graph.canonical = Some(
                            canonical_graph(
                                &graph.expression,
                                &format!("reference {cell:?} {}", graph.name),
                            )
                            .unwrap_or_else(|error| panic!("reference {cell:?}: {error}")),
                        );
                    }
                }
                Ok(Outcome::Amplitude(_)) => {}
                Err(error) => panic!("the reference fails on {cell:?}: {error}"),
            }
        }
        outcomes
    })
}

/// The difference of two amplitudes, if they differ.
fn compare_amplitudes(
    reference: &AmplitudeSum,
    other: &AmplitudeSum,
) -> Result<Option<String>, String> {
    if reference.ports != other.ports {
        return Ok(Some(format!(
            "the external ports differ: {:?}, reference {:?}",
            other.ports, reference.ports
        )));
    }
    let equal = same(&reference.sum, &other.sum)?;
    Ok((!equal).then(|| {
        format!(
            "the sums differ; diagram factors {:?}, reference {:?}",
            other.factors, reference.factors
        )
    }))
}

/// Diagrams or forward graphs matched one to one by an isomorphism that keeps
/// the rules of the vertices, then compared as factor times expression.
fn compare_graphs(
    reference: &[Graph],
    graphs: &[Graph],
    context: &str,
) -> Result<Option<String>, String> {
    let mut problems = Vec::new();
    if reference.len() != graphs.len() {
        problems.push(format!(
            "{} graphs, reference {}",
            graphs.len(),
            reference.len()
        ));
    }
    let mut used = vec![false; reference.len()];
    for graph in graphs {
        let matched = reference
            .iter()
            .enumerate()
            .filter(|(k, _)| !used[*k])
            .map(|(k, candidate)| (k, isomorphisms(candidate, graph)))
            .find(|(_, maps)| !maps.is_empty());
        let Some((k, maps)) = matched else {
            problems.push(format!("{}: no counterpart", graph.name));
            continue;
        };
        used[k] = true;
        let counterpart = &reference[k];
        if !equal_under_some(
            counterpart,
            graph,
            &maps,
            &format!("{context} {}", graph.name),
        )? {
            problems.push(format!(
                "{} (factor {}) differs from reference {} (factor {})",
                graph.name, graph.factor, counterpart.name, counterpart.factor
            ));
        }
    }
    Ok((!problems.is_empty()).then(|| problems.join("; ")))
}

/// The cells in which the writing differs from the reference. A writing that
/// fails to generate or cannot be compared stops the test, so that a failure
/// never counts as a difference.
fn differences(writing: &Writing) -> BTreeMap<Cell, String> {
    let reference = reference_outcomes();
    let outcomes = outcomes(writing);
    let mut found = BTreeMap::new();
    for cell in CELLS {
        let problem = match (&reference[&cell], &outcomes[&cell]) {
            (_, Err(error)) => Err(error.clone()),
            (Ok(Outcome::Amplitude(reference)), Ok(Outcome::Amplitude(other))) => {
                compare_amplitudes(reference, other)
            }
            (Ok(Outcome::Graphs(reference)), Ok(Outcome::Graphs(other))) => {
                compare_graphs(reference, other, &format!("{} {cell:?}", writing.label))
            }
            _ => unreachable!("the reference always succeeds with the same kind of outcome"),
        }
        .unwrap_or_else(|error| panic!("{}: {}, {} fails: {error}", writing.label, cell.0, cell.1));
        if let Some(problem) = problem {
            found.insert(cell, problem);
        }
    }
    found
}

fn known_differences(label: &str) -> BTreeSet<Cell> {
    KNOWN_DIFFERENCES
        .iter()
        .filter(|(writing, _, _)| *writing == label)
        .map(|&(_, process, quantity)| (process, quantity))
        .collect()
}

/// Exactly the `expected` cells differ from the reference.
fn assert_differences(writing: &Writing, expected: &BTreeSet<Cell>) {
    let found = differences(writing);
    for ((process, quantity), problem) in &found {
        eprintln!(
            "{}: {process}, {quantity} differs: {problem}",
            writing.label
        );
    }
    let unexpected: Vec<String> = found
        .iter()
        .filter(|(cell, _)| !expected.contains(*cell))
        .map(|((process, quantity), problem)| format!("{process}, {quantity}: {problem}"))
        .collect();
    let agreeing: Vec<String> = expected
        .iter()
        .filter(|cell| !found.contains_key(*cell))
        .map(|(process, quantity)| format!("{process}, {quantity}"))
        .collect();
    assert!(
        unexpected.is_empty() && agreeing.is_empty(),
        "{}:\n  differ from the reference but are not in KNOWN_DIFFERENCES:\n    {}\n  \
         agree with the reference but are in KNOWN_DIFFERENCES (repaired: remove these \
         entries):\n    {}",
        writing.label,
        unexpected.join("\n    "),
        agreeing.join("\n    "),
    );
}

fn assert_known_differences(writing: &Writing) {
    assert_differences(writing, &known_differences(writing.label));
}

/// The reference declares the meant orders and generates every diagram the
/// table relies on, so that none can vanish unseen.
#[test]
fn the_reference_has_the_meant_orders_and_diagrams() {
    let reference = reference();
    let order = |name: &str| {
        let rule = reference.definition["vertex_rules"]
            .as_array()
            .unwrap()
            .iter()
            .find(|rule| rule["name"] == name)
            .unwrap();
        positions(&rule["grassmann_order"])
    };
    // legs (Q1~, Q1, G): conjugates, antiparticle first
    assert_eq!(order("V_Q1Q1G"), [0, 1]);
    // legs (ghW1, ghW2~, W3): not conjugates, antiparticle first
    assert_eq!(order("V_ghW1ghW2W3"), [1, 0]);
    fn sorted(mut sets: Vec<Vec<&str>>) -> Vec<Vec<&str>> {
        sets.iter_mut().for_each(|set| set.sort());
        sets.sort();
        sets
    }
    let (q, g) = ("V_Q1Q1G", "V_GGG");
    for cell in CELLS {
        let graphs = match &reference_outcomes()[&cell] {
            Ok(Outcome::Graphs(graphs)) => graphs,
            Ok(Outcome::Amplitude(sum)) => {
                assert_eq!(sum.factors.len(), 3, "{cell:?}: s, t and u");
                continue;
            }
            Err(error) => unreachable!("{error}"),
        };
        // W3 and ghost exchange; s s, s t, t s, t t and t u
        let expected: Vec<Vec<&str>> = match cell.0 {
            GHOSTS => vec![
                vec!["V_ghW1ghW2W3", "V_W1W2W3"],
                vec!["V_ghW1ghW3W2", "V_ghW3ghW2W1"],
            ],
            _ => vec![
                vec![q, q, g, g],
                vec![q, q, q, g],
                vec![q, q, q, g],
                vec![q; 4],
                vec![q; 4],
            ],
        };
        let rules = |graph: &'static Graph| graph.vertices.iter().map(|(_, rule)| rule.as_str());
        let found = graphs
            .iter()
            .map(|graph| rules(graph).filter(|rule| *rule != "-").collect());
        assert_eq!(sorted(found.collect()), sorted(expected), "{cell:?}");
    }
}

/// Every entry of `KNOWN_DIFFERENCES` names a writing of this file and a
/// compared cell, so that no entry can stay behind unchecked.
#[test]
fn known_differences_name_writings_and_cells() {
    let writings = [
        "fixture",
        "orders permuted",
        "legs permuted",
        "fixture, legs permuted",
        "lists reordered and renamed",
        "all changes",
    ];
    for (writing, process, quantity) in KNOWN_DIFFERENCES {
        assert!(writings.contains(writing), "unknown writing {writing}");
        assert!(
            CELLS.contains(&(*process, *quantity)),
            "unknown cell {process}, {quantity}"
        );
    }
}

#[test]
fn the_fixture_as_written_differs_only_where_listed() {
    assert_known_differences(&Writing::new("fixture", fixture()));
}

#[test]
fn permuted_grassmann_orders_give_the_same_results() {
    let (writing, negated) = orders_permuted();
    let is_negated = |rule: &str| negated.iter().any(|name| name == rule);
    // the draws that KNOWN_DIFFERENCES assumes
    assert!(
        is_negated("V_Q1Q1G") && is_negated("V_ghW1ghW2W3") && is_negated("V_ghW1ghW3W2"),
        "{negated:?}"
    );
    assert!(!is_negated("V_ghW3ghW2W1"), "{negated:?}");
    assert_known_differences(&writing);
}

#[test]
fn permuted_rule_legs_give_the_same_results() {
    let (writing, draws) = legs_permuted(&reference(), "legs permuted");
    // every rule of the two processes moves; the odd legs change places
    for (rule, permutation) in [
        ("V_Q1Q1G", [2, 1, 0]),
        ("V_GGG", [2, 1, 0]),
        ("V_W1W2W3", [0, 2, 1]),
        ("V_ghW1ghW2W3", [2, 1, 0]),
        ("V_ghW1ghW3W2", [1, 2, 0]),
        ("V_ghW3ghW2W1", [1, 0, 2]),
    ] {
        assert_eq!(draws[rule], permutation, "{rule}");
    }
    assert_known_differences(&writing);
}

/// Change 2 on the fixture as written, where no order is declared: how the odd
/// legs of an undeclared rule are listed must not decide what the rule means.
/// With the draws asserted above, the three ghost rules of the ghost process
/// list the antighost first, where the fixture lists it second.
#[test]
fn permuted_legs_of_the_fixture_give_the_same_results() {
    let fixture = Writing::new("fixture", fixture());
    let (writing, _) = legs_permuted(&fixture, "fixture, legs permuted");
    assert_known_differences(&writing);
}

#[test]
fn reordered_and_renamed_lists_give_the_same_results() {
    assert_known_differences(&renamed(&reference(), "lists reordered and renamed"));
}

#[test]
fn all_changes_together_give_the_same_results() {
    let (orders, _) = orders_permuted();
    let (legs, _) = legs_permuted(&orders, "orders and legs permuted");
    assert_known_differences(&renamed(&legs, "all changes"));
}

/// The comparison sees a wrong coupling sign on the quark-gluon rule in every
/// quark quantity, and nothing else.
#[test]
fn a_wrong_coupling_sign_is_seen() {
    let expected = CELLS
        .into_iter()
        .filter(|(process, _)| *process == QUARKS)
        .collect();
    assert_differences(&wrong_coupling_sign(), &expected);
}

/// The comparison sees a leg number not carried along in the three-gluon rule
/// in every quark quantity, and nothing else.
#[test]
fn a_leg_number_not_carried_along_is_seen() {
    let expected = CELLS
        .into_iter()
        .filter(|(process, _)| *process == QUARKS)
        .collect();
    assert_differences(&leg_not_carried(), &expected);
}

#[test]
fn cross_sections_refuse_wick_signs() {
    let error = Process::new(["Q1", "Q1~"], ["G", "G"])
        .generate_cross_section(
            reference().model(),
            &forward_options(GrassmannSignMode::Wick),
        )
        .unwrap_err();
    assert!(
        matches!(error, GenerationError::UnsupportedWickSign { .. }),
        "{error}"
    );
}

/// The check of the planner's input refuses the three unsafe shapes, whatever the
/// form of the label, and lets pass a summed index reused in another term of a
/// sum and one label in two representations.
#[test]
fn unsafe_planner_input_is_refused() {
    let problem = |text: String| planner_input_problem(parse(&text).as_view());
    let [x, y, z] = ["x", "y", "z"].map(|name| format!("spenso::mink(4,{name})"));
    let twice = problem(format!("P({x})*Q({x})*P({x})*Q({x})"));
    let beside = problem(format!("(s+P({x})*T({x}))*P({x})*U({x})+5*m"));
    let squared = problem(format!("(g({x},{y})*P({x})*Q({y})+2*P({z})*Q({z}))^2"));
    let harmless = problem(format!("P({x})*Q({x})+R({x})*T({x})"));
    let two_spaces = problem(format!(
        "P({x})*Q({x})*u(spenso::bis(4,x))*v(spenso::bis(4,x))"
    ));
    let unusual_label = problem("P(spenso::mink(4,f(1,a+b)))^3".to_owned());
    for hit in [twice, beside, squared] {
        assert!(
            hit.as_deref().is_some_and(|p| p.contains("stands 4 times")),
            "{hit:?}"
        );
    }
    assert_eq!(harmless, None);
    assert_eq!(two_spaces, None);
    assert!(unusual_label.is_some_and(|p| p.contains("stands 3 times")));
}
