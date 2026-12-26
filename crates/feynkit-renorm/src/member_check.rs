//! THE graph-local check of ONE graph's key on the AGGREGATE paths, BEFORE any sum, contraction or flattening, whatever
//! the graph's flags or `clean` say. A sum of graphs of different loop counts is admitted by the class rule of its
//! order; a constant that a graph of fewer loops may not carry (or two illegal parts that cancel in the sum) is visible
//! only here.
//!
//! Its callers: the tagged group import ([`crate::engine_sets::read_group_record`], every member's record), the group
//! sum (`gammaloop_api::commands::renormalize::group_sum`, every member before it adds) and the contraction
//! (`gammaloop_api::commands::contract_networks`, the graph's keys before it contracts; after THE erasure, which stays
//! its own verified exception). The one-graph sources of the qualification read their translated values under the
//! graph's own loop count ([`crate::forest_keys::class_records::ClassRecordSource::for_one_graph`]). The final class
//! check of every sum is kept.
//!
//! The check ([`check_graph_key`]): first the native check of the model replacement of every carrier the key uses
//! ([`check_used_carriers`]); then, on the key value with every coupling or parameter that carries a constant
//! substituted ([`ConstantCarriers`]): no floating-point coefficient; no foreign master constant ([`foreign_master`]);
//! the key spelling turned into the store spelling ([`constants::key_to_store`]: an undeclared zeta value is refused);
//! no unknown scalar of the store namespace; every declared constant admitted at the key by THE raw rule
//! ([`constants::admitted_in_key`]) under the graph's scheme, ghost number and OWN validated loop count
//! ([`GraphRule`]); linear in the declared constants ([`constants::split_linear`]). The graph's rule is asked only when
//! a key holds a declared constant: a key without one is read as before, whatever its class's ghost number.

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::constants::{self, ConstantError, Ghost, Scheme};

/// The scheme, the ghost number and the validated loop count of ONE graph, bound to its class and its certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GraphRule {
    /// The scheme of the graph's key form.
    pub scheme: Scheme,
    /// The graph's ghost number.
    pub ghost: Ghost,
    /// The graph's own validated loop count (never the order of the sum it enters).
    pub loops: u32,
}

impl GraphRule {
    /// The rule of a graph of `loops` loops in a class whose ghost number is `class_ghost` (the sum over its incoming
    /// particles' written `ghost_number`). Tagged: the class's ghost number, 0 or 1. Direct (`certificate` the graph's
    /// own `constant`): the certificate's ghost number (`not_requested` 0; `complete`, `zero_convergent_root` and
    /// `incomplete` 1), equal to the class's.
    ///
    /// # Errors
    ///
    /// A ghost number other than 0 or 1; a direct graph without one of the four certificates, or whose certificate
    /// disagrees with its class.
    pub fn bind(scheme: Scheme, class_ghost: i64, certificate: Option<&str>, loops: u32) -> Result<Self, String> {
        use crate::direct::{COMPLETE, INCOMPLETE, NOT_REQUESTED, ZERO_CONVERGENT_ROOT};
        let class = u64::try_from(class_ghost).ok().and_then(Ghost::of_number);
        let ghost = match scheme {
            Scheme::Tagged => class.ok_or_else(|| format!("ghost number {class_ghost}, outside THE raw rule (refused)"))?,
            Scheme::Direct => {
                let certified = match certificate {
                    Some(NOT_REQUESTED) => Ghost::Zero,
                    Some(COMPLETE | ZERO_CONVERGENT_ROOT | INCOMPLETE) => Ghost::One,
                    _ => {
                        return Err(format!(
                            "the direct certificate {} of one graph is none of the four (refused)",
                            certificate.unwrap_or("(none)")
                        ));
                    }
                };
                if class != Some(certified) {
                    return Err(format!(
                        "the direct certificate {} (ghost number {certified}) against the class's ghost number {class_ghost} (refused)",
                        certificate.unwrap_or("(none)")
                    ));
                }
                certified
            }
        };
        Ok(Self { scheme, ghost, loops })
    }
}

/// The couplings and parameters of a model whose expression carries a constant (a declared one in either spelling,
/// an undeclared zeta value or a foreign master constant), each with its expression, the carrying parameters it names
/// substituted: the substitution the check runs before it reads a key (a constant that enters a key only through a
/// coupling is checked at the graph's key like a written one). A model none of whose expressions holds a constant has
/// none, and a key is read as written. A symbol is matched by its stripped name: a symbol of another namespace with
/// the same name is substituted too (at most a refusal, never an admission).
///
/// A carrying parameter `P` is also registered as `CC__P` with the same resolved value, as the translator binds both
/// names ([`crate::forest_keys::ForestCouplings::from_model_json`]; a written model's `complexconjugate(P)` is read
/// as `CC__P`), so a coupling that conjugates a carrying parameter carries too. An expression that
/// [`constants::check_native`] refuses (a floating-point coefficient, a foreign master constant), with no constant
/// otherwise, is a carrier too, so the check refuses it at the graph's own key before any sum, where a float coupling
/// could otherwise cancel an exact one. [`CarrierCensus`] names both kinds. That refusal is enforced on the
/// replacement itself ([`check_used_carriers`]), also for a foreign scalar that no later check reads (a symbol of the
/// namespace `vakint` outside the master lists).
#[derive(Clone, Debug, Default)]
pub struct ConstantCarriers(BTreeMap<String, Atom>);

/// What carrier discovery found beyond the constants (the census; names only): the expressions that are
/// carriers ONLY because [`constants::check_native`] refuses them, and the carrying parameters that a
/// coupling conjugates. Both empty on the model.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CarrierCensus {
    /// The parameters and couplings that carry only through a refusal of [`constants::check_native`] (a float or a
    /// foreign master constant in the resolved expression, no constant of the store or the key spelling).
    pub native_only: std::collections::BTreeSet<String>,
    /// The carrying parameters a coupling conjugates (`CC__P` in a written model, a `complexconjugate` call on `P` in
    /// FeynKit's model).
    pub conjugated: std::collections::BTreeSet<String>,
}

impl CarrierCensus {
    /// Whether both sets are empty.
    pub fn is_empty(&self) -> bool {
        self.native_only.is_empty() && self.conjugated.is_empty()
    }
}

impl ConstantCarriers {
    /// From the expressions of a model's parameters and couplings (name, expression).
    pub fn of_expressions(
        parameters: impl IntoIterator<Item = (String, Atom)>,
        couplings: impl IntoIterator<Item = (String, Atom)>,
    ) -> Self {
        Self::discover(parameters, couplings).0
    }

    /// The census of [`Self::of_expressions`] on the same expressions.
    pub fn census_of_expressions(
        parameters: impl IntoIterator<Item = (String, Atom)>,
        couplings: impl IntoIterator<Item = (String, Atom)>,
    ) -> CarrierCensus {
        Self::discover(parameters, couplings).1
    }

    /// Carrier discovery (the one implementation of [`Self::of_expressions`] and its census).
    fn discover(
        parameters: impl IntoIterator<Item = (String, Atom)>,
        couplings: impl IntoIterator<Item = (String, Atom)>,
    ) -> (Self, CarrierCensus) {
        let parameters: Vec<(String, Atom)> = parameters.into_iter().collect();
        let mut map = BTreeMap::new();
        let mut census = CarrierCensus::default();
        // the parameters that carry, through the carrying ones they name: a fixed point, one pass per parameter at most
        for _ in 0..=parameters.len() {
            let mut grew = false;
            for (name, expression) in &parameters {
                if map.contains_key(name) {
                    continue;
                }
                let resolved = substitute(expression, &map);
                let Some(native_only) = carries(&resolved) else {
                    continue;
                };
                if native_only {
                    census.native_only.insert(name.clone());
                }
                // F-a: the conjugate alias, bound to the same value as the translator binds it
                map.insert(format!("CC__{name}"), resolved.clone());
                map.insert(name.clone(), resolved);
                grew = true;
            }
            if !grew {
                break;
            }
        }
        let carrying: std::collections::BTreeSet<String> =
            parameters.iter().filter(|(n, _)| map.contains_key(n)).map(|(n, _)| n.clone()).collect();
        for (name, expression) in couplings {
            census
                .conjugated
                .extend(conjugated_names(&expression).into_iter().filter(|p| carrying.contains(p)));
            let resolved = substitute(&expression, &map);
            if let Some(native_only) = carries(&resolved) {
                if native_only {
                    census.native_only.insert(name.clone());
                }
                map.insert(name, resolved);
            }
        }
        (Self(map), census)
    }

    /// From a model as FeynKit loads it: its parameters with an expression and its couplings.
    pub fn of_model(model: &feynkit_model::Model) -> Self {
        let (parameters, couplings) = model_expressions(model);
        Self::of_expressions(parameters, couplings)
    }

    /// The census of [`Self::of_model`].
    pub fn census_of_model(model: &feynkit_model::Model) -> CarrierCensus {
        let (parameters, couplings) = model_expressions(model);
        Self::census_of_expressions(parameters, couplings)
    }

    /// From a written model file (format 2), read as [`crate::forest_keys::ForestCouplings::from_model_json`] reads
    /// its expressions: the internal parameters' `expression`, each coupling's Laurent `eps^0` term or `expression`.
    ///
    /// # Errors
    ///
    /// A coupling or parameter whose expression names a constant and does not parse (one that names none is left to
    /// the model reader, as [`crate::forest_keys::ForestCouplings::from_model_json`] leaves an internal parameter).
    pub fn of_written_model(doc: &serde_json::Value) -> Result<Self, String> {
        let (parameters, couplings) = written_expressions(doc)?;
        Ok(Self::of_expressions(parameters, couplings))
    }

    /// The census of [`Self::of_written_model`].
    ///
    /// # Errors
    ///
    /// As [`Self::of_written_model`].
    pub fn census_of_written_model(doc: &serde_json::Value) -> Result<CarrierCensus, String> {
        let (parameters, couplings) = written_expressions(doc)?;
        Ok(Self::census_of_expressions(parameters, couplings))
    }

    /// `value` with every carrier substituted (`value` itself without carriers).
    pub fn substitute(&self, value: &Atom) -> Atom {
        substitute(value, &self.0)
    }

    /// Whether no coupling or parameter carries a constant.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The names of the carriers (with the conjugate aliases `CC__P` of the carrying parameters).
    pub fn names(&self) -> impl Iterator<Item = &str> {
        self.0.keys().map(String::as_str)
    }
}

type Expressions = (Vec<(String, Atom)>, Vec<(String, Atom)>);

/// The parameters with an expression and the couplings of a model as FeynKit loads it.
fn model_expressions(model: &feynkit_model::Model) -> Expressions {
    (
        model
            .parameters()
            .iter()
            .filter_map(|p| Some((p.name.clone(), p.expression.clone()?)))
            .collect(),
        model.couplings().iter().map(|c| (c.name.clone(), c.expression.clone())).collect(),
    )
}

/// The parameters and couplings of a written model file ([`ConstantCarriers::of_written_model`]).
fn written_expressions(doc: &serde_json::Value) -> Result<Expressions, String> {
    let ns = "feynkit_renorm_ufo";
    let parse = |what: &str, text: &str| -> Result<Atom, String> {
        let text = crate::forest_keys::conjugates(&text.replace("1\u{1d456}", "\u{1d456}"))
            .map_err(|e| format!("{what}: {e}"))?;
        Atom::parse(&text, ns, Default::default()).map_err(|e| format!("{what}: {e}"))
    };
    let mut parameters = Vec::new();
    for p in doc["parameters"].as_array().into_iter().flatten() {
        let (Some(name), Some(text)) = (p["name"].as_str(), p["expression"].as_str()) else {
            continue;
        };
        match parse(&format!("parameter {name}"), text) {
            Ok(atom) => parameters.push((name.to_owned(), atom)),
            Err(e) if names_a_constant(text) => return Err(e),
            Err(_) => {}
        }
    }
    let mut couplings = Vec::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let name = c["name"].as_str().unwrap_or_default();
        let text = match c.get("laurent").filter(|l| !l.is_null()) {
            Some(block) => block["terms"]["0"].as_str().unwrap_or("0"),
            None => match c["expression"].as_str() {
                Some(text) => text,
                None => continue,
            },
        };
        match parse(&format!("coupling {name}"), text) {
            Ok(atom) => couplings.push((name.to_owned(), atom)),
            Err(e) if names_a_constant(text) => return Err(e),
            Err(_) => {}
        }
    }
    Ok((parameters, couplings))
}

/// Whether a resolved expression makes its name a carrier: `None` when it does not; `Some(false)` when it holds a
/// constant ([`holds_constant`]); `Some(true)` when it holds none and [`constants::check_native`] refuses it (a
/// float or a foreign master constant, read at the graph's key after the substitution).
fn carries(resolved: &Atom) -> Option<bool> {
    if holds_constant(resolved) {
        Some(false)
    } else if constants::check_native(resolved, "a model expression").is_err() {
        Some(true)
    } else {
        None
    }
}

/// The parameter names an expression conjugates: `CC__P` (a written model's `complexconjugate(P)`, read by
/// [`crate::forest_keys::conjugates`]) and a `complexconjugate` call on a symbol `P` (FeynKit's model).
fn conjugated_names(expression: &Atom) -> std::collections::BTreeSet<String> {
    let mut out = std::collections::BTreeSet::new();
    expression.visitor(&mut |view| {
        match view {
            AtomView::Var(v) => {
                if let Some(p) = v.get_symbol().get_stripped_name().strip_prefix("CC__") {
                    out.insert(p.to_owned());
                }
            }
            AtomView::Fun(f) if f.get_symbol().get_stripped_name() == "complexconjugate" => {
                for a in f.iter() {
                    if let AtomView::Var(v) = a {
                        out.insert(v.get_symbol().get_stripped_name().to_owned());
                    }
                }
            }
            _ => {}
        }
        true
    });
    out
}

/// Whether the text of an expression names a constant (a parameter whose expression does not parse is skipped
/// otherwise, as the model reader skips it).
fn names_a_constant(text: &str) -> bool {
    ["zeta", "polylog", "euler_gamma", "EulerGamma", "RustRedConstant", "vakint", "feynkit_renorm::"]
        .iter()
        .any(|m| text.contains(m))
}

fn substitute(value: &Atom, map: &BTreeMap<String, Atom>) -> Atom {
    if map.is_empty() {
        return value.clone();
    }
    value.replace_map(|view, _, out| {
        if let AtomView::Var(v) = view
            && let Some(a) = map.get(v.get_symbol().get_stripped_name())
        {
            **out = a.clone();
        }
    })
}

/// Whether `value` holds a constant: a declared one in either spelling, an undeclared zeta value, a foreign master
/// constant ([`foreign_master`]).
fn holds_constant(value: &Atom) -> bool {
    let in_key = match constants::in_key(value) {
        Ok(found) => !found.is_empty(),
        Err(_) => true,
    };
    if in_key || !constants::in_store(value).is_empty() {
        return true;
    }
    let mut found = false;
    value.visitor(&mut |view| {
        if found {
            return false;
        }
        found = match view {
            AtomView::Var(v) => foreign_master(v.get_symbol()),
            AtomView::Fun(f) => foreign_master(f.get_symbol()),
            _ => false,
        };
        true
    });
    found
}

/// A master constant that is no declared constant, by identity or name (as `gammalooprs::uv::admission::
/// is_master_constant` and [`constants::check_native`] read them): Symbolica's `euler_gamma` and `polylog`, Vakint's
/// internal `vakint::zeta`, and a symbol whose stripped name is `EulerGamma` or `RustRedConstant`. Symbolica's `zeta`
/// is read by [`constants::key_to_store`] (declared at its argument, else refused). Vakint's other constant heads are
/// the engine's (the callers in `gammaloop-api` add `is_master_constant`); the final class check refuses every symbol
/// of Vakint's namespace after the translation.
pub fn foreign_master(s: Symbol) -> bool {
    s == symbolica::transcendental::euler_gamma()
        || s == symbolica::transcendental::polylog()
        || s.get_name() == "vakint::zeta"
        || matches!(s.get_stripped_name(), "EulerGamma" | "RustRedConstant")
}

/// THE native check of the MODEL REPLACEMENT of every carrier that the key `value` uses, matched by stripped name as
/// [`ConstantCarriers::substitute`] matches. Each such replacement is turned into the store spelling
/// ([`constants::key_to_store`]: a declared zeta value becomes its store symbol, an undeclared one is refused) and
/// must then pass [`constants::check_native`]: no floating-point coefficient, no foreign constant (every symbol of the
/// namespace `vakint`, Symbolica's `zeta`, `polylog` and `euler_gamma`, `EulerGamma`, `RustRedConstant`), no unknown
/// scalar of the store namespace. Discovery registers a carrier that `check_native` refuses; this check enforces that
/// refusal at the member, before any sum, so a foreign scalar outside the master lists cannot cancel between two
/// members. The engine's own key spelling is never checked here (it writes a declared constant as Symbolica's `zeta`,
/// which `check_native` refuses); a carrier the key does not use is not read. Called by [`check_graph_key`] on its own
/// carriers and, before its substitution, by `gammaloop_api::commands::renormalize::graph_key_check`.
///
/// # Errors
///
/// Naming the key and the carrier: [`ConstantError::Undeclared`], [`ConstantError::InexactCoefficient`],
/// [`ConstantError::ForeignConstant`], [`ConstantError::UnknownStoreScalar`].
pub fn check_used_carriers(value: &Atom, (r, k): (u32, u32), carriers: &ConstantCarriers) -> Result<(), String> {
    if carriers.is_empty() {
        return Ok(());
    }
    let mut used: BTreeMap<&str, &Atom> = BTreeMap::new();
    value.visitor(&mut |view| {
        if let AtomView::Var(v) = view
            && let Some((name, replacement)) = carriers.0.get_key_value(v.get_symbol().get_stripped_name())
        {
            used.insert(name.as_str(), replacement);
        }
        true
    });
    for (name, replacement) in used {
        let refused =
            |e: ConstantError| format!("the graph's own key ({r}, {k}) before any sum: the carrier {name}: {e}");
        let store = constants::key_to_store(replacement).map_err(&refused)?;
        constants::check_native(&store, "its model replacement").map_err(&refused)?;
    }
    Ok(())
}

/// THE graph-local check of one key `(r, k)` of one graph (module documentation): `value` in the key spelling as the
/// engine wrote it; `rule` the graph's rule, asked only when the key holds a declared constant. First the native
/// check of the model replacement of every carrier the key uses ([`check_used_carriers`]).
///
/// # Errors
///
/// Every refusal names the key: [`check_used_carriers`]'s refusals (naming the carrier too),
/// [`ConstantError::InexactCoefficient`], [`ConstantError::ForeignConstant`], [`ConstantError::Undeclared`],
/// [`ConstantError::UnknownStoreScalar`], the rule's refusal, [`ConstantError::NotAdmittedAtKey`],
/// [`ConstantError::NotLinear`].
pub fn check_graph_key(
    value: &Atom,
    rule: impl Fn() -> Result<GraphRule, String>,
    (r, k): (u32, u32),
    carriers: &ConstantCarriers,
) -> Result<(), String> {
    let what = format!("the graph's own key ({r}, {k}) before any sum");
    check_used_carriers(value, (r, k), carriers)?;
    let value = carriers.substitute(value);
    let mut bad: Option<ConstantError> = None;
    value.visitor(&mut |view| {
        if bad.is_some() {
            return false;
        }
        match view {
            AtomView::Num(n) => {
                if matches!(n.get_coeff_view(), symbolica::coefficient::CoefficientView::Float(..)) {
                    bad = Some(ConstantError::InexactCoefficient(format!("{what}: {}", view.to_canonical_string())));
                }
            }
            AtomView::Var(v) if foreign_master(v.get_symbol()) => {
                bad = Some(ConstantError::ForeignConstant(format!("{what}: {}", v.get_symbol().get_name())));
            }
            AtomView::Fun(f) if foreign_master(f.get_symbol()) => {
                bad = Some(ConstantError::ForeignConstant(format!("{what}: {}", view.to_canonical_string())));
            }
            _ => {}
        }
        true
    });
    if let Some(e) = bad {
        return Err(e.to_string());
    }
    let store = constants::key_to_store(&value).map_err(|e| format!("{what}: {e}"))?;
    let mut unknown: Option<String> = None;
    store.visitor(&mut |view| {
        if let AtomView::Var(v) = view
            && constants::unknown_store_scalar(v.get_symbol())
        {
            unknown.get_or_insert_with(|| v.get_symbol().get_name().to_owned());
        }
        unknown.is_none()
    });
    if let Some(name) = unknown {
        return Err(format!("{what}: {}", ConstantError::UnknownStoreScalar(name)));
    }
    let found = constants::in_store(&store);
    if found.is_empty() {
        return Ok(());
    }
    let rule = rule().map_err(|e| format!("{what}: {e}"))?;
    let admitted = constants::admitted_in_key(rule.scheme, rule.ghost, rule.loops, r, k);
    if let Some(d) = found.iter().find(|d| !admitted.contains(*d)) {
        return Err(format!(
            "{what}: {}",
            ConstantError::NotAdmittedAtKey {
                name: d.name.to_owned(),
                scheme: rule.scheme,
                ghost: rule.ghost,
                loops: rule.loops,
                r,
                k,
            }
        ));
    }
    constants::split_linear(&store).map(|_| ()).map_err(|e| format!("{what}: {e}"))
}

/// [`check_graph_key`] on every key of a record's key list `keys` (`[{"r", "k", "value"}, ...]`, each value parsed
/// in the namespace `feynkit_renorm_forest`, as [`crate::forest_keys::raw_key_check`] parses it).
///
/// # Errors
///
/// A key list missing or not a list (named, never read as empty); a key without an unsigned coordinate of `u32` or a
/// text value; a value that does not parse; [`check_graph_key`]'s refusals.
pub fn check_graph_keys(
    keys: &serde_json::Value,
    rule: impl Fn() -> Result<GraphRule, String>,
    carriers: &ConstantCarriers,
) -> Result<(), String> {
    let list = match keys {
        serde_json::Value::Array(list) => list,
        serde_json::Value::Null => return Err("REFUSED [MissingList] at member_check: no list `keys`".to_owned()),
        other => return Err(format!("REFUSED [NotAList] at member_check: a `keys` that is not a list: {other}")),
    };
    for key in list {
        let (Some((r, k)), Some(text)) = (crate::direct_admission::key_coordinate(key), key["value"].as_str()) else {
            return Err(format!("a key without a coordinate (r, k) of u32 or a value: {key}"));
        };
        let value = Atom::parse(text, "feynkit_renorm_forest", Default::default())
            .map_err(|e| format!("key ({r}, {k}): {e}"))?;
        check_graph_key(&value, &rule, (r, k), carriers)?;
    }
    Ok(())
}
