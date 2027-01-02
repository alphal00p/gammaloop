//! The names in the expressions of a model file.

use std::collections::{BTreeMap, BTreeSet};
use std::iter::once;

use symbolica::atom::{Atom, AtomCore, AtomView, NamespacedSymbol, Symbol};
use symbolica::coefficient::CoefficientView;
use symbolica::state::State;

use super::format::FIRST_VERSION;
use super::{Model, ModelDefinition, Parameter, parse_expression};
use crate::{EntityKind, ModelError, ModelValidationError};

/// The names of the tensors in the Lorentz structures of a model. The momentum `P` is not among them.
pub const LORENTZ_TENSORS: [&str; 11] = [
    "Identity",
    "IdentityL",
    "Gamma",
    "Gamma5",
    "ProjM",
    "ProjP",
    "Sigma",
    "C",
    "Metric",
    "PSlash",
    "Epsilon",
];

/// The names of the tensors in the color structures of a model.
pub const COLOR_TENSORS: [&str; 9] = [
    "Identity",
    "Epsilon",
    "EpsilonBar",
    "T",
    "f",
    "d",
    "T6",
    "K6",
    "K6Bar",
];

/// Whether this name in a Lorentz structure has indices or momenta as its arguments.
fn is_lorentz_tensor(name: &str) -> bool {
    LORENTZ_TENSORS.contains(&name) || name == "P"
}

fn is_color_tensor(name: &str) -> bool {
    COLOR_TENSORS.contains(&name)
}

fn is_tensor(name: &str) -> bool {
    is_lorentz_tensor(name) || is_color_tensor(name)
}

/// Whether this name in a structure is that of a tensor or of an index.
fn is_indexed(name: &str) -> bool {
    is_tensor(name) || ["idx", "dummy"].contains(&name)
}

/// An expression of a model file, with the kind and the name of its entry and with its key.
pub(super) struct Parsed {
    pub kind: EntityKind,
    pub name: String,
    pub field: &'static str,
    pub read: Atom,
    /// With `conj` in the place of `complexconjugate`, if the file has that.
    pub lowered: Option<Atom>,
}

/// The function of UFO for the conjugate.
const CONJUGATE: &str = "complexconjugate";

/// Why an entry of this kind cannot have this name, although the name is plain: other code reads it
/// as something else, whatever the model declares.
fn read_elsewhere(kind: EntityKind, name: &str) -> Option<&'static str> {
    match name {
        // A line with the mass `ZERO` has the mass 0, and GammaLoop replaces `ZERO(...)` by 0.
        "ZERO" if kind != EntityKind::Parameter => {
            Some("is that of the parameter that is zero: choose another one")
        }
        _ if !is_callable(kind) => None,
        // The generator puts a momentum in the place of `P`.
        "Slash" => Some("is read as a matrix in `Slash(P)`: choose another one"),
        // GammaLoop replaces `complex(1,2)` by a number.
        "complex" => Some("is read as a complex number: choose another one"),
        // The reader replaces it by `conj`.
        CONJUGATE => Some(
            "is that of the conjugate: only a function can have it, with one argument and with \
             `expression` set to null",
        ),
        _ if is_indexed(name) => Some("is that of a tensor or an index: choose another one"),
        _ => None,
    }
}

/// The same for the regulator, which is as strict as for a function. Text of a graph would have the
/// regulator where it means the dimension, the UV mass or the regulator of GammaLoop, `ε`, and `eid`
/// in the place of the regulator.
pub(super) fn regulator_read_elsewhere(name: &str) -> Option<&'static str> {
    match name {
        "dim" | "dim_hat" | "Nc" | "mUV" | "ε" | "eid" | "source" | "sink" | "in" | "out" => {
            Some("has a meaning of its own in the text of a graph: choose another one")
        }
        _ => read_elsewhere(EntityKind::ModelFunction, name),
    }
}

/// `ZERO` is read as 0, and its value is not used. A parameter with this name has to be zero.
pub(super) fn validate_zero(parameter: &Parameter) -> Result<(), ModelError> {
    let value = parameter.value;
    let is_zero = value.is_none_or(|value| value.re == 0.0 && value.im == 0.0)
        && parameter.expression.as_ref().is_none_or(Atom::is_zero);
    if parameter.name != "ZERO" || is_zero {
        return Ok(());
    }
    Err(ModelValidationError::DeclaredName {
        kind: EntityKind::Parameter,
        name: parameter.name.clone(),
        target: parameter.name.clone(),
        reason: "is read as 0: set its `value` to [0,0] and its `expression` to \"0\" or null, or \
                 choose another one",
    }
    .into())
}

fn bare(name: &str) -> &str {
    name.strip_prefix("UFO::").unwrap_or(name)
}

/// Write the names of functions, of their arguments and of form factors as those of parameters are
/// written, so that all code finds them by the name of their symbol. Such a name can have `UFO::` in
/// a file, and that of a built-in function `symbolica::`.
pub(super) fn remove_namespaces(definition: &mut ModelDefinition) {
    let functions = definition.functions.iter_mut();
    let form_factors = definition.form_factors.iter_mut();
    let names = functions
        .flat_map(|it| once(&mut it.name).chain(&mut it.arguments))
        .chain(form_factors.map(|it| &mut it.name));
    for name in names {
        let built_in = name.strip_prefix("symbolica::");
        let built_in = built_in.filter(|it| State::is_builtin(it));
        *name = built_in.unwrap_or_else(|| bare(name)).to_owned();
    }
}

fn symbol_of(name: &str) -> Option<Symbol> {
    let atom = parse_expression(EntityKind::Parameter, name, "name", name);
    atom.ok()?.get_symbol()
}

/// Whether an expression with this name has the symbol `UFO::<name>`. The names of built-in symbols
/// do not, such as `pi` and `gamma`, and neither do `x::y` and `a+b`. `x_` would match any
/// expression.
pub(super) fn is_symbol_name(name: &str) -> bool {
    let own = |symbol: Symbol| symbol.get_name() == format!("UFO::{name}");
    symbol_of(name).is_some_and(own) && !name.ends_with('_')
}

/// Whether this symbol is built in. Any name can follow `symbolica::`, so the name alone has to be
/// read as the symbol.
fn is_built_in(symbol: Symbol) -> bool {
    symbol.is_builtin() && State::is_builtin(symbol.get_stripped_name())
}

/// Whether this is the name of a built-in function that has a value with this number of arguments.
/// The name is compared as text, because `1*sec` and `(sec)` have the symbol of `sec` too.
fn is_built_in_function(name: &str, arguments: usize) -> bool {
    State::is_builtin(name)
        && Symbol::get_symbol(NamespacedSymbol::parse(&format!("symbolica::{name}")))
            .is_some_and(|symbol| has_value(symbol, Some(arguments)))
}

fn is_callable(kind: EntityKind) -> bool {
    matches!(kind, EntityKind::ModelFunction | EntityKind::FormFactor)
}

/// How many of the first arguments of a built-in function are no variables, as the 2 in
/// `polylog(2,x)`.
fn fixed_arguments(symbol: Symbol) -> usize {
    (symbol.get_evaluation_info()).map_or(0, |info| info.get_tag_count())
}

/// Whether a built-in symbol has a value with this number of arguments, as `exp(x)` and
/// `polylog(2,x)` do, or without a call, as `pi` does. `pi()` is not the constant.
fn has_value(symbol: Symbol, arguments: Option<usize>) -> bool {
    let name = symbol.get_stripped_name();
    if let Some(info) = symbol.get_evaluation_info() {
        let last = usize::from(!info.has_constant_evaluator());
        let count = fixed_arguments(symbol) + last;
        // `atan(x,y)` is the angle of the point (x, y).
        return arguments == (count > 0).then_some(count) || name == "atan" && arguments == Some(2);
    }
    match name {
        "exp" | "log" | "sin" | "cos" | "sqrt" | "conj" | "abs" => arguments == Some(1),
        "if" => arguments == Some(3),
        _ => false,
    }
}

fn no_tensor(_: &str) -> bool {
    false
}

/// How a name stands in an expression.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Form {
    Variable,
    /// With this number of arguments.
    Call(usize),
    /// In an argument of a tensor, where it can be the name of an index.
    Index,
    /// Built in, but without a value in this form.
    BuiltIn,
    /// A built-in function with a name in a fixed argument, which has to be a number.
    Fixed,
    /// A built-in name behind `UFO::`, or `𝑖`, which is a number without it.
    Prefixed,
    /// In a number, `coeff(...)`.
    Hidden,
    /// A number without a value, such as `0/0` and `1/0.0`.
    Undefined,
}

/// The names in `expression`, without the built-in ones that have a value and without those of the
/// `tensors` that it can have.
fn names_in(expression: AtomView, tensors: fn(&str) -> bool) -> BTreeSet<(String, Form)> {
    let mut names = BTreeSet::new();
    expression.visitor(&mut |atom| {
        let (symbol, arguments) = match atom {
            AtomView::Var(variable) => (variable.get_symbol(), None),
            AtomView::Fun(function) => (function.get_symbol(), Some(function.get_nargs())),
            AtomView::Num(number) => {
                use CoefficientView::{Float, Large, Natural, RationalPolynomial};
                let form = match number.get_coeff_view() {
                    Natural(..) | Large(..) => return true,
                    Float(re, im) if re.is_finite() && im.is_finite() => return true,
                    RationalPolynomial(..) => Form::Hidden,
                    _ => Form::Undefined,
                };
                names.insert((atom.to_string(), form));
                return true;
            }
            _ => return true,
        };
        let name = bare(symbol.get_name());
        if let AtomView::Fun(tensor) = atom
            && tensors(name)
        {
            for index in tensor.iter() {
                let below = names_in(index, no_tensor).into_iter();
                names.extend(below.filter_map(|(name, form)| match form {
                    Form::Prefixed | Form::Hidden | Form::Undefined => Some((name, form)),
                    Form::BuiltIn | Form::Fixed => None,
                    _ => Some((name, Form::Index)),
                }));
                // A file can declare a built-in function, such as `sec`, also if it has a value here.
                index.visitor(&mut |atom| {
                    let symbol = match atom {
                        AtomView::Var(variable) => variable.get_symbol(),
                        AtomView::Fun(function) => function.get_symbol(),
                        _ => return true,
                    };
                    if is_built_in(symbol) {
                        names.insert((symbol.get_stripped_name().to_owned(), Form::Index));
                    }
                    true
                });
            }
            return false;
        }
        let form = match arguments {
            _ if is_built_in(symbol) => {
                if has_value(symbol, arguments) {
                    let AtomView::Fun(function) = atom else {
                        return true;
                    };
                    for (position, argument) in function.iter().enumerate() {
                        let below = if position < fixed_arguments(symbol) {
                            let below = names_in_fixed(symbol, position, argument);
                            if !below.is_empty() {
                                names.insert((name.to_owned(), Form::Fixed));
                            }
                            below
                        } else {
                            names_in(argument, tensors)
                        };
                        names.extend(below);
                    }
                    return false;
                }
                Form::BuiltIn
            }
            _ if State::is_builtin(name) || name == "𝑖" => Form::Prefixed,
            Some(count) => Form::Call(count),
            None => Form::Variable,
        };
        names.insert((name.to_owned(), form));
        true
    });
    names
}

/// The names in a fixed argument, which has to be a number. Three functions have something of their
/// own as the first one: a polynomial in `root_var`, or a list of numbers in `hpl_indices(...)` or
/// `gpl_letters(...)`.
fn names_in_fixed(
    function: Symbol,
    position: usize,
    argument: AtomView,
) -> BTreeSet<(String, Form)> {
    let list = match (function.get_stripped_name(), position) {
        ("root", 0) => {
            let mut names = names_in(argument, no_tensor);
            names.remove(&("symbolica::ξ".to_owned(), Form::BuiltIn));
            return names;
        }
        ("hpl_at_sixth_root", 0) => "symbolica::hpl_indices",
        ("gpl_at_one", 0) => "symbolica::gpl_letters",
        _ => return names_in(argument, no_tensor),
    };
    match argument {
        AtomView::Fun(call) if call.get_symbol().get_name() == list => {
            call.iter().flat_map(|it| names_in(it, no_tensor)).collect()
        }
        _ => {
            let mut names = names_in(argument, no_tensor);
            names.insert((function.get_name().to_owned(), Form::BuiltIn));
            names
        }
    }
}

impl Model {
    /// The names of the parameters, couplings, functions and form factors, which are the scalars of a
    /// numerator. A model of version 2 has them without the `UFO::` or `symbolica::` of its file.
    /// The regulator is not among them, so that no factor between two diagrams has it.
    pub fn scalar_names(&self) -> impl Iterator<Item = (EntityKind, &str)> {
        use EntityKind as Kind;
        (self.parameters.iter().map(|it| (Kind::Parameter, &it.name)))
            .chain(self.couplings.iter().map(|it| (Kind::Coupling, &it.name)))
            .chain((self.functions.iter()).map(|it| (Kind::ModelFunction, &it.name)))
            .chain((self.form_factors.iter()).map(|it| (Kind::FormFactor, &it.name)))
            .map(|(kind, name)| (kind, name.as_str()))
    }

    /// The names of a file of version 2, each of one entry and with a symbol of its own. A model is
    /// written without the namespace of its names, and `gamma` in an expression is the built-in
    /// function. Only a function without a body can be a built-in one, such as `sec`. A function or
    /// a form factor with the name of a tensor would be read as the tensor.
    fn declared_names(&self) -> Result<BTreeMap<&str, EntityKind>, ModelError> {
        let refused = |kind, name: &str, target: &str, reason| {
            let (name, target) = (name.to_owned(), target.to_owned());
            Err(ModelValidationError::DeclaredName {
                kind,
                name,
                target,
                reason,
            }
            .into())
        };
        let not_plain = "is built in, such as `pi` and `gamma`, or not plain, such as `a::b` and \
                         `x_`: choose another one";
        let is_regulator =
            |name: &str| (self.regularization()).is_some_and(|stated| stated.epsilon == name);
        let mut names = BTreeMap::new();
        for (kind, name) in self.scalar_names() {
            if let Some(other) = names.insert(name, kind) {
                let name = name.to_owned();
                return Err(ModelValidationError::NameOfTwoEntries { kind, other, name }.into());
            }
            let mut functions = self.functions.iter();
            let function =
                functions.find(|it| kind == EntityKind::ModelFunction && it.name == name);
            let library = function.filter(|it| is_built_in_function(name, it.arguments.len()));
            // UFO defines it with an expression of Python.
            let is_conjugate = function.is_some_and(|it| {
                name == CONJUGATE && it.arguments.len() == 1 && it.expression.is_none()
            });
            let reason = match library {
                Some(function) if function.expression.is_none() => continue,
                Some(_) => "is built in: set `expression` to null, or choose another one",
                None if !is_symbol_name(name) => not_plain,
                None if is_conjugate => continue,
                None => match read_elsewhere(kind, name) {
                    Some(reason) => reason,
                    None => continue,
                },
            };
            return refused(kind, name, name, reason);
        }
        for function in &self.functions {
            let mut arguments = BTreeSet::new();
            for name in function.arguments.iter().map(String::as_str) {
                let reason = if !arguments.insert(name) {
                    "stands twice among the arguments: choose another one"
                } else if !is_symbol_name(name) {
                    not_plain
                } else if names.get(name) == Some(&EntityKind::Coupling) || is_regulator(name) {
                    "of an argument is that of a coupling or the regulator: choose another one"
                } else if let Some(reason) = read_elsewhere(EntityKind::Coupling, name) {
                    // An argument stands without arguments, as a coupling does.
                    reason
                } else {
                    continue;
                };
                return refused(EntityKind::ModelFunction, &function.name, name, reason);
            }
        }
        Ok(names)
    }

    /// The structures and propagators of a model.
    fn structures(&self) -> Vec<Parsed> {
        use EntityKind as Kind;
        let parsed = |kind, name: &str, field, read: &Atom| Parsed {
            kind,
            name: name.to_owned(),
            field,
            read: read.clone(),
            lowered: None,
        };
        let propagators = self.propagators.iter().flat_map(|entry| {
            [
                ("numerator", &entry.numerator),
                ("denominator", &entry.denominator),
            ]
            .map(|(field, it)| parsed(Kind::Propagator, &entry.name, field, it))
        });
        let lorentz = self.lorentz_structures.iter().map(|entry| {
            let kind = Kind::LorentzStructure;
            parsed(kind, &entry.name, "structure", &entry.structure)
        });
        let color = self.vertex_rules.iter().flat_map(|entry| {
            (entry.color_structures.iter())
                .map(|it| parsed(Kind::VertexRule, &entry.name, "color_structures", it))
        });
        propagators.chain(lorentz).chain(color).collect()
    }

    /// Refuse `Bar(...)` and `Hat(...)` in structures and propagators. Other programs write the
    /// four-dimensional and the remaining part of an index in this way. This is not the notation for
    /// a part of an index here, so the call would be read as the name of an index, and contracted
    /// without a split.
    ///
    /// A file of version 2 declares every name, each for one entry, and uses it as it is declared. No
    /// expression has a coupling, and only that of a coupling has the regulator: a counterterm or a
    /// pole could stand where the orders and the powers of the rule do not show it. An index has no
    /// declared name, because a mass that is zero would be replaced in it. In a propagator, a name that
    /// stands directly in a slot, as in `spenso::mink(4,MV)`, is not seen. The other names in
    /// propagators and in the values of form factors stay free, and so do those of indices. No name is
    /// hidden in a number, and none gets another meaning when the model is written. A propagator can
    /// have a number without a value, because a mass in the denominator of its numerator can become
    /// zero.
    ///
    /// `parsed` has the expressions of a file of version 2 as they were parsed. They can lose a name
    /// later: a parameter that is zero takes a term away. Numbers, the fixed arguments of built-in
    /// functions and the names of indices are checked also where `complexconjugate` is replaced:
    /// `1/complexconjugate(0)` has no value. In version 1, the expressions of the model are checked.
    pub(super) fn validate_names(&self, parsed: &[Parsed]) -> Result<(), ModelError> {
        use EntityKind::{
            Coupling, FormFactor, LorentzStructure, ModelFunction, Parameter, Propagator,
            VertexRule,
        };
        let version_1 = self.schema_version == FIRST_VERSION;
        let mut heads = vec!["Bar", "Hat"];
        heads.retain(|head| {
            (self.scalar_names()).all(|(kind, name)| !is_callable(kind) || bare(name) != *head)
        });
        let declared = if version_1 {
            BTreeMap::new()
        } else {
            self.declared_names()?
        };
        let epsilon = self.regularization().map(|stated| stated.epsilon.as_str());
        let structures;
        let expressions = if version_1 {
            structures = self.structures();
            &structures
        } else {
            parsed
        };
        for parsed in expressions {
            let (kind, entry, field) = (parsed.kind, &parsed.name, parsed.field);
            let tensors = match kind {
                LorentzStructure => is_lorentz_tensor,
                VertexRule => is_color_tensor,
                // Also an index outside these tensors, as in `spenso::mink(4,idx(1,1))`.
                Propagator => is_indexed,
                _ => no_tensor,
            };
            let mut found = None;
            if matches!(kind, LorentzStructure | VertexRule | Propagator) {
                parsed.read.visitor(&mut |atom| {
                    if let AtomView::Fun(function) = atom {
                        let symbol = function.get_symbol();
                        let name = bare(symbol.get_name());
                        found = found.or(heads.iter().find(|head| **head == name));
                    }
                    found.is_none()
                });
            }
            let name = entry.clone();
            if let Some(&function) = found {
                return Err(ModelValidationError::SplitIndex {
                    kind,
                    name,
                    function,
                }
                .into());
            }
            if version_1 {
                continue;
            }
            let is_argument = |target: &str| {
                let mut functions = self.functions.iter();
                kind == ModelFunction
                    && (functions.find(|function| function.name == *entry))
                        .is_some_and(|it| it.arguments.iter().any(|it| it == target))
            };
            let is_function = |target: &str, arguments: usize| {
                let mut functions = self.functions.iter();
                functions.any(|it| it.name == target && it.arguments.len() == arguments)
            };
            let mut names = names_in(parsed.read.as_view(), tensors);
            // A fixed argument and a number are checked as the model keeps them, and an index both
            // ways: `mu(complexconjugate(1))` is kept as `mu(1)`. A parameter or a coupling with the
            // name of this function is no name of an index either.
            if let Some(lowered) = &parsed.lowered {
                let is_kept = |form| matches!(form, Form::Fixed | Form::Undefined | Form::Index);
                let is_replaced = declared
                    .get(CONJUGATE)
                    .is_none_or(|kind| is_callable(*kind));
                names.retain(|(name, form)| {
                    !is_kept(*form) || *form == Form::Index && !(is_replaced && name == CONJUGATE)
                });
                let lowered = names_in(lowered.as_view(), tensors);
                names.extend(lowered.into_iter().filter(|(_, form)| is_kept(*form)));
            }
            for (target, form) in names {
                let declared_kind = declared.get(target.as_str()).copied();
                let regulator = Some(target.as_str()) == epsilon;
                let reason = match form {
                    Form::Undefined if kind == Propagator => continue,
                    Form::Undefined => "a number needs a value, unlike `1/0` and `0/0`",
                    Form::Hidden => "a number hides the names in it: write it without `coeff`",
                    Form::Prefixed => "this name is built in: write it without `UFO::`",
                    Form::Index if declared_kind.is_some() => {
                        "an index cannot have a name that the file declares: rename one of them"
                    }
                    _ if regulator && kind != Coupling => {
                        "only the `expression` of a coupling can have the regulator"
                    }
                    Form::Variable if regulator => continue,
                    _ if declared_kind == Some(Coupling) => {
                        "no expression can have a coupling, because nothing would see its orders \
                         there: write out its expression, and check that the orders of the \
                         couplings count it"
                    }
                    Form::Index => continue,
                    // Grouping takes `P^2-M^2` for the pole.
                    Form::Variable
                        if kind == Propagator && target == "P" && declared_kind.is_some() =>
                    {
                        "a propagator has its momentum in this name: rename the parameter"
                    }
                    _ if matches!(kind, Propagator | FormFactor) => continue,
                    Form::BuiltIn | Form::Fixed => "this built-in name has no value in this form",
                    Form::Variable if is_argument(&target) => continue,
                    Form::Call(count) if is_function(&target, count) => continue,
                    Form::Variable if matches!(declared_kind, Some(Parameter | FormFactor)) => {
                        continue;
                    }
                    Form::Call(_) if declared_kind == Some(FormFactor) => continue,
                    _ if declared_kind.is_some() || is_argument(&target) => {
                        "it is declared in another form: a function needs its arguments, and a \
                         parameter has none"
                    }
                    // The reader replaces it by `conj`.
                    Form::Call(1) if target == CONJUGATE => continue,
                    _ if target == CONJUGATE => {
                        "this function of UFO is read as `conj`, and has one argument"
                    }
                    Form::Call(_) if ["complex", "Slash", "ZERO"].contains(&target.as_str()) => {
                        "this function name is reserved: no function can have it"
                    }
                    Form::Call(_) if is_indexed(&target) => {
                        "a tensor or an index with this name cannot stand here"
                    }
                    _ => "the file does not declare it: declare it, or correct it",
                };
                return Err(ModelValidationError::MisplacedName {
                    kind,
                    name,
                    field,
                    target,
                    reason,
                }
                .into());
            }
        }
        Ok(())
    }
}
