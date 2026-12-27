//! THE CLOSED LIST.
//!
//! On every zero-deciding path (M13 (A); both inputs of M13 (B), rung M1; model equivalence, before it accepts an exact
//! zero; the writer's `values`; `store-values`; the public comparison helpers of [`crate::model_values`]) a text is
//! read in its ORIGINAL syntax, before any substitution, simplification or sampling, and the ONLY admitted nodes are:
//! - rational literals (digits, no leading zero, no decimal point; `/` between factors);
//! - the imaginary unit `𝑖`;
//! - declared symbols: a parameter of the file (an internal one is resolved to its definition: every parameter's
//!   expression is read under this list too), the file's epsilon ([`Declared::epsilon`]: its `regularization.epsilon`
//!   or its couplings' `laurent.variable`, READ FROM THE FILE), and the named indeterminates [`NAMED_INDETERMINATES`]
//!   (today `pi` alone), each only as a leaf under sums, products and integer powers, never inside a head;
//! - sums, products and integer powers;
//! - in a structure text, the heads of [`HEADS`] for its [`Kind`] of text, by name and arity (exactly the census's
//!   heads), with integer, label and nested-head arguments; the scalar factors around them stay under the scalar list;
//! - in a Lorentz structure, the BMHV bar `bmhv::bar` with ONE argument ([`RULED_HEADS`]), OPAQUE: no identity is
//!   applied to it (model equivalence carries it as an unknown factor), and model values gives no result on it
//!   ([`NO_RESULT`]), never evaluating it as if absent;
//! - in a Lorentz structure, the BMHV hat `bmhv::hat` with ONE argument, exactly as the bar;
//! - the LABEL heads `dummy` and `idx` ([`LABEL_HEADS`]) with integer-literal arguments ONLY, the census shape: a label
//!   carries no head (`dummy(bmhv::bar(1))` is refused by name here AND in each reader); its integers are POSITIVE
//!   (`dummy(-3)`, `idx(-3,1)` and `dummy(0)` are refused by name);
//! - the argument of an opaque BMHV head is a LABEL: `bmhv::bar(dummy(1))`, `bmhv::hat(idx(1,2))`; `bmhv::bar(-3)`,
//!   `bmhv::bar(1)` and `bmhv::bar(P(1,2))` are refused by name here AND in model equivalence.
//!
//! Every other node is refused with ONE named refusal, [`NOT_IN_CLOSED_LIST`]: every function head of a scalar text
//! (`exp`, `sqrt`, `log`, `complexconjugate`: the exception for the conjugate of a declared-real external FELL), every
//! non-integer power, every number spelled otherwise (`02`, `1.5`), every undeclared name (`eta` among them), every
//! head outside the vocabulary of its kind of text or with another arity. Two declarations are refused by their own
//! names: a parameter named like a named indeterminate ([`DECLARED_INDETERMINATE`]) and an epsilon declared twice or as
//! a parameter ([`EPSILON_DECLARATION`]).
//!
//! `pi` is a named transcendental INDETERMINATE: the readers sample it as an independent random element. A zero read
//! this way is an identity in `pi` taken as an indeterminate, never a false zero; a zero that holds only through a
//! relation between named constants comes out NOT ZERO, which fails closed. Every result that read it carries
//! [`PI_STATEMENT`] verbatim ([`Admission::statement`]). Symbolica's `𝜋` is mapped to it in ONE place,
//! [`named_indeterminate`].
//!
//! A NAME REPEATED within one record kind (two particles, parameters, Lorentz structures or couplings of one file with
//! the same name) is REFUSED by name ([`REPEATED_NAME`]), never merged: [`repeated_names`], part of [`declared`], which
//! every reader calls before it reads a record.
//!
//! What stays outside the list (it decides nothing here): the writer's independent `conj__` symbols, the fixed SU(3)
//! `sqrt3()` of the readers' group tables, and the audit evaluation ([`crate::model_values::conjugation_agreement`]).
//!
//! The limit: the vocabulary says which heads are admitted, NOT that a reader's representation of each is right. That
//! belongs to the readers' pages and, for the Levi-Civita head, to the module of that convention.

use std::collections::BTreeSet;

use serde_json::Value;

/// THE ONE public typed refusal of the two model readers, [`crate::model_equivalence::compare_models`] and the public
/// comparisons of [`crate::model_values`]. A caller matches [`ReaderRefusal::kind`], never the text. The text is the
/// reader's own ([`std::fmt::Display`]). Model equivalence's DECIDED difference is NOT a refusal: it is
/// [`crate::model_equivalence::ModelVerdict::Differ`], a result.
///
/// Through [`crate::remainders::BstarError`] it travels as [`crate::remainders::BstarError::Refused`] (its `source()`,
/// so `downcast_ref::<ReaderRefusal>()` reaches it); a caller whose error is a `String` gets the text unchanged
/// (`From<ReaderRefusal> for String`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReaderRefusal {
    /// What is refused (the closed list of kinds, [`ReaderRefusalKind`]).
    pub kind: ReaderRefusalKind,
    /// The name it refuses: the node, head, declared name, repeated name or group the reader names (for
    /// [`ReaderRefusalKind::Unreadable`], what the reader could name, possibly empty).
    pub name: String,
    /// The text as the reader writes it.
    pub text: String,
}

/// The kinds of [`ReaderRefusal`]: every outcome of the two readers that is not a verdict.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ReaderRefusalKind {
    /// A node outside the closed list ([`NOT_IN_CLOSED_LIST`]).
    NotInClosedList,
    /// A parameter (or the epsilon) named like a named indeterminate ([`DECLARED_INDETERMINATE`]).
    DeclaredIndeterminate,
    /// The epsilon declared twice, without its variable or as a parameter ([`EPSILON_DECLARATION`]).
    EpsilonDeclaration,
    /// A declared name with `::` or equal to a reader's internal spelling ([`RESERVED_SPELLING`]).
    ReservedSpelling,
    /// A head the readers' table lists as giving no result in this reader ([`NO_RESULT_IN_THIS_READER`]).
    NoResultInThisReader,
    /// A name that occurs twice within one record kind ([`REPEATED_NAME`]): refused, never merged.
    RepeatedName(RecordKind),
    /// A coupling whose expression and Laurent block disagree by value (model equivalence reads the block).
    LaurentBlockDisagrees,
    /// A comparison domain without a dimension or a seed (model values).
    EmptyDomain,
    /// A group claimed by a comparison without the evidence of its visits (model values).
    UnvisitedGroup,
    /// Model equivalence's vertex-value fallback ([`crate::model_values::compare_keys`]) could not compare the groups
    /// whose texts differ (an inner refusal of a kind above keeps its own kind).
    NotComparedByValue,
    /// A label model equivalence renames (`dummy(n)`, the bare `-n`) that occurs ONCE in a term's Lorentz or colour
    /// factors after the metric contraction, or a traced dummy an opaque head carries ([`DANGLING_DUMMY`]):
    /// refused, never renamed.
    DanglingDummy,
    /// A file, structure or term the reader cannot read, evaluate or bring to its form.
    Unreadable,
    /// A member the reader needs that is missing, null, of another type or empty ([`MISSING_FIELD`]): refused by name
    /// (the record and the member), never read as a value (a structure as the identity `1`, a name as `""`).
    MissingField,
    /// An expected vertex made under another store's admission than the one given to
    /// [`crate::model_values::compare_with_vertices`] ([`STORE_MISMATCH`]): the token binds the compared store, it
    /// does not unlock another store's vertices.
    StoreMismatch,
    /// A colour factor whose arguments cannot be evaluated by M1's colour reader
    /// ([`crate::multiplet_check::COLOUR_ARGUMENT`]): an argument naming a leg without colour or no leg, the
    /// argument `0`, a wrong number of arguments, a dummy without a dimension.
    ColourArgument,
    /// An operator's `bookkeeping` outside the generation's closed set (absent, `"ordinary"`, `"A"`, `"B"`; `crate::group_graphs`
    /// refuses it by the same name): a non-string, `null`, `"plain"` or any other string ([`UNKNOWN_BOOKKEEPING`]).
    /// Model equivalence refuses it by name, never reads it as a value.
    UnknownBookkeeping,
    /// A name in an operator's annotation that the format does not have ([`UNKNOWN_NAME`];
    /// `crate::group_graphs::ANNOTATION_NAMES`), such as a misspelt `bookkeeping`, which would read as no mark.
    UnknownName,
}

/// The record kinds of a model file in which a repeated name is refused ([`ReaderRefusalKind::RepeatedName`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum RecordKind {
    /// `particles` (by `name`).
    Particles,
    /// `parameters` (by `name`).
    Parameters,
    /// `lorentz_structures` (by `name`).
    LorentzStructures,
    /// `couplings` (by `name`).
    Couplings,
    /// `vertex_rules` (by `name`).
    VertexRules,
}

impl RecordKind {
    /// The record kind as the file spells its list.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            RecordKind::Particles => "particles",
            RecordKind::Parameters => "parameters",
            RecordKind::LorentzStructures => "lorentz_structures",
            RecordKind::Couplings => "couplings",
            RecordKind::VertexRules => "vertex_rules",
        }
    }
}

impl ReaderRefusalKind {
    /// The kind's name (for reports; a caller matches the variant).
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            ReaderRefusalKind::NotInClosedList => NOT_IN_CLOSED_LIST,
            ReaderRefusalKind::DeclaredIndeterminate => DECLARED_INDETERMINATE,
            ReaderRefusalKind::EpsilonDeclaration => EPSILON_DECLARATION,
            ReaderRefusalKind::ReservedSpelling => RESERVED_SPELLING,
            ReaderRefusalKind::NoResultInThisReader => NO_RESULT_IN_THIS_READER,
            ReaderRefusalKind::RepeatedName(_) => REPEATED_NAME,
            ReaderRefusalKind::LaurentBlockDisagrees => "LaurentBlockDisagrees",
            ReaderRefusalKind::EmptyDomain => "EmptyDomain",
            ReaderRefusalKind::UnvisitedGroup => "UnvisitedGroup",
            ReaderRefusalKind::NotComparedByValue => "NotComparedByValue",
            ReaderRefusalKind::DanglingDummy => DANGLING_DUMMY,
            ReaderRefusalKind::Unreadable => "Unreadable",
            ReaderRefusalKind::MissingField => MISSING_FIELD,
            ReaderRefusalKind::UnknownBookkeeping => UNKNOWN_BOOKKEEPING,
            ReaderRefusalKind::UnknownName => UNKNOWN_NAME,
            ReaderRefusalKind::ColourArgument => crate::multiplet_check::COLOUR_ARGUMENT,
            ReaderRefusalKind::StoreMismatch => STORE_MISMATCH,
        }
    }
}

impl ReaderRefusal {
    /// A refusal of `kind` naming `name`, with its text.
    #[must_use]
    pub fn new(kind: ReaderRefusalKind, name: impl Into<String>, text: impl Into<String>) -> Self {
        ReaderRefusal {
            kind,
            name: name.into(),
            text: text.into(),
        }
    }

    /// [`ReaderRefusalKind::Unreadable`] with its text (the name not known).
    #[must_use]
    pub fn unreadable(text: impl Into<String>) -> Self {
        Self::new(ReaderRefusalKind::Unreadable, String::new(), text)
    }

    /// The same refusal (kind and name kept) with its text prefixed `"<prefix>: "`, as the readers wrap an inner text.
    #[must_use]
    pub fn context(mut self, prefix: &str) -> Self {
        self.text = format!("{prefix}: {}", self.text);
        self
    }
}

impl std::fmt::Display for ReaderRefusal {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for ReaderRefusal {}

impl From<ReaderRefusal> for String {
    fn from(r: ReaderRefusal) -> String {
        r.text
    }
}

/// An inner text without a kind is [`ReaderRefusalKind::Unreadable`].
impl From<String> for ReaderRefusal {
    fn from(text: String) -> Self {
        ReaderRefusal::unreadable(text)
    }
}

/// An inner text without a kind is [`ReaderRefusalKind::Unreadable`].
impl From<&str> for ReaderRefusal {
    fn from(text: &str) -> Self {
        ReaderRefusal::unreadable(text)
    }
}

/// The refusal of a name that occurs twice within one record kind.
pub const REPEATED_NAME: &str = "RepeatedName";

/// The refusal of a member that is missing, null, not of its type or empty where a reader needs its value (never a
/// fallback that reads a missing or mistyped field as a value).
pub const MISSING_FIELD: &str = "MissingField";

/// The refusal of an operator's `bookkeeping` outside the closed set absent, `"A"`, `"B"` (the generation's reader
/// `crate::group_graphs` refuses it by the same name).
pub const UNKNOWN_BOOKKEEPING: &str = "UnknownBookkeeping";

/// The refusal of a name in an operator's annotation that the format does not have (the generation's reader
/// `crate::group_graphs` refuses it by the same name).
pub const UNKNOWN_NAME: &str = "UnknownName";

/// The refusal of an expected vertex made under another store's admission
/// ([`crate::model_values::ExpectedVertex::new`], [`crate::model_values::compare_with_vertices`]).
pub const STORE_MISMATCH: &str = "StoreMismatch";

/// The text of the member `member` of `record` (an object) that a reader needs: a missing member, `null`, a value
/// that is not a string, and `""` are refused by name ([`MISSING_FIELD`], naming `"<place>: <member>"`), never read
/// as a value. `place` names the record for the text.
///
/// # Errors
///
/// [`ReaderRefusalKind::MissingField`].
pub fn required_member<'a>(
    record: &'a Value,
    member: &str,
    place: &str,
) -> Result<&'a str, ReaderRefusal> {
    match record.get(member) {
        None => Err(missing_field(place, member, "missing")),
        Some(v) => required_text(v, member, place),
    }
}

/// A value `v` (the member `member` of `place`, or one entry of a list) that must be a non-empty string: `null`,
/// another type and `""` are refused by name ([`MISSING_FIELD`]).
///
/// # Errors
///
/// [`ReaderRefusalKind::MissingField`].
pub fn required_text<'a>(
    v: &'a Value,
    member: &str,
    place: &str,
) -> Result<&'a str, ReaderRefusal> {
    match v {
        Value::String(s) if !s.is_empty() => Ok(s.as_str()),
        Value::String(_) => Err(missing_field(place, member, "empty")),
        Value::Null => Err(missing_field(place, member, "null")),
        Value::Bool(_) => Err(missing_field(place, member, "a boolean, not a string")),
        Value::Number(_) => Err(missing_field(place, member, "a number, not a string")),
        Value::Array(_) => Err(missing_field(place, member, "a list, not a string")),
        Value::Object(_) => Err(missing_field(place, member, "an object, not a string")),
    }
}

/// The refusal [`MISSING_FIELD`] of the member `member` of `place`, which is `what`.
#[must_use]
pub fn missing_field(place: &str, member: &str, what: &str) -> ReaderRefusal {
    ReaderRefusal::new(
        ReaderRefusalKind::MissingField,
        format!("{place}: {member}"),
        format!(
            "{MISSING_FIELD}: {place}: the member {member} is {what} (refused by name, never read as a value)"
        ),
    )
}

/// THE ONE named refusal of a node outside the closed list.
pub const NOT_IN_CLOSED_LIST: &str = "NotInClosedList";

/// The refusal of a file that DECLARES a parameter named like a named indeterminate.
pub const DECLARED_INDETERMINATE: &str = "DeclaredIndeterminate";

/// The refusal of an epsilon declared twice (a `laurent.variable` that differs from `regularization.epsilon`, or two
/// different `laurent.variable`s) or declared as a parameter as well.
pub const EPSILON_DECLARATION: &str = "EpsilonDeclaration";

/// The refusal of a structure in which a label model equivalence RENAMES occurs ONCE in a term's Lorentz factors or
/// once in its colour factors, after the metric contraction, or whose contraction cannot carry the label into an opaque
/// head's argument: the label is never renamed as if it were a pair. The labels renamed are exactly two kinds, both
/// counted: `dummy(n)` and the bare negative integer `-n`.
pub const DANGLING_DUMMY: &str = "DanglingDummy";

/// The LABEL heads of a Lorentz structure: `dummy(n)` and `idx(n,m)`, their arguments POSITIVE integer literals only
/// (the census shape). The closed list refuses any other argument [`NOT_IN_CLOSED_LIST`] naming the label; each reader
/// refuses it by the same name ([`label_refusal`]), so a library caller cannot pass around the gate.
pub const LABEL_HEADS: &[&str] = &["dummy", "idx"];

/// Whether `arg` is a label's integer literal, POSITIVE: digits, no sign, no leading zero, never `0` (a negative
/// integer is the OTHER renamed kind, the bare `-n`; inside a label it is refused).
#[must_use]
pub fn is_label_integer(arg: &str) -> bool {
    let d = arg.trim();
    !d.is_empty() && d.chars().all(|c| c.is_ascii_digit()) && !d.starts_with('0')
}

/// The readers' refusal [`NOT_IN_CLOSED_LIST`] of the label `head` (`dummy`, `idx`) with the argument(s)
/// `args` that are not integer literals, in the structure `text`.
#[must_use]
pub fn label_refusal(head: &str, args: &str, text: &str) -> ReaderRefusal {
    refusal(
        &format!(
            "the label {head} with the argument(s) {args:?}, not positive integer literals (a label carries no head and no sign)"
        ),
        "a Lorentz structure",
        text,
    )
}

/// The refusal [`NOT_IN_CLOSED_LIST`] of the opaque head `head` ([`RULED_HEADS`]) with the argument(s) `args` that
/// are not a label ([`LABEL_HEADS`]), in the structure `text`: the closed list's and model equivalence's.
#[must_use]
pub fn opaque_refusal(head: &str, args: &str, text: &str) -> ReaderRefusal {
    refusal(
        &format!(
            "the opaque head {head} with the argument(s) {args:?}, not a label dummy(n) or idx(n,m)"
        ),
        "a Lorentz structure",
        text,
    )
}

/// The named indeterminates, BY NAME: today `pi` alone. A further name needs a decision of its own, with its census.
pub const NAMED_INDETERMINATES: &[&str] = &["pi"];

/// The statement every use of a named indeterminate carries, verbatim.
pub const PI_STATEMENT: &str = "zero as an identity in `pi` taken as an indeterminate; relations between named constants are not seen";

/// THE ONE PLACE Symbolica's `𝜋` is mapped to the named indeterminate `pi`: a store's text and a vertex
/// function read by [`crate::model_values`] name it so.
pub fn named_indeterminate(symbol: symbolica::atom::Symbol) -> Option<&'static str> {
    (symbol == symbolica::atom::Symbol::PI).then_some(NAMED_INDETERMINATES[0])
}

/// The refusal of a DECLARED name (a parameter, the epsilon) that contains `::` or is a reader's internal spelling
/// ([`INTERNAL_SPELLINGS`]) (a declared name of the form `I_...` could give a false zero: enforced at admission,
/// not assumed).
pub const RESERVED_SPELLING: &str = "ReservedSpelling";

/// THE RESERVED NAMESPACE: every symbol a zero-deciding reader makes up ITSELF is spelled here. A declared name never
/// contains `::` ([`RESERVED_SPELLING`]), so no declared name can be one of them.
pub const RESERVED_NAMESPACE: &str = "feynkit_renorm_reserved";
/// Model equivalence's formal imaginary unit (`model_equivalence::coupling_text`; read back as Symbolica's `𝑖` by
/// [`native_unit`]). Its old spelling was the plain `I_`.
pub const RESERVED_UNIT: &str = "feynkit_renorm_reserved::imaginary_unit";
/// The named indeterminate `pi` as the readers hold it (model equivalence's text, model values' sample). Its old
/// spellings: the plain `pi` (model values' key) and Symbolica's built-in alias `pi` of `𝜋` (model equivalence).
pub const RESERVED_PI: &str = "feynkit_renorm_reserved::indeterminate_pi";
/// The file's epsilon BY ITS ROLE (its name read from the file, then held here): model equivalence's text and model
/// values' sample, and a store's `eps^e`. Its old spelling was the plain `eps`.
pub const RESERVED_EPSILON: &str = "feynkit_renorm_reserved::epsilon";
/// A store's evanescent tag `eta^r` (model values' sample). Its old spelling was the plain `eta`.
pub const RESERVED_EVANESCENT: &str = "feynkit_renorm_reserved::evanescent_tag";
/// A store's dimension `feynkit_renorm::d` (`d = 4 - 2 eps`, model values' store reading). Its old spelling was the
/// stripped name `d`.
pub const RESERVED_DIMENSION: &str = "feynkit_renorm_reserved::dimension";
/// Model equivalence's dimension of a traced metric (`model_equivalence::contract`: `Metric` contracted with itself
/// gives the dimension, its hatted part the dimension minus 4). Its old spelling was the plain `dim`, in the
/// parameters' namespace (the census 5).
pub const RESERVED_TRACE: &str = "feynkit_renorm_reserved::trace_dimension";

/// THE CENSUS OF THE READERS' INTERNAL SPELLINGS: every plain spelling a zero-deciding reader gave a symbol it made
/// up itself, or its parser maps to a symbol of its own (Symbolica's built-in names: model equivalence parses the
/// files' names with Symbolica). A DECLARED name equal to one of them is refused [`RESERVED_SPELLING`]; the epsilon
/// may carry its OWN old spelling `eps` (role `"epsilon"`). `pi` is refused by its own name,
/// [`DECLARED_INDETERMINATE`]. `ZERO` is NOT here: model values reads it from its declaration like every declared
/// name (its by-name branch is gone). (spelling, role, reader and place)
pub const INTERNAL_SPELLINGS: &[(&str, &str, &str)] = &[
    (
        "I_",
        "unit",
        "model equivalence's formal unit 𝑖 (model_equivalence::coupling_text; read back by rigid_su2 and second_contraction): now RESERVED_UNIT",
    ),
    (
        "eps",
        "epsilon",
        "the epsilon of model values (Point::external) and model equivalence (laurent_value) in earlier forms: now RESERVED_EPSILON",
    ),
    (
        "eta",
        "evanescent",
        "the evanescent tag of model values (Point::external; a store's key r): now RESERVED_EVANESCENT",
    ),
    (
        "d",
        "dimension",
        "a store's dimension feynkit_renorm::d as model values' scalar_name stripped it: now RESERVED_DIMENSION",
    ),
    (
        "arg",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "coeff",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "exp",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "log",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "sin",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "cos",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "sqrt",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "conj",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "abs",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "if",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "der",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "opt",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "alt",
        "builtin",
        "Symbolica's built-in name (model equivalence's parser)",
    ),
    (
        "euler_e",
        "builtin",
        "Symbolica's built-in alias of 𝑒 (model equivalence's parser)",
    ),
    (
        "dim",
        "trace",
        "model equivalence's dimension of a traced metric (model_equivalence::contract): now RESERVED_TRACE",
    ),
];

/// The reserved spelling the readers hold a named indeterminate under ([`RESERVED_PI`] for `pi`).
#[must_use]
pub fn reserved_indeterminate(name: &str) -> Option<&'static str> {
    (name == NAMED_INDETERMINATES[0]).then_some(RESERVED_PI)
}

/// Whether `name` is the reserved spelling of a named indeterminate.
#[must_use]
pub fn is_reserved_indeterminate(name: &str) -> bool {
    name == RESERVED_PI
}

/// A declared name (`what`: "parameter", "epsilon") checked against the readers' spellings: `::` and every census
/// spelling refused [`RESERVED_SPELLING`]; the epsilon may carry its own old spelling.
fn check_reserved(name: &str, what: &str) -> Result<(), ReaderRefusal> {
    if name.contains("::") {
        return Err(ReaderRefusal::new(
            ReaderRefusalKind::ReservedSpelling,
            name,
            format!(
                "{RESERVED_SPELLING}: the declared {what} name {name:?} contains `::`, the separator of the readers' reserved namespace {RESERVED_NAMESPACE} (refused by name)"
            ),
        ));
    }
    if let Some((_, role, why)) = INTERNAL_SPELLINGS.iter().find(|(s, _, _)| *s == name)
        && !(what == "epsilon" && *role == "epsilon")
    {
        return Err(ReaderRefusal::new(
            ReaderRefusalKind::ReservedSpelling,
            name,
            format!(
                "{RESERVED_SPELLING}: the declared {what} name {name:?} is a reader's internal spelling ({why}) (refused by name)"
            ),
        ));
    }
    Ok(())
}

/// A text for Symbolica in model equivalence: the unqualified names `pi` and the file's `epsilon` written in
/// their reserved spellings ([`RESERVED_PI`], [`RESERVED_EPSILON`]); a qualified name (with `::`, e.g.
/// [`RESERVED_UNIT`]) and every other token copied as they are.
#[must_use]
pub fn reserve_names(text: &str, epsilon: Option<&str>) -> String {
    let c: Vec<char> = text.chars().collect();
    let mut out = String::with_capacity(text.len() + 16);
    let mut i = 0;
    while i < c.len() {
        if is_name_start(c[i]) || c[i].is_ascii_digit() {
            let s = i;
            while i < c.len() && is_name(c[i]) {
                i += 1;
            }
            let mut qualified = false;
            while i + 1 < c.len() && c[i] == ':' && c[i + 1] == ':' {
                qualified = true;
                i += 2;
                while i < c.len() && is_name(c[i]) {
                    i += 1;
                }
            }
            let tok: String = c[s..i].iter().collect();
            if qualified || c[s].is_ascii_digit() {
                out.push_str(&tok);
            } else if let Some(r) = reserved_indeterminate(&tok) {
                out.push_str(r);
            } else if epsilon == Some(tok.as_str()) {
                out.push_str(RESERVED_EPSILON);
            } else {
                out.push_str(&tok);
            }
        } else {
            out.push(c[i]);
            i += 1;
        }
    }
    out
}

/// [`RESERVED_UNIT`] written back as Symbolica's own `𝑖` (the token only: not when a name character follows).
#[must_use]
pub fn native_unit(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(k) = rest.find(RESERVED_UNIT) {
        let after = &rest[k + RESERVED_UNIT.len()..];
        let before_ok = rest[..k]
            .chars()
            .next_back()
            .is_none_or(|p| !(is_name(p) || p == ':'));
        let after_ok = after.chars().next().is_none_or(|n| !is_name(n));
        out.push_str(&rest[..k]);
        out.push_str(if before_ok && after_ok {
            symbolica::atom::Atom::I_STR
        } else {
            RESERVED_UNIT
        });
        rest = after;
    }
    out.push_str(rest);
    out
}

/// A kind of structure text: each has its own vocabulary of heads in [`HEADS`]. The scalar texts (parameter and
/// coupling expressions, Laurent terms) admit no head at all.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// A model's `lorentz_structures[].structure`.
    Lorentz,
    /// A rule's `color_structures[]`.
    Colour,
    /// A store entry's Laurent value (Symbolica's canonical text; the head's namespace kept, its attribute groups
    /// stripped: `feynkit_renorm::{real}::PL` is `feynkit_renorm::PL`).
    Store,
}

impl Kind {
    /// The kind's name in a refusal.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Kind::Lorentz => "Lorentz structure",
            Kind::Colour => "colour structure",
            Kind::Store => "store Laurent value",
        }
    }
}

/// THE VOCABULARY: per kind of text, exactly the census's heads by name and arity. A head that is not here, or here
/// with another arity, is refused [`NOT_IN_CLOSED_LIST`]. The HEAD `feynkit_renorm::eps` (the order-2 store's
/// Levi-Civita symbol on four `lor`) and the SYMBOL of the file's epsilon are two entries: a head of the store kind,
/// followed by `(`; a leaf of a scalar text, never followed by `(`. The heads admitted by decision, not by the census,
/// are listed here too ([`RULED_HEADS`]). The heads a reader gives no result on are in [`NO_RESULT`].
pub const HEADS: &[(Kind, &str, usize)] = &[
    // the census (the ignored test of tests/closed_list.rs asserts the equality): every (kind, head, arity) on the
    // pinned chain (the stores of orders 1 and 2 and their models) and in the sm_ng_multiplet, no other
    (Kind::Lorentz, "Bar", 1),
    (Kind::Lorentz, "Epsilon", 4),
    (Kind::Lorentz, "Gamma", 3),
    (Kind::Lorentz, "Gamma5", 2),
    (Kind::Lorentz, "Hat", 1),
    (Kind::Lorentz, "Metric", 2),
    (Kind::Lorentz, "P", 2),
    (Kind::Lorentz, "ProjM", 2),
    (Kind::Lorentz, "ProjP", 2),
    (Kind::Lorentz, "dummy", 1),
    (Kind::Lorentz, "idx", 2),
    // by decision, not by the census (RULED_HEADS): the BMHV bar, one argument, opaque
    (Kind::Lorentz, "bmhv::bar", 1),
    // The BMHV hat, one argument, opaque, as the bar
    (Kind::Lorentz, "bmhv::hat", 1),
    // a rule's colour structures
    (Kind::Colour, "Identity", 2),
    (Kind::Colour, "T", 3),
    (Kind::Colour, "f", 3),
    (Kind::Colour, "lab", 1),
    // a store's Laurent values (`eps` on four `lor`: a store's Levi-Civita HEAD, not the file's epsilon)
    (Kind::Store, "feynkit_renorm::PL", 2),
    (Kind::Store, "feynkit_renorm::PR", 2),
    (Kind::Store, "feynkit_renorm::T", 3),
    (Kind::Store, "feynkit_renorm::adj", 2),
    (Kind::Store, "feynkit_renorm::delta", 2),
    (Kind::Store, "feynkit_renorm::dv", 2),
    (Kind::Store, "feynkit_renorm::eps", 4),
    (Kind::Store, "feynkit_renorm::epsf", 2),
    (Kind::Store, "feynkit_renorm::f", 3),
    (Kind::Store, "feynkit_renorm::fund", 2),
    (Kind::Store, "feynkit_renorm::gammabar", 3),
    (Kind::Store, "feynkit_renorm::gammahat", 3),
    (Kind::Store, "feynkit_renorm::gbar", 2),
    (Kind::Store, "feynkit_renorm::ghat", 2),
    (Kind::Store, "feynkit_renorm::lor", 1),
    (Kind::Store, "feynkit_renorm::occ", 2),
    (Kind::Store, "feynkit_renorm::occ", 3),
    (Kind::Store, "feynkit_renorm::occ", 4),
    (Kind::Store, "feynkit_renorm::occ", 5),
    (Kind::Store, "feynkit_renorm::spin", 1),
];

/// The heads of [`HEADS`] admitted by decision, not by the census: the BMHV bar `bmhv::bar` with ONE argument, in a
/// Lorentz structure only (in a coupling or a colour structure it is refused, another `bmhv::<x>` and another arity
/// too). It is OPAQUE: model equivalence carries it as an unknown factor, no identity applied to it; model values gives
/// no result on it ([`NO_RESULT`]). The BMHV hat `bmhv::hat` with ONE argument likewise (the chiral files use both; the
/// list is not widened to pass).
pub const RULED_HEADS: &[(Kind, &str, usize)] = &[
    (Kind::Lorentz, "bmhv::bar", 1),
    (Kind::Lorentz, "bmhv::hat", 1),
];

/// The named refusal of a head on which a reader gives NO RESULT ([`NO_RESULT`]): the reader refuses the file by this
/// name with the head's reason; it never evaluates the head as if it were absent.
pub const NO_RESULT_IN_THIS_READER: &str = "NoResultInThisReader";

/// The reader of a [`NO_RESULT`] entry: model values (the head is admitted by the closed list, [`HEADS`]).
pub const MODEL_VALUES: &str = "model values";

/// The reader of a [`NO_RESULT`] entry: both readers (the head is not in [`HEADS`]; the closed list refuses it,
/// [`NOT_IN_CLOSED_LIST`], with its reason).
pub const BOTH_READERS: &str = "both readers";

const FUNCTIONAL_ONLY: &str = "a name of `functional::Heads` that is on no census file and no file met so far: no reader's representation of it is checked; refused";

/// THE HEADS WITH NO RESULT: (reader, kind, head, reason). A head listed for [`MODEL_VALUES`] is admitted by the closed
/// list ([`HEADS`]); model values refuses a file whose evaluated structure carries it, by the name
/// [`NO_RESULT_IN_THIS_READER`] with the reason. PER EVALUATED CELL: the refusal comes from a cell model values
/// evaluates (a group in scope, a non-empty coupling cell); a scope restricted to the groups without the head reads a
/// multiplet-form or chiral file on those groups. A head listed for [`BOTH_READERS`] is not in [`HEADS`]: the closed
/// list refuses it and names the reason.
///
/// INTERIM: the engine's writer has no single list of the heads it can emit; this table and [`HEADS`] are compared with
/// the heads of the honest files and the names of `functional::Heads` (the interim tests of `tests/closed_list.rs`). A
/// table of the writer is to replace both.
pub const NO_RESULT: &[(&str, Kind, &str, &str)] = &[
    (
        MODEL_VALUES,
        Kind::Colour,
        "lab",
        "no result on a model in multiplet form (colour head `lab`): model values has no evaluation of it (a named limit); PER EVALUATED CELL: a scope restricted to groups without the head (`Scope.operators`, `compare_keys`' keys, `compare_with_vertices`' operators) reads the file on those groups",
    ),
    (
        MODEL_VALUES,
        Kind::Lorentz,
        "bmhv::bar",
        "the BMHV bar: its projection's meaning is not carried in model values; refused, never evaluated as if absent; PER EVALUATED CELL: a scope restricted to groups without the head (`Scope.operators`, `compare_keys`' keys, `compare_with_vertices`' operators) reads the file on those groups",
    ),
    (
        MODEL_VALUES,
        Kind::Lorentz,
        "bmhv::hat",
        "the BMHV hat: its projection's meaning is not carried in model values (as for the bar); refused, never evaluated as if absent; PER EVALUATED CELL: a scope restricted to groups without the head (`Scope.operators`, `compare_keys`' keys, `compare_with_vertices`' operators) reads the file on those groups",
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::flav",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::g",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::p",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::sp",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::spbar",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::sphat",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::gamma",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::gamma5",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::dsym",
        FUNCTIONAL_ONLY,
    ),
    (
        BOTH_READERS,
        Kind::Store,
        "feynkit_renorm::d",
        "the store's dimension symbol (a name of `functional::Heads`, a leaf, not a head) on no census store and on no store met so far: the store grammar refuses it",
    ),
];

/// The reason `reader` gives no result on the head `head` of `kind` ([`NO_RESULT`]): an entry for `reader` or for
/// [`BOTH_READERS`].
#[must_use]
pub fn no_result(reader: &str, kind: Kind, head: &str) -> Option<&'static str> {
    NO_RESULT
        .iter()
        .find(|(r, k, h, _)| (*r == reader || *r == BOTH_READERS) && *k == kind && *h == head)
        .map(|(_, _, _, why)| *why)
}

/// The note on a refused head that [`NO_RESULT`] names for both readers.
fn no_result_note(kind: Kind, head: &str) -> String {
    no_result(BOTH_READERS, kind, head).map_or_else(String::new, |why| {
        format!(" (no result in this reader: {why})")
    })
}

/// The declared symbols of a model file.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Declared {
    /// Every parameter's name (external and internal).
    pub parameters: BTreeSet<String>,
    /// The file's epsilon: its `regularization.epsilon`, else its couplings' common `laurent.variable` (read from the
    /// file, never assumed).
    pub epsilon: Option<String>,
}

/// What an admission found: the named indeterminates the admitted texts read.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Admission {
    /// The named indeterminates read ([`NAMED_INDETERMINATES`]).
    pub indeterminates: BTreeSet<&'static str>,
}

impl Admission {
    /// [`PI_STATEMENT`] when a named indeterminate was read; `None` otherwise (a repeated name is refused,
    /// [`repeated_names`]).
    #[must_use]
    pub fn statement(&self) -> Option<&'static str> {
        (!self.indeterminates.is_empty()).then_some(PI_STATEMENT)
    }

    /// Both admissions' indeterminates.
    pub fn join(&mut self, other: &Admission) {
        self.indeterminates
            .extend(other.indeterminates.iter().copied());
    }
}

fn refusal(what: &str, place: &str, text: &str) -> ReaderRefusal {
    // the text quoted up to 300 characters (a store's Laurent value runs to megabytes)
    let text: String = text.chars().take(300).collect();
    ReaderRefusal::new(
        ReaderRefusalKind::NotInClosedList,
        what,
        format!(
            "{NOT_IN_CLOSED_LIST}: {what} in {place} {text:?} (the closed list: rational literals, 𝑖, declared symbols, the named indeterminates {NAMED_INDETERMINATES:?}, sums, products, integer powers, and per kind of text the census's heads; refused)"
        ),
    )
}

fn is_name_start(c: char) -> bool {
    c.is_ascii_alphabetic() || c == '_'
}

fn is_name(c: char) -> bool {
    c.is_ascii_alphanumeric() || c == '_'
}

/// Every name occurs ONCE within its record kind (`particles`, `parameters`, `lorentz_structures`, `couplings`, each
/// by `name`): a second record of a name is refused by name, never merged (a reader that collects a kind into a map
/// would keep the last record). Part of the declared-names function [`declared`].
///
/// # Errors
///
/// `RepeatedName` ([`REPEATED_NAME`]) naming the kind and the name.
pub fn repeated_names(doc: &Value) -> Result<(), ReaderRefusal> {
    // Every record of the five kinds names itself by a non-empty string; a record without one is refused by name
    // (MissingField), never merged with the others under ""
    for kind in [
        RecordKind::Particles,
        RecordKind::Parameters,
        RecordKind::LorentzStructures,
        RecordKind::Couplings,
        RecordKind::VertexRules,
    ] {
        for (i, r) in doc[kind.name()]
            .as_array()
            .into_iter()
            .flatten()
            .enumerate()
        {
            required_member(r, "name", &format!("{} {i}", kind.name()))?;
        }
    }
    for kind in [
        RecordKind::Particles,
        RecordKind::Parameters,
        RecordKind::LorentzStructures,
        RecordKind::Couplings,
    ] {
        let mut seen = BTreeSet::new();
        for r in doc[kind.name()].as_array().into_iter().flatten() {
            let Some(n) = r["name"].as_str() else {
                continue;
            };
            if !seen.insert(n) {
                return Err(ReaderRefusal::new(
                    ReaderRefusalKind::RepeatedName(kind),
                    n,
                    format!(
                        "{REPEATED_NAME}: {} {n:?} occurs twice in the file (refused by name, never merged)",
                        kind.name()
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// The declared symbols of a model file, with the declarations refused by name: a name repeated within a record kind
/// ([`REPEATED_NAME`], [`repeated_names`], first), a parameter named like a named indeterminate
/// ([`DECLARED_INDETERMINATE`]), an epsilon declared twice or as a parameter ([`EPSILON_DECLARATION`]).
///
/// # Errors
///
/// `RepeatedName: …`, `DeclaredIndeterminate: …`, `EpsilonDeclaration: …`, `ReservedSpelling: …` (a declared name with
/// `::` or a reader's internal spelling, [`INTERNAL_SPELLINGS`]), or [`NOT_IN_CLOSED_LIST`] for an epsilon that is not a
/// name.
pub fn declared(doc: &Value) -> Result<Declared, ReaderRefusal> {
    // A repeated name, before any record is read
    repeated_names(doc)?;
    let mut parameters = BTreeSet::new();
    for p in doc["parameters"].as_array().into_iter().flatten() {
        // Refused by name in repeated_names above; read with the same refusal here
        let n = required_member(p, "name", "parameter")?;
        if NAMED_INDETERMINATES.contains(&n) {
            return Err(ReaderRefusal::new(
                ReaderRefusalKind::DeclaredIndeterminate,
                n,
                format!(
                    "{DECLARED_INDETERMINATE}: the file declares a parameter named {n:?}, a named indeterminate (refused by name)"
                ),
            ));
        }
        // No declared name contains `::` or is a reader's internal spelling
        check_reserved(n, "parameter")?;
        parameters.insert(n.to_owned());
    }
    let regularization = doc["regularization"]["epsilon"].as_str().map(str::to_owned);
    let mut variables: BTreeSet<String> = BTreeSet::new();
    for c in doc["couplings"].as_array().into_iter().flatten() {
        if let Some(l) = c.get("laurent").filter(|l| !l.is_null()) {
            let v = l["variable"].as_str().ok_or_else(|| {
                ReaderRefusal::new(
                    ReaderRefusalKind::EpsilonDeclaration,
                    c["name"].as_str().unwrap_or_default(),
                    format!(
                        "{EPSILON_DECLARATION}: coupling {}: a Laurent block without its variable (refused)",
                        c["name"]
                    ),
                )
            })?;
            if let Some(r) = &regularization
                && v != r
            {
                return Err(ReaderRefusal::new(
                    ReaderRefusalKind::EpsilonDeclaration,
                    v,
                    format!(
                        "{EPSILON_DECLARATION}: coupling {}: the Laurent variable {v:?} differs from regularization.epsilon {r:?} (refused by name)",
                        c["name"]
                    ),
                ));
            }
            variables.insert(v.to_owned());
        }
    }
    if variables.len() > 1 {
        return Err(ReaderRefusal::new(
            ReaderRefusalKind::EpsilonDeclaration,
            variables.iter().cloned().collect::<Vec<_>>().join(", "),
            format!(
                "{EPSILON_DECLARATION}: the couplings' Laurent variables {variables:?} differ (refused by name)"
            ),
        ));
    }
    let epsilon = regularization.or_else(|| variables.into_iter().next());
    if let Some(e) = &epsilon {
        check_reserved(e, "epsilon")?;
        if e.is_empty() || !e.starts_with(is_name_start) || !e.chars().all(is_name) {
            return Err(refusal("the epsilon", "regularization", e));
        }
        if parameters.contains(e) {
            return Err(ReaderRefusal::new(
                ReaderRefusalKind::EpsilonDeclaration,
                e.as_str(),
                format!(
                    "{EPSILON_DECLARATION}: the file declares a parameter named {e:?}, its epsilon (refused by name)"
                ),
            ));
        }
        if NAMED_INDETERMINATES.contains(&e.as_str()) {
            return Err(ReaderRefusal::new(
                ReaderRefusalKind::DeclaredIndeterminate,
                e.as_str(),
                format!(
                    "{DECLARED_INDETERMINATE}: the file's epsilon is named {e:?}, a named indeterminate (refused by name)"
                ),
            ));
        }
    }
    Ok(Declared {
        parameters,
        epsilon,
    })
}

/// Two files read BY NAME together (M1's reader, `rules_min::poly`, identifies the names of both files; model values
/// and model equivalence hold the epsilon by its role): the epsilon of one declared as a parameter of the other is
/// refused [`EPSILON_DECLARATION`].
///
/// # Errors
///
/// `EpsilonDeclaration: …`, or [`declared`]'s refusals of either file.
pub fn admit_pair(a: &Value, b: &Value) -> Result<(), ReaderRefusal> {
    let (da, db) = (declared(a)?, declared(b)?);
    for (x, y, w) in [(&da, &db, "the first"), (&db, &da, "the second")] {
        if let Some(e) = &x.epsilon
            && y.parameters.contains(e)
        {
            return Err(ReaderRefusal::new(
                ReaderRefusalKind::EpsilonDeclaration,
                e.as_str(),
                format!(
                    "{EPSILON_DECLARATION}: {w} file's epsilon {e:?} is a parameter of the other file (two files read by name; refused by name)"
                ),
            ));
        }
    }
    Ok(())
}

/// A scanner of one text (white space removed).
struct Scan<'a> {
    c: Vec<char>,
    i: usize,
    text: &'a str,
    place: &'a str,
    /// The first argument of an opaque head that is not a label, refused by [`admit_structure`] AFTER the vocabulary
    /// (so a head outside its kind's vocabulary keeps that refusal).
    opaque: Option<String>,
}

impl<'a> Scan<'a> {
    fn new(text: &'a str, place: &'a str) -> Self {
        Scan {
            c: text.chars().filter(|c| !c.is_whitespace()).collect(),
            i: 0,
            text,
            place,
            opaque: None,
        }
    }
    fn peek(&self) -> Option<char> {
        self.c.get(self.i).copied()
    }
    fn eat(&mut self, x: char) -> bool {
        if self.peek() == Some(x) {
            self.i += 1;
            true
        } else {
            false
        }
    }
    fn refuse(&self, what: &str) -> ReaderRefusal {
        // the name is the node; the text keeps its position
        let mut r = refusal(&format!("{what} (at {})", self.i), self.place, self.text);
        r.name = what.to_owned();
        r
    }
    fn end(&self) -> Result<(), ReaderRefusal> {
        if self.i == self.c.len() {
            Ok(())
        } else {
            Err(self.refuse(&format!(
                "{:?}",
                self.c[self.i..].iter().take(24).collect::<String>()
            )))
        }
    }
    /// An integer literal as written: digits, no leading zero (`0` itself admitted).
    fn integer(&mut self) -> Result<String, ReaderRefusal> {
        let s = self.i;
        while self.peek().is_some_and(|c| c.is_ascii_digit()) {
            self.i += 1;
        }
        let d: String = self.c[s..self.i].iter().collect();
        if d.is_empty() {
            return Err(self.refuse("an integer expected"));
        }
        if d.len() > 1 && d.starts_with('0') {
            return Err(self.refuse(&format!("the integer spelled {d:?}")));
        }
        if self.peek() == Some('.') {
            return Err(self.refuse("a decimal number"));
        }
        Ok(d)
    }
    /// `^` followed by an integer: `n`, `-n`, `(n)`, `(-n)`.
    fn exponent(&mut self) -> Result<(), ReaderRefusal> {
        let paren = self.eat('(');
        if !self.eat('-') {
            self.eat('+');
        }
        self.integer()?;
        if paren && !self.eat(')') {
            return Err(self.refuse(if self.peek() == Some('/') {
                "a non-integer power"
            } else {
                "an exponent that is no integer"
            }));
        }
        Ok(())
    }
    fn name(&mut self) -> String {
        let s = self.i;
        while self.peek().is_some_and(is_name) {
            self.i += 1;
        }
        self.c[s..self.i].iter().collect()
    }
}

/// The scalar grammar: sums, products (`*`, `/`), integer powers, parentheses, rational literals, `𝑖`, and the
/// leaves `leaf` admits (a declared symbol or a named indeterminate). A name followed by `(` is a head: refused.
struct Scalar<'a, 'b> {
    s: Scan<'a>,
    leaf: &'b mut dyn FnMut(&str) -> Result<(), String>,
}

impl Scalar<'_, '_> {
    fn sum(&mut self) -> Result<(), ReaderRefusal> {
        if !self.s.eat('-') {
            self.s.eat('+');
        }
        self.product()?;
        while self.s.eat('+') || self.s.eat('-') {
            self.product()?;
        }
        Ok(())
    }
    fn product(&mut self) -> Result<(), ReaderRefusal> {
        self.power()?;
        while self.s.eat('*') || self.s.eat('/') {
            self.power()?;
        }
        Ok(())
    }
    fn power(&mut self) -> Result<(), ReaderRefusal> {
        self.primary()?;
        if self.s.eat('^') {
            self.s.exponent()?;
        }
        Ok(())
    }
    fn primary(&mut self) -> Result<(), ReaderRefusal> {
        if self.s.eat('-') {
            return self.power();
        }
        if self.s.eat('(') {
            self.sum()?;
            if !self.s.eat(')') {
                return Err(self.s.refuse("')' expected"));
            }
            return Ok(());
        }
        if self.s.eat('𝑖') {
            return Ok(());
        }
        match self.s.peek() {
            Some(c) if c.is_ascii_digit() => {
                self.s.integer()?;
                self.s.eat('𝑖');
                Ok(())
            }
            Some(c) if is_name_start(c) => {
                let n = self.s.name();
                if self.s.peek() == Some('(') {
                    return Err(self.s.refuse(&format!("the function head {n}")));
                }
                (self.leaf)(&n).map_err(|why| self.s.refuse(&why))
            }
            Some(c) => Err(self.s.refuse(&format!("{c:?}"))),
            None => Err(self.s.refuse("an unexpected end")),
        }
    }
}

/// Admits one scalar text (a parameter's or coupling's expression, a Laurent term) of a file with the declarations
/// `d`.
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming the node.
pub fn admit_scalar(text: &str, d: &Declared, place: &str) -> Result<Admission, ReaderRefusal> {
    let mut out = Admission::default();
    let mut leaf = |n: &str| -> Result<(), String> {
        if d.parameters.contains(n) || d.epsilon.as_deref() == Some(n) {
            Ok(())
        } else if let Some(k) = NAMED_INDETERMINATES.iter().find(|k| **k == n) {
            out.indeterminates.insert(k);
            Ok(())
        } else {
            Err(format!("the undeclared name {n}"))
        }
    };
    let mut p = Scalar {
        s: Scan::new(text, place),
        leaf: &mut leaf,
    };
    p.sum()?;
    p.s.end()?;
    Ok(out)
}

/// The heads of a structure text with their arities, in the order read (nested heads too), after the grammar of a
/// structure: a sum of products of heads, each with integer, label or nested-head arguments, and of scalar factors
/// (rational literals and `𝑖`, under the scalar list, with no name). It does NOT check the vocabulary
/// ([`admit_structure`] does).
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming a node outside the grammar.
pub fn structure_heads(text: &str, place: &str) -> Result<Vec<(String, usize)>, ReaderRefusal> {
    Ok(structure_scan(text, place)?.0)
}

/// A scanned structure: its heads with their arities ([`structure_heads`]) and the first argument of an opaque head
/// that is not a label.
type ScannedStructure = (Vec<(String, usize)>, Option<String>);

/// [`structure_heads`] and the first argument of an opaque head that is not a label, refused by
/// [`admit_structure`] after the vocabulary.
fn structure_scan(text: &str, place: &str) -> Result<ScannedStructure, ReaderRefusal> {
    let mut s = Scan::new(text, place);
    let mut heads = Vec::new();
    structure_sum(&mut s, &mut heads)?;
    s.end()?;
    Ok((heads, s.opaque))
}

fn structure_sum(s: &mut Scan, heads: &mut Vec<(String, usize)>) -> Result<(), ReaderRefusal> {
    if !s.eat('-') {
        s.eat('+');
    }
    structure_product(s, heads)?;
    while s.eat('+') || s.eat('-') {
        structure_product(s, heads)?;
    }
    Ok(())
}

fn structure_product(s: &mut Scan, heads: &mut Vec<(String, usize)>) -> Result<(), ReaderRefusal> {
    structure_factor(s, heads)?;
    while s.eat('*') {
        structure_factor(s, heads)?;
    }
    Ok(())
}

fn structure_factor(s: &mut Scan, heads: &mut Vec<(String, usize)>) -> Result<(), ReaderRefusal> {
    match s.peek() {
        Some('(') => {
            // a parenthesised scalar factor (no name: rational literals and `𝑖`) or a parenthesised structure
            let start = s.i;
            let mut depth = 0usize;
            let mut j = s.i;
            while j < s.c.len() {
                match s.c[j] {
                    '(' => depth += 1,
                    ')' => {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    _ => {}
                }
                j += 1;
            }
            if j == s.c.len() {
                return Err(s.refuse("')' expected"));
            }
            let inner = &s.c[start + 1..j];
            if inner.iter().any(|c| c.is_ascii_alphabetic() || *c == '_') {
                s.i += 1;
                structure_sum(s, heads)?;
                if !s.eat(')') {
                    return Err(s.refuse("')' expected"));
                }
            } else {
                let mut none = |n: &str| -> Result<(), String> { Err(format!("the name {n}")) };
                let mut p = Scalar {
                    s: Scan {
                        c: s.c.clone(),
                        i: s.i,
                        text: s.text,
                        place: s.place,
                        opaque: None,
                    },
                    leaf: &mut none,
                };
                p.primary()?;
                s.i = p.s.i;
            }
        }
        Some(c) if c.is_ascii_digit() => {
            s.integer()?;
            s.eat('𝑖');
        }
        Some('𝑖') => {
            s.i += 1;
        }
        Some(c) if is_name_start(c) => {
            head(s, heads)?;
        }
        Some(c) => return Err(s.refuse(&format!("{c:?}"))),
        None => return Err(s.refuse("an unexpected end")),
    }
    if s.eat('^') {
        s.exponent()?;
    }
    Ok(())
}

/// A head `name(arg, …)` of a model's structure text; an argument is an integer (`-n` a dummy) or a nested head. A
/// label's argument is a POSITIVE integer literal; an opaque head's argument is a label (noted in `s.opaque`).
fn head(s: &mut Scan, heads: &mut Vec<(String, usize)>) -> Result<(), ReaderRefusal> {
    let mut n = s.name();
    // a qualified head `ns::name` (`bmhv::bar`): read whole; the vocabulary of its kind decides
    while s.peek() == Some(':')
        && s.c.get(s.i + 1) == Some(&':')
        && s.c.get(s.i + 2).is_some_and(|c| is_name_start(*c))
    {
        s.i += 2;
        n = format!("{n}::{}", s.name());
    }
    if !s.eat('(') {
        return Err(s.refuse(&format!("the name {n} outside a head")));
    }
    let slot = heads.len();
    heads.push((n.clone(), 0));
    // A label (`dummy`, `idx`) takes integer literals only, never a nested head; POSITIVE
    let label = LABEL_HEADS.contains(&n.as_str());
    // An opaque head (`bmhv::bar`, `bmhv::hat`) takes a label only
    let opaque = RULED_HEADS.iter().any(|(_, h, _)| *h == n);
    let mut arity = 0;
    if !s.eat(')') {
        loop {
            arity += 1;
            let at = s.i;
            match s.peek() {
                Some('-') if label => {
                    return Err(s.refuse(&format!(
                        "the label {n} with a negative argument (a label's integers are positive)"
                    )));
                }
                Some('-') => {
                    s.i += 1;
                    s.integer()?;
                }
                Some(c) if c.is_ascii_digit() => {
                    if s.integer()? == "0" && label {
                        return Err(s.refuse(&format!(
                            "the label {n} with the argument 0 (a label's integers are positive)"
                        )));
                    }
                }
                Some(c) if is_name_start(c) && label => {
                    return Err(s.refuse(&format!(
                        "the label {n} with an argument that is not an integer literal (a label carries no head)"
                    )));
                }
                Some(c) if is_name_start(c) => {
                    let k = heads.len();
                    head(s, heads)?;
                    if opaque && !LABEL_HEADS.contains(&heads[k].0.as_str()) && s.opaque.is_none() {
                        s.opaque = Some(format!(
                            "the opaque head {n} with the argument {} (at {at}), not a label dummy(n) or idx(n,m)",
                            heads[k].0
                        ));
                    }
                }
                _ => return Err(s.refuse(&format!("an argument of {n}"))),
            }
            if opaque && s.opaque.is_none() && !s.c.get(at).is_some_and(|c| is_name_start(*c)) {
                s.opaque = Some(format!(
                    "the opaque head {n} with the argument {:?} (at {at}), not a label dummy(n) or idx(n,m)",
                    s.c[at..s.i].iter().collect::<String>()
                ));
            }
            if s.eat(')') {
                break;
            }
            if !s.eat(',') {
                return Err(s.refuse(&format!("',' or ')' in the arguments of {n}")));
            }
        }
    }
    heads[slot].1 = arity;
    Ok(())
}

/// Admits one structure text of a model: its grammar ([`structure_heads`]) and every head, by name and arity, in the
/// vocabulary of `kind` ([`HEADS`]); then an opaque head's argument is a label.
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming the head or node.
pub fn admit_structure(kind: Kind, text: &str, place: &str) -> Result<(), ReaderRefusal> {
    let (heads, opaque) = structure_scan(text, place)?;
    for (h, a) in heads {
        if !HEADS.contains(&(kind, h.as_str(), a)) {
            return Err(refusal(
                &format!(
                    "the head {h} with {a} argument(s), not in the {}'s vocabulary{}",
                    kind.name(),
                    no_result_note(kind, &h)
                ),
                place,
                text,
            ));
        }
    }
    if let Some(note) = opaque {
        return Err(refusal(&note, place, text));
    }
    Ok(())
}

/// Admits a MODEL file: its declarations ([`declared`]), every parameter's expression, every coupling's expression
/// and Laurent terms (their powers integers), every Lorentz structure and every rule's colour structures. The
/// model's propagators and its extensions are read by no zero-deciding path; they are not admitted here and no path
/// reads them.
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`], `DeclaredIndeterminate`, `EpsilonDeclaration`, each naming the place.
pub fn admit_model(doc: &Value) -> Result<Admission, ReaderRefusal> {
    let d = declared(doc)?;
    let mut out = Admission::default();
    for p in doc["parameters"].as_array().into_iter().flatten() {
        if let Some(e) = p["expression"].as_str() {
            out.join(&admit_scalar(e, &d, &format!("parameter {}", p["name"]))?);
        }
    }
    for c in doc["couplings"].as_array().into_iter().flatten() {
        let place = format!("coupling {}", c["name"]);
        if let Some(e) = c["expression"].as_str() {
            out.join(&admit_scalar(e, &d, &place)?);
        }
        // A Laurent block present and not null is the loader's `LaurentDefinition`, an object whose `terms` is an
        // object (feynkit-model model/laurent.rs:18); another shape is refused by name (it was skipped here, and
        // model values unwrapped it: a panic)
        if let Some(l) = c.get("laurent").filter(|l| !l.is_null()) {
            let terms = l.get("terms").and_then(Value::as_object).ok_or_else(|| {
                missing_field(&place, "laurent.terms", "missing or not an object")
            })?;
            for (k, t) in terms {
                let mut s = Scan::new(k, &place);
                if !s.eat('-') {
                    s.eat('+');
                }
                s.integer()?;
                s.end()?;
                let t = t
                    .as_str()
                    .ok_or_else(|| refusal("a Laurent term that is no text", &place, k))?;
                out.join(&admit_scalar(t, &d, &format!("{place} Laurent term {k}"))?);
            }
        }
    }
    // A structure that is missing, null, not a string or "" is refused by name, never skipped (model equivalence
    // read it as "", the identity "1")
    for l in doc["lorentz_structures"].as_array().into_iter().flatten() {
        let place = format!("Lorentz structure {}", l["name"]);
        let t = required_member(l, "structure", &place)?;
        admit_structure(Kind::Lorentz, t, &place)?;
    }
    for r in doc["vertex_rules"].as_array().into_iter().flatten() {
        let place = format!("rule {} colour", r["name"]);
        let cs = r
            .get("color_structures")
            .and_then(Value::as_array)
            .ok_or_else(|| missing_field(&place, "color_structures", "missing or not a list"))?;
        for c in cs {
            admit_structure(
                Kind::Colour,
                required_text(c, "color_structures", &place)?,
                &place,
            )?;
        }
    }
    Ok(out)
}

/// The declared symbols of a STORE's text: the parameters of the model file it is compared with
/// (`feynkit_renorm_param::<name>`, a leaf), and the fields and gauge factors of the store's model specification
/// (`feynkit_renorm_field::<name>`, `feynkit_renorm_factor::<name>`, arguments of a head).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct StoreDeclared {
    /// Parameters (leaves).
    pub parameters: BTreeSet<String>,
    /// Fields (head arguments).
    pub fields: BTreeSet<String>,
    /// Gauge factors (head arguments).
    pub factors: BTreeSet<String>,
}

impl StoreDeclared {
    /// The fields and gauge factors of `spec`, the parameters of the model file `doc` (read by [`declared`], its
    /// refusals included).
    ///
    /// # Errors
    ///
    /// [`declared`]'s refusals of the model file.
    pub fn new(spec: &crate::spec::Model, doc: &Value) -> Result<Self, ReaderRefusal> {
        Ok(StoreDeclared {
            parameters: declared(doc)?.parameters,
            fields: spec.fields().iter().map(|f| f.name.clone()).collect(),
            factors: spec
                .group()
                .factors()
                .iter()
                .map(|f| f.name().to_owned())
                .collect(),
        })
    }
}

/// THE CLOSED SET of attribute groups a store's name may carry, as Symbolica writes them (`ns::{group}::name`,
/// white space removed): none, `real`, `symmetric,real`, `antisymmetric,real`.
pub const ATTRIBUTE_GROUPS: &[&str] = &["", "real", "symmetric,real", "antisymmetric,real"];

/// The attribute group of every head of the store's vocabulary, as the engine declares the head
/// (`functional::heads`; a test reads each one from the engine) and as the stores write it at every
/// occurrence.
pub const STORE_ATTRIBUTE_GROUPS: &[(&str, &str)] = &[
    ("feynkit_renorm::PL", "real"),
    ("feynkit_renorm::PR", "real"),
    ("feynkit_renorm::T", "real"),
    ("feynkit_renorm::adj", "real"),
    ("feynkit_renorm::delta", "symmetric,real"),
    ("feynkit_renorm::dv", ""),
    ("feynkit_renorm::eps", "antisymmetric,real"),
    ("feynkit_renorm::epsf", "antisymmetric,real"),
    ("feynkit_renorm::f", "antisymmetric,real"),
    ("feynkit_renorm::fund", "real"),
    ("feynkit_renorm::gammabar", "real"),
    ("feynkit_renorm::gammahat", "real"),
    ("feynkit_renorm::gbar", "symmetric,real"),
    ("feynkit_renorm::ghat", "symmetric,real"),
    ("feynkit_renorm::lor", "real"),
    ("feynkit_renorm::occ", ""),
    ("feynkit_renorm::spin", "real"),
];

/// The attribute group of the store's leaf and argument namespaces, as the engine declares them
/// (`functional::parameter_symbol` of a real parameter, `factor_symbol`, `field_symbol`) and as both honest stores
/// write them.
pub const STORE_NAMESPACE_GROUPS: &[(&str, &str)] = &[
    (crate::functional::PARAMETER_NAMESPACE, "real"),
    (crate::functional::FACTOR_NAMESPACE, "real"),
    (crate::functional::FIELD_NAMESPACE, ""),
];

/// The attribute group the name `name` (namespace kept, group stripped) is declared with: [`STORE_ATTRIBUTE_GROUPS`],
/// else its namespace's ([`STORE_NAMESPACE_GROUPS`]); `None` for a name outside both (the vocabulary or the declared
/// symbols refuse it).
#[must_use]
pub fn attribute_group_of(name: &str) -> Option<&'static str> {
    STORE_ATTRIBUTE_GROUPS
        .iter()
        .find(|(n, _)| *n == name)
        .map(|(_, g)| *g)
        .or_else(|| {
            let (ns, _) = name.split_once("::")?;
            STORE_NAMESPACE_GROUPS
                .iter()
                .find(|(n, _)| *n == ns)
                .map(|(_, g)| *g)
        })
}

/// A Symbolica name AS WRITTEN (`ns::{group}::name`), returned without its attribute group (`ns::name`), the group
/// checked, never skipped (before, any `{...}` was skipped unchecked and empty segments were dropped, so
/// `feynkit_renorm::{x}::PL` and `feynkit_renorm::::PL` read as `feynkit_renorm::PL`): at most ONE group, directly
/// after the namespace and followed by a segment; no empty segment; the group in [`ATTRIBUTE_GROUPS`] and, for a name
/// with a declared group ([`attribute_group_of`]), equal to it. A name written without a group stays admitted
/// (Symbolica reads it as the declared symbol).
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming the group or the segment; an attribute group `{` that is not closed (it was a panic).
fn qualified(s: &mut Scan) -> Result<String, ReaderRefusal> {
    let mut parts: Vec<String> = Vec::new();
    let mut group: Option<String> = None;
    let mut ends_in_group;
    loop {
        if s.peek() == Some('{') {
            let open = s.i;
            s.i += 1;
            while s.peek().is_some_and(|c| c != '}' && c != '{') {
                s.i += 1;
            }
            if !s.eat('}') {
                return Err(s.refuse("an attribute group '{' that is not closed"));
            }
            let g: String = s.c[open + 1..s.i - 1].iter().collect();
            if group.is_some() {
                return Err(s.refuse(&format!("a second attribute group {{{g}}} in one name")));
            }
            if parts.len() != 1 {
                return Err(s.refuse(&format!(
                    "the attribute group {{{g}}} not directly after the namespace"
                )));
            }
            if !ATTRIBUTE_GROUPS.contains(&g.as_str()) {
                return Err(s.refuse(&format!(
                    "the attribute group {{{g}}}, not in the closed set of groups"
                )));
            }
            group = Some(g);
            ends_in_group = true;
        } else {
            let p = s.name();
            if p.is_empty() {
                return Err(s.refuse("an empty segment of a name"));
            }
            parts.push(p);
            ends_in_group = false;
        }
        if s.peek() == Some(':') && s.c.get(s.i + 1) == Some(&':') {
            s.i += 2;
            continue;
        }
        break;
    }
    if ends_in_group {
        return Err(s.refuse("a name that ends in an attribute group"));
    }
    let n = parts.join("::");
    if let Some(g) = &group
        && let Some(want) = attribute_group_of(&n)
        && want != g
    {
        return Err(s.refuse(&format!(
            "the attribute group {{{g}}} of {n}, not its declared group {{{want}}}"
        )));
    }
    Ok(n)
}

/// The store grammar: Symbolica's canonical text of a Laurent value. Leaves: rational literals, `𝑖`, `𝜋` (the named
/// indeterminate `pi`), a declared parameter `feynkit_renorm_param::<name>`; heads of the `feynkit_renorm`
/// namespace with integer, declared-label (field, gauge factor) and nested-head arguments.
struct Store<'a, 'b> {
    s: Scan<'a>,
    d: &'b StoreDeclared,
    heads: Vec<(String, usize)>,
    out: Admission,
}

impl Store<'_, '_> {
    fn sum(&mut self) -> Result<(), ReaderRefusal> {
        if !self.s.eat('-') {
            self.s.eat('+');
        }
        self.product()?;
        while self.s.eat('+') || self.s.eat('-') {
            self.product()?;
        }
        Ok(())
    }
    fn product(&mut self) -> Result<(), ReaderRefusal> {
        self.power()?;
        while self.s.eat('*') || self.s.eat('/') {
            self.power()?;
        }
        Ok(())
    }
    fn power(&mut self) -> Result<(), ReaderRefusal> {
        self.primary()?;
        if self.s.eat('^') {
            self.s.exponent()?;
        }
        Ok(())
    }
    fn primary(&mut self) -> Result<(), ReaderRefusal> {
        if self.s.eat('-') {
            return self.power();
        }
        if self.s.eat('(') {
            self.sum()?;
            if !self.s.eat(')') {
                return Err(self.s.refuse("')' expected"));
            }
            return Ok(());
        }
        if self.s.eat('𝑖') {
            return Ok(());
        }
        // Symbolica's `𝜋` as written: the named indeterminate of [`named_indeterminate`], a leaf
        let pi: Vec<char> = symbolica::atom::Symbol::PI_STR.chars().collect();
        if self.s.c[self.s.i..].starts_with(&pi) {
            self.s.i += pi.len();
            let k = named_indeterminate(symbolica::atom::Symbol::PI)
                .ok_or_else(|| self.s.refuse("pi"))?;
            self.out.indeterminates.insert(k);
            return Ok(());
        }
        match self.s.peek() {
            Some(c) if c.is_ascii_digit() => {
                self.s.integer()?;
                self.s.eat('𝑖');
                Ok(())
            }
            Some(c) if is_name_start(c) => {
                let n = qualified(&mut self.s)?;
                if self.s.peek() == Some('(') {
                    return self.head(n);
                }
                match n.split_once("::") {
                    Some((ns, p))
                        if ns == crate::functional::PARAMETER_NAMESPACE
                            && self.d.parameters.contains(p) =>
                    {
                        Ok(())
                    }
                    _ => Err(self.s.refuse(&format!("the symbol {n}"))),
                }
            }
            Some(c) => Err(self.s.refuse(&format!("{c:?}"))),
            None => Err(self.s.refuse("an unexpected end")),
        }
    }
    fn head(&mut self, n: String) -> Result<(), ReaderRefusal> {
        self.s.eat('(');
        let slot = self.heads.len();
        self.heads.push((n.clone(), 0));
        let mut arity = 0;
        if !self.s.eat(')') {
            loop {
                arity += 1;
                match self.s.peek() {
                    Some('-') => {
                        self.s.i += 1;
                        self.s.integer()?;
                    }
                    Some(c) if c.is_ascii_digit() => {
                        self.s.integer()?;
                    }
                    Some(c) if is_name_start(c) => {
                        let a = qualified(&mut self.s)?;
                        if self.s.peek() == Some('(') {
                            self.head(a)?;
                        } else {
                            let ok = match a.split_once("::") {
                                Some((ns, x)) if ns == crate::functional::FIELD_NAMESPACE => {
                                    self.d.fields.contains(x)
                                }
                                Some((ns, x)) if ns == crate::functional::FACTOR_NAMESPACE => {
                                    self.d.factors.contains(x)
                                }
                                _ => false,
                            };
                            if !ok {
                                return Err(self.s.refuse(&format!("the argument {a} of {n}")));
                            }
                        }
                    }
                    _ => return Err(self.s.refuse(&format!("an argument of {n}"))),
                }
                if self.s.eat(')') {
                    break;
                }
                if !self.s.eat(',') {
                    return Err(self
                        .s
                        .refuse(&format!("',' or ')' in the arguments of {n}")));
                }
            }
        }
        self.heads[slot].1 = arity;
        Ok(())
    }
}

/// The heads (namespace kept, attribute groups stripped) with their arities of one store text, and the named
/// indeterminates it reads, after the store grammar; it does NOT check the vocabulary ([`admit_store_text`] does).
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming a node outside the grammar or an undeclared symbol.
pub fn store_heads(
    text: &str,
    d: &StoreDeclared,
    place: &str,
) -> Result<(Vec<(String, usize)>, Admission), ReaderRefusal> {
    let mut p = Store {
        s: Scan::new(text, place),
        d,
        heads: Vec::new(),
        out: Admission::default(),
    };
    p.sum()?;
    p.s.end()?;
    Ok((p.heads, p.out))
}

/// Admits one store text: the store grammar ([`store_heads`]) and every head in the store's vocabulary.
///
/// # Errors
///
/// [`NOT_IN_CLOSED_LIST`] naming the head or node.
pub fn admit_store_text(
    text: &str,
    d: &StoreDeclared,
    place: &str,
) -> Result<Admission, ReaderRefusal> {
    let (heads, out) = store_heads(text, d, place)?;
    for (h, a) in heads {
        if !HEADS.contains(&(Kind::Store, h.as_str(), a)) {
            return Err(refusal(
                &format!(
                    "the head {h} with {a} argument(s), not in the {}'s vocabulary{}",
                    Kind::Store.name(),
                    no_result_note(Kind::Store, &h)
                ),
                place,
                text,
            ));
        }
    }
    Ok(out)
}

/// A store file ADMITTED by the closed list: made only by [`admit_store_file`] and required by
/// [`crate::model_values::compare_with_vertices`], so no library caller compares a store's vertices without the
/// store's closed list (before: it ran in the binary alone, `model2.rs` `store_values_inner`). The token binds the
/// compared store: an expected vertex is made only under a token ([`crate::model_values::ExpectedVertex::new`] stamps
/// its [`AdmittedStore::sha256`]), and the comparison refuses one made under another store's token
/// ([`STORE_MISMATCH`]). Its fields are private; THE PLANT, a token made without the closed list, does not compile:
///
/// ```compile_fail
/// let _ = feynkit_renorm::closed_list::AdmittedStore {
///     admission: feynkit_renorm::closed_list::Admission::default(),
///     sha256: String::new(),
/// };
/// ```
///
/// The control:
///
/// ```
/// use feynkit_renorm::closed_list::{StoreDeclared, admit_store_file};
///
/// let s = admit_store_file(br#"{"entries": []}"#, &StoreDeclared::default()).unwrap();
/// assert_eq!(s.sha256().len(), 64);
/// ```
#[derive(Clone, Debug)]
pub struct AdmittedStore {
    admission: Admission,
    sha256: String,
}

impl AdmittedStore {
    /// The named indeterminates the store's texts read.
    #[must_use]
    pub fn admission(&self) -> &Admission {
        &self.admission
    }

    /// The sha256 of the store's bytes as admitted (64 lower-case hex).
    #[must_use]
    pub fn sha256(&self) -> &str {
        &self.sha256
    }
}

/// Admits a store file from its bytes ([`admit_store`]): THE ONE WAY to an [`AdmittedStore`].
///
/// # Errors
///
/// [`ReaderRefusalKind::Unreadable`] when the bytes are no JSON; [`NOT_IN_CLOSED_LIST`] as [`admit_store`].
pub fn admit_store_file(bytes: &[u8], d: &StoreDeclared) -> Result<AdmittedStore, ReaderRefusal> {
    let store: Value = serde_json::from_slice(bytes)
        .map_err(|e| ReaderRefusal::unreadable(format!("the store is no JSON: {e}")))?;
    Ok(AdmittedStore {
        admission: admit_store(&store, d)?,
        sha256: crate::certificate::sha256_hex(bytes),
    })
}

/// Admits a STORE file: every entry's Laurent values, as written. The store's SHAPE first, refused by name
/// ([`ReaderRefusalKind::MissingField`], naming the member): the store an object whose `entries` is a list
/// (`OrderStore::from_value` refuses a store without one, store.rs), each entry an object with a text `name` and an
/// object `laurent` of texts (`StoreEntry::from_json`, store.rs). Before, a store of another shape was read through
/// `into_iter().flatten()` and admitted, and its [`AdmittedStore`] issued.
///
/// # Errors
///
/// [`MISSING_FIELD`] naming the member of the wrong shape; [`NOT_IN_CLOSED_LIST`] naming the entry, key and node.
pub fn admit_store(store: &Value, d: &StoreDeclared) -> Result<Admission, ReaderRefusal> {
    let mut out = Admission::default();
    if !store.is_object() {
        return Err(missing_field(
            "the store",
            "entries",
            "absent: the store is not an object",
        ));
    }
    let entries = store["entries"]
        .as_array()
        .ok_or_else(|| missing_field("the store", "entries", "missing or not a list"))?;
    for (i, e) in entries.iter().enumerate() {
        if !e.is_object() {
            return Err(missing_field(
                &format!("store entry {i}"),
                "name",
                "absent: the entry is not an object",
            ));
        }
        let name = required_member(e, "name", &format!("store entry {i}"))?;
        let laurent = e["laurent"].as_object().ok_or_else(|| {
            missing_field(
                &format!("store entry {name}"),
                "laurent",
                "missing or not an object",
            )
        })?;
        for (k, v) in laurent {
            let place = format!("store entry {} key {k}", e["name"]);
            let t = v
                .as_str()
                .ok_or_else(|| refusal("a value that is no text", &place, k))?;
            out.join(&admit_store_text(t, d, &place)?);
        }
    }
    Ok(out)
}
