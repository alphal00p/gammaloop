//! The declared exact constants: ONE table ([`DECLARED`]) of the transcendental
//! numbers that may stand in pole keys, class data, fits, stores and the model
//! file, read by every site that reads, keys, compares, fits, stores or writes
//! a constant. No site matches a name or a name prefix of its own: a symbol
//! whose name merely starts with `zeta` is not a constant.
//!
//! # The table
//!
//! | channel | kind | value | first loop order | in a key | in a store | in the model file |
//! |---|---|---|---|---|---|---|
//! | `zeta3` | `odd_zeta` | zeta(3) | 3 | `symbolica::zeta(3)` | `feynkit_renorm::zeta3` | `zeta3` |
//!
//! # Admission
//!
//! `zeta3` is the ONLY declared constant. Where it may stand is ruled by THREE tables, each read in one place:
//!
//! * the KEY rule ([`KEY_ADMISSIONS`], [`admitted_in_key`]) for RAW engine keys, by the scheme of the key form, the
//!   ghost number and the VALIDATED loop count `L` of the graph or element, and the coordinate `(r, k)`;
//! * the CLASS rule ([`ClassAdmission`]) for class data and readouts, by the perturbative order `l`;
//! * the STORE rule ([`STORE_ADMISSIONS`], [`admitted_in_store`]) for stored functionals, by role, bookkeeping, loop
//!   order and store key.
//!
//! Order and loops stay apart: raw admission reads loops only, the order appears in the CLASS and STORE rules only.
//! There is no explained-flag path: a raised engine flag stays refused.
//!
//! * **In a key** (an engine record's text): Symbolica's built-in function
//!   `zeta` ([`symbolica::transcendental::zeta`]) applied to exactly one integer
//!   argument, the declared one, matched as that symbol (namespace included),
//!   never by its stripped name ([`of_key_function`]).
//! * **In a store** (a stored functional) and in the port's translated keys: the
//!   scalar symbol [`Declared::store_symbol`], a LINEAR factor; a value is split
//!   into channels ([`split_linear`]): [`RATIONAL`] (the part without a
//!   constant) and one channel per constant, named [`Declared::name`].
//! * **In the model file**: an internal real parameter named
//!   [`Declared::name`] without an expression (its float for a numerical use
//!   only), written by that name in the expressions, its exact value in the
//!   extension block `extensions.hepkit_renorm.constants`
//!   ([`Declared::model_entry`]). Every reader of a written model reads that
//!   block through ONE validation, [`model_constants`].
//!
//! Even zeta values are not declared: Symbolica normalises `zeta(2 n)` to a
//! rational multiple of `pi^(2 n)` when the atom is built, so no key can carry
//! `zeta(4)`; it carries `pi^4`, and a `pi` left after the loop factor is
//! refused by the reader.
//!
//! # Kind `odd_zeta`
//!
//! A Riemann zeta value at an odd integer `n >= 3`, treated as an INDEPENDENT
//! transcendental: never evaluated to a number (not in a prime field, not as a
//! float: [`crate::fingerprint::Fingerprinter`] refuses its store symbol), carried
//! as a channel of its own. `{1, zeta(3)}` is linearly independent over the
//! Gaussian rationals (zeta(3) is irrational, Apery), so at order 3, where
//! `zeta3` is the only declared constant, a value is zero if and only if every
//! channel is zero. [`Declared::irrational`] records the proof; a constant
//! without one (none is declared now) would make a channel-wise non-zero
//! unproven ([`verdict`]).
//!
//! # Orders
//!
//! A declared constant is admitted from its first loop order on
//! ([`Declared::first_order`], [`admitted`]); in data of a lower order it is
//! refused by name ([`ConstantError::NotAdmitted`]), as every undeclared
//! constant is ([`ConstantError::Undeclared`]).

use std::collections::{BTreeMap, BTreeSet};

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    symbol,
};
use thiserror::Error;

/// The name of the channel without a constant (the rational channel of the
/// readouts, [`crate::readout::RATIONAL`]).
pub const RATIONAL: &str = "1";

/// The namespace of the store symbols.
pub const STORE_NAMESPACE: &str = "feynkit_renorm";

/// The kind of a declared constant.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ConstantKind {
    /// A Riemann zeta value at an odd integer `n >= 3`: an independent
    /// transcendental (module documentation).
    OddZeta,
}

impl ConstantKind {
    /// The kind's spelling in records, stores and refusals.
    pub fn as_str(self) -> &'static str {
        match self {
            ConstantKind::OddZeta => "odd_zeta",
        }
    }
}

impl std::fmt::Display for ConstantKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// One declared constant (module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Declared {
    /// The channel name (readouts, fits, store channels) and the model file's
    /// parameter name.
    pub name: &'static str,
    /// Its kind.
    pub kind: ConstantKind,
    /// The integer argument of Symbolica's `zeta` in a key.
    pub argument: i64,
    /// The first loop order at which it is admitted.
    pub first_order: u32,
    /// Its value as a decimal text (17 significant digits), for a numerical use of a written model only (the model
    /// file's parameter); never read by a decision of this crate.
    pub value: &'static str,
    /// Whether it is PROVEN irrational (independent of 1 over the rationals): zeta(3) by Apery. Read by
    /// [`nonzero_proven`] only.
    pub irrational: bool,
}

/// THE table of declared exact constants (module documentation).
pub const DECLARED: [Declared; 1] = [Declared {
    name: "zeta3",
    kind: ConstantKind::OddZeta,
    argument: 3,
    first_order: 3,
    value: "1.2020569031595943",
    irrational: true,
}];

/// Refusals of a constant, each naming it.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ConstantError {
    /// A constant that is not in [`DECLARED`] (its text).
    #[error("the constant {0} is not declared (feynkit_renorm::constants::DECLARED)")]
    Undeclared(String),
    /// A declared constant in data of an order below its first order.
    #[error(
        "the constant {name} ({kind}) is admitted from loop order {first_order}; the data are of order {order}"
    )]
    NotAdmitted {
        /// The channel name.
        name: &'static str,
        /// Its kind.
        kind: ConstantKind,
        /// Its first order.
        first_order: u32,
        /// The order of the data.
        order: u32,
    },
    /// A value that is not linear in the declared constants (a power, a
    /// product of two, a constant inside a function), with its term.
    #[error("not linear in the declared constants: {0}")]
    NotLinear(String),
    /// A key text that does not parse.
    #[error("a key that does not parse: {0}")]
    Unreadable(String),
    /// Several channels of a value are non-zero and their independence over the rationals is not proven
    /// ([`nonzero_proven`]): the value is not decided.
    #[error(
        "the channels {0:?} are non-zero and their independence over the rationals is not proven: the value is not decided (refused)"
    )]
    IndependenceUnproven(Vec<String>),
    /// A conjugated declared constant in a stored value: every declared constant is real, so a producer writes it
    /// without `conj` ([`real_constants`]); a store never carries `conj` of one.
    #[error("{0}: a conjugated declared constant in a stored value (the constants are real; refused)")]
    Conjugated(String),
    /// A written model file whose declared constants are not as declared ([`model_constants`]), with the reason
    /// naming the constant or the entry.
    #[error("the model file's declared constants: {0} (refused)")]
    ModelFile(String),
    /// A bare scalar of the store namespace that is neither a declared constant's store symbol nor a listed store
    /// scalar ([`store_scalars`]), by name: never read as a rational coefficient.
    #[error(
        "the scalar {0} of the store namespace is neither a declared constant nor a store scalar (feynkit_renorm::constants::store_scalars; refused)"
    )]
    UnknownStoreScalar(String),
    /// A declared constant in a RAW engine key that the KEY rule ([`KEY_ADMISSIONS`]) does not admit for the scheme,
    /// the ghost number, the validated loop count and the coordinate.
    #[error(
        "the constant {name} at the engine key (r, k) = ({r}, {k}) of a {scheme} record, ghost number {ghost}, L = {loops} (feynkit_renorm::constants::KEY_ADMISSIONS; refused)"
    )]
    NotAdmittedAtKey {
        /// The channel name.
        name: String,
        /// The scheme of the key form.
        scheme: Scheme,
        /// The ghost number.
        ghost: Ghost,
        /// The validated loop count of the graph or element.
        loops: u32,
        /// The power of the tag.
        r: u32,
        /// The pole order.
        k: u32,
    },
    /// A declared constant in a CLASS key that the CLASS rule ([`ClassAdmission`]) does not admit.
    #[error(
        "the constant {name} at the class key (r, k) = ({r}, {k}) of a {scheme} class of order {order}, ghost number {ghost} (feynkit_renorm::constants::ClassAdmission; refused)"
    )]
    NotAdmittedAtClassKey {
        /// The channel name.
        name: String,
        /// The perturbative order.
        order: u32,
        /// The scheme of the class data.
        scheme: Scheme,
        /// The ghost number of the class.
        ghost: Ghost,
        /// The power of the tag.
        r: i32,
        /// The pole order.
        k: i32,
    },
    /// A declared constant in a STORE key that the STORE rule ([`STORE_ADMISSIONS`]) does not admit.
    #[error(
        "the constant {name} in the store entry {entry} (role {role}, loop order {loop_order}) at the store key {key:?} (feynkit_renorm::constants::STORE_ADMISSIONS; refused)"
    )]
    NotAdmittedInStoreKey {
        /// The channel name.
        name: String,
        /// The entry's name.
        entry: String,
        /// The entry's role (its spelling).
        role: &'static str,
        /// The entry's loop order.
        loop_order: u32,
        /// The store key `(r, e)`.
        key: crate::store::LaurentKey,
    },
    /// A floating-point coefficient in a stored or translated value (every value of this crate is exact).
    #[error("{0}: an inexact (floating-point) coefficient (refused)")]
    InexactCoefficient(String),
    /// A constant of a foreign vocabulary in a stored or translated value: a `vakint` symbol, Symbolica's `zeta` or
    /// `polylog`, its built-in `euler_gamma`, `EulerGamma` or `RustRedConstant` ([`check_native`]).
    #[error("{0}: a foreign constant in a stored or translated value (refused)")]
    ForeignConstant(String),
    /// The CLASS rule at an order for which no rule is stated (four loops and above need their own rule).
    #[error(
        "no admission of declared constants is stated at order {0} (feynkit_renorm::constants::ClassAdmission; refused)"
    )]
    NotStated(u32),
    /// A declared constant read before its reader exists(a class record that states no scheme).
    #[error("{0} (refused)")]
    ReadingOwed(String),
}

/// The written form of the keys a rule reads (the engine's key form; a store's value form).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Scheme {
    /// The tagged forms (`bmhv_blocks/2`, `bmhv_canonical/1`, the conventional scheme): keys `(r, k)` of
    /// `eta^r eps^-k`.
    Tagged,
    /// The direct form (`bmhv_direct/1`, options A and C): keys `(0, k)`, the ghost-one constant at `(0, 0)`.
    Direct,
}

impl Scheme {
    /// The spelling in refusals and reports.
    pub fn as_str(self) -> &'static str {
        match self {
            Scheme::Tagged => "tagged",
            Scheme::Direct => "direct",
        }
    }

    /// The scheme of an engine key form: `bmhv_direct/1` is direct; `bmhv_blocks/2`, `bmhv_canonical/1` and `raw`
    /// are tagged; any other text is no scheme.
    pub fn of_key_form(key_form: &str) -> Option<Self> {
        match key_form {
            "bmhv_direct/1" => Some(Scheme::Direct),
            "bmhv_blocks/2" | "bmhv_canonical/1" | "raw" => Some(Scheme::Tagged),
            _ => None,
        }
    }
}

impl std::fmt::Display for Scheme {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// The ghost number of a graph, an element or a class (one breaking vertex at most).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Ghost {
    /// No breaking vertex.
    Zero,
    /// One breaking vertex.
    One,
}

impl Ghost {
    /// The ghost number as an integer.
    pub fn number(self) -> u8 {
        match self {
            Ghost::Zero => 0,
            Ghost::One => 1,
        }
    }

    /// The ghost of an integer ghost number: 0 or 1, anything else is none.
    pub fn of_number(n: u64) -> Option<Self> {
        match n {
            0 => Some(Ghost::Zero),
            1 => Some(Ghost::One),
            _ => None,
        }
    }
}

impl std::fmt::Display for Ghost {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.number())
    }
}

/// One admission of a declared constant in a RAW engine key (the KEY rule).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KeyAdmission {
    /// The declared constant ([`Declared::name`]).
    pub name: &'static str,
    /// The scheme of the key form.
    pub scheme: Scheme,
    /// The ghost number of the graph or element.
    pub ghost: Ghost,
    /// The VALIDATED loop count of the graph or element.
    pub loops: u32,
    /// The power of the tag.
    pub r: u32,
    /// The pole order.
    pub k: u32,
    /// Why it is admitted.
    pub ground: &'static str,
}

/// THE KEY rule: `zeta3`, linearly, only at a graph or element of validated `L = 3`, and only at these four
/// coordinates. Nothing else is admitted: any other `L`, `r`, `k`, ghost number or scheme; no context; any other
/// constant. Row 4 (direct ghost one `(0, 0)`) is an open question: if it is not to be admitted, delete that one
/// row.
pub const KEY_ADMISSIONS: [KeyAdmission; 4] = [
    KeyAdmission {
        name: "zeta3",
        scheme: Scheme::Tagged,
        ghost: Ghost::Zero,
        loops: 3,
        r: 0,
        k: 1,
        ground: "the simple pole",
    },
    KeyAdmission {
        name: "zeta3",
        scheme: Scheme::Tagged,
        ghost: Ghost::One,
        loops: 3,
        r: 1,
        k: 1,
        ground: "the simple pole of the eta^1 series",
    },
    KeyAdmission {
        name: "zeta3",
        scheme: Scheme::Direct,
        ghost: Ghost::Zero,
        loops: 3,
        r: 0,
        k: 1,
        ground: "a ghost-0 direct key is the tagged key (0, k): the simple pole",
    },
    KeyAdmission {
        name: "zeta3",
        scheme: Scheme::Direct,
        ghost: Ghost::One,
        loops: 3,
        r: 0,
        k: 0,
        ground: "the image of the tagged (1, 1); whether it stays admitted is an open question",
    },
];

/// THE raw rule: the declared constants admitted at the key `(r, k)` of a graph or element of VALIDATED loop count
/// `loops`, in the scheme `scheme`, of ghost number `ghost` ([`KEY_ADMISSIONS`]).
pub fn admitted_in_key(scheme: Scheme, ghost: Ghost, loops: u32, r: u32, k: u32) -> BTreeSet<&'static Declared> {
    KEY_ADMISSIONS
        .iter()
        .filter(|a| a.scheme == scheme && a.ghost == ghost && a.loops == loops && a.r == r && a.k == k)
        .filter_map(|a| by_name(a.name))
        .collect()
}

/// [`ConstantError::NotAdmittedAtKey`] unless every declared constant of the key value `value` (key spelling) is
/// admitted at `(scheme, ghost, loops, r, k)` ([`admitted_in_key`]); an undeclared zeta value is refused by name.
///
/// # Errors
///
/// [`ConstantError::Undeclared`], [`ConstantError::NotAdmittedAtKey`].
pub fn check_key(
    value: &Atom,
    scheme: Scheme,
    ghost: Ghost,
    loops: u32,
    (r, k): (u32, u32),
) -> Result<BTreeSet<&'static Declared>, ConstantError> {
    let found = in_key(value)?;
    let admitted = admitted_in_key(scheme, ghost, loops, r, k);
    for d in &found {
        if !admitted.contains(d) {
            return Err(ConstantError::NotAdmittedAtKey {
                name: d.name.to_owned(),
                scheme,
                ghost,
                loops,
                r,
                k,
            });
        }
    }
    Ok(found)
}

/// The CLASS rule: the order of the class data, kept apart from any loop count.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ClassAdmission {
    /// The perturbative order `l`.
    pub order: u32,
    /// The scheme of the class data.
    pub scheme: Scheme,
    /// The ghost number of the class.
    pub ghost: Ghost,
}

impl ClassAdmission {
    /// Whether the channel `name` is admitted at the class key `(r, k)`: `zeta3` iff `order == 3` and
    /// [`KEY_ADMISSIONS`] has `(scheme, ghost, 3, r, k)`. `Ok(false)` for an undeclared or non-admitted name or key
    /// (a negative coordinate included).
    ///
    /// # Errors
    ///
    /// [`ConstantError::NotStated`] at order 4 and above (four loops need their own rule).
    pub fn admits(&self, name: &str, r: i32, k: i32) -> Result<bool, ConstantError> {
        if self.order >= 4 {
            return Err(ConstantError::NotStated(self.order));
        }
        let Some(d) = by_name(name) else {
            return Ok(false);
        };
        if self.order != 3 {
            return Ok(false);
        }
        let (Ok(r), Ok(k)) = (u32::try_from(r), u32::try_from(k)) else {
            return Ok(false);
        };
        Ok(admitted_in_key(self.scheme, self.ghost, 3, r, k).contains(d))
    }

    /// [`ConstantError::NotAdmittedAtClassKey`] unless [`Self::admits`] holds.
    ///
    /// # Errors
    ///
    /// [`ConstantError::NotStated`], [`ConstantError::NotAdmittedAtClassKey`].
    pub fn admit(&self, name: &str, r: i32, k: i32) -> Result<(), ConstantError> {
        if self.admits(name, r, k)? {
            Ok(())
        } else {
            Err(ConstantError::NotAdmittedAtClassKey {
                name: name.to_owned(),
                order: self.order,
                scheme: self.scheme,
                ghost: self.ghost,
                r,
                k,
            })
        }
    }
}

/// One admission of a declared constant in a stored functional (the STORE rule).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StoreAdmission {
    /// The declared constant ([`Declared::name`]).
    pub name: &'static str,
    /// The entry's role.
    pub role: crate::store::Role,
    /// The entry's bookkeeping.
    pub bookkeeping: crate::store::Bookkeeping,
    /// The entry's loop order.
    pub loop_order: u32,
    /// The store key `(r, e)` (the coefficient of `eta^r eps^e`).
    pub key: crate::store::LaurentKey,
}

/// THE STORE rule: `zeta3` in `ct_singular` at `(0, -1)` and in `ct_finite` at `(0, 0)`, both of loop order 3 and
/// bookkeeping `Common`. Nothing else: `(0, -2)`, `(0, -3)`, `breaking` (every `a<j>`, `bd_*`), `tree`, bookkeeping
/// A or B, any `eps^n` slot with `n >= 1`, any loop order other than 3.
pub const STORE_ADMISSIONS: [StoreAdmission; 2] = [
    StoreAdmission {
        name: "zeta3",
        role: crate::store::Role::CtSingular,
        bookkeeping: crate::store::Bookkeeping::Common,
        loop_order: 3,
        key: (0, -1),
    },
    StoreAdmission {
        name: "zeta3",
        role: crate::store::Role::CtFinite,
        bookkeeping: crate::store::Bookkeeping::Common,
        loop_order: 3,
        key: (0, 0),
    },
];

/// The declared constants admitted in a stored functional of `role`, `bookkeeping` and `loop_order` at the store key
/// `key` ([`STORE_ADMISSIONS`]).
pub fn admitted_in_store(
    role: crate::store::Role,
    bookkeeping: crate::store::Bookkeeping,
    loop_order: u32,
    key: crate::store::LaurentKey,
) -> BTreeSet<&'static Declared> {
    STORE_ADMISSIONS
        .iter()
        .filter(|a| a.role == role && a.bookkeeping == bookkeeping && a.loop_order == loop_order && a.key == key)
        .filter_map(|a| by_name(a.name))
        .collect()
}

/// THE native-coefficient check of a stored or translated value (blocker 3), on ONE pass over the atom: a
/// floating-point coefficient ([`ConstantError::InexactCoefficient`]); a symbol of the namespace `vakint`,
/// Symbolica's `zeta` or `polylog` head or its built-in `euler_gamma` (by identity: Vakint converts its `EulerGamma`
/// to it), or a symbol whose stripped name is exactly `EulerGamma` or `RustRedConstant`
/// ([`ConstantError::ForeignConstant`]); an unknown bare scalar of the store namespace
/// ([`ConstantError::UnknownStoreScalar`]). It never reads a model parameter as a constant: a parameter merely named
/// `zeta3` in a model namespace is a parameter. `what` names the value in the refusal.
///
/// # Errors
///
/// [`ConstantError::InexactCoefficient`], [`ConstantError::ForeignConstant`], [`ConstantError::UnknownStoreScalar`].
pub fn check_native(value: &Atom, what: &str) -> Result<(), ConstantError> {
    let mut bad: Option<ConstantError> = None;
    let foreign = |s: Symbol| {
        s.get_namespace() == "vakint"
            || s == symbolica::transcendental::zeta()
            || s == symbolica::transcendental::polylog()
            || s == symbolica::transcendental::euler_gamma()
            || matches!(s.get_stripped_name(), "EulerGamma" | "RustRedConstant")
    };
    value.visitor(&mut |view| {
        if bad.is_some() {
            return false;
        }
        match view {
            AtomView::Num(n) => {
                if matches!(n.get_coeff_view(), symbolica::coefficient::CoefficientView::Float(..)) {
                    bad = Some(ConstantError::InexactCoefficient(format!(
                        "{what}: {}",
                        view.to_canonical_string()
                    )));
                }
            }
            AtomView::Var(v) => {
                let s = v.get_symbol();
                if foreign(s) {
                    bad = Some(ConstantError::ForeignConstant(format!("{what}: {}", s.get_name())));
                } else if unknown_store_scalar(s) {
                    bad = Some(ConstantError::UnknownStoreScalar(s.get_name().to_owned()));
                }
            }
            AtomView::Fun(f) => {
                let s = f.get_symbol();
                if foreign(s) {
                    bad = Some(ConstantError::ForeignConstant(format!(
                        "{what}: {}",
                        view.to_canonical_string()
                    )));
                }
            }
            _ => {}
        }
        true
    });
    match bad {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

impl Declared {
    /// The constant as it stands in a key: Symbolica's `zeta` at the argument.
    pub fn key_atom(&self) -> Atom {
        symbolica::transcendental::zeta().call(self.argument)
    }

    /// The constant's store symbol `feynkit_renorm::<name>` (a scalar, linear
    /// factor of a stored functional and of the port's translated keys).
    pub fn store_symbol(&self) -> Symbol {
        symbol!(format!("{STORE_NAMESPACE}::{}", self.name))
    }

    /// Whether the constant can occur in data of `order` (its first order or above): the MINIMUM-ORDER ENUMERATION
    /// ([`admitted`], [`crate::orders::channels`]). It grants no permission to read the constant's channel: that is
    /// [`Self::admit`], stated only up to [`LAST_STATED_ORDER`].
    pub fn admitted_at(&self, order: u32) -> bool {
        order >= self.first_order
    }

    /// The permission to READ (consume) the constant's channel in data of `order`: [`ConstantError::NotStated`] above
    /// [`LAST_STATED_ORDER`] (four loops need their own rule, as [`ClassAdmission::admits`]; rational data stay read),
    /// [`ConstantError::NotAdmitted`] below the first order.
    ///
    /// # Errors
    ///
    /// [`ConstantError::NotStated`], [`ConstantError::NotAdmitted`].
    pub fn admit(&self, order: u32) -> Result<(), ConstantError> {
        if order > LAST_STATED_ORDER {
            return Err(ConstantError::NotStated(order));
        }
        if self.admitted_at(order) {
            Ok(())
        } else {
            Err(ConstantError::NotAdmitted {
                name: self.name,
                kind: self.kind,
                first_order: self.first_order,
                order,
            })
        }
    }

    /// The constant's entry for a record, store header or report:
    /// `{"name": .., "kind": .., "first_order": ..}`.
    pub fn json(&self) -> serde_json::Value {
        serde_json::json!({"name": self.name, "kind": self.kind.as_str(), "first_order": self.first_order})
    }

    /// The constant's entry in a written model's `extensions.hepkit_renorm.constants`: name, kind, first order,
    /// exact value (the key spelling), store symbol.
    pub fn model_entry(&self) -> serde_json::Value {
        serde_json::json!({"name": self.name, "kind": self.kind.as_str(), "first_order": self.first_order,
            "exact": self.key_atom().to_canonical_string(), "store_symbol": self.store_symbol().get_name()})
    }
}

/// THE validation of the declared constants of a written model file (`doc`, FeynKit format 2), called by every
/// reader of a written model: [`crate::forest_keys::ForestCouplings::from_model_json`], [`crate::model_values`]
/// (`compare`, `compare_keys`, `compare_with_vertices`), [`crate::model_equivalence`] and the read-back G1 of
/// `feynkit-multiplet-writer`. `extensions.hepkit_renorm.constants`, when present, is an array whose every entry EQUALS
/// its declaration ([`Declared::model_entry`]; an undeclared name, a changed `exact`, `kind`, `first_order` or
/// `store_symbol` is refused), none listed twice; every listed constant is EXACTLY ONE parameter of the file, internal,
/// real, without an expression; and an internal real parameter without an expression named as a declared constant is
/// listed (a missing declaration is refused). Returns the listed constants: in the file's expressions their names
/// stand for the constants (their channels); a parameter of another shape that merely has such a name (an external
/// `zeta3` of a file that lists none) is an ordinary parameter.
///
/// # Errors
///
/// [`ConstantError::ModelFile`] naming the constant or the entry.
pub fn model_constants(doc: &serde_json::Value) -> Result<BTreeSet<&'static Declared>, ConstantError> {
    let refuse = |why: String| -> Result<BTreeSet<&'static Declared>, ConstantError> {
        Err(ConstantError::ModelFile(why))
    };
    let listed: &[serde_json::Value] = match &doc["extensions"]["hepkit_renorm"]["constants"] {
        serde_json::Value::Null => &[],
        serde_json::Value::Array(v) => v.as_slice(),
        other => return refuse(format!("extensions.hepkit_renorm.constants is not an array: {other}")),
    };
    let mut out = BTreeSet::new();
    for c in listed {
        let Some(d) = c["name"].as_str().and_then(by_name) else {
            return refuse(format!("the listed constant {c} is not declared (feynkit_renorm::constants::DECLARED)"));
        };
        let want = d.model_entry();
        if *c != want {
            return refuse(format!("the constant {c} differs from its declaration {want}"));
        }
        if !out.insert(d) {
            return refuse(format!("the constant {} is listed twice", d.name));
        }
    }
    let params: &[serde_json::Value] = doc["parameters"].as_array().map(Vec::as_slice).unwrap_or_default();
    let shaped = |p: &serde_json::Value| {
        p["nature"] == "internal" && p["parameter_type"] == "real" && p["expression"].is_null()
    };
    for d in &out {
        let same: Vec<&serde_json::Value> = params.iter().filter(|p| p["name"] == d.name).collect();
        if same.len() != 1 || !shaped(same[0]) {
            return refuse(format!(
                "the constant {} is listed but is not exactly one internal real parameter without an expression ({} parameter(s) of that name)",
                d.name,
                same.len()
            ));
        }
    }
    for p in params {
        if let Some(d) = p["name"].as_str().and_then(by_name)
            && shaped(p)
            && !out.contains(d)
        {
            return refuse(format!(
                "the parameter {} (internal, real, without an expression) is named as a declared constant and extensions.hepkit_renorm.constants does not list it (a missing declaration)",
                d.name
            ));
        }
    }
    Ok(out)
}

/// The declared constant of channel name `name`.
pub fn by_name(name: &str) -> Option<&'static Declared> {
    DECLARED.iter().find(|d| d.name == name)
}

static STORE_SYMBOLS: std::sync::LazyLock<Vec<(Symbol, &'static Declared)>> =
    std::sync::LazyLock::new(|| DECLARED.iter().map(|d| (d.store_symbol(), d)).collect());

/// The declared constant whose store symbol is `symbol`.
pub fn of_store_symbol(symbol: Symbol) -> Option<&'static Declared> {
    STORE_SYMBOLS
        .iter()
        .find(|(s, _)| *s == symbol)
        .map(|(_, d)| *d)
}

/// Whether `symbol` is Symbolica's `zeta` (the head of every zeta value in a
/// key, declared or not).
pub fn is_zeta_head(symbol: Symbol) -> bool {
    symbol == symbolica::transcendental::zeta()
}

/// The declared constant a key factor is: `Ok(None)` if `view` is not a call
/// of Symbolica's `zeta`; `Ok(Some(..))` for a declared value;
/// [`ConstantError::Undeclared`] for any other argument (`zeta(7)`, `zeta(x)`,
/// two arguments).
///
/// # Errors
///
/// [`ConstantError::Undeclared`].
pub fn of_key_function(view: AtomView<'_>) -> Result<Option<&'static Declared>, ConstantError> {
    let AtomView::Fun(f) = view else {
        return Ok(None);
    };
    if !is_zeta_head(f.get_symbol()) {
        return Ok(None);
    }
    let args: Vec<AtomView> = f.iter().collect();
    let [arg] = args.as_slice() else {
        return Err(ConstantError::Undeclared(view.to_canonical_string()));
    };
    let found = DECLARED
        .iter()
        .find(|d| arg.to_owned() == Atom::num(d.argument));
    found
        .map(Some)
        .ok_or_else(|| ConstantError::Undeclared(view.to_canonical_string()))
}

/// The last order for which the admission of declared constants is stated (four loops and above need their own
/// rule: [`ConstantError::NotStated`] at every order-dependent entry point that would read a constant's channel).
pub const LAST_STATED_ORDER: u32 = 3;

/// The names of the constants that can occur at `order` (channel names; the minimum-order enumeration,
/// [`Declared::admitted_at`]): reading one of them is [`Declared::admit`]'s.
pub fn admitted(order: u32) -> BTreeSet<String> {
    DECLARED
        .iter()
        .filter(|d| d.admitted_at(order))
        .map(|d| d.name.to_owned())
        .collect()
}

/// The declared constants in a key's text form `value` (every call of
/// Symbolica's `zeta` anywhere in it; an undeclared one refused by name).
///
/// # Errors
///
/// [`ConstantError::Undeclared`].
pub fn in_key(value: &Atom) -> Result<BTreeSet<&'static Declared>, ConstantError> {
    let mut found = BTreeSet::new();
    let mut bad: Option<ConstantError> = None;
    value.visitor(&mut |view| {
        if bad.is_some() {
            return false;
        }
        match of_key_function(view) {
            Ok(Some(d)) => {
                found.insert(d);
            }
            Ok(None) => {}
            Err(e) => bad = Some(e),
        }
        true
    });
    match bad {
        Some(e) => Err(e),
        None => Ok(found),
    }
}

/// A key value with every declared constant replaced by its store symbol (the
/// key spelling turned into the store spelling); an undeclared zeta value is
/// refused by name.
///
/// # Errors
///
/// [`ConstantError::Undeclared`].
pub fn key_to_store(value: &Atom) -> Result<Atom, ConstantError> {
    in_key(value)?;
    Ok(value.replace_map(|view, _, out| {
        if let Ok(Some(d)) = of_key_function(view) {
            **out = Atom::var(d.store_symbol());
        }
    }))
}

/// The bare scalars of the store namespace ([`STORE_NAMESPACE`]) a stored value or a translated key may carry besides
/// the declared constants' store symbols: the dimension `d` ([`crate::functional::heads`]) and the evanescent tag `eta`
/// ([`crate::store::evanescent_tag`]). The heads of the vocabulary are functions, not scalars; model parameters live in
/// their own namespaces. Every other bare `feynkit_renorm::` scalar is unknown ([`unknown_store_scalar`]).
pub fn store_scalars() -> [Symbol; 2] {
    [crate::functional::heads().d, crate::store::evanescent_tag()]
}

/// Whether `symbol` is a bare scalar of the store namespace that is neither a declared constant's store symbol nor a
/// listed store scalar ([`store_scalars`]): THE test of admission of a store scalar, read by [`check_stored`] (a
/// store entry on admission) and [`split_linear`] (every channel split).
pub fn unknown_store_scalar(symbol: Symbol) -> bool {
    symbol.get_namespace() == STORE_NAMESPACE
        && of_store_symbol(symbol).is_none()
        && !store_scalars().contains(&symbol)
}

/// The declared constants (store symbols) in `value`.
pub fn in_store(value: &Atom) -> BTreeSet<&'static Declared> {
    STORE_SYMBOLS
        .iter()
        .filter(|(s, _)| value.contains_symbol(*s))
        .map(|(_, d)| *d)
        .collect()
}

/// `value` split linearly into channels: [`RATIONAL`] -> the part without a
/// constant, `name` -> the coefficient of the store symbol of `name`. Channels
/// that are zero are left out. A term with a power of a store symbol, two of
/// them, or one inside a function is refused ([`ConstantError::NotLinear`]);
/// a call of Symbolica's `zeta` (the key spelling, not translated) is refused
/// as undeclared or as untranslated.
///
/// # Errors
///
/// [`ConstantError::NotLinear`], [`ConstantError::Undeclared`].
pub fn split_linear(value: &Atom) -> Result<BTreeMap<String, Atom>, ConstantError> {
    let real = real_constants(value);
    let value = &real;
    let mut zeta_call: Option<String> = None;
    let mut unknown: Option<String> = None;
    value.visitor(&mut |view| {
        if let AtomView::Fun(f) = view
            && is_zeta_head(f.get_symbol())
        {
            zeta_call.get_or_insert_with(|| view.to_canonical_string());
        }
        if let AtomView::Var(v) = view
            && unknown_store_scalar(v.get_symbol())
        {
            unknown.get_or_insert_with(|| v.get_symbol().get_name().to_owned());
        }
        true
    });
    if let Some(t) = zeta_call {
        return Err(ConstantError::NotLinear(format!(
            "{t} in the key spelling where the store spelling is required"
        )));
    }
    // an unknown scalar of the store namespace is refused by name, never put in the rational channel
    if let Some(name) = unknown {
        return Err(ConstantError::UnknownStoreScalar(name));
    }
    let present = in_store(value);
    let mut out: BTreeMap<String, Atom> = BTreeMap::new();
    if present.is_empty() {
        if !value.is_zero() {
            out.insert(RATIONAL.to_owned(), value.clone());
        }
        return Ok(out);
    }
    let expanded = value.expand();
    let terms: Vec<AtomView> = match expanded.as_view() {
        AtomView::Add(a) => a.iter().collect(),
        other => vec![other],
    };
    for term in terms {
        let factors: Vec<AtomView> = match term {
            AtomView::Mul(m) => m.iter().collect(),
            other => vec![other],
        };
        let mut channel: Option<&'static Declared> = None;
        let mut rest = Atom::num(1);
        for f in factors {
            if let AtomView::Var(v) = f
                && let Some(d) = of_store_symbol(v.get_symbol())
            {
                if channel.is_some() {
                    return Err(ConstantError::NotLinear(term.to_canonical_string()));
                }
                channel = Some(d);
                continue;
            }
            if present.iter().any(|d| f.contains_symbol(d.store_symbol())) {
                return Err(ConstantError::NotLinear(term.to_canonical_string()));
            }
            rest *= f.to_owned();
        }
        let name = channel.map_or(RATIONAL, |d| d.name);
        let slot = out.entry(name.to_owned()).or_insert(Atom::Zero);
        *slot = &*slot + &rest;
    }
    Ok(out
        .into_iter()
        .map(|(k, v)| (k, v.expand()))
        .filter(|(_, v)| !v.is_zero())
        .collect())
}

/// `value` with `conj(c)` replaced by `c` for every declared constant `c` (each is real: a conjugation, as the
/// writer's hermiticity check makes it, leaves it unchanged).
pub fn real_constants(value: &Atom) -> Atom {
    if in_store(value).is_empty() {
        return value.clone();
    }
    value.replace_map(|view, _, out| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == Symbol::CONJ
            && f.get_nargs() == 1
            && let Some(AtomView::Var(v)) = f.iter().next()
            && of_store_symbol(v.get_symbol()).is_some()
        {
            **out = Atom::var(v.get_symbol());
        }
    })
}

/// Whether a value whose NON-ZERO channels are `nonzero` (channel names: [`RATIONAL`] or a declared constant) is
/// PROVEN non-zero. A zero in every channel always proves zero (the caller's side); here: one non-zero channel is a
/// proof of non-zero (a declared constant is a non-zero real number); two are a proof only for the rational channel
/// beside ONE constant proven irrational ([`Declared::irrational`]: `{1, zeta(3)}`, Apery; the coefficients are
/// Gaussian rationals, compared coefficient by coefficient in the independent model variables); every other
/// combination (zeta(5) beside another channel, two constants) is unproven. A name that is neither [`RATIONAL`] nor
/// a declared constant proves nothing.
pub fn nonzero_proven<'a>(nonzero: impl IntoIterator<Item = &'a str>) -> bool {
    let names: BTreeSet<&str> = nonzero.into_iter().collect();
    if names.iter().any(|n| *n != RATIONAL && by_name(n).is_none()) {
        return false;
    }
    if names.len() <= 1 {
        return true;
    }
    let constants: Vec<Option<&'static Declared>> = names
        .iter()
        .filter(|n| **n != RATIONAL)
        .map(|n| by_name(n))
        .collect();
    names.len() == 2
        && names.contains(RATIONAL)
        && matches!(constants.as_slice(), [Some(d)] if d.irrational)
}

/// THE support test: the verdict of the zero decisions of the channels of one value, `Ok(true)` when every channel is
/// zero, `Ok(false)` when the non-zero channels prove non-zero ([`nonzero_proven`]), else
/// [`ConstantError::IndependenceUnproven`]. Every channel name is validated first: a name that is neither
/// [`RATIONAL`] nor a declared constant is refused by name, zero or not. Every consumer that combines channels into a
/// statement about the whole value (zero, non-zero, distinct, not b-exact) reads it, directly or through
/// [`verdicts_by`]: the functional zero test (`orders`), the writer's coupling forms (`writer`), the key-zero test
/// (`forest_keys::key_zero_verdict`, `mu_ladder::order_l::channel_row_verdict`), the C9 decision (`forest_keys`, per
/// parameter monomial), the restoring solve (`order_loop::restoring_solve`), the class-record comparison
/// (`forest_keys::class_records`) and the written-model comparison (`model_values`).
///
/// # Errors
///
/// [`ConstantError::Undeclared`], [`ConstantError::IndependenceUnproven`].
pub fn verdict<'a>(channels: impl IntoIterator<Item = (&'a str, bool)>) -> Result<bool, ConstantError> {
    let mut nonzero: Vec<&str> = Vec::new();
    for (name, zero) in channels {
        if name != RATIONAL && by_name(name).is_none() {
            return Err(ConstantError::Undeclared(name.to_owned()));
        }
        if !zero {
            nonzero.push(name);
        }
    }
    if nonzero.is_empty() {
        return Ok(true);
    }
    if nonzero_proven(nonzero.iter().copied()) {
        Ok(false)
    } else {
        Err(ConstantError::IndependenceUnproven(
            nonzero.iter().map(|n| (*n).to_owned()).collect(),
        ))
    }
}

/// [`verdict`] per group: `decided` holds `(group, channel, zero)` of every channel of every group (a group is one
/// value, e.g. the coefficient of one parameter monomial); the result holds each group's verdict.
pub fn verdicts_by<'a, G: Ord>(
    decided: impl IntoIterator<Item = (G, &'a str, bool)>,
) -> BTreeMap<G, Result<bool, ConstantError>> {
    let mut groups: BTreeMap<G, Vec<(&'a str, bool)>> = BTreeMap::new();
    for (g, name, zero) in decided {
        groups.entry(g).or_default().push((name, zero));
    }
    groups.into_iter().map(|(g, v)| (g, verdict(v))).collect()
}

/// The channels of `value` admitted at `order` ([`split_linear`], then every
/// constant channel admitted at `order`, else refused by name).
///
/// # Errors
///
/// As [`split_linear`]; [`ConstantError::NotAdmitted`].
pub fn channels_at(value: &Atom, order: u32) -> Result<BTreeMap<String, Atom>, ConstantError> {
    let out = split_linear(value)?;
    for name in out.keys() {
        if name != RATIONAL {
            by_name(name)
                .ok_or_else(|| ConstantError::Undeclared(name.clone()))?
                .admit(order)?;
        }
    }
    Ok(out)
}

/// The check of a stored value of loop order `order` (a store entry's
/// coefficient): no call of Symbolica's `zeta` (the key spelling has no place
/// in a store), no unknown bare scalar of the store namespace
/// ([`unknown_store_scalar`]), no `conj` of a declared constant (each is real),
/// every declared constant linear and admitted at `order`. Cheap on a value
/// without a constant (one pass, nothing copied).
///
/// # Errors
///
/// As [`channels_at`].
pub fn check_stored(value: &Atom, order: u32) -> Result<(), ConstantError> {
    let mut zeta_call: Option<String> = None;
    let mut unknown: Option<String> = None;
    value.visitor(&mut |view| {
        if zeta_call.is_some() || unknown.is_some() {
            return false;
        }
        if let AtomView::Fun(f) = view
            && is_zeta_head(f.get_symbol())
        {
            zeta_call = Some(view.to_canonical_string());
        }
        if let AtomView::Var(v) = view
            && unknown_store_scalar(v.get_symbol())
        {
            unknown = Some(v.get_symbol().get_name().to_owned());
        }
        true
    });
    if let Some(t) = zeta_call {
        return Err(ConstantError::NotLinear(format!(
            "{t} in the key spelling where the store spelling is required"
        )));
    }
    if let Some(name) = unknown {
        return Err(ConstantError::UnknownStoreScalar(name));
    }
    if in_store(value).is_empty() {
        return Ok(());
    }
    let mut conjugated: Option<String> = None;
    value.visitor(&mut |view| {
        if conjugated.is_some() {
            return false;
        }
        if let AtomView::Fun(f) = view
            && f.get_symbol() == Symbol::CONJ
            && f.get_nargs() == 1
            && let Some(AtomView::Var(v)) = f.iter().next()
            && of_store_symbol(v.get_symbol()).is_some()
        {
            conjugated = Some(view.to_canonical_string());
        }
        true
    });
    if let Some(t) = conjugated {
        return Err(ConstantError::Conjugated(t));
    }
    channels_at(value, order).map(|_| ())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_is_odd_zeta_values_with_distinct_spellings() {
        let mut names = BTreeSet::new();
        for d in &DECLARED {
            assert!(names.insert(d.name));
            assert_eq!(d.kind, ConstantKind::OddZeta);
            assert!(d.argument >= 3 && d.argument % 2 == 1);
            // the key spelling is the declared value and is not normalised away
            assert_eq!(of_key_function(d.key_atom().as_view()), Ok(Some(d)));
            assert_eq!(of_store_symbol(d.store_symbol()), Some(d));
            assert_eq!(by_name(d.name), Some(d));
        }
        assert_eq!(admitted(2), BTreeSet::new());
        assert_eq!(admitted(3), BTreeSet::from(["zeta3".to_owned()]));
        assert_eq!(admitted(4), BTreeSet::from(["zeta3".to_owned()]));
        // zeta5 left the table
        assert!(by_name("zeta5").is_none());
        assert_eq!(DECLARED.len(), 1);
    }

    #[test]
    fn non_zero_only_with_proven_independence() {
        assert_eq!(verdict([(RATIONAL, true), ("zeta3", true)]), Ok(true));
        assert_eq!(verdict([(RATIONAL, false), ("zeta3", false)]), Ok(false));
        assert_eq!(verdict([("zeta3", false)]), Ok(false));
        assert_eq!(verdict([(RATIONAL, true), ("zeta3", false)]), Ok(false));
        // zeta5 is not declared, so it is refused by name before any independence question
        assert_eq!(
            verdict([(RATIONAL, false), ("zeta5", false)]),
            Err(ConstantError::Undeclared("zeta5".into()))
        );
    }

    /// The support test validates every channel name (zero or not), and the grouped verdict decides each group
    /// by its own channels.
    #[test]
    fn the_support_test_validates_names_and_decides_per_group() {
        assert_eq!(verdict([("zeta7", false)]), Err(ConstantError::Undeclared("zeta7".into())));
        assert_eq!(
            verdict([(RATIONAL, false), ("pi", true)]),
            Err(ConstantError::Undeclared("pi".into()))
        );
        assert!(!nonzero_proven(["zeta7"]));
        assert!(!nonzero_proven(["zeta5"]));
        assert!(nonzero_proven([RATIONAL, "zeta3"]));
        let by = verdicts_by([
            (1, RATIONAL, false),
            (1, "zeta5", false),
            (2, RATIONAL, true),
            (2, "zeta5", false),
            (3, RATIONAL, true),
            (3, "zeta3", true),
            (4, RATIONAL, false),
            (4, "zeta3", false),
        ]);
        assert_eq!(by[&1], Err(ConstantError::Undeclared("zeta5".into())));
        assert_eq!(by[&2], Err(ConstantError::Undeclared("zeta5".into())));
        assert_eq!(by[&3], Ok(true));
        assert_eq!(by[&4], Ok(false));
    }

    /// THE validation of a written model's declared constants.
    #[test]
    fn the_model_file_declarations_are_validated_in_one_place() {
        let z = by_name("zeta3").unwrap();
        let param = serde_json::json!({"name": "zeta3", "nature": "internal", "parameter_type": "real",
            "expression": null, "value": [1.2020569031595942, 0.0]});
        let doc = |params: serde_json::Value, listed: Option<serde_json::Value>| {
            let mut d = serde_json::json!({"parameters": params, "extensions": {"hepkit_renorm": {}}});
            if let Some(l) = listed {
                d["extensions"]["hepkit_renorm"]["constants"] = l;
            }
            d
        };
        let ok = doc(serde_json::json!([param.clone()]), Some(serde_json::json!([z.model_entry()])));
        assert_eq!(model_constants(&ok), Ok(BTreeSet::from([z])));
        assert_eq!(model_constants(&doc(serde_json::json!([]), None)), Ok(BTreeSet::new()));
        let refused = |d: serde_json::Value, want: &str| {
            let e = model_constants(&d).unwrap_err();
            assert!(matches!(e, ConstantError::ModelFile(_)) && e.to_string().contains(want), "{want}: {e}");
        };
        let mut forged = z.model_entry();
        forged["exact"] = serde_json::json!("symbolica::{}::zeta(5)");
        refused(doc(serde_json::json!([param.clone()]), Some(serde_json::json!([forged]))), "differs from its declaration");
        let mut zeta7 = z.model_entry();
        zeta7["name"] = serde_json::json!("zeta7");
        refused(doc(serde_json::json!([param.clone()]), Some(serde_json::json!([zeta7]))), "is not declared");
        refused(
            doc(serde_json::json!([param.clone()]), Some(serde_json::json!([z.model_entry(), z.model_entry()]))),
            "listed twice",
        );
        refused(doc(serde_json::json!([param.clone()]), Some(serde_json::json!({"zeta3": 1}))), "not an array");
        refused(doc(serde_json::json!([]), Some(serde_json::json!([z.model_entry()]))), "is listed but");
        refused(
            doc(serde_json::json!([param.clone(), param.clone()]), Some(serde_json::json!([z.model_entry()]))),
            "(2 parameter(s) of that name)",
        );
        let mut with_expr = param.clone();
        with_expr["expression"] = serde_json::json!("1");
        refused(doc(serde_json::json!([with_expr]), Some(serde_json::json!([z.model_entry()]))), "is listed but");
        refused(doc(serde_json::json!([param.clone()]), None), "a missing declaration");
        // an external parameter that merely has the name, in a file that lists none: an ordinary parameter
        let external = serde_json::json!({"name": "zeta3", "nature": "external", "parameter_type": "real"});
        assert_eq!(model_constants(&doc(serde_json::json!([external]), None)), Ok(BTreeSet::new()));
    }

    #[test]
    fn even_zeta_values_never_reach_a_key_as_zeta() {
        // Symbolica normalises zeta(4) to pi^4/90 when the atom is built
        let z4 = symbolica::transcendental::zeta().call(4);
        assert!(z4.contains_symbol(Symbol::PI));
        assert_eq!(of_key_function(z4.as_view()), Ok(None));
    }

    #[test]
    fn undeclared_and_prefix_names_are_not_constants() {
        let z7 = symbolica::transcendental::zeta().call(7);
        assert!(matches!(
            of_key_function(z7.as_view()),
            Err(ConstantError::Undeclared(_))
        ));
        // a symbol (or a function of another namespace) whose name starts with zeta
        let other = symbol!("feynkit_renorm_test::zeta").call(3);
        assert_eq!(of_key_function(other.as_view()), Ok(None));
        let var = Atom::var(symbol!("feynkit_renorm_test::zeta3"));
        assert_eq!(in_store(&var), BTreeSet::new());
        assert_eq!(
            split_linear(&var).unwrap(),
            BTreeMap::from([(RATIONAL.to_owned(), var.clone())])
        );
    }

    #[test]
    fn linear_split_and_admission() {
        let z = &DECLARED[0];
        let x = Atom::var(symbol!("feynkit_renorm_test::x"));
        let key = Atom::num(2) * &x + Atom::num(3) * &x * z.key_atom();
        let store = key_to_store(&key).unwrap();
        let ch = split_linear(&store).unwrap();
        assert_eq!(ch[RATIONAL], (Atom::num(2) * &x).expand());
        assert_eq!(ch["zeta3"], (Atom::num(3) * &x).expand());
        assert!(channels_at(&store, 3).is_ok());
        assert_eq!(
            channels_at(&store, 2),
            Err(ConstantError::NotAdmitted {
                name: "zeta3",
                kind: ConstantKind::OddZeta,
                first_order: 3,
                order: 2
            })
        );
        let s = Atom::var(z.store_symbol());
        assert!(matches!(
            split_linear(&(&s * &s)),
            Err(ConstantError::NotLinear(_))
        ));
        assert!(matches!(
            split_linear(&symbol!("feynkit_renorm_test::f").call(s.clone())),
            Err(ConstantError::NotLinear(_))
        ));
        assert!(matches!(
            split_linear(&key),
            Err(ConstantError::NotLinear(_))
        ));
        // a declared constant is real: its conjugate is itself
        let conj = Symbol::CONJ.call(s.clone());
        assert_eq!(
            split_linear(&(&x * &conj)).unwrap(),
            BTreeMap::from([("zeta3".to_owned(), x.clone())])
        );
    }

    /// The KEY rule on the exhaustive grid scheme x ghost x L 1..=4 x r 0..=2 x k 0..=4: `{zeta3}` at exactly the
    /// four rows below, `{}` elsewhere.
    #[test]
    fn the_key_rule_admits_exactly_four_coordinates() {
        let z = by_name("zeta3").unwrap();
        let rows = [
            (Scheme::Tagged, Ghost::Zero, 3, 0, 1),
            (Scheme::Tagged, Ghost::One, 3, 1, 1),
            (Scheme::Direct, Ghost::Zero, 3, 0, 1),
            (Scheme::Direct, Ghost::One, 3, 0, 0),
        ];
        let mut admitted_cells = 0;
        for scheme in [Scheme::Tagged, Scheme::Direct] {
            for ghost in [Ghost::Zero, Ghost::One] {
                for loops in 1..=4u32 {
                    for r in 0..=2u32 {
                        for k in 0..=4u32 {
                            let got = admitted_in_key(scheme, ghost, loops, r, k);
                            if rows.contains(&(scheme, ghost, loops, r, k)) {
                                assert_eq!(got, BTreeSet::from([z]), "{scheme} {ghost} {loops} ({r}, {k})");
                                admitted_cells += 1;
                            } else {
                                assert!(got.is_empty(), "{scheme} {ghost} {loops} ({r}, {k})");
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(admitted_cells, 4);
        // the raw per-key check: admitted at its row, refused by name elsewhere (direct ghost one (0, 1) is the
        // tagged double pole (1, 2), strictly rational)
        let x = Atom::var(symbol!("feynkit_renorm_test::x"));
        let v = &x * z.key_atom();
        assert_eq!(check_key(&v, Scheme::Direct, Ghost::One, 3, (0, 0)), Ok(BTreeSet::from([z])));
        assert!(matches!(
            check_key(&v, Scheme::Direct, Ghost::One, 3, (0, 1)),
            Err(ConstantError::NotAdmittedAtKey { r: 0, k: 1, loops: 3, .. })
        ));
        assert!(matches!(
            check_key(&v, Scheme::Direct, Ghost::Zero, 3, (0, 0)),
            Err(ConstantError::NotAdmittedAtKey { .. })
        ));
        assert_eq!(check_key(&x, Scheme::Tagged, Ghost::Zero, 1, (0, 2)), Ok(BTreeSet::new()));
        let z5 = &x * symbolica::transcendental::zeta().call(5);
        assert!(matches!(
            check_key(&z5, Scheme::Tagged, Ghost::Zero, 3, (0, 1)),
            Err(ConstantError::Undeclared(_))
        ));
    }

    /// The minimum-order enumeration is kept, but no entry point that reads a constant's channel consumes it at order
    /// 4: the channel query (`orders::known_channel`), `channels_at` (every order-unit and readout consumer), the zero
    /// decision with an order (`orders::certified_zero_under`), and an L = 3 / order 4 insertion on the order-unit
    /// route (THE raw rule admits `zeta(3)` at the three-loop key `(0, 1)`; `forest_keys::decide_key_zero` at order 4
    /// refuses it). Rational data at order 4 are read. In an earlier version every order from 3 up consumed the
    /// channel (`admitted_at`).
    #[test]
    fn order_four_reads_no_constant_channel() {
        let not_stated = ConstantError::NotStated(4).to_string();
        let z = Atom::var(by_name("zeta3").unwrap().store_symbol());
        let x = Atom::var(symbol!("feynkit_renorm_test::x"));
        let v = &x + &x * &z;
        let zeta3 = by_name("zeta3").unwrap();
        assert!(zeta3.admitted_at(4) && admitted(4).contains("zeta3"), "the enumeration is kept");
        assert_eq!(zeta3.admit(3), Ok(()));
        assert_eq!(zeta3.admit(4), Err(ConstantError::NotStated(4)));
        // the channel query
        assert!(crate::orders::known_channel(3, "zeta3").is_ok());
        assert!(crate::orders::known_channel(4, RATIONAL).is_ok());
        let e = crate::orders::known_channel(4, "zeta3").unwrap_err().to_string();
        assert!(e.contains(&not_stated), "{e}");
        // channels_at
        assert!(channels_at(&v, 3).is_ok());
        assert_eq!(channels_at(&v, 4), Err(ConstantError::NotStated(4)));
        assert!(channels_at(&x, 4).is_ok(), "rational data at order 4 are read");
        // the zero decision with an order
        let m = crate::spec::Model::builtin("sm_one_family").unwrap();
        let f = crate::functional::LocalFunctional::from_oracle(
            m.fields(),
            "hepkit_renorm::{}::occ(0,hepkit_renorm_field::{}::gh_B)",
        )
        .unwrap();
        let fz = crate::functional::LocalFunctional::integrate(f.density().scale(m.fields(), &z).unwrap()).unwrap();
        let rule = crate::dirac_basis::DecisionRule::interim();
        let decide = |g: &crate::functional::LocalFunctional, o: u32| {
            crate::orders::certified_zero_under(&m, g, &rule, Some(o)).map_err(|e| e.to_string())
        };
        assert!(decide(&fz, 3).is_ok(), "{:?}", decide(&fz, 3));
        let e = decide(&fz, 4).unwrap_err();
        assert!(e.contains(&not_stated), "{e}");
        assert!(decide(&f, 4).is_ok(), "{:?}", decide(&f, 4));
        // an L = 3 / order 4 insertion on the order-unit route
        crate::forest_keys::raw_key_check([("0,1", "x+x*symbolica::zeta(3)")], || Ok(0), 3)
            .expect("THE raw rule admits zeta(3) at the three-loop tagged ghost-zero key (0, 1)");
        let class: Vec<String> = vec!["B".into(), "B".into()];
        let legs = crate::functional::standard_legs(m.fields(), &class).unwrap();
        let e = crate::forest_keys::decide_key_zero(&m, &class, &legs, &v, 4).unwrap_err();
        assert!(e.contains(&not_stated), "{e}");
    }

    /// The CLASS rule on orders 1..=4: `zeta3` only at order 3 and the four coordinates; order 4 is not stated.
    #[test]
    fn the_class_rule_reads_the_order_apart_from_loops() {
        for scheme in [Scheme::Tagged, Scheme::Direct] {
            for ghost in [Ghost::Zero, Ghost::One] {
                for order in 1..=3u32 {
                    let adm = ClassAdmission { order, scheme, ghost };
                    for r in -1..=2i32 {
                        for k in -1..=4i32 {
                            let want = order == 3
                                && u32::try_from(r).is_ok_and(|r| {
                                    u32::try_from(k).is_ok_and(|k| !admitted_in_key(scheme, ghost, 3, r, k).is_empty())
                                });
                            assert_eq!(adm.admits("zeta3", r, k), Ok(want), "{order} {scheme} {ghost} ({r}, {k})");
                            assert_eq!(adm.admits("zeta5", r, k), Ok(false));
                            assert_eq!(adm.admits(RATIONAL, r, k), Ok(false));
                        }
                    }
                }
                let four = ClassAdmission { order: 4, scheme, ghost };
                assert_eq!(four.admits("zeta3", 0, 1), Err(ConstantError::NotStated(4)));
            }
        }
        let tagged3 = ClassAdmission { order: 3, scheme: Scheme::Tagged, ghost: Ghost::Zero };
        assert!(tagged3.admit("zeta3", 0, 1).is_ok());
        assert!(matches!(
            tagged3.admit("zeta3", 0, 2),
            Err(ConstantError::NotAdmittedAtClassKey { order: 3, k: 2, .. })
        ));
    }

    /// The STORE rule on the grid role x bookkeeping x loop order 1..=4 x keys (0, -3..=2): only `ct_singular (0,
    /// -1)` and `ct_finite (0, 0)` at loop order 3, `Common`.
    #[test]
    fn the_store_rule_admits_two_slots() {
        use crate::store::{Bookkeeping, Role};
        let z = by_name("zeta3").unwrap();
        let mut admitted_cells = 0;
        for role in [Role::Tree, Role::Breaking, Role::CtSingular, Role::CtFinite] {
            for bk in [Bookkeeping::Common, Bookkeeping::A, Bookkeeping::B] {
                for lo in 1..=4u32 {
                    for e in -3..=2i32 {
                        let got = admitted_in_store(role, bk, lo, (0, e));
                        let want = bk == Bookkeeping::Common
                            && lo == 3
                            && ((role == Role::CtSingular && e == -1) || (role == Role::CtFinite && e == 0));
                        if want {
                            assert_eq!(got, BTreeSet::from([z]));
                            admitted_cells += 1;
                        } else {
                            assert!(got.is_empty(), "{role:?} {bk:?} {lo} (0, {e})");
                        }
                    }
                }
            }
        }
        assert_eq!(admitted_cells, 2);
        assert!(admitted_in_store(Role::CtSingular, Bookkeeping::Common, 3, (1, -1)).is_empty());
    }

    /// `check_native` refuses each foreign constant by its name, and a float; a model parameter merely named
    /// `zeta3` is not refused.
    #[test]
    fn check_native_refuses_foreign_constants_by_name() {
        let x = Atom::var(symbol!("feynkit_renorm_test::x"));
        assert_eq!(check_native(&x, "x"), Ok(()));
        let z = Atom::var(by_name("zeta3").unwrap().store_symbol());
        assert_eq!(check_native(&(&x * &z), "x zeta3"), Ok(()));
        let foreign = [
            symbol!("vakint::Zeta").call(3),
            Atom::var(symbol!("vakint::EulerGamma")),
            symbolica::transcendental::zeta().call(3),
            symbolica::transcendental::polylog().call((Atom::num(2), x.clone())),
            Atom::var(symbol!("feynkit_renorm_test::RustRedConstant")),
            Atom::var(symbol!("feynkit_renorm_test::EulerGamma")),
        ];
        for f in foreign {
            let v = &x * &f;
            assert!(
                matches!(check_native(&v, "v"), Err(ConstantError::ForeignConstant(_))),
                "{}",
                v.to_canonical_string()
            );
        }
        let undeclared = Atom::var(symbol!("feynkit_renorm::zeta7"));
        assert_eq!(
            check_native(&(&x * &undeclared), "v"),
            Err(ConstantError::UnknownStoreScalar(symbol!("feynkit_renorm::zeta7").get_name().to_owned()))
        );
        let float = &x * Atom::num(1.5);
        assert!(matches!(check_native(&float, "v"), Err(ConstantError::InexactCoefficient(_))));
        // a model parameter named zeta3 (UFO namespace) is a parameter, never a constant
        let param = Atom::var(symbol!("UFO::zeta3"));
        assert_eq!(check_native(&(&x * &param), "v"), Ok(()));
    }
}
