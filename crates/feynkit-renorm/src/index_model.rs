//! The index model: the one home of the block `extensions.hepkit_renorm.index_model` of a format-2 model
//! file.
//!
//! Every internal index space (SU(2), colour, the generic
//! spaces, later flavour) is DECLARED in the block; the engine never sees a
//! declared tensor; a vertex rule is (network rows) x (Lorentz-Dirac
//! columns). This module holds:
//!
//! - the types of every field ([`schema`]), reserved ones included, its strict reader and its
//!   deterministic writer ([`IndexModel::read`], [`IndexModel::write`]); the model writer emits the block
//!   through the writer;
//! - the network grammar and its own parser ([`grammar`]) and the exact numbers of `Q(i)` ([`Qi`]);
//! - the explicit network of a graph ([`explicit`]): open labels named by class leg and slot, summed
//!   labels as pairs, the dimension factor of closed delta loops apart from the coefficient and the
//!   parameters;
//! - the two checks of a model, [`validate`] (the schema) and [`admit_for_run`] (`validate`, then what the
//!   engine cannot run), each refusing BY NAME ([`Refusal`], [`RefusalKind`]);
//! - the block's fingerprint, ONE function ([`fingerprint`]);
//! - the values of a concrete model ([`values`]) and OUR OWN canonical form of networks ([`canon`]).
//!
//! # The closed list of Lorentz-Dirac heads
//!
//! Derived from the generator's lowering (`crates/feynkit-generator/src/generation.rs`:
//! `localize_momentum`, `localize_indices`, `lower_spin`) and the engine's BMHV grammar
//! (`crates/gammalooprs/src/uv/lorentz.rs`: `tensor_head`, `needs_tensor_algebra`, `foreign_epsilon`). [`LORENTZ_RUNNABLE_HEADS`] and [`LORENTZ_SCHEMA_HEADS`]
//! are the lists; a later change of the lowering or of the engine's grammar is a difference from them.
//!
//! Index forms: the SCHEMA admits `idx(shift, leg)`, `dummy(n)` and format 2's bare non-zero integer (the
//! generator lowers it), wrapped at most once in `Bar`/`Hat` at a Lorentz
//! position; a RUN admits `idx` and `dummy` only and refuses a bare integer by name (`not_runnable_index`:
//! "bare integer Lorentz indices are not exercised by any model of this project"). `C`
//! (`not_runnable_c`) and `Sigma` (`not_runnable_head`) are schema-only heads. `Epsilon` was schema-only
//! too (`not_runnable_epsilon`); a run admits it in ONE qualified form, checked term by term on every
//! DECLARED structure ([`lorentz`]'s documentation, [`lorentz::check_levi_civita`]): one `Epsilon` per
//! product term with four `Bar(idx | dummy)` indices, each dummy contracted once with a barred slot,
//! beside calls every reader of the vertex takes (`P` with a leg of the rule, a metric of one space,
//! `Gamma`, `Gamma5`, the projectors, `Identity`; an open index slot 1 of a leg of the spin it needs, from
//! the rule's particles; no zero power of a call); every other form keeps the refusal
//! `not_runnable_epsilon`, naming the condition it fails. The value tests of that form: the generator's
//! split lowering in components and this crate's readers (`model_values`).
//!
//! # Orders on tensors
//!
//! A tensor carries orders of kind `coupling` only; an order of any other kind written on a tensor is
//! refused by name (`unknown_order`): the generator never reads an order from a tensor and the writer
//! copies a tensor's physical orders onto the couplings, so a bookkeeping order there would otherwise be
//! ignored silently. This rule is stricter than the format needs: another reader may drop such an order without a
//! word. The orders sit on tensors in a model where some tensor has a non-zero order of kind `coupling`.

pub mod canon;
pub mod explicit;
pub mod grammar;
pub mod lorentz;
pub mod qi;
pub mod rank;
pub mod schema;
pub mod spinor_roles;
pub mod validate;
pub mod values;

use serde_json::Value;
use sha2::{Digest, Sha256};

pub use explicit::{DimFactor, ExplicitFactor, ExplicitNetwork, ExplicitTerm, Label, OpenLabel};
pub use grammar::{Arg, Factor, Head, Monomial, Network, Term};
pub use qi::Qi;
pub use rank::{RuleExpansion, same_rule};
pub use schema::{
    BLOCK_POINTER, Builtin, Chirality, ConcreteValues, Conjugate, Dim, Dual, Entries, FORMAT,
    Grading, Group, GroupHeads, GroupKind, IndexModel, IndexSpace, OperatorShift, Parity,
    ParticleEntry, Row, RuleEntry, Tensor, ValueTable,
};
pub use validate::{
    ConjugationCheck, Level, OrderVector, ProductData, ResolvedParticle, SpaceGroup, TensorContent,
    ValidatedModel, admit_for_run, admit_for_run_text, validate, validate_text,
};

/// The commit at which the closed lists of Lorentz-Dirac heads were derived
/// (for `Epsilon`: the generator's lowering
/// `crates/feynkit-generator/src/generation.rs` arm `"Epsilon"` gives a
/// `mink(4)` tensor for barred indices and refuses a hatted one, and the
/// engine's graph check `foreign_epsilon` of
/// `crates/gammalooprs/src/uv/lorentz.rs` admits a `mink(4)` Levi-Civita tensor
/// only).
pub const LORENTZ_LIST_COMMIT: &str = "83c0f001eff4c943f1fbd3282b0dcb3e4c72af50";

/// The Lorentz-Dirac heads `admit_for_run` admits, with their arity (`P`:
/// one or two). Index forms (`idx`, `dummy`; at the schema level also a
/// bare integer; `Bar`, `Hat`) are arguments, not heads. `Epsilon` only in
/// its qualified form ([`lorentz`]'s documentation; `not_runnable_epsilon`
/// otherwise).
pub const LORENTZ_RUNNABLE_HEADS: &[(&str, &[usize])] = &[
    ("Metric", &[2]),
    ("IdentityL", &[2]),
    ("Identity", &[2]),
    ("Gamma", &[3]),
    ("Gamma5", &[2]),
    ("ProjM", &[2]),
    ("ProjP", &[2]),
    ("PSlash", &[3]),
    ("P", &[1, 2]),
    ("Epsilon", &[4]),
];

/// The Lorentz-Dirac heads `validate` admits (format 2's lowered heads): the runnable ones, plus
/// `C` (two arguments, ONE head, `C^-1 = -C`) and `Sigma` (four), which `admit_for_run` refuses by
/// name.
pub const LORENTZ_SCHEMA_HEADS: &[(&str, &[usize])] = &[
    ("Metric", &[2]),
    ("IdentityL", &[2]),
    ("Identity", &[2]),
    ("Gamma", &[3]),
    ("Gamma5", &[2]),
    ("ProjM", &[2]),
    ("ProjP", &[2]),
    ("PSlash", &[3]),
    ("P", &[1, 2]),
    ("C", &[2]),
    ("Sigma", &[4]),
    ("Epsilon", &[4]),
];

macro_rules! refusal_kinds {
    ($($variant:ident => $name:literal,)*) => {
        /// The name of a refusal (stable; tests assert it).
        #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
        pub enum RefusalKind { $(#[doc = $name] $variant,)* }

        impl RefusalKind {
            /// Every refusal name.
            pub const ALL: &'static [RefusalKind] = &[$(RefusalKind::$variant,)*];

            /// The stable name.
            pub fn name(self) -> &'static str {
                match self { $(RefusalKind::$variant => $name,)* }
            }
        }
    };
}

refusal_kinds! {
    NotJson => "not_json",
    Format2 => "format2_parser",
    UnknownKey => "unknown_key",
    MissingKey => "missing_key",
    WrongType => "wrong_type",
    UnknownFormat => "unknown_format",
    BadName => "bad_name",
    ReservedName => "reserved_name",
    DuplicateName => "duplicate_name",
    BadRational => "bad_rational",
    BadDimension => "bad_dimension",
    NetworkSyntax => "network_syntax",
    NetworkZeroDenominator => "zero_denominator",
    NetworkDivision => "division_by_non_constant",
    NetworkPower => "bad_power",
    NetworkArgument => "bad_argument",
    NetworkReservedHead => "reserved_head_in_network",
    ImaginaryUnitToken => "imaginary_unit_token",
    UnknownSpace => "unknown_space",
    DualNotReciprocal => "dual_not_reciprocal",
    DualDimension => "dual_dimension",
    MetricNotSelfDual => "metric_not_self_dual",
    MetricTensor => "metric_tensor",
    GroupKind => "group_kind",
    GroupN => "group_n",
    NativeGroupSpaces => "native_group_spaces",
    GroupWithoutSpaces => "group_without_spaces",
    NativeGroupNotColour => "native_group_not_colour",
    GroupSpaceLabel => "group_space_label",
    GroupDimension => "group_dimension",
    SpaceInTwoGroups => "space_in_two_groups",
    SpaceOutsideGroups => "space_outside_groups",
    GroupHead => "group_head",
    NativeColourMissing => "native_colour_missing",
    GradingModulus => "grading_modulus",
    GradingCharge => "grading_charge",
    PartnerCharge => "partner_charge",
    GradingConservation => "grading_conservation",
    SymmetryRange => "symmetry_range",
    SymmetryOverlap => "symmetry_overlap",
    SymmetrySubset => "symmetry_subset",
    UnknownOrder => "unknown_order",
    OrderPower => "order_power",
    TensorGroup => "tensor_group",
    TensorInTwoGroups => "tensor_in_two_groups",
    NativeTensor => "declared_tensor_on_native_group",
    ConjugateTarget => "conjugate_target",
    ConjugatePerm => "conjugate_perm",
    ConjugateSlot => "conjugate_slot",
    ConjugateNotReciprocal => "conjugate_not_reciprocal",
    ConjugateSelf => "conjugate_self",
    ConjugateValue => "conjugate_value",
    UnknownParticle => "unknown_particle",
    ParticleUncovered => "particle_uncovered",
    PartnerSlots => "partner_slots",
    PartnerSource => "partner_source",
    PartnerChirality => "partner_chirality",
    SelfConjugateSlot => "self_conjugate_slot",
    SourceTarget => "source_target",
    SourceSlots => "source_slots",
    UnknownRule => "unknown_rule",
    MissingRuleEntry => "missing_rule_entry",
    RuleEntryWithoutSlots => "rule_entry_without_slots",
    ClosedGenerationDelta => "closed_generation_delta",
    UnknownTensor => "unknown_tensor",
    Arity => "arity",
    LegNumber => "leg_number",
    LegSlot => "leg_slot",
    AmbiguousLeg => "ambiguous_leg",
    SlotUse => "slot_use",
    SummedLabelUse => "summed_label_use",
    SummedLabelNotDual => "summed_label_not_dual",
    DeltaSpace => "delta_space",
    LabelRank => "label_rank",
    RankRows => "rank_rows",
    LabelDuplicate => "label_duplicate",
    ZeroRow => "zero_row",
    RowParameter => "row_parameter_without_orders",
    UnknownParameter => "unknown_parameter",
    ColourStructure => "colour_structure",
    LabelRowCarrier1 => "label_row_carrier1",
    LabelRowMismatch => "label_row_mismatch",
    LabelledNativeColour => "labelled_rule_native_colour",
    CouplingShape => "coupling_shape",
    EmptyCouplingRow => "empty_coupling_row",
    EmptyCouplingColumn => "empty_coupling_column",
    UnknownCoupling => "unknown_coupling",
    PhysicalOrders => "physical_orders",
    BookkeepingOrders => "bookkeeping_orders",
    UnknownOperator => "unknown_operator",
    OperatorGhostNumber => "operator_ghost_number",
    OperatorParity => "operator_parity",
    OperatorMassDimension => "operator_mass_dimension",
    MixedTensorDimensions => "mixed_tensor_dimensions",
    MomentumHomogeneity => "momentum_homogeneity",
    NoFallbackDimension => "no_fallback_dimension",
    GroupSplit => "group_split",
    LorentzSyntax => "lorentz_syntax",
    LorentzHead => "lorentz_head",
    LorentzArity => "lorentz_arity",
    LorentzIndex => "lorentz_index",
    NotRunnableC => "not_runnable_c",
    NotRunnableHead => "not_runnable_head",
    NotRunnableEpsilon => "not_runnable_epsilon",
    NotRunnableIndex => "not_runnable_index",
    UnknownBuiltin => "unknown_builtin",
    BuiltinSlots => "builtin_slots",
    ValueShape => "value_shape",
    UnboundDimension => "unbound_dimension",
    DimensionBinding => "dimension_binding",
    ValueSymmetry => "value_symmetry",
    Commutator => "commutator",
    CanonOverflow => "canon_overflow",
    OverCompleteShape => "over_complete_shape",
    DependentDirections => "dependent_directions",
    ZeroExpansion => "zero_expansion",
    FlavourPair => "flavour_pair",
    FieldsDisagree => "fields_disagree",
}

/// A refusal, by name, with its context.
#[derive(Clone, Debug, PartialEq, Eq, thiserror::Error)]
#[error("refused [{}]: {context}", .kind.name())]
pub struct Refusal {
    /// The name.
    pub kind: RefusalKind,
    /// Where and why.
    pub context: String,
}

impl Refusal {
    /// A refusal.
    pub fn new(kind: RefusalKind, context: impl Into<String>) -> Self {
        Self {
            kind,
            context: context.into(),
        }
    }

    /// The stable name.
    pub fn name(&self) -> &'static str {
        self.kind.name()
    }
}

/// The canonical bytes of a JSON value: `serde_json`'s compact form with the keys of every object
/// sorted by byte order, no whitespace.
pub fn canonical_json_bytes(value: &Value) -> Vec<u8> {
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

/// THE index-model sha256: the sha256, lower-case hex, of the canonical bytes of the parsed block
/// `extensions.hepkit_renorm.index_model` ([`canonical_json_bytes`]). The one implementation: the stamp,
/// the contraction tool, the plan, the class header and the runner's frozen identifiers call it (or
/// [`model_fingerprint`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::index_model::fingerprint;
///
/// let a: serde_json::Value = serde_json::from_str(r#"{"b": 1, "a": [1, {"d": 2, "c": 3}]}"#).unwrap();
/// let b: serde_json::Value = serde_json::from_str("{\"a\":[1,{\"c\":3,\"d\":2}],\n \"b\":1}").unwrap();
/// assert_eq!(fingerprint(&a), fingerprint(&b));
/// ```
pub fn fingerprint(block: &Value) -> String {
    let digest = Sha256::digest(canonical_json_bytes(block));
    digest.iter().map(|b| format!("{b:02x}")).collect()
}

/// [`fingerprint`] of the block of a whole model file; `None` when the file
/// has no block.
pub fn model_fingerprint(model: &Value) -> Option<String> {
    model.pointer(BLOCK_POINTER).map(fingerprint)
}
