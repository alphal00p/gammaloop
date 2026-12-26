use std::{
    fmt::Display,
    ops::{Deref, DerefMut},
    sync::LazyLock,
};

use bincode_trait_derive::{Decode, Encode};
use linnet::half_edge::involution::EdgeIndex;
use schemars::{JsonSchema, json_schema};
use serde::{Deserialize, Serialize};
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    domains::{
        algebraic::AlgebraicExtension,
        integer::IntegerRing,
        rational::{FractionField, Q},
    },
    function, parse,
    poly::polynomial::PolynomialRing,
    printer::{PrintMode, PrintOptions},
    symbol,
};

use crate::GammaLoopContext;

use super::{GS, W_};

pub static Q_I: LazyLock<AlgebraicExtension<FractionField<IntegerRing>>> =
    LazyLock::new(|| AlgebraicExtension::complex(Q));
static RAW_UFO_MOMENTUM: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::P"));
static RAW_UFO_PSLASH: LazyLock<Symbol> = LazyLock::new(|| symbol!("UFO::PSlash"));

pub static COMPLEXRATPOLYFIELD: LazyLock<
    FractionField<PolynomialRing<AlgebraicExtension<FractionField<IntegerRing>>, u16>>,
> = LazyLock::new(|| FractionField::new(PolynomialRing::<_, u16>::new(Q_I.clone())));

pub static LOGPRINTOPTS: LazyLock<PrintOptions> = LazyLock::new(|| PrintOptions {
    hide_all_namespaces: true,
    color_namespace: false,
    color_builtin_symbols: false,
    color_top_level_sum: false,
    terms_on_new_line: false,
    print_ring: false,
    include_attributes: false,
    symmetric_representation_for_finite_field: false,
    explicit_rational_polynomial: false,
    number_thousands_separator: None,
    multiplication_operator: '*',
    double_star_for_exponentiation: false,
    num_exp_as_superscript: false,
    mode: PrintMode::Symbolica,
    precision: None,
    pretty_matrix: false,
    max_terms: None,
    custom_print_mode: Default::default(),
    hide_namespace: Some(std::borrow::Cow::Borrowed("gammalooprs")),
    ..PrintOptions::new()
});

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Default, Encode, Decode)]
#[trait_decode(trait = GammaLoopContext)]
pub struct StringSerializedAtom(pub Atom);

impl JsonSchema for StringSerializedAtom {
    fn schema_name() -> std::borrow::Cow<'static, str> {
        "ParseableAtom".into()
    }

    fn json_schema(_generator: &mut schemars::SchemaGenerator) -> schemars::Schema {
        json_schema!({
            "description": "An atom that is serialized as a string. Do not make any assumptions about the state",
            "type": ["string"]
        })
    }
}

impl Deref for StringSerializedAtom {
    type Target = Atom;

    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for StringSerializedAtom {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl Display for StringSerializedAtom {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl Serialize for StringSerializedAtom {
    fn serialize<S>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        self.0.to_canonical_string().serialize(serializer)
    }
}

impl<'de> Deserialize<'de> for StringSerializedAtom {
    fn deserialize<D>(deserializer: D) -> std::result::Result<StringSerializedAtom, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        Ok(StringSerializedAtom(parse!(String::deserialize(
            deserializer
        )?)))
    }
}

pub trait DOD {
    /// Rescales momentum of edge `eid`, and computes the leading scaling.
    fn edge_dod(&self, eid: EdgeIndex) -> i32;

    /// Rescales all momenta, and computes the leading scaling.
    fn all_dod(&self) -> i32;

    fn trailing_exponent(&self) -> i32;
}

impl DOD for Atom {
    fn edge_dod(&self, eid: EdgeIndex) -> i32 {
        self.as_view().edge_dod(eid)
    }

    fn all_dod(&self) -> i32 {
        self.as_view().all_dod()
    }

    fn trailing_exponent(&self) -> i32 {
        self.as_view().trailing_exponent()
    }
}

impl DOD for AtomView<'_> {
    fn edge_dod(&self, eid: EdgeIndex) -> i32 {
        self.replace(GS.emr_mom(eid, W_.a___))
            .with(GS.emr_mom(eid, W_.a___) / GS.rescale)
            .trailing_exponent()
    }

    fn all_dod(&self) -> i32 {
        self.replace(function!(GS.emr_mom, W_.a___))
            .with(function!(GS.emr_mom, W_.a___) / GS.rescale)
            .replace(function!(*RAW_UFO_MOMENTUM, W_.a___))
            .with(function!(*RAW_UFO_MOMENTUM, W_.a___) / GS.rescale)
            .replace(function!(*RAW_UFO_PSLASH, W_.a___))
            .with(function!(*RAW_UFO_PSLASH, W_.a___) / GS.rescale)
            .trailing_exponent()
    }

    fn trailing_exponent(&self) -> i32 {
        let series = self
            .series(GS.rescale, Atom::Zero, 1)
            .or_else(|original| {
                // For superficial degree keep t^ε as an independent constant.
                // If b=t^k b0(t), b^(nε)=(t^ε)^(kn) b0(t)^(nε). Keeping
                // b0(t) also retains cancellations of leading powers between lines.
                static T_EPS: LazyLock<Atom> =
                    LazyLock::new(|| Atom::var(symbol!("uv_counting_t_to_epsilon")));
                let eps = Atom::var(GS.dim_epsilon);
                let t = Atom::var(GS.rescale);
                let mut changed = false;
                let counted = self.replace_map(|view, _, out| {
                    let AtomView::Pow(p) = view else { return };
                    let (base, exp) = p.get_base_exp();
                    if !exp.contains_symbol(GS.dim_epsilon) || !base.contains_symbol(GS.rescale) {
                        return;
                    }
                    let integer = exp.replace(eps.to_pattern()).with(Atom::Zero);
                    let Ok(integer) = i64::try_from(integer.as_view()) else {
                        return;
                    };
                    let shift = (exp.to_owned() - Atom::num(integer)) / &eps;
                    let Ok(shift) = i64::try_from(shift.expand().as_view()) else {
                        return;
                    };
                    let Ok(leading) = base.series(GS.rescale, Atom::Zero, 1) else {
                        return;
                    };
                    if leading.is_zero() {
                        return;
                    }
                    let degree = leading.get_trailing_exponent();
                    if !degree.is_integer() {
                        return;
                    }
                    let Some(k) = degree.numerator().to_i64() else {
                        return;
                    };
                    if k == 0 {
                        return;
                    }
                    let regular = (base.to_owned() / t.pow(k)).together();
                    let Some(weight) = k.checked_mul(shift) else {
                        return;
                    };
                    **out = base.to_owned().pow(integer)
                        * T_EPS.pow(weight)
                        * regular.pow(Atom::num(shift) * &eps);
                    changed = true;
                });
                if changed {
                    counted.series(GS.rescale, Atom::Zero, 1)
                } else {
                    Err(original)
                }
            })
            .unwrap();
        let dod = series.get_trailing_exponent();

        if dod.is_integer() {
            exact_dod(&dod).unwrap_or_else(|e| panic!("{e} for {self}"))
        } else {
            panic!("{dod} for {self}")
        }
    }
}

#[test]
fn analytic_line_has_logarithmic_scaling_in_uv_counting() {
    let t = Atom::var(GS.rescale);
    let exp = -Atom::var(GS.dim_epsilon);
    let shifted = (Atom::one() / t.pow(2)).pow(&exp);
    assert_eq!(((Atom::one() - &shifted) / t.pow(2)).trailing_exponent(), 2);
    let affine = (Atom::one() / t.pow(2)).pow(Atom::num(3) + Atom::num(2) * &exp);
    assert_eq!(affine.trailing_exponent(), 6);
    let other = ((Atom::one() + &t) / t.pow(2)).pow(&exp);
    assert_eq!(((&other - &shifted) / t.pow(2)).trailing_exponent(), 1);
}

#[test]
fn test_dod() {
    let (e1, e2) = (EdgeIndex(1), EdgeIndex(2));

    let atom = (GS.emr_mom(e1, Atom::Zero) * GS.emr_mom(e2, Atom::Zero)
        + GS.emr_mom(e2, Atom::Zero))
        / (GS.emr_mom(e1, Atom::Zero) * GS.emr_mom(e1, Atom::Zero));

    let atom2 =
        Atom::num(1) / (GS.emr_mom(e1, Atom::Zero) * GS.emr_mom(e1, Atom::Zero) + parse!("m"));
    let atom3 =
        GS.emr_mom(e1, Atom::Zero) * GS.emr_mom(e2, Atom::Zero) + GS.emr_mom(e2, Atom::Zero);

    assert_eq!(-1, atom.edge_dod(e1));
    assert_eq!(1, atom.edge_dod(e2));
    assert_eq!(-2, atom2.edge_dod(e1));
    assert_eq!(1, atom3.edge_dod(e1));
    assert_eq!(1, atom3.edge_dod(e2));
}

/// The degree of divergence `-n` of the trailing exponent `n` of a rescaling series, exactly in `i32` (a cast of
/// `n.to_i64()` would truncate a numerator beyond 32 bits), or the refusal by name.
///
/// The DOD sites REFUSE BY A NAMED PANIC, not by `Err`. Their callers return a plain `i32`: the DOD of a subgraph
/// (`uv_graph.rs`, two sites) and the DOD of an edge (`DOD::edge_dod` above). They keep their failure mode, a panic,
/// as for a fractional exponent; the panic message is this refusal's text, `REFUSED [NotExactInteger] at
/// utils::symbolica_ext::exact_dod: ... for <expression>`.
///
/// In `gammaloop renormalize` the engine catches the panic of each attempt (`catch_unwind`). A panic is not a named
/// refusal, so the graph is tried again, up to `MAX_ATTEMPTS` = 2; the same input fails the same way. The graph is
/// then written as a record of status `failed` whose error reads `panic: REFUSED [NotExactInteger] ...`. A value is
/// never written.
pub(crate) fn exact_dod(
    trailing: &symbolica::domains::rational::Rational,
) -> Result<i32, feynkit_renorm::exact_int::ExactIntError> {
    const SITE: &str = "utils::symbolica_ext::exact_dod";
    let Some(n) = trailing.numerator().to_i64() else {
        return Err(feynkit_renorm::exact_int::ExactIntError::new(
            SITE,
            "a trailing exponent beyond 64 bits",
            trailing,
        ));
    };
    feynkit_renorm::exact_int::narrow(SITE, "a degree of divergence", -i128::from(n))
}

#[cfg(test)]
mod exact_int_sites {
    //! Exact integers: `exact_dod`.
    use super::*;
    use symbolica::domains::{integer::Integer, rational::Rational};

    #[test]
    fn a_degree_of_divergence_is_exact_or_refused() {
        assert_eq!(exact_dod(&Rational::from((-2, 1))), Ok(2));
        assert_eq!(exact_dod(&Rational::from((5, 1))), Ok(-5));
        // the old `as i32` read -(2^32 + 2) as -2
        let e = exact_dod(&Rational::from((-(1i64 << 32) - 2, 1))).unwrap_err();
        assert_eq!(e.site, "utils::symbolica_ext::exact_dod");
        assert!(exact_dod(&Rational::from(Integer::from(1i128 << 70))).is_err());
    }
}
