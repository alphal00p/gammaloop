//! Two-point keys written on `W = V_4 + V_h`, free of dummy labels.
//!
//! The keys of a two-point graph with vector legs (the class `B B`), or with
//! one vector leg (`B gh_B`), are tensors in the external momentum `p` and the
//! metrics of the legs, written by the forest with full slots (`d`), barred
//! slots (`4`), hatted slots (`dh`), the embedding `PiBar` and dummy indices
//! whose labels depend on the run. External objects live in `W`: a full
//! external vector is its barred plus its hatted part, a full metric between
//! the legs the barred plus the hatted metric. [`TwoPoint::on_w`] writes a key
//! in that form, contracts every dummy, and names the structures
//! ([`Structure`]): the result is a polynomial in the structure symbols and
//! the couplings, with rational coefficients, which compares as a value
//! (equal keys give equal polynomials whatever their dummy labels).
//!
//! The symbols are those of GammaLoop's forest records: `spenso::mink`,
//! `spenso::g`, `spenso::dot`, `spenso::PiBar`, the external momentum
//! `gammalooprs::P(0, ..)`, the full dimension `gammalooprs::dim`, the hatted
//! one `UFO::dh` (the model's `regularization` block), the leg indices
//! `gammalooprs::hedge(0, 1)` and `gammalooprs::hedge(1, 1)`, and the quadratic
//! Casimir `spenso::cas(2, spenso::cof(N))` of `SU(N)`'s fundamental
//! representation, which is replaced by its value `(N^2 - 1)/(2 N)`.
//!
//! # Examples
//!
//! ```
//! use gammaloop_renorm::twopoint::{Structure, TwoPoint};
//! use symbolica::atom::{Atom, AtomCore};
//!
//! let parse = |text: &str| Atom::parse(text, "doc_twopoint", Default::default()).unwrap();
//! // p^a p^b g^{ab}-contracted with a full metric: p_full^2 = pbar^2 + phat^2
//! let key = parse(
//!     "spenso::g(spenso::mink(gammalooprs::dim,gammalooprs::hedge(0,1)),spenso::mink(gammalooprs::dim,x))\
//!      *gammalooprs::P(0,spenso::mink(gammalooprs::dim,x))*gammalooprs::P(0,spenso::mink(gammalooprs::dim,gammalooprs::hedge(1,1)))",
//! );
//! let w = TwoPoint::default().on_w(&key);
//! let expected = Structure::PbarPbar.atom()
//!     + Structure::PbarPhat.atom()
//!     + Structure::PhatPbar.atom()
//!     + Structure::PhatPhat.atom();
//! assert!((w - expected).expand().is_zero());
//! ```

use symbolica::{
    atom::{Atom, AtomCore, Symbol},
    symbol,
};

/// The structures of a two-point key on `W`, named by their symbols in the
/// namespace `gammaloop_renorm`.
///
/// ```
/// use gammaloop_renorm::twopoint::Structure;
///
/// assert!(Structure::Ghat.is_hatted() && !Structure::Gbar.is_hatted());
/// assert_eq!(Structure::ALL.len(), 10);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Structure {
    /// `gbar^{ab}`, the barred metric between the legs.
    Gbar,
    /// `ghat^{ab}`, the hatted metric between the legs.
    Ghat,
    /// `pbar^a pbar^b`.
    PbarPbar,
    /// `pbar^a phat^b`.
    PbarPhat,
    /// `phat^a pbar^b`.
    PhatPbar,
    /// `phat^a phat^b`.
    PhatPhat,
    /// `pbar^2`.
    Pbar2,
    /// `phat^2`.
    Phat2,
    /// `pbar^a`, a single external vector on the first leg (one vector leg).
    PbarA,
    /// `phat^a`.
    PhatA,
}

impl Structure {
    /// Every structure.
    pub const ALL: [Structure; 10] = [
        Structure::Gbar,
        Structure::Ghat,
        Structure::PbarPbar,
        Structure::PbarPhat,
        Structure::PhatPbar,
        Structure::PhatPhat,
        Structure::Pbar2,
        Structure::Phat2,
        Structure::PbarA,
        Structure::PhatA,
    ];

    /// The symbol of the structure.
    ///
    /// ```
    /// use gammaloop_renorm::twopoint::Structure;
    ///
    /// assert_eq!(Structure::Pbar2.symbol().get_stripped_name(), "pbar2");
    /// ```
    pub fn symbol(self) -> Symbol {
        match self {
            Structure::Gbar => symbol!("gammaloop_renorm::gbar"),
            Structure::Ghat => symbol!("gammaloop_renorm::ghat"),
            Structure::PbarPbar => symbol!("gammaloop_renorm::pbar_pbar"),
            Structure::PbarPhat => symbol!("gammaloop_renorm::pbar_phat"),
            Structure::PhatPbar => symbol!("gammaloop_renorm::phat_pbar"),
            Structure::PhatPhat => symbol!("gammaloop_renorm::phat_phat"),
            Structure::Pbar2 => symbol!("gammaloop_renorm::pbar2"),
            Structure::Phat2 => symbol!("gammaloop_renorm::phat2"),
            Structure::PbarA => symbol!("gammaloop_renorm::pbar_a"),
            Structure::PhatA => symbol!("gammaloop_renorm::phat_a"),
        }
    }

    /// The structure as an atom.
    ///
    /// See [`TwoPoint`] for an example.
    pub fn atom(self) -> Atom {
        Atom::var(self.symbol())
    }

    /// Whether the structure has a hatted factor (zero under the physical
    /// projection `P`).
    ///
    /// See [`Structure`] for an example.
    pub fn is_hatted(self) -> bool {
        matches!(
            self,
            Structure::Ghat
                | Structure::PbarPhat
                | Structure::PhatPbar
                | Structure::PhatPhat
                | Structure::Phat2
                | Structure::PhatA
        )
    }
}

/// The writer of two-point keys on `W` (module documentation).
///
/// ```
/// use gammaloop_renorm::twopoint::{Structure, TwoPoint};
/// use symbolica::atom::{Atom, AtomCore};
///
/// // the transverse structure in full d on W, and its physical projection
/// let full = TwoPoint::transverse_full();
/// let physical = TwoPoint::physical(&full);
/// let expected = Structure::Gbar.atom() * Structure::Pbar2.atom() - Structure::PbarPbar.atom();
/// assert!((physical - expected).expand().is_zero());
/// ```
#[derive(Debug, Clone)]
pub struct TwoPoint {
    namespace: &'static str,
}

impl Default for TwoPoint {
    fn default() -> Self {
        Self {
            namespace: "gammaloop_renorm",
        }
    }
}

impl TwoPoint {
    fn parse(&self, text: &str) -> Atom {
        Atom::parse(text, self.namespace, Default::default())
            .unwrap_or_else(|error| panic!("the pattern {text:?} parses: {error}"))
    }

    fn rule(&self, value: Atom, pattern: &str, with: &str) -> Atom {
        value.replace(self.parse(pattern)).with(self.parse(with))
    }

    /// `value` (a key of a two-point graph) written on `W` with its dummies
    /// contracted and its structures named ([`Structure`]); the couplings and
    /// the other scalars are kept as they are, the Casimir `cas(2, cof(N))`
    /// is replaced by `(N^2 - 1)/(2 N)`. What cannot be written in that
    /// form stays as it is ([`TwoPoint::leftovers`] names it).
    ///
    /// See the module documentation for an example.
    pub fn on_w(&self, value: &Atom) -> Atom {
        const MINK: &str = "spenso::mink";
        const G: &str = "spenso::g";
        const P: &str = "gammalooprs::P";
        const DIM: &str = "gammalooprs::dim";
        const DH: &str = "UFO::dh";
        let mink = |dimension: &str, index: &str| format!("{MINK}({dimension},{index})");
        let p = |dimension: &str, index: &str| format!("{P}(0,{})", mink(dimension, index));
        let p0 = |dimension: &str| format!("{P}(0,{MINK}({dimension}))");
        let g = |dimension: &str, a: &str, b: &str| {
            format!("{G}({},{})", mink(dimension, a), mink(dimension, b))
        };
        let pibar = |a: &str| format!("spenso::PiBar({},{a})", mink(DIM, "i_"));
        let full_square = "gammaloop_renorm::pbar2+gammaloop_renorm::phat2";

        let mut x = self.rule(
            value.expand(),
            "spenso::cas(2,spenso::cof(n_))",
            "(n_^2-1)/(2*n_)",
        );
        x = x.expand();
        x = self.rule(x, &pibar(&mink("4", "x_")), &g("4", "i_", "x_"));
        // the root's momentum replacement leaves compact embeddings of a negated
        // momentum, `PiBar(a, -P(0))` (linear in the vector)
        x = self.rule(
            x,
            &pibar(&format!("-1*{}", p0("4"))),
            &format!("-1*{}", p("4", "i_")),
        );
        x = self.rule(
            x,
            &pibar(&format!("-1*{}", p0(DIM))),
            &format!("-1*{}", p("4", "i_")),
        );
        x = self.rule(x, &pibar(&p0("4")), &p("4", "i_"));
        x = self.rule(x, &pibar(&p0(DIM)), &p("4", "i_"));
        x = self.rule(x, &pibar(&p0(DH)), "0");
        x = self.rule(
            x,
            &format!("spenso::dot({},{})", p0(DIM), p0(DIM)),
            full_square,
        );
        x = self.rule(
            x,
            &format!("spenso::dot({},{})", p0("4"), p0("4")),
            "gammaloop_renorm::pbar2",
        );
        x = self.rule(
            x,
            &format!("spenso::dot({},{})", p0(DH), p0(DH)),
            "gammaloop_renorm::phat2",
        );
        x = self.rule(x, &format!("{}^2", p(DIM, "x_")), full_square);
        x = self.rule(x, &format!("{}^2", p("4", "x_")), "gammaloop_renorm::pbar2");
        x = self.rule(x, &format!("{}^2", p(DH, "x_")), "gammaloop_renorm::phat2");
        x = self.rule(
            x,
            &p(DIM, "i_"),
            &format!("{}+{}", p("4", "i_"), p(DH, "i_")),
        );
        x = self.rule(
            x,
            &g(DIM, "i_", "j_"),
            &format!("{}+{}", g("4", "i_", "j_"), g(DH, "i_", "j_")),
        );
        x = self.rule(
            x,
            &format!("{G}({},{})", mink(DIM, "i_"), mink("4", "j_")),
            &g("4", "i_", "j_"),
        );
        x = self.rule(
            x,
            &format!("{G}({},{})", mink("4", "i_"), mink(DIM, "j_")),
            &g("4", "i_", "j_"),
        );
        x = x.expand();
        for _ in 0..6 {
            for (space, square, trace) in [
                ("4", "gammaloop_renorm::pbar2", "4"),
                (DH, "gammaloop_renorm::phat2", DH),
            ] {
                x = self.rule(x, &format!("{}^2", p(space, "x_")), square);
                x = self.rule(
                    x,
                    &format!("{}*{}", g(space, "i_", "x_"), p(space, "x_")),
                    &p(space, "i_"),
                );
                x = self.rule(
                    x,
                    &format!("{}*{}", g(space, "x_", "i_"), p(space, "x_")),
                    &p(space, "i_"),
                );
                for (a, b) in [
                    (g(space, "i_", "x_"), g(space, "x_", "j_")),
                    (g(space, "i_", "x_"), g(space, "j_", "x_")),
                    (g(space, "x_", "i_"), g(space, "x_", "j_")),
                ] {
                    x = self.rule(x, &format!("{a}*{b}"), &g(space, "i_", "j_"));
                }
                x = self.rule(x, &g(space, "x_", "x_"), trace);
            }
            // the barred and the hatted subspaces are orthogonal: a dummy shared by
            // slots of the two vanishes
            x = self.rule(x, &format!("{}*{}", p("4", "x_"), p(DH, "x_")), "0");
            for (a, b) in [("4", DH), (DH, "4")] {
                x = self.rule(x, &format!("{}*{}", g(a, "i_", "x_"), p(b, "x_")), "0");
                x = self.rule(x, &format!("{}*{}", g(a, "x_", "i_"), p(b, "x_")), "0");
            }
            for (a, b) in [
                (g("4", "i_", "x_"), g(DH, "j_", "x_")),
                (g("4", "x_", "i_"), g(DH, "j_", "x_")),
                (g("4", "i_", "x_"), g(DH, "x_", "j_")),
                (g("4", "x_", "i_"), g(DH, "x_", "j_")),
            ] {
                x = self.rule(x, &format!("{a}*{b}"), "0");
            }
            x = x.expand();
        }
        let (a, b) = ("gammalooprs::hedge(0,1)", "gammalooprs::hedge(1,1)");
        for (left, right, name) in [
            ("4", "4", "gammaloop_renorm::pbar_pbar"),
            ("4", DH, "gammaloop_renorm::pbar_phat"),
            (DH, "4", "gammaloop_renorm::phat_pbar"),
            (DH, DH, "gammaloop_renorm::phat_phat"),
        ] {
            x = self.rule(x, &format!("{}*{}", p(left, a), p(right, b)), name);
        }
        x = self.rule(x, &p("4", a), "gammaloop_renorm::pbar_a");
        x = self.rule(x, &p(DH, a), "gammaloop_renorm::phat_a");
        for (space, name) in [
            ("4", "gammaloop_renorm::gbar"),
            (DH, "gammaloop_renorm::ghat"),
        ] {
            x = self.rule(x, &g(space, a, b), name);
            x = self.rule(x, &g(space, b, a), name);
        }
        x.expand()
    }

    /// The names of the symbols of a value on `W` that are not a structure,
    /// a coupling or a parameter of the model (namespace `UFO`), or a number:
    /// a tensor head, a slot, a dimension, a leg index, an auxiliary mass, a
    /// logarithm or a transcendental constant left by [`TwoPoint::on_w`].
    /// Empty for a value that is completely written on `W`.
    ///
    /// ```
    /// use gammaloop_renorm::twopoint::{Structure, TwoPoint};
    /// use symbolica::{atom::Atom, symbol};
    ///
    /// assert!(TwoPoint::leftovers(&(Structure::Gbar.atom() * Atom::var(symbol!("UFO::gp")))).is_empty());
    /// assert_eq!(TwoPoint::leftovers(&Atom::var(symbol!("gammalooprs::dim"))), vec!["gammalooprs::dim"]);
    /// ```
    pub fn leftovers(value: &Atom) -> Vec<String> {
        let structures: Vec<Symbol> = Structure::ALL.iter().map(|s| s.symbol()).collect();
        let mut out: Vec<String> = value
            .get_all_symbols(true)
            .into_iter()
            .filter(|symbol| {
                !structures.contains(symbol)
                    && !(symbol.get_namespace() == "UFO" && symbol.get_stripped_name() != "dh")
            })
            .map(|symbol| symbol.get_name().to_owned())
            .collect();
        out.sort();
        out.dedup();
        out
    }

    /// The physical projection `P` of a value on `W`: every hatted structure
    /// set to zero.
    ///
    /// See [`TwoPoint`] for an example.
    pub fn physical(value: &Atom) -> Atom {
        let mut x = value.expand();
        for structure in Structure::ALL.into_iter().filter(|s| s.is_hatted()) {
            x = x.replace(structure.atom()).with(Atom::Zero);
        }
        x.expand()
    }

    /// The transverse structure in full `d` on `W`:
    /// `g^{ab} p^2 - p^a p^b` with full metric and momenta, that is
    /// `(gbar + ghat)(pbar^2 + phat^2) - (pbar + phat)^a (pbar + phat)^b`.
    ///
    /// See [`TwoPoint`] for an example.
    pub fn transverse_full() -> Atom {
        let s = |structure: Structure| structure.atom();
        ((s(Structure::Gbar) + s(Structure::Ghat)) * (s(Structure::Pbar2) + s(Structure::Phat2))
            - s(Structure::PbarPbar)
            - s(Structure::PbarPhat)
            - s(Structure::PhatPbar)
            - s(Structure::PhatPhat))
        .expand()
    }

    /// The transverse structure of the barred space:
    /// `gbar^{ab} pbar^2 - pbar^a pbar^b`.
    ///
    /// ```
    /// use gammaloop_renorm::twopoint::TwoPoint;
    /// use symbolica::atom::AtomCore;
    ///
    /// let full = TwoPoint::transverse_full();
    /// assert!((TwoPoint::physical(&full) - TwoPoint::transverse_barred()).expand().is_zero());
    /// ```
    pub fn transverse_barred() -> Atom {
        (Structure::Gbar.atom() * Structure::Pbar2.atom() - Structure::PbarPbar.atom()).expand()
    }

    /// The coefficient of one monomial of structures in a value on `W`
    /// (the rest of the value, couplings included, divided by it), for a
    /// monomial that occurs linearly. `monomial` is a product of structure
    /// atoms.
    ///
    /// ```
    /// use gammaloop_renorm::twopoint::{Structure, TwoPoint};
    /// use symbolica::{atom::{Atom, AtomCore}, symbol};
    ///
    /// let gp = Atom::var(symbol!("UFO::gp"));
    /// let value = Structure::Gbar.atom() * Structure::Phat2.atom() * &gp * 3 + Structure::PbarPbar.atom();
    /// let c = TwoPoint::coefficient(&value, &(Structure::Gbar.atom() * Structure::Phat2.atom()));
    /// assert!((c - gp * 3).expand().is_zero());
    /// ```
    pub fn coefficient(value: &Atom, monomial: &Atom) -> Atom {
        let structures: Vec<Atom> = Structure::ALL.iter().map(|s| s.atom()).collect();
        let mut out = Atom::Zero;
        for term in terms(&value.expand()) {
            let quotient = (&term / monomial).expand();
            if structures
                .iter()
                .all(|s| !quotient.contains_symbol(s.get_symbol().unwrap()))
            {
                out += quotient;
            }
        }
        out.expand()
    }
}

/// The terms of an expanded sum.
fn terms(value: &Atom) -> Vec<Atom> {
    match value.as_view() {
        symbolica::atom::AtomView::Add(sum) => sum.iter().map(|term| term.to_owned()).collect(),
        _ if value.is_zero() => vec![],
        _ => vec![value.clone()],
    }
}

#[cfg(test)]
mod tests {
    use symbolica::atom::{Atom, AtomCore};

    use super::{Structure, TwoPoint};

    fn parse(text: &str) -> Atom {
        Atom::parse(text, "twopoint_test", Default::default()).unwrap()
    }

    /// The same value with different dummy labels gives the same form.
    #[test]
    fn dummies_do_not_matter() {
        let key = |x: &str, y: &str| {
            parse(&format!(
                "spenso::PiBar(spenso::mink(gammalooprs::dim,gammalooprs::hedge(0,1)),spenso::mink(4,{x}))\
                 *spenso::PiBar(spenso::mink(gammalooprs::dim,gammalooprs::hedge(1,1)),spenso::mink(4,{y}))\
                 *spenso::g(spenso::mink(4,{x}),spenso::mink(4,{y}))\
                 *spenso::dot(gammalooprs::P(0,spenso::mink(gammalooprs::dim)),gammalooprs::P(0,spenso::mink(gammalooprs::dim)))"
            ))
        };
        let a = TwoPoint::default().on_w(&key("d_0", "d_1"));
        let b = TwoPoint::default().on_w(&key("d_7", "d_3"));
        assert!((&a - &b).expand().is_zero());
        let expected = Structure::Gbar.atom() * (Structure::Pbar2.atom() + Structure::Phat2.atom());
        assert!((a - expected).expand().is_zero());
    }

    /// A dummy shared by a barred and a hatted slot vanishes (the subspaces
    /// are orthogonal), in every order of the slots.
    #[test]
    fn a_negated_momentum_in_an_embedding() {
        let embedded = |sign: &str| {
            TwoPoint::default().on_w(&parse(&format!(
                "spenso::PiBar(spenso::mink(gammalooprs::dim,gammalooprs::hedge(0,1)),{sign}gammalooprs::P(0,spenso::mink(4)))\
                 *spenso::PiBar(spenso::mink(gammalooprs::dim,gammalooprs::hedge(1,1)),gammalooprs::P(0,spenso::mink(4)))"
            )))
        };
        assert!(
            (embedded("-1*") + Structure::PbarPbar.atom())
                .expand()
                .is_zero()
        );
        assert!(
            (embedded("") - Structure::PbarPbar.atom())
                .expand()
                .is_zero()
        );
    }

    #[test]
    fn mixed_subspaces_are_orthogonal() {
        let w = TwoPoint::default().on_w(&parse(
            "spenso::g(spenso::mink(4,gammalooprs::hedge(0,1)),spenso::mink(4,x))\
             *gammalooprs::P(0,spenso::mink(UFO::dh,x))*gammalooprs::P(0,spenso::mink(4,gammalooprs::hedge(1,1)))\
             +spenso::g(spenso::mink(4,x),spenso::mink(4,gammalooprs::hedge(0,1)))\
             *spenso::g(spenso::mink(UFO::dh,x),spenso::mink(UFO::dh,gammalooprs::hedge(1,1)))",
        ));
        assert!(w.is_zero(), "{w}");
    }

    /// The Casimir of the fundamental of SU(3) is 4/3; a dimension left is
    /// named.
    #[test]
    fn casimir_and_leftovers() {
        let w = TwoPoint::default().on_w(&parse("spenso::cas(2,spenso::cof(3))*gammalooprs::dim"));
        assert!(
            (w.clone() - parse("4/3*gammalooprs::dim"))
                .expand()
                .is_zero()
        );
        assert_eq!(TwoPoint::leftovers(&w), vec!["gammalooprs::dim".to_owned()]);
    }
}
