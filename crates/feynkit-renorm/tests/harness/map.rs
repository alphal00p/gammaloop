//! Test-only map of the package's heads onto Idenso/Spenso: a functional of the
//! package as a vertex function in the vocabulary of a generated diagram,
//! written so that the package's own reader (`tests/extraction_support.py`,
//! `to_package`) reads it back.
//!
//! Conventions of the map (`gbar`, `ghat` through the embedding tensors; Idenso's
//! `t(a, j, i)` for the package's `T(a, i, j)`; `f(a, c, b)` for `f(a, b, c)`;
//! Idenso's `epsilon` is `-i` times the package's `eps`, so `eps = i epsilon`).
//! Only the native colour factor `G`, the Lorentz and the spinor spaces occur: a
//! functional with another group index, a flavour matrix or a head outside the
//! map has no image ([`vertex`] returns `None`).

use std::collections::HashMap;

use idenso::{
    color::CS,
    dirac::{AGS, gamma_tensor},
    epsilon::EPSILON_SYMBOL,
    representations::{Bispinor, ColorAdjoint, ColorFundamental},
};
use spenso::{
    network::library::symbolic::ETS,
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder, Symbol},
    symbol,
};

use crate::oracle::{Functional, Head, Term, label_space, rational_atom};

/// The symbols of the scheme: the dimensions `d`, `dh` of the full and the hatted Lorentz space.
pub struct Scheme {
    pub d: Symbol,
    pub dh: Symbol,
}

impl Scheme {
    pub fn new() -> Self {
        Self {
            d: symbol!("feynkit_renorm_test::d"),
            dh: symbol!("feynkit_renorm_test::dh"),
        }
    }
}

/// The index of the half-edge `k` (an external leg: its number; anything above 1000: a dummy), as the generator names
/// it: the tagged index symbol of the graph crate with its two arguments (half-edge, local index).
fn external(k: usize) -> Atom {
    feynkit_graph::symbols::hedge_index().call((k, 1))
}

/// An explicit momentum vector component `Q(k, mink(d, index))` of leg `k`.
fn momentum(k: usize, d: Symbol, index: &Atom) -> Atom {
    feynkit_graph::symbols::momentum()
        .call((k, Minkowski {}.new_rep(d).to_symbolic([index.clone()])))
}

struct Builder<'a> {
    scheme: &'a Scheme,
    /// Explicit index atom of every label.
    index: HashMap<String, Atom>,
    next: usize,
}

impl Builder<'_> {
    fn dummy(&mut self) -> Atom {
        // an index of a half-edge that is not external: a dummy index
        self.next += 1;
        external(1000 + self.next)
    }

    fn lorentz(&self, label: &str) -> Atom {
        Minkowski {}
            .new_rep(self.scheme.d)
            .to_symbolic([self.index[label].clone()])
    }

    /// The index of a spinor or colour label in the representation of the label's space.
    fn slot(&self, label: &str) -> Atom {
        let (kind, _) = label_space(label);
        let index = self.index[label].clone();
        match kind.as_str() {
            "spin" => Bispinor {}.new_rep(4).to_symbolic([index]),
            "adj" => ColorAdjoint {}.new_rep(8).to_symbolic([index]),
            _ => ColorFundamental {}.new_rep(3).to_symbolic([index]),
        }
    }

    fn fundamental(&self, label: &str) -> Atom {
        ColorFundamental {}
            .new_rep(3)
            .to_symbolic([self.index[label].clone()])
    }

    fn adjoint(&self, label: &str) -> Atom {
        ColorAdjoint {}
            .new_rep(8)
            .to_symbolic([self.index[label].clone()])
    }

    /// `gbar` / `ghat` of two full indices, through the embeddings.
    fn projected(&mut self, a: &str, b: &str, hat: bool) -> Atom {
        let x = self.dummy();
        let symbol = if hat {
            idenso::dirac::BMHV.hat
        } else {
            idenso::dirac::BMHV.bar
        };
        let barred = if hat {
            Minkowski {}.new_rep(self.scheme.dh).to_symbolic([x])
        } else {
            Minkowski {}.new_rep(4).to_symbolic([x])
        };
        symbol.call((self.lorentz(a), &barred)) * symbol.call((self.lorentz(b), &barred))
    }
}

/// The vertex function of a functional on the class `legs` (leg `k` of the class is leg `k + 1`), in the explicit
/// Idenso/Spenso vocabulary; `None` if a head or an index of the functional has no image.
pub fn vertex(
    functional: &Functional,
    legs: &[String],
    odd: &HashMap<String, bool>,
    scheme: &Scheme,
) -> Option<Atom> {
    let mut sorted = legs.to_vec();
    sorted.sort();
    let mut total = Atom::Zero;
    for term in &functional.terms {
        let mut fields: Vec<_> = term.occurrences.iter().map(|o| o.field.clone()).collect();
        fields.sort();
        if fields != sorted {
            continue;
        }
        total += term_vertex(term, legs, odd, scheme)?;
    }
    Some(total)
}

fn term_vertex(
    term: &Term,
    legs: &[String],
    odd: &HashMap<String, bool>,
    scheme: &Scheme,
) -> Option<Atom> {
    let mut out = Atom::Zero;
    for assignment in term.assignments(legs) {
        let mut builder = Builder {
            scheme,
            index: HashMap::new(),
            next: 0,
        };
        // the labels of the occurrence slots: external index of the leg, resolved from the second use
        let mut slots: HashMap<String, Vec<usize>> = HashMap::new(); // label -> legs
        for (occurrence, leg) in term.occurrences.iter().zip(&assignment) {
            for label in &occurrence.slots {
                slots.entry(label.clone()).or_default().push(*leg);
            }
        }
        // every other label (heads and derivatives) and its uses
        let mut value = rational_atom(&term.number);
        for (name, power) in &term.scalars {
            // a conjugate of a complex parameter has no image in the reader
            if name.starts_with("symbolica::conj:") {
                return None;
            }
            value *= crate::oracle::parse(name)
                .expect("parameter")
                .pow(Atom::num(*power));
        }
        // index atoms: an open slot label takes the external index; a label used twice by slots is a metric
        let mut contractions = Vec::new();
        for (label, legs) in &slots {
            let index = external(legs[0] + 1);
            builder.index.insert(label.clone(), index);
            if legs.len() == 2 {
                // contracted between two legs: an explicit metric between their external indices
                let second = format!("{label}#second");
                builder.index.insert(second.clone(), external(legs[1] + 1));
                contractions.push((label.clone(), second));
            }
        }
        // labels shared by two heads, by a head and a derivative, or by two derivatives: one dummy each
        for factor in &term.factors {
            for label in &factor.labels {
                if !builder.index.contains_key(label) {
                    let dummy = builder.dummy();
                    builder.index.insert(label.clone(), dummy);
                }
            }
        }
        for occurrence in &term.occurrences {
            for label in &occurrence.derivatives {
                if !builder.index.contains_key(label) {
                    let dummy = builder.dummy();
                    builder.index.insert(label.clone(), dummy);
                }
            }
        }
        for (a, b) in contractions {
            let (kind, _) = label_space(&a);
            let metric = match kind.as_str() {
                "lor" => ETS.metric.call((builder.lorentz(&a), builder.lorentz(&b))),
                _ => ETS.metric.call((builder.slot(&a), builder.slot(&b))),
            };
            value *= metric;
        }
        // derivatives: (-i) p^mu of the leg
        for (occurrence, leg) in term.occurrences.iter().zip(&assignment) {
            for label in &occurrence.derivatives {
                value = value * (-Atom::i()) * momentum(leg + 1, scheme.d, &builder.index[label]);
            }
        }
        for factor in &term.factors {
            let Head::Tensor(head) = &factor.head else {
                return None;
            };
            let l = &factor.labels;
            let image = match head.as_str() {
                "g" => ETS
                    .metric
                    .call((builder.lorentz(&l[0]), builder.lorentz(&l[1]))),
                "gbar" => builder.projected(&l[0], &l[1], false),
                "ghat" => builder.projected(&l[0], &l[1], true),
                "delta" => ETS.metric.call((builder.slot(&l[0]), builder.slot(&l[1]))),
                "gamma" => gamma_tensor(
                    builder.slot(&l[1]),
                    builder.slot(&l[2]),
                    builder.lorentz(&l[0]),
                ),
                "gammabar" | "gammahat" => {
                    let x = builder.dummy();
                    let hat = head == "gammahat";
                    let embedding = if hat {
                        idenso::dirac::BMHV.hat
                    } else {
                        idenso::dirac::BMHV.bar
                    };
                    let barred = if hat {
                        Minkowski {}.new_rep(scheme.dh).to_symbolic([x])
                    } else {
                        Minkowski {}.new_rep(4).to_symbolic([x])
                    };
                    embedding.call((builder.lorentz(&l[0]), &barred))
                        * gamma_tensor(builder.slot(&l[1]), builder.slot(&l[2]), barred)
                }
                "gamma5" => AGS.gamma5.call((builder.slot(&l[0]), builder.slot(&l[1]))),
                "PL" => AGS.projm.call((builder.slot(&l[0]), builder.slot(&l[1]))),
                "PR" => AGS.projp.call((builder.slot(&l[0]), builder.slot(&l[1]))),
                "eps" => {
                    let mut epsilon = FunctionBuilder::new(*EPSILON_SYMBOL);
                    for label in l {
                        epsilon = epsilon.add_arg(builder.lorentz(label));
                    }
                    Atom::i() * epsilon.finish()
                }
                "T" => {
                    let (_, factor) = label_space(&l[0]);
                    if factor != "G" {
                        return None;
                    }
                    CS.t.call((
                        builder.adjoint(&l[0]),
                        builder.fundamental(&l[2]),
                        symbol!("spenso::dind").call((builder.fundamental(&l[1]),)),
                    ))
                }
                "f" => {
                    let (_, factor) = label_space(&l[0]);
                    if factor != "G" {
                        return None;
                    }
                    CS.f.call((
                        builder.adjoint(&l[0]),
                        builder.adjoint(&l[2]),
                        builder.adjoint(&l[1]),
                    ))
                }
                _ => return None,
            };
            value *= image;
        }
        let odd_legs: Vec<usize> = term
            .occurrences
            .iter()
            .zip(&assignment)
            .filter(|(o, _)| odd[&o.field])
            .map(|(_, leg)| *leg)
            .collect();
        if crate::oracle::sign_of(&odd_legs) {
            value = -value;
        }
        // an index of a group other than the native colour factor has no image
        for label in term.labels() {
            let (kind, factor) = label_space(&label);
            if (kind == "adj" || kind == "fund") && factor != "G" || kind == "flav" {
                return None;
            }
        }
        out += value;
    }
    Some(out)
}
