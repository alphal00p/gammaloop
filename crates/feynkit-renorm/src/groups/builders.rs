//! Symbolic builders of the group module: the generator of a representation
//! and the structure constants as coefficients of local functionals, fresh
//! labels for the slots of a field, flavour-matrix parameters, and the
//! simplifier that knows the dimensions of the model's index spaces.
//!
//! These are the symbolic counterparts of the explicit tables of
//! [`crate::groups`] and [`crate::groups::explicit`]: the action, the BRST
//! operator and the vertex rules ([`crate::action`], [`crate::brst`],
//! [`crate::rules`]) build every group-theory coefficient here and nowhere
//! else (the group module is the one home of group theory).
//!
//! Conventions: unit-coupling generators `(T^a_R)_{ij}` are `T(a, i, j)` in the fundamental,
//! `-T(a, j, i)` in the antifundamental, `-i f(a, i, j)` in the adjoint, the charge `q` for a U(1) factor and `0` for a
//! singlet; the coupling `g_r` multiplies them where they are used.
//!
//! # Examples
//!
//! ```
//! use feynkit_renorm::{fields::Space, functional::{fresh, heads}, groups::{GaugeFactor, Rep, builders::generator_expr}};
//!
//! let su3 = GaugeFactor::new("G", "SU(3)", "g_s")?;
//! let (a, i, j) = (
//!     fresh(&Space::Adjoint { factor: "G".into(), dim: 8 }),
//!     fresh(&Space::Fundamental { factor: "G".into(), dim: 3 }),
//!     fresh(&Space::Fundamental { factor: "G".into(), dim: 3 }),
//! );
//! assert_eq!(generator_expr(&su3, &Rep::Antifundamental, &a, &i, &j)?, -heads().t.call((&a, &j, &i)));
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};

use crate::{
    fields::{FieldError, FieldTable, Space},
    functional::{
        FunctionalError, LabelKind, absorb, barred_meets_hatted, factors, fresh, heads,
        label_factor, label_kind, labels_in, parameter, small_integer, splice_renamed, terms,
    },
    groups::{GaugeFactor, GroupError, Rep},
    spec::Model,
};

/// The unit-coupling generator `(T^a_R)_{ij}` of the representation `rep` of
/// `factor` as a coefficient: `T(a,i,j)` (F), `-T(a,j,i)` (Fbar),
/// `-i f(a,i,j)` (A), `0` (singlet of SU(N)), the charge `q` (U(1); the labels
/// are not used). Refuses a representation of another factor kind by name
/// ([`GroupError::UnsupportedRepresentation`]).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{fresh, heads}, groups::{GaugeFactor, Rep, builders::generator_expr}};
/// use symbolica::{atom::Atom, domains::rational::Rational};
///
/// let w = GaugeFactor::new("W", "SU(2)", "g")?;
/// let b = GaugeFactor::new("B", "U(1)", "gp")?;
/// let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
/// let (i, j) = (fresh(&Space::Adjoint { factor: "W".into(), dim: 3 }), fresh(&Space::Adjoint { factor: "W".into(), dim: 3 }));
/// assert_eq!(generator_expr(&w, &Rep::Adjoint, &a, &i, &j)?, -Atom::i() * heads().f.call((&a, &i, &j)));
/// assert_eq!(generator_expr(&b, &Rep::Charge(Rational::new(-1, 3)), &a, &i, &j)?, Atom::num(Rational::new(-1, 3)));
/// assert!(generator_expr(&b, &Rep::Fundamental, &a, &i, &j).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn generator_expr(
    factor: &GaugeFactor,
    rep: &Rep,
    a: &Atom,
    i: &Atom,
    j: &Atom,
) -> Result<Atom, GroupError> {
    factor.check_rep(rep)?;
    let h = heads();
    Ok(match rep {
        Rep::Charge(q) => Atom::num(q.clone()),
        Rep::Singlet => Atom::Zero,
        Rep::Fundamental => h.t.call((a, i, j)),
        Rep::Antifundamental => -h.t.call((a, j, i)),
        Rep::Adjoint => -Atom::i() * h.f.call((a, i, j)),
    })
}

/// The unit-coupling structure constants `f^{abc}` of `factor` (`0` for U(1)).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{fresh, heads}, groups::{GaugeFactor, builders::structure_expr}};
///
/// let adj = Space::Adjoint { factor: "G".into(), dim: 8 };
/// let (a, b, c) = (fresh(&adj), fresh(&adj), fresh(&adj));
/// assert_eq!(structure_expr(&GaugeFactor::new("G", "SU(3)", "g_s")?, &a, &b, &c), heads().f.call((&a, &b, &c)));
/// assert!(structure_expr(&GaugeFactor::new("B", "U(1)", "gp")?, &a, &b, &c).is_zero());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn structure_expr(factor: &GaugeFactor, a: &Atom, b: &Atom, c: &Atom) -> Atom {
    if factor.is_abelian() {
        Atom::Zero
    } else {
        heads().f.call((a, b, c))
    }
}

/// The index space of the adjoint of a non-abelian factor (`None` for U(1)).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, groups::{GaugeFactor, builders::adjoint_space}};
///
/// let w = GaugeFactor::new("W", "SU(2)", "g")?;
/// assert_eq!(adjoint_space(&w), Some(Space::Adjoint { factor: "W".into(), dim: 3 }));
/// assert_eq!(adjoint_space(&GaugeFactor::new("B", "U(1)", "gp")?), None);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn adjoint_space(factor: &GaugeFactor) -> Option<Space> {
    (!factor.is_abelian()).then(|| Space::Adjoint {
        factor: factor.name().to_owned(),
        dim: factor.dim_adjoint(),
    })
}

/// Fresh labels for the slots of a field (one per slot, in slot order).
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{functional::{LabelKind, label_kind}, groups::builders::slot_labels};
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let q = slot_labels(model.fields(), "Q")?;
/// assert_eq!(q.iter().map(|l| label_kind(l.as_view()).unwrap()).collect::<Vec<_>>(),
///            vec![LabelKind::Spinor, LabelKind::Fundamental, LabelKind::Fundamental]);
/// assert_ne!(slot_labels(model.fields(), "Q")?, q);
/// # use symbolica::atom::AtomCore;
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn slot_labels(fields: &FieldTable, field: &str) -> Result<Vec<Atom>, FieldError> {
    Ok(fields
        .field(field)?
        .slots
        .iter()
        .map(|slot| fresh(&slot.space))
        .collect())
}

/// A flavour-matrix parameter `y(i, j)`, or the plain parameter `y` when both
/// flavour labels are absent (one generation). One missing label is refused.
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{fresh, parameter}, groups::builders::flavour_tensor};
/// use symbolica::atom::Atom;
///
/// let one = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// assert_eq!(flavour_tensor(&one, "y_u", None, None)?, Atom::var(parameter(&one, "y_u")?));
/// let three = feynkit_renorm::spec::Model::builtin("sm")?;
/// let (i, j) = (fresh(&Space::Flavour { dim: 3 }), fresh(&Space::Flavour { dim: 3 }));
/// assert_eq!(flavour_tensor(&three, "y_u", Some(&i), Some(&j))?, parameter(&three, "y_u")?.call((&i, &j)));
/// assert!(flavour_tensor(&three, "y_u", Some(&i), None).is_err());
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn flavour_tensor(
    model: &Model,
    name: &str,
    i: Option<&Atom>,
    j: Option<&Atom>,
) -> Result<Atom, FunctionalError> {
    let symbol = parameter(model, name)?;
    match (i, j) {
        (None, None) => Ok(Atom::var(symbol)),
        (Some(i), Some(j)) => Ok(symbol.call((i, j))),
        _ => Err(FunctionalError::Legs(format!(
            "flavour matrix {name} with one missing flavour index"
        ))),
    }
}

/// The simplifier of a model ([`simplifier`]): absorption of metrics and
/// Kronecker deltas, then the traces that the model's index spaces fix.
///
/// It evaluates `delta(x, x)` to the dimension of the space of `x` (adjoint
/// `N^2 - 1`, fundamental `N`, flavour the number of generations, spinor `4`),
/// `g(mu, mu) = d`, `gbar(mu, mu) = 4`, `ghat(mu, mu) = d - 4`, and the traces
/// of one generator or of `d^{abc}` over a pair of its own indices to zero
/// (`T(a, i, i) = 0`, `dsym(a, a, b) = 0`; `f(a, a, b) = 0` by antisymmetry).
/// Contracted labels are contracted (the oracle's rules of `tensors.Simplifier`
/// that need no Dirac algebra): momenta into scalar products
/// (`p(k,a) p(l,a) = sp(k,l)`, `p(k,a) gbar(a,b) p(l,b) = spbar(k,l)`,
/// `p(k,a) ghat(a,b) p(l,b) = sphat(k,l)`), the projector metrics among
/// themselves (`gbar gbar = gbar`, `ghat ghat = ghat`, `gbar ghat = 0`) and into
/// gammas and `eps` (`gamma.gbar = gammabar`, `gamma.ghat = gammahat`,
/// `gammabar.ghat = gammahat.gbar = 0`, `eps.gbar = eps`, `eps.ghat = 0`), and
/// last any barred slot (`gbar`, `gammabar`, `eps`) left contracted with a
/// hatted one (`ghat`, `gammahat`) to zero (`eps.gammahat = gammabar.gammahat =
/// 0`, whatever the order of the factors and the names of the dummies; the
/// same pass as the projector algebra's, `functional::project_term`). A full
/// object is never split. Nothing else: no Dirac or Lie algebra. Equalities
/// beyond this are decided by the exact fingerprints of [`crate::fingerprint`].
///
/// # Examples
///
/// ```
/// use feynkit_renorm::{fields::Space, functional::{fresh, heads}, groups::builders::simplifier};
/// use symbolica::atom::Atom;
///
/// let model = feynkit_renorm::spec::Model::builtin("sm_one_family")?;
/// let s = simplifier(&model);
/// let a = fresh(&Space::Adjoint { factor: "G".into(), dim: 8 });
/// assert_eq!(s.simplify(&heads().delta.call((&a, &a))), Atom::num(8));
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct Simplifier {
    dims: BTreeMap<String, (usize, usize)>,
    /// `None` for a symbolic multiplicity: a closed flavour delta is left as it is
    generations: Option<usize>,
}

/// The [`Simplifier`] of a model: it knows `N` and `N^2 - 1` of every SU(N)
/// factor and the number of generations. For a symbolic multiplicity the
/// dimension of the flavour space is unknown (`None`): a closed flavour delta
/// is left as it is, never replaced by the sampling size.
///
/// # Examples
///
/// See [`Simplifier`].
///
/// ```
/// let model = feynkit_renorm::spec::Model::builtin("sm")?;
/// let s = feynkit_renorm::groups::builders::simplifier(&model);
/// assert_eq!(s.dimension(&feynkit_renorm::fields::Space::Flavour { dim: 3 }), Some(3));
/// let sampled = feynkit_renorm::spec::Model::builtin_sampled("sm_ng", feynkit_renorm::spec::SamplingSize { minimum: 3, margin: 0 })?;
/// let s = feynkit_renorm::groups::builders::simplifier(&sampled);
/// assert_eq!(s.dimension(&feynkit_renorm::fields::Space::Flavour { dim: 3 }), None);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn simplifier(model: &Model) -> Simplifier {
    let dims = model
        .group()
        .factors()
        .iter()
        .filter(|f| !f.is_abelian())
        .map(|f| (f.name().to_owned(), (f.n(), f.dim_adjoint())))
        .collect();
    Simplifier {
        dims,
        generations: (!model.is_symbolic()).then(|| model.generations()),
    }
}

impl Simplifier {
    /// The dimension of an index space (`None` for the Lorentz space, whose
    /// dimension is the symbol `d`).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::fields::Space;
    ///
    /// let s = feynkit_renorm::groups::builders::simplifier(&feynkit_renorm::spec::Model::builtin("sm_one_family")?);
    /// assert_eq!(s.dimension(&Space::Fundamental { factor: "W".into(), dim: 2 }), Some(2));
    /// assert_eq!((s.dimension(&Space::Spinor), s.dimension(&Space::Lorentz)), (Some(4), None));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn dimension(&self, space: &Space) -> Option<usize> {
        match space {
            Space::Lorentz => None,
            Space::Spinor => Some(Space::SPINOR_DIM),
            Space::Flavour { .. } => self.generations,
            Space::Adjoint { factor, .. } => self.dims.get(factor).map(|d| d.1),
            Space::Fundamental { factor, .. } => self.dims.get(factor).map(|d| d.0),
        }
    }

    /// The dimension of the space of a label atom.
    fn label_dimension(&self, view: AtomView) -> Option<usize> {
        match label_kind(view)? {
            LabelKind::Lorentz => None,
            LabelKind::Spinor => Some(Space::SPINOR_DIM),
            LabelKind::Flavour => self.generations,
            LabelKind::Adjoint => self.dims.get(&label_factor(view)?).map(|d| d.1),
            LabelKind::Fundamental => self.dims.get(&label_factor(view)?).map(|d| d.0),
        }
    }

    /// The simplified, expanded expression (see [`Simplifier`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_renorm::{fields::Space, functional::{fresh, heads}, groups::builders::simplifier};
    /// use symbolica::atom::{Atom, AtomCore};
    ///
    /// let s = simplifier(&feynkit_renorm::spec::Model::builtin("sm_one_family")?);
    /// let h = heads();
    /// let (mu, nu) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    /// let a = fresh(&Space::Adjoint { factor: "W".into(), dim: 3 });
    /// let i = fresh(&Space::Fundamental { factor: "W".into(), dim: 2 });
    /// // g(mu,nu) ghat(nu,mu) = d - 4 and T(a,i,i) = 0
    /// assert_eq!(s.simplify(&(h.g.call((&mu, &nu)) * h.ghat.call((&nu, &mu)))), Atom::var(h.d) - Atom::num(4));
    /// assert!(s.simplify(&h.t.call((&a, &i, &i))).is_zero());
    /// // contracted momenta: p(1,mu)^2 = sp(1,1), p(1,mu) gbar(mu,nu) p(2,nu) = spbar(1,2)
    /// assert_eq!(s.simplify(&h.p.call((1, &mu)).pow(Atom::num(2))), h.sp.call((1, 1)));
    /// assert_eq!(s.simplify(&(h.p.call((1, &mu)) * h.gbar.call((&mu, &nu)) * h.p.call((2, &nu)))), h.spbar.call((1, 2)));
    /// // gbar ghat = 0
    /// let rho = fresh(&Space::Lorentz);
    /// assert!(s.simplify(&(h.gbar.call((&mu, &nu)) * h.ghat.call((&nu, &rho)))).is_zero());
    /// // a barred tensor met by a hatted gamma, directly or through a barred metric: zero
    /// let (b, c, e) = (fresh(&Space::Lorentz), fresh(&Space::Lorentz), fresh(&Space::Lorentz));
    /// let (s1, s2) = (fresh(&Space::Spinor), fresh(&Space::Spinor));
    /// let eps = h.eps.call((&b, &c, &e, &mu));
    /// assert!(s.simplify(&(&eps * h.gammahat.call((&mu, &s1, &s2)))).is_zero());
    /// assert!(s.simplify(&(&eps * h.gbar.call((&mu, &nu)) * h.gammahat.call((&nu, &s1, &s2)))).is_zero());
    /// // a barred gamma on the tensor stays
    /// assert!(!s.simplify(&(&eps * h.gammabar.call((&mu, &s1, &s2)))).is_zero());
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn simplify(&self, expr: &Atom) -> Atom {
        let h = heads();
        let absorbed = absorb(expr);
        let contracted: Atom = terms(&absorbed).into_iter().map(contract_term).sum();
        contracted
            .expand()
            .replace_map(|view, _, out| {
                let AtomView::Fun(fun) = view else {
                    return;
                };
                let s = fun.get_symbol();
                let args: Vec<AtomView> = fun.iter().collect();
                if args.len() == 2 && args[0] == args[1] {
                    if s == h.delta {
                        if let Some(n) = self.label_dimension(args[0]) {
                            **out = Atom::num(n as i64);
                        }
                    } else if s == h.gbar {
                        **out = Atom::num(4);
                    } else if s == h.ghat {
                        **out = Atom::var(h.d) - Atom::num(4);
                    } else if s == h.g {
                        **out = Atom::var(h.d);
                    }
                } else if args.len() == 3
                    && ((s == h.t && args[1] == args[2])
                        || (s == h.dsym && (args[0] == args[1] || args[1] == args[2])))
                {
                    **out = Atom::Zero;
                }
            })
            .expand()
    }
}

/// The factors of a product term, positive integer powers of a function
/// written out (`p(k,a)^2 = p(k,a) p(k,a)`).
fn unrolled(view: AtomView) -> Vec<Atom> {
    let mut out = Vec::new();
    for f in factors(view) {
        if let AtomView::Pow(pow) = f {
            let (base, exp) = pow.get_base_exp();
            if let (AtomView::Fun(_), Some(n)) = (base, small_integer(exp))
                && n > 0
            {
                out.extend((0..n).map(|_| base.to_owned()));
                continue;
            }
        }
        out.push(f.to_owned());
    }
    out
}

/// The head and the arguments of a function factor.
fn head_args(atom: &Atom) -> Option<(Symbol, Vec<Atom>)> {
    let AtomView::Fun(fun) = atom.as_view() else {
        return None;
    };
    Some((fun.get_symbol(), fun.iter().map(|a| a.to_owned()).collect()))
}

/// The contractions of [`Simplifier::simplify`] on one product term.
fn contract_term(view: AtomView) -> Atom {
    let h = heads();
    let mut parts = unrolled(view);
    'outer: loop {
        for k in 0..parts.len() {
            let Some((s, args)) = head_args(&parts[k]) else {
                continue;
            };
            // p(n,a) p(m,a) = sp(n,m)
            if s == h.p && args.len() == 2 {
                if let Some(j) = (0..parts.len()).find(|&j| {
                    j != k
                        && head_args(&parts[j])
                            .is_some_and(|(t, b)| t == h.p && b.len() == 2 && b[1] == args[1])
                }) {
                    let (_, b) = head_args(&parts[j]).expect("found above");
                    parts[k] = h.sp.call((&args[0], &b[0]));
                    let _ = parts.remove(j);
                    continue 'outer;
                }
                continue;
            }
            let bar = s == h.gbar;
            if !(bar || s == h.ghat) || args.len() != 2 {
                continue;
            }
            if args[0] == args[1] {
                parts[k] = if bar {
                    Atom::num(4)
                } else {
                    Atom::var(h.d) - Atom::num(4)
                };
                continue 'outer;
            }
            for (x, y) in [(&args[0], &args[1]), (&args[1], &args[0])] {
                let Some(j) =
                    (0..parts.len()).find(|&j| j != k && labels_in(parts[j].as_view()).contains(x))
                else {
                    continue;
                };
                let Some((t, b)) = head_args(&parts[j]) else {
                    continue;
                };
                let rename_x = |b: &[Atom]| -> Vec<Atom> {
                    b.iter()
                        .map(|l| if l == x { y.clone() } else { l.clone() })
                        .collect()
                };
                if t == h.gbar || t == h.ghat {
                    if parts[j] == parts[k] {
                        // gbar(a,b)^2 = 4, ghat(a,b)^2 = d - 4
                        parts[k] = if bar {
                            Atom::num(4)
                        } else {
                            Atom::var(h.d) - Atom::num(4)
                        };
                    } else if (t == h.gbar) == bar {
                        parts[k] = t.call_args(rename_x(&b).iter());
                    } else {
                        return Atom::Zero;
                    }
                    let _ = parts.remove(j);
                    continue 'outer;
                }
                if (t == h.gamma || t == h.gammabar || t == h.gammahat) && b.len() == 3 && b[0] == x
                {
                    let target = if bar { h.gammabar } else { h.gammahat };
                    if t != h.gamma && t != target {
                        return Atom::Zero;
                    }
                    parts[j] = target.call((y, &b[1], &b[2]));
                    let _ = parts.remove(k);
                    continue 'outer;
                }
                if t == h.eps {
                    if !bar {
                        return Atom::Zero;
                    }
                    // the renamed tensor split into its factors, as in `functional::project_term`: `call_args`
                    // normalises, so a label renamed out of order gives the signed product `-eps(..)`, which
                    // `head_args` would not read as `eps` again (a later `ghat` on it would not give zero, a
                    // later `gbar` would not be absorbed); a rename onto a repeated label makes the term zero
                    let renamed = t.call_args(rename_x(&b).iter());
                    if renamed.is_zero() {
                        return Atom::Zero;
                    }
                    splice_renamed(&mut parts, j, k, &renamed);
                    continue 'outer;
                }
                if t == h.p && b.len() == 2 && b[1] == x {
                    // p(n,x) proj(x,y) p(m,y): a scalar product of the projected momenta
                    let other = (0..parts.len()).find(|&i| {
                        i != k
                            && i != j
                            && head_args(&parts[i])
                                .is_some_and(|(u, c)| u == h.p && c.len() == 2 && c[1] == y)
                    });
                    if let Some(i) = other {
                        let (_, c) = head_args(&parts[i]).expect("found above");
                        let sp = if bar { h.spbar } else { h.sphat };
                        parts[k] = sp.call((&b[0], &c[0]));
                        let (hi, lo) = if i > j { (i, j) } else { (j, i) };
                        let _ = parts.remove(hi);
                        let _ = parts.remove(lo);
                        continue 'outer;
                    }
                }
            }
        }
        break;
    }
    // a barred slot left contracted with a hatted one (directly, or once a projector between them was absorbed into
    // either side, depending on the names of the dummies): zero, as in `functional::project_term`
    if barred_meets_hatted(&parts) {
        return Atom::Zero;
    }
    Atom::mul_many(parts.iter())
}
