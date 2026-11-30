use std::sync::LazyLock;

use spenso::metric;
use spenso::network::library::symbolic::{ETS, ExplicitKey};
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::symbolica_utils::{SpensoPrintBackend, SpensoPrintSettings};
use spenso::structure::Canonicalized;
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use spenso::structure::slot::{AbsInd, DummyAind, ParseableAind, SlotMatch, SlotMatcher};
use spenso::utils::to_superscript;
use symbolica::atom::{Atom, AtomCore, AtomView, Symbol};
use symbolica::function;
use symbolica::printer::PrintState;

#[cfg(test)]
use symbolica::symbol;

use crate::rep_symbols::RS;
use crate::shorthands::bracket::BracketNormalizer;
use crate::tensor::TensorProofs;
use crate::{IndexTooling, bis, gamma, gamma0};

use super::representations::Bispinor;

pub struct GammaLibrary {
    pub gamma: Symbol,
    pub gammaconj: Symbol,
    pub gammaadj: Symbol,
    pub gamma0: Symbol,
    pub projp: Symbol,
    pub projm: Symbol,
    pub gamma5: Symbol,
    pub charge_conjugation: Symbol,
    pub sigma: Symbol,
}

spenso::symbolica_init_lazy_static! {
pub static AGS, AGS_INNER: GammaLibrary = || GammaLibrary {
    gamma: spenso::tensor_symbol!(
        "spenso::gamma"; Linear;
        print = |a, opt, _state| {
            match SpensoPrintSettings::resolve(opt) {
                Some(resolved) => {
                    let (script_open, script_close) = resolved.script_delimiters();
                    let SpensoPrintSettings {
                        parens,
                        symbol_scripts,
                        commas,
                        ..
                    } = resolved.presentation;

                    let AtomView::Fun(f) = a else {
                        return None;
                    };
                    if f.get_nargs() != 3 {
                        return None;
                    }
                    let mut argitem = f.iter();
                    let i = argitem.next().unwrap();
                    let j = argitem.next().unwrap();
                    let mu = argitem.next().unwrap();

                    let mut out = match resolved.backend {
                        SpensoPrintBackend::Latex => r"\gamma",
                        SpensoPrintBackend::Plain | SpensoPrintBackend::Typst => "γ",
                    }
                    .to_string();
                    if symbol_scripts {
                        out.push('^');
                    }
                    if opt.color_builtin_symbols {
                        out = nu_ansi_term::Color::Magenta.paint(out).to_string();
                    }

                    if parens {
                        out.push(script_open);
                    }
                    mu.format(&mut out, opt, PrintState::new()).unwrap();

                    let mut skip = false;
                    if let (AtomView::Var(v), AtomView::Var(w)) = (i, j) {
                        if v.get_symbol() == SPENSO_TAG.chain_in
                            && w.get_symbol() == SPENSO_TAG.chain_out
                        {
                            skip = true;
                        } else if v.get_symbol() == SPENSO_TAG.chain_out
                            && w.get_symbol() == SPENSO_TAG.chain_in
                        {
                            skip = true;
                            out.push('T');
                        }
                    }

                    if !skip {
                        out.push(',');
                        i.format(&mut out, opt, PrintState::new()).unwrap();
                        if commas {
                            out.push(',');
                        } else {
                            out.push(' ');
                        }
                        j.format(&mut out, opt, PrintState::new()).unwrap();
                    }
                    if parens {
                        out.push(script_close);
                    }

                    Some(out)
                }
                _ => None,
            }
        }
    ),
    gammaadj: spenso::tensor_symbol!("spenso::gammaadj"),
    projp: spenso::tensor_symbol!(
        "spenso::projp",
        print = |a, opt, _state| {
            match SpensoPrintSettings::resolve(opt) {
                Some(resolved) => {
                    let (script_open, script_close) = resolved.script_delimiters();
                    let SpensoPrintSettings {
                        parens,
                        symbol_scripts,
                        commas,
                        ..
                    } = resolved.presentation;

                    let AtomView::Fun(f) = a else {
                        return None;
                    };
                    if f.get_nargs() != 2 {
                        return None;
                    }
                    let mut argitem = f.iter();
                    let i = argitem.next().unwrap();
                    let j = argitem.next().unwrap();

                    let mut out = match resolved.backend {
                        SpensoPrintBackend::Latex => r"\mathbb{P}_{+}",
                        SpensoPrintBackend::Typst => "ℙ_p",
                        SpensoPrintBackend::Plain => "ℙₚ",
                    }
                    .to_string();

                    if symbol_scripts {
                        out.push('^');
                    }
                    if opt.color_builtin_symbols {
                        out = nu_ansi_term::Color::Magenta.paint(out).to_string();
                    }

                    if parens {
                        out.push(script_open);
                    }
                    i.format(&mut out, opt, PrintState::new()).unwrap();
                    if commas {
                        out.push(',');
                    } else {
                        out.push(' ');
                    }
                    j.format(&mut out, opt, PrintState::new()).unwrap();
                    if parens {
                        out.push(script_close);
                    }

                    Some(out)
                }
                _ => None,
            }
        }
    ),
    projm: spenso::tensor_symbol!(
        "spenso::projm",
        print = |a, opt, _state| {
            match SpensoPrintSettings::resolve(opt) {
                Some(resolved) => {
                    let (script_open, script_close) = resolved.script_delimiters();
                    let SpensoPrintSettings {
                        parens,
                        symbol_scripts,
                        commas,
                        ..
                    } = resolved.presentation;

                    let AtomView::Fun(f) = a else {
                        return None;
                    };
                    if f.get_nargs() != 2 {
                        return None;
                    }
                    let mut argitem = f.iter();
                    let i = argitem.next().unwrap();
                    let j = argitem.next().unwrap();
                    let mut out = match resolved.backend {
                        SpensoPrintBackend::Latex => r"\mathbb{P}_{-}",
                        SpensoPrintBackend::Typst => "ℙ_m",
                        SpensoPrintBackend::Plain => "ℙₘ",
                    }
                    .to_string();

                    if symbol_scripts {
                        out.push('^');
                    }
                    if opt.color_builtin_symbols {
                        out = nu_ansi_term::Color::Magenta.paint(out).to_string();
                    }

                    if parens {
                        out.push(script_open);
                    }
                    i.format(&mut out, opt, PrintState::new()).unwrap();
                    if commas {
                        out.push(',');
                    } else {
                        out.push(' ');
                    }
                    j.format(&mut out, opt, PrintState::new()).unwrap();
                    if parens {
                        out.push(script_close);
                    }

                    Some(out)
                }
                _ => None,
            }
        }
    ),
    gamma5: spenso::tensor_symbol!(
        "spenso::gamma5",
        print = |a, opt, _state| {
            match SpensoPrintSettings::resolve(opt) {
                Some(resolved) => {
                    let (script_open, script_close) = resolved.script_delimiters();
                    let SpensoPrintSettings {
                        parens,
                        symbol_scripts,
                        commas,
                        ..
                    } = resolved.presentation;

                    let AtomView::Fun(f) = a else {
                        return None;
                    };
                    if f.get_nargs() != 2 {
                        return None;
                    }
                    let mut argitem = f.iter();
                    let i = argitem.next().unwrap();
                    let j = argitem.next().unwrap();

                    let mut out = match resolved.backend {
                        SpensoPrintBackend::Latex => r"\gamma_{5}".to_string(),
                        SpensoPrintBackend::Typst => "γ_5".to_string(),
                        SpensoPrintBackend::Plain => format!("γ{}", to_superscript(5)),
                    };
                    if symbol_scripts {
                        out.push('^');
                    }
                    if opt.color_builtin_symbols {
                        out = nu_ansi_term::Color::Magenta.paint(out).to_string();
                    }

                    if parens {
                        out.push(script_open);
                    }
                    i.format(&mut out, opt, PrintState::new()).unwrap();
                    if commas {
                        out.push(',');
                    } else {
                        out.push(' ');
                    }
                    j.format(&mut out, opt, PrintState::new()).unwrap();
                    if parens {
                        out.push(script_close);
                    }

                    Some(out)
                }
                _ => None,
            }
        }
    ),
    sigma: spenso::tensor_symbol!("spenso::sigma"),
    gamma0: spenso::tensor_symbol!("spenso::gamma0"; Real, Symmetric; print = |a, opt, _state| {
        match SpensoPrintSettings::resolve(opt) {
            Some(resolved) => {
                let (script_open, script_close) = resolved.script_delimiters();
                let SpensoPrintSettings {
                    parens,
                    symbol_scripts,
                    commas,
                    ..
                } = resolved.presentation;

                let AtomView::Fun(f) = a else {
                    return None;
                };
                if f.get_nargs() != 2 {
                    return None;
                }
                let mut argitem = f.iter();
                let i = argitem.next().unwrap();
                let j = argitem.next().unwrap();

                let mut out = match resolved.backend {
                    SpensoPrintBackend::Latex => r"\gamma_{0}".to_string(),
                    SpensoPrintBackend::Typst => "γ_0".to_string(),
                    SpensoPrintBackend::Plain => format!("γ{}", to_superscript(0)),
                };
                if symbol_scripts {
                    out.push('^');
                }
                if opt.color_builtin_symbols {
                    out = nu_ansi_term::Color::Magenta.paint(out).to_string();
                }

                if parens {
                    out.push(script_open);
                }
                i.format(&mut out, opt, PrintState::new()).unwrap();
                if commas {
                    out.push(',');
                } else {
                    out.push(' ');
                }
                j.format(&mut out, opt, PrintState::new()).unwrap();
                if parens {
                    out.push(script_close);
                }

                Some(out)
            }
            _ => None,
        }
    }),
    gammaconj: spenso::tensor_symbol!("spenso::gammaconj"),
    // ALOHA's Weyl convention C = -i gamma^2 gamma^0: C* = C and C^T = -C.
    charge_conjugation: spenso::tensor_symbol!("spenso::charge_conjugation"; Real, Antisymmetric),
};
}

impl GammaLibrary {
    #[cfg(test)]
    pub(crate) fn initialize_tensor_symbols(&self) {
        let _ = self.gamma;
    }
}

fn require_gamma_port(argument: &Atom, representation: LibraryRep, position: &str, label: &str) {
    let expected = representation.symbol();
    let matches_representation = matches!(
        argument.as_view(),
        AtomView::Fun(function) if function.get_symbol() == expected
    );
    assert!(
        matches_representation,
        "gamma {position} argument must be a {label} slot"
    );
}

/// Build an explicit gamma tensor after checking its public port order.
///
/// The port order is the storage order used by Idenso and Spenso:
/// `(bispinor-in, bispinor-out, Minkowski)`.
pub fn gamma_tensor(first: Atom, second: Atom, lorentz: Atom) -> Atom {
    require_gamma_port(&first, LibraryRep::from(Bispinor {}), "first", "bispinor");
    require_gamma_port(&second, LibraryRep::from(Bispinor {}), "second", "bispinor");
    require_gamma_port(
        &lorentz,
        LibraryRep::from(Minkowski {}),
        "third",
        "Minkowski",
    );

    symbolica::atom::FunctionBuilder::new(AGS.gamma)
        .add_arg(first)
        .add_arg(second)
        .add_arg(lorentz)
        .finish()
}

/// A two-bispinor matrix key with its logical row/column order retained.
/// Shared component libraries use this constructor for additional Dirac matrices.
pub fn spinor_matrix_structure<Aind: AbsInd>(
    symbol: Symbol,
    dim: impl Into<Dimension>,
) -> Canonicalized<ExplicitKey<Aind>> {
    let dim = dim.into();
    ExplicitKey::from_iter(
        [Bispinor {}.new_rep(dim), Bispinor {}.new_rep(dim)],
        symbol,
        None,
    )
}

fn gamma_matrix_structure<Aind: AbsInd>(
    symbol: Symbol,
    dim: impl Into<Dimension>,
) -> Canonicalized<ExplicitKey<Aind>> {
    ExplicitKey::from_iter(
        [
            Bispinor {}.new_rep(4).cast(),
            Bispinor {}.new_rep(4).cast(),
            LibraryRep::from(Minkowski {}).new_rep(dim),
        ],
        symbol,
        None,
    )
}

macro_rules! gamma_matrix_structure_methods {
    ($($structure:ident, $field:ident;)*) => {
        $(
            pub fn $structure<Aind: AbsInd>(
                &self,
                dim: impl Into<Dimension>,
            ) -> Canonicalized<ExplicitKey<Aind>> {
                gamma_matrix_structure(self.$field, dim)
            }
        )*
    };
}

impl GammaLibrary {
    gamma_matrix_structure_methods! {
        gamma_strct, gamma;
        gamma_conj_strct, gammaconj;
        gamma_adj_strct, gammaadj;
    }

    pub fn gamma0_strct<Aind: AbsInd>(
        &self,
        dim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        spinor_matrix_structure(self.gamma0, dim)
    }

    pub fn projm_strct<Aind: AbsInd>(
        &self,
        dim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        spinor_matrix_structure(self.projm, dim)
    }

    pub fn projp_strct<Aind: AbsInd>(
        &self,
        dim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        spinor_matrix_structure(self.projp, dim)
    }

    pub fn gamma5_strct<Aind: AbsInd>(
        &self,
        dim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        spinor_matrix_structure(self.gamma5, dim)
    }

    /// Canonicalizes sigma while retaining the logical port order
    /// `[mink(dim), mink(dim), bis(4), bis(4)]` in its layout.
    pub fn sigma_strct<Aind: AbsInd>(
        &self,
        dim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        let dim = dim.into();
        ExplicitKey::from_iter(
            [
                LibraryRep::from(Minkowski {}).new_rep(dim),
                LibraryRep::from(Minkowski {}).new_rep(dim),
                Bispinor {}.new_rep(4).cast(),
                Bispinor {}.new_rep(4).cast(),
            ],
            self.sigma,
            None,
        )
    }
}

pub struct PolSymbols {
    pub eps: Symbol,
    pub ebar: Symbol,
    pub u: Symbol,
    pub ubar: Symbol,
    pub v: Symbol,
    pub vbar: Symbol,
}

pub static PS: LazyLock<PolSymbols> = LazyLock::new(|| PolSymbols {
    eps: spenso::tensor_symbol!("spenso::ϵ"),
    ebar: spenso::tensor_symbol!("spenso::ϵbar"),
    u: spenso::tensor_symbol!("spenso::u"),
    ubar: spenso::tensor_symbol!("spenso::ubar"),
    v: spenso::tensor_symbol!("spenso::v"),
    vbar: spenso::tensor_symbol!("spenso::vbar"),
});

impl PolSymbols {
    #[cfg(test)]
    pub(crate) fn initialize_tensor_symbols(&self) {
        let _ = self.eps;
    }
}

impl DiracSimplifier<'_> {
    pub(crate) fn factor_gamma_zero(expr: AtomView<'_>) -> Atom {
        Self::factor_gamma_zero_with(expr, |_, _| {})
    }

    /// Matrix and metric constructors declare every argument as a port.
    /// Verify the emitted head and permutation after symmetry normalization.
    fn observe_matrix_ports<'a>(
        head: Symbol,
        value: AtomView<'a>,
        ports: &[Atom],
        observer: impl FnOnce(AtomView<'a>, Vec<Atom>),
    ) {
        let arguments = ports.iter().map(Atom::as_view).collect::<Vec<_>>();
        if let Some((actual, ordered)) =
            TensorProofs::raw_ports_after_argument_permutation(&arguments, value, ports)
            && actual.get_symbol() == head
        {
            observer(actual.as_view(), ordered);
        }
    }

    pub(crate) fn factor_gamma_zero_with(
        expr: AtomView<'_>,
        observer: impl Fn(AtomView<'_>, Vec<Atom>) + Clone + Send + Sync + 'static,
    ) -> Atom {
        let repeated_gamma0 = gamma0!(RS.a__, RS.b__) * gamma0!(RS.b__, RS.c__);

        let gamma0_ia = gamma0!([RS.d_, RS.i_], [RS.d_, RS.a_]);
        let gamma_ab = gamma!([RS.d_, RS.a_], [RS.d_, RS.b_], RS.a__);
        let gamma0_bj = gamma0!([RS.d_, RS.b_], [RS.d_, RS.j_]);

        let gmg = (Atom::var(RS.f_) * gamma0_ia.clone() * gamma_ab.clone() * gamma0_bj.clone()
            + Atom::var(RS.e_) * metric!(bis!(RS.d_, RS.j_), bis!(RS.d_, RS.i_)))
        .to_pattern();

        let gmgn = (Atom::var(RS.f_) * gamma0_ia.clone() * gamma_ab.clone() * gamma0_bj.clone()
            + metric!(bis!(RS.d_, RS.j_), bis!(RS.d_, RS.i_)))
        .to_pattern();
        let factors = [
            gamma0_ia.to_pattern(),
            gamma_ab.to_pattern(),
            gamma0_bj.to_pattern(),
            Atom::var(RS.f_).to_pattern(),
        ];
        let internal_ports = [
            bis!(RS.d_, RS.a_).to_pattern(),
            bis!(RS.d_, RS.b_).to_pattern(),
        ];
        let mut simplified = BracketNormalizer::normalize(expr);
        for (lhs, metric_coefficient) in [
            (gmg, Atom::var(RS.e_).to_pattern()),
            (gmgn, Atom::one().to_pattern()),
        ] {
            let observer = observer.clone();
            let ports = internal_ports.clone();
            let factors = factors.clone();
            simplified = simplified.replace(lhs).with_map(move |matches| {
                let ports = ports
                    .iter()
                    .map(|port| port.replace_wildcards_with_matches(matches))
                    .collect::<Vec<_>>();
                let metric = function!(ETS.metric, &ports[0], &ports[1]);
                Self::observe_matrix_ports(ETS.metric, metric.as_view(), &ports, &observer);
                let first = factors[0].replace_wildcards_with_matches(matches);
                let middle = factors[1].replace_wildcards_with_matches(matches);
                let last = factors[2].replace_wildcards_with_matches(matches);
                let coefficient = factors[3].replace_wildcards_with_matches(matches);
                let metric_coefficient = metric_coefficient.replace_wildcards_with_matches(matches);
                first * (coefficient * middle + metric_coefficient * metric) * last
            });
        }
        let endpoints = [bis!(RS.a__).to_pattern(), bis!(RS.c__).to_pattern()];
        let simplified = simplified
            .replace(repeated_gamma0)
            .repeat()
            .with_map(move |matches| {
                let ports = endpoints
                    .iter()
                    .map(|port| port.replace_wildcards_with_matches(matches))
                    .collect::<Vec<_>>();
                let metric = function!(ETS.metric, &ports[0], &ports[1]);
                Self::observe_matrix_ports(ETS.metric, metric.as_view(), &ports, &observer);
                metric
            });
        BracketNormalizer::normalize(simplified.as_view())
    }

    pub(crate) fn conjugate_matrices<Aind: DummyAind + ParseableAind>(
        expr: AtomView<'_>,
        dummies: &ParseState<Aind>,
    ) -> Atom {
        Self::conjugate_matrices_with(expr, dummies, &mut |_, _| {})
    }

    pub(crate) fn conjugate_matrices_with<Aind: DummyAind + ParseableAind>(
        expr: AtomView<'_>,
        dummies: &ParseState<Aind>,
        observer: &mut impl FnMut(AtomView<'_>, Vec<Atom>),
    ) -> Atom {
        let mut result = expr.to_owned();
        // Allocate the two sandwich connections per occurrence from the
        // enclosing tensor's reservation scope. Original endpoint labels may
        // coincide or contain wildcard-spelled symbols; neither is a template
        // for a generated dummy.
        for (matrix, adjoint, sign) in [
            (AGS.gamma, AGS.gamma, 1),
            (AGS.gamma5, AGS.gamma5, -1),
            (AGS.projm, AGS.projp, 1),
            (AGS.projp, AGS.projm, 1),
        ] {
            let dimension = if matrix == AGS.gamma {
                Atom::var(RS.d_)
            } else {
                Atom::num(4)
            };
            let first = Bispinor {}.to_symbolic([dimension.clone(), Atom::var(RS.i_)]);
            let last = Bispinor {}.to_symbolic([dimension.clone(), Atom::var(RS.j_)]);
            let mut source = symbolica::atom::FunctionBuilder::new(matrix)
                .add_arg(&first)
                .add_arg(&last);
            if matrix == AGS.gamma {
                source = source.add_arg(Atom::var(RS.a__));
            }
            let pattern = source.finish().spenso_conj().to_pattern();
            let root = symbolica::id::MatchSettings::new()
                .min_level(0)
                .max_level(Some(0));
            let mut slots = SlotMatcher::default();
            let mut opaque_level = None;
            result = result.replace_map(|node, context, out| {
                if opaque_level.is_some_and(|level| context.function_level > level) {
                    return;
                }
                opaque_level = None;
                if !matches!(slots.classify(node), SlotMatch::Other) {
                    // Protect literal payloads without assigning an unchanged
                    // replacement, which would rebuild callback-bearing parents.
                    opaque_level = Some(context.function_level);
                    return;
                }
                // Root-level symbolic matching may also select one factor of
                // a product. Only a complete unary conjugate is this rule's
                // replacement boundary; spectators belong to the outer tree.
                if !matches!(node, AtomView::Fun(function)
                    if function.get_symbol() == spenso::network::library::function_lib::INBUILTS.conj
                        && function.get_nargs() == 1)
                {
                    return;
                }
                let Some(matches) = node.pattern_match(&pattern, None, &root).next() else {
                    return;
                };
                let inner_first =
                    Bispinor {}.to_symbolic([dimension.clone(), dummies.fresh_index().to_atom()]);
                let inner_last =
                    Bispinor {}.to_symbolic([dimension.clone(), dummies.fresh_index().to_atom()]);
                let mut middle = symbolica::atom::FunctionBuilder::new(adjoint)
                    .add_arg(&inner_last)
                    .add_arg(&inner_first);
                if matrix == AGS.gamma {
                    middle = middle.add_arg(Atom::var(RS.a__));
                }
                let bind = |expression: Atom| {
                    expression
                        .to_pattern()
                        .replace_wildcards(&matches)
                        .expect("the conjugate pattern binds every generated matrix argument")
                };
                let before = bind(function!(AGS.gamma0, &last, &inner_last));
                let middle = bind(middle.finish());
                let after = bind(function!(AGS.gamma0, &inner_first, &first));
                let before_ports = [bind(last.clone()), bind(inner_last)];
                let after_ports = [bind(inner_first), bind(first.clone())];
                let mut middle_ports = vec![before_ports[1].clone(), after_ports[0].clone()];
                if matrix == AGS.gamma
                    && let AtomView::Fun(conjugate) = node
                    && let Some(AtomView::Fun(original)) = conjugate.iter().next()
                {
                    middle_ports.extend(original.iter().skip(2).map(|argument| argument.to_owned()));
                }
                Self::observe_matrix_ports(
                    AGS.gamma0, before.as_view(), &before_ports, &mut *observer,
                );
                Self::observe_matrix_ports(adjoint, middle.as_view(), &middle_ports, &mut *observer);
                Self::observe_matrix_ports(
                    AGS.gamma0, after.as_view(), &after_ports, &mut *observer,
                );
                **out = Atom::num(sign) * before * middle * after;
            });
        }
        result
    }
}

pub fn id_atom(i: impl Into<Atom>, j: impl Into<Atom>) -> Atom {
    function!(ETS.metric, i.into(), j.into())
}

mod bmhv;
mod macros;
mod simplify;
pub use bmhv::{BMHV, BmhvEmbeddings, BmhvError, BmhvSpaces, LorentzSpace};
pub(crate) use simplify::DiracSimplifier;
pub use simplify::{
    GammaChainOrdering, GammaOutput, GammaScheme, GammaSimplifySettings, KksTrace, KksTraceError,
    Larin,
};
#[cfg(test)]
mod test;
