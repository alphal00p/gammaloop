#[cfg(test)]
use std::sync::LazyLock;
use symbolica_notation::IndexDisplay;

use spenso::network::library::symbolic::ExplicitKey;
use spenso::network::tags;
use spenso::network::tags::{HeadSource, SPENSO_TAG as T, structured};
use spenso::shadowing::IntoAtom;
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::{AIND_SYMBOLS, AbstractIndex};
use spenso::structure::dimension::Dimension;
use spenso::structure::representation::{RepName, RepresentationMetadata};
use spenso::structure::slot::AbsInd;
use spenso::structure::{Canonicalized, TensorStructure};
use spenso::tensor_symbol;
use symbolica::atom::{
    Atom, AtomCore, AtomOrView, AtomView, EvaluationInfo, FunctionBuilder, Symbol,
};
use symbolica::coefficient::CoefficientView;
use symbolica::domains::rational::Rational;
use symbolica::printer::{
    Precedence, PrintFragment, PrintOutput, PrintUserData, RenderExt, RenderOptions,
};
use symbolica::symbol;

use crate::color::casimir::CofDimensionInvariantRewriter;
use crate::representations::ColorAntiFundamental;
use crate::shorthands::metric::PermuteWithMetric;

use super::rep_symbols::RS;
use super::representations::{ColorAdjoint, ColorFundamental};

mod casimir;
mod conjugate;
mod macros;
pub(crate) mod simplify;

pub use conjugate::color_conj_impl;

#[derive(Debug)]
pub enum ColorError {
    NotFully(Atom),
}

pub struct ColorSymbols {
    pub nc_: Symbol,
    pub adj_: Symbol,
    /// Symbol backing the color fundamental representation function.
    pub fundamental_rep: Symbol,
    /// Symbol backing the color adjoint representation function.
    pub adjoint_rep: Symbol,
    /// The generator symbol
    pub t: Symbol,
    /// The structure constant symbol i.e. [T^a, T^b] = i f^{abc} T^c
    pub f: Symbol,
    /// The symmetric color invariant symbol.
    pub d: Symbol,
    /// The degree-k Gram invariant symbol for two symmetric traces.
    pub gram: Symbol,
    /// The degree-k Casimir eigenvalue symbol.
    pub cas: Symbol,
    /// The degree-k Dynkin index symbol.
    pub idx: Symbol,
    /// The number of colors symbol (i.e. the dimension of the fundamental representation) usually Nc=3
    pub nc: Symbol,
}

impl ColorSymbols {
    pub fn chain_t<'a>(&self, adjoint_index: impl Into<AtomOrView<'a>>) -> Atom {
        FunctionBuilder::new(self.t)
            .add_arg(adjoint_index)
            .add_arg(Atom::var(T.chain_in))
            .add_arg(Atom::var(T.chain_out))
            .finish()
    }

    pub fn explicit_t<'a, 'b, 'c>(
        &self,
        adjoint_index: impl Into<AtomOrView<'a>>,
        left_fundamental: impl Into<AtomOrView<'b>>,
        right_fundamental: impl Into<AtomOrView<'c>>,
    ) -> Atom {
        FunctionBuilder::new(self.t)
            .add_arg(adjoint_index)
            .add_arg(left_fundamental)
            .add_arg(right_fundamental)
            .finish()
    }

    pub fn structure_f<'a, 'b, 'c>(
        &self,
        a: impl Into<AtomOrView<'a>>,
        b: impl Into<AtomOrView<'b>>,
        c: impl Into<AtomOrView<'c>>,
    ) -> Atom {
        FunctionBuilder::new(self.f)
            .add_arg(a)
            .add_arg(b)
            .add_arg(c)
            .finish()
    }

    pub fn symmetric_d<'a>(&self, rep: impl Into<AtomOrView<'a>>, args: Vec<Atom>) -> Atom {
        args.into_iter()
            .fold(FunctionBuilder::new(self.d).add_arg(rep), |d, arg| {
                d.add_arg(arg)
            })
            .finish()
    }

    pub fn gram<D: IntoAtom, L: IntoAtom, R: IntoAtom>(
        &self,
        degree: D,
        left: L,
        right: R,
    ) -> Atom {
        FunctionBuilder::new(self.gram)
            .add_arg(degree.into_atom())
            .add_arg(left.into_atom())
            .add_arg(right.into_atom())
            .finish()
    }

    pub fn cas<D: IntoAtom, R: IntoAtom>(&self, degree: D, rep: R) -> Atom {
        FunctionBuilder::new(self.cas)
            .add_arg(degree.into_atom())
            .add_arg(rep.into_atom())
            .finish()
    }

    pub fn idx<D: IntoAtom, R: IntoAtom>(&self, degree: D, rep: R) -> Atom {
        FunctionBuilder::new(self.idx)
            .add_arg(degree.into_atom())
            .add_arg(rep.into_atom())
            .finish()
    }

    pub fn symmetric_generator_trace<R: IntoAtom, A: IntoAtom>(
        &self,
        rep: R,
        adjoint_indices: impl IntoIterator<Item = A>,
    ) -> Atom {
        let factors = adjoint_indices
            .into_iter()
            .map(|adjoint| self.chain_t(adjoint.into_atom()))
            .collect::<Vec<_>>();
        spenso::shadowing::trace_sym(rep.into_atom(), factors)
    }

    #[cfg(test)]
    pub(crate) fn initialize_tensor_symbols(&self) {
        let _ = self.t;
        let _ = self.f;
        let _ = self.d;

        let _ = self.gram;
        let _ = self.cas;
        let _ = self.idx;
    }

    // Generator for the adjoint representation of SU(N)
    pub fn t_strct<Aind: AbsInd>(
        &self,
        fundimd: impl Into<Dimension>,
        adim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        let nc = fundimd.into();
        ExplicitKey::from_iter(
            [
                ColorAdjoint {}.new_rep(adim).cast(),
                ColorFundamental {}.new_rep(nc).to_lib(),
                ColorAntiFundamental {}.new_rep(nc).cast(),
            ],
            self.t,
            None,
        )
    }
    pub fn t_pattern(
        &self,
        fundimd: impl Into<Dimension>,
        adim: impl Into<Dimension>,
        a: impl Into<AbstractIndex>,
        i: impl Into<AbstractIndex>,
        j: impl Into<AbstractIndex>,
    ) -> Atom {
        let structure = self.t_strct::<AbstractIndex>(fundimd, adim);
        let logical_indices = [a.into(), i.into(), j.into()];
        let storage_indices = structure.layout().logical_to_canonical(&logical_indices);
        structure
            .into_canonical()
            .reindex_storage(&storage_indices)
            .unwrap()
            .permute_with_metric()
    }

    pub fn f_strct<Aind: AbsInd>(
        &self,
        adim: impl Into<Dimension>,
    ) -> Canonicalized<ExplicitKey<Aind>> {
        let adim = adim.into();
        ExplicitKey::from_iter(
            [
                ColorAdjoint {}.new_rep(adim),
                ColorAdjoint {}.new_rep(adim),
                ColorAdjoint {}.new_rep(adim),
            ],
            self.f,
            None,
        )
    }

    pub fn f_pattern(
        &self,
        adim: impl Into<Dimension>,
        a: impl Into<AbstractIndex>,
        b: impl Into<AbstractIndex>,
        c: impl Into<AbstractIndex>,
    ) -> Atom {
        let structure = self.f_strct::<AbstractIndex>(adim);
        let logical_indices = [a.into(), b.into(), c.into()];
        let storage_indices = structure.layout().logical_to_canonical(&logical_indices);
        structure
            .into_canonical()
            .reindex_storage(&storage_indices)
            .unwrap()
            .permute_with_metric()
    }
}

/// An upright operator name, as in `cas(2,F)`.
macro_rules! operator_head {
    ($name:literal) => {
        HeadSource {
            plain: $name,
            latex: concat!(r"\operatorname{", $name, "}"),
            typst: concat!("op(\"", $name, "\")"),
            mathml: concat!("<mi mathvariant=\"normal\">", $name, "</mi>"),
        }
    };
}

/// A letter with a fixed letter subscript, as in `C_F`.
macro_rules! scripted_head {
    ($base:literal, $script:literal) => {
        HeadSource {
            plain: concat!($base, "_", $script),
            latex: concat!($base, "_", $script),
            typst: concat!($base, "_", $script),
            mathml: concat!("<msub><mi>", $base, "</mi><mi>", $script, "</mi></msub>"),
        }
    };
}

/// `N_c` with symbol scripts, and the operator `Nc` without.
const COLOR_COUNT: [HeadSource<'static>; 2] = [scripted_head!("N", "c"), operator_head!("Nc")];

/// Presentation settings of the color scalars, or `None` for native notation.
///
/// Plain and LaTeX output need Spenso's settings, so `RenderOptions::file()` and the
/// default display stay parseable. Typst and MathML default to the Typst settings.
fn color_print_settings(opt: &RenderOptions) -> Option<SpensoPrintSettings> {
    if opt.mode.is_mathml() {
        return Some(match opt.custom_print_mode.get("spenso") {
            Some(PrintUserData::Integer(encoded)) => SpensoPrintSettings::from(*encoded as usize),
            _ => SpensoPrintSettings::typst(),
        });
    }
    SpensoPrintSettings::resolve(opt).map(|resolved| resolved.presentation)
}

#[derive(Clone, Copy)]
enum ColorInvariantPrintKind {
    Gram,
    Casimir,
    Index,
}

impl ColorInvariantPrintKind {
    fn arity(self) -> usize {
        match self {
            Self::Gram => 3,
            Self::Casimir | Self::Index => 2,
        }
    }

    /// The letter that carries the degree as a subscript, as in `C_(4)(F)`.
    fn letter(self) -> &'static str {
        match self {
            Self::Gram => "G",
            Self::Casimir => "C",
            Self::Index => "I",
        }
    }

    fn operator(self) -> HeadSource<'static> {
        match self {
            Self::Gram => operator_head!("gram"),
            Self::Casimir => operator_head!("cas"),
            Self::Index => operator_head!("idx"),
        }
    }

    /// The conventional name of a quadratic invariant, with and without scripts.
    fn quadratic_alias(self, representation: AtomView<'_>) -> Option<[HeadSource<'static>; 2]> {
        match self {
            Self::Casimir if is_color_rep(representation, "spenso::cof") => {
                Some([scripted_head!("C", "F"), operator_head!("CF")])
            }
            Self::Casimir if is_color_rep(representation, "spenso::coad") => {
                Some([scripted_head!("C", "A"), operator_head!("CA")])
            }
            Self::Index if is_color_rep(representation, "spenso::cof") => {
                Some([scripted_head!("T", "R"), operator_head!("TR")])
            }
            _ => None,
        }
    }

    /// The notation of `gram(k,R,S)`, `cas(k,R)` and `idx(k,R)`.
    fn print(self, atom: AtomView<'_>, opt: &RenderOptions) -> Option<PrintOutput> {
        let settings = color_print_settings(opt)?;
        let AtomView::Fun(function) = atom else {
            return None;
        };
        if function.get_nargs() != self.arity() {
            return None;
        }
        let args = function.iter().collect::<Vec<_>>();
        if !settings.explicit_invariants
            && !settings.with_dim
            && small_integer(args[0]) == Some(2)
            && let Some([scripted, operator]) = self.quadratic_alias(args[1])
        {
            let head = if settings.symbol_scripts {
                scripted
            } else {
                operator
            };
            return Some(head.highlighted(opt).into());
        }
        let (head, first) = if settings.symbol_scripts {
            let head = PrintFragment::text(self.letter()).subscript(PrintFragment::arg(0));
            (head.as_head(), 1)
        } else {
            (self.operator().highlighted(opt), 0)
        };
        let arguments = (first..args.len()).map(|position| match position {
            0 => PrintFragment::arg(0),
            _ => representation_argument(position, args[position], opt, settings),
        });
        Some(function_call(head, arguments, opt).into())
    }

    fn color_count(atom: AtomView<'_>, opt: &RenderOptions) -> Option<PrintOutput> {
        if !matches!(atom, AtomView::Var(_)) {
            return None;
        }
        let [scripted, operator] = &COLOR_COUNT;
        let head = if color_print_settings(opt)?.symbol_scripts {
            scripted
        } else {
            operator
        };
        Some(head.highlighted(opt).into())
    }
}

/// A scalar function call: the arguments are always delimited, independently of
/// the tensor parentheses and comma preferences.
fn function_call(
    head: PrintFragment,
    arguments: impl IntoIterator<Item = PrintFragment>,
    opt: &RenderOptions,
) -> PrintFragment {
    let (separator, application) = if opt.mode.is_mathml() {
        ("<mo>,</mo>", Some("<mo>\u{2061}</mo>"))
    } else {
        (",", None)
    };
    let mut list = Vec::new();
    for (position, argument) in arguments.into_iter().enumerate() {
        if position != 0 {
            list.push(PrintFragment::raw(separator));
        }
        list.push(argument);
    }
    let mut parts = vec![head];
    parts.extend(application.map(PrintFragment::raw));
    parts.push(PrintFragment::fenced(
        "(",
        PrintFragment::sequence(list),
        ")",
    ));
    // A call binds like a product factor, but is grouped as the base of a power.
    PrintFragment::sequence(parts).with_precedence(Precedence::Power)
}

/// The representation argument at `position`, shown by its label as in `F`, `Ā`
/// or `F_(3)`. Any other argument keeps its own notation.
fn representation_argument(
    position: usize,
    argument: AtomView<'_>,
    opt: &RenderOptions,
    settings: SpensoPrintSettings,
) -> PrintFragment {
    let (representation, dual) = match argument {
        AtomView::Fun(wrapper)
            if wrapper.get_symbol() == AIND_SYMBOLS.dind && wrapper.get_nargs() == 1 =>
        {
            (wrapper.get(0), true)
        }
        argument => (argument, false),
    };
    match representation_layout(representation, dual, opt, settings) {
        Some(layout) if dual => PrintFragment::at(position, PrintFragment::at(0, layout)),
        Some(layout) => PrintFragment::at(position, layout),
        None => PrintFragment::arg(position),
    }
}

/// The label of a representation call, relative to the call: its argument is the
/// dimension.
fn representation_layout(
    representation: AtomView<'_>,
    dual: bool,
    opt: &RenderOptions,
    settings: SpensoPrintSettings,
) -> Option<PrintFragment> {
    let AtomView::Fun(representation) = representation else {
        return None;
    };
    if !representation.get_symbol().has_tag(&T.representation) || representation.get_nargs() != 1 {
        return None;
    }
    let mut label = representation_label(representation.get_symbol(), opt)?;
    if dual {
        label = label.bar();
    }
    if settings.with_dim {
        label = if settings.symbol_scripts {
            label.subscript(PrintFragment::arg(0))
        } else {
            PrintFragment::sequence([
                label,
                PrintFragment::fenced("[", PrintFragment::arg(0), "]"),
            ])
        };
    }
    Some(label)
}

/// `F` and `A` for the color representations, the registered label of any other
/// representation, or its symbol as printed on its own.
fn representation_label(symbol: Symbol, opt: &RenderOptions) -> Option<PrintFragment> {
    match symbol.get_name() {
        "spenso::cof" => return Some(PrintFragment::text("F")),
        "spenso::coad" => return Some(PrintFragment::text("A")),
        _ => {}
    }
    let label = RepresentationMetadata::from_symbol(symbol).map(|metadata| metadata.label);
    if let Some(fragment) = label.as_ref().and_then(IndexDisplay::to_print_fragment) {
        return Some(fragment);
    }
    let source = if opt.mode.is_mathml() {
        label?.to_mathml()?
    } else {
        Atom::var(symbol)
            .render()
            .with(&structured::unscoped_options(opt))
            .to_string()
    };
    Some(PrintFragment::raw(source).with_precedence(Precedence::Atom))
}

fn small_integer(expr: AtomView<'_>) -> Option<i64> {
    let AtomView::Num(number) = expr else {
        return None;
    };
    let CoefficientView::Natural(value, 1, 0, 1) = number.get_coeff_view() else {
        return None;
    };
    Some(value)
}

fn is_color_rep(expr: AtomView<'_>, name: &str) -> bool {
    matches!(
        expr,
        AtomView::Fun(rep) if rep.get_symbol().get_name() == name && rep.get_nargs() == 1
    )
}

spenso::symbolica_init_lazy_static! {
pub static CS, CS_INNER: ColorSymbols = || {
    fn representation_symbol(rep: Atom) -> Symbol {
        let AtomView::Fun(f) = rep.as_view() else {
            unreachable!("Color representations are symbolic functions")
        };
        f.get_symbol()
    }

    ColorSymbols {
        t: tensor_symbol!("spenso::t"; Real; print = tags::tensor_print),
        f: tensor_symbol!("spenso::f"; Real, Antisymmetric; print = tags::tensor_print),
        d: tensor_symbol!("spenso::d"),
        gram: symbol!("spenso::gram"; Real, Scalar; print = |a, ctx| {
            ColorInvariantPrintKind::Gram.print(a, ctx.options())
        }),
        cas: symbol!("spenso::cas"; Real, Scalar; print = |a, ctx| {
            ColorInvariantPrintKind::Casimir.print(a, ctx.options())
        }),
        idx: symbol!("spenso::idx"; Real, Scalar; print = |a, ctx| {
            ColorInvariantPrintKind::Index.print(a, ctx.options())
        }),
        fundamental_rep: representation_symbol(
            ColorFundamental {}.to_symbolic(std::iter::empty::<Atom>()),
        ),
        adjoint_rep: representation_symbol(ColorAdjoint {}.to_symbolic(std::iter::empty::<Atom>())),
        adj_: symbol!("adj_"),
        nc_: symbol!("nc_"),
        nc: symbol!("spenso::Nc";Real; print = |a, ctx| ColorInvariantPrintKind::color_count(a, ctx.options()), eval = EvaluationInfo::constant(|_tags, prec| Ok(Rational::new(3,1).to_multi_prec_float(prec).into()))),
    }
};
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ColorSimplifySettings {
    /// Whether closed color chains should be evaluated as traces.
    pub evaluate_traces: bool,
    /// Whether contractions between generators on different open chains or traces should
    /// be expanded with the fundamental Fierz identity.
    pub expand_cross_chain_fierz: bool,
    /// Whether invariant factors for `cof(N)` should be written directly in
    /// terms of the fundamental dimension.
    pub substitute_cof_dimension_invariants: bool,
    /// Whether a trace line that nothing else in its term can reach is
    /// decomposed completely in one kernel call. The kernel then also
    /// certifies colour fixed points, so the planner needs no confirming
    /// colour round, and distributes a colour sum with ports only when a
    /// rule can span it. Without it, every insertion returns to the planner.
    pub one_shot_traces: bool,
}

impl Default for ColorSimplifySettings {
    fn default() -> Self {
        Self {
            evaluate_traces: true,
            expand_cross_chain_fierz: true,
            substitute_cof_dimension_invariants: false,
            one_shot_traces: true,
        }
    }
}

impl ColorSimplifySettings {
    /// Leaves collected `trace(...)` nodes unevaluated; Fierz contractions can still join them.
    pub fn without_trace_evaluation(mut self) -> Self {
        self.evaluate_traces = false;
        self
    }

    /// Keeps separate open chains and traces instead of applying cross-chain Fierz
    /// expansion.
    pub fn without_cross_chain_fierz_expansion(mut self) -> Self {
        self.expand_cross_chain_fierz = false;
        self
    }

    /// Rewrites supported `cof(N)` invariants to explicit dimension formulas.
    pub fn with_cof_dimension_invariants(mut self) -> Self {
        self.substitute_cof_dimension_invariants = true;
        self
    }

    /// Returns to the planner after each trace insertion and confirms every
    /// colour fixed point with a no-op round.
    pub fn without_one_shot_traces(mut self) -> Self {
        self.one_shot_traces = false;
        self
    }

    /// Whether this policy evaluates a scalar invariant (`gram`, `cas` or
    /// `idx`) of `expression` for its dimension. No other colour rule acts on
    /// these finished results, so without one they need no colour round.
    pub(crate) fn evaluates_invariants(self, expression: AtomView<'_>) -> bool {
        self.substitute_cof_dimension_invariants
            && CofDimensionInvariantRewriter.rewrites_any(expression)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ColorCasimirSettings {
    /// Rewrite the explicit fundamental dimension using `d_F = C_A`.
    pub rewrite_fundamental_dimension: bool,
    /// Substitute the common fundamental normalization `T_F = 1/2`.
    pub substitute_fundamental_index: bool,
}

impl Default for ColorCasimirSettings {
    fn default() -> Self {
        Self {
            rewrite_fundamental_dimension: true,
            substitute_fundamental_index: false,
        }
    }
}

impl ColorCasimirSettings {
    /// Keep `d_F` explicit instead of applying the SU(N) relation `d_F = C_A`.
    pub fn without_fundamental_dimension_rewrite(mut self) -> Self {
        self.rewrite_fundamental_dimension = false;
        self
    }

    /// Apply the standard fundamental index normalization `T_F = 1/2`.
    pub fn with_fundamental_index_normalization(mut self) -> Self {
        self.substitute_fundamental_index = true;
        self
    }
}

/// Rewrite color dimensions and scalar invariants between SU(N) conventions.
/// Indexed generator, structure-constant and trace reduction belongs to
/// `simplify_algebra` method on [`SymbolicTensor`](crate::tensor::SymbolicTensor).
pub trait ColorSimplifier {
    /// Replace concrete QCD fundamental and adjoint dimensions by their
    /// parametric SU(Nc) expressions while preserving all color indices.
    ///
    /// This is useful for exact color-algebra comparisons: public expressions
    /// may use the physical `cof(3)` and `coad(8)` representations, while an
    /// intermediate symbolic calculation should retain its `Nc` dependence.
    fn to_parametric_color(&self) -> Atom;

    /// Rewrites the explicit representation dimensions into a Casimir basis.
    fn to_color_casimir(&self, fundamental_rep: AtomView<'_>, adjoint_rep: AtomView<'_>) -> Atom;

    /// Rewrites explicit dimensions with control over SU(N) normalization choices.
    fn to_color_casimir_with(
        &self,
        fundamental_rep: AtomView<'_>,
        adjoint_rep: AtomView<'_>,
        settings: ColorCasimirSettings,
    ) -> Atom;

    /// Rewrites supported `cof(N)` invariant factors into explicit dimension formulas.
    fn to_cof_dimension_invariants(&self) -> Atom;
}
impl ColorSimplifier for Atom {
    fn to_parametric_color(&self) -> Atom {
        self.as_view().to_parametric_color()
    }

    fn to_color_casimir(&self, fundamental_rep: AtomView<'_>, adjoint_rep: AtomView<'_>) -> Atom {
        self.to_color_casimir_with(
            fundamental_rep,
            adjoint_rep,
            ColorCasimirSettings::default(),
        )
    }

    fn to_color_casimir_with(
        &self,
        fundamental_rep: AtomView<'_>,
        adjoint_rep: AtomView<'_>,
        settings: ColorCasimirSettings,
    ) -> Atom {
        casimir::color_casimir_basis_impl(
            self.as_atom_view(),
            fundamental_rep,
            adjoint_rep,
            settings,
        )
    }

    fn to_cof_dimension_invariants(&self) -> Atom {
        CofDimensionInvariantRewriter.run(self.as_atom_view())
    }
}

impl ColorSimplifier for AtomView<'_> {
    fn to_parametric_color(&self) -> Atom {
        let adjoint = ColorAdjoint {};
        let fundamental = ColorFundamental {};
        let nc = Atom::var(CS.nc);
        self.replace(adjoint.to_symbolic([RS.d_, RS.a_]))
            .with(
                adjoint.to_symbolic([nc.clone().pow(Atom::num(2)) - Atom::one(), Atom::var(RS.a_)]),
            )
            .replace(fundamental.to_symbolic([RS.d_, RS.a_]))
            .with(fundamental.to_symbolic([nc, Atom::var(RS.a_)]))
    }

    fn to_color_casimir(&self, fundamental_rep: AtomView<'_>, adjoint_rep: AtomView<'_>) -> Atom {
        self.to_color_casimir_with(
            fundamental_rep,
            adjoint_rep,
            ColorCasimirSettings::default(),
        )
    }

    fn to_color_casimir_with(
        &self,
        fundamental_rep: AtomView<'_>,
        adjoint_rep: AtomView<'_>,
        settings: ColorCasimirSettings,
    ) -> Atom {
        casimir::color_casimir_basis_impl(
            self.as_atom_view(),
            fundamental_rep,
            adjoint_rep,
            settings,
        )
    }

    fn to_cof_dimension_invariants(&self) -> Atom {
        CofDimensionInvariantRewriter.run(self.as_atom_view())
    }
}

#[cfg(test)]
mod test;

#[cfg(test)]
mod mathml_tests {
    use super::*;
    use crate::test_support;
    use spenso::structure::representation::{IndexPalette, IndexRow, RepresentationClass};
    use symbolica::atom::{NamespacedSymbol, SymbolBuilder};
    use symbolica::function;

    fn options(settings: SpensoPrintSettings) -> RenderOptions {
        RenderOptions::mathml().custom_print_mode(settings.print_mode())
    }

    fn mathml(atom: &Atom, opt: RenderOptions) -> String {
        atom.render().with(&opt).to_string()
    }

    #[test]
    fn mathml_quadratic_aliases_and_color_count_honor_symbol_scripts() {
        test_support::test_initialize();
        let fundamental = ColorFundamental {}.to_symbolic([Atom::num(3)]);
        let adjoint = ColorAdjoint {}.to_symbolic([Atom::num(8)]);
        for (atom, script, plain) in [
            (
                CS.cas(2, fundamental.clone()),
                "<msub><mi>C</mi><mi>F</mi></msub>",
                "CF",
            ),
            (
                CS.cas(2, adjoint),
                "<msub><mi>C</mi><mi>A</mi></msub>",
                "CA",
            ),
            (
                CS.idx(2, fundamental),
                "<msub><mi>T</mi><mi>R</mi></msub>",
                "TR",
            ),
        ] {
            let plain = format!("<mi mathvariant=\"normal\">{plain}</mi>");
            assert_eq!(
                mathml(&atom, RenderOptions::mathml()),
                format!("<mrow><mrow>{script}</mrow></mrow>")
            );
            assert_eq!(
                mathml(&atom, options(SpensoPrintSettings::compact())),
                format!("<mrow><mrow>{plain}</mrow></mrow>")
            );
            for exponent in [4, -4, -1] {
                let power = atom.pow(Atom::num(exponent));
                for (opt, alias) in [
                    (RenderOptions::mathml(), script),
                    (options(SpensoPrintSettings::compact()), plain.as_str()),
                ] {
                    let native = mathml(&power, opt);
                    assert!(native.contains(alias), "{native}");
                    assert!(!native.contains("<mo>(</mo>"), "{native}");
                    assert!(
                        native.contains(if exponent == -1 { "<mfrac>" } else { "<msup>" }),
                        "{native}"
                    );
                }
            }
        }
        let nc = Atom::var(CS.nc);
        assert_eq!(
            mathml(&nc, RenderOptions::mathml()),
            "<mrow><mrow><msub><mi>N</mi><mi>c</mi></msub></mrow></mrow>"
        );
        assert_eq!(
            mathml(&nc, options(SpensoPrintSettings::compact())),
            "<mrow><mrow><mi mathvariant=\"normal\">Nc</mi></mrow></mrow>"
        );
    }

    #[test]
    fn mathml_explicit_invariants_keep_degree_dimensions_and_duality() {
        test_support::test_initialize();
        let fundamental = ColorFundamental {}.to_symbolic([Atom::num(3)]);
        let adjoint = ColorAdjoint {}.to_symbolic([Atom::num(8)]);
        let opt = options(SpensoPrintSettings {
            explicit_invariants: true,
            with_dim: true,
            ..SpensoPrintSettings::typst()
        });
        assert_eq!(
            mathml(&CS.gram(4, fundamental.clone(), adjoint), opt.clone()),
            concat!(
                "<mrow><mrow><msub><mi>G</mi><mrow><mn>4</mn></mrow></msub>",
                "<mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow>",
                "<mrow data-symbolica-path=\"1\"><msub><mi>F</mi><mrow><mn>3</mn></mrow></msub></mrow>",
                "<mrow><mo>,</mo></mrow>",
                "<mrow data-symbolica-path=\"2\"><msub><mi>A</mi><mrow><mn>8</mn></mrow></msub></mrow>",
                "</mrow><mo>)</mo></mrow></mrow></mrow>",
            )
        );
        for (atom, head, degree) in [
            (CS.cas(12, fundamental.clone()), "C", "12"),
            (CS.idx(2, fundamental.clone()), "I", "2"),
        ] {
            let source = mathml(&atom, opt.clone());
            assert!(
                source.contains(&format!(
                    "<msub><mi>{head}</mi><mrow><mn>{degree}</mn></mrow></msub>"
                )),
                "{source}"
            );
            assert!(
                source.contains("<msub><mi>F</mi><mrow><mn>3</mn></mrow></msub>"),
                "{source}"
            );
        }
        let dual = CS.cas(2, function!(AIND_SYMBOLS.dind, fundamental.clone()));
        let source = mathml(&dual, opt);
        assert!(
            source.contains(concat!(
                "<mrow data-symbolica-path=\"1/0\"><msub><mover accent=\"true\">",
                "<mrow><mi>F</mi></mrow><mo stretchy=\"false\">‾</mo></mover>",
                "<mrow><mn>3</mn></mrow></msub></mrow>",
            )),
            "{source}"
        );
        let unscripted = options(SpensoPrintSettings {
            explicit_invariants: true,
            with_dim: true,
            ..SpensoPrintSettings::compact()
        });
        assert_eq!(
            mathml(&CS.cas(2, fundamental), unscripted),
            concat!(
                "<mrow><mrow><mrow><mi mathvariant=\"normal\">cas</mi></mrow>",
                "<mrow><mo>\u{2061}</mo></mrow><mrow><mo>(</mo><mrow>",
                "<mrow><mn>2</mn></mrow><mrow><mo>,</mo></mrow>",
                "<mrow data-symbolica-path=\"1\"><mrow><mi>F</mi><mrow><mo>[</mo>",
                "<mrow><mn>3</mn></mrow><mo>]</mo></mrow></mrow></mrow>",
                "</mrow><mo>)</mo></mrow></mrow></mrow>",
            )
        );
    }

    #[test]
    fn mathml_representation_metadata_and_exponent_bases_are_grouped() {
        test_support::test_initialize();
        let label = IndexDisplay::math(
            "frac",
            vec![
                IndexDisplay::Symbol("alpha".into()),
                IndexDisplay::Number(2),
            ],
        )
        .unwrap();
        let symbol = SymbolBuilder::new(NamespacedSymbol::parse(
            "idenso_color_mathml_tests::fractional_representation",
        ))
        .with_tags(vec![T.representation.clone(), T.dualizable.clone()])
        .with_user_data(
            RepresentationMetadata {
                class: RepresentationClass::Dualizable,
                label,
                index_palette: IndexPalette::Numeric,
                index_row: IndexRow::Top,
            }
            .to_user_data(),
        )
        .build()
        .unwrap();
        let atom = CS.cas(4, function!(symbol, 7));
        let source = mathml(&atom, RenderOptions::mathml());
        // The registered label, in its structured form with an italic letter.
        let label = r#"<mfrac><mi mathvariant="normal">𝛼</mi><mi>2</mi></mfrac>"#;
        assert!(
            source.contains(&format!(r#"<mrow data-symbolica-path="1">{label}</mrow>"#)),
            "{source}"
        );
        assert!(!source.contains("fractional_representation"), "{source}");
        let power = mathml(&atom.pow(Atom::num(2)), RenderOptions::mathml());
        assert!(power.starts_with("<msup>"), "{power}");
        assert!(
            power.contains("<mo>(</mo><mrow><msub><mi>C</mi>"),
            "{power}"
        );
        assert!(power.contains(label), "{power}");
    }

    #[test]
    fn mathml_dimension_callbacks_preserve_literal_path_text() {
        test_support::test_initialize();
        let dimension = SymbolBuilder::new(NamespacedSymbol::parse(
            "idenso_color_mathml_tests::literal_path_dimension",
        ))
        .with_print_output(|_, context| {
            context.mode().is_mathml().then(|| {
                PrintFragment::raw(
                r#"<mrow data-symbolica-path="dimension-owned"><mtext>literal data-symbolica-path="keep"</mtext></mrow>"#,
                )
            })
        })
        .build()
        .unwrap();
        let representation = ColorFundamental {}.to_symbolic([Atom::var(dimension)]);
        let atom = CS.cas(4, representation);
        let original = atom.as_view().get_data().to_vec();
        let opt = options(SpensoPrintSettings {
            with_dim: true,
            ..SpensoPrintSettings::typst()
        });
        // Symbolica renders the dimension as an ordinary child, so its callback's
        // markup is embedded exactly as in any other call, literal text included.
        let owned = r#"<mrow data-symbolica-path="dimension-owned"><mtext>literal data-symbolica-path="keep"</mtext></mrow>"#;
        let wrapper = function!(
            symbol!("idenso_color_mathml_tests::wrapper"),
            Atom::var(dimension)
        );
        let native = mathml(&wrapper, RenderOptions::mathml());
        assert_eq!(native.matches(owned).count(), 1, "{native}");
        let source = mathml(&atom, opt);
        assert_eq!(source.matches("data-symbolica-path").count(), 3, "{source}");
        assert!(
            source.contains(&format!(
                r#"<mrow data-symbolica-path="1"><msub><mi>F</mi><mrow>{owned}</mrow></msub></mrow>"#
            )),
            "{source}"
        );
        assert_eq!(atom.as_view().get_data(), original);
    }

    #[test]
    fn mathml_invariant_callbacks_decline_malformed_inputs() {
        test_support::test_initialize();
        let representation = ColorFundamental {}.to_symbolic([Atom::num(3)]);
        let degree = (0..70)
            .fold(
                FunctionBuilder::new(symbol!("idenso_color_mathml_tests::large_degree")),
                |function, value| function.add_arg(Atom::num(value)),
            )
            .finish();
        let large = mathml(&CS.cas(degree, representation), RenderOptions::mathml());
        assert!(large.contains("<mi>large_degree</mi>"), "{large}");
        assert!(large.contains("<mn>69</mn>"), "{large}");
        let malformed = function!(CS.cas, 2);
        assert!(
            ColorInvariantPrintKind::Casimir
                .print(malformed.as_view(), &RenderOptions::mathml())
                .is_none()
        );
        let source = mathml(&malformed, RenderOptions::mathml());
        assert!(source.contains("<mi>cas</mi>"), "{source}");
    }
}
