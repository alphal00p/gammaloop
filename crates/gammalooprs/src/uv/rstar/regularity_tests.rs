//! IRH-DEPTH round 5 ([`super::super::regularity`]): the review's witnesses
//! of 2026-11-21 (Astra, IRH-DEPTH/native/inputs, byte for byte) and one
//! pole witness per entry of the closed factor list, on B_self_energy_L3_006
//! as the round-2/3 tests ([`super`]).
//!
//! The independent value is −117/64 C_A³/ε (the review's subtraction on the
//! same tensor denominator, and the grid's three methods at k3j1); the
//! round-3 child route gave +117/32 on the hidden tensor and on the
//! numerator prefactor. Each witness runs the round-3 planner
//! ([`regularity::as_round3`]) next to the fixed one and pins its wrong value,
//! so it fails without the certificate.

use eyre::{Result, ensure};
use symbolica::atom::{Atom, AtomCore};

use super::super::{
    ir_slots::with_ir_hard,
    depth::{self, DepthCounts, DepthTest},
    regularity::{self, Factor},
};
use super::{Case, EPS, FIXED, L3_006, ensure_same, fnv, q, run, scaled};

const DIM: &str = "gammalooprs::{}::dim";
const MINK: &str = "spenso::{spenso::representation,spenso::self_dual}::mink";
const HEDGE: &str = "gammalooprs::{spenso::index}::hedge";
const METRIC: &str = "spenso::{symmetric,linear,real,spenso::tensor}::g";

/// The review's closed metric trace with fresh Lorentz slots (make_inputs.py):
/// `−2/(g_ab g^ab − 4)`, equal to 1/ε in d = 4−2ε.
fn tensor() -> String {
    let slot = |n: usize| format!("{MINK}(4,{HEDGE}({n},1))");
    format!("(-2)/(({METRIC}({},{}))^2-4)", slot(81), slot(82))
}

const BIS: &str = "spenso::{spenso::representation,spenso::self_dual}::bis";
const GAMMA: &str = "spenso::{linear,spenso::tensor}::gamma";

/// A closed Dirac trace with fresh slots: `−8/(tr(γ_a γ^a) − 16)`, with
/// `tr(γ_a γ^a) = d tr 1 = 4d`, equal to 1/ε in d = 4−2ε (MATRIX-R45,
/// testdata/irh_matrix/gen_matrix.py).
fn dirac_trace() -> String {
    format!("(-8)/({}-16)", dirac_product())
}

/// `tr(γ_a γ^a)` with fresh slots (bispinor 83, 84; Lorentz 85).
fn dirac_product() -> String {
    let bis = |n: usize| format!("{BIS}(4,{HEDGE}({n},1))");
    let mink = format!("{MINK}(4,{HEDGE}(85,1))");
    format!(
        "{GAMMA}({},{},{mink})*{GAMMA}({},{},{mink})",
        bis(83),
        bis(84),
        bis(84),
        bis(83)
    )
}

/// ε⁻¹ in the spellings of the mechanical matrix: explicit, a `1/(d−4)`
/// form, a closed metric trace (the review's), a closed Dirac trace
/// (MATRIX-R45).
#[derive(Clone, Copy, Debug)]
enum Spelling {
    Epsilon,
    DimensionMinusFour,
    Trace,
    DiracTrace,
}

impl Spelling {
    fn text(self) -> String {
        match self {
            Self::Epsilon => format!("({EPS})^(-1)"),
            Self::DimensionMinusFour => format!("(-2)/({DIM}-4)"),
            Self::Trace => tensor(),
            Self::DiracTrace => dirac_trace(),
        }
    }
}

const SPELLINGS: [Spelling; 4] = [
    Spelling::Epsilon,
    Spelling::DimensionMinusFour,
    Spelling::Trace,
    Spelling::DiracTrace,
];

/// The span of the first `field="…"` of `line` not preceded by a lowercase
/// letter or `_` (the fixture scripts' `(?<![a-z_])field="([^"]+)"`).
fn field_span(line: &str, field: &str) -> Option<(usize, usize)> {
    let key = format!("{field}=\"");
    let mut from = 0;
    while let Some(found) = line[from..].find(&key) {
        let start = from + found;
        let before = line[..start].chars().last();
        if before.is_some_and(|c| c.is_ascii_lowercase() || c == '_') {
            from = start + key.len();
            continue;
        }
        let body = start + key.len();
        let end = body + line[body..].find('"')?;
        return Some((body, end));
    }
    None
}

/// `dot` with `field` of the line starting with `  {term} [` (or
/// `  {term} -> …` for an edge) rewritten by `transform` (make_inputs.py's
/// `modify`).
fn modify(dot: &str, term: &str, field: &str, transform: impl Fn(&str) -> String) -> String {
    let mut count = 0;
    let out = dot
        .split_inclusive('\n')
        .map(|line| {
            if line.starts_with(&format!("  {term} ")) && count == 0 {
                let (body, end) = field_span(line, field).expect("the field");
                count += 1;
                format!(
                    "{}{}{}",
                    &line[..body],
                    transform(&line[body..end]),
                    &line[end..]
                )
            } else {
                line.to_owned()
            }
        })
        .collect();
    assert_eq!(count, 1, "{term} {field}");
    out
}

/// Replace the tail `tail` of a field by `with` (make_inputs.py).
fn retail(tail: &str, with: &str) -> impl Fn(&str) -> String {
    let (tail, with) = (tail.to_owned(), with.to_owned());
    move |x: &str| {
        assert!(x.ends_with(&tail), "{x} ends with {tail}");
        format!("{}{with}", &x[..x.len() - tail.len()])
    }
}

/// `({x})*({factor})`.
fn times(factor: &str) -> impl Fn(&str) -> String {
    let factor = factor.to_owned();
    move |x: &str| format!("({x})*({factor})")
}

fn hidden() -> String {
    scaled(L3_006, &[("v0", 3), ("v1", -1)])
}
fn hard_v0() -> String {
    scaled(L3_006, &[("v0", 3)])
}
fn quotient_v1() -> String {
    scaled(L3_006, &[("v1", -1)])
}

/// The review's tensor-hidden: hidden with v1's ε⁻¹ spelled as the trace.
fn tensor_hidden() -> String {
    let t = format!("*({})", tensor());
    let dot = modify(
        &hidden(),
        "v1",
        "numerator",
        retail(&format!("*({EPS})^(-1)"), &t),
    );
    modify(
        &dot,
        "graph",
        "numerator",
        retail(&format!("*({EPS})^(2)"), &format!("*({EPS})^(3){t}")),
    )
}

/// The review's visible neighbour: quotient-v1 with the trace spelling.
fn tensor_visible() -> String {
    let t = format!("*({})", tensor());
    let dot = modify(
        &quotient_v1(),
        "v1",
        "numerator",
        retail(&format!("*({EPS})^(-1)"), &t),
    );
    modify(
        &dot,
        "graph",
        "numerator",
        retail(&format!("*({EPS})^(-1)"), &t),
    )
}

/// The review's dim-quotient: hidden with v1's ε⁻¹ spelled −2/(d−4).
fn dim_quotient() -> String {
    let d = format!("*(-2)/({DIM}-4)");
    let dot = modify(
        &hidden(),
        "v1",
        "numerator",
        retail(&format!("*({EPS})^(-1)"), &d),
    );
    modify(
        &dot,
        "graph",
        "numerator",
        retail(&format!("*({EPS})^(2)"), &format!("*({EPS})^(3){d}")),
    )
}

/// The review's hard-pole-<field>: hard-v0 with the graph's `field` over ε.
fn hard_pole(field: &str) -> String {
    modify(&hard_v0(), "graph", field, |x| format!("({x})/({EPS})"))
}

#[test]
fn the_witnesses_are_the_reviewed_inputs() {
    for (name, fixture, hash, length) in [
        (
            "tensor-hidden",
            tensor_hidden(),
            0x968d_72f7_fd27_8a4c_u64,
            47874,
        ),
        (
            "tensor-visible",
            tensor_visible(),
            0x2bf5_cd73_73d1_a349,
            47820,
        ),
        ("dim-quotient", dim_quotient(), 0xf653_c052_3a4a_6190, 47394),
        (
            "hard-pole-numerator_prefactor",
            hard_pole("numerator_prefactor"),
            0x7cdf_2feb_2653_d8c1,
            47356,
        ),
        (
            "hard-pole-overall_factor",
            hard_pole("overall_factor"),
            0x01c7_042b_872f_dcfd,
            47356,
        ),
    ] {
        assert_eq!((fnv(&fixture), fixture.len()), (hash, length), "{name}");
    }
}

/// The child route of `case` with the graph's numerator prefactor applied in
/// the root projector, as beta's callback does
/// (`project_physical_root_mode`: `tensor · σ(global_prefactor.num)`), on
/// `route` ("child" or "closed").
fn projected(case: &Case, route: &'static str, test: DepthTest) -> Result<(Atom, DepthCounts)> {
    // Round 8b: the prefactor multiplication as the TYPED scalar root
    // (`projected_counterterm_scalar`); as an opaque callback the child route
    // declines it (round8b_e).
    let prefactor = case.graph.global_prefactor.num.clone();
    let (value, counts) = depth::with_depth_test(test, || {
        depth::collect(|| {
            with_ir_hard(route, || {
                case.plan.projected_counterterm_scalar(
                    &case.graph,
                    case.model(),
                    &case.vakint,
                    &case.settings,
                    &prefactor,
                )
            })
        })
    });
    eprintln!("IRH_R5_PROJECTED route={route} counts={counts:?}");
    Ok((value?, counts))
}

/// Round 8b: a quotient factor (or the prefactor) with a declared pole
/// (k > 0, the bound above the quotient's loops) declines the child route
/// before H(γ) is integrated (`declared_order`, counted): no retry, no
/// exceeded alarm. Before round 8b the bound was raised and the child route
/// took the correction (`ensure_raised`).
fn ensure_raised(label: &str, counts: &DepthCounts) -> Result<()> {
    ensure!(
        counts.corrections >= 1
            && counts.taken == 0
            && counts.bounded >= 1
            && counts.exceeded == 0
            && counts.declined >= 1
            && counts.declared_order >= 1
            && counts.reason == Some("declared_order")
            && counts.retried == 0,
        "{label}: {counts:?}"
    );
    Ok(())
}

/// Entry projector: the graph projector is read (B) and refused as a graph
/// weight when poleful; R* and beta's R* path do not multiply it.
#[test]
fn a_projector_pole_is_read() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let epsilon = Atom::var(crate::utils::GS.dim_epsilon);
    for (expression, excess) in [
        (Atom::one(), 0),
        (Atom::one() / &epsilon, 1),
        (
            Atom::num(-2) / (Atom::var(crate::utils::GS.dim) - Atom::num(4)),
            1,
        ),
    ] {
        assert_eq!(
            regularity::certified_excess(Factor::GraphProjector, &expression),
            Ok(Some(excess))
        );
        assert_eq!(
            regularity::ensure_regular_weight("projector", &expression).is_ok(),
            excess == 0
        );
    }
    Ok(())
}

/// Entries overall_factor (and the weights at beta's boundary): every
/// spelling of a pole is refused, the regular neighbours and the
/// production factors pass.
#[test]
fn the_graph_weights_are_certified() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let parse = |text: &str| -> Result<Atom> {
        Ok(symbolica::try_parse!(text).map_err(|error| eyre::eyre!("{error}"))?)
    };
    for spelling in SPELLINGS {
        let pole = parse(&spelling.text())?;
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            let refused = regularity::ensure_regular_weight(name, &pole);
            ensure!(refused.is_err(), "{name} {spelling:?} must be refused");
            eprintln!("IRH_R5_WEIGHT {name} {spelling:?} {}", refused.unwrap_err());
        }
    }
    let neighbour = parse(&tensor().replace("-4)", "-3)"))?;
    for regular in [Atom::one(), Atom::num(1) / Atom::num(2), neighbour] {
        regularity::ensure_regular_weight("overall_factor", &regular)
            .map_err(|error| eyre::eyre!("{error}"))?;
    }
    // The production overall factor, as beta evaluates it.
    let production = parse(
        "(feynkit_generator_factor::{}::AutG(1))^(-1)*feynkit_generator_factor::{}::ExternalFermionOrderingSign(1)",
    )?;
    let evaluated = crate::graph::global::evaluate_overall_factor(production.as_view());
    regularity::ensure_regular_weight("overall_factor", &evaluated)
        .map_err(|error| eyre::eyre!("{error}"))?;
    ensure!(
        regularity::ensure_regular_weight("vertex_weight", &Atom::one()).is_err(),
        "a factor outside the list is refused"
    );
    Ok(())
}

/// Entry propagator_power: a power other than 1 never reaches R* (the
/// runtime graph rejects it), so no ε can enter through a power.
#[test]
fn a_propagator_power_cannot_carry_a_pole() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let dot = L3_006.replacen(
        "v1 -> v3 [id=4, particle_id=1, pdg=21, particle=\"Q\", directed=false, source_slot=1, target_slot=0, power=1,",
        "v1 -> v3 [id=4, particle_id=1, pdg=21, particle=\"Q\", directed=false, source_slot=1, target_slot=0, power=2,",
        1,
    );
    ensure!(dot != L3_006, "the fixture changes edge 4's power");
    use crate::feyngen::feynkit::FeynmanDiagramGammaLoopExt;
    let refused = super::super::recursive_tests::load(&dot)
        .and_then(|diagram| super::super::recursive_tests::colour_factored(&diagram))
        .and_then(|diagram| {
            diagram
                .to_gamma_loop_graph(None, true)
                .map(|_| ())
                .map_err(|error| eyre::eyre!("{error}"))
        });
    let error = format!("{:#}", refused.expect_err("a power of 2 is rejected"));
    ensure!(error.contains("propagator power"), "{error}");
    Ok(())
}

/// Entries compensation, root_normalisation, moment_reduction: the fixed
/// factors have no excess (the compensation polynomial, 1/(d−1), 1/(i q²)
/// with an ε-free invariant, the rank-two vacuum reduction 1/d); a closed
/// trace contracts to d = 4−2ε.
#[test]
fn the_fixed_normalisations_are_regular() -> Result<()> {
    crate::initialisation::test_initialise()?;
    use crate::utils::GS;
    let d = Atom::var(GS.dim);
    for a in [-2_i64, 0, 1, 3] {
        for (loops, order, degree) in [(1, 0, 2), (2, 1, 3), (3, 0, 4)] {
            let factor = super::super::top_mass::compensation_factor(
                super::super::top_mass::TopMassTerms::Keep,
                a,
                loops,
                order,
                degree,
                GS.dim_epsilon,
            );
            assert_eq!(
                regularity::certified_excess(Factor::Compensation, &factor),
                Ok(Some(0)),
                "{factor}"
            );
        }
    }
    let q2 = symbolica::parse!("irh_r5_test::q2");
    for regular in [
        Atom::one() / (&d - Atom::num(1)),
        Atom::one() / &d,
        Atom::one() / (&d * (&d + Atom::num(2))),
    ] {
        assert_eq!(
            regularity::certified_excess(Factor::MomentReduction, &regular),
            Ok(Some(0))
        );
    }
    // 1/(i q²): q² is a symbol in a denominator, refused as a graph factor;
    // beta's normalisation is fixed and builds it from the ε-free external
    // invariant (the entry's certificate is by construction).
    assert!(regularity::certified_excess(Factor::RootNormalisation, &(Atom::one() / &q2)).is_err());
    let trace = super::super::regularity::contract_closed(
        &symbolica::try_parse!(&format!(
            "({METRIC}({MINK}(4,{HEDGE}(81,1)),{MINK}(4,{HEDGE}(82,1))))^2"
        ))
        .map_err(|error| eyre::eyre!("{error}"))?,
    );
    let expected = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    ensure!(
        trace
            .as_ref()
            .is_some_and(|trace| (trace - &expected).expand().is_zero()),
        "g_ab g^ab = {trace:?}"
    );
    Ok(())
}

/// U7b: the uncontracted K3 path (`GAMMALOOP_UNCONTRACTED_NUMERATOR`, kind
/// `IrHard`) integrates the remainders of H(γ) only after the certificate, so
/// it honours the same refusals and (round 8) the same declines: Astra's
/// three −117/64 witnesses and the hard-vertex matrix row, with K3 on and in
/// check, the uncontracted strict switch on (a K3 error fails the run instead
/// of falling back). Round 8 on U7b: a declined or refused correction builds
/// no K3 record (before round 8 the bound was raised and K3 records were
/// built at the raised depth).
mod k3 {
    use super::super::super::uncontracted::{
        Kind, Mode, Switch, with_capture, with_strict, with_switch,
    };
    use super::*;

    /// The child route with K3 `mode`: the value, the depth counts and the
    /// number of K3 attempts reported.
    fn child_k3(case: &Case, mode: Mode) -> Result<(Atom, DepthCounts, usize)> {
        let (result, captured) = with_switch(Switch::new(mode, &[Kind::IrHard]), || {
            with_strict(true, || with_capture(|| projected(case, "child", FIXED)))
        });
        let (value, counts) = result?;
        let k3 = captured
            .iter()
            .filter(|captured| captured.kind == Kind::IrHard)
            .count();
        Ok((value, counts, k3))
    }

}

// ---------------------------------------------------------------------------
// MATRIX-R45: the mechanical variant matrix (coordinator requirement, 0
// WRONG). Every attribute that enters the product × ε⁻¹ in every spelling
// ([`SPELLINGS`]) × the child route under the production planner, STRICT and
// the guard, against today's (generic) path. A cell is RIGHT (the child route
// itself succeeded, no refusal, and equals today's value exactly), REFUSED
// (loud and counted, today's value; the class is pinned), LOUD (both routes
// fail with an error, no value) or WRONG (a value different from today's: the
// test fails). The native half (beta binaries, the DOT attributes) is
// testdata/irh_matrix/gen_matrix.py with its expected table
// testdata/irh_matrix/expected.tsv.
// ---------------------------------------------------------------------------

/// A MATRIX-R45 disposition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Disposition {
    Right,
    Refused(&'static str),
    Loud,
}

use Disposition::{Loud, Refused, Right};

const SID: Disposition = Refused("symbol_in_denominator");
const UT: Disposition = Refused("unresolved_tensor");
/// Round 8b: a declared pole on the quotient side declines the child route.
const DO: Disposition = Refused("declared_order");
/// Round 8i (8a + 8b integration): a graph weight with a pole is refused by
/// the weight normaliser (`regularity::normalise_weight`, round 8a's
/// contract), the correction refused in its class, today's value.
const PIF: Disposition = Refused("pole_in_fixed_factor");

/// The three child-route settings of every cell.
const MODES: [(&str, DepthTest); 3] = [
    ("child", FIXED),
    (
        "strict",
        DepthTest {
            strict: Some(true),
            ..FIXED
        },
    ),
    (
        "guard",
        DepthTest {
            guard: Some(true),
            ..FIXED
        },
    ),
];

/// Every entry of the closed list × every spelling, at the certificate: the
/// normalised factor shows the pole (excess ≥ 1) or is refused; never read
/// as regular. The graph weights are refused at beta's boundary in every
/// spelling.
#[test]
fn matrix_r45_every_listed_factor_reads_every_spelling() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let x = symbolica::parse!("irh_r45_test::x");
    let mut wrong = Vec::new();
    for entry in regularity::FACTORS {
        for spelling in SPELLINGS {
            let pole =
                symbolica::try_parse!(&spelling.text()).map_err(|error| eyre::eyre!("{error}"))?;
            let outcome = regularity::certified_excess(entry.factor, &(&x * &pole));
            eprintln!("IRH_R45_UNIT {} {spelling:?} {outcome:?}", entry.name);
            match outcome {
                Ok(Some(n)) if n >= 1 => {}
                Err(_) => {}
                other => wrong.push(format!("{} {spelling:?}: {other:?}", entry.name)),
            }
        }
    }
    for spelling in SPELLINGS {
        let pole =
            symbolica::try_parse!(&spelling.text()).map_err(|error| eyre::eyre!("{error}"))?;
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            if regularity::ensure_regular_weight(name, &pole).is_ok() {
                wrong.push(format!("weight {name} {spelling:?} accepted"));
            }
        }
    }
    // The Dirac trace contracts to 4d.
    let dirac = symbolica::try_parse!(&dirac_product()).map_err(|error| eyre::eyre!("{error}"))?;
    let contracted = regularity::contract_closed(&dirac);
    let expected = Atom::num(16) - Atom::num(8) * Atom::var(crate::utils::GS.dim_epsilon);
    ensure!(
        contracted
            .as_ref()
            .is_some_and(|trace| (trace - &expected).expand().is_zero()),
        "tr(γ_a γ^a) = {contracted:?}"
    );
    ensure!(wrong.is_empty(), "{wrong:#?}");
    Ok(())
}

/// The DOT overall factor of gen_matrix.py's `overall-<spelling>` variants:
/// the production factor times the spelling (and its regular neighbour).
fn overall_variants() -> Vec<(String, String)> {
    let production = "(feynkit_generator_factor::{}::AutG(1))^(-1)*feynkit_generator_factor::{}::ExternalFermionOrderingSign(1)";
    let mut variants = vec![
        ("eps", Spelling::Epsilon.text()),
        ("dm4", Spelling::DimensionMinusFour.text()),
        ("gtr", Spelling::Trace.text()),
        ("dtr", Spelling::DiracTrace.text()),
        ("gtr3", tensor().replace("-4)", "-3)")),
    ]
    .into_iter()
    .map(|(name, factor)| {
        (
            format!("overall-{name}"),
            format!("({production})*({factor})"),
        )
    })
    .collect::<Vec<_>>();
    variants.push(("overall-none".into(), production.into()));
    variants
}

/// gen_matrix.py writes the manifest's overall_factor binding from
/// testdata/irh_matrix/overall_canonical.tsv; it must be the canonical
/// string beta compares with (`diagram.overall_factor()`, the parsed DOT
/// attribute).
#[test]
fn matrix_r45_the_overall_canonical_table_is_current() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let table = include_str!("testdata/irh_matrix/overall_canonical.tsv");
    let mut wrong = Vec::new();
    for (name, text) in overall_variants() {
        let canonical = symbolica::try_parse!(&text)
            .map_err(|error| eyre::eyre!("{error}"))?
            .to_canonical_string();
        let line = format!("{name}\t{canonical}");
        if !table.lines().any(|row| row == line) {
            wrong.push(line);
        }
    }
    ensure!(
        wrong.is_empty(),
        "IRH_R45_CANONICAL_TABLE missing or stale rows:\n{}",
        wrong.join("\n")
    );
    Ok(())
}

// ---------------------------------------------------------------------------
// MATRIX-R45 review (2026-11-22): the closed list's new entries and the
// slot rule of tensor arguments.

/// Entry ir_dirac_closure (regularity review, finding 5): the IR Dirac
/// closure multiplied into H(γ) and its normalisation multiplied into h_j
/// after the truncation are certified; a pole in the normalisation (every
/// spelling) is refused, the production forms 1/Tr[1] = 1/4 and
/// 1/(Tr[1] d) are admitted, and a bispinor dimension that is not a slot
/// polynomial is refused.
#[test]
fn a_poleful_dirac_closure_normalisation_is_refused() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let parse = |text: &str| symbolica::try_parse!(text).map_err(|error| eyre::eyre!("{error}"));
    let bis = |dim: &str, n: usize| format!("{BIS}({dim},{HEDGE}({n},1))");
    let mink = format!("{MINK}(4,{HEDGE}(85,1))");
    let closure = parse(&format!(
        "{GAMMA}({},{},{mink})",
        bis("4", 83),
        bis("4", 84)
    ))?;
    for regular in ["1/4".to_owned(), format!("1/(4*{DIM})")] {
        let normalization = parse(&regular)?;
        ensure!(
            regularity::certify_dirac_closure(&closure, &normalization).is_ok(),
            "{regular} refused"
        );
    }
    for spelling in SPELLINGS {
        let normalization = parse(&format!("(1/4)*({})", spelling.text()))?;
        let refused = regularity::certify_dirac_closure(&closure, &normalization);
        ensure!(refused.is_err(), "{spelling:?} admitted");
    }
    let refused = regularity::certify_dirac_closure(
        &closure,
        &parse(&format!("(1/4)*({})", Spelling::Epsilon.text()))?,
    )
    .map_err(|r| r.class);
    ensure!(
        refused == Err(regularity::Refusal::PoleInFixedFactor),
        "{refused:?}"
    );
    for dim in [format!("(-2)/({DIM}-4)"), format!("({EPS})^(-1)")] {
        let poleful = parse(&format!(
            "{GAMMA}({},{},{mink})",
            bis(&dim, 83),
            bis(&dim, 84)
        ))?;
        let refused =
            regularity::certify_dirac_closure(&poleful, &parse("1/4")?).map_err(|r| r.class);
        ensure!(
            refused == Err(regularity::Refusal::UnresolvedTensor),
            "bis({dim}): {refused:?}"
        );
    }
    Ok(())
}

/// Regularity review, findings 3 and 4: a tensor structure's arguments are
/// slots (numbers, symbols, polynomials such as d or 4−2ε, structures of
/// slots). A scalar argument of a tensor that hides a pole, and a
/// representation dimension −2/(d−4) or 1/ε, were admitted as regular
/// (`Some(0)`) or unreadable; they are refused (`unresolved_tensor`) for the
/// quotient and the hard numerator and rejected as graph weights. The
/// production slots stay admitted.
#[test]
fn a_tensor_argument_must_be_a_slot() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let parse = |text: &str| symbolica::try_parse!(text).map_err(|error| eyre::eyre!("{error}"));
    let mink = |dim: &str, n: usize| format!("{MINK}({dim},{HEDGE}({n},1))");
    let bis = |dim: &str, n: usize| format!("{BIS}({dim},{HEDGE}({n},1))");
    let refused = [
        format!(
            "irh_r45_probe::{{spenso::tensor}}::T({},{})",
            mink("4", 86),
            tensor()
        ),
        format!(
            "irh_r45_probe::{{spenso::tensor}}::T({},({EPS})^(-1))",
            mink("4", 86)
        ),
        format!(
            "({METRIC}({},{}))^2",
            mink(&format!("(-2)/({DIM}-4)"), 81),
            mink(&format!("(-2)/({DIM}-4)"), 82)
        ),
        format!(
            "{GAMMA}({},{},{})*{GAMMA}({},{},{})",
            bis(&format!("(-2)/({DIM}-4)"), 83),
            bis(&format!("(-2)/({DIM}-4)"), 84),
            mink("4", 85),
            bis(&format!("(-2)/({DIM}-4)"), 84),
            bis(&format!("(-2)/({DIM}-4)"), 83),
            mink("4", 85)
        ),
        format!(
            "{GAMMA}({},{},{})",
            bis(&format!("({EPS})^(-1)"), 83),
            bis(&format!("({EPS})^(-1)"), 84),
            mink("4", 85)
        ),
    ];
    for text in &refused {
        let atom = parse(text)?;
        for factor in [Factor::QuotientVertexNumerator, Factor::HardNumerator] {
            let outcome = regularity::certified_excess(factor, &atom).map_err(|r| r.class);
            ensure!(
                outcome == Err(regularity::Refusal::UnresolvedTensor),
                "{factor:?} {text}: {outcome:?}"
            );
        }
        ensure!(
            regularity::ensure_regular_weight("numerator_prefactor", &atom).is_err(),
            "weight {text} accepted"
        );
    }
    let admitted = [
        format!("({METRIC}({},{}))^2", mink("4", 81), mink("4", 82)),
        format!("({METRIC}({},{}))^2", mink(DIM, 81), mink(DIM, 82)),
        format!(
            "({METRIC}({},{}))^2",
            mink(&format!("4-2*{EPS}"), 81),
            mink(&format!("4-2*{EPS}"), 82)
        ),
        format!(
            "{GAMMA}({},{},{})",
            bis("4", 83),
            bis("4", 84),
            mink(DIM, 85)
        ),
    ];
    for text in &admitted {
        let atom = parse(text)?;
        for factor in [Factor::QuotientVertexNumerator, Factor::HardNumerator] {
            let outcome = regularity::certified_excess(factor, &atom).map_err(|r| r.class);
            ensure!(outcome == Ok(Some(0)), "{factor:?} {text}: {outcome:?}");
        }
    }
    Ok(())
}

/// Entry moment_reduction (regularity review, finding 2): every rank-ten
/// orthogonal Weingarten coefficient in a symbolic d has a 1/(d−4) (excess
/// 1), which a series in ε with d symbolic does not see. The Laurent order
/// of an R* insertion coefficient is now read after d = 4−2ε as well, so
/// the closure integral is requested one order deeper; a coefficient
/// regular at d = 4 (rank eight, 1/(d−1)) keeps its order.
#[test]
fn a_rank_ten_reduction_coefficient_pole_is_read() -> Result<()> {
    crate::initialisation::test_initialise()?;
    use crate::utils::GS;
    let d = Atom::var(GS.dim);
    let valuation = |coefficient: &Atom| {
        super::super::integrate::insertion_coefficient_valuation(coefficient, GS.dim_epsilon)
    };
    ensure!(valuation(&(Atom::num(-2) / (&d - Atom::num(4))))? == Some(-1));
    ensure!(valuation(&(Atom::one() / (&d - Atom::num(1))))? == Some(0));
    ensure!(
        valuation(&(Atom::var(GS.dim_epsilon).pow(Atom::num(-1)) / (&d - Atom::num(4))))?
            == Some(-2)
    );
    ensure!(valuation(&Atom::Zero)?.is_none());
    for (rank, pole) in [(8_usize, 0_i64), (10, -1)] {
        let table = feynkit_tensor::OrthogonalWeingarten::for_rank(rank, d.clone())
            .map_err(|error| eyre::eyre!("{error}"))?;
        let mut lowest = 0_i64;
        for (coset, coefficient) in table.coefficients() {
            let excess = regularity::certified_excess(Factor::MomentReduction, coefficient);
            let order = valuation(coefficient)?;
            eprintln!("IRH_R45_WEINGARTEN rank={rank} {coset:?} excess={excess:?} order={order:?}");
            if let Some(order) = order {
                lowest = lowest.min(order);
            }
        }
        ensure!(
            lowest == pole,
            "rank {rank}: lowest order {lowest}, expected {pole}"
        );
    }
    Ok(())
}

/// IRH-DEPTH round 8 (r47 finding 2): the weight normaliser
/// ([`regularity::normalise_weight`]) returns the LITERAL's value for every
/// spelling of 1, −1 and 2 (closed metric and Dirac traces with fresh
/// slots, in a denominator and in a numerator, `d − 4 + 2ε + 1`, `ε/ε`,
/// `1/(1 + (d − 4)/ε)`, vakint's FORM `d`, nested forms), refuses every
/// spelling of a pole (`ε⁻¹`, `−2/(d − 4)`, `−2/(g_ab g^ab − 4)`, the
/// Dirac trace), and refuses what it cannot decide (an open index, an
/// unknown symbol or function) and an exact zero. The order is decided on
/// the whole scalar: `(d² − 16)/(d − 4) = d + 4` is regular.
#[test]
fn round8_every_spelling_of_a_weight_normalises_to_its_literal() -> Result<()> {
    use regularity::{WeightRefusal, normalise_weight};
    crate::initialisation::test_initialise()?;
    let parse = |text: &str| -> Result<Atom> {
        Ok(symbolica::try_parse!(text).map_err(|error| eyre::eyre!("{text}: {error}"))?)
    };
    let slot = |n: usize| format!("{MINK}(4,{HEDGE}({n},1))");
    let trace = format!("({METRIC}({},{}))^2", slot(81), slot(82));
    let dirac = dirac_product();
    let one_traced = format!("-2*{EPS}/({trace}-4)");
    let spellings: Vec<(i64, String)> = vec![
        (1, "1".into()),
        (1, one_traced.clone()),
        (1, format!("{trace}/(4-2*{EPS})")),
        (1, format!("({dirac})/(4*{DIM})")),
        (1, format!("({dirac})/(16-8*{EPS})")),
        (1, format!("{DIM}-4+2*{EPS}+1")),
        (1, format!("{EPS}/{EPS}")),
        (1, format!("-2*{EPS}/({DIM}-4)")),
        (1, format!("-2*{EPS}/(vakint::{{}}::d-4)")),
        (1, format!("({one_traced})^2*({trace}/(4-2*{EPS}))")),
        (1, format!("1/(2-({DIM}-4+2*{EPS}+1))")),
        (-1, "-1".into()),
        (-1, format!("1/(1+({DIM}-4)/{EPS})")),
        (-1, format!("({DIM}-4)/(2*{EPS})")),
        (-1, format!("-{trace}/(4-2*{EPS})")),
        (2, "2".into()),
        (2, format!("2*{one_traced}")),
        (2, format!("{DIM}-4+2*{EPS}+2")),
        (2, format!("-4*{EPS}/({trace}-4)")),
    ];
    let mut wrong = Vec::new();
    for (literal, spelling) in &spellings {
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            match normalise_weight(name, &parse(spelling)?) {
                Ok(weight) if weight.value() == &Atom::num(*literal) && weight.order() == 0 => {}
                other => wrong.push(format!("{name} {spelling} (literal {literal}): {other:?}")),
            }
        }
    }
    let regular = normalise_weight(
        "overall_factor",
        &parse(&format!("({DIM}^2-16)/({DIM}-4)"))?,
    );
    match &regular {
        Ok(weight)
            if (weight.value() - parse(&format!("8-2*{EPS}"))?)
                .expand()
                .is_zero() => {}
        other => wrong.push(format!("(d^2-16)/(d-4): {other:?}")),
    }
    let poles = [
        format!("({EPS})^(-1)"),
        format!("-2/({DIM}-4)"),
        format!("-2/({trace}-4)"),
        dirac_trace(),
        format!("{EPS}^(-2)*(1+{EPS})"),
    ];
    for pole in &poles {
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            match normalise_weight(name, &parse(pole)?) {
                Err(refused) if refused.class == WeightRefusal::Pole => {
                    eprintln!("IRH_R8_WEIGHT_REFUSED {name} {refused}");
                }
                other => wrong.push(format!("pole {name} {pole}: {other:?}")),
            }
        }
    }
    let open = format!("{METRIC}({},{})", slot(81), slot(82));
    let refused = [
        (open, WeightRefusal::OpenIndex),
        ("irh_r8_test::x".to_owned(), WeightRefusal::UnknownSymbol),
        (
            "1/(irh_r8_test::x-4)".to_owned(),
            WeightRefusal::Unsupported(regularity::Refusal::SymbolInDenominator),
        ),
        (
            "irh_r8_test::f(2)".to_owned(),
            WeightRefusal::Unsupported(regularity::Refusal::OpaqueFunction),
        ),
        (format!("{DIM}-4+2*{EPS}"), WeightRefusal::Zero),
        ("0".to_owned(), WeightRefusal::Zero),
    ];
    for (text, class) in &refused {
        match normalise_weight("overall_factor", &parse(text)?) {
            Err(refused) if refused.class == *class => {}
            other => wrong.push(format!("{text}: expected {class:?}, got {other:?}")),
        }
    }
    match normalise_weight("vertex_weight", &Atom::one()) {
        Err(refused)
            if refused.class == WeightRefusal::Unsupported(regularity::Refusal::OutsideList) => {}
        other => wrong.push(format!("vertex_weight: {other:?}")),
    }
    ensure!(wrong.is_empty(), "{wrong:#?}");
    Ok(())
}

/// IRH-DEPTH round 8a repair (review N1): a weight whose normalisation
/// divides by zero (a dimension spelling that is exactly 0 at
/// d = 4 − 2ε, `(d − 4 + 2ε)⁻¹`; a closed trace that does; a literal 1/0;
/// a constant that vanishes, `(√4 − 2)⁻¹`) holds a NON-FINITE value
/// (symbolica's ⧞ or an indeterminate). It has no ε, so an order read from
/// ε alone is 0: it was admitted as regular, and the run multiplied ⧞ into
/// the projected poles, which symbolica turned into a local zero (rc 0).
/// Every such spelling, in every weight name, must be refused as
/// `non_finite` (wherever the division sits: alone, in a sum, in a product,
/// under a further inversion), and so must a value whose zero the
/// normaliser cannot decide (a constant function or a non-integer power
/// left after simplification, an inexact number): `undecidable`. A
/// constant spelling that DOES simplify to a rational stays accepted, at
/// the literal's value.
#[test]
fn round8a_a_non_finite_or_undecidable_weight_is_refused() -> Result<()> {
    // Classes by label: `non_finite`, `undecidable` (so this test compiles
    // and fails before the classes exist).
    use regularity::normalise_weight;
    crate::initialisation::test_initialise()?;
    let parse = |text: &str| -> Result<Atom> {
        Ok(symbolica::try_parse!(text).map_err(|error| eyre::eyre!("{text}: {error}"))?)
    };
    let slot = |n: usize| format!("{MINK}(4,{HEDGE}({n},1))");
    let trace = format!("({METRIC}({},{}))^2", slot(81), slot(82));
    let zero = format!("({DIM}-4+2*{EPS})");
    let non_finite = [
        "1/0".to_owned(),
        format!("{zero}^(-1)"),
        format!("1+{zero}^(-1)"),
        format!("{EPS}*{zero}^(-1)"),
        format!("({trace}-4+2*{EPS})^(-1)"),
        format!("1+(1+{zero}^(-1))^(-1)"),
        format!("({zero}^(-1))^2*{EPS}"),
        "(sqrt(4)-2)^(-1)".to_owned(),
    ];
    let mut wrong = Vec::new();
    for text in &non_finite {
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            match parse(text).map(|atom| normalise_weight(name, &atom)) {
                Ok(Err(refused)) if refused.class.label() == "non_finite" => {
                    eprintln!("IRH_R8A_NON_FINITE {name} {text}: {refused}");
                }
                other => wrong.push(format!("non-finite {name} {text}: {other:?}")),
            }
        }
    }
    let undecidable = [
        "(sin(𝜋))^(-1)".to_owned(),
        "zeta(3)".to_owned(),
        "2^(1/2)".to_owned(),
        "(8^(1/2)-2*2^(1/2))^(-1)".to_owned(),
        "1/(log(2)-1)".to_owned(),
        "0.5".to_owned(),
    ];
    for text in &undecidable {
        for name in ["overall_factor", "numerator_prefactor", "projector"] {
            match parse(text).map(|atom| normalise_weight(name, &atom)) {
                Ok(Err(refused))
                    if matches!(
                        refused.class.label(),
                        "undecidable" | "non_finite" | "opaque_function"
                    ) =>
                {
                    eprintln!("IRH_R8A_UNDECIDABLE {name} {text}: {refused}");
                }
                other => wrong.push(format!("undecidable {name} {text}: {other:?}")),
            }
        }
    }
    // A constant spelling that simplifies to a rational: the literal.
    for (literal, text) in [(1, "sqrt(4)-1"), (1, "𝑖*(-𝑖)"), (-1, "(sqrt(4)-3)^(-1)")] {
        match parse(text).map(|atom| normalise_weight("overall_factor", &atom)) {
            Ok(Ok(weight)) if weight.value() == &Atom::num(literal) => {}
            other => wrong.push(format!("constant {text} (literal {literal}): {other:?}")),
        }
    }
    ensure!(wrong.is_empty(), "{wrong:#?}");
    Ok(())
}

/// lane irlin (lane-preq finding at row depth 7): vakint's multiple zeta value
/// `MZV(5,3)` in a deep inserted row coefficient is a real constant like
/// `zeta(3)`: a quotient vertex numerator holding it is regular (k = 0), and a
/// pole in front of it is still read; an MZV with a symbolic argument stays
/// an opaque function.
#[test]
fn a_multiple_zeta_value_is_a_constant() -> Result<()> {
    crate::initialisation::test_initialise()?;
    let mzv = "vakint::MZV(5,3)";
    for (text, expected) in [
        (format!("{mzv}*{EPS}^2+zeta(3)"), Ok(Some(0))),
        (format!("{mzv}/{EPS}"), Ok(Some(1))),
    ] {
        let atom = symbolica::try_parse!(&text).map_err(|error| eyre::eyre!("{error}"))?;
        for factor in [Factor::QuotientVertexNumerator, Factor::HardNumerator] {
            let outcome = regularity::certified_excess(factor, &atom).map_err(|r| r.class);
            ensure!(outcome == expected, "{factor:?} {text}: {outcome:?}");
        }
    }
    let symbolic = symbolica::try_parse!("vakint::MZV(5,x)").map_err(|error| eyre::eyre!("{error}"))?;
    let outcome = regularity::certified_excess(Factor::QuotientVertexNumerator, &symbolic).map_err(|r| r.class);
    ensure!(outcome == Err(regularity::Refusal::OpaqueFunction), "symbolic MZV: {outcome:?}");
    Ok(())
}
