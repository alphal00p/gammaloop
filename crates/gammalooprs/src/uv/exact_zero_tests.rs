//! Lib tests of the route from the engine's objects to the exact reduction
//! (`uv::exact_zero`): the Levi-Civita convention against explicit Dirac
//! matrices (a wrong sign of the conversion is caught), Idenso's tensor
//! through the one conversion, hatted contractions, refusals by name, the
//! removal of zero groups of non-local terms from pole keys (a genuinely
//! non-zero non-local term stays), and an identity of three and five gamma
//! matrices on an open line.

use std::collections::BTreeMap;

use eyre::Result;
use idenso::{
    dirac::{AGS, BMHV},
    representations::Bispinor,
};
use spenso::structure::representation::{Minkowski, RepName};
use symbolica::{
    atom::{Atom, AtomCore},
    function, symbol,
};

use crate::{
    initialisation::test_initialise,
    utils::{GS, load_generic_model},
    uv::{
        BmhvSchemeSettings, BmhvSymbols, UVgenerationSettings, UvLorentzScheme,
        blocks::{levi_civita_symbol, pbar_symbol, qbar_symbol, qhat_symbol},
        admission::{AdmissionContext, Ghost, Scheme},
        evaluation::LaurentKeys,
        exact_zero::{
            ExactZeroRefusal, MassState, Vocabulary, constant_status, is_exactly_zero, non_local_factor,
            remove_zero_remainders, remove_zero_remainders_at, without_removed_groups, without_removed_groups_at,
        },
        lorentz::LorentzCtx,
        records::ForestChecks,
    },
};

// ------------------------------------------------------------------ explicit matrices

/// A Gaussian integer.
type Z = (i64, i64);
type M4 = [[Z; 4]; 4];

fn zmul(a: Z, b: Z) -> Z {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}
fn zadd(a: Z, b: Z) -> Z {
    (a.0 + b.0, a.1 + b.1)
}
fn mmul(a: &M4, b: &M4) -> M4 {
    let mut c = [[(0, 0); 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                c[i][j] = zadd(c[i][j], zmul(a[i][k], b[k][j]));
            }
        }
    }
    c
}
fn mscale(a: &M4, s: Z) -> M4 {
    let mut c = *a;
    for row in &mut c {
        for x in row.iter_mut() {
            *x = zmul(*x, s);
        }
    }
    c
}
fn madd(a: &M4, b: &M4) -> M4 {
    let mut c = *a;
    for i in 0..4 {
        for j in 0..4 {
            c[i][j] = zadd(a[i][j], b[i][j]);
        }
    }
    c
}

/// The Dirac representation, upper indices: `gamma^0 = diag(1, 1, -1, -1)`,
/// `gamma^k = [[0, sigma_k], [-sigma_k, 0]]`.
fn gammas() -> [M4; 4] {
    let o = (0, 0);
    let (p, m, i, mi) = ((1, 0), (-1, 0), (0, 1), (0, -1));
    [
        [[p, o, o, o], [o, p, o, o], [o, o, m, o], [o, o, o, m]],
        [[o, o, o, p], [o, o, p, o], [o, m, o, o], [m, o, o, o]],
        [[o, o, o, mi], [o, o, i, o], [o, i, o, o], [mi, o, o, o]],
        [[o, o, p, o], [o, o, o, m], [m, o, o, o], [o, p, o, o]],
    ]
}

/// `eps^{abcd}` with `eps^{0123} = +1`.
fn eps(idx: [usize; 4]) -> i64 {
    let mut v = idx;
    let mut sign = 1;
    for a in 0..4 {
        for b in a + 1..4 {
            if v[a] == v[b] {
                return 0;
            }
        }
    }
    for a in 0..4 {
        for b in 0..3 - a {
            if v[b] > v[b + 1] {
                v.swap(b, b + 1);
                sign = -sign;
            }
        }
    }
    sign
}

/// `X` with `eps^{a b c mu} gamma_a gamma_b gamma_c = X gamma^mu gamma5` for
/// every `mu` (explicit matrices, `gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3`,
/// `eps^{0123} = +1`, metric `diag(+1, -1, -1, -1)`).
fn eps_three_gammas_coefficient() -> Z {
    let g = gammas();
    let eta = [1, -1, -1, -1];
    let g5 = mscale(&mmul(&mmul(&g[0], &g[1]), &mmul(&g[2], &g[3])), (0, 1));
    let mut found: Option<Z> = None;
    for mu in 0..4 {
        let mut sum = [[(0, 0); 4]; 4];
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let e = eps([a, b, c, mu]);
                    if e == 0 {
                        continue;
                    }
                    let s = e * eta[a] * eta[b] * eta[c];
                    sum = madd(&sum, &mscale(&mmul(&mmul(&g[a], &g[b]), &g[c]), (s, 0)));
                }
            }
        }
        let target = mmul(&g[mu], &g5);
        // the scalar X from one non-zero entry, then every entry checked
        let (i, j) = (0..16)
            .map(|n| (n / 4, n % 4))
            .find(|&(i, j)| target[i][j] != (0, 0))
            .unwrap();
        let t = target[i][j];
        // target entries are units (+-1, +-i): X = sum / t = sum * conj(t)
        let x = zmul(sum[i][j], (t.0, -t.1));
        assert_eq!(
            mscale(&target, x),
            sum,
            "eps gamma gamma gamma is X gamma^mu gamma5"
        );
        match found {
            None => found = Some(x),
            Some(y) => assert_eq!(x, y),
        }
    }
    found.unwrap()
}

// ------------------------------------------------------------------ engine atoms

fn label(name: &str) -> Atom {
    Atom::var(symbol!(&format!("uv_exact_zero::{name}")))
}
fn bar(name: &str) -> Atom {
    Minkowski {}.new_rep(4).to_symbolic([label(name)])
}
fn full(name: &str) -> Atom {
    Minkowski {}.new_rep(GS.dim).to_symbolic([label(name)])
}
fn hat_slot(dh: symbolica::atom::Symbol, name: &str) -> Atom {
    Minkowski {}.new_rep(dh).to_symbolic([label(name)])
}
fn spin(name: &str) -> Atom {
    Bispinor {}.new_rep(4).to_symbolic([label(name)])
}
fn gamma(slot: Atom, i: &str, j: &str) -> Atom {
    function!(AGS.gamma, spin(i), spin(j), slot)
}
fn gamma5(i: &str, j: &str) -> Atom {
    function!(AGS.gamma5, spin(i), spin(j))
}
fn projp(i: &str, j: &str) -> Atom {
    function!(AGS.projp, spin(i), spin(j))
}
fn levi(a: &str, b: &str, c: &str, d: &str) -> Atom {
    function!(levi_civita_symbol(), bar(a), bar(b), bar(c), bar(d))
}
fn z(x: Z) -> Atom {
    Atom::num(x.0) + Atom::num(x.1) * Atom::i()
}

fn named_bmhv() -> UVgenerationSettings {
    UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::Bmhv(BmhvSchemeSettings {
            symbols: Some(BmhvSymbols {
                epsilon: "eps".into(),
                dimension: "d".into(),
                hat_dimension: "dh".into(),
                evanescent_tag: "eta".into(),
            }),
            ..Default::default()
        }),
        ..Default::default()
    }
}

/// The toy model of the BMHV tests, which declares its `regularization` block
/// (the direct method reads its symbols from it only).
fn toy_model() -> Result<crate::model::Model> {
    crate::model::Model::from_json(include_str!(
        "../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
    ))
    .map_err(|error| eyre::eyre!("the toy model: {error:?}"))
}

fn vocabulary() -> Result<(LorentzCtx, Vocabulary, symbolica::atom::Symbol)> {
    let model = load_generic_model("scalars");
    let lorentz = LorentzCtx::new(&named_bmhv(), &model)?;
    let dh = lorentz.hatted_dimension().expect("BMHV");
    Ok((lorentz, Vocabulary::new(dh), dh))
}

/// `eps^{abc mu} gamma_a gamma_b gamma_c` on the line `s1 -> s4`.
fn eps_word() -> Atom {
    levi("a", "b", "c", "mu")
        * gamma(bar("a"), "s1", "s2")
        * gamma(bar("b"), "s2", "s3")
        * gamma(bar("c"), "s3", "s4")
}

/// The engine's Levi-Civita tensor against explicit matrices: the identity
/// with the coefficient computed from matrices is decided zero, with the
/// opposite sign (a wrong sign of the conversion) not zero; the same through
/// Idenso's tensor (`epsilon = -i levi_civita`, converted in the one place).
#[test]
fn levi_civita_convention_against_explicit_matrices() -> Result<()> {
    test_initialise()?;
    let (_, vocabulary, _) = vocabulary()?;
    let x = eps_three_gammas_coefficient();
    assert_eq!(x.0, 0, "the coefficient is imaginary");
    assert_eq!(x.1.abs(), 6);
    let rhs = z(x) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&eps_word() - &rhs))?);
    assert!(
        !is_exactly_zero(&vocabulary, &(&eps_word() + &rhs))?,
        "a wrong sign is caught"
    );
    // Idenso's epsilon^{0123} = -i: i * epsilon = levi_civita
    let idenso = Atom::i()
        * function!(
            *idenso::epsilon::EPSILON_SYMBOL,
            bar("a"),
            bar("b"),
            bar("c"),
            bar("mu")
        )
        * gamma(bar("a"), "s1", "s2")
        * gamma(bar("b"), "s2", "s3")
        * gamma(bar("c"), "s3", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&idenso - &rhs))?);
    assert!(!is_exactly_zero(&vocabulary, &(&idenso + &rhs))?);
    // the open index through an embedding of a full slot and the written pbar
    let embedded = levi("a", "b", "c", "x")
        * function!(BMHV.bar, full("nu"), bar("x"))
        * gamma(bar("a"), "s1", "s2")
        * gamma(bar("b"), "s2", "s3")
        * gamma(bar("c"), "s3", "s4");
    let embedded_rhs = z(x)
        * gamma(bar("y"), "s1", "t")
        * function!(BMHV.bar, full("nu"), bar("y"))
        * gamma5("t", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&embedded - &embedded_rhs))?);
    let with_p = levi("a", "b", "c", "x")
        * function!(GS.external_mom, 2, bar("x"))
        * gamma(bar("a"), "s1", "s2")
        * gamma(bar("b"), "s2", "s3")
        * gamma(bar("c"), "s3", "s4");
    let with_pbar = z(x)
        * gamma(bar("y"), "s1", "t")
        * function!(GS.external_mom, 2, bar("y"))
        * gamma5("t", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&with_p - &with_pbar))?);
    let open_pbar = function!(pbar_symbol(), 2, full("nu")) * gamma(full("nu"), "s1", "s4");
    let split = function!(GS.external_mom, 2, bar("w")) * gamma(bar("w"), "s1", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&open_pbar - &split))?);
    Ok(())
}

/// Hatted contractions give polynomials in `dh` (the scalar hatted dimension
/// is read): `gammahat^nu gammahat^mu gammahat_nu = (2 - dh) gammahat^mu`; the
/// evanescent tag is a named scalar, never identified with `dh`.
#[test]
fn hatted_contractions_and_scalars() -> Result<()> {
    test_initialise()?;
    let (_, vocabulary, dh) = vocabulary()?;
    let word = gamma(hat_slot(dh, "n"), "s1", "s2")
        * gamma(hat_slot(dh, "m"), "s2", "s3")
        * gamma(hat_slot(dh, "n"), "s3", "s4");
    let reduced = (Atom::num(2) - Atom::var(dh)) * gamma(hat_slot(dh, "m"), "s1", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&word - &reduced))?);
    let tagged = (Atom::num(2) + Atom::num(2) * Atom::var(symbol!("uv_exact_zero::eta")))
        * gamma(hat_slot(dh, "m"), "s1", "s4");
    assert!(!is_exactly_zero(&vocabulary, &(&word - &tagged))?);
    // barred and hatted parts of a full open index are independent
    let full_gamma = gamma(full("m"), "s1", "s4");
    let parts = gamma(bar("x"), "s1", "s4") * function!(BMHV.bar, full("m"), bar("x"))
        + gamma(hat_slot(dh, "y"), "s1", "s4") * function!(BMHV.hat, full("m"), hat_slot(dh, "y"));
    assert!(is_exactly_zero(&vocabulary, &(&full_gamma - &parts))?);
    let barred_only = gamma(bar("x"), "s1", "s4") * function!(BMHV.bar, full("m"), bar("x"));
    assert!(!is_exactly_zero(
        &vocabulary,
        &(&full_gamma - &barred_only)
    )?);
    Ok(())
}

/// What the route cannot read is refused by name, never decided zero.
#[test]
fn refusals_are_named() -> Result<()> {
    test_initialise()?;
    let (_, vocabulary, _) = vocabulary()?;
    let unknown = function!(symbol!("uv_exact_zero::T"), bar("a")) * gamma(bar("a"), "s1", "s2");
    assert!(matches!(
        is_exactly_zero(&vocabulary, &unknown),
        Err(ExactZeroRefusal::Untranslatable(_))
    ));
    let trace = gamma(bar("a"), "s1", "s2") * gamma(bar("a"), "s2", "s1");
    assert!(matches!(
        is_exactly_zero(&vocabulary, &trace),
        Err(ExactZeroRefusal::Untranslatable(m)) if m.contains("closed spinor chain")
    ));
    let ends = gamma(bar("a"), "s1", "s2") * function!(GS.external_mom, 1, bar("a"))
        + gamma(bar("a"), "s1", "s3") * function!(GS.external_mom, 1, bar("a"));
    assert!(matches!(
        is_exactly_zero(&vocabulary, &ends),
        Err(ExactZeroRefusal::Untranslatable(m)) if m.contains("open spinor ends")
    ));
    let float = Atom::num(symbolica::domains::float::Float::with_val(53, 0.5))
        * gamma(bar("a"), "s1", "s2")
        * function!(GS.external_mom, 1, bar("a"));
    assert!(is_exactly_zero(&vocabulary, &float).is_err());
    let scalar_d =
        Atom::var(GS.dim) * gamma(bar("a"), "s1", "s2") * function!(GS.external_mom, 1, bar("a"));
    assert!(is_exactly_zero(&vocabulary, &scalar_d).is_err());
    Ok(())
}

/// The removal in a pole key: the terms with a logarithm and with the
/// auxiliary mass whose group is exactly zero go (counted), the local terms
/// stay; a planted genuinely non-zero non-local term stays and keeps the
/// flag; a finite key is not read.
#[test]
fn zero_groups_of_non_local_terms_are_removed() -> Result<()> {
    test_initialise()?;
    let (lorentz, _, _) = vocabulary()?;
    let x = eps_three_gammas_coefficient();
    let zero = &eps_word() - z(x) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(GS.m_uv_vacuum).pow(Atom::num(-2))
    );
    let mu_log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(symbol!("uv_exact_zero::mu2"))
    );
    let local =
        Atom::var(symbol!("uv_exact_zero::g")) * gamma(bar("mu"), "s1", "t") * projp("t", "s4");
    let key = &local + &log * &zero + &mu_log * &zero * Atom::num(3);
    let keys = LaurentKeys::from([((0, 1), key.clone()), ((0, 0), &log * &zero)]);
    assert!(!ForestChecks::of_keys(&keys).is_clean());
    let (cleaned, report) = remove_zero_remainders(&lorentz, &keys, None);
    assert!(ForestChecks::of_keys(&cleaned).is_clean(), "{cleaned:?}");
    assert!(((&cleaned[&(0, 1)] - &local).expand()).is_zero());
    assert_eq!(report.removed, BTreeMap::from([((0, 1), 4)]));
    assert_eq!(report.groups_tested, 2);
    assert!(report.refused.is_empty());
    assert_eq!(cleaned[&(0, 0)], keys[&(0, 0)], "a finite key is not read");
    // a planted non-zero non-local term (a mutation of one coefficient) stays
    let planted = &key + &log * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let (kept, report) = remove_zero_remainders(&lorentz, &LaurentKeys::from([((0, 1), planted)]), None);
    assert!(ForestChecks::of_keys(&kept).logarithm);
    assert!(ForestChecks::of_keys(&kept).auxiliary_mass);
    assert_eq!(
        report.removed,
        BTreeMap::from([((0, 1), 2)]),
        "the mu log group is still zero"
    );
    // a refused group is kept, flagged and named
    let refused =
        &log * function!(symbol!("uv_exact_zero::T"), bar("a")) * gamma(bar("a"), "s1", "s4");
    let (kept, report) =
        remove_zero_remainders(&lorentz, &LaurentKeys::from([((0, 2), refused.clone())]), None);
    assert_eq!(kept[&(0, 2)], refused);
    assert_eq!(report.refused[&(0, 2)].len(), 1);
    Ok(())
}

/// Key form `bmhv_blocks/2` writes the barred and hatted parts of an edge
/// momentum with an open full index as `qbar(e, mu)` / `qhat(e, mu)` (element
/// values): the route reads them as `Q(e)` projected, exactly as `pbar` /
/// `phat` for `P(i)`; an edge momentum is never identified with an external
/// one of the same number.
#[test]
fn written_edge_momenta_are_read_like_external_ones() -> Result<()> {
    test_initialise()?;
    let (_, vocabulary, dh) = vocabulary()?;
    let open_qbar = function!(qbar_symbol(), 3, full("nu")) * gamma(full("nu"), "s1", "s4");
    let split_bar = function!(GS.emr_mom, 3, bar("w")) * gamma(bar("w"), "s1", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&open_qbar - &split_bar))?);
    let open_qhat = function!(qhat_symbol(), 3, full("nu")) * gamma(full("nu"), "s1", "s4");
    let split_hat =
        function!(GS.emr_mom, 3, hat_slot(dh, "w")) * gamma(hat_slot(dh, "w"), "s1", "s4");
    assert!(is_exactly_zero(&vocabulary, &(&open_qhat - &split_hat))?);
    assert!(
        !is_exactly_zero(&vocabulary, &(&open_qbar - &open_qhat))?,
        "barred and hatted parts differ"
    );
    let open_pbar = function!(pbar_symbol(), 3, full("nu")) * gamma(full("nu"), "s1", "s4");
    assert!(
        !is_exactly_zero(&vocabulary, &(&open_qbar - &open_pbar))?,
        "Q(3) is not P(3)"
    );
    Ok(())
}

/// Hook A on the display keys: the groups removed from the canonical keys
/// (by their non-local factor) leave the keys before the numeric colour step
/// too, whatever the colour symbols that multiply them there; a key with no
/// removed group is unchanged.
#[test]
fn display_keys_lose_the_removed_groups() -> Result<()> {
    test_initialise()?;
    let (lorentz, _, _) = vocabulary()?;
    let x = eps_three_gammas_coefficient();
    let zero = &eps_word() - z(x) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(GS.m_uv_vacuum).pow(Atom::num(-2))
    );
    let local =
        Atom::var(symbol!("uv_exact_zero::g")) * gamma(bar("mu"), "s1", "t") * projp("t", "s4");
    let keys = LaurentKeys::from([((0, 1), &local + &log * &zero), ((0, 2), &log * &local)]);
    let (cleaned, report) = remove_zero_remainders(&lorentz, &keys, None);
    assert_eq!(report.removed, BTreeMap::from([((0, 1), 2)]));
    // the display form: a symbolic colour invariant in front of every term
    let casimir = Atom::var(symbol!("uv_exact_zero::cas"));
    let display = LaurentKeys::from([
        ((0, 1), (&casimir * (&local + &log * &zero)).expand()),
        ((0, 2), &casimir * &log * &local),
    ]);
    let shown = without_removed_groups(&display, &report.removed_groups, None);
    assert!(
        ((&shown[&(0, 1)] - &casimir * &local).expand()).is_zero(),
        "{shown:?}"
    );
    assert_eq!(shown[&(0, 2)], display[&(0, 2)]);
    assert!(((&cleaned[&(0, 1)] - &local).expand()).is_zero());
    Ok(())
}

/// An identity on one open spinor line with one open vector index, in the engine's own writing (a barred leg slot
/// behind `PiBar`, a projector at the end). With `X` from `eps_{mabc} g^a g^b g^c = X g_m g5`, moving `g_m` through the
/// line gives `eps_{abce} g^a g_m g^b g^c g^e = -2 X g_m g5`, `eps_{abce} g^a g^b g^c g_m g^e = 2 X g_m g5` and
/// `eps_{abcm} g^a g^b g^c = -X g_m g5`, so the coefficients `3/5, -1/5, -8/5` add up to zero for every `X`; with one
/// coefficient changed they do not.
#[test]
fn an_open_line_identity_of_three_and_five_gamma_matrices() -> Result<()> {
    test_initialise()?;
    let (_, vocabulary, _) = vocabulary()?;
    let n = |s: &str| s.replace("NS", "spenso::{spenso::representation,spenso::self_dual}::");
    let d = |k: u32| format!("spenso::{{spenso::dummy-index}}::d_{k}");
    let hedge = |e: u32| format!("gammalooprs::{{spenso::index}}::hedge({e},1)");
    // the line from hedge(4,1) to the projector: one matrix per vector dummy in `vectors`, spinor dummies from 31 on
    let line = |vectors: &[u32]| {
        let mut from = hedge(4);
        let mut word = Vec::new();
        for (k, m) in vectors.iter().enumerate() {
            let to = d(31 + u32::try_from(k).expect("a short line"));
            word.push(format!(
                "spenso::{{linear,spenso::tensor}}::gamma(NSbis(4,{from}),NSbis(4,{to}),NSmink(4,{}))",
                d(*m)
            ));
            from = to;
        }
        word.push(format!(
            "spenso::{{spenso::tensor}}::projp(NSbis(4,{from}),NSbis(4,{}))",
            hedge(6)
        ));
        word.join("*")
    };
    // coefficient * eps(slots) * line * PiBar(the vector leg, the dummy that carries it)
    let term = |c: &str, eps: [u32; 4], vectors: &[u32], open: u32| {
        let slots = eps.map(|k| format!("NSmink(4,{})", d(k))).join(",");
        n(&format!(
            "({c})*gammalooprs::{{antisymmetric,spenso::tensor}}::levi_civita({slots})*{}*spenso::{{spenso::tensor}}::PiBar(NSmink(gammalooprs::{{}}::dim,{}),NSmink(4,{}))",
            line(vectors),
            hedge(5),
            d(open)
        ))
    };
    let group = |c3: &str| {
        [
            term("3/5", [21, 23, 24, 25], &[21, 22, 23, 24, 25], 22),
            term("-1/5", [21, 22, 23, 25], &[21, 22, 23, 24, 25], 24),
            term(c3, [21, 22, 23, 24], &[21, 22, 23], 24),
        ]
        .join("+")
    };
    let parse = |s: String| symbolica::try_parse!(&s).map_err(|e| eyre::eyre!("{e}"));
    let zero = parse(group("-8/5"))?;
    assert!(is_exactly_zero(&vocabulary, &zero)?, "{zero}");
    let mutated = parse(group("-7/5"))?;
    assert!(!is_exactly_zero(&vocabulary, &mutated)?);
    Ok(())
}

/// The direct method's projected constant `(0, 0)`: NOTHING is removed there on
/// the exact reduction alone. A flagged group that the reduction finds zero and
/// a planted non-zero one are both RETAINED in the constant (whose locality
/// flag stays) and named with the reader's outcome (`zero`, `not_zero`); the
/// same zero group in a pole key is removed as before. Before the fix the
/// constant's zero group was erased.
#[test]
fn the_direct_constant_retains_every_flagged_group() -> Result<()> {
    test_initialise()?;
    // the direct method takes no symbols override: the toy model, which declares its regularization
    // block
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(crate::uv::lorentz::BmhvDirectSettings {
            direct_option: crate::uv::lorentz::DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        ..Default::default()
    };
    let lorentz = LorentzCtx::new(&settings, &toy_model()?)?;
    let x = eps_three_gammas_coefficient();
    let zero = &eps_word() - z(x) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(GS.m_uv_vacuum).pow(Atom::num(-2))
    );
    let mu_log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(symbol!("uv_exact_zero::mu2"))
    );
    let local =
        Atom::var(symbol!("uv_exact_zero::g")) * gamma(bar("mu"), "s1", "t") * projp("t", "s4");
    let non_zero = &mu_log * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let constant = &local + &log * &zero + &non_zero;
    let keys = LaurentKeys::from([((0, 1), &log * &zero), ((0, 0), constant.clone())]);
    let (cleaned, report) = remove_zero_remainders(&lorentz, &keys, None);
    assert!(!cleaned.contains_key(&(0, 1)), "the pole's zero group is removed");
    assert_eq!(report.removed, BTreeMap::from([((0, 1), 2)]));
    assert!(
        ((&cleaned[&(0, 0)] - &constant).expand()).is_zero(),
        "every group of the constant is retained"
    );
    assert!(!ForestChecks::of_keys_in(&cleaned, true, None).is_clean(), "the constant keeps its flag");
    let mut outcomes: Vec<&str> = report.retained.iter().map(|group| group.reader_outcome.as_str()).collect();
    outcomes.sort();
    assert_eq!(outcomes, ["not_zero", "zero"]);
    assert!(report.retained.iter().all(|group| group.key == (0, 0) && !group.terms.is_empty()));
    assert_eq!(crate::uv::exact_zero::constant_status(&report.retained), "unresolved");
    assert_eq!(crate::uv::exact_zero::constant_status(&[]), "no_flagged_group");
    Ok(())
}

/// The support-level checks of a coloured element in BOTH mass states, one
/// function: (i) a defect that the mass identification hides, `(mUVexp^2 -
/// mUV^2) log(mu^2) W` in the constant (`W` a non-zero Dirac word), is clean
/// after the identification but flagged before it, and the pre-identification
/// report RETAINS its group, named by its mass state, its terms and the
/// reader's outcome; (ii) a clean open fermion pole, `log(mUV^-2) Z` with `Z`
/// an exactly zero Dirac word, is removed in both states, so the state before
/// the identification raises no false flag; the auxiliary masses alone (the IR
/// rearrangement's monomials) are no flag before the identification. Before the
/// fix the pre-identification state had Boolean flags only: (i) had no retained
/// group and (ii) left the logarithm flag set before the identification.
#[test]
fn a_coloured_element_is_checked_in_both_mass_states() -> Result<()> {
    use crate::uv::evaluation::DirectElementChecks;
    test_initialise()?;
    // the direct method takes no symbols override: the toy model, which declares its regularization
    // block
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(crate::uv::lorentz::BmhvDirectSettings {
            direct_option: crate::uv::lorentz::DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        ..Default::default()
    };
    let lorentz = LorentzCtx::new(&settings, &toy_model()?)?;
    let x = eps_three_gammas_coefficient();
    let zero = &eps_word() - z(x) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(GS.m_uv_vacuum).pow(Atom::num(-2))
    );
    let mu_log = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(symbol!("uv_exact_zero::mu2"))
    );
    let word = gamma(bar("mu"), "s1", "t") * gamma5("t", "s4");
    let local = Atom::var(symbol!("uv_exact_zero::g")) * gamma(bar("mu"), "s1", "t") * projp("t", "s4");
    let (m_exp, m_vac) = (Atom::var(GS.m_uv_expansion), Atom::var(GS.m_uv_vacuum));
    let hidden = (m_exp.pow(Atom::num(2)) - m_vac.pow(Atom::num(2))) * &mu_log * &word;
    // the IR rearrangement's monomials: present before the identification, gone after it
    let rearranged = (m_exp.pow(Atom::num(2)) - m_vac.pow(Atom::num(2))) * &local;
    let before = LaurentKeys::from([
        ((0, 1), &log * &zero),
        ((0, 0), &local + &rearranged + &hidden),
    ]);
    let identify = |value: &Atom| value.replace(GS.m_uv_expansion).with(Atom::var(GS.m_uv_vacuum)).expand();
    let after: LaurentKeys = before.iter().map(|(key, value)| (*key, identify(value))).collect();
    assert!(identify(&hidden).is_zero(), "the defect vanishes on the identification");
    let checks = DirectElementChecks::of_element(&lorentz, vec![1], &after, &before, one_loop_ghost_one());
    // (ii) the zero pole group is removed in both states: no false flag before the identification
    assert_eq!(checks.exact_zero.removed, BTreeMap::from([((0, 1), 2)]));
    assert_eq!(checks.exact_zero_before_mass_identification.removed, BTreeMap::from([((0, 1), 2)]));
    assert!(checks.checks.is_clean(), "after the identification the element is clean: {:?}", checks.checks);
    // (i) the hidden defect: flagged before the identification, its group retained and named there
    assert!(checks.checks_before_mass_identification.logarithm);
    assert!(!checks.checks_before_mass_identification.auxiliary_mass, "the masses are no flag before");
    let before_groups = &checks.exact_zero_before_mass_identification.retained;
    assert_eq!(before_groups.len(), 1, "{before_groups:?}");
    let group = &before_groups[0];
    assert_eq!(group.key, (0, 0));
    assert_eq!(group.mass_state, MassState::BeforeIdentification);
    assert!(group.factor.contains("mu2") && !group.terms.is_empty() && !group.reader_outcome.is_empty());
    assert!(checks.retained().iter().any(|group| group.mass_state == MassState::BeforeIdentification));
    assert!(!checks.is_clean());
    // the same element without the defect: clean in both states (the rearranged mass is no flag before)
    let before = LaurentKeys::from([((0, 1), &log * &zero), ((0, 0), &local + &rearranged)]);
    let after: LaurentKeys = before.iter().map(|(key, value)| (*key, identify(value))).collect();
    let clean = DirectElementChecks::of_element(&lorentz, vec![1], &after, &before, one_loop_ghost_one());
    assert!(clean.checks_before_mass_identification.is_clean(), "{clean:?}");
    assert!(clean.exact_zero_before_mass_identification.retained.is_empty());
    Ok(())
}

// ---------------------------------------------------------------------- the admission in the grouping

/// A one-loop ghost-one direct context: admits nothing (the tests above).
fn one_loop_ghost_one() -> AdmissionContext {
    AdmissionContext::stated(Scheme::Direct, 1, Ghost::One)
}

/// A direct context of option `option` on the toy model (which declares its regularization block).
fn direct_lorentz(option: crate::uv::lorentz::DirectOption) -> Result<LorentzCtx> {
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(crate::uv::lorentz::BmhvDirectSettings {
            direct_option: option,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        ..Default::default()
    };
    Ok(LorentzCtx::new(&settings, &toy_model()?)?)
}

fn zeta3() -> Atom {
    symbolica::transcendental::zeta().call(3)
}

/// The local spinor words `X`, `Y`, `Z` of the planted keys (controlled non-zero).
fn local_word(coupling: &str) -> Atom {
    Atom::var(symbol!(&format!("uv_exact_zero::{coupling}"))) * gamma(bar("mu"), "s1", "t") * projp("t", "s4")
}

/// The exactly zero word of [`zero_groups_of_non_local_terms_are_removed`].
fn zero_word() -> Atom {
    &eps_word() - z(eps_three_gammas_coefficient()) * gamma(bar("mu"), "s1", "t") * gamma5("t", "s4")
}

fn log_muv() -> Atom {
    function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(GS.m_uv_vacuum).pow(Atom::num(-2))
    )
}

const STATES: [MassState; 2] = [MassState::Identified, MassState::BeforeIdentification];
const OPTIONS: [crate::uv::lorentz::DirectOption; 2] =
    [crate::uv::lorentz::DirectOption::A, crate::uv::lorentz::DirectOption::C];

/// the probe reads each factor AT the key of the term. At the direct ghost-one three-loop `(0, 0)` an admitted
/// `zeta(3)` is no group factor; at `(0, 1)` it is one. The old synthetic `(0, 1)` probe would give
/// `Some(zeta(3))` at `(0, 0)`.
#[test]
fn e9_the_probe_reads_the_actual_key() {
    let ctx = Some(AdmissionContext::stated(Scheme::Direct, 3, Ghost::One));
    let x = local_word("g");
    let log_x = function!(
        symbolica::atom::Symbol::LOG,
        Atom::var(symbol!("uv_exact_zero::x"))
    );
    let state = MassState::Identified;
    let term = &zeta3() * &x;
    assert_eq!(non_local_factor(term.as_view(), state, ctx, (0, 0)), None);
    assert_eq!(non_local_factor(term.as_view(), state, ctx, (0, 1)), Some(zeta3()));
    let with_log = &zeta3() * &log_x * &x;
    assert_eq!(non_local_factor(with_log.as_view(), state, ctx, (0, 0)), Some(log_x.clone()));
    assert_eq!(
        non_local_factor(with_log.as_view(), state, ctx, (0, 1)),
        Some(&zeta3() * &log_x)
    );
    // without a context nothing is admitted: the old verdict at every key
    assert_eq!(non_local_factor(term.as_view(), state, None, (0, 0)), Some(zeta3()));
}

/// the planted direct ghost-one three-loop keys `{(0,0): a zeta(3) X + log(mUV^-2) Y, (0,1): b zeta(3) Z}`, under
/// A and C, in both mass states. At `(0, 0)` the `zeta(3)` term forms NO group, the `log` group is retained and
/// the constant is `unresolved` because of the log; at `(0, 1)` the group `zeta(3)` is tested, not zero, kept, and
/// the flag stays (the planted wrong pole is caught).
#[test]
fn planted_ghost_one_keys() -> Result<()> {
    test_initialise()?;
    let ctx = Some(AdmissionContext::stated(Scheme::Direct, 3, Ghost::One));
    let a_term = Atom::num(3) * zeta3() * local_word("gx");
    let log_term = &log_muv() * local_word("gy");
    let pole = Atom::num(5) * zeta3() * local_word("gz");
    let keys = LaurentKeys::from([((0, 0), &a_term + &log_term), ((0, 1), pole.clone())]);
    for option in OPTIONS {
        let lorentz = direct_lorentz(option)?;
        for state in STATES {
            let (cleaned, report) = remove_zero_remainders_at(&lorentz, &keys, state, ctx);
            let at = format!("{option:?}, {}", state.as_str());
            // a zero group of zeta(3)
            let retained: Vec<_> = report.retained.iter().filter(|g| g.key == (0, 0)).collect();
            assert_eq!(retained.len(), 1, "{at}: {retained:?}");
            assert_eq!(retained[0].factor, log_muv().to_canonical_string(), "{at}");
            assert_eq!(retained[0].mass_state, state, "{at}");
            assert!(!retained[0].factor.contains("zeta"), "{at}: the zeta term forms no group");
            assert_eq!(constant_status(&report.retained), "unresolved", "{at}");
            assert!(
                ((&cleaned[&(0, 0)] - &a_term - &log_term).expand()).is_zero(),
                "{at}: nothing removed at the constant"
            );
            // a group that is not zero
            assert!(!report.removed.contains_key(&(0, 1)), "{at}");
            assert!(!report.refused.contains_key(&(0, 1)), "{at}: the reader decides the group");
            assert!(((&cleaned[&(0, 1)] - &pole).expand()).is_zero(), "{at}: kept");
            let checks = state.checks(&cleaned, true, ctx);
            assert!(checks.master_constant, "{at}: the planted pole is caught");
            assert!(checks.logarithm, "{at}: the retained log");
            // the zeta(3) rules are those of the identified state; only the masses differ
            assert_eq!(checks.auxiliary_mass, state == MassState::Identified, "{at}");
            let only_constant = LaurentKeys::from([((0, 0), a_term.clone())]);
            assert!(state.checks(&only_constant, true, ctx).is_clean(), "{at}");
        }
    }
    // before the identification an expansion-mass monomial beside the admitted zeta(3) raises no flag
    let lorentz = direct_lorentz(crate::uv::lorentz::DirectOption::A)?;
    let rearranged = Atom::var(GS.m_uv_expansion).pow(Atom::num(2)) * local_word("gr");
    let before = LaurentKeys::from([((0, 0), &a_term + &rearranged)]);
    let (_, report) = remove_zero_remainders_at(&lorentz, &before, MassState::BeforeIdentification, ctx);
    assert!(report.retained.is_empty(), "{:?}", report.retained);
    assert!(MassState::BeforeIdentification.checks(&before, true, ctx).is_clean());
    Ok(())
}

/// a zero group `zeta(3)` at the direct ghost-one `(0, 1)` is removed and the flag cleared; the display keys,
/// read with the SAME context, lose the same terms.
#[test]
fn a_zero_zeta_group_is_removed_with_its_display() -> Result<()> {
    test_initialise()?;
    let ctx = Some(AdmissionContext::stated(Scheme::Direct, 3, Ghost::One));
    let local = local_word("g");
    let keys = LaurentKeys::from([((0, 1), &zeta3() * &zero_word() + &local)]);
    for option in OPTIONS {
        let lorentz = direct_lorentz(option)?;
        for state in STATES {
            let at = format!("{option:?}, {}", state.as_str());
            let (cleaned, report) = remove_zero_remainders_at(&lorentz, &keys, state, ctx);
            assert_eq!(report.removed.get(&(0, 1)), Some(&2), "{at}: {report:?}");
            assert_eq!(
                report.removed_groups[&(0, 1)],
                std::collections::BTreeSet::from([zeta3().to_canonical_string()]),
                "{at}"
            );
            assert!(state.checks(&cleaned, true, ctx).is_clean(), "{at}: {cleaned:?}");
            let shown = without_removed_groups_at(&keys, &report.removed_groups, state, ctx);
            assert!(((&shown[&(0, 1)] - &local).expand()).is_zero(), "{at}: {shown:?}");
        }
    }
    Ok(())
}

/// at the direct ghost-one three-loop `(0, 0)`, `a zeta(3) X` alone forms no group (no retained group,
/// `no_flagged_group`); `zeta(3)^2 X` is a retained group of factor `zeta(3)^2`.
#[test]
fn the_constant_alone_and_squared() -> Result<()> {
    test_initialise()?;
    let ctx = Some(AdmissionContext::stated(Scheme::Direct, 3, Ghost::One));
    let linear = LaurentKeys::from([((0, 0), Atom::num(3) * zeta3() * local_word("g"))]);
    let square = zeta3().pow(Atom::num(2));
    let squared = LaurentKeys::from([((0, 0), &square * local_word("g"))]);
    for option in OPTIONS {
        let lorentz = direct_lorentz(option)?;
        for state in STATES {
            let at = format!("{option:?}, {}", state.as_str());
            let (cleaned, report) = remove_zero_remainders_at(&lorentz, &linear, state, ctx);
            assert!(report.retained.is_empty(), "{at}: {:?}", report.retained);
            assert_eq!(constant_status(&report.retained), "no_flagged_group", "{at}");
            assert_eq!(cleaned, linear, "{at}");
            let (_, report) = remove_zero_remainders_at(&lorentz, &squared, state, ctx);
            assert_eq!(report.retained.len(), 1, "{at}");
            assert_eq!(report.retained[0].factor, square.to_canonical_string(), "{at}");
            assert_eq!(constant_status(&report.retained), "unresolved", "{at}");
        }
    }
    Ok(())
}

/// ghost zero, three loops: `zeta(3) Z` is admitted at `(0, 1)` (not read for a group) and is the group
/// `zeta(3)` at `(0, 2)`.
#[test]
fn ghost_zero_keys() -> Result<()> {
    test_initialise()?;
    let ctx = Some(AdmissionContext::stated(Scheme::Direct, 3, Ghost::Zero));
    let value = &zeta3() * local_word("g");
    for option in OPTIONS {
        let lorentz = direct_lorentz(option)?;
        for state in STATES {
            let at = format!("{option:?}, {}", state.as_str());
            let simple = LaurentKeys::from([((0, 1), value.clone())]);
            let (cleaned, report) = remove_zero_remainders_at(&lorentz, &simple, state, ctx);
            assert_eq!(report.groups_tested, 0, "{at}");
            assert_eq!(cleaned, simple, "{at}");
            assert!(state.checks(&cleaned, true, ctx).is_clean(), "{at}");
            assert_eq!(non_local_factor(value.as_view(), state, ctx, (0, 2)), Some(zeta3()), "{at}");
            let double = LaurentKeys::from([((0, 2), value.clone())]);
            let (cleaned, report) = remove_zero_remainders_at(&lorentz, &double, state, ctx);
            assert_eq!(report.groups_tested, 1, "{at}");
            assert!(state.checks(&cleaned, true, ctx).master_constant, "{at}");
        }
    }
    Ok(())
}

// ----------------------------------------------------------------------- the projection path's negative control

/// The two keys of every case of the negative control.
const PN1_KEYS: [(u32, u32); 2] = [(0, 0), (0, 1)];

/// One case of the negative control: the keys `(0, 0)` and `(0, 1)` of a direct ghost-one three-loop coloured element
/// under option A, each `P c + H`. `P` is physical: the barred true external momentum `pbar(0, mu)` on the open
/// external index `mu` (which `P_ext` keeps) times a local word. `H` is hatted: the hatted true external momentum
/// `phat(0, mu)` times a local word with a rational coefficient (which `P_ext` drops). Before the identification each
/// key also holds the IR rearrangement's monomial `R = (mUVexp^2 - mUVvac^2) r X`. In the engine's order
/// (evaluation.rs): the identification `mUVexp -> mUV` (which removes `R`), then `P_ext` on the keys of both mass
/// states (`LorentzCtx::projector_of` + `ExternalProjector::project_keys`), then `DirectElementChecks::of_element` on
/// the projected keys.
struct Pn1Case {
    /// `P c`: the projected key expected after the identification (`P c + R` before it).
    physical: Atom,
    /// `R`: the IR rearrangement's monomial (before the identification only).
    rearranged: Atom,
    /// The keys after `P_ext` and the number of terms it dropped: after the identification, then before it (the
    /// order of [`STATES`]).
    projected: [(LaurentKeys, usize); 2],
    /// The element's checks on the projected keys.
    checks: crate::uv::evaluation::DirectElementChecks,
}

/// The case of the coefficient `c` (each test builds its own keys: one constant cannot mask another).
fn pn1_case(c: &Atom) -> Result<Pn1Case> {
    test_initialise()?;
    let lorentz = direct_lorentz(crate::uv::lorentz::DirectOption::A)?;
    // one true external edge (0) and its half-edge (0)
    let projector = lorentz
        .projector_of(std::collections::BTreeSet::from([0]), std::collections::BTreeSet::from([0]))
        .expect("SETUP: the BMHV scheme has a projector");
    let mu = Minkowski {}.new_rep(GS.dim).to_symbolic([function!(GS.hedgeaind, 0, 1)]);
    let pbar = function!(pbar_symbol(), 0, &mu);
    let phat = function!(crate::uv::blocks::phat_symbol(), 0, &mu);
    let physical = Atom::num((3, 7)) * &pbar * local_word("gp") * c;
    let hatted = Atom::num((2, 5)) * &phat * local_word("gh");
    let (m_exp, m_vac) = (Atom::var(GS.m_uv_expansion), Atom::var(GS.m_uv_vacuum));
    let rearranged = (m_exp.pow(Atom::num(2)) - m_vac.pow(Atom::num(2))) * Atom::num((5, 11)) * local_word("gr");
    let before: LaurentKeys = PN1_KEYS.iter().map(|key| (*key, &physical + &hatted + &rearranged)).collect();
    let identify = |value: &Atom| value.replace(GS.m_uv_expansion).with(Atom::var(GS.m_uv_vacuum)).expand();
    let after: LaurentKeys = before.iter().map(|(key, value)| (*key, identify(value))).collect();
    let (after_projected, dropped_after) = projector.project_keys(&after)?;
    let (before_projected, dropped_before) = projector.project_keys(&before)?;
    let checks = crate::uv::evaluation::DirectElementChecks::of_element(
        &lorentz,
        vec![1],
        &after_projected,
        &before_projected,
        AdmissionContext::stated(Scheme::Direct, 3, Ghost::One),
    );
    Ok(Pn1Case {
        physical,
        rearranged,
        projected: [(after_projected, dropped_after), (before_projected, dropped_before)],
        checks,
    })
}

/// The checks of one case, for BOTH mass states and BOTH keys.
fn pn1_assert_projection(case: &Pn1Case, flagged: bool) {
    for (state, (keys, dropped)) in STATES.iter().zip(&case.projected) {
        let identified = *state == MassState::Identified;
        let expected = if identified { case.physical.clone() } else { &case.physical + &case.rearranged };
        let removed = if identified {
            &case.checks.exact_zero.removed
        } else {
            &case.checks.exact_zero_before_mass_identification.removed
        };
        // (a) removal: one hatted term dropped per key
        assert_eq!(*dropped, PN1_KEYS.len(), "{}: one hatted term dropped per key", state.as_str());
        for key in PN1_KEYS {
            let at = format!("{}, {key:?}", state.as_str());
            let value = keys.get(&key).unwrap_or_else(|| panic!("{at}: the key is kept"));
            // (a) removal: the projected key is exactly the physical one, H gone (an exact Atom equality)
            assert!((value - &expected).expand().is_zero(), "{at}: P_ext keeps exactly the physical term: {value}");
            assert!(!value.contains_symbol(crate::uv::blocks::phat_symbol()), "{at}: the hatted term is gone");
            // (b) retention: non-zero, the physical external object kept
            assert!(!value.is_zero() && value.contains_symbol(pbar_symbol()), "{at}: {value}");
            // (e) not removed by the exact-zero step
            if flagged {
                assert!(!removed.contains_key(&key), "{at}: the key is not removed: {removed:?}");
            }
        }
    }
}

/// The two flags of a forbidden master constant `name`: flagged in both mass states, its evidence at both keys.
fn pn1_assert_flagged(case: &Pn1Case, name: &str) {
    let checks = &case.checks;
    // (c) flags
    assert!(checks.checks.master_constant, "{:?}", checks.checks);
    let before = &checks.checks_before_mass_identification;
    assert!(before.master_constant, "{before:?}");
    // (d) evidence
    let evidence: crate::uv::admission::MasterConstantsFound =
        PN1_KEYS.iter().map(|(r, k)| (format!("{r},{k}"), vec![name.to_owned()])).collect();
    assert_eq!(checks.master_constants_found, evidence);
    assert_eq!(checks.master_constants_found_before_mass_identification, evidence);
}

/// `c = 2/9 zeta(5)` survives `P_ext` at both keys and is flagged in both mass states.
#[test]
fn pn1_zeta5_survives_p_ext_and_is_flagged_in_both_mass_states() -> Result<()> {
    // under ANY KEY_ADMISSIONS table: zeta(5) is undeclared, so no row admits it at any key
    let case = pn1_case(&(Atom::num((2, 9)) * symbolica::transcendental::zeta().call(5)))?;
    pn1_assert_projection(&case, true);
    pn1_assert_flagged(&case, "zeta(5)");
    Ok(())
}

/// `c = 4/11 zeta(3)^2` survives `P_ext` at both keys and is flagged in both mass states.
#[test]
fn pn1_zeta3_squared_survives_p_ext_and_is_flagged_in_both_mass_states() -> Result<()> {
    // under ANY KEY_ADMISSIONS table: zeta(3)^2 has degree 2, and a constant is admitted linearly only
    let case = pn1_case(&(Atom::num((4, 11)) * zeta3().pow(Atom::num(2))))?;
    pn1_assert_projection(&case, true);
    pn1_assert_flagged(&case, "zeta(3)");
    Ok(())
}

/// the control: `c = 7/13` survives `P_ext` at both keys and is clean in both mass states.
#[test]
fn pn1_rational_control_survives_p_ext_and_is_clean_in_both_mass_states() -> Result<()> {
    // under ANY KEY_ADMISSIONS table: the keys hold no master constant at all
    let case = pn1_case(&Atom::num((7, 13)))?;
    pn1_assert_projection(&case, false);
    let checks = &case.checks;
    // (c) flags: both states clean, none of the four raised
    for (state, c) in [("identified", &checks.checks), ("before", &checks.checks_before_mass_identification)] {
        assert!(c.is_clean(), "{state}: {c:?}");
        assert!(!c.master_constant && !c.logarithm && !c.float && !c.auxiliary_mass, "{state}: {c:?}");
    }
    // (d) evidence: none in either state
    assert!(checks.master_constants_found.is_empty(), "{:?}", checks.master_constants_found);
    assert!(
        checks.master_constants_found_before_mass_identification.is_empty(),
        "{:?}",
        checks.master_constants_found_before_mass_identification
    );
    Ok(())
}

// ------------------------------------------------------------------ the finite key (0, 0) asserted directly

/// The exact-zero report of the mass state `state` on a case of the negative control: the identified keys' report,
/// or the report on the keys before the identification.
fn pn1b_report(case: &Pn1Case, state: MassState) -> &crate::uv::exact_zero::ExactZeroReport {
    match state {
        MassState::Identified => &case.checks.exact_zero,
        MassState::BeforeIdentification => &case.checks.exact_zero_before_mass_identification,
    }
}

/// The checks (f1) to (f5) of the forbidden factor `factor`, in BOTH mass states: the engine's own flagged-group
/// grouping retains exactly one group at the finite key `(0, 0)`, of that state and of factor `factor`, and none
/// at another key.
fn pn1b_assert_retained_at_the_finite_key(case: &Pn1Case, factor: &Atom) {
    let expected = factor.to_canonical_string();
    for state in STATES {
        let report = pn1b_report(case, state);
        let at = state.as_str();
        // (f1) exactly one retained group at (0, 0), labelled with this state
        let finite: Vec<_> = report.retained.iter().filter(|group| group.key == (0, 0)).collect();
        assert_eq!(finite.len(), 1, "{at}: {:?}", report.retained);
        assert_eq!(finite[0].mass_state, state, "{at}");
        // (f2) its factor is the forbidden factor itself: equal canonical strings
        assert_eq!(finite[0].factor, expected, "{at}");
        // (f3) no retained group at a key other than (0, 0)
        assert!(report.retained.iter().all(|group| group.key == (0, 0)), "{at}: {:?}", report.retained);
        // (f4) one flagged group at each of the two keys
        assert_eq!(report.groups_tested, 2, "{at}");
        // (f5), this state's groups alone
        assert_eq!(crate::uv::exact_zero::constant_status(&report.retained), "unresolved", "{at}");
    }
    // (f5)
    assert_eq!(crate::uv::exact_zero::constant_status(&case.checks.retained()), "unresolved");
}

/// `c = 2/9 zeta(5)`: the finite key `(0, 0)` retains the group of factor `zeta(5)` in both mass states.
// under ANY KEY_ADMISSIONS table: zeta(5) is undeclared, so no row admits it and its group is flagged at both keys
#[test]
fn pn1b_zeta5_is_retained_at_the_finite_key_in_both_mass_states() -> Result<()> {
    let zeta5 = symbolica::transcendental::zeta().call(5);
    let case = pn1_case(&(Atom::num((2, 9)) * &zeta5))?;
    pn1b_assert_retained_at_the_finite_key(&case, &zeta5);
    Ok(())
}

/// `c = 4/11 zeta(3)^2`: the finite key `(0, 0)` retains the group of factor `zeta(3)^2` in both mass
/// states.
// under ANY KEY_ADMISSIONS table: zeta(3)^2 has degree 2 and a constant is admitted linearly only: flagged at both keys
#[test]
fn pn1b_zeta3_squared_is_retained_at_the_finite_key_in_both_mass_states() -> Result<()> {
    let square = zeta3().pow(Atom::num(2));
    let case = pn1_case(&(Atom::num((4, 11)) * &square))?;
    pn1b_assert_retained_at_the_finite_key(&case, &square);
    Ok(())
}

/// The control: `c = 7/13`: nothing is retained and no group is tested, in both mass states.
// under ANY KEY_ADMISSIONS table: the keys hold no master constant, and a table only admits constants, never flags one
#[test]
fn pn1b_rational_control_retains_nothing_at_the_finite_key() -> Result<()> {
    let case = pn1_case(&Atom::num((7, 13)))?;
    for state in STATES {
        let report = pn1b_report(&case, state);
        let at = state.as_str();
        assert!(report.retained.is_empty(), "{at}: {:?}", report.retained);
        assert_eq!(report.groups_tested, 0, "{at}");
        assert_eq!(crate::uv::exact_zero::constant_status(&report.retained), "no_flagged_group", "{at}");
    }
    assert_eq!(crate::uv::exact_zero::constant_status(&case.checks.retained()), "no_flagged_group");
    Ok(())
}
