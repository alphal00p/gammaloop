//! The colour step of the key writer (`bmhv_blocks/2`): the numeric group
//! invariants, the general projection and its bases.

use eyre::Result;
use idenso::color::CS;
use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function, symbol,
};

use super::{
    ColourBasis, ColourError, ColourGroup, colour_basis_of, colour_basis_table, colour_in_basis,
    numeric_group_invariants, spanning_invariants, split_slots, written_invariant,
};
use crate::initialisation::test_initialise;

fn su(n: u32) -> ColourGroup {
    ColourGroup::su(n).expect("SU(N), N >= 3")
}

fn coad(n: u32, label: &str) -> Atom {
    function!(
        symbol!("spenso::coad"),
        Atom::num(i64::from(n * n - 1)),
        Atom::var(symbol!(&format!("gammalooprs::{label}")))
    )
}

fn cof(n: u32) -> Atom {
    function!(symbol!("spenso::cof"), Atom::num(i64::from(n)))
}

fn adjoint(n: u32) -> Atom {
    function!(symbol!("spenso::coad"), Atom::num(i64::from(n * n - 1)))
}

fn metric(a: &Atom, b: &Atom) -> Atom {
    function!(spenso::network::library::symbolic::ETS.metric, a, b)
}

/// The open slots of `adjoint` adjoint labels `a0, a1, ...` (and `pairs`
/// fundamental `i_k` / antifundamental `j_k` pairs), in label order, as the
/// key writer reads them.
fn open_slots(adjoint: usize, pairs: usize, n: u32) -> Vec<(String, Atom, Atom, bool)> {
    let label = |name: String| Atom::var(symbol!(&format!("gammalooprs::{name}")));
    let mut open = Vec::new();
    for k in 0..adjoint {
        open.push((
            "spenso::coad".to_owned(),
            Atom::num(i64::from(n * n - 1)),
            label(format!("a{k}")),
            false,
        ));
    }
    for k in 0..pairs {
        open.push((
            "spenso::cof".to_owned(),
            Atom::num(i64::from(n)),
            label(format!("i{k}")),
            false,
        ));
        open.push((
            "spenso::cof".to_owned(),
            Atom::num(i64::from(n)),
            label(format!("j{k}")),
            true,
        ));
    }
    open.sort_by_cached_key(|s| s.2.to_canonical_string());
    open
}

/// A closed colour network as a number of SU(`n`).
fn number(closed: &Atom, n: u32) -> Result<Atom> {
    let algebra = idenso::tensor::AlgebraSettings {
        color: Some(idenso::color::ColorSimplifySettings::default()),
        ..Default::default()
    };
    let reduced = crate::uv::approx::integrated::simplify(&closed.expand(), &algebra)?;
    let reduced = numeric_group_invariants(&reduced, su(n)).map_err(|e| eyre::eyre!(e))?;
    assert!(
        matches!(reduced.as_view(), AtomView::Num(_)),
        "a bracket is not a number: {reduced}"
    );
    Ok(reduced)
}

/// `X - P(X)` is orthogonal to EVERY element of the spanning set (not only
/// the selected ones): the projection is exact.
fn assert_projection_exact(colour: &Atom, adjoint: usize, pairs: usize, n: u32) -> Result<Atom> {
    let (projected, uncovered) = colour_in_basis(colour, su(n))?;
    assert!(uncovered.is_empty(), "uncovered {uncovered:?}");
    assert!(!projected.is_zero() || colour.is_zero());
    let open = open_slots(adjoint, pairs, n);
    let (adj, fund, anti) = split_slots(&open);
    let residual = colour - &projected;
    for pieces in spanning_invariants(adjoint, pairs) {
        let (_, conjugate) =
            written_invariant(&pieces, &adj, &fund, &anti, &Atom::num(i64::from(n)));
        let bracket = number(&(&conjugate * &residual).expand(), n)?;
        assert!(
            bracket.is_zero(),
            "<{pieces:?}*, X - P(X)> = {bracket} for X = {colour}"
        );
    }
    Ok(projected)
}

/// Two colour factors equal only through a Casimir relation
/// (`C_A - 2 C_F = 1/N`) have the same text after the numeric step; the
/// conventions (`T_F = 1/2`, `C_F`, `C_A`, `idx(2, coad) = N`, `Nc`) at
/// N = 3 and N = 4; a representation of another N and an invariant without
/// a number are refused by name.
#[test]
fn numeric_group_invariants_identify_casimir_relations() -> Result<()> {
    test_initialise()?;
    for n in [3u32, 4] {
        let g = metric(&coad(n, "a"), &coad(n, "b"));
        let c_f = CS.cas(Atom::num(2), cof(n));
        let c_a = CS.cas(Atom::num(2), adjoint(n));
        let relation = (c_a.clone() - Atom::num(2) * c_f.clone()) * &g;
        let direct = Atom::num(1) / Atom::num(i64::from(n)) * &g;
        let left = numeric_group_invariants(&relation, su(n)).map_err(|e| eyre::eyre!(e))?;
        let right = numeric_group_invariants(&direct, su(n)).map_err(|e| eyre::eyre!(e))?;
        assert_eq!(left.to_canonical_string(), right.to_canonical_string());
        let nn = i64::from(n);
        for (invariant, value) in [
            (CS.idx(Atom::num(2), cof(n)), Atom::num(1) / Atom::num(2)),
            (c_f, Atom::num(nn * nn - 1) / Atom::num(2 * nn)),
            (c_a, Atom::num(nn)),
            (CS.idx(Atom::num(2), adjoint(n)), Atom::num(nn)),
            (Atom::var(CS.nc), Atom::num(nn)),
        ] {
            assert_eq!(
                numeric_group_invariants(&invariant, su(n)).map_err(|e| eyre::eyre!(e))?,
                value,
                "{invariant} at N = {n}"
            );
        }
    }
    // cof(4) in an SU(3) key; cas of degree three (no number here)
    let foreign = CS.cas(Atom::num(2), cof(4));
    assert!(matches!(
        numeric_group_invariants(&foreign, su(3)),
        Err(ColourError::Invariant { .. })
    ));
    let cubic = CS.cas(Atom::num(3), cof(3));
    assert!(matches!(
        numeric_group_invariants(&cubic, su(3)),
        Err(ColourError::Invariant { .. })
    ));
    Ok(())
}

/// THE TABLE of the general projection for the largest signatures of the
/// divergent classes (four adjoint slots, five adjoint slots, two
/// adjoint slots with a fundamental pair) at N = 3, and four adjoint slots
/// at N = 4: the spanning set in its order, the selected elements and every
/// dropped element as a combination of the selected ones. Four adjoint
/// slots at N = 3: eight elements, `S3 = Tr(acbd) + Tr(adbc)` (index 5)
/// dropped by `S1 + S2 + S3 = (d_ab d_cd + d_ac d_bd + d_ad d_bc) / 4`.
#[test]
fn colour_basis_table_of_the_plan() -> Result<()> {
    test_initialise()?;
    let four = colour_basis_table(4, 0, 3)?;
    println!("{four}");
    assert!(four.contains("spanning 9, selected 8"), "{four}");
    assert!(
        four.contains("relation: [5] = (1/4)*[0] + (1/4)*[1] + (1/4)*[2] + (-1)*[3] + (-1)*[4]"),
        "{four}"
    );
    let pieces = spanning_invariants(4, 0);
    assert!(
        matches!(&pieces[5][..], [super::Piece::Cycle { cycle, antisymmetric: false }] if cycle == &vec![0, 2, 1, 3])
    );
    let four_su4 = colour_basis_table(4, 0, 4)?;
    println!("{four_su4}");
    assert!(four_su4.contains("spanning 9, selected 9"), "{four_su4}");
    let mixed = colour_basis_table(2, 1, 3)?;
    println!("{mixed}");
    assert!(mixed.contains("spanning 3, selected 3"), "{mixed}");
    Ok(())
}

/// Five open adjoint slots (`G G G G gh_G`): 44 invariants span them for
/// N >= 5, 32 are independent at N = 3.
#[test]
fn colour_basis_table_five_adjoint_slots() -> Result<()> {
    test_initialise()?;
    let five = colour_basis_table(5, 0, 3)?;
    println!("{five}");
    assert!(five.contains("spanning 44, selected 32"), "{five}");
    Ok(())
}

/// The general projection is exact: `X - P(X)` is orthogonal to every
/// element of the spanning set, for four adjoint slots (`f f`, the dropped
/// `S3`, a single trace), two adjoint slots and a fundamental pair
/// (`{T^a, T^b}`) and five adjoint slots (`f f f`); the dropped `S3`
/// projects onto `(dd + dd + dd) / 4 - S1 - S2`.
#[test]
fn general_projection_is_exact() -> Result<()> {
    test_initialise()?;
    let n = 3;
    let open = open_slots(4, 0, n);
    let (adj, fund, anti) = split_slots(&open);
    let e = coad(n, "e");
    let f = |x: &Atom, y: &Atom, z: &Atom| function!(CS.f, x, y, z);
    let ff = f(&adj[0], &adj[1], &e) * f(&adj[2], &adj[3], &e);
    let _ = assert_projection_exact(&ff, 4, 0, n)?;
    let pieces = spanning_invariants(4, 0);
    let nc = Atom::num(i64::from(n));
    let (s3, _) = written_invariant(&pieces[5], &adj, &fund, &anti, &nc);
    let projected = assert_projection_exact(&s3, 4, 0, n)?;
    let element = |k: usize| written_invariant(&pieces[k], &adj, &fund, &anti, &nc).0;
    let expected = (Atom::num(1) / Atom::num(4)) * (element(0) + element(1) + element(2))
        - element(3)
        - element(4);
    assert_eq!(projected, expected.expand());
    let (single, _) = written_invariant(
        &[super::Piece::Cycle {
            cycle: vec![0, 2, 1, 3],
            antisymmetric: false,
        }],
        &adj,
        &fund,
        &anti,
        &nc,
    );
    let _ = assert_projection_exact(&single, 4, 0, n)?;

    let open = open_slots(2, 1, n);
    let (adj2, fund2, anti2) = split_slots(&open);
    let t = |a: &Atom, i: &Atom, j: &Atom| function!(CS.t, a, i, j);
    let label = Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(77));
    let row = function!(symbol!("spenso::cof"), &nc, &label);
    let col = function!(
        spenso::structure::abstract_index::AIND_SYMBOLS.dind,
        function!(symbol!("spenso::cof"), &nc, &label)
    );
    let anticommutator = t(&adj2[0], &fund2[0].0, &col) * t(&adj2[1], &row, &anti2[0].0)
        + t(&adj2[1], &fund2[0].0, &col) * t(&adj2[0], &row, &anti2[0].0);
    let _ = assert_projection_exact(&anticommutator, 2, 1, n)?;

    let open = open_slots(5, 0, n);
    let (adj5, _, _) = split_slots(&open);
    let (e1, e2) = (coad(n, "e1"), coad(n, "e2"));
    let fff = f(&adj5[0], &adj5[1], &e1) * f(&e1, &adj5[2], &e2) * f(&e2, &adj5[3], &adj5[4]);
    let _ = assert_projection_exact(&fff, 5, 0, n)?;
    Ok(())
}

/// The orthogonal small bases keep their elements; the symmetric invariant
/// of three adjoint slots has the norm `<S, S> = (N^2 - 4)(N^2 - 1) / (4 N)`
/// (`10/3` at N = 3) with the conjugate's summed labels apart from the
/// element's.
#[test]
fn three_adjoint_symmetric_norm() -> Result<()> {
    test_initialise()?;
    let n = 3;
    let open = open_slots(3, 0, n);
    let never = |_: &Atom| -> Result<Option<Atom>> { unreachable!("orthogonal") };
    let Some(ColourBasis::Orthogonal(elements)) = colour_basis_of(&open, su(n), &never)? else {
        panic!("three adjoint slots: the orthogonal basis");
    };
    let (symmetric, conjugate) = &elements[1];
    assert_eq!(
        number(&(conjugate * symmetric), n)?,
        Atom::num(10) / Atom::num(3)
    );
    let (f, f_conjugate) = &elements[0];
    assert_eq!(number(&(f_conjugate * symmetric), n)?, Atom::Zero);
    assert_eq!(number(&(f_conjugate * f), n)?, Atom::num(24));
    Ok(())
}

/// More than five open adjoint slots are refused by name.
#[test]
fn six_adjoint_slots_are_refused() -> Result<()> {
    test_initialise()?;
    let open = open_slots(6, 0, 3);
    let never = |_: &Atom| -> Result<Option<Atom>> { unreachable!("refused first") };
    let error = colour_basis_of(&open, su(3), &never)
        .err()
        .expect("refused");
    assert!(error.to_string().contains("colour"), "{error}");
    assert!(ColourGroup::su(2).is_err());
    Ok(())
}

/// Element values hold edge momenta `Q(e)` (a subgraph's external momenta):
/// an embedding sharing its second slot with one is collapsed to
/// `qbar(e, mu)` / `qhat(e, mu)` as `P(i)` is to `pbar` / `phat`, so no
/// `PiBar * Q` product (whose summed label has no canonical name) is left.
#[test]
fn written_blocks_collapse_edge_momenta() -> Result<()> {
    use spenso::structure::representation::{BaseRepName, Minkowski};
    test_initialise()?;
    let mink = Minkowski::selfless_symbol();
    let dim = Atom::var(crate::utils::GS.dim);
    let mu = function!(mink, &dim, Atom::var(symbol!("gammalooprs::mu")));
    let x = Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(5));
    let inner = function!(mink, Atom::num(4), &x);
    let q = function!(crate::utils::GS.emr_mom, Atom::num(3), &inner);
    let p = function!(crate::utils::GS.external_mom, Atom::num(1), &inner);
    let bar = |v: &Atom| function!(idenso::dirac::BMHV.bar, &mu, &inner) * v;
    assert_eq!(
        super::written_blocks(&bar(&q)),
        function!(super::qbar_symbol(), Atom::num(3), &mu)
    );
    assert_eq!(
        super::written_blocks(&bar(&p)),
        function!(super::pbar_symbol(), Atom::num(1), &mu)
    );
    Ok(())
}

/// One name in the barred and in the hatted space is no contraction: no block is made of it, for an embedding and a
/// momentum and for the Levi-Civita tensor and a momentum, and no key is written with it. In one space the blocks are
/// made, also beside an open full index of that name, which stays. A slot in the full space is no partner of a barred or
/// a hatted one.
#[test]
fn a_name_in_the_barred_and_in_the_hatted_space_makes_no_block() -> Result<()> {
    use spenso::structure::representation::{BaseRepName, Minkowski};
    test_initialise()?;
    let gs = &crate::utils::GS;
    let lorentz = super::super::open_contractions_tests::direct()?;
    let hat = lorentz.hatted_dimension().expect("the scheme has one");
    let mink = Minkowski::selfless_symbol();
    let (four, full, hatted) = (Atom::num(4), Atom::var(gs.dim), Atom::var(hat));
    let x = function!(gs.hedgeaind, 7, 1);
    let mu = function!(mink, &full, function!(gs.hedgeaind, 1, 1));
    let slot = |d: &Atom| function!(mink, d, &x);
    let p = |d: &Atom| function!(gs.external_mom, Atom::num(1), slot(d));
    let embedding = |head: Symbol, d: &Atom| function!(head, &mu, slot(d));
    let tensor = |head: Symbol, first: Atom| {
        let other = |n: i64| function!(mink, &four, function!(gs.hedgeaind, n, 1));
        function!(head, first, other(2), other(3), other(4))
    };
    let bmhv = &idenso::dirac::BMHV;
    let levi_civita = super::levi_civita_symbol();
    let barred = function!(gs.external_mom, Atom::num(1), function!(mink, &four));
    // the momentum that comes first in the product
    let open = function!(gs.external_mom, Atom::num(0), slot(&full));
    for (value, block) in [
        (
            embedding(bmhv.bar, &four) * p(&four),
            function!(super::pbar_symbol(), Atom::num(1), &mu),
        ),
        (
            embedding(bmhv.bar, &four) * p(&four) * &open,
            function!(super::pbar_symbol(), Atom::num(1), &mu) * &open,
        ),
        (
            embedding(bmhv.hat, &hatted) * p(&hatted),
            function!(super::phat_symbol(), Atom::num(1), &mu),
        ),
        (
            tensor(levi_civita, slot(&four)) * p(&four),
            tensor(levi_civita, barred.clone()),
        ),
        (
            tensor(levi_civita, slot(&four)) * p(&four) * &open,
            tensor(levi_civita, barred) * &open,
        ),
    ] {
        assert_eq!(super::written_blocks(&value), block, "{value}");
    }
    for value in [
        embedding(bmhv.bar, &four) * p(&full),
        embedding(bmhv.hat, &hatted) * p(&full),
        tensor(levi_civita, slot(&four)) * p(&full),
    ] {
        assert_eq!(super::written_blocks(&value), value, "{value}");
    }
    let epsilon = *idenso::epsilon::EPSILON_SYMBOL;
    for (value, key) in [
        (
            embedding(bmhv.bar, &four) * p(&hatted),
            embedding(bmhv.bar, &four) * p(&hatted),
        ),
        (
            embedding(bmhv.hat, &hatted) * p(&four),
            embedding(bmhv.hat, &hatted) * p(&four),
        ),
        (
            tensor(levi_civita, slot(&four)) * p(&hatted),
            tensor(epsilon, slot(&four)) * p(&hatted),
        ),
    ] {
        assert_eq!(super::written_blocks(&value), value, "{value}");
        let keys = std::collections::BTreeMap::from([((0, 0), key.clone())]);
        let _watch = crate::uv::index_guards::Watch::start("G");
        let error = lorentz.canonical_keys(&keys).expect_err("one name in two spaces");
        let Some(crate::uv::LorentzError::IndexName { guard, .. }) = error.downcast_ref() else {
            panic!("{key}: {error}");
        };
        assert_eq!(*guard, "written_blocks", "{key}");
        let counts = crate::uv::index_guards::counts().two_spaces;
        for place in ["canonical", "written_blocks"] {
            assert!(counts[place].barred_and_hatted > 0, "{key}: {place}");
            assert_eq!(counts[place].full_and_part, 0, "{key}: {place}");
        }
    }
    Ok(())
}

/// The building-block split keeps BOTH halves (it fails when the
/// hatted half of `v^mu` is dropped): a vector with
/// an open full index is `pbar + phat`, a full scalar product of two compact
/// vectors is the barred plus the hatted product, a full metric between two
/// open indices is `PiBar + PiHat`.
#[test]
fn split_full_keeps_both_halves() -> Result<()> {
    use spenso::structure::representation::{BaseRepName, Minkowski};
    test_initialise()?;
    let mink = Minkowski::selfless_symbol();
    let gs = &crate::utils::GS;
    let dim = Atom::var(gs.dim);
    let hat = symbol!("gammalooprs::dh_test");
    let mu = function!(mink, &dim, Atom::var(symbol!("gammalooprs::mu")));
    let nu = function!(mink, &dim, Atom::var(symbol!("gammalooprs::nu")));
    let vector = function!(gs.external_mom, Atom::num(1), &mu);
    let written = super::written_blocks(&super::split_full(&vector, gs.dim, hat));
    assert_eq!(
        written,
        function!(super::pbar_symbol(), Atom::num(1), &mu)
            + function!(super::phat_symbol(), Atom::num(1), &mu)
    );
    let compact = |i: i64, d: Atom| function!(gs.external_mom, Atom::num(i), function!(mink, d));
    let dot = |a: Atom, b: Atom| function!(spenso::network::tags::SPENSO_TAG.dot, a, b);
    let product = dot(compact(1, dim.clone()), compact(2, dim.clone()));
    assert_eq!(
        super::split_full(&product, gs.dim, hat).expand(),
        (dot(compact(1, Atom::num(4)), compact(2, Atom::num(4)))
            + dot(compact(1, Atom::var(hat)), compact(2, Atom::var(hat))))
        .expand()
    );
    let full_metric = metric(&mu, &nu);
    assert_eq!(
        super::split_full(&full_metric, gs.dim, hat).expand(),
        (function!(idenso::dirac::BMHV.bar, &mu, &nu)
            + function!(idenso::dirac::BMHV.hat, &mu, &nu))
        .expand()
    );
    Ok(())
}

/// The Levi-Civita tensor with summed slots against embeddings and
/// momenta: two labellings of one value (the pair of `G gh_G D Dbar`
/// element values that differed between forward and reverse order: the
/// summed labels of the embeddings swapped, the sign opposite) give one
/// text, with no summed label left.
#[test]
fn written_blocks_contract_levi_civita_slots() -> Result<()> {
    use spenso::structure::representation::{BaseRepName, Minkowski};
    test_initialise()?;
    let mink = Minkowski::selfless_symbol();
    let gs = &crate::utils::GS;
    let dim = Atom::var(gs.dim);
    let open = |n: &str| function!(mink, &dim, Atom::var(symbol!(&format!("gammalooprs::{n}"))));
    let d = |k: usize| {
        function!(
            mink,
            Atom::num(4),
            Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(k))
        )
    };
    let lc = function!(super::levi_civita_symbol(), d(0), d(1), d(2), d(3));
    let q = |e: i64, x: Atom| function!(gs.emr_mom, Atom::num(e), x);
    let bar = |mu: Atom, x: Atom| function!(idenso::dirac::BMHV.bar, mu, x);
    let common = &lc * q(0, d(1)) * q(4, d(0));
    let first =
        Atom::num(-1) * Atom::i() * &common * bar(open("h0"), d(2)) * bar(open("h14"), d(3));
    let second = Atom::i() * &common * bar(open("h0"), d(3)) * bar(open("h14"), d(2));
    let (a, b) = (
        super::written_blocks(&first),
        super::written_blocks(&second),
    );
    assert_eq!(a.to_canonical_string(), b.to_canonical_string());
    assert!(!a.to_canonical_string().contains("dummy"), "{a}");
    // the same momentum twice: zero
    let twice =
        function!(super::levi_civita_symbol(), d(0), d(1), d(2), d(3)) * q(4, d(0)) * q(4, d(1));
    assert!(super::written_blocks(&twice).is_zero());
    Ok(())
}

/// A colour factor whose open slots carry no invariant of the group (one
/// open adjoint slot) is REDUCED to zero, never assumed zero: the trace of
/// one generator times a scalar gives zero and is counted. Two planted
/// factors of the same signature that are not zero are named, never zeroed:
/// a tensor head that is not an invariant (tagged, so Idenso leaves it as
/// written) keeps its factor as written and its signature (`coad`) is
/// returned; an undeclared head on a `coad` slot (not tagged as a tensor) is
/// refused by Idenso with the head's name.
#[test]
fn empty_basis_factors_are_reduced_to_zero() -> Result<()> {
    use std::sync::atomic::Ordering;
    test_initialise()?;
    let n = 3;
    let nc = Atom::num(i64::from(n));
    let a0 = coad(n, "a0");
    let label = Atom::from(spenso::structure::abstract_index::AbstractIndex::Dummy(78));
    let row = function!(symbol!("spenso::cof"), &nc, &label);
    let col = function!(
        spenso::structure::abstract_index::AIND_SYMBOLS.dind,
        function!(symbol!("spenso::cof"), &nc, &label)
    );
    let x = Atom::var(symbol!("gammalooprs::x_scalar"));
    let trace = &x * function!(CS.t, &a0, &row, &col);
    let before = super::COLOUR_ZERO_BY_REDUCTION.load(Ordering::Relaxed);
    let (projected, uncovered) = colour_in_basis(&trace, su(n))?;
    assert!(projected.is_zero(), "Tr(T^a) x = {projected}");
    assert!(uncovered.is_empty(), "uncovered {uncovered:?}");
    assert!(super::COLOUR_ZERO_BY_REDUCTION.load(Ordering::Relaxed) > before);

    let tensor = spenso::tensor_symbol!("gammalooprs::planted_adjoint_tensor");
    let planted = &x * function!(tensor, &a0);
    let (kept, uncovered) = colour_in_basis(&planted, su(n))?;
    assert_eq!(
        kept,
        planted.expand(),
        "the planted factor is kept as written"
    );
    assert_eq!(uncovered, vec!["coad".to_owned()]);

    let undeclared = &x * function!(symbol!("gammalooprs::undeclared_head"), &a0);
    let error = colour_in_basis(&undeclared, su(n))
        .expect_err("an undeclared head on a colour slot is refused");
    assert!(
        format!("{error:?}").contains("undeclared_head"),
        "refused by name: {error:?}"
    );
    Ok(())
}
