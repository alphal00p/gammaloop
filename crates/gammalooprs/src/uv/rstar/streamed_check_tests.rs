//! The test-build check of `simplify_summands` (streamed against whole,
//! `uv/approx/streamed.rs`) on sums that share an open fermion line (F39).
//!
//! The whole map collects the summands that share an open Dirac chain,
//! `x*chain + y*chain -> (x+y)*chain`; a single summand has nothing to
//! collect, so the streamed sum keeps them apart. Both are the same value:
//! the check must accept the different spelling and still reject a different
//! value.
use eyre::Result;
use spenso::structure::slot::ParseableAind;
use symbolica::{
    atom::{Atom, AtomCore},
    function, symbol,
};

use super::expression::RStarIntegrand;
use crate::uv::approx::streamed;
use crate::{initialisation::test_initialise, numerator::aind::Aind, utils::GS};

/// The Dirac chain `chain(a, b, gamma(Q(7)))` between the open bispinor slots
/// a = hedge(3,1) and b = hedge(4,1) (`with_chain`), or the bare gamma matrix
/// with the same slots (`!with_chain`).
fn open_line(with_chain: bool) -> Atom {
    use idenso::representations::Bispinor;
    use spenso::{
        network::tags::SPENSO_TAG,
        structure::{
            representation::{Minkowski, RepName},
            slot::ParseableAind,
        },
    };
    let mink = Minkowski {}.new_rep(GS.dim);
    let spin = Bispinor {}.new_rep(4);
    let a = spin.to_symbolic([Aind::Hedge(3, 1).to_atom()]);
    let b = spin.to_symbolic([Aind::Hedge(4, 1).to_atom()]);
    let momentum = function!(GS.emr_mom, 7, mink.to_symbolic([]));
    if with_chain {
        let gamma = function!(
            idenso::dirac::AGS.gamma,
            SPENSO_TAG.chain_in,
            SPENSO_TAG.chain_out,
            &momentum
        );
        spenso::chain!(&a, &b, gamma)
    } else {
        function!(idenso::dirac::AGS.gamma, &a, &b, &momentum)
    }
}

fn x() -> Atom {
    Atom::var(symbol!("f39::x"))
}

fn y() -> Atom {
    Atom::var(symbol!("f39::y"))
}

/// `simplify_summands` with every summand streamed (the test piece limit) and
/// the check against the whole map, then the same input as a whole.
fn streamed_and_whole(sum: &Atom) -> Result<(Atom, Atom)> {
    let streamed =
        streamed::with_piece_limit(1, || RStarIntegrand::simplify_summands(sum.as_view()))?;
    let whole = streamed::with_piece_limit(usize::MAX, || {
        RStarIntegrand::simplify_summands(sum.as_view())
    })?;
    Ok((streamed, whole))
}

/// Was a panic before F39: "streamed rstar_simplify differs from the whole map"
/// (streamed x*chain+y*chain, whole (x+y)*chain).
#[test]
fn shared_dirac_chain_streamed_equals_whole() -> Result<()> {
    test_initialise()?;
    let line = open_line(true);
    let sum = &line * x() + &line * y();
    let (streamed, whole) = streamed_and_whole(&sum)?;
    assert_ne!(
        streamed, whole,
        "the spellings no longer differ: {streamed}"
    );
    assert!((&streamed - &whole).expand().is_zero());
    Ok(())
}

/// The same with a bare gamma matrix (both maps rewrite it to the chain form).
#[test]
fn shared_gamma_matrix_streamed_equals_whole() -> Result<()> {
    test_initialise()?;
    let line = open_line(false);
    let sum = &line * x() + &line * y();
    let (streamed, whole) = streamed_and_whole(&sum)?;
    assert!((&streamed - &whole).expand().is_zero());
    Ok(())
}

/// Control: an open Lorentz vector shared by both summands is not collected.
#[test]
fn shared_lorentz_vector_streamed_equals_whole() -> Result<()> {
    use spenso::structure::{
        representation::{Minkowski, RepName},
        slot::ParseableAind,
    };
    test_initialise()?;
    let mu = Minkowski {}
        .new_rep(GS.dim)
        .to_symbolic([Aind::Hedge(3, 1).to_atom()]);
    let open = function!(GS.emr_mom, 7, &mu);
    let sum = &open * x() + &open * y();
    let (streamed, whole) = streamed_and_whole(&sum)?;
    assert_eq!(streamed, sum);
    assert_eq!(whole, sum);
    Ok(())
}

/// An injected real difference is still caught: the streamed spelling of the
/// shared chain with one coefficient changed (x -> 2x) against the whole map.
#[test]
#[should_panic(expected = "streamed rstar_simplify differs")]
fn rstar_simplify_check_catches_a_different_value() {
    test_initialise().unwrap();
    let line = open_line(true);
    let sum = &line * x() + &line * y();
    let whole = whole_map(&sum);
    let wrong = &line * x() * Atom::num(2) + &line * y();
    streamed::report_check("rstar_simplify", sum.as_view(), &wrong, &whole);
}

/// An injected open-line difference is caught too: the y summand with its two
/// open slots swapped (the transposed chain, a different tensor).
#[test]
#[should_panic(expected = "streamed rstar_simplify differs")]
fn rstar_simplify_check_catches_a_different_open_line() {
    test_initialise().unwrap();
    let line = open_line(true);
    let sum = &line * x() + &line * y();
    let whole = whole_map(&sum);
    let a = Atom::var(symbol!("f39::a"));
    let swapped = line
        .replace(Aind::Hedge(3, 1).to_atom())
        .with(a.clone())
        .replace(Aind::Hedge(4, 1).to_atom())
        .with(Aind::Hedge(3, 1).to_atom())
        .replace(a.clone())
        .with(Aind::Hedge(4, 1).to_atom());
    assert_ne!(swapped, line, "injection is a no-op");
    let wrong = &line * x() + &swapped * y();
    streamed::report_check("rstar_simplify", sum.as_view(), &wrong, &whole);
}

/// The whole map alone (no streamed run, so no check is reached here).
fn whole_map(sum: &Atom) -> Atom {
    streamed::with_piece_limit(usize::MAX, || {
        RStarIntegrand::simplify_summands(sum.as_view())
    })
    .unwrap()
}
