//! One name in the barred and in the hatted space, a name that is open in `d` and in a part of it, and an embedding with
//! its second slot in the opposite space, at the key writer ([`LorentzCtx::canonical_keys`] of the direct method).

use std::{
    collections::BTreeMap,
    panic::{AssertUnwindSafe, catch_unwind},
};

use eyre::{Result, eyre};
use idenso::{
    CookMode, CookSettings,
    dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings},
    epsilon::EPSILON_SYMBOL,
    representations::Bispinor,
    tensor::{AlgebraSettings, SymbolicTensor, inference::TensorInferenceError},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::{
        abstract_index::AbstractIndex,
        representation::{BaseRepName, Minkowski, RepName},
    },
};
use symbolica::{
    atom::{Atom, AtomCore},
    function,
};

use super::{
    approx::integrated::simplify,
    blocks,
    index_guards::{Watch, before_the_blocks, open_in_two_spaces},
    index_guards_tests::refused,
    lorentz::{LorentzCtx, LorentzError},
    open_contractions_tests::direct,
};
use crate::{initialisation::test_initialise, utils::GS};

/// The names of the summed indices: as the graphs write them, of the counter of the process, of Spenso.
const KINDS: usize = 3;
/// A tensor and a momentum with one name: `eps((4, x), ..) P(1, (dh, x))`, `PiBar(mu, (4, x)) P(1, (dh, x))`,
/// `PiHat(mu, (dh, x)) P(1, (4, x))`.
const FORMS: [&str; 3] = ["a Levi-Civita tensor", "PiBar", "PiHat"];
/// What stands beside the broken term.
const BESIDE: [&str; 4] = [
    "nothing",
    "a right term",
    "a broken term with another name",
    "a broken term with the same name",
];

/// The slots and factors of one kind of names.
struct Case {
    lorentz: LorentzCtx,
    kind: usize,
    hat: Atom,
}

impl Case {
    fn new(kind: usize) -> Result<Self> {
        let lorentz = direct()?;
        let hat = Atom::var(lorentz.hatted_dimension().expect("the scheme has one"));
        Ok(Self { lorentz, kind, hat })
    }

    fn name(&self, n: i64) -> Atom {
        match self.kind {
            0 => function!(GS.hedgeaind, 10 + n, 1),
            1 => function!(GS.dummyaind, n),
            _ => Atom::from(AbstractIndex::Dummy(n as usize)),
        }
    }

    /// The tensor of the form `form` with a momentum, in its own space or in the other one.
    fn term(&self, form: usize, n: i64, name: i64, broken: bool) -> Atom {
        let four = Atom::num(4);
        let (own, other) = match form {
            2 => (&self.hat, &four),
            _ => (&four, &self.hat),
        };
        let first = slot(own, self.name(name));
        let tensor = match form {
            0 => {
                let [a, b, c] = [2, 3, 4].map(|n| slot(&four, end(n)));
                function!(*EPSILON_SYMBOL, first, a, b, c)
            }
            1 => function!(BMHV.bar, mu(1), first),
            _ => function!(BMHV.hat, mu(1), first),
        };
        tensor * momentum(n, slot(if broken { other } else { own }, self.name(name)))
    }

    fn broken(&self, form: usize, beside: usize) -> Atom {
        let term = |n, name, broken| self.term(form, n, name, broken);
        let first = term(1, 5, true);
        match beside {
            0 => first,
            1 => first + term(2, 6, false),
            2 => first + term(2, 6, true),
            _ => first + term(2, 5, true),
        }
    }

    fn keys(&self, value: &Atom) -> Result<BTreeMap<(u32, u32), Atom>> {
        let keys = BTreeMap::from([((0, 0), value.clone())]);
        self.lorentz.canonical_keys(&keys)
    }
}

/// Idenso's algebra alone, with the settings that the key writer gives it.
fn by_idenso(value: &Atom) -> std::result::Result<Atom, TensorInferenceError> {
    let algebra = AlgebraSettings {
        gamma: Some(
            GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces().unwrap())),
        ),
        epsilon: true,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking
        .try_cook(value.as_view())
        .expect("a label that can be written as a symbol");
    let simplified = SymbolicTensor::infer_indexed(cooked)?.simplify_algebra(&algebra)?;
    Ok(cooking.uncook(simplified.expression().as_view()))
}

/// The spaces of the scheme of [`direct`].
fn spaces() -> Result<BmhvSpaces> {
    let hat = direct()?.hatted_dimension().expect("the scheme has one");
    BmhvSpaces::new(GS.dim, hat).map_err(|error| eyre!("{error}"))
}

fn slot(space: &Atom, name: Atom) -> Atom {
    function!(Minkowski::selfless_symbol(), space, name)
}

fn end(n: i64) -> Atom {
    function!(GS.hedgeaind, n, 1)
}

fn mu(n: i64) -> Atom {
    slot(&Atom::var(GS.dim), end(n))
}

fn momentum(n: i64, slot: Atom) -> Atom {
    function!(GS.external_mom, n, slot)
}

/// Two right pairs, one in each space, may have one name. A term with the name once in each space is no contraction and
/// gets no value, whatever stands beside it. Beside a term with other open slots Idenso refuses the sum; alone, and beside
/// a term that is broken in the same way, the key writer refuses it by name. Two broken terms with a Levi-Civita tensor
/// and one name do not get there: Spenso cannot order the two dimensions and stops the program.
#[test]
fn a_name_once_in_each_of_two_spaces_has_no_key() -> Result<()> {
    test_initialise()?;
    let four = Atom::num(4);
    for kind in 0..KINDS {
        let case = Case::new(kind)?;
        let pair = |head, end: i64, space: &Atom, n: i64| {
            let slot = slot(space, case.name(5));
            function!(head, mu(end), &slot) * momentum(n, slot.clone())
        };
        let text = pair(BMHV.bar, 1, &four, 2) * pair(BMHV.hat, 2, &case.hat, 1);
        let right =
            function!(blocks::pbar_symbol(), 2, mu(1)) * function!(blocks::phat_symbol(), 1, mu(2));
        assert_eq!(case.keys(&text)?, BTreeMap::from([((0, 0), right)]));

        for (form, tensor) in FORMS.iter().enumerate() {
            assert!(!case.keys(&case.term(form, 2, 6, false))?.is_empty());
            for (beside, what) in BESIDE.iter().enumerate() {
                if (form, beside) == (0, 3) {
                    continue;
                }
                let _watch = Watch::start("G");
                let keys = case.keys(&case.broken(form, beside));
                if [1, 2].contains(&beside) {
                    let error = format!("{:#}", keys.expect_err("terms with other open slots"));
                    let refusal = "tensor summands do not have compatible tensor interfaces";
                    assert!(error.contains(refusal), "{tensor}, {what}, {kind}: {error}");
                } else {
                    let guard = refused(keys).0;
                    assert_eq!(guard, "written_blocks", "{tensor}, {what}, {kind}");
                }
            }
        }
    }
    // the last ones, for a program that stopped is not asked again
    let case = Case::new(0)?;
    let value = case.broken(0, 3);
    assert!(catch_unwind(AssertUnwindSafe(|| case.keys(&value))).is_err());
    Ok(())
}

/// An embedding whose second slot, or the compact vector there, stands in the opposite space is zero, and no writer means
/// it: read by its head alone, the first text is phat(0, mu). It is refused by name where a key is brought to its form,
/// where its blocks are joined, where the closed traces are evaluated, and by Idenso. Beside each stands the text with
/// the right space and its key by hand. With two full slots `PiBar` is the barred metric.
#[test]
fn an_embedding_into_the_opposite_space_has_no_key() -> Result<()> {
    test_initialise()?;
    let case = Case::new(0)?;
    let (four, hat) = (Atom::num(4), case.hat.clone());
    let x = |space: &Atom| slot(space, case.name(5));
    let m = slot(&Atom::var(GS.dim), case.name(6));
    let compact = |space: &Atom| momentum(0, function!(Minkowski::selfless_symbol(), space));
    let spin = |n: i64| Bispinor {}.to_symbolic([Atom::num(4), end(n)]);
    // the trace of a gamma matrix on `x` with one on `mu(1)`, and an embedding of `x` beside it
    let trace = |space: &Atom| {
        function!(AGS.gamma, spin(21), spin(22), x(space))
            * function!(AGS.gamma, spin(22), spin(21), mu(1))
            * function!(BMHV.bar, mu(2), x(space))
    };
    let phat = function!(blocks::phat_symbol(), 0, mu(1));
    let gbar = function!(blocks::gbar_symbol(), mu(1), mu(2));
    let rows = [
        (
            // PiHat(m, x) p(m) PiHat(a, x) = ghat(m, a) p(m) = phat(a)
            function!(BMHV.bar, &m, x(&hat))
                * momentum(0, m.clone())
                * function!(BMHV.hat, mu(1), x(&hat)),
            function!(BMHV.bar, &m, x(&hat)),
            function!(BMHV.hat, &m, x(&hat))
                * momentum(0, m.clone())
                * function!(BMHV.hat, mu(1), x(&hat)),
            phat.clone(),
        ),
        (
            function!(BMHV.hat, mu(1), x(&four)) * momentum(0, x(&four)),
            function!(BMHV.hat, mu(1), x(&four)),
            function!(BMHV.hat, mu(1), x(&hat)) * momentum(0, x(&hat)),
            phat.clone(),
        ),
        (
            function!(BMHV.hat, mu(1), compact(&four)),
            function!(BMHV.hat, mu(1), compact(&four)),
            function!(BMHV.hat, mu(1), compact(&hat)),
            phat,
        ),
        (
            function!(BMHV.bar, mu(1), x(&hat)),
            function!(BMHV.bar, mu(1), x(&hat)),
            function!(BMHV.bar, mu(1), x(&four)) * function!(BMHV.bar, mu(2), x(&four)),
            gbar.clone(),
        ),
        (
            // tr(gammabar(x) gamma(a)) PiBar(b, x) = 4 PiBar(a, x) PiBar(b, x) = 4 gbar(a, b)
            trace(&hat),
            function!(BMHV.bar, mu(2), x(&hat)),
            trace(&four),
            Atom::num(4) * &gbar,
        ),
    ];
    let spaces = spaces()?;
    let joined = |value: &Atom| before_the_blocks(&spaces, value.as_view());
    for (wrong, embedding, right, key) in &rows {
        let (guard, _, _, label, _) = refused(case.keys(wrong));
        assert_eq!(guard, "opposite embedding, canonical", "{wrong}");
        assert_eq!(label, embedding.to_canonical_string(), "{wrong}");
        let (guard, _, _, label, _) = refused(joined(wrong));
        assert_eq!(guard, "opposite embedding, written_blocks", "{wrong}");
        assert_eq!(label, embedding.to_canonical_string(), "{wrong}");
        joined(right)?;
        let expected = BTreeMap::from([((0, 0), key.clone())]);
        assert_eq!(case.keys(right)?, expected, "{right}");
    }

    let (first, _, right, _) = &rows[0];
    match by_idenso(first) {
        Err(TensorInferenceError::OppositeEmbedding { .. }) => {}
        other => panic!("{other:?}"),
    }
    assert!(by_idenso(right).is_ok(), "{right}");

    let guard = refused(case.lorentz.closed_traces_first(&trace(&hat))).0;
    assert_eq!(guard, "opposite embedding, closed traces");
    let traced = case.lorentz.closed_traces_first(&trace(&four))?;
    let expected = BTreeMap::from([((0, 0), Atom::num(4) * &gbar)]);
    assert_eq!(case.keys(&traced)?, expected, "{traced}");

    let metric = function!(BMHV.bar, mu(1), mu(2));
    joined(&metric)?;
    assert_eq!(case.keys(&metric)?, BTreeMap::from([((0, 0), gbar)]));
    Ok(())
}

/// A name that is open in `d` and in four dimensions, in one term or in one copy of a square: the square multiplied out
/// would close it in each space, and nothing says that two sums are meant. It is refused by name as a key, in the algebra
/// of a node, and by Idenso (which refuses the sum of a tensor and a number before that). A pair in each of two spaces is
/// right: it has the key that it has with two names, worked out by hand. So is an open index in `d` beside a pair of four
/// dimensions.
#[test]
fn a_name_open_in_d_and_in_four_dimensions_has_no_key() -> Result<()> {
    test_initialise()?;
    let (four, full) = (Atom::num(4), Atom::var(GS.dim));
    for kind in 0..KINDS {
        let case = Case::new(kind)?;
        let algebra = case.lorentz.pre_integration_algebra();
        let p = |n: i64, space: &Atom, name: i64| momentum(n, slot(space, case.name(name)));
        let pbar = |n: i64, name: i64| {
            function!(BMHV.bar, mu(1), slot(&four, case.name(name))) * p(n, &four, name)
        };
        let open = |one: i64, other: i64| p(one, &full, 5) * p(other, &four, 5);
        for (text, by_name) in [
            (open(1, 2), true),
            ((open(1, 2) + open(3, 4)).pow(2), true),
            ((open(1, 2) + Atom::num(3)).pow(2), false),
        ] {
            for (place, result) in [
                ("canonical", case.keys(&text).map(|_| ())),
                ("simplify", simplify(&text, &algebra).map(|_| ())),
            ] {
                let (guard, _, _, label, _) = refused(result);
                assert_eq!(guard, format!("open in two spaces, {place}"), "{text}");
                assert_eq!(label, slot(&full, case.name(5)).to_canonical_string());
            }
            let alone = by_idenso(&text).expect_err("refused by Idenso too");
            let named = matches!(alone, TensorInferenceError::OpenInTwoSpaces { .. });
            assert_eq!(named, by_name, "{text}: {alone}");
        }

        // PiBar(mu, x) p3(x) p1(y) p2(y) = pbar3(mu) (p1bar.p2bar + p1hat.p2hat)
        let dot = |space: &Atom| {
            let compact = |n: i64| momentum(n, function!(Minkowski::selfless_symbol(), space));
            function!(SPENSO_TAG.dot, compact(1), compact(2))
        };
        let key = function!(blocks::pbar_symbol(), 3, mu(1)) * (dot(&four) + dot(&case.hat));
        let expected = BTreeMap::from([((0, 0), key.expand())]);
        for name in [5, 6] {
            let right = pbar(3, name) * p(1, &full, 5) * p(2, &full, 5);
            assert_eq!(case.keys(&right)?, expected, "{right}");
            let reduced = simplify(&right, &algebra)?;
            assert_eq!(case.keys(&reduced)?, expected, "{right}: {reduced}");
            assert!(by_idenso(&right).is_ok(), "{right}");
        }

        let beside = p(1, &full, 0) * pbar(2, 0);
        open_in_two_spaces("a right text", beside.as_view())?;
        assert!(simplify(&beside, &algebra).is_ok(), "{beside}");
        assert!(by_idenso(&beside).is_ok(), "{beside}");
    }
    Ok(())
}

/// The split into barred and hatted parts leaves a full momentum whose index has a name of Spenso's own as it is. Beside a
/// barred slot of that name it is refused by name, where the key is brought to its form and where its blocks are joined.
/// Next to each such text stands the one in four dimensions, with its key by hand. Beside an open full index `d_0`, while
/// `d_0` is summed in four dimensions, the block takes the barred momentum and leaves the full one: the refusal shows it,
/// since `d_0` is the program's name for a summed index. With another name for the open index the key is `pbar(1, mu)`, or the
/// Levi-Civita tensor with the momentum 1 in it, times the other momentum, written as its barred plus its hatted part.
#[test]
fn a_full_momentum_is_no_partner_of_a_barred_slot() -> Result<()> {
    test_initialise()?;
    let case = Case::new(KINDS - 1)?;
    let (four, full) = (Atom::num(4), Atom::var(GS.dim));
    let x = |space: &Atom, name: i64| slot(space, case.name(name));
    let bar = |name: i64| function!(BMHV.bar, mu(1), x(&four, name));
    let [a, b, c] = [2, 3, 4].map(|n| slot(&four, end(n)));
    let epsilon = |name: i64| function!(*EPSILON_SYMBOL, x(&four, name), &a, &b, &c);
    let compact = momentum(1, function!(Minkowski::selfless_symbol(), &four));
    let pbar = function!(blocks::pbar_symbol(), 1, mu(1));
    // Idenso's tensor is -i times the one that the engine writes
    let written = -Atom::i() * function!(blocks::levi_civita_symbol(), compact, &a, &b, &c);
    let open = momentum(0, x(&full, 0));
    for (tensor, summed_at_0, key) in [(bar(5), bar(0), pbar), (epsilon(5), epsilon(0), written)] {
        let wrong = &tensor * momentum(1, x(&full, 5));
        for (place, result) in [
            ("canonical", case.keys(&wrong).map(|_| ())),
            (
                "written_blocks",
                before_the_blocks(&spaces()?, wrong.as_view()),
            ),
        ] {
            let (guard, _, _, label, _) = refused(result);
            assert_eq!(guard, format!("open in two spaces, {place}"), "{wrong}");
            assert_eq!(label, x(&full, 5).to_canonical_string(), "{wrong}");
        }

        let right = &tensor * momentum(1, x(&four, 5));
        before_the_blocks(&spaces()?, right.as_view())?;
        assert_eq!(
            case.keys(&right)?,
            BTreeMap::from([((0, 0), key.clone())]),
            "{right}"
        );

        let block = summed_at_0 * momentum(1, x(&four, 0));
        let beside = &block * &open;
        before_the_blocks(&spaces()?, beside.as_view())?;
        let error = case.keys(&beside).expect_err("an open index named d_0");
        let cause = error
            .chain()
            .find_map(|cause| cause.downcast_ref::<LorentzError>());
        let Some(LorentzError::OpenIndexNamedAsSummed { index, term }) = cause else {
            panic!("{beside}: {error:#}")
        };
        let written = (&key * &open).to_canonical_string();
        assert_eq!(index, "d_0", "{beside}");
        assert_eq!(
            *term,
            written.chars().take(400).collect::<String>(),
            "{beside}"
        );

        let allowed = block * momentum(0, mu(5));
        let parts =
            [blocks::pbar_symbol(), blocks::phat_symbol()].map(|part| function!(part, 0, mu(5)));
        before_the_blocks(&spaces()?, allowed.as_view())?;
        assert_eq!(
            case.keys(&allowed)?,
            BTreeMap::from([((0, 0), (key * (&parts[0] + &parts[1])).expand())]),
            "{allowed}"
        );
    }
    Ok(())
}
