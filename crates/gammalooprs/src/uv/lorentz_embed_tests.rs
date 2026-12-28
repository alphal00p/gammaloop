//! The loop-momentum embedding of the BMHV boundary ([`embed_loop_momenta`])
//! on a numerator with GammaLoop's function-valued index labels (`hedge(n)`
//! on spinor and vector slots, as in every numerator built from a graph).
//!
//! The embedding cooks these labels for Idenso's tensor inference and must
//! return them as they came in: the result holds the original `hedge(n)`
//! labels and no cooked symbol (a second uncook changes nothing). The value
//! of a forest does not see a missing uncook, because the integrated
//! reduction cooks and uncooks again; this test sees it.
//!
//! Also here, on the same labels: the admission's search for a line index in
//! dimension 4 ([`barred_line_slot`]) and for a tensor that the scheme does
//! not read ([`unread_tensor`]).

use eyre::Result;
use idenso::{
    CookMode, CookSettings,
    dirac::{BMHV, BmhvSpaces},
};
use spenso::{
    network::tags::SPENSO_TAG,
    structure::representation::{BaseRepName, Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    function, symbol,
};

use super::{LorentzError, barred_line_slot, embed_loop_momenta, unread_tensor};
use crate::{
    initialisation::test_initialise,
    utils::{GS, W_},
};

fn hedge(n: i64) -> Atom {
    function!(GS.hedgeaind, n)
}

fn bis(label: Atom) -> Atom {
    function!(symbol!("spenso::bis"), 4, label)
}

fn mink(dimension: Atom, label: Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension, label])
}

/// The `hedge` labels of `value`, as their argument lists.
fn hedge_labels(value: &Atom) -> Vec<String> {
    let mut labels = Vec::new();
    value.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == GS.hedgeaind
        {
            labels.push(part.to_canonical_string());
            return false;
        }
        true
    });
    labels.sort();
    labels.dedup();
    labels
}

/// A hatted loop momentum contracted with a hatted gamma whose spinor and
/// vector labels are `hedge(n)`: the embedding runs (the momentum has a slot
/// outside `d`), succeeds, and gives back the labels uncooked.
#[test]
fn bmhv_embedding_returns_function_valued_labels_uncooked() -> Result<()> {
    test_initialise()?;
    let hat = symbol!("UFO::dh");
    let spaces = BmhvSpaces::new(GS.dim, hat)?;
    let dh = Atom::var(hat);
    let numerator = function!(vakint::symbols::S.k, 1, mink(dh.clone(), hedge(5)))
        * function!(
            symbol!("spenso::gamma"),
            bis(hedge(3)),
            bis(hedge(4)),
            mink(dh, hedge(5))
        );
    let before = hedge_labels(&numerator);
    let embedded = embed_loop_momenta(&spaces, numerator)?;
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    assert_eq!(
        cooking.uncook(embedded.as_view()),
        embedded,
        "a cooked label is left in the embedded numerator: {embedded}"
    );
    let after = hedge_labels(&embedded);
    for label in [hedge(3), hedge(4)] {
        assert!(
            after.contains(&label.to_canonical_string()),
            "{label} is missing from the embedded numerator {embedded} (labels before: {before:?})"
        );
    }
    // The loop momentum is full after the embedding.
    let minkowski = Minkowski::selfless_symbol();
    let full = Atom::var(GS.dim);
    embedded.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part
            && function.get_symbol() == vakint::symbols::S.k
        {
            part.visitor(&mut |inner| {
                if let AtomView::Fun(slot) = inner
                    && slot.get_symbol() == minkowski
                {
                    assert_eq!(
                        slot.iter().next(),
                        Some(full.as_view()),
                        "a loop momentum outside d in {embedded}"
                    );
                }
                true
            });
            return false;
        }
        true
    });
    Ok(())
}

fn label(name: &str) -> Atom {
    Atom::var(symbol!(&format!("uv_embed_test::{name}")))
}

/// `gamma(bis(4, hedge(3)), bis(4, hedge(4)), slot)`.
fn gamma(slot: Atom) -> Atom {
    function!(symbol!("spenso::gamma"), bis(hedge(3)), bis(hedge(4)), slot)
}

/// An index of a line in dimension 4 is found at any depth of a numerator (the
/// label `edge(..)` in the numerator of an edge only), and the refusal names its
/// place, the slot and the setting that admits it.
/// It asks the reader of the indices alone and passes too if the admission of a
/// graph does not call it; `bmhv_refuses_a_line_index_in_dimension_four_by_name`
/// asks that.
#[test]
fn a_line_index_in_dimension_four_is_found() -> Result<()> {
    test_initialise()?;
    for (label, text) in [
        (hedge(7), "hedge(7)"),
        (function!(GS.hedgeaind, 7, 1), "hedge(7,1)"),
        (function!(GS.edgeaind, 3, 1), "edge(3,1)"),
    ] {
        let slot = mink(Atom::num(4), label);
        let full = mink(Atom::var(GS.dim), hedge(8));
        let momentum = function!(GS.emr_mom, 3, slot.clone());
        for value in [
            slot.clone(),
            gamma(slot.clone()),
            momentum.pow(Atom::num(2)),
            gamma(full) * &momentum + Atom::num(2),
        ] {
            for in_edge in [true, false] {
                assert_eq!(
                    barred_line_slot(&value, in_edge),
                    (in_edge || text.starts_with("hedge")).then(|| slot.to_canonical_string()),
                    "{value}, in an edge: {in_edge}"
                );
            }
        }
        let error = LorentzError::BarredLineIndex {
            site: "edge 3".into(),
            slot: slot.to_canonical_string(),
        }
        .to_string();
        for part in ["edge 3: ", text, "barred_line_indices = true"] {
            assert!(error.contains(part), "{part} is missing in: {error}");
        }
    }
    Ok(())
}

/// A tensor, a vector or a scalar product in the data of a declared scalar or in a denominator is refused at any depth of a
/// numerator, by the name of the place, and so is a colour index in the data of a scalar. Not refused: an ordinary
/// function of a scalar product, natural powers, scalars and colour representations in either place, and scalar products
/// themselves.
#[test]
fn a_tensor_in_a_scalar_or_in_a_denominator_is_refused() -> Result<()> {
    test_initialise()?;
    let full = |label: Atom| mink(Atom::var(GS.dim), label);
    let compact = |dimension: Atom| function!(GS.emr_mom, 3, Minkowski {}.to_symbolic([dimension]));
    let dot = |dimension: Atom| {
        function!(
            SPENSO_TAG.dot,
            compact(dimension.clone()),
            compact(dimension)
        )
    };
    let square = dot(Atom::var(GS.dim));
    let embedding = function!(BMHV.hat, full(label("a")), full(label("a")));
    let scalar = |data: &Atom| function!(symbol!("uv_embed_test::F"; Scalar), data);
    let m = label("m");
    let coloured = function!(
        SPENSO_TAG.tensor_symbol("uv_embed_test::T"),
        idenso::cof!(3, label("i"))
    );
    let (data, below) = (
        "the data of a scalar",
        "a denominator, or a power that is no natural number",
    );
    for (text, place) in [
        (scalar(&embedding), data),
        (scalar(&square), data),
        (scalar(&function!(GS.emr_mom, 3, full(hedge(8)))), data),
        (scalar(&gamma(full(hedge(8)))), data),
        (scalar(&bis(hedge(3))), data),
        (scalar(&coloured), data),
        (scalar(&(&coloured + 1)), data),
        (square.pow(-1), below),
        ((&square - dot(Atom::num(4))).pow(-1), below),
        (function!(GS.emr_mom, 3, full(hedge(8))).pow(-2), below),
        (square.pow(Atom::num((1, 2))), below),
        (square.pow(&m), below),
    ] {
        for value in [
            text.clone(),
            &m * &text + 2,
            function!(symbol!("uv_embed_test::f"), &text),
        ] {
            let refused = unread_tensor("edge 3".into(), &value);
            assert_eq!(
                refused,
                Err(LorentzError::UnreadTensor {
                    site: "edge 3".into(),
                    place,
                    part: text.to_canonical_string(),
                }),
                "{value}"
            );
        }
    }
    let colour = scalar(&symbolica::parse!("spenso::cof(3)"));
    for value in [
        square.clone(),
        square.pow(2),
        function!(symbol!("uv_embed_test::f"), &square),
        embedding.clone(),
        scalar(&m) * &square,
        &square / (&m + 1),
        &square * colour.pow(-1),
    ] {
        assert_eq!(unread_tensor("edge 3".into(), &value), Ok(()), "{value}");
    }
    Ok(())
}

/// Not found: line indices in the full and in the hatted dimension, the right
/// form of a barred vertex (a full line index embedded by `PiBar`), spinor
/// indices of a line, and dimension 4 with a vertex index, a symbol or no
/// index.
/// It asks the reader of the indices alone and passes too if the admission of a
/// graph does not call it; `bmhv_refuses_a_line_index_in_dimension_four_by_name`
/// asks that.
#[test]
fn other_indices_in_dimension_four_are_not_line_indices() -> Result<()> {
    test_initialise()?;
    let full = Atom::var(GS.dim);
    let hatted = Atom::var(symbol!("UFO::dh"));
    let four = Atom::num(4);
    let vertex = function!(GS.vertexaind, 0, 1);
    for value in [
        gamma(mink(full.clone(), hedge(7))),
        gamma(mink(hatted, function!(GS.edgeaind, 3, 1))),
        gamma(mink(four.clone(), vertex.clone()))
            * function!(BMHV.bar, mink(full, hedge(7)), mink(four.clone(), vertex)),
        gamma(mink(four.clone(), label("a"))),
        function!(GS.emr_mom, 3, Minkowski {}.to_symbolic([four])),
    ] {
        assert_eq!(barred_line_slot(&value, true), None, "{value}");
    }
    Ok(())
}

/// In the numerator of an edge the target of a `PiBar` (its second port) is not
/// an index of the line, wherever else it stands there; with another head in the
/// place of `PiBar` it is, and so is a first port in dimension 4, the target of
/// such a `PiBar`, and a target with the label `hedge(..)`.
/// It asks the reader of the indices alone and passes too if the admission of a
/// graph does not call it; `bmhv_refuses_a_line_index_in_dimension_four_by_name`
/// asks that.
#[test]
fn the_target_of_an_embedding_is_not_a_line_index() -> Result<()> {
    test_initialise()?;
    let slot = |dimension: Atom, k: i64| mink(dimension, function!(GS.edgeaind, 3, k));
    let momentum = |slot: &Atom| function!(GS.emr_mom, 3, slot);
    let target = slot(Atom::num(4), 6);
    for (head, found) in [
        (BMHV.bar, None),
        (
            symbol!("uv_embed_test::T"),
            Some(target.to_canonical_string()),
        ),
    ] {
        let embedded = |k: i64| {
            let full = slot(Atom::var(GS.dim), k);
            function!(head, &full, &target) * momentum(&full)
        };
        for value in [embedded(4) * embedded(5), embedded(4) * momentum(&target)] {
            assert_eq!(barred_line_slot(&value, true), found, "{value}");
        }
    }
    let full = slot(Atom::var(GS.dim), 4);
    let barred = slot(Atom::num(4), 4);
    let dummy = mink(Atom::num(4), label("a"));
    let end = mink(Atom::num(4), hedge(7));
    for (first, second, found) in [
        (&barred, &target, &barred),
        (&dummy, &target, &target),
        (&target, &full, &target),
        (&full, &end, &end),
    ] {
        let value = function!(BMHV.bar, first, second);
        assert_eq!(
            barred_line_slot(&value, true),
            Some(found.to_canonical_string()),
            "{value}"
        );
    }
    Ok(())
}

/// `k(n)` with a barred slot labelled `index`.
fn barred_loop(n: i64, index: &str) -> Atom {
    function!(vakint::symbols::S.k, n, mink(Atom::num(4), label(index)))
}

/// The external vector `p(1)` with a barred slot labelled `index`.
fn barred_external(index: &str) -> Atom {
    function!(vakint::symbols::S.p, 1, mink(Atom::num(4), label(index)))
}

/// Vakint's metric (the head `vakint_rename` gives every Minkowski metric)
/// between two barred slots.
fn vakint_metric(a: &str, b: &str) -> Atom {
    function!(
        vakint::symbols::S.metric,
        mink(Atom::num(4), label(a)),
        mink(Atom::num(4), label(b))
    )
}

/// `value` in spenso's heads (Vakint's metric as spenso's), after the BMHV
/// absorption rules (`PiBar PiBar = gbar`, absorption into vectors), as a
/// canonical tensor expression.
fn absorbed(spaces: &BmhvSpaces, value: &Atom) -> Result<Atom> {
    use idenso::{
        dirac::{GammaScheme, GammaSimplifySettings},
        tensor::{AlgebraSettings, SymbolicTensor},
    };
    let spenso = value
        .replace(function!(vakint::symbols::S.metric, W_.x_, W_.y_))
        .with(function!(
            spenso::network::library::symbolic::ETS.metric,
            W_.x_,
            W_.y_
        ));
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(*spaces))),
        ..Default::default()
    };
    Ok(SymbolicTensor::infer(spenso.expand())?
        .simplify_algebra(&settings)?
        .canonize()?
        .expression()
        .clone())
}

/// The smallest input: two rank-two summands with the same free barred indices
/// `a`, `b`, carried by a Vakint metric in one summand and by vectors in the
/// other (the `g^{ab} k.k` and `k^a k^b` terms of every gluon self-energy
/// written in barred slots). The summands are compatible; before the fix the
/// alias shield hid the metric's slots from the inference, the first summand
/// looked like a scalar contraction, and the embedding refused the sum ("tensor
/// summands do not have compatible tensor interfaces"). After the embedding
/// every loop momentum is full, the metric is Vakint's again with both labels,
/// and the value is unchanged under the scheme's absorption rules.
#[test]
fn bmhv_embedding_admits_free_indices_on_a_metric_in_one_summand() -> Result<()> {
    test_initialise()?;
    let spaces = BmhvSpaces::new(GS.dim, symbol!("UFO::dh"))?;
    let numerator = vakint_metric("a", "b") * barred_loop(1, "c") * barred_external("c")
        + barred_loop(1, "a") * barred_external("b");
    let embedded = embed_loop_momenta(&spaces, numerator.clone())?;
    let full = Atom::var(GS.dim);
    let minkowski = Minkowski::selfless_symbol();
    let mut metrics = 0;
    embedded.as_view().visitor(&mut |part| {
        if let AtomView::Fun(function) = part {
            if function.get_symbol() == vakint::symbols::S.k {
                part.visitor(&mut |inner| {
                    if let AtomView::Fun(slot) = inner
                        && slot.get_symbol() == minkowski
                    {
                        assert_eq!(
                            slot.iter().next(),
                            Some(full.as_view()),
                            "a loop momentum outside d in {embedded}"
                        );
                    }
                    true
                });
                return false;
            }
            if function.get_symbol() == vakint::symbols::S.metric {
                metrics += 1;
            }
        }
        true
    });
    assert_eq!(
        metrics, 1,
        "the Vakint metric is not given back in {embedded}"
    );
    assert!(
        embedded.contains_symbol(label("a").get_symbol().unwrap())
            && embedded.contains_symbol(label("b").get_symbol().unwrap()),
        "a free label is lost in {embedded}"
    );
    let difference = (absorbed(&spaces, &embedded)? - absorbed(&spaces, &numerator)?).expand();
    assert!(
        difference.is_zero(),
        "the embedding changed the value: {embedded} against {numerator}"
    );
    Ok(())
}

/// The negative case: summands that are truly incompatible (free barred indices
/// `a`, `b` against `a`, `c`) are still refused by the embedding, with the
/// inference's error, also when a Vakint metric carries one of the indices.
#[test]
fn bmhv_embedding_refuses_truly_incompatible_summands() -> Result<()> {
    test_initialise()?;
    let spaces = BmhvSpaces::new(GS.dim, symbol!("UFO::dh"))?;
    for numerator in [
        vakint_metric("a", "c") * barred_loop(1, "d") * barred_external("d")
            + barred_loop(1, "a") * barred_external("b"),
        barred_loop(1, "a") * barred_external("c") + barred_loop(1, "a") * barred_external("b"),
    ] {
        let refusal = embed_loop_momenta(&spaces, numerator.clone())
            .expect_err("incompatible summands must be refused");
        assert!(
            refusal
                .to_string()
                .contains("tensor summands do not have compatible tensor interfaces"),
            "{numerator}: refused with another error: {refusal}"
        );
    }
    Ok(())
}

/// The regrouping after the integration ([`collect_structures`]) merges two
/// monomials whose canonical forms differ by an odd permutation of a
/// Levi-Civita tensor with the relative sign of the two canonical forms: the
/// merged value equals the one-call algebra.
mod regrouping_sign {
    use eyre::{Result, eyre};
    use idenso::{
        CookMode, CookSettings,
        dirac::{BmhvSpaces, GammaScheme, GammaSimplifySettings},
        epsilon::EPSILON_SYMBOL,
        tensor::{AlgebraSettings, SymbolicTensor},
    };
    use spenso::structure::representation::{Minkowski, RepName};
    use symbolica::{
        atom::{Atom, AtomCore},
        function, symbol,
    };

    use super::super::{LorentzCtx, LorentzKind, collect_structures};
    use crate::{
        initialisation::test_initialise,
        utils::{GS, load_generic_model},
        uv::{
            BmhvSchemeSettings, BmhvSymbols, UVgenerationSettings, UvLorentzScheme,
            approx::integrated::Integrated,
        },
    };

    fn ctx() -> Result<LorentzCtx> {
        let settings = UVgenerationSettings {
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
        };
        Ok(LorentzCtx::new(&settings, &load_generic_model("scalars"))?)
    }

    fn s(name: &str) -> Atom {
        Atom::var(symbol!(format!("regrouping_sign::{name}")))
    }

    fn mk4(label: &str) -> Atom {
        Minkowski {}.to_symbolic([Atom::num(4), s(label)])
    }

    fn p(n: i64, label: &str) -> Atom {
        function!(GS.emr_mom, n, mk4(label))
    }

    fn lc(a: &str, b: &str, c: &str, e: &str) -> Atom {
        function!(*EPSILON_SYMBOL, mk4(a), mk4(b), mk4(c), mk4(e))
    }

    /// The BMHV algebra, dot products, canonical dummies, `d -> 4 - 2 eps`,
    /// `dh -> -2 eta`, expanded: zero exactly when the value is zero.
    fn canon(value: &Atom) -> Result<Atom> {
        let spaces = BmhvSpaces::new(GS.dim, symbol!("UFO::dh")).map_err(|e| eyre!("{e}"))?;
        let algebra = AlgebraSettings {
            gamma: Some(GammaSimplifySettings::canonical().with_scheme(GammaScheme::Bmhv(spaces))),
            epsilon: true,
            ..Default::default()
        };
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let reduced = SymbolicTensor::infer_indexed(cooking.try_cook(value.expand().as_view())?)?
            .simplify_algebra(&algebra)?
            .to_dots()?
            .canonize()?;
        let reduced = Integrated::dimensionally_regularized(
            &cooking.uncook(reduced.expression().as_view()).expand(),
        );
        Ok(reduced
            .replace(Atom::var(symbol!("UFO::dh")))
            .with(Atom::num(-2) * Atom::var(symbol!("UFO::eta")))
            .expand())
    }

    /// The algebra of the base, on the whole value in one call.
    fn one_call(ctx: &LorentzCtx, value: &Atom) -> Result<Atom> {
        let LorentzKind::Bmhv(bmhv) = &ctx.kind else {
            return Err(eyre!("not the BMHV scheme"));
        };
        let reduced =
            Integrated::reduce_integrated_numerator_with(value, &bmhv.integrated_algebra())?;
        Ok(bmhv.tag_hatted_cycles(&reduced))
    }

    /// `value` is one structure after the regrouping, and the regrouped
    /// algebra equals the one-call algebra.
    fn merged_with_its_sign(ctx: &LorentzCtx, name: &str, value: Atom) -> Result<()> {
        let structures = collect_structures(&value);
        assert_eq!(
            structures.len(),
            1,
            "{name}: not merged into one structure: {structures:?}"
        );
        let regrouped = ctx.after_integration(value.clone())?;
        let whole = one_call(ctx, &value)?;
        assert!(
            !canon(&whole)?.is_zero(),
            "{name}: a zero value cannot show a sign"
        );
        let difference = canon(&(&regrouped - &whole))?;
        assert!(
            difference.is_zero(),
            "{name}: the regrouped value differs from the one-call algebra by {difference}"
        );
        Ok(())
    }

    #[test]
    fn bmhv_regrouping_keeps_the_sign_of_an_odd_levi_civita_relabelling() -> Result<()> {
        test_initialise()?;
        let ctx = ctx()?;
        let (a, b) = (s("a"), s("b"));
        // One Levi-Civita, the summed labels of the second monomial an odd
        // permutation of the first's: the coefficient of the merged structure
        // is a - b, not a + b.
        merged_with_its_sign(
            &ctx,
            "one Levi-Civita",
            &a * lc("mu", "v1", "v2", "v3") * p(3, "v1") * p(4, "v2") * p(5, "v3")
                + &b * lc("mu", "w2", "w1", "w3") * p(3, "w1") * p(4, "w2") * p(5, "w3"),
        )?;
        // A contracted pair: eps.eps against eps(w1, w2, ..) eps(w2, w1, ..),
        // 24 a - 24 b.
        merged_with_its_sign(
            &ctx,
            "a pair of Levi-Civita tensors",
            &a * lc("v1", "v2", "v3", "v4") * lc("v1", "v2", "v3", "v4")
                + &b * lc("w1", "w2", "w3", "w4") * lc("w2", "w1", "w3", "w4"),
        )?;
        Ok(())
    }
}
