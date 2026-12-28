//! One name for two sums in a row of a vacuum table. `parse_table` takes two parts of a row by themselves and writes each
//! as a scalar: a square `Q(1, x)^2` as `Q1.Q1`, and the loop momenta as their scalar products. If `x` stands elsewhere in
//! the row, that is one reading of several: `Q1(x)^2 Q2(x) Q3(x)` is also what `Q1.Q2 Q1.Q3` with one name becomes.
//!
//! The row is asked as the reduction wrote it, and again behind the names that are restored in it. For the second question
//! the restore of the planted texts gives one name to two sums that had two.

use eyre::{Result, eyre};
use idenso::tensor::inference::TensorInferenceError;
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{Minkowski, RepName},
};
use symbolica::{
    atom::{Atom, AtomCore, FunctionBuilder},
    function, symbol,
};
use vakint::{TensorReductionMethod, VakintExpression, VakintSettings, VakintTerm};

use super::{
    ParsedTable, PipelineSizes, TENSOR_MEMO, aliased_expression, collect, contract,
    contracted_coefficients, parse_table, reduced_table, slots_symbol, table_label,
};
use crate::{
    initialisation::test_initialise,
    utils::{self, GS},
    uv::{
        UVgenerationSettings,
        approx::integrated::Integrated,
        evaluation::RootChannels,
        index_guards::{Watch, counts, pending},
        index_guards_tests::refused,
        index_squares_tests::number,
        open_contractions_tests::direct,
        open_places_tests::{Case, algebra, check, full, name, q},
    },
};

/// The sum that the parsed rows of `row` stand for, slot `i` contracted with `Q(91 + i)`.
fn read_back(row: &Atom, slots: usize) -> Result<Atom> {
    restored(row, slots, false)
}

/// [`read_back`], the second name written as the first by the restore if `joined`.
fn restored(row: &Atom, slots: usize, joined: bool) -> Result<Atom> {
    let restore = |value: Atom| match joined {
        true => value.replace(name(2)).with(name(1)),
        false => value,
    };
    let table = parse_table(row, slots, 2, &restore, symbol!("UFO::dh"))?;
    Ok(sum_of(&table))
}

/// The scalar product of the loop momenta `i` and `j` is `kk(i, j)`.
fn sum_of(table: &ParsedTable) -> Atom {
    let head = symbol!("table_rows_tests::kk");
    table.terms.iter().fold(Atom::Zero, |sum, term| {
        let arguments = term.args.iter().zip(91..);
        let scalars = term.exponents.iter();
        let value = arguments.fold(&term.coefficient * &term.objects, |all, (label, n)| {
            all * q(n, full(label))
        });
        sum + scalars.fold(value, |all, ((i, j), n)| {
            all * function!(head, *i, *j).pow(*n)
        })
    })
}

const ROW: &str = "names of a table row";

#[test]
fn one_name_for_two_sums_in_a_row_of_a_table() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let s = &vakint::symbols::S;
    let v = |n: i64, i: i64| q(n, full(&name(i)));
    let k = |n: i64, i: i64| function!(s.k, n, full(&name(i)));
    let slot = |i: i64| function!(slots_symbol(), full(&name(i)));
    let second = |one: bool| if one { 1 } else { 2 };
    check(&[
        Case::new(
            "a square, its label in two other vectors",
            ROW,
            &read,
            |one| {
                read_back(
                    &(v(1, 1) * v(2, 1) * v(1, second(one)) * v(3, second(one))),
                    0,
                )
            },
        ),
        Case::new(
            "a square, its label in a vector and in a slot",
            ROW,
            &read,
            |one| {
                read_back(
                    &(v(1, 1) * v(2, 1) * v(1, second(one)) * slot(second(one))),
                    1,
                )
            },
        ),
        Case::new(
            "a square, its label in a vector and in a metric",
            ROW,
            &read,
            |one| {
                let metric = function!(ETS.metric, full(&name(second(one))), full(&name(3)));
                read_back(
                    &(v(1, 1) * v(2, 1) * v(1, second(one)) * metric * v(3, 3)),
                    0,
                )
            },
        ),
        Case::new("two squares with one label", ROW, &read, |one| {
            read_back(
                &(v(1, 1) * v(2, 1) * v(1, second(one)) * v(2, second(one))),
                0,
            )
        }),
        Case::new("a square and its label once more", ROW, &read, |_| {
            read_back(&(v(1, 1).pow(2) * v(2, 1)), 0)
        })
        .without_a_value(),
        Case::new("a square and its label in a slot", ROW, &read, |_| {
            read_back(&(v(1, 1).pow(2) * slot(1)), 1)
        })
        .without_a_value(),
        Case::new("a fourth power", ROW, &read, |one| {
            read_back(&(v(1, 1).pow(2) * v(1, second(one)).pow(2)), 0)
        }),
        Case::new(
            "a scalar product of loop momenta and a square with one label",
            ROW,
            &read,
            |one| read_back(&(k(1, 1) * k(2, 1) * v(1, second(one)).pow(2)), 0),
        ),
        // with two labels a loop momentum stands outside a scalar product, and the row is refused
        Case::new(
            "two loop momenta contracted with vectors by one label",
            ROW,
            &read,
            |_| read_back(&(k(1, 1) * v(1, 1) * k(2, 1) * v(2, 1)), 0),
        )
        .without_a_value(),
        // every name twice: the row is right, but its loop momentum is no scalar product
        Case::new(
            "a loop momentum contracted with a vector",
            "loop momenta of a table",
            &read,
            |_| read_back(&(k(1, 1) * v(1, 1)), 0),
        )
        .without_a_value(),
    ])
}

/// The other reader of a table, for one with more slots than the threshold.
#[test]
fn one_name_for_two_sums_in_a_row_that_is_contracted() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let s = &vakint::symbols::S;
    let head = symbol!("table_rows_tests::kk");
    let v = |n: i64, i: i64| q(n, full(&name(i)));
    let k = |n: i64, i: i64| function!(s.k, n, full(&name(i)));
    let slot = |i: i64| function!(slots_symbol(), full(&name(i)));
    let second = |one: bool| if one { 1 } else { 2 };
    let read_back = |row: Atom, slots: usize| -> Result<Atom> {
        let parts = contract(&row, slots, &Atom::num(1), &|value| value)?;
        Ok(parts.iter().fold(Atom::Zero, |sum, (loops, value)| {
            // the loop momenta leave the row, their names with them
            let loops = match loops == &Atom::num(1) {
                true => Atom::num(1),
                false => Atom::var(head),
            };
            sum + loops * value
        }))
    };
    check(&[
        Case::new("loop momenta and a square", ROW, &read, |one| {
            read_back(k(1, 1) * k(2, 1) * v(1, second(one)).pow(2), 0)
        }),
        Case::new("two scalar products", ROW, &read, |one| {
            read_back(v(1, 1) * v(2, 1) * v(3, second(one)) * v(4, second(one)), 0)
        }),
        Case::new("a square and its label in a slot", ROW, &read, |_| {
            read_back(v(1, 1).pow(2) * slot(1), 1)
        })
        .without_a_value(),
    ])
}

/// Two rows are two terms: a name may stand in both, and each row is asked by itself.
#[test]
fn one_name_in_two_rows_of_a_table_is_right() -> Result<()> {
    test_initialise()?;
    let v = |n: i64, i: i64| q(n, full(&name(i)));
    let table = v(1, 1).pow(2) * v(2, 2) * v(3, 2) + v(4, 1) * v(5, 1) * v(6, 2).pow(2);
    let watch = Watch::start("G");
    read_back(&table, 0)?;
    for place in [ROW, "names of a restored row"] {
        let silent = counts().silent[place].clone();
        assert_eq!((silent.asked, silent.refused), (2, 0), "{place}");
    }
    watch.finish()?;
    Ok(())
}

#[test]
fn one_name_for_two_sums_behind_the_restored_names_of_a_row() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    let read = algebra(&lorentz);
    let v = |n: i64, i: i64| q(n, full(&name(i)));
    let slot = |i: i64| function!(slots_symbol(), full(&name(i)));
    check(&[
        Case::new(
            "a square, its label in two other vectors",
            "squares of a table",
            &read,
            |one| restored(&(v(1, 1).pow(2) * v(2, 2) * v(3, 2)), 0, one),
        ),
        // the restored names make a third power of it, and no square is taken out
        Case::new(
            "a square, its label in the same vector and another",
            "names of a restored row",
            &read,
            |one| restored(&(v(1, 1).pow(2) * v(1, 2) * v(3, 2)), 0, one),
        ),
        // the names of the slots are not restored
        Case::new(
            "a square with the name of a slot",
            "squares of a table",
            &read,
            |one| restored(&(slot(1) * v(1, 2).pow(2)), 1, one),
        ),
        Case::new("two squares", "squares of a table", &read, |one| {
            restored(&(v(1, 1).pow(2) * v(2, 2).pow(2)), 0, one)
        }),
        Case::new("a fourth power", "names of a restored row", &read, |one| {
            restored(&(v(1, 1).pow(2) * v(1, 2).pow(2)), 0, one)
        }),
        Case::new(
            "two scalar products of four vectors",
            "names of a restored row",
            &read,
            |one| restored(&(v(1, 1) * v(2, 1) * v(3, 2) * v(4, 2)), 0, one),
        ),
        Case::new(
            "a slot and a scalar product",
            "names of a restored row",
            &read,
            |one| restored(&(slot(1) * v(1, 2) * v(2, 2)), 1, one),
        ),
    ])
}

/// A finished row of a table with bare labels, `p1(x) p2(x)`, times a prefactor that writes `p1.p3` with a label too.
/// The scalar products of a prefactor get the labels from 62001 on, those of a table the ones from 60001 on. The row
/// is planted among the stored tables. With two slots the prefactor is worked out by itself first, and one label in
/// both does no harm. With six slots the two are multiplied, and the algebra refuses `p1(x)^2 p2(x) p3(x)`, as `x`
/// stands more than twice in it. With the label of a table the value is right in both.
/// A control: the value and the refusal are those of older checks.
#[test]
fn one_label_in_a_row_of_a_table_and_in_its_prefactor() -> Result<()> {
    test_initialise()?;
    let lorentz = direct()?;
    // the fast reduction, which is the default, does not ask the stored tables
    let settings = VakintSettings {
        tensor_reduction_method: TensorReductionMethod::AlphaLoop,
        ..Default::default()
    };
    let s = &vakint::symbols::S;
    let p = |n: i64| function!(s.p, n);
    let bare = |n: i64, label: i64| function!(s.p, n, function!(s.dot_dummy_ind, label));
    let compact = |n: i64| q(n, Minkowski {}.new_rep(GS.dim).to_symbolic([]));
    let dot = |a: i64, b: i64| function!(SPENSO_TAG.dot, compact(a), compact(b));
    for (slots, label, is_right) in [
        (2, 62_001, true),
        (2, 60_001, true),
        (6, 60_001, true),
        (6, 62_001, false),
    ] {
        let what = format!("{slots} slots, the row with the label {label}");
        // k(x0) k(x1) .. q10(x0) q11(x1) .. p1.p3
        let numerator = (0..slots).fold(function!(s.dot, p(1), p(3)), |all, i| {
            let slot = full(&name(i));
            all * function!(s.k, 1, &slot) * q(10 + i, slot)
        });
        // an integral of its own for each case, as the tables are stored by it
        let integral = function!(symbol!("table_rows_tests::integral"), slots, label);
        let vectors: Vec<(String, i64)> = Vec::new();
        let expression = VakintExpression(vec![VakintTerm {
            integral: integral.clone(),
            numerator,
            vectors: vectors.clone(),
        }]);
        let collected = collect(&expression)?;
        let (loop_part, _, prefactor) = &collected[0].groups[0];
        let written = prefactor.to_canonical_string();
        for part in [bare(1, 62_001), bare(3, 62_001)] {
            assert!(written.contains(&part.to_canonical_string()), "{written}");
        }
        // the slots in pairs, times p1(x) p2(x); the key is that of `reduced_table`
        let row = (0..slots)
            .fold(FunctionBuilder::new(slots_symbol()), |row, i| {
                row.add_arg(full(&table_label(i / 2)))
            })
            .finish()
            * bare(1, label)
            * bare(2, label);
        let key = format!(
            "{}|{:?}|{}|{}",
            integral.to_canonical_string(),
            vectors,
            slots,
            loop_part.to_canonical_string()
        );
        TENSOR_MEMO.lock().unwrap().insert(key, row);

        let watch = Watch::start("G");
        let sizes = &mut PipelineSizes::default();
        let terms = contracted_coefficients(
            utils::vakint()?,
            &settings,
            &expression,
            &|value| Integrated::restore_numerator(value, 0),
            &lorentz,
            0,
            sizes,
        )?;
        // over the threshold of five slots the two are multiplied first
        assert_eq!(sizes.routed_present, usize::from(slots > 5), "{what}");
        let channels = &mut RootChannels::default();
        let made = aliased_expression(terms, &lorentz, sizes, 2, channels);
        if !is_right {
            let error = made.map(drop).expect_err(&what);
            println!("row and prefactor | {what} | {error:#}");
            let refusal = error.downcast_ref::<TensorInferenceError>();
            let refusal = refusal.map(ToString::to_string).unwrap_or_default();
            assert!(
                refusal.contains("occurs on more than two compatible"),
                "{what}: {error:#}"
            );
            continue;
        }
        let (value, aliases) = made?;
        let value = Atom::from(value).replace(integral).with(Atom::num(1));
        let value = Integrated::restore_numerator(aliases.restore(&value, 2)?, 0);
        println!("row and prefactor | {what} | {value}");
        watch.finish()?;
        // each pair of slots joins two of the momenta q
        let right = (0..slots / 2).fold(dot(1, 2) * dot(1, 3), |all, i| {
            all * dot(10 + 2 * i, 11 + 2 * i)
        });
        assert_eq!(number(&value)?, number(&right)?, "{what}: {value}");
    }
    Ok(())
}

/// An index in the denominator of a loop tensor is refused by name before the reduction contracts anything, and no table
/// is stored: `(3 k.p + 5 k.p)^-1` with names of its own for each scalar product, and `(c + k.p)^-1` beside a sum with
/// the name of that scalar product. Beside them `k(x) k(y)`, whose table is `g(x, y) k.k / D`.
#[test]
fn an_index_in_a_denominator_is_refused_before_a_table_is_made() -> Result<()> {
    test_initialise()?;
    let settings = UVgenerationSettings::default().vakint.true_settings();
    let integral = vakint::vakint_parse!("topo(I1L(muvsq,1))").map_err(|error| eyre!("{error}"))?;
    let s = &vakint::symbols::S;
    let k = |i: i64| function!(s.k, 1, full(&name(i)));
    let sum = |i: i64| k(i) * function!(s.p, 1, full(&name(i)));
    let table = |loop_part: &Atom, slots| {
        let vakint = utils::vakint()?;
        reduced_table(vakint, &settings, &integral, &[], loop_part, slots).map(|(_, table)| table)
    };
    let c = Atom::var(symbol!("table_rows_tests::c"));
    for wrong in [
        (sum(1) * 3 + sum(2) * 5).pow(-1),
        (c + sum(1)).pow(-1) * sum(1),
    ] {
        let _watch = Watch::start("G");
        let before = TENSOR_MEMO.lock().unwrap().len();
        let (guard, _, _, label, _) = refused(table(&wrong, 0));
        assert_eq!(guard, "index in a denominator, reduced_table", "{wrong}");
        let below = idenso::copies::in_a_denominator(wrong.as_view());
        assert_eq!(Some(label), below.map(|slot| slot.to_canonical_string()));
        assert!(pending().is_err());
        assert_eq!(TENSOR_MEMO.lock().unwrap().len(), before, "{wrong}");
    }

    let watch = Watch::start("G");
    let numerator = k(1) * k(2) * q(10, full(&name(1))) * q(11, full(&name(2)));
    let collected = collect(&VakintExpression(vec![VakintTerm {
        integral: integral.clone(),
        numerator,
        vectors: Vec::new(),
    }]))?;
    let (loop_part, slots, _) = &collected[0].groups[0];
    assert_eq!(*slots, 2);
    let row = table(loop_part, *slots)?;
    let restore = |value| Integrated::restore_numerator(value, 0);
    let read = sum_of(&parse_table(&row, 2, 1, &restore, symbol!("UFO::dh"))?);
    println!("table | {row} | {read}");
    // slot i is contracted with `Q(91 + i)`
    let dimension = Atom::num(4) - Atom::var(GS.dim_epsilon) * 2;
    let kk = function!(symbol!("table_rows_tests::kk"), 1, 1);
    let by_hand = q(91, full(&name(1))) * q(92, full(&name(1))) * kk / dimension;
    let left = number(&read)? - number(&by_hand)?;
    assert!(left.expand().together().is_zero(), "{read}: {left}");
    watch.finish()
}
