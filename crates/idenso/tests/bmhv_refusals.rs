//! Three kinds of text that a pass of the BMHV scheme must not turn into another value without a word: the data of a
//! declared scalar, a free hatted end without a name, and a denominator that may vanish in four dimensions; and a few texts
//! beside them. Each row has the value worked out by hand, or the error by name that stands in its place.
//!
//! `d = 4 + dh`; `PB`, `PH` are the projectors onto the barred and the hatted space, `f` is an open port in `d` without an
//! index, `u` one in `dh`. `P` is [`BmhvSpaces::physical_projection`], `A` is `simplify_algebra`, `A P` is `A` and then `P`;
//! `T` is `evaluate_closed_traces`, `D` declares `p` four-dimensional, and `E` is `embed_in_full_space` of `p`.

use idenso::dirac::{AGS, BMHV, BmhvSpaces, GammaScheme, GammaSimplifySettings};
use idenso::tensor::{AlgebraSettings, SymbolicTensor};
use idenso::{bis, coad, cof, color_cas};
use spenso::network::{library::symbolic::ETS, tags::SPENSO_TAG};
use spenso::structure::{
    abstract_index::AIND_SYMBOLS,
    partial::PartialStructure,
    representation::{Minkowski, RepName},
};
use symbolica::atom::{Atom, AtomCore, FunctionBuilder, Symbol};
use symbolica::{function, symbol};

const NO_NAME: &str = "has a hatted end without a name";
const DATA: &str = "does not read the data of the scalar";
const INDEX: &str = "they are a label and no operands";
const WORD: &str = "which the algebra opens without an index";
const NO_VALUE: &str = "may have no value behind the physical projection";
const INSIDE: &str = "to zero inside";
const NOT_ALONE: &str = "is not an argument of its own";
const STILL_SUMMED: &str = "is still summed";

fn d() -> Atom {
    Atom::var(symbol!("bmhv_refusals::d"))
}
fn dh() -> Atom {
    Atom::var(symbol!("bmhv_refusals::dh"))
}
fn four() -> Atom {
    Atom::num(4)
}
fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!("bmhv_refusals::d"), symbol!("bmhv_refusals::dh")).unwrap()
}
fn name(name: &str) -> Atom {
    Atom::var(symbol!(&format!("bmhv_refusals::{name}")))
}
/// `mink(dimension, name)`
fn slot(dimension: Atom, index: &str) -> Atom {
    Minkowski {}.to_symbolic([dimension, name(index)])
}
/// `mink(dimension, cind(n))`: a fixed component
fn fixed(dimension: Atom, n: i64) -> Atom {
    Minkowski {}.to_symbolic([dimension, function!(AIND_SYMBOLS.cind, Atom::num(n))])
}
/// `mink(dimension)`: an open port without an index
fn port(dimension: Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension])
}
fn head(vector: &str) -> Symbol {
    SPENSO_TAG.rank_one_tensor_symbol(&format!("bmhv_refusals::{vector}"))
}
/// `p(at)`: `at` a slot, or a port for the compact vector
fn v(vector: &str, at: Atom) -> Atom {
    FunctionBuilder::new(head(vector)).add_arg(at).finish()
}
/// `h(value)` of a function that is not declared as anything
fn h(value: Atom) -> Atom {
    function!(symbol!("bmhv_refusals::h"), value)
}
fn dot(left: &Atom, right: &Atom) -> Atom {
    FunctionBuilder::new(SPENSO_TAG.dot)
        .add_arg(left)
        .add_arg(right)
        .finish()
}
/// the scalar product of two vectors, both compact in `dimension`
fn product(left: &str, right: &str, dimension: Atom) -> Atom {
    dot(
        &v(left, port(dimension.clone())),
        &v(right, port(dimension)),
    )
}
fn hat(a: &Atom, b: &Atom) -> Atom {
    function!(BMHV.hat, a, b)
}
fn bar(a: &Atom, b: &Atom) -> Atom {
    function!(BMHV.bar, a, b)
}
fn g(a: &Atom, b: &Atom) -> Atom {
    ETS.metric_literal(a, b)
}
/// a word of one letter `PH(in, out)` with these ends
fn word(head: Symbol, ends: &[Atom]) -> Atom {
    let letter = function!(
        BMHV.hat,
        Atom::var(SPENSO_TAG.chain_in),
        Atom::var(SPENSO_TAG.chain_out)
    );
    FunctionBuilder::new(head)
        .add_args(ends)
        .add_arg(letter)
        .finish()
}
/// a declared scalar with `data`
fn label(data: Atom) -> Atom {
    FunctionBuilder::new(symbol!("bmhv_refusals::F"; Scalar))
        .add_arg(data)
        .finish()
}

/// What a row has to give.
enum Wanted {
    /// this text, up to a multiplication
    Value(Atom),
    /// this scalar, compared after `to_dots` on both sides
    Dots(Atom),
    /// an error with these words
    Error(&'static str),
}
use Wanted::{Dots, Error, Value};

type Tensor = SymbolicTensor<PartialStructure>;

/// `text` through the steps of `way`: `infer` alone, or some of `A P T D E`; with `declared` in front, the text is no scalar
/// found by `infer` but one that is declared.
fn run(way: &str, text: &Atom) -> Result<Atom, String> {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::default().with_scheme(GammaScheme::Bmhv(spaces()))),
        epsilon: true,
        ..Default::default()
    };
    let infer =
        |text: &Atom| SymbolicTensor::infer(text.clone()).map_err(|error| error.to_string());
    let mut steps = way.split(' ');
    let mut tensor: Tensor = if way.starts_with("declared ") {
        steps.next();
        let scalar = infer(&Atom::num(1))?.structure().clone();
        SymbolicTensor::from_declared_parts(text.clone(), scalar)
            .map_err(|error| error.to_string())?
    } else {
        infer(text)?
    };
    for step in steps {
        tensor = match step {
            "infer" => tensor,
            "A" => tensor
                .simplify_algebra(&settings)
                .map_err(|error| error.to_string())?,
            "P" => spaces()
                .physical_projection(&tensor)
                .map_err(|error| error.to_string())?,
            "T" => {
                let traces = spaces().evaluate_closed_traces(&tensor, &settings, None);
                traces.map_err(|error| error.to_string())?
            }
            "D" => {
                let declared = spaces().declare_four_dimensional(&tensor, [head("p")]);
                declared.map_err(|error| error.to_string())?
            }
            "E" => {
                let embedded = spaces().embed_in_full_space(&tensor, [v("p", port(d()))]);
                embedded.map_err(|error| error.to_string())?
            }
            _ => panic!("no such step: {step}"),
        };
    }
    Ok(tensor.into_expression())
}

fn in_dots(value: &Atom) -> Option<Atom> {
    let tensor = SymbolicTensor::infer(value.clone()).ok()?;
    Some(tensor.to_dots().ok()?.into_expression().expand())
}

/// Every row is run; the test fails with the list of the rows that gave something else.
#[derive(Default)]
struct Rows {
    count: usize,
    other: Vec<String>,
}

impl Rows {
    fn row(&mut self, row: &str, way: &str, text: &Atom, wanted: &Wanted) {
        self.count += 1;
        let came = run(way, text);
        let right = match (&came, wanted) {
            (Ok(came), Value(value)) => (came - value).expand().is_zero(),
            (Ok(came), Dots(value)) => {
                let (came, value) = (in_dots(came), in_dots(value));
                came.is_some() && came == value
            }
            (Err(came), Error(phrase)) => came.contains(phrase),
            _ => false,
        };
        if !right {
            let wanted = match wanted {
                Value(value) | Dots(value) => value.to_string(),
                Error(phrase) => format!("an error with \"{phrase}\""),
            };
            self.other
                .push(format!("{row} | {way} | {came:?}, wanted {wanted}"));
        }
    }

    fn end(self, count: usize) {
        assert!(self.other.is_empty(), "{}", self.other.join("\n"));
        assert_eq!(self.count, count, "rows");
    }
}

/// `P` sets every external hatted object to zero. If the hatted end has no name, no object of the text shows it, and a term
/// that `P` would keep is refused: `PH(u,a) PH(a,u)`, summed over `a`, is the metric of the hatted space between two open
/// ends, not the number `dh`.
#[test]
fn a_hatted_end_without_a_name_is_refused_behind_the_projection() {
    let mut rows = Rows::default();
    let (f, u, bars) = (port(d()), port(dh()), port(four()));
    let a = slot(d(), "a");
    let (x, y) = (slot(dh(), "x"), slot(dh(), "y"));
    let (nu, nu4) = (slot(d(), "nu"), slot(four(), "nu"));
    let [i, j] = ["i", "j"].map(|end| bis!(4, name(end)));
    let tensor = SPENSO_TAG.tensor_symbol("bmhv_refusals::T");
    let p = v("p", nu4.clone());
    for way in ["P", "A P"] {
        for (row, text) in [
            ("PH(u,a) PH(a,u)", hat(&u, &a) * hat(&a, &u)),
            ("g(u,u)", g(&u, &u)),
            ("g(u,u) p(4,nu)", g(&u, &u) * &p),
            (
                "chain(f,f,PH)",
                word(SPENSO_TAG.chain, &[f.clone(), f.clone()]),
            ),
            (
                "chain(u,u,PH)",
                word(SPENSO_TAG.chain, &[u.clone(), u.clone()]),
            ),
            ("gamma(i,j,u)", function!(AGS.gamma, &i, &j, &u)),
            ("T(u,nu4)", function!(tensor, &u, &nu4)),
        ] {
            rows.row(row, way, &text, &Error(NO_NAME));
        }
        // the text shows the hatted object, and the term is zero
        for (row, text) in [
            ("PH(nu,u)", hat(&nu, &u)),
            ("PH(f,a) PH(a,f)", hat(&f, &a) * hat(&a, &f)),
            ("PH(f,f)", hat(&f, &f)),
            ("g(x,y)", g(&x, &y)),
            ("phat", v("p", u.clone())),
            // no term is left, and the interface has the two hatted ends
            (
                "g(x,y) - PH(a,x) PH(a,y)",
                g(&x, &y) - hat(&a, &x) * hat(&a, &y),
            ),
        ] {
            rows.row(row, way, &text, &Value(Atom::Zero));
        }
        // no hatted end: the metric of four dimensions, and closed cycles, which keep their number
        for (row, text) in [
            ("g(f,f)", g(&f, &f)),
            ("g(4,4)", g(&bars, &bars)),
            ("PB(f,f)", bar(&f, &f)),
        ] {
            rows.row(row, way, &text, &Value(g(&bars, &bars)));
        }
        rows.row(
            "trace(f,PH)",
            way,
            &word(SPENSO_TAG.trace, &[f.clone()]),
            &Value(dh()),
        );
        rows.row("PH(a,a)", way, &hat(&a, &a), &Value(dh()));
        rows.row(
            "PH(a,a) p(4,nu)",
            way,
            &(hat(&a, &a) * &p),
            &Value(dh() * &p),
        );
        rows.row(
            "trace(u,PH)",
            way,
            &word(SPENSO_TAG.trace, &[u.clone()]),
            &Error(STILL_SUMMED),
        );
    }
    rows.end(40);
}

/// The data of a declared scalar are a label: `F(PH(a,a))` and `F(dh)` are two scalars. The algebra and the projection
/// refuse data with an index: the contraction between the rules of the scheme reads them and would write `F(p(b))` for
/// `F(g(a,b) p(a))`; the closed traces refuse them too. The algebra leaves other data as they are; the projection refuses
/// those with a vector or a port of the full or the hatted space, which it would have to rewrite or to set to zero.
#[test]
fn the_data_of_a_scalar_are_a_label() {
    let mut rows = Rows::default();
    let (f, u) = (port(d()), port(dh()));
    let [a, b] = ["a", "b"].map(|index| slot(d(), index));
    let (x, y) = (slot(dh(), "x"), slot(dh(), "y"));
    let [(nu, nu4), (mu, mu4)] = ["nu", "mu"].map(|index| (slot(d(), index), slot(four(), index)));
    // each time a rule of the scheme or a step of the projection would turn the first data into the second
    let indexed = [
        ("PH(a,a), dh", hat(&a, &a), dh()),
        ("PH(a,b)^2, dh", hat(&a, &b).pow(2), dh()),
        (
            "PH(a,x) PH(a,y), g(x,y)",
            hat(&a, &x) * hat(&a, &y),
            g(&x, &y),
        ),
        (
            "PB(a,nu4) p(a), p(nu4)",
            bar(&a, &nu4) * v("p", a.clone()),
            v("p", nu4.clone()),
        ),
        ("g(a,b)^2, d", g(&a, &b).pow(2), d()),
        ("p(nu), p(nu4)", v("p", nu.clone()), v("p", nu4.clone())),
        ("PB(nu,mu), g(nu4,mu4)", bar(&nu, &mu), g(&nu4, &mu4)),
        (
            "g(a,b) p(a), p(b)",
            g(&a, &b) * v("p", a.clone()),
            v("p", b.clone()),
        ),
    ];
    // no index: a word of open ports, compact vectors, a component
    let others = [
        (
            "trace(f,PH), dh",
            word(SPENSO_TAG.trace, &[f.clone()]),
            dh(),
        ),
        (
            "p.qhat, phat.qhat",
            dot(&v("p", f), &v("q", u)),
            product("p", "q", dh()),
        ),
        ("phat.phat, 0", product("p", "p", dh()), Atom::Zero),
        ("p(0), 0", v("p", fixed(d(), 0)), Atom::Zero),
    ];
    for (has_index, texts) in [(true, indexed.to_vec()), (false, others.to_vec())] {
        for (row, first, second) in texts {
            let text = label(first) - label(second);
            rows.row(row, "infer", &text, &Value(text.clone()));
            for way in ["A", "T"] {
                let as_it_is = || Value(text.clone());
                rows.row(
                    row,
                    way,
                    &text,
                    &if has_index { Error(INDEX) } else { as_it_is() },
                );
            }
            rows.row(
                row,
                "P",
                &text,
                &Error(if has_index { INDEX } else { DATA }),
            );
        }
    }
    let text = label(hat(&a, &a)) * product("p", "q", d());
    rows.row("F(PH(a,a)) p.q", "infer", &text, &Value(text.clone()));
    rows.row("F(PH(a,a)) p.q", "A", &text, &Error(INDEX));
    // data without an object of the scheme, or with a barred vector
    for (row, text) in [
        ("F(dh)", label(dh())),
        ("F(pbar)", label(v("p", port(four())))),
    ] {
        rows.row(row, "A", &text, &Value(text.clone()));
        rows.row(row, "P", &text, &Value(text.clone()));
    }
    // the embedding of `p` leaves the full vector in the data, and the declaration, which would have to rewrite it, refuses
    let text = label(v("p", port(d())));
    rows.row("F(p)", "D", &text, &Error(NOT_ALONE));
    rows.row("F(p)", "E", &text, &Value(text.clone()));
    rows.row("F(p)", "D P", &text, &Error(NOT_ALONE));
    for (row, data) in [
        ("F(phat)", v("p", port(dh()))),
        ("F(pbar.qbar)", product("p", "q", four())),
    ] {
        rows.row(row, "E", &label(data), &Error(NOT_ALONE));
    }
    // `dot` is no such scalar
    rows.row(
        "p.q",
        "P",
        &product("p", "q", d()),
        &Value(product("p", "q", four())),
    );
    rows.end(60);
}

/// The algebra between the passes of the scheme opens a spinor word, or a trace of another space than the Lorentz one, also in
/// the data of a scalar and without an index: `F(trace(bis(4), gamma5))` became `F(0)`. Such data are refused. Every other
/// word without an index stays as it is, letter by letter, beside a trace that is taken.
#[test]
fn a_word_in_the_data_of_a_scalar_is_refused() {
    let mut rows = Rows::default();
    let ends = [SPENSO_TAG.chain_in, SPENSO_TAG.chain_out].map(Atom::var);
    let gamma5 = function!(AGS.gamma5, &ends[0], &ends[1]);
    let traced = spenso::trace!(bis!(4), &gamma5);
    let slash = |vector: &str| function!(AGS.gamma, &ends[0], &ends[1], v(vector, port(d())));
    let beside = spenso::trace!(bis!(4), slash("p"), slash("q"));
    let chain = |ends: Atom, letters: &[Atom]| {
        FunctionBuilder::new(SPENSO_TAG.chain)
            .add_arg(&ends)
            .add_arg(&ends)
            .add_args(letters)
            .finish()
    };
    for (row, first, second) in [
        ("trace(bis,g5), 0", traced.clone(), Atom::Zero),
        ("trace(bis), 4", spenso::trace!(bis!(4)), four()),
        (
            "chain(bis,bis,g5), 0",
            chain(bis!(4), &[gamma5]),
            Atom::Zero,
        ),
        ("bis, 4", bis!(4), four()),
        ("trace(cof(3)), 3", spenso::trace!(cof!(3)), Atom::num(3)),
        (
            "F(trace(bis,g5)), F(0)",
            label(traced.clone()),
            label(Atom::Zero),
        ),
    ] {
        let text = label(first) - label(second);
        for way in ["A", "T", "P", "A P"] {
            rows.row(row, way, &text, &Error(WORD));
        }
        rows.row(row, "A", &(&text * &beside), &Error(WORD));
    }
    // an index of a colour space is an index
    let index = coad!(8, name("c"));
    let text = label(function!(
        SPENSO_TAG.tensor_symbol("bmhv_refusals::T"),
        &index,
        &index
    ));
    for way in ["A", "T", "P"] {
        rows.row("T(c,c)", way, &text, &Error("hold the index"));
    }
    // outside of the data the trace has its value
    rows.row("trace(bis,g5)", "A", &traced, &Value(Atom::Zero));
    rows.row("trace(bis,g5)", "T", &traced, &Value(Atom::Zero));
    let barred = port(four());
    let [pbar, qbar] = ["p", "q"].map(|vector| v(vector, barred.clone()));
    let volume = FunctionBuilder::new(*idenso::epsilon::EPSILON_SYMBOL)
        .add_args(&["p", "q", "r", "s"].map(|vector| v(vector, barred.clone())))
        .finish();
    for (row, data) in [
        ("cas(2,cof(3))", color_cas!(2, cof!(3))),
        ("trace(mink(4))", spenso::trace!(&barred)),
        ("g(pbar,qbar)", g(&pbar, &qbar)),
        ("g(qbar,pbar) + 1", g(&qbar, &pbar) + 1),
        ("eps(pbar,qbar,rbar,sbar)^2", volume.pow(2)),
    ] {
        let text = label(data);
        // a matrix in `d` is the sum of its barred and its hatted part, and the trace over a barred and a hatted one is
        // zero: tr(pslash qslash) = 4 (pbar.qbar + phat.qhat)
        let barred_part = Atom::num(4) * product("p", "q", four()) * &text;
        let whole = Atom::num(4) * product("p", "q", dh()) * &text + &barred_part;
        rows.row(row, "A", &text, &Value(text.clone()));
        rows.row(row, "A", &(&text * &beside), &Dots(whole.clone()));
        rows.row(row, "T", &(&text * &beside), &Dots(whole));
        rows.row(row, "A P", &(&text * &beside), &Dots(barred_part));
    }
    // Two open places of the shared contraction, which goes into the data of a scalar. A repair changes what follows. It
    // writes the Lorentz chain without a letter as the metric of its two ends: equal as a tensor, but another label.
    let (text, metric) = (
        label(chain(barred.clone(), &[])),
        label(g(&barred, &barred)),
    );
    for way in ["A", "P"] {
        rows.row("chain(mink(4),mink(4))", way, &text, &Value(metric.clone()));
    }
    rows.end(57);
    // And it takes one number in two components for a summed index: `p(0) q(0)` becomes `p.q`, in one of its spellings.
    // Outside of the data `infer` refuses a component with a representation.
    let components = v("p", fixed(four(), 0)) * v("q", fixed(four(), 0));
    assert!(run("infer", &components).is_err());
    let contracted = [
        label(v("p", qbar.clone())),
        label(v("q", pbar.clone())),
        label(product("p", "q", four())),
    ];
    for way in ["A", "P"] {
        let came = run(way, &label(components.clone()));
        assert!(
            came.as_ref().is_ok_and(|came| contracted.contains(came)),
            "p(4,0) q(4,0) | {way} | {came:?}"
        );
    }
}

/// `L(n)`, the trace of nothing over `n` dimensions, is `n`. The projection writes 4 for the `d` of every slot, and read
/// behind that `L(d) - L(4)` would be zero; it is `d - 4`.
#[test]
fn the_trace_of_nothing_keeps_its_dimension() {
    let mut rows = Rows::default();
    let l = |dimension: Atom| spenso::trace!(port(dimension));
    for (row, text, reduced, projected) in [
        ("L(d)", l(d()), d(), d()),
        ("L(4)", l(four()), four(), four()),
        ("L(dh)", l(dh()), dh(), dh()),
        ("L(d)-L(4)", l(d()) - l(four()), d() - 4, d() - 4),
        ("L(d)^2", l(d()).pow(2), d().pow(2), d().pow(2)),
        ("1/L(d)", l(d()).pow(-1), d().pow(-1), d().pow(-1)),
        (
            "(L(d)-L(4)) p.q",
            (l(d()) - l(four())) * product("p", "q", d()),
            (d() - 4) * product("p", "q", d()),
            (d() - 4) * product("p", "q", four()),
        ),
    ] {
        rows.row(row, "A", &text, &Dots(reduced));
        for way in ["P", "A P"] {
            rows.row(row, way, &text, &Dots(projected.clone()));
        }
    }
    rows.end(21);
}

/// A vector that is declared four-dimensional, or written through its full components, in the data of a scalar. The
/// declaration refuses what it would have to rewrite there, `F(phat.phat)` is not `F(0)`. The embedding leaves full vectors
/// as they are, also in a sum, and refuses the vectors of a subspace, with an index or without.
#[test]
fn a_selected_vector_in_the_data_of_a_scalar() {
    let mut rows = Rows::default();
    let compact = |vector: &str, dimension: Atom| v(vector, port(dimension));
    let [full, barred, hatted] = [d(), four(), dh()].map(|dimension| product("p", "p", dimension));
    for (row, text) in [
        (
            "F(phat.phat) - F(0)",
            label(hatted.clone()) - label(Atom::Zero),
        ),
        (
            "F(p.p) - F(pbar.pbar)",
            label(full.clone()) - label(barred.clone()),
        ),
        ("F(phat)", label(compact("p", dh()))),
        ("F(p(mu))", label(v("p", slot(d(), "mu")))),
        ("F(p(dh,x))", label(v("p", slot(dh(), "x")))),
        ("F(PH(f,p))", label(hat(&port(d()), &compact("p", d())))),
        ("F(p.p) q.q", label(full.clone()) * product("q", "q", d())),
    ] {
        rows.row(row, "D", &text, &Error(NOT_ALONE));
        rows.row(row, "D A", &text, &Error(NOT_ALONE));
    }
    for (row, text) in [
        ("F(pbar.pbar)", label(barred.clone())),
        ("F(q.q)", label(product("q", "q", d()))),
        ("F(qhat.qhat)", label(product("q", "q", dh()))),
    ] {
        rows.row(row, "D", &text, &Value(text.clone()));
    }
    rows.row("phat.phat", "D", &hatted, &Value(Atom::Zero));
    rows.row("p.p", "D", &full, &Value(barred));

    let sum = |dimension: Atom| compact("p", dimension.clone()) + compact("q", dimension);
    for (row, text) in [
        ("F(p+q)", label(sum(d()))),
        ("F(p+q) p.q", label(sum(d())) * product("p", "q", d())),
        ("F(2 p)", label(compact("p", d()) * 2)),
        ("F(p.p)^-1", label(full.clone()).pow(-1)),
        ("F(p(mu))", label(v("p", slot(d(), "mu")))),
        ("F(qhat)", label(compact("q", dh()))),
    ] {
        rows.row(row, "E", &text, &Value(text.clone()));
    }
    for (row, text) in [
        ("F(phat+qhat)", label(sum(dh()))),
        ("F(p(dh,x))", label(v("p", slot(dh(), "x")))),
        ("F(p(4,x))", label(v("p", slot(four(), "x")))),
        // a head that is not declared
        ("h(p+q)", h(sum(d()))),
    ] {
        rows.row(row, "E", &text, &Error(NOT_ALONE));
    }
    rows.end(29);
}

/// With `D = p.p`, `Bp = pbar.pbar` and `Hp = phat.phat`, `D - Bp` is `Hp`. A term with a hatted factor is dropped only if no
/// denominator of it holds a full or a hatted object, since that may vanish with the factor: `Hp/(D - Bp)` is one. Without
/// such a factor, a denominator with full and with barred objects is refused, `m/(D - Bp)`. No fraction is cancelled and no
/// denominator is worked out, so a few terms that have a value are refused too. What holds for a denominator holds for the
/// argument of a function that is not linear.
#[test]
fn a_denominator_that_may_vanish_in_four_dimensions_is_refused() {
    let mut rows = Rows::default();
    let [full, barred, hatted] = [d(), four(), dh()].map(|dimension| product("p", "p", dimension));
    let other = product("q", "q", dh());
    let (x, y, u) = (slot(dh(), "x"), slot(dh(), "y"), port(dh()));
    let open = v("p", x.clone());
    let (m, n) = (name("m"), name("n"));
    let difference = &full - &barred;
    let other_barred = product("q", "q", four());
    // `pbar.pbar` in another writing
    let metric = g(&v("p", port(four())), &v("p", port(four())));
    let invariant = color_cas!(2, cof!(3));
    for way in ["P", "A P"] {
        for (row, text) in [
            ("Hp/(D-Bp), which is 1", &hatted / &difference),
            (
                "Hp/(D-Bp+Hp), which is 1/2",
                &hatted / (&difference + &hatted),
            ),
            ("Hq/(D-Bp), without a value", &other / &difference),
            ("Hp/(D-Bp)^2, without a value", &hatted * difference.pow(-2)),
            ("phat(x)/(D-Bp), without a value", &open / &difference),
            ("Hp^2/(D-Bp), which is 0", hatted.pow(2) / &difference),
            ("Hp/(D-m), which is 0", &hatted / (&full - &m)),
            ("Hp (D-Bp)^-n", &hatted * difference.pow(-&n)),
            ("Hp h(D-Bp)", &hatted * h(difference.clone())),
            ("Hp F(D), which is 0", &hatted * label(full.clone())),
            ("m/(D-Bp), without a value", &m / &difference),
            (
                "m/(D-g(pbar,pbar)), without a value",
                &m / (&full - &metric),
            ),
            ("m (D-Bp)^-n", &m * difference.pow(-&n)),
            ("m h(D-Bp), which is m h(0)", &m * h(difference.clone())),
            ("m/(D+Bq), which is m/(Bp+Bq)", &m / (&full + &other_barred)),
        ] {
            rows.row(row, way, &text, &Error(NO_VALUE));
        }
        rows.row("Hq/Hp", way, &(&other / &hatted), &Error(INSIDE));
        // hatted ends in an argument, with and without a name
        rows.row("h(g(x,y))", way, &h(g(&x, &y)), &Error(INSIDE));
        rows.row("h(g(u,u))", way, &h(g(&u, &u)), &Error(NO_VALUE));
        // no full and no hatted object in the denominator or in the argument
        for (row, text) in [
            ("Hp/m", &hatted / &m),
            ("Hp/(m+1)", &hatted / (&m + Atom::num(1))),
            ("Hp/cas(2,cof(3))", &hatted / &invariant),
            ("Hp/Bp", &hatted / &barred),
            ("Hp h(Bp)", &hatted * h(barred.clone())),
            ("Hp F(dh)", &hatted * label(dh())),
        ] {
            rows.row(row, way, &text, &Value(Atom::Zero));
        }
        // no hatted factor
        rows.row("m/Bp", way, &(&m / &barred), &Value(&m / &barred));
        rows.row(
            "m/(D-m)",
            way,
            &(&m / (&full - &m)),
            &Value(&m / (&barred - &m)),
        );
        rows.row(
            "m h(D)",
            way,
            &(&m * h(full.clone())),
            &Value(&m * h(barred.clone())),
        );
    }
    rows.end(54);
}

/// A control: texts beside the three kinds, which have their value, or their refusal, without the repairs too.
#[test]
fn names_components_and_turned_ports_beside_them() {
    let mut rows = Rows::default();
    let slots = |index: &str| slot(d(), index);
    let compact = |vector: &str| v(vector, port(d()));
    let scalar = |left: &str, right: &str| product(left, right, d());
    // one name or two, summed in the brackets inside the arguments of two scalar products
    let bracket =
        |index: &str, constant: &str| v("p", slots(index)) * v("q", slots(index)) + name(constant);
    for (row, second, constant) in [
        ("two names", "b", "c1"),
        ("one name", "a", "c1"),
        ("one name, one constant", "a", "c2"),
    ] {
        let text = dot(&(bracket("a", "c2") * compact("k")), &compact("r"))
            * dot(&(bracket(second, constant) * compact("k")), &compact("s"));
        let value = (scalar("p", "q") + name("c2"))
            * (scalar("p", "q") + name(constant))
            * scalar("k", "r")
            * scalar("k", "s");
        rows.row(row, "A", &text, &Dots(value));
    }
    // `x` open in `d` and summed in 4: two indices with one name
    let bare = v("p", slots("x")) * v("r", slot(four(), "x")) * v("s", slot(four(), "x"));
    let closed = &bare * v("q", slots("x"));
    let two = v("k", slots("a")) + v("w", slots("a"));
    let (open, whole) = (
        v("p", slots("x")) * product("r", "s", four()),
        scalar("p", "q") * product("r", "s", four()),
    );
    rows.row("x open", "A", &bare, &Dots(open.clone()));
    rows.row("x closed", "A", &closed, &Dots(whole.clone()));
    rows.row(
        "x open, times a bracket",
        "A",
        &(&bare * &two),
        &Dots(open * &two),
    );
    rows.row(
        "x closed, times a bracket",
        "A",
        &(&closed * &two),
        &Dots(whole * &two),
    );
    // A fixed component in the square of a metric is not summed: `g(0,1)^2` is 0 and `g(0,a)^2` is 1, not `d`. No such text
    // comes in.
    let (i, j, a) = (fixed(d(), 0), fixed(d(), 1), slots("a"));
    for (way, both, one) in [
        (
            "P",
            "require one compact axis",
            "requires two compatible representation ports",
        ),
        (
            "A",
            "require one compact axis",
            "requires two compatible representation ports",
        ),
        (
            "declared P",
            "does not match its declared",
            "does not match its declared",
        ),
    ] {
        rows.row("g(0,1)^2", way, &g(&i, &j).pow(2), &Error(both));
        rows.row("g(0,a)^2", way, &g(&i, &a).pow(2), &Error(one));
    }
    // a turned port across a sum that is not multiplied out: `p(a) PH(b,a) (PH(c,b) + PB(c,b)) q(c)`
    let (b, c) = (slots("b"), slots("c"));
    let sum = hat(&c, &b) + bar(&c, &b);
    for (row, first, value, projected) in [
        ("PH first", hat(&b, &a), product("p", "q", dh()), Atom::Zero),
        (
            "PB first",
            bar(&b, &a),
            product("p", "q", four()),
            product("p", "q", four()),
        ),
    ] {
        let text = v("p", a.clone()) * &first * &sum * v("q", c.clone());
        rows.row(row, "A", &text, &Dots(value));
        rows.row(row, "A P", &text, &Dots(projected));
    }
    rows.end(17);
}
