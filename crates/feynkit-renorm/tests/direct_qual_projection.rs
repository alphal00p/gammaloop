//! The ONE function `P` on building-block text (`feynkit_renorm::direct_qual::keytext::project`, step Qb-4) against
//! Idenso's `BmhvSpaces::physical_projection` (the projection the engine's direct constant applies, term by term) on the
//! SAME objects: each object is written twice, as the key writer writes it (the `bmhv_blocks` building blocks: `pbar`,
//! `phat`, `gbar`, `ghat`, `PiBar`/`PiHat` embeddings of an open full index, barred and hatted scalar products and
//! slashed momenta, Dirac words on an open spinor line, Levi-Civita monomials) and in Idenso's tensor form (full slots
//! `mink(d, mu)`, the embeddings `PiBar(mink(d, mu), mink(4, x))`, `PiHat(..)`, compact and component vectors, gamma
//! matrices with explicit spinor ends, the Levi-Civita tensor with its four ports in one space, a full momentum in it
//! standing for its barred part as Idenso's rule has it). The full dimension is `gammalooprs::dim` and the hatted one `UFO::dh` on both
//! sides (the key form's symbols).
//!
//! Per monomial: `P` keeps it (as written) exactly when Idenso's projection keeps it (non-zero, and where written out
//! equal to the barred object), drops it exactly when Idenso's projection is zero, and refuses it by name where Idenso
//! refuses (`OpenDummy`: a summed hatted index between gamma matrices). Two objects the key writer never writes are
//! REFUSED by `P` although Idenso answers (a full slot outside a block, a bare `dh`): `P` never guesses. A sum of the
//! monomials is projected term by term by both (linearity).

use feynkit_renorm::direct_qual::keytext as kt;
use idenso::dirac::{AGS, BMHV, BmhvSpaces, LorentzSpace};
use idenso::epsilon::EPSILON_SYMBOL;
use idenso::representations::Bispinor;
use idenso::tensor::SymbolicTensor;
use spenso::network::library::symbolic::ETS;
use spenso::network::tags::SPENSO_TAG;
use spenso::structure::representation::{LibraryRep, Minkowski, RepName};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};
use symbolica::symbol;

use LorentzSpace::{Bar, Full, Hat};

const FULL: &str = "gammalooprs::dim";
const HAT: &str = "UFO::dh";

fn spaces() -> BmhvSpaces {
    BmhvSpaces::new(symbol!(FULL), symbol!(HAT)).unwrap()
}

fn dim(s: LorentzSpace) -> Atom {
    match s {
        Bar => Atom::num(4),
        Hat => Atom::var(symbol!(HAT)),
        Full => Atom::var(symbol!(FULL)),
    }
}

fn lab(n: &str) -> Atom {
    Atom::var(symbol!(&format!("qb4p::{n}")))
}

/// `mink(R, n)` in Idenso's form.
fn slot(s: LorentzSpace, n: &str) -> Atom {
    LibraryRep::from(Minkowski {}).to_symbolic([dim(s), lab(n)])
}

fn bis(n: &str) -> Atom {
    Bispinor {}.new_rep(4).to_symbolic([lab(n)])
}

fn vsym(name: &str) -> Symbol {
    SPENSO_TAG.rank_one_tensor_symbol(&format!("qb4p::{name}"))
}

/// The component `p(mink(R, n))`.
fn comp(name: &str, s: LorentzSpace, n: &str) -> Atom {
    FunctionBuilder::new(vsym(name)).add_arg(slot(s, n)).finish()
}

/// The compact vector `p(mink(R))`.
fn vector(name: &str, s: LorentzSpace) -> Atom {
    FunctionBuilder::new(vsym(name)).add_arg(LibraryRep::from(Minkowski {}).to_symbolic([dim(s)])).finish()
}

/// `PiBar(mink(d, full), mink(4, sub))` or `PiHat(mink(d, full), mink(dh, sub))`.
fn emb(bar: bool, full: &str, sub: &str) -> Atom {
    FunctionBuilder::new(if bar { BMHV.bar } else { BMHV.hat })
        .add_arg(slot(Full, full))
        .add_arg(slot(if bar { Bar } else { Hat }, sub))
        .finish()
}

fn gamma(i: &str, j: &str, lorentz: Atom) -> Atom {
    FunctionBuilder::new(AGS.gamma).add_arg(bis(i)).add_arg(bis(j)).add_arg(lorentz).finish()
}

fn proj(minus: bool, i: &str, j: &str) -> Atom {
    FunctionBuilder::new(if minus { AGS.projm } else { AGS.projp }).add_arg(bis(i)).add_arg(bis(j)).finish()
}

/// An open spinor line `i -> j` of chain factors (Idenso's chain form; a slashed compact momentum is `gamma!(p(mink(R)))`).
fn line(factors: Vec<Atom>) -> Atom {
    spenso::chain!(bis("i"), bis("j"); factors)
}

fn chain_proj(minus: bool) -> Atom {
    FunctionBuilder::new(if minus { AGS.projm } else { AGS.projp })
        .add_arg(Atom::var(SPENSO_TAG.chain_in))
        .add_arg(Atom::var(SPENSO_TAG.chain_out))
        .finish()
}

fn epsilon(args: [Atom; 4]) -> Atom {
    args.into_iter().fold(FunctionBuilder::new(*EPSILON_SYMBOL), |b, a| b.add_arg(a)).finish()
}

/// Every library symbol of the objects defined before any key text is parsed (a parse of a name defines it).
fn init() {
    let _ = (AGS.gamma, AGS.projm, AGS.projp, BMHV.bar, BMHV.hat, *EPSILON_SYMBOL, SPENSO_TAG.dot);
    let _ = ETS.metric_literal(slot(Bar, "init_a"), slot(Bar, "init_b"));
    let _ = gamma("init_i", "init_j", slot(Bar, "init_a")) * proj(true, "init_i", "init_j") * bis("init_i");
    let _ = epsilon([slot(Bar, "a"), slot(Bar, "b"), slot(Bar, "c"), slot(Bar, "e")]);
}

/// A key text (the key writer's form, names without attributes).
fn block(text: &str) -> Atom {
    Atom::parse(text, "qb4p", Default::default()).unwrap()
}

/// Idenso's projection, term by term (as the engine's `projected_constant` applies it).
fn idenso(o: &Atom) -> Result<Atom, String> {
    let e = o.expand();
    let terms: Vec<Atom> = match e.as_view() {
        AtomView::Add(a) => a.iter().map(|t| t.to_owned()).collect(),
        _ if e.is_zero() => Vec::new(),
        v => vec![v.to_owned()],
    };
    let mut out = Atom::Zero;
    for t in terms {
        let tensor = SymbolicTensor::infer(t).map_err(|e| format!("inference: {e}"))?;
        let p = spaces().physical_projection(&tensor).map_err(|e| format!("{e:?}"))?;
        out += p.into_expression();
    }
    Ok(out.expand())
}

fn canonical(a: &Atom) -> Atom {
    SymbolicTensor::infer(a.expand()).unwrap().canonize().unwrap().into_expression()
}

#[track_caller]
fn same(a: &Atom, b: &Atom) {
    assert!((canonical(a) - canonical(b)).expand().is_zero(), "\nactual:   {a}\nexpected: {b}");
}

/// The scalars of the fixtures' model: an allow-list of its couplings and parameters, its declared tag `eta`.
fn sc() -> kt::Scalars {
    kt::Scalars::new(["g", "g_s", "y_u", "gp"], Some("eta".to_owned()))
}

const MU: &str = "spenso::mink(gammalooprs::dim,qb4p::mu)";
const NU: &str = "spenso::mink(gammalooprs::dim,qb4p::nu)";

/// What both projections must do with one monomial.
enum Expect {
    /// Kept: `P` returns the text as written; Idenso's projection is non-zero (and equal to the given barred object).
    Keep(Option<Atom>),
    /// Dropped by both (Idenso: zero).
    Drop,
    /// Refused by both: `P` by this reason, Idenso by an error.
    RefuseBoth(&'static str),
    /// Refused by `P` by this reason where Idenso answers: an object the key writer never writes (`P` never guesses).
    RefuseP(&'static str),
}

fn cases() -> Vec<(&'static str, String, Atom, Expect)> {
    let g = |s: &str| format!("UFO::g^2*{s}");
    vec![
        // an open full vector: pbar + phat
        ("pbar^mu", g(&format!("gammalooprs::pbar(0,{MU})")), emb(true, "mu", "x") * comp("p", Bar, "x"), Expect::Keep(Some(comp("p", Bar, "mu")))),
        ("phat^mu", g(&format!("gammalooprs::phat(0,{MU})")), emb(false, "mu", "y") * comp("p", Hat, "y"), Expect::Drop),
        ("qbar^mu (an edge momentum)", g(&format!("gammalooprs::qbar(3,{MU})")), emb(true, "mu", "x") * comp("q", Bar, "x"), Expect::Keep(Some(comp("q", Bar, "mu")))),
        ("qhat^mu", g(&format!("gammalooprs::qhat(3,{MU})")), emb(false, "mu", "y") * comp("q", Hat, "y"), Expect::Drop),
        // a full metric between two open indices: gbar + ghat
        ("gbar^{mu nu}", g(&format!("gammalooprs::gbar({MU},{NU})")), emb(true, "mu", "x") * emb(true, "nu", "x"),
            Expect::Keep(Some(ETS.metric_literal(slot(Bar, "mu"), slot(Bar, "nu"))))),
        ("ghat^{mu nu}", g(&format!("gammalooprs::ghat({MU},{NU})")), emb(false, "mu", "y") * emb(false, "nu", "y"), Expect::Drop),
        // scalar products
        ("pbar.pbar pbar^mu", g(&format!("spenso::dot(gammalooprs::P(0,spenso::mink(4)),gammalooprs::P(0,spenso::mink(4)))*gammalooprs::pbar(0,{MU})")),
            ETS.metric_literal(vector("p", Bar), vector("p", Bar)) * emb(true, "mu", "x") * comp("p", Bar, "x"),
            Expect::Keep(Some(ETS.metric_literal(vector("p", Bar), vector("p", Bar)) * comp("p", Bar, "mu")))),
        ("phat.phat pbar^mu", g(&format!("spenso::dot(gammalooprs::P(0,spenso::mink(UFO::dh)),gammalooprs::P(0,spenso::mink(UFO::dh)))*gammalooprs::pbar(0,{MU})")),
            ETS.metric_literal(vector("p", Hat), vector("p", Hat)) * emb(true, "mu", "x") * comp("p", Bar, "x"), Expect::Drop),
        // Dirac words on an open spinor line (ends i, j)
        ("pbar-slash P- (an open line)",
            g("gammalooprs::P(0,spenso::mink(4,qb4p::s))*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(4,qb4p::s))*spenso::projm(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j))"),
            comp("p", Bar, "s") * gamma("i", "k", slot(Bar, "s")) * proj(true, "k", "j"), Expect::Keep(None)),
        ("phat-slash P- (an open line)",
            g("gammalooprs::P(0,spenso::mink(UFO::dh,qb4p::s))*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(UFO::dh,qb4p::s))*spenso::projm(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j))"),
            line(vec![idenso::gamma!(vector("p", Hat)), chain_proj(true)]), Expect::Drop),
        ("gammabar^mu through PiBar, P+ (an open line with an open vector index)",
            g(&format!("spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(4,qb4p::s))*spenso::PiBar({MU},spenso::mink(4,qb4p::s))*spenso::projp(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j))")),
            gamma("i", "k", slot(Bar, "s")) * emb(true, "mu", "s") * proj(false, "k", "j"),
            Expect::Keep(Some(gamma("i", "k", slot(Bar, "mu")) * proj(false, "k", "j")))),
        ("gammahat^mu through PiHat, P+",
            g(&format!("spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(UFO::dh,qb4p::t))*spenso::PiHat({MU},spenso::mink(UFO::dh,qb4p::t))*spenso::projp(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j))")),
            gamma("i", "k", slot(Hat, "t")) * emb(false, "mu", "t") * proj(false, "k", "j"), Expect::Drop),
        ("gamma5 and a barred contraction on a line",
            g("spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(4,qb4p::s))*spenso::gamma(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::l),spenso::mink(4,qb4p::s))*spenso::gamma5(spenso::bis(4,qb4p::l),spenso::bis(4,qb4p::j))"),
            gamma("i", "k", slot(Bar, "s")) * gamma("k", "l", slot(Bar, "s")) * FunctionBuilder::new(AGS.gamma5).add_arg(bis("l")).add_arg(bis("j")).finish(),
            Expect::Keep(None)),
        ("two hatted gammas contracted on a line (a summed hatted index)",
            g("spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(UFO::dh,qb4p::t))*spenso::gamma(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j),spenso::mink(UFO::dh,qb4p::t))"),
            gamma("i", "k", slot(Hat, "t")) * gamma("k", "j", slot(Hat, "t")), Expect::RefuseBoth("SummedHattedIndex")),
        // Levi-Civita monomials (barred: an open full index is its barred part)
        ("levi_civita(mu, nu, pbar_0, pbar_1)",
            g(&format!("gammalooprs::levi_civita({MU},{NU},spenso::mink(4,qb4p::a),spenso::mink(4,qb4p::b))*gammalooprs::P(0,spenso::mink(4,qb4p::a))*gammalooprs::P(1,spenso::mink(4,qb4p::b))")),
            epsilon([slot(Full, "mu"), slot(Full, "nu"), vector("p", Full), vector("r", Full)]), Expect::Keep(None)),
        ("levi_civita(mu, nu, pbar_0, phat_1)",
            g(&format!("gammalooprs::levi_civita({MU},{NU},spenso::mink(4,qb4p::a),spenso::mink(UFO::dh,qb4p::b))*gammalooprs::P(0,spenso::mink(4,qb4p::a))*gammalooprs::P(1,spenso::mink(UFO::dh,qb4p::b))")),
            epsilon([slot(Full, "mu"), slot(Full, "nu"), vector("p", Full), slot(Full, "b")]) * emb(false, "b", "y") * comp("r", Hat, "y"), Expect::Drop),
        ("levi_civita with a compact barred momentum and gammas on a line",
            g("gammalooprs::levi_civita(gammalooprs::P(0,spenso::mink(4)),spenso::mink(4,qb4p::a),spenso::mink(4,qb4p::b),spenso::mink(4,qb4p::c))*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(4,qb4p::a))*spenso::gamma(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::l),spenso::mink(4,qb4p::b))*spenso::gamma(spenso::bis(4,qb4p::l),spenso::bis(4,qb4p::j),spenso::mink(4,qb4p::c))"),
            epsilon([vector("p", Bar), slot(Bar, "a"), slot(Bar, "b"), slot(Bar, "c")]) * gamma("i", "k", slot(Bar, "a")) * gamma("k", "l", slot(Bar, "b")) * gamma("l", "j", slot(Bar, "c")),
            Expect::Keep(None)),
        // objects the key writer never writes: P refuses, Idenso answers
        ("a full gamma index outside a block", g(&format!("spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::j),{MU})")),
            gamma("i", "j", slot(Full, "mu")), Expect::RefuseP("FullSlotOutsideABlock")),
        ("a bare dh", g(&format!("UFO::dh*gammalooprs::pbar(0,{MU})")), Atom::var(symbol!(HAT)) * emb(true, "mu", "x") * comp("p", Bar, "x"), Expect::RefuseP("RegulatorInText")),
        // PiHat's hatted port is counted. A hatted index summed through two embeddings and two hatted gammas
        // (ghat^{ts} gammahat_t gammahat_s = dh 1) is refused by both, not dropped
        ("PiHat PiHat gammahat gammahat (summed through the embeddings)",
            g("spenso::PiHat(spenso::mink(gammalooprs::dim,qb4p::d0),spenso::mink(UFO::dh,qb4p::t))*spenso::PiHat(spenso::mink(gammalooprs::dim,qb4p::d0),spenso::mink(UFO::dh,qb4p::s))*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(UFO::dh,qb4p::t))*spenso::gamma(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j),spenso::mink(UFO::dh,qb4p::s))"),
            emb(false, "d0", "t") * emb(false, "d0", "s") * gamma("i", "k", slot(Hat, "t")) * gamma("k", "j", slot(Hat, "s")), Expect::RefuseBoth("SummedFullIndex")),
        // ... and a PiHat with a FREE hatted port is a hatted external object: dropped by both (before the summed d0)
        ("PiHat with a free hatted port beside gbar",
            g(&format!("spenso::PiHat(spenso::mink(gammalooprs::dim,qb4p::d0),spenso::mink(UFO::dh,qb4p::t))*gammalooprs::gbar(spenso::mink(gammalooprs::dim,qb4p::d0),{MU})")),
            emb(false, "d0", "t") * emb(true, "d0", "x") * emb(true, "mu", "x"), Expect::Drop),
    ]
}

#[test]
fn p_on_building_block_text_agrees_with_idensos_physical_projection_monomial_by_monomial() {
    init();
    let mut kept_blocks = Atom::Zero;
    let mut sum_blocks = Atom::Zero;
    let mut sum_objects = Atom::Zero;
    let mut kept_projected = Atom::Zero;
    // the block side carries the coupling g^2; the Idenso side the same scalar prefactor
    let g2 = Atom::var(symbol!("qb4p::g")).pow(Atom::num(2));
    for (name, text, object, expect) in cases() {
        let b = block(&text);
        let mine = kt::project(&b, &sc());
        let object = &object * &g2;
        let theirs = idenso(&object);
        match expect {
            Expect::Keep(barred) => {
                let m = mine.unwrap_or_else(|e| panic!("{name}: P refused: {e}"));
                assert_eq!((m.terms, m.dropped), (1, 0), "{name}");
                assert!((&m.value - &b).expand().is_zero(), "{name}: P must keep the monomial as written");
                let t = theirs.unwrap_or_else(|e| panic!("{name}: Idenso refused: {e}"));
                assert!(!t.is_zero(), "{name}: Idenso's projection is zero where P keeps the monomial");
                let shown = t.to_canonical_string();
                assert!(!shown.contains("UFO::dh") && !shown.contains("gammalooprs::dim"), "{name}: Idenso's projection keeps a hatted or full slot: {shown}");
                if let Some(e) = barred {
                    same(&t, &(&e * &g2));
                }
                kept_blocks += &b;
                kept_projected += &t;
                sum_blocks += &b;
                sum_objects += &object;
            }
            Expect::Drop => {
                let m = mine.unwrap_or_else(|e| panic!("{name}: P refused: {e}"));
                assert_eq!((m.terms, m.dropped), (1, 1), "{name}");
                assert!(m.value.is_zero(), "{name}");
                assert!(theirs.unwrap_or_else(|e| panic!("{name}: Idenso refused: {e}")).is_zero(), "{name}: Idenso keeps what P drops");
                sum_blocks += &b;
                sum_objects += &object;
            }
            Expect::RefuseBoth(reason) => {
                let e = mine.expect_err(name);
                assert_eq!(e.name(), "ProjectionRefused", "{name}");
                assert!(e.to_string().contains(reason), "{name}: {e}");
                let t = theirs.expect_err(name);
                assert!(t.contains("OpenDummy"), "{name}: {t}");
            }
            Expect::RefuseP(reason) => {
                let e = mine.expect_err(name);
                assert!(e.to_string().contains(reason), "{name}: {e}");
                assert!(theirs.is_ok(), "{name}: Idenso answers this object");
            }
        }
    }
    // linearity: the sum of the kept and dropped monomials, projected by both term by term
    let m = kt::project(&sum_blocks, &sc()).unwrap();
    assert!((&m.value - &kept_blocks).expand().is_zero(), "P of the sum is the sum of the kept monomials");
    let t = idenso(&sum_objects).unwrap();
    assert!((&t - &kept_projected).expand().is_zero(), "Idenso's projection of the sum is the sum of its projections");
}

#[test]
fn p_refuses_by_name_every_head_symbol_or_form_it_does_not_know() {
    init();
    for (text, reason) in [
        ("UFO::g*gammalooprs::mystery(1)", "UnknownHead"),
        ("UFO::g*qb4p::x", "UnknownSymbol"),
        ("UFO::g*UFO::eps", "RegulatorInText"),
        ("UFO::g*gammalooprs::pbar(0,spenso::mink(7,qb4p::mu))", "UnknownDimension"),
        ("UFO::g*gammalooprs::pbar(0,spenso::mink(4,qb4p::mu))", "MalformedBlock"),
        ("UFO::g*spenso::dot(gammalooprs::P(0,spenso::mink(gammalooprs::dim)),gammalooprs::P(0,spenso::mink(gammalooprs::dim)))", "FullSlotOutsideABlock"),
        ("UFO::g*gammalooprs::P(0,spenso::mink(gammalooprs::dim,qb4p::s))*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::j),spenso::mink(4,qb4p::s))", "FullSlotOutsideABlock"),
        ("UFO::g*spenso::gamma(spenso::bis(3,qb4p::i),spenso::bis(4,qb4p::j),spenso::mink(4,qb4p::s))", "MalformedSlot"),
        ("UFO::g^(1/2)", "NonIntegerPower"),
        ("UFO::g*gammalooprs::P(0,spenso::mink(4))^(-1)", "NegativePowerOfAnObject"),
    ] {
        let e = kt::project(&block(text), &sc()).expect_err(text);
        assert_eq!(e.name(), "ProjectionRefused", "{text}: {e}");
        assert!(e.to_string().contains(reason), "{text}: want {reason}, got {e}");
    }
    // a refusal anywhere in a sum refuses the sum: nothing is dropped silently
    let e = kt::project(&block(&format!("UFO::g*gammalooprs::pbar(0,{MU})+UFO::g*gammalooprs::mystery(1)")), &sc()).unwrap_err();
    assert!(e.to_string().contains("UnknownHead"), "{e}");
    // couplings, pi, the label carrier and numbers are scalars
    let ok = kt::project(&block(&format!("(3/7)*UFO::g_s^2*UFO::y_u*UFO::lab(7,3)*𝜋^(-4)*gammalooprs::pbar(0,{MU})")), &sc()).unwrap();
    assert_eq!((ok.terms, ok.dropped), (1, 0));
}

/// P validates every block before it drops or keeps a monomial, refuses a SUMMED full index (Idenso: `OpenDummy`; a
/// contracted hatted scalar such as `ghat(mu, mu)` is `dh`, which Idenso keeps and P must not drop), takes `UFO::lab`
/// with two integers only, refuses a lone compact momentum and the non-coupling `UFO::` scalars.
#[test]
fn p_validates_blocks_refuses_summed_full_indices_labels_lone_momenta_and_non_couplings() {
    init();
    let d0 = "spenso::mink(gammalooprs::dim,qb4p::d0)";
    for (text, reason) in [
        (format!("UFO::g*gammalooprs::ghat({d0},{d0})"), "SummedFullIndex"),
        (format!("UFO::g*gammalooprs::gbar({d0},{d0})"), "SummedFullIndex"),
        (format!("UFO::g*gammalooprs::pbar(0,{d0})*gammalooprs::pbar(1,{d0})"), "SummedFullIndex"),
        (format!("UFO::g*gammalooprs::pbar(0,{d0})^2"), "PowerOfAnIndexedObject"),
        ("UFO::g*gammalooprs::phat(0,spenso::mink(4,qb4p::mu))".to_owned(), "MalformedBlock"),
        ("UFO::g*gammalooprs::ghat(gammalooprs::mystery(1),gammalooprs::mystery(2))".to_owned(), "MalformedSlot"),
        (format!("UFO::g*UFO::lab(gammalooprs::phat(0,{MU}))*gammalooprs::pbar(0,{MU})"), "MalformedLabel"),
        (format!("UFO::g*UFO::lab(qb4p::x,3)*gammalooprs::pbar(0,{MU})"), "MalformedLabel"),
        ("UFO::g*gammalooprs::P(0,spenso::mink(4))".to_owned(), "MalformedBlock"),
        (format!("UFO::mUV^2*gammalooprs::pbar(0,{MU})"), "RegulatorInText"),
        (format!("UFO::mu_r*gammalooprs::pbar(0,{MU})"), "RegulatorInText"),
        (format!("UFO::dim*gammalooprs::pbar(0,{MU})"), "RegulatorInText"),
        (format!("UFO::g*spenso::g(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::j))*gammalooprs::pbar(0,{MU})"), "UnknownHead"),
    ] {
        let e = kt::project(&block(&text), &sc()).expect_err(&text);
        assert!(e.to_string().contains(reason), "{text}: want {reason}, got {e}");
    }
    // the label carrier with two integers stays a scalar
    let ok = kt::project(&block(&format!("UFO::g*UFO::lab(7,3)*gammalooprs::pbar(0,{MU})")), &sc()).unwrap();
    assert_eq!((ok.terms, ok.dropped), (1, 0));
}

/// A hatted index summed between two hatted gamma matrices TOGETHER with a hatted external object is dropped by
/// Idenso's projection (the hatted external object is tested first: `mod.rs` 1253-1262) and by P alike; without the
/// hatted external object both refuse (`OpenDummy` / `SummedHattedIndex`).
#[test]
fn p_and_idenso_agree_on_a_summed_hatted_pair_beside_a_hatted_external_object() {
    init();
    let text = format!("UFO::g*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::k),spenso::mink(UFO::dh,qb4p::t))*spenso::gamma(spenso::bis(4,qb4p::k),spenso::bis(4,qb4p::j),spenso::mink(UFO::dh,qb4p::t))*gammalooprs::phat(0,{MU})");
    let m = kt::project(&block(&text), &sc()).unwrap();
    assert_eq!((m.terms, m.dropped), (1, 1));
    let object = gamma("i", "k", slot(Hat, "t")) * gamma("k", "j", slot(Hat, "t")) * emb(false, "mu", "y") * comp("p", Hat, "y");
    assert!(idenso(&object).unwrap().is_zero());
}

/// A momentum's index is an integer; a power of a gamma matrix or a barred momentum component is refused; a power of a
/// scalar product stays a scalar.
#[test]
fn p_refuses_non_integer_indices_and_powers_of_barred_objects() {
    init();
    for (text, reason) in [
        (format!("UFO::g*gammalooprs::pbar(1/2,{MU})"), "MalformedBlock"),
        ("UFO::g*spenso::dot(gammalooprs::P(1/2,spenso::mink(4)),gammalooprs::P(0,spenso::mink(4)))".to_owned(), "MalformedBlock"),
        ("UFO::g*spenso::gamma(spenso::bis(4,qb4p::i),spenso::bis(4,qb4p::j),spenso::mink(4,qb4p::s))^2".to_owned(), "PowerOfAnIndexedObject"),
        ("UFO::g*gammalooprs::P(0,spenso::mink(4,qb4p::s))^2".to_owned(), "PowerOfAnIndexedObject"),
    ] {
        let e = kt::project(&block(&text), &sc()).expect_err(&text);
        assert!(e.to_string().contains(reason), "{text}: want {reason}, got {e}");
    }
    let ok = kt::project(&block(&format!("UFO::g*spenso::dot(gammalooprs::P(0,spenso::mink(4)),gammalooprs::P(0,spenso::mink(4)))^2*gammalooprs::pbar(0,{MU})")), &sc()).unwrap();
    assert_eq!((ok.terms, ok.dropped), (1, 0));
}

/// A slot's label is a symbol or `hedge(i, j)` of two integers; a `UFO::` scalar must be a parameter or coupling of
/// the model (an allow-list); the model's declared tag is refused whatever its name.
#[test]
fn p_validates_slot_labels_and_takes_the_models_scalars_and_tag() {
    init();
    for (text, reason) in [
        (format!("UFO::g*gammalooprs::P(0,spenso::mink(4,mystery::bad(1)))*gammalooprs::pbar(0,{MU})"), "MalformedSlot"),
        (format!("UFO::g*spenso::gamma(spenso::bis(4,gammalooprs::phat(0,{MU})),spenso::bis(4,qb4p::j),spenso::mink(4,qb4p::s))"), "MalformedSlot"),
        ("UFO::g*gammalooprs::pbar(0,spenso::mink(gammalooprs::dim,gammalooprs::hedge(1,qb4p::x)))".to_owned(), "MalformedSlot"),
        ("UFO::g*gammalooprs::pbar(0,spenso::mink(gammalooprs::dim,7))".to_owned(), "MalformedSlot"),
        (format!("UFO::g*UFO::Eta*gammalooprs::pbar(0,{MU})"), "UnknownSymbol"),
        (format!("UFO::g*UFO::dhat*gammalooprs::pbar(0,{MU})"), "UnknownSymbol"),
        (format!("UFO::g*UFO::eps_UV*gammalooprs::pbar(0,{MU})"), "UnknownSymbol"),
        (format!("UFO::g*UFO::y_t*gammalooprs::pbar(0,{MU})"), "UnknownSymbol"),
        (format!("UFO::g*UFO::eta*gammalooprs::pbar(0,{MU})"), "RegulatorInText"),
    ] {
        let e = kt::project(&block(&text), &sc()).expect_err(&text);
        assert!(e.to_string().contains(reason), "{text}: want {reason}, got {e}");
    }
    // a custom declared tag is refused by its name; without that declaration it is an unknown symbol
    let custom = kt::Scalars::new(["g", "eta_ev"], Some("eta_ev".to_owned()));
    let text = format!("UFO::g*UFO::eta_ev*gammalooprs::pbar(0,{MU})");
    assert!(kt::project(&block(&text), &custom).unwrap_err().to_string().contains("RegulatorInText"));
    assert!(kt::project(&block(&text), &sc()).unwrap_err().to_string().contains("UnknownSymbol"));
    // the labels the key writer writes: a dummy symbol and a half-edge of two integers
    let ok = kt::project(&block("UFO::gp*gammalooprs::pbar(0,spenso::mink(gammalooprs::dim,gammalooprs::hedge(3,1)))*gammalooprs::pbar(1,spenso::mink(gammalooprs::dim,spenso::d_0))"), &sc()).unwrap();
    assert_eq!((ok.terms, ok.dropped), (1, 0));
    // A PiHat with a free hatted port is dropped (as Idenso), not refused for the summed d0
    let m = kt::project(&block("UFO::g*spenso::PiHat(spenso::mink(gammalooprs::dim,qb4p::d0),spenso::mink(UFO::dh,qb4p::a))*spenso::PiHat(spenso::mink(gammalooprs::dim,qb4p::d0),spenso::mink(UFO::dh,qb4p::b))"), &sc()).unwrap();
    assert_eq!((m.terms, m.dropped), (1, 1));
}
