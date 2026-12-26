//! `m13_ng`, the propagator gate: the run model's `propagators` block compared BY VALUE with the tree action `S0`.
//!
//! - **The convention**: the engine's vertex is `i V`, so a line `D` satisfies `K(k). D(k) = i 1` with `K_ij(k) =
//!   V(Phi_i(-k), Phi_j(k))` for bosons and `K = V(Xbar(-k), X(k))`, the barred leg first, for odd fields. FeynKit puts
//!   the first field of a particle's entry on `idx(1,2)` (the edge's sink) and its partner on `idx(1,1)` (the source),
//!   with the edge momentum `P` from source to sink; an antiparticle without an entry of its own reads its particle's
//!   entry REVERSED (`idx(1,1) <-> idx(1,2)`, `P -> -P`).
//! - **Per connected component** of the two-leg classes of `S0` (no source; [`crate::rules::is_vertex_class`] is the
//!   filter), the numeric matrix `K(k)` is built from [`LocalFunctional::vertex_function`] evaluated by the
//!   fingerprinter on unit polarisations ([`Fingerprinter::explicit_samples`], legs `[-k, k]`; a Lorentz label is
//!   contracted with `g_{mu mu}`, so `K` has lower Lorentz indices) and inverted by Gaussian elimination modulo `p`
//!   in every decision field ([`decision_fields`]): `G = i K^{-1}`. Never `rules::propagators` nor the writer's
//!   propagator code.
//! - **The written side**: the entry FeynKit uses for each particle (FeynKit's lookup, read by this module AND
//!   compared with FeynKit's own [`feynkit_model::Model::particle_propagator`]), its numerator ATOM as FeynKit parsed
//!   it, evaluated by this module's own evaluator ([`numerator_matrix`]: `Metric`, `PSlash`, `P`, `Gamma`, `Gamma5`,
//!   `ProjM`, `ProjP`, `Identity`, `idx`, `dummy`, `Bar`, `Hat`, numbers, parameters), times the identity on the
//!   internal (group) slots, divided by the ENGINE's denominator `k^2 - M^2(p)` (`M^2(p)` FeynKit's
//!   `symbolic_mass_squared`).
//! - **The gauge parameter**: `S0` keeps it free; the two-leg forms are evaluated at the substitutions of
//!   [`crate::writer::WriterOptions::feynman_gauge`] (called; the file's gauge). Named limit: propagators are checked
//!   in the file's gauge only.
//! - **A parameter is valued by its OWN name, through the port**: a symbol of a numerator, a denominator or a
//!   particle's `M^2` is valued by [`Fingerprinter::scalar_value`] of that name, as the values stage values the symbols
//!   of a coupling (`values.rs`, `fp.scalar_value(s)`), and as the ENGINE reads it: `feynkit-model` resolves a
//!   particle's `mass_squared` by the file's own parameter name (`declared_mass_squared`) and has no reader of the
//!   reverse map. The gate never reads the reverse map's table of parameters; the stage `names` checks its rows against
//!   the port ([`super::names::REVERSE_MAP`], [`crate::reverse_map::check_rows`]). A name the port does not value is
//!   refused, never mapped.
//! - **Named limit (L-a):** a gauge term with an inverse power of P cannot be written: it is refused as [`TEXT`] (the
//!   evaluator reads `P(x)^(2n)` only; a polynomial form of a changed gauge term is compared, [`VALUE`]).
//! - **The premise for the gate**, in the vertex statement's form: the sample stream is fixed and public (the seeds
//!   `[1, 2]` and 2 samples of [`ValueOptions::default`], the 4 decision fields of [`decision_fields`]): the equality
//!   of the written entries and `i K^{-1}` holds up to the chance of an unlucky sample for a file chosen independently
//!   of that stream; a file built against it can pass; the claim is provisional. "decided in four fixed public prime
//!   fields; a term crafted as a multiple of their product is not caught". For example, that product times `i` added to
//!   `H_prop`'s and `H~_prop`'s numerators is ADMITTED with 0 gate failures. No test of this repository covers this.
//! - **Named limit:** the reverse map's `particles` table (a particle's field) is read
//!   ([`PropagatorInputs::from_model`]; `values.rs` and `m13_ng.rs` read it to find a particle's field) and no stage
//!   checks it as a table. The gate refuses a particle without a field or with a field the port lacks ([`INPUT`]); the
//!   fields of the rows `H` and `H~` swapped (one to one) pass the gate with 0 failures and are refused through
//!   `admit` by the written side, not by a check of the table: `m13ng_written_propagator_class` (`values.rs`; the
//!   swapped fields give written classes the expected side lacks). No test of this repository covers this.
//! - **Named limits of L1**. None joins line 1 ([`NOT_COMPARED`]):
//!   - An entry that FeynKit's lookup shadows, beyond [`DOUBLED`]'s same-particle case, is not read. On the file route
//!     the gate's lookup is checked against FeynKit's `particle_propagator` ([`coverage`]; the inputs of
//!     [`PropagatorInputs::from_model`]), so the entry FeynKit uses is the entry checked. A reader that walks raw
//!     entries is not covered.
//!   - [`MASS`] is checked per component, not per particle. A wrong particle mass still fails [`VALUE`] or
//!     [`DENOMINATOR`], because `K·D = i·1` evaluates each particle's mass in its denominator.
//!   - Ghost orientation is invisible to the values: `i/p^2` is even in `p`, so a reversal is identical in value.
//!   - On the file route ([`super::admit`]), FeynKit's lookup IS compared. It is "not read (test route)" only on
//!     synthetic test inputs that carry no `feynkit_model::Model` ([`PropagatorInputs::from_texts`]).
//!   - **Zero coupling**. A rule of an operator outside [`ValueOptions::propagators`] whose coupling is the zero
//!     polynomial, with no index-model entry, is admitted; it contributes zero.
//!
//! Refusals by name, in this order ([`ORDER`]): [`INPUT`], [`TEXT`], [`DOUBLED`], [`EXTRA`], [`MISSING`], [`SINGULAR`],
//! [`MIXING`], [`MASS`], [`DENOMINATOR`], [`VALUE`].

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView};
use symbolica::parser::ParseSettings;
use symbolica::printer::{ColorMode, PrintOptions};

use super::refuse;
use crate::exact::PrimeField;
use crate::fingerprint::Representation;
use crate::networks::build::NetModel;
use crate::ng_rules::RulesRefusal;

/// An input the gate cannot read or that it refuses before any decision (a store `S0` that differs from the named
/// port's BRST action, a component layout, a particle without a field, FeynKit's lookup differing from the gate's, a
/// declared gauge parameter, ...).
pub const INPUT: &str = "m13ng_propgate_input";
/// A numerator or denominator outside the evaluator's vocabulary, or an index of the wrong space.
pub const TEXT: &str = "m13ng_propgate_text";
/// Two entries for one particle in FeynKit's lookup sense.
pub const DOUBLED: &str = "m13ng_propgate_doubled";
/// An entry whose particle's field is in no kept pair.
pub const EXTRA: &str = "m13ng_propgate_extra";
/// A particle of a kept pair with no entry in FeynKit's lookup sense.
pub const MISSING: &str = "m13ng_propgate_missing";
/// "the two-leg form of <fields> is not invertible".
pub const SINGULAR: &str = "m13ng_propgate_singular";
/// A non-zero block of `i K^{-1}` between two vertex-carrying fields that are not particle and antiparticle; an odd
/// two-leg class of two unbarred or two barred fields.
pub const MIXING: &str = "m13ng_propgate_mixing";
/// A particle whose `M^2` is not a pole of its component.
pub const MASS: &str = "m13ng_propgate_mass";
/// A denominator text whose value is not `P^2 - M^2` of its particle.
pub const DENOMINATOR: &str = "m13ng_propgate_denominator";
/// The written entry, over the engine's denominator, differs from the block of `i K^{-1}`.
pub const VALUE: &str = "m13ng_propgate_value";
/// The order of the checks: the first failing name is the refusal.
pub const ORDER: [&str; 10] = [INPUT, TEXT, DOUBLED, EXTRA, MISSING, SINGULAR, MIXING, MASS, DENOMINATOR, VALUE];
/// Line 1 of the `m13_ng` statement ([`super::STATEMENT`]), byte for byte. It names the limits of the gate: a
/// port with a symbolic multiplicity (not run; [`NOT_RUN_NG`]) and widths (not read). The constant keeps its
/// name: line 1 and every gate report ([`PropagatorReport::statement`]) use it.
pub const NOT_COMPARED: &str =
    "propagators: checked except on a port with a symbolic multiplicity (not run) and widths (not read); decided in four fixed public prime fields; a term crafted as a multiple of their product is not caught (M13-ng)";
/// The named limit on a port with a symbolic multiplicity: [`super::admit`] does not run the gate on an `N_g`
/// model file, and [`gate_on_admitted`] refuses one ([`INPUT`]).
pub const NOT_RUN_NG: &str =
    "the propagator gate is not run on an N_g model file: no store of that model with an S0 entry exists";

// ---------------------------------------------------------------------------------------------------- the inputs

/// One entry of the file's `propagators` block, as FeynKit parsed it.
#[derive(Clone, Debug)]
pub struct Entry {
    /// Position in the block (FeynKit's lookup takes the first match).
    pub index: usize,
    /// The entry's name.
    pub name: String,
    /// The particle it is declared for.
    pub particle: String,
    /// The numerator.
    pub numerator: Atom,
    /// The denominator.
    pub denominator: Atom,
}

/// One particle of the file.
#[derive(Clone, Debug)]
pub struct ParticleRow {
    /// The particle.
    pub name: String,
    /// Its antiparticle.
    pub antiname: String,
    /// The port field of the reverse map (`None`: not in the reverse map).
    pub field: Option<String>,
    /// The length of the reverse map's `components` list (the component layout is not covered).
    pub components: usize,
    /// The explicit `propagator` field (an entry index).
    pub explicit: Option<usize>,
    /// FeynKit's `M^2` of its lines ([`feynkit_model::Particle::symbolic_mass_squared`]).
    pub mass_squared: Atom,
    /// FeynKit's own lookup ([`feynkit_model::Model::particle_propagator`]): `(entry index, reversed)`; `None` on the
    /// test route (texts parsed by this module).
    pub feynkit: Option<Option<(usize, bool)>>,
}

impl ParticleRow {
    /// A row of a test model (no FeynKit lookup, no explicit propagator).
    #[must_use]
    pub fn new(name: &str, antiname: &str, field: &str, mass_squared: Atom) -> Self {
        Self {
            name: name.to_owned(),
            antiname: antiname.to_owned(),
            field: Some(field.to_owned()),
            components: 0,
            explicit: None,
            mass_squared,
            feynkit: None,
        }
    }
}

/// The gate's inputs from a run model.
#[derive(Clone, Debug)]
pub struct PropagatorInputs {
    /// The block, in file order.
    pub entries: Vec<Entry>,
    /// The particles, in file order.
    pub particles: Vec<ParticleRow>,
    /// The names of the file's declared parameters (read by the check of a declared gauge parameter).
    pub declared: Vec<String>,
}

/// Parse a numerator or denominator text as FeynKit does (`Atom::parse` in the `UFO` namespace, `**` -> `^`).
///
/// # Errors
///
/// The parser's message.
pub fn parse_ufo(text: &str) -> Result<Atom, String> {
    Atom::parse(text.replace("**", "^"), "UFO", ParseSettings::default())
}

impl PropagatorInputs {
    /// The inputs of an admitted run model: FeynKit's parsed propagators and particles, the reverse map of its
    /// particles (their fields), its declared parameters' names. Not the reverse map's table of parameters.
    ///
    /// # Errors
    ///
    /// [`INPUT`]: no reverse map, a FeynKit lookup that fails.
    pub fn from_model(m: &NetModel) -> Result<Self, RulesRefusal> {
        let fk = &m.model;
        let rm = &m.value["extensions"]["hepkit_renorm"]["reverse_map"];
        let rmp = rm["particles"]
            .as_object()
            .ok_or_else(|| refuse(INPUT, format!("{INPUT}: the run model has no reverse map of its particles")))?;
        let mut entries = Vec::new();
        for (index, p) in fk.propagators().iter().enumerate() {
            let particle = fk
                .particle_by_id(p.particle)
                .map_err(|e| refuse(INPUT, format!("{INPUT}: propagator {}: {e}", p.name)))?;
            entries.push(Entry {
                index,
                name: p.name.clone(),
                particle: particle.name.clone(),
                numerator: p.numerator.clone(),
                denominator: p.denominator.clone(),
            });
        }
        let mut particles = Vec::new();
        for p in fk.particles() {
            let anti = fk.antiparticle(p).map_err(|e| refuse(INPUT, format!("{INPUT}: particle {}: {e}", p.name)))?;
            let row = rmp.get(&p.name);
            let lookup = fk
                .particle_propagator(p)
                .map_err(|e| refuse(INPUT, format!("{INPUT}: FeynKit's lookup of {}: {e}", p.name)))?
                .map(|(id, reversed)| (id.index(), reversed));
            particles.push(ParticleRow {
                name: p.name.clone(),
                antiname: anti.name.clone(),
                field: row.and_then(|r| r["field"].as_str()).map(str::to_owned),
                components: row.and_then(|r| r["components"].as_array()).map_or(0, Vec::len),
                explicit: p.propagator.map(|id| id.index()),
                mass_squared: p.symbolic_mass_squared(fk),
                feynkit: Some(lookup),
            });
        }
        let declared = m.value["parameters"]
            .as_array()
            .into_iter()
            .flatten()
            .filter_map(|p| p["name"].as_str().map(str::to_owned))
            .collect();
        Ok(Self {
            entries,
            particles,
            declared,
        })
    }

    /// The inputs of a TEST route (past FeynKit's load check): these particles and declared parameters, the entries
    /// `(name, particle, numerator, denominator)` parsed by [`parse_ufo`]; no FeynKit lookup.
    ///
    /// # Errors
    ///
    /// [`TEXT`]: a text that does not parse.
    pub fn from_texts(
        rows: &[(&str, &str, &str, &str)],
        particles: Vec<ParticleRow>,
        declared: Vec<String>,
    ) -> Result<Self, RulesRefusal> {
        let mut entries = Vec::new();
        for (index, (name, particle, num, den)) in rows.iter().enumerate() {
            let parse = |t: &str, what: &str| {
                parse_ufo(t).map_err(|e| refuse(TEXT, format!("{TEXT}: {name}: the {what} {t:?} does not parse: {e}")))
            };
            entries.push(Entry {
                index,
                name: (*name).to_owned(),
                particle: (*particle).to_owned(),
                numerator: parse(num, "numerator")?,
                denominator: parse(den, "denominator")?,
            });
        }
        let particles = particles
            .into_iter()
            .map(|mut p| {
                p.feynkit = None;
                p
            })
            .collect();
        Ok(Self {
            entries,
            particles,
            declared,
        })
    }

    /// These inputs with the entries replaced by texts ([`Self::from_texts`] on the same particles and declared parameters).
    ///
    /// # Errors
    ///
    /// [`TEXT`]: a text that does not parse.
    pub fn with_texts(&self, rows: &[(&str, &str, &str, &str)]) -> Result<Self, RulesRefusal> {
        Self::from_texts(rows, self.particles.clone(), self.declared.clone())
    }
}

// ---------------------------------------------------------------------------------------------------- the evaluator

/// The space of an index slot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sp {
    /// Lorentz.
    L,
    /// Spinor.
    S,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum LabName {
    Open(u8),
    Dummy(i64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mask {
    Full,
    Bar,
    Hat,
}

#[derive(Clone, Copy, Debug)]
struct Lab {
    name: LabName,
    mask: Mask,
}

#[derive(Clone, Copy, Debug)]
enum MatKind {
    Gamma5,
    ProjM,
    ProjP,
    Identity,
}

#[derive(Clone, Debug)]
enum Tf {
    Metric(Lab, Lab),
    PSlash(Lab, Lab),
    P(Lab),
    Gamma(Lab, Lab, Lab),
    Mat(MatKind, Lab, Lab),
}

/// The kinematics of one evaluation: the representation, the contravariant momentum `P` of the edge, the parameter
/// values.
pub struct Kinematics<'a> {
    /// The representation (dimension, metric, Dirac matrices).
    pub rep: &'a Representation,
    /// `P^mu`.
    pub k: Vec<u64>,
    /// The value of a parameter of the file by its name.
    pub param: &'a dyn Fn(&str) -> Result<u64, String>,
}

fn is_ufo(view: AtomView, name: &str) -> bool {
    match view {
        AtomView::Fun(f) => {
            let s = f.get_symbol();
            s.get_stripped_name() == name && s.get_namespace() == "UFO"
        }
        _ => false,
    }
}

/// An atom as text WITHOUT terminal colour (nit-1): Symbolica's default printer wraps its built-in symbols, the
/// imaginary unit among them, in terminal escape codes whatever the output is. Every atom of the file that a refusal
/// text of the gate prints is printed by this function, and the number error of [`scalar_value`] re-prints its atom
/// with it. Not covered: the text of another module's error the gate carries verbatim (FeynKit's lookup, the
/// fingerprinter's parameter values): its atoms are printed by that module.
fn plain(atom: AtomView) -> String {
    atom.printer(PrintOptions::new().color_mode(ColorMode::Never).color_builtin_symbols(false).color_top_level_sum(false))
        .to_string()
}

fn small_int(view: AtomView) -> Option<i64> {
    match view {
        AtomView::Num(_) => view.to_string().trim().parse::<i64>().ok(),
        _ => None,
    }
}

fn label(view: AtomView) -> Result<Lab, String> {
    let AtomView::Fun(f) = view else {
        return Err(format!("the index {} is not idx(1,k), dummy(n), Bar(..) or Hat(..)", plain(view)));
    };
    let args: Vec<AtomView> = f.iter().collect();
    if is_ufo(view, "Bar") || is_ufo(view, "Hat") {
        if args.len() != 1 {
            return Err(format!("the index {}", plain(view)));
        }
        let inner = label(args[0])?;
        if inner.mask != Mask::Full {
            return Err(format!("the index {}: a projection of a projection", plain(view)));
        }
        return Ok(Lab {
            name: inner.name,
            mask: if is_ufo(view, "Bar") { Mask::Bar } else { Mask::Hat },
        });
    }
    if is_ufo(view, "idx") {
        let (Some(1), Some(k)) = (args.first().and_then(|a| small_int(*a)), args.get(1).and_then(|a| small_int(*a))) else {
            return Err(format!("the index {}: not idx(1,1) or idx(1,2)", plain(view)));
        };
        if args.len() != 2 || !(1..=2).contains(&k) {
            return Err(format!("the index {}: not idx(1,1) or idx(1,2)", plain(view)));
        }
        return Ok(Lab {
            name: LabName::Open(u8::try_from(k).map_err(|e| e.to_string())?),
            mask: Mask::Full,
        });
    }
    if is_ufo(view, "dummy") {
        let n = args.first().and_then(|a| small_int(*a)).filter(|_| args.len() == 1).ok_or_else(|| format!("the index {}", plain(view)))?;
        return Ok(Lab {
            name: LabName::Dummy(n),
            mask: Mask::Full,
        });
    }
    Err(format!("the index {} is not idx(1,k), dummy(n), Bar(..) or Hat(..)", plain(view)))
}

/// `sum_mu g_{mu mu} m(mu) a^mu b^mu` with the mask `m` of a contraction.
fn dot(f: &PrimeField, rep: &Representation, a: &[u64], b: &[u64], mask: Mask) -> u64 {
    let (bar, hat) = (rep.bar(), rep.hat());
    let mut s = 0u64;
    for mu in 0..rep.dimension() {
        let m = match mask {
            Mask::Full => 1,
            Mask::Bar => bar[mu],
            Mask::Hat => hat[mu],
        };
        if m != 0 {
            s = f.add(s, f.mul(rep.metric()[mu], f.mul(a[mu], b[mu])));
        }
    }
    s
}

fn pow_mod(f: &PrimeField, v: u64, n: i64) -> Result<u64, String> {
    let base = if n < 0 { f.inv(v).map_err(|e| format!("a negative power of zero: {e}"))? } else { v };
    Ok(f.pow(base, n.unsigned_abs()))
}

/// The value of a scalar expression (numbers, parameters, sums, products, integer powers, and `P(x)^(2n)` read as
/// `(P.P)^n` with the mask of `x`): a denominator, a mass, a coefficient.
///
/// # Errors
///
/// A head that is not scalar.
pub fn scalar_value(atom: AtomView, kin: &Kinematics) -> Result<u64, String> {
    let f = kin.rep.field();
    match atom {
        AtomView::Num(_) => kin.rep.number(atom).map_err(|e| match e {
            crate::fingerprint::FingerprintError::Head(_) => format!("cannot evaluate {}", plain(atom)),
            e => e.to_string(),
        }),
        AtomView::Var(v) => {
            let s = v.get_symbol();
            if s.get_namespace() != "UFO" {
                return Err(format!("the symbol {} is not a parameter of the file", plain(atom)));
            }
            (kin.param)(s.get_stripped_name())
        }
        AtomView::Add(a) => {
            let mut s = 0u64;
            for t in a.iter() {
                s = f.add(s, scalar_value(t, kin)?);
            }
            Ok(s)
        }
        AtomView::Mul(m) => {
            let mut s = 1u64;
            for t in m.iter() {
                s = f.mul(s, scalar_value(t, kin)?);
            }
            Ok(s)
        }
        AtomView::Pow(p) => {
            let (b, e) = p.get_base_exp();
            let n = small_int(e).ok_or_else(|| format!("the power {} is not an integer power", plain(atom)))?;
            if is_ufo(b, "P") {
                let AtomView::Fun(fun) = b else { unreachable!() };
                let args: Vec<AtomView> = fun.iter().collect();
                if args.len() != 1 || n % 2 != 0 {
                    return Err(format!("the power {}: only P(x)^(2n) is a scalar", plain(atom)));
                }
                let lab = label(args[0])?;
                let kk = dot(f, kin.rep, &kin.k, &kin.k, lab.mask);
                return pow_mod(f, kk, n / 2);
            }
            pow_mod(f, scalar_value(b, kin)?, n)
        }
        AtomView::Fun(_) => Err(format!("the head {} in a scalar position", plain(atom))),
    }
}

/// One term of a numerator: its scalar coefficient and its tensor factors.
fn term_factors(term: AtomView, kin: &Kinematics) -> Result<(u64, Vec<Tf>), String> {
    let f = kin.rep.field();
    let mut coef = 1u64;
    let mut tf = Vec::new();
    for fa in crate::functional::factors(term) {
        match fa {
            AtomView::Fun(fun) => {
                let args: Vec<AtomView> = fun.iter().collect();
                let two = |a: &[AtomView]| -> Result<(Lab, Lab), String> {
                    if a.len() != 2 {
                        return Err(format!("{}: two indices expected", plain(fa)));
                    }
                    Ok((label(a[0])?, label(a[1])?))
                };
                if is_ufo(fa, "Metric") {
                    let (a, b) = two(&args)?;
                    tf.push(Tf::Metric(a, b));
                } else if is_ufo(fa, "PSlash") {
                    let (a, b) = two(&args)?;
                    tf.push(Tf::PSlash(a, b));
                } else if is_ufo(fa, "P") {
                    if args.len() != 1 {
                        return Err(format!("{}: P with the momentum of another leg", plain(fa)));
                    }
                    tf.push(Tf::P(label(args[0])?));
                } else if is_ufo(fa, "Gamma") {
                    if args.len() != 3 {
                        return Err(format!("{}: Gamma(mu, i, j) expected", plain(fa)));
                    }
                    tf.push(Tf::Gamma(label(args[0])?, label(args[1])?, label(args[2])?));
                } else {
                    let kind = if is_ufo(fa, "Gamma5") {
                        MatKind::Gamma5
                    } else if is_ufo(fa, "ProjM") {
                        MatKind::ProjM
                    } else if is_ufo(fa, "ProjP") {
                        MatKind::ProjP
                    } else if is_ufo(fa, "Identity") {
                        MatKind::Identity
                    } else {
                        return Err(format!("the head {} is outside the gate's vocabulary", plain(fa)));
                    };
                    let (a, b) = two(&args)?;
                    tf.push(Tf::Mat(kind, a, b));
                }
            }
            other => coef = f.mul(coef, scalar_value(other, kin)?),
        }
    }
    Ok((coef, tf))
}

/// The labels of a tensor factor with their spaces.
fn labels_of(t: &Tf) -> Vec<(Lab, Sp)> {
    match t {
        Tf::Metric(a, b) => vec![(*a, Sp::L), (*b, Sp::L)],
        Tf::PSlash(a, b) | Tf::Mat(_, a, b) => vec![(*a, Sp::S), (*b, Sp::S)],
        Tf::P(a) => vec![(*a, Sp::L)],
        Tf::Gamma(m, a, b) => vec![(*m, Sp::L), (*a, Sp::S), (*b, Sp::S)],
    }
}

/// The numerator as a matrix: rows the components of `idx(1,2)`, columns those of `idx(1,1)`, each of the space
/// `row` / `col` (`None`: the end has no Lorentz or spinor slot; the matrix is then 1 x 1 on that side and the label
/// must not occur). Lorentz components contravariant (`Metric(a,b) = g^{ab}`), every summed Lorentz label contracted
/// with `g_{mu mu}`; `PSlash(a,b) = gamma^mu_{ab} g_{mu mu} P^mu`.
///
/// # Errors
///
/// A head outside the vocabulary, an index of the wrong space, a summed label not exactly twice, an open label not
/// exactly once per term.
#[allow(clippy::too_many_lines)]
pub fn numerator_matrix(atom: &Atom, kin: &Kinematics, row: Option<Sp>, col: Option<Sp>) -> Result<Vec<Vec<u64>>, String> {
    let rep = kin.rep;
    let f = rep.field();
    let dim_of = |s: Option<Sp>| match s {
        None => 1,
        Some(Sp::L) => rep.dimension(),
        Some(Sp::S) => rep.spinor_dim(),
    };
    let (nr, nc) = (dim_of(row), dim_of(col));
    let mut out = vec![vec![0u64; nc]; nr];
    // k-slash once
    let ds = rep.spinor_dim();
    let gamma = rep.gamma();
    let metric = rep.metric();
    let mut kslash = vec![vec![0u64; ds]; ds];
    for (a, row_k) in kslash.iter_mut().enumerate() {
        for (b, x) in row_k.iter_mut().enumerate() {
            let mut s = 0u64;
            for (mu, (g, kmu)) in metric.iter().zip(&kin.k).enumerate() {
                s = f.add(s, f.mul(gamma.get(&[mu, a, b]), f.mul(*g, *kmu)));
            }
            *x = s;
        }
    }
    let (pl, pr) = rep.projectors();
    let (bar, hat) = (rep.bar(), rep.hat());
    let expanded = atom.expand();
    for term in crate::functional::terms(&expanded) {
        let (coef, tfs) = term_factors(term, kin)?;
        if coef == 0 {
            continue;
        }
        // the labels: open ones fixed by (r, c), dummies summed
        let mut spaces: BTreeMap<LabName, (Sp, usize)> = BTreeMap::new();
        for t in &tfs {
            for (l, s) in labels_of(t) {
                let e = spaces.entry(l.name).or_insert((s, 0));
                if e.0 != s {
                    return Err(format!("the label {:?} of {} is used in two spaces", l.name, plain(term)));
                }
                e.1 += 1;
            }
        }
        for (n, (s, count)) in &spaces {
            match n {
                LabName::Open(k) => {
                    let want = if *k == 2 { row } else { col };
                    if want != Some(*s) || *count != 1 {
                        return Err(format!("the term {}: idx(1,{k}) of space {s:?} {count} times; the end's slot is {want:?}", plain(term)));
                    }
                }
                LabName::Dummy(d) => {
                    if *count != 2 {
                        return Err(format!("the term {}: dummy({d}) {count} times", plain(term)));
                    }
                }
            }
        }
        for (k, want) in [(2u8, row), (1u8, col)] {
            if want.is_some() && !spaces.contains_key(&LabName::Open(k)) {
                return Err(format!("the term {} has no idx(1,{k}) (the end has a slot)", plain(term)));
            }
        }
        let dummies: Vec<(LabName, Sp)> =
            spaces.iter().filter(|(n, _)| matches!(n, LabName::Dummy(_))).map(|(n, (s, _))| (*n, *s)).collect();
        let radix: Vec<usize> = dummies.iter().map(|(_, s)| dim_of(Some(*s))).collect();
        let total: usize = radix.iter().product();
        for (r, out_row) in out.iter_mut().enumerate() {
            for (c, cell) in out_row.iter_mut().enumerate() {
                let mut acc = 0u64;
                for flat in 0..total {
                    let mut val: BTreeMap<LabName, usize> = BTreeMap::new();
                    val.insert(LabName::Open(2), r);
                    val.insert(LabName::Open(1), c);
                    let mut rest = flat;
                    let mut weight = 1u64;
                    for (i, (n, s)) in dummies.iter().enumerate().rev() {
                        let x = rest % radix[i];
                        rest /= radix[i];
                        val.insert(*n, x);
                        if *s == Sp::L {
                            weight = f.mul(weight, metric[x]);
                        }
                    }
                    let mask = |l: &Lab| -> u64 {
                        let mu = val[&l.name];
                        match l.mask {
                            Mask::Full => 1,
                            Mask::Bar => bar[mu],
                            Mask::Hat => hat[mu],
                        }
                    };
                    let mut prod = weight;
                    for t in &tfs {
                        let v = match t {
                            Tf::Metric(a, b) => {
                                let (x, y) = (val[&a.name], val[&b.name]);
                                if x == y { f.mul(metric[x], f.mul(mask(a), mask(b))) } else { 0 }
                            }
                            Tf::PSlash(a, b) => {
                                if a.mask != Mask::Full || b.mask != Mask::Full {
                                    return Err(format!("{}: a projected spinor index", plain(term)));
                                }
                                kslash[val[&a.name]][val[&b.name]]
                            }
                            Tf::P(a) => f.mul(kin.k[val[&a.name]], mask(a)),
                            Tf::Gamma(m, a, b) => f.mul(gamma.get(&[val[&m.name], val[&a.name], val[&b.name]]), mask(m)),
                            Tf::Mat(kind, a, b) => {
                                let (x, y) = (val[&a.name], val[&b.name]);
                                match kind {
                                    MatKind::Gamma5 => rep.gamma5().get(&[x, y]),
                                    MatKind::ProjM => pl.get(&[x, y]),
                                    MatKind::ProjP => pr.get(&[x, y]),
                                    MatKind::Identity => u64::from(x == y),
                                }
                            }
                        };
                        prod = f.mul(prod, v);
                        if prod == 0 {
                            break;
                        }
                    }
                    acc = f.add(acc, prod);
                }
                *cell = f.add(*cell, f.mul(coef, acc));
            }
        }
    }
    Ok(out)
}

// ==================================================================================================== A2: coverage

use std::collections::BTreeSet;

use serde_json::{Value, json};

use crate::fields::{FieldKind, FieldTable};
use crate::functional::LocalFunctional;
use crate::rules::is_vertex_class;
use crate::spec::Model;

impl PropagatorInputs {
    fn particle(&self, name: &str) -> Option<&ParticleRow> {
        self.particles.iter().find(|p| p.name == name)
    }

    /// FeynKit's lookup read by this module: the particle's explicit propagator, else its FIRST entry, else the same
    /// for its antiparticle, reversed. Returns `(entry index, reversed, number of entries of the candidate)`.
    #[must_use]
    pub fn lookup(&self, particle: &str) -> Option<(usize, bool, usize)> {
        let p = self.particle(particle)?;
        for (cand, reversed) in [(p.name.as_str(), false), (p.antiname.as_str(), true)] {
            let row = self.particle(cand)?;
            if let Some(i) = row.explicit {
                return Some((i, reversed, 1));
            }
            let hits: Vec<usize> = self.entries.iter().filter(|e| e.particle == cand).map(|e| e.index).collect();
            if let Some(first) = hits.first() {
                return Some((*first, reversed, hits.len()));
            }
        }
        None
    }
}

// ---------------------------------------------------------------------------------------------------- the pair rule

/// Whether a field kind stands on the barred side (FermionBar, Antighost, ScalarConj).
fn barred(kind: FieldKind) -> bool {
    matches!(kind, FieldKind::FermionBar | FieldKind::Antighost | FieldKind::ScalarConj)
}

/// The partner of a field: a gauge field itself; a ghost and the antighost of the same factor; a fermion and a
/// scalar and their declared conjugate. Auxiliary fields and sources have none.
#[must_use]
pub fn partner(table: &FieldTable, name: &str) -> Option<String> {
    let info = table.get(name)?;
    match info.kind {
        FieldKind::Gauge => Some(info.name.clone()),
        FieldKind::Ghost | FieldKind::Antighost => {
            let want = if info.kind == FieldKind::Ghost { FieldKind::Antighost } else { FieldKind::Ghost };
            table.iter().find(|x| x.kind == want && x.factor == info.factor).map(|x| x.name.clone())
        }
        FieldKind::Fermion | FieldKind::FermionBar | FieldKind::Scalar | FieldKind::ScalarConj => {
            table.get(&info.conjugate).map(|c| c.name.clone())
        }
        FieldKind::Auxiliary | FieldKind::Source => None,
    }
}

/// The vertex-carrying fields `V`: the legs of every class kept by
/// [`crate::rules::is_vertex_class`], plus `source_of(s)` of every source `s` in such a class.
#[must_use]
pub fn vertex_fields(table: &FieldTable, classes: &[Vec<String>]) -> BTreeSet<String> {
    let mut v = BTreeSet::new();
    for c in classes.iter().filter(|c| is_vertex_class(table, c)) {
        for f in c {
            v.insert(f.clone());
            if let Some(of) = table.get(f).and_then(|i| i.source_of.clone()) {
                v.insert(of);
            }
        }
    }
    v
}

/// THE pair-rule function: every pair `(x, partner(x))` (the unbarred field first) with `x` or its partner in
/// `v`; auxiliary fields and sources are never candidates. In field-table order.
#[must_use]
pub fn kept_pairs(table: &FieldTable, v: &BTreeSet<String>) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::new();
    for info in table.iter() {
        if barred(info.kind) {
            continue;
        }
        let Some(p) = partner(table, &info.name) else {
            continue;
        };
        if (v.contains(&info.name) || v.contains(&p)) && !out.iter().any(|(a, _)| *a == info.name) {
            out.push((info.name.clone(), p));
        }
    }
    out
}

/// The classes of `S0` kept by [`crate::rules::is_vertex_class`] (a test's `V`; on the run's route the values
/// stage's `expected_nonzero` adds the other operators').
///
/// # Errors
///
/// [`INPUT`]: the classes of `S0`.
pub fn s0_vertex_classes(table: &FieldTable, s0: &LocalFunctional) -> Result<Vec<Vec<String>>, RulesRefusal> {
    Ok(s0
        .by_class()
        .map_err(|e| refuse(INPUT, format!("{INPUT}: the classes of S0: {e}")))?
        .into_keys()
        .filter(|c| is_vertex_class(table, c))
        .collect())
}

// ---------------------------------------------------------------------------------------------------- the report

/// What the gate did.
#[derive(Clone, Debug, Default)]
pub struct PropagatorReport {
    /// sha256 of the run model's text (gate_on_store).
    pub model_sha256: String,
    /// sha256 of the store's text (gate_on_store).
    pub store_sha256: String,
    /// The port model, and who named it.
    pub port_model: String,
    /// The run model's own name (FeynKit's `name`).
    pub model_name: String,
    /// Where S0 came from.
    pub s0_source: String,
    /// The gauge parameter's line.
    pub gauge: String,
    /// The run's name.
    pub run: String,
    /// The vertex-carrying fields `V`.
    pub vertex_fields: Vec<String>,
    /// THE pair rule's kept pairs.
    pub kept_pairs: Vec<(String, String)>,
    /// Per component: its fields, rows, columns, odd.
    pub components: Vec<String>,
    /// Per particle of a kept pair: the gate's lookup and FeynKit's.
    pub lookup: Vec<String>,
    /// The dimensions.
    pub dims: Vec<usize>,
    /// The seeds.
    pub seeds: Vec<u64>,
    /// Samples per seed and dimension.
    pub samples: usize,
    /// The decision fields (`name p`).
    pub fields: String,
    /// Numbers compared.
    pub values: usize,
    /// On-shell samples used.
    pub on_shell: usize,
    /// sha256 of every compared number.
    pub digest: String,
    /// The refusals, each line starting with its name, in [`ORDER`].
    pub failures: Vec<String>,
    /// Named limits and diagnostics (never a decision of this gate).
    pub notes: Vec<String>,
    /// The statement: [`NOT_COMPARED`], line 1 of the M13-ng statement.
    pub statement: String,
}

impl PropagatorReport {
    /// The first failure in [`ORDER`], every failure of that name in the detail.
    ///
    /// # Errors
    ///
    /// That failure.
    pub fn first_failure(&self) -> Result<(), RulesRefusal> {
        for name in ORDER {
            let hits: Vec<&String> = self.failures.iter().filter(|l| l.split(':').next() == Some(name)).collect();
            if !hits.is_empty() {
                return Err(refuse(name, hits.iter().map(|s| s.as_str()).collect::<Vec<_>>().join("; ")));
            }
        }
        Ok(())
    }

    /// The report as JSON.
    #[must_use]
    pub fn to_json(&self) -> Value {
        json!({
            "model_sha256": self.model_sha256,
            "store_sha256": self.store_sha256,
            "port_model": self.port_model,
            "model_name": self.model_name,
            "s0_source": self.s0_source,
            "gauge": self.gauge,
            "run": self.run,
            "vertex_fields": self.vertex_fields,
            "kept_pairs": self.kept_pairs,
            "components": self.components,
            "lookup": self.lookup,
            "dims": self.dims,
            "seeds": self.seeds,
            "samples": self.samples,
            "fields": self.fields,
            "values": self.values,
            "on_shell": self.on_shell,
            "digest": self.digest,
            "failures": self.failures,
            "first_failure": self.first_failure().err().map(|r| r.name),
            "notes": self.notes,
            "statement": self.statement,
        })
    }
}

// ---------------------------------------------------------------------------------------------------- coverage

/// Coverage both ways in FeynKit's lookup sense, and the inputs: per particle a field of the port and no component
/// layout; THE pair rule ([`kept_pairs`]) over `v`; per particle of a kept pair the entry FeynKit uses
/// ([`PropagatorInputs::lookup`], compared with FeynKit's own lookup when read); every entry's field in a kept pair.
/// Failures in [`ORDER`].
#[must_use]
pub fn coverage(spec: &Model, inputs: &PropagatorInputs, v: &BTreeSet<String>) -> PropagatorReport {
    let table = spec.fields();
    let mut report = PropagatorReport {
        statement: NOT_COMPARED.to_owned(),
        vertex_fields: v.iter().cloned().collect(),
        ..Default::default()
    };
    let mut failures: Vec<String> = Vec::new();
    for p in &inputs.particles {
        if p.components > 0 {
            failures.push(format!("{INPUT}: particle {}: a component layout ({} components; not covered)", p.name, p.components));
        }
        match &p.field {
            None => failures.push(format!("{INPUT}: particle {}: no field in the reverse map", p.name)),
            Some(f) if table.get(f).is_none() => failures.push(format!("{INPUT}: particle {}: its field {f} is not a field of the port", p.name)),
            _ => {}
        }
    }
    let field_of = |p: &str| inputs.particle(p).and_then(|r| r.field.clone());
    let pairs = kept_pairs(table, v);
    report.kept_pairs.clone_from(&pairs);
    let kept = kept_fields(&pairs);
    let kept_particles: Vec<&ParticleRow> =
        inputs.particles.iter().filter(|p| p.field.as_ref().is_some_and(|f| kept.contains(f))).collect();
    for f in &kept {
        if !kept_particles.iter().any(|p| p.field.as_deref() == Some::<&str>(f)) {
            failures.push(format!("{MISSING}: the field {f} of a kept pair has no particle in the file"));
        }
    }
    for p in &kept_particles {
        let own = inputs.entries.iter().filter(|e| e.particle == p.name).count();
        if own > 1 {
            failures.push(format!("{DOUBLED}: particle {}: {own} entries ({:?})", p.name, inputs.entries.iter().filter(|e| e.particle == p.name).map(|e| &e.name).collect::<Vec<_>>()));
        }
        match inputs.lookup(&p.name) {
            None => failures.push(format!("{MISSING}: particle {} (field {}): no entry, neither its own nor its antiparticle's", p.name, p.field.as_deref().unwrap_or("?"))),
            Some((i, rev, _)) => {
                let fk = p.feynkit.map_or_else(|| "not read (test route)".to_owned(), |x| format!("{x:?}"));
                report.lookup.push(format!("{}: entry {} ({}), reversed {rev}; FeynKit {fk}", p.name, i, inputs.entries[i].name));
                if let Some(fkl) = p.feynkit
                    && fkl != Some((i, rev))
                {
                    failures.push(format!("{INPUT}: particle {}: the gate's lookup ({i}, {rev}) differs from FeynKit's {fkl:?}", p.name));
                }
            }
        }
    }
    for e in &inputs.entries {
        let ok = field_of(&e.particle).is_some_and(|f| kept.contains(&f));
        if !ok {
            failures.push(format!("{EXTRA}: entry {} (particle {}, field {}): its field is in no kept pair", e.name, e.particle, field_of(&e.particle).unwrap_or_else(|| "none".to_owned())));
        }
    }
    sort_failures(&mut failures);
    report.failures = failures;
    report
}

/// The fields of the kept pairs.
fn kept_fields(pairs: &[(String, String)]) -> BTreeSet<String> {
    pairs.iter().flat_map(|(a, b)| [a.clone(), b.clone()]).collect()
}

/// In [`ORDER`] (stable).
fn sort_failures(failures: &mut [String]) {
    failures.sort_by_key(|l| ORDER.iter().position(|x| l.split(':').next() == Some(*x)).unwrap_or(ORDER.len()));
}

// ==================================================================================================== A3: the components

use sha2::{Digest, Sha256};
use symbolica::domains::rational::Rational;

use super::values::{ValueOptions, derived_dimensions, nonzero};
use crate::exact::{FieldArray, decide_in_fields, decision_fields, decision_fields_text};
use crate::fields::Space;
use crate::fingerprint::{Fingerprinter, Value as FpValue};
use crate::functional::standard_legs;
use crate::orders::{BoundSet, TermBound};
use crate::spec::GaugeParameter;

/// The tag of the sample momenta (a fixed public constant: the stream is fixed and public).
const TAG_K: u64 = 0x0070_726f_7067_5f6b;
/// The tag of the on-shell samples.
const TAG_SHELL: u64 = 0x0070_726f_7067_5f73;

/// The gauge parameter's line: the substitutions of [`crate::writer::WriterOptions::feynman_gauge`].
#[must_use]
pub fn gauge_line(spec: &Model) -> String {
    match &spec.spec().gauge_fixing {
        GaugeParameter::Number(_) => "gauge parameter fixed by the specification".to_owned(),
        GaugeParameter::Parameter(name) => {
            let subs = crate::writer::WriterOptions::feynman_gauge(spec).substitutions;
            let value = subs.iter().find(|(n, _)| n == name).map_or_else(|| "free".to_owned(), |(_, q)| q.to_string());
            format!("gauge parameter {name} = {value} (WriterOptions::feynman_gauge; declared by neither the file nor the store)")
        }
    }
}

/// The numerator's maximal bounds per term: full objects with an index of an end in `h`, summed Lorentz pairs
/// and full squares in `t`; barred objects in neither.
fn numerator_bounds(atom: &Atom) -> BoundSet {
    let mut out = BoundSet::default();
    let expanded = atom.expand();
    for term in crate::functional::terms(&expanded) {
        let mut b = TermBound::default();
        let mut dummies: BTreeMap<i64, usize> = BTreeMap::new();
        for fa in crate::functional::factors(term) {
            let (base, _) = match fa {
                AtomView::Pow(p) => p.get_base_exp(),
                other => (other, other),
            };
            let AtomView::Fun(fun) = base else { continue };
            if !(is_ufo(base, "Metric") || is_ufo(base, "P") || is_ufo(base, "Gamma") || is_ufo(base, "PSlash")) {
                continue;
            }
            let labs: Vec<Lab> = fun.iter().filter_map(|a| label(a).ok()).collect();
            if labs.iter().any(|l| l.mask == Mask::Bar) {
                continue;
            }
            if matches!(fa, AtomView::Pow(_)) {
                b.t += 1;
                b.hatted = true;
                continue;
            }
            if labs.iter().any(|l| matches!(l.name, LabName::Open(_))) || is_ufo(base, "PSlash") {
                b.h += 1;
                b.hatted = true;
            }
            for l in &labs {
                if let LabName::Dummy(d) = l.name {
                    *dummies.entry(d).or_insert(0) += 1;
                }
            }
        }
        let pairs = dummies.values().filter(|n| **n >= 2).count();
        if pairs > 0 {
            b.t += pairs;
            b.hatted = true;
        }
        out.insert(b, None);
    }
    out
}

// ---------------------------------------------------------------------------------------------------- linear algebra

/// The inverse of a square matrix modulo `p` (Gauss-Jordan, first non-zero pivot from the top), or its rank.
///
/// # Errors
///
/// The rank of a singular matrix.
pub fn inverse(f: &PrimeField, m: &[Vec<u64>]) -> Result<Vec<Vec<u64>>, usize> {
    let n = m.len();
    if m.iter().any(|r| r.len() != n) {
        return Err(0);
    }
    let mut a: Vec<Vec<u64>> = m
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mut row = r.clone();
            row.extend((0..n).map(|j| u64::from(i == j)));
            row
        })
        .collect();
    let mut rank = 0usize;
    for col in 0..n {
        let Some(piv) = (rank..n).find(|&r| a[r][col] != 0) else {
            continue;
        };
        a.swap(rank, piv);
        let inv = f.inv(a[rank][col]).map_err(|_| rank)?;
        for x in &mut a[rank] {
            *x = f.mul(*x, inv);
        }
        let pivot = a[rank].clone();
        for (r, row) in a.iter_mut().enumerate() {
            if r != rank && row[col] != 0 {
                let c = row[col];
                for (x, p) in row.iter_mut().zip(&pivot) {
                    *x = f.sub(*x, f.mul(c, *p));
                }
            }
        }
        rank += 1;
    }
    if rank < n {
        return Err(rank);
    }
    Ok(a.into_iter().map(|r| r[n..].to_vec()).collect())
}

// ---------------------------------------------------------------------------------------------------- the check

/// A connected component of the two-leg sector.
struct Comp {
    fields: Vec<String>,
    odd: bool,
    rows: Vec<String>,
    cols: Vec<String>,
    /// (row field, column field, vertex function V(row(-k), col(k)))
    blocks: Vec<(String, String, Atom)>,
}

impl Comp {
    fn name(&self) -> String {
        fields_text(&self.fields)
    }
}

/// `[a, b, ...]`, the fields in field-table order.
fn fields_text(fields: &[String]) -> String {
    format!("[{}]", fields.join(", "))
}

/// Per field: the position of its Lorentz or spinor slot and that slot's space, the internal slot dimensions.
struct Shape {
    dims: Vec<usize>,
    ls: Option<(usize, Sp)>,
}

impl Shape {
    fn of(fp: &Fingerprinter, table: &FieldTable, name: &str) -> Result<Self, String> {
        let info = table.field(name).map_err(|e| e.to_string())?;
        let mut ls = None;
        let mut dims = Vec::new();
        for (s, slot) in info.slots.iter().enumerate() {
            dims.push(fp.space_dim(&slot.space));
            let sp = match slot.space {
                Space::Lorentz => Some(Sp::L),
                Space::Spinor => Some(Sp::S),
                _ => None,
            };
            if let Some(sp) = sp {
                if ls.is_some() {
                    return Err(format!("{name}: two Lorentz or spinor slots"));
                }
                ls = Some((s, sp));
            }
        }
        Ok(Self { dims, ls })
    }

    fn size(&self) -> usize {
        self.dims.iter().product()
    }

    /// (Lorentz/spinor component, internal multi-index as a list) of a flat index (last slot fastest).
    fn split(&self, flat: usize) -> (usize, Vec<usize>) {
        let mut rest = flat;
        let mut ix = vec![0usize; self.dims.len()];
        for s in (0..self.dims.len()).rev() {
            ix[s] = rest % self.dims[s];
            rest /= self.dims[s];
        }
        match self.ls {
            Some((s, _)) => {
                let a = ix[s];
                ix.remove(s);
                (a, ix)
            }
            None => (0, ix),
        }
    }

    fn internal(&self) -> Vec<usize> {
        let mut d = self.dims.clone();
        if let Some((s, _)) = self.ls {
            d.remove(s);
        }
        d
    }
}

/// `V(a(-k), b(k))` on unit polarisations: the block `[component of a][component of b]`.
fn eval_block(fp: &Fingerprinter, a: &str, b: &str, v: &Atom, k: &[u64]) -> Result<Vec<Vec<u64>>, String> {
    let da = fp.slot_dims(a).map_err(|e| e.to_string())?;
    let db = fp.slot_dims(b).map_err(|e| e.to_string())?;
    let (na, nb): (usize, usize) = (da.iter().product(), db.iter().product());
    let n = na * nb;
    let p = fp.field().p();
    let minus: Vec<u64> = k.iter().map(|x| (p - x % p) % p).collect();
    let momenta: Vec<Vec<Vec<u64>>> = (0..n).map(|_| vec![minus.clone(), k.to_vec()]).collect();
    let flat = |dims: &[usize], ix: &[usize]| -> usize { ix.iter().zip(dims).fold(0usize, |acc, (i, d)| acc * d + i) };
    let mut sa = vec![n];
    sa.extend(&da);
    let mut sb = vec![n];
    sb.extend(&db);
    let pa = FieldArray::from_fn(&sa, |ix| u64::from(flat(&da, &ix[1..]) == ix[0] / nb));
    let pb = FieldArray::from_fn(&sb, |ix| u64::from(flat(&db, &ix[1..]) == ix[0] % nb));
    let s = fp.explicit_samples(&[a, b], &momenta, vec![pa, pb], None).map_err(|e| e.to_string())?;
    let vals = fp.evaluate(v, &s).map_err(|e| e.to_string())?;
    let mut out = vec![vec![0u64; nb]; na];
    for (i, x) in vals.into_iter().enumerate() {
        out[i / nb][i % nb] = x;
    }
    Ok(out)
}

/// The two-leg sector of `S0` as components (union-find over the classes; fields in table order).
/// The components, the odd-mixing refusals, the fields of the components they refuse.
type Sector = (Vec<Comp>, Vec<String>, BTreeSet<String>);

fn components(table: &FieldTable, s0: &LocalFunctional) -> Result<Sector, String> {
    let parts = s0.by_class().map_err(|e| e.to_string())?;
    let classes: Vec<(Vec<String>, LocalFunctional)> =
        parts.into_iter().filter(|(c, _)| c.len() == 2 && !is_vertex_class(table, c)).collect();
    let mut names: Vec<String> = classes.iter().flat_map(|(c, _)| c.clone()).collect::<BTreeSet<_>>().into_iter().collect();
    names.sort_by_key(|n| table.order(n).unwrap_or(usize::MAX));
    let mut parent: Vec<usize> = (0..names.len()).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let pos = |n: &str| names.iter().position(|x| x == n).expect("listed");
    for (c, _) in &classes {
        let (a, b) = (root(&mut parent, pos(&c[0])), root(&mut parent, pos(&c[1])));
        parent[a] = b;
    }
    let mut groups: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for (i, n) in names.iter().enumerate() {
        let r = root(&mut parent, i);
        groups.entry(r).or_default().push(n.clone());
    }
    let mut out = Vec::new();
    let mut mixing = Vec::new();
    let mut mixed = BTreeSet::new();
    let mut groups: Vec<Vec<String>> = groups.into_values().collect();
    groups.sort_by_key(|g| table.order(&g[0]).unwrap_or(usize::MAX));
    for fields in groups {
        let infos: Vec<_> = fields.iter().map(|f| table.field(f).map_err(|e| e.to_string())).collect::<Result<_, _>>()?;
        let odd = infos[0].odd;
        if infos.iter().any(|i| i.odd != odd) {
            return Err(format!("the component {fields:?} mixes even and odd fields"));
        }
        let (rows, cols): (Vec<String>, Vec<String>) = if odd {
            let rows = infos.iter().filter(|i| matches!(i.kind, FieldKind::FermionBar | FieldKind::Antighost)).map(|i| i.name.clone()).collect();
            let cols = infos.iter().filter(|i| matches!(i.kind, FieldKind::Fermion | FieldKind::Ghost)).map(|i| i.name.clone()).collect();
            (rows, cols)
        } else {
            (fields.clone(), fields.clone())
        };
        if odd && infos.iter().any(|i| !matches!(i.kind, FieldKind::FermionBar | FieldKind::Antighost | FieldKind::Fermion | FieldKind::Ghost)) {
            return Err(format!("the odd component {fields:?} holds a field that is neither barred nor unbarred"));
        }
        let mut blocks = Vec::new();
        let mut bad = false;
        for (c, part) in classes.iter().filter(|(c, _)| fields.contains(&c[0])) {
            if odd {
                let rb = rows.iter().filter(|r| c.contains(*r)).count();
                let both_rows = c.iter().all(|x| rows.contains(x));
                let both_cols = c.iter().all(|x| cols.contains(x));
                if both_rows || both_cols || rb != 1 {
                    mixing.push(format!(
                        "{MIXING}: the odd two-leg class {c:?} of S0 pairs two {} fields: no particle entry expresses it",
                        if both_rows { "barred" } else { "unbarred" }
                    ));
                    bad = true;
                    continue;
                }
                let r = c.iter().find(|x| rows.contains(*x)).expect("one row").clone();
                let col = c.iter().find(|x| cols.contains(*x)).expect("one column").clone();
                let legs = standard_legs(table, &[&r, &col]).map_err(|e| e.to_string())?;
                blocks.push((r.clone(), col.clone(), part.vertex_function(table, &legs, true).map_err(|e| e.to_string())?));
            } else {
                let pairs: Vec<(String, String)> = if c[0] == c[1] {
                    vec![(c[0].clone(), c[0].clone())]
                } else {
                    vec![(c[0].clone(), c[1].clone()), (c[1].clone(), c[0].clone())]
                };
                for (r, col) in pairs {
                    let legs = standard_legs(table, &[&r, &col]).map_err(|e| e.to_string())?;
                    blocks.push((r.clone(), col.clone(), part.vertex_function(table, &legs, true).map_err(|e| e.to_string())?));
                }
            }
        }
        if bad {
            mixed.extend(fields);
        } else {
            out.push(Comp {
                fields,
                odd,
                rows,
                cols,
                blocks,
            });
        }
    }
    Ok((out, mixing, mixed))
}

/// The bounds of S0's two-leg parts.
fn s0_bounds(table: &FieldTable, s0: &LocalFunctional) -> Result<BoundSet, String> {
    let mut b = BoundSet::default();
    for (c, part) in s0.by_class().map_err(|e| e.to_string())? {
        if c.len() == 2 && !is_vertex_class(table, &c) {
            b.extend(&BoundSet::of_functional_terms(&part).map_err(|e| e.to_string())?);
        }
    }
    Ok(b)
}

/// Per check key: zero (equal, or singular for a mass) in each decision field, and the first difference.
#[derive(Default)]
struct Ledger {
    zero: BTreeMap<(usize, String), Vec<bool>>,
    first: BTreeMap<(usize, String), String>,
}

impl Ledger {
    fn note(&mut self, order: usize, key: &str, fi: usize, zero: bool, detail: impl FnOnce() -> String) {
        let e = self.zero.entry((order, key.to_owned())).or_insert_with(|| vec![true; decision_fields().len()]);
        if !zero && e[fi] {
            e[fi] = false;
            self.first.entry((order, key.to_owned())).or_insert_with(detail);
        }
    }
}

/// The gate on one run model: coverage both ways (FeynKit's lookup), then per connected two-leg component of `s0`
/// the inverse, the mixing, the masses, the denominators and the values (module documentation). `v` is the set of
/// vertex-carrying fields ([`vertex_fields`]); `opts` gives the seeds, samples and (a diagnostic's) dimensions.
///
/// # Errors
///
/// [`INPUT`]: an input this cannot read at all (the classes of `S0`, a field of a component, the fingerprinter).
#[allow(clippy::too_many_lines)]
pub fn check(
    spec: &Model,
    s0: &LocalFunctional,
    inputs: &PropagatorInputs,
    v: &BTreeSet<String>,
    opts: &ValueOptions,
) -> Result<PropagatorReport, RulesRefusal> {
    let table = spec.fields();
    let input = |d: String| refuse(INPUT, format!("{INPUT}: {d}"));
    // 0., 1. the inputs, the pair rule and coverage both ways
    let mut report = coverage(spec, inputs, v);
    let mut failures = std::mem::take(&mut report.failures);
    report.fields = decision_fields_text();
    report.seeds.clone_from(&opts.seeds);
    report.samples = opts.samples.max(1);
    report.gauge = gauge_line(spec);
    report.notes.push(
        "named limit: propagators are checked in the file's gauge only (the substitutions of WriterOptions::feynman_gauge); a file written in another gauge is refused, not checked".to_owned(),
    );
    let gauge_subs: Vec<(String, Rational)> = match &spec.spec().gauge_fixing {
        GaugeParameter::Parameter(_) => crate::writer::WriterOptions::feynman_gauge(spec).substitutions,
        GaugeParameter::Number(_) => Vec::new(),
    };
    if let GaugeParameter::Parameter(name) = &spec.spec().gauge_fixing
        && inputs.declared.iter().any(|d| d == name)
    {
        failures.push(format!("{INPUT}: the file declares a parameter {name}, the port's gauge parameter"));
    }
    let kept = kept_fields(&report.kept_pairs);
    let kept_particles: Vec<&ParticleRow> =
        inputs.particles.iter().filter(|p| p.field.as_ref().is_some_and(|f| kept.contains(f))).collect();
    let resolved: BTreeMap<String, (usize, bool)> =
        kept_particles.iter().filter_map(|p| inputs.lookup(&p.name).map(|(i, r, _)| (p.name.clone(), (i, r)))).collect();
    // 2. the components
    let (comps, odd_mixing, mixed) = components(table, s0).map_err(|e| input(format!("the two-leg sector of S0: {e}")))?;
    failures.extend(odd_mixing);
    for c in &comps {
        report.components.push(format!("{} rows {:?} columns {:?}{}", c.name(), c.rows, c.cols, if c.odd { " odd" } else { "" }));
    }
    for f in &kept {
        // a component refused for an odd mixing is not inverted
        if !mixed.contains(f) && !comps.iter().any(|c| c.fields.contains(f)) {
            failures.push(format!("{SINGULAR}: the two-leg form of [{f}] is not invertible (S0 has no two-leg class of it)"));
        }
    }
    // dimensions: S0's two-leg parts and the numerators
    let dims: Vec<usize> = if let Some(d) = &opts.dims {
        d.clone()
    } else {
        let mut b = s0_bounds(table, s0).map_err(|e| input(format!("the bounds of S0's two-leg parts: {e}")))?;
        for e in &inputs.entries {
            b.extend(&numerator_bounds(&e.numerator));
        }
        derived_dimensions(&b).map_err(|(x, needed)| input(format!("a bound h = {}, t = {} needs D up to {needed}", x.h, x.t)))?
    };
    report.dims.clone_from(&dims);
    // 3. the values, in every decision field
    let df = decision_fields();
    let n = opts.samples.max(1);
    let mut ledger = Ledger::default();
    let mut singular: BTreeMap<String, String> = BTreeMap::new();
    let mut texts: BTreeMap<String, String> = BTreeMap::new();
    let mut digest = Sha256::new();
    let pos = |name: &str| ORDER.iter().position(|x| *x == name).expect("in ORDER");
    for (fi, dfield) in df.iter().enumerate() {
        let field = &dfield.field;
        let p = field.p();
        for &dim in &dims {
            for &seed in &opts.seeds {
                let base = Fingerprinter::new(spec, field.clone(), dim)
                    .and_then(|f| f.with_seed(seed))
                    .map_err(|e| input(format!("the fingerprinter (D = {dim}, seed {seed}): {e}")))?;
                let values: Vec<(&str, FpValue)> = gauge_subs.iter().map(|(n, q)| (n.as_str(), FpValue::Scalar(q.clone()))).collect();
                let fp = base.with_values(values).map_err(|e| input(format!("the gauge substitutions {gauge_subs:?}: {e}")))?;
                let rep = fp.representation().clone();
                let i_unit = rep.i();
                // a parameter by its OWN name, through the port (module documentation)
                let param = |name: &str| -> Result<u64, String> {
                    fp.scalar_value(name).map_err(|e| format!("the parameter {name}, valued by its own name through the port: {e}"))
                };
                for (ci, c) in comps.iter().enumerate() {
                    let shapes: BTreeMap<String, Shape> = c
                        .fields
                        .iter()
                        .map(|f| Shape::of(&fp, table, f).map(|s| (f.clone(), s)))
                        .collect::<Result<_, _>>()
                        .map_err(|e| input(format!("component {}: {e}", c.name())))?;
                    let offsets = |list: &[String]| -> (BTreeMap<String, usize>, usize) {
                        let mut o = BTreeMap::new();
                        let mut at = 0usize;
                        for f in list {
                            o.insert(f.clone(), at);
                            at += shapes[f].size();
                        }
                        (o, at)
                    };
                    let (roff, nr) = offsets(&c.rows);
                    let (coff, nc) = offsets(&c.cols);
                    let assemble = |k: &[u64]| -> Result<Vec<Vec<u64>>, String> {
                        let mut m = vec![vec![0u64; nc]; nr];
                        for (r, col, atom) in &c.blocks {
                            let b = eval_block(&fp, r, col, atom, k)?;
                            for (a, brow) in b.iter().enumerate() {
                                for (bb, x) in brow.iter().enumerate() {
                                    m[roff[r] + a][coff[col] + bb] = *x;
                                }
                            }
                        }
                        Ok(m)
                    };
                    let inv_at = |k: &[u64]| -> Result<Result<Vec<Vec<u64>>, usize>, String> {
                        let m = assemble(k)?;
                        if nr != nc {
                            return Ok(Err(0));
                        }
                        Ok(inverse(field, &m).map(|inv| inv.into_iter().map(|r| r.into_iter().map(|x| field.mul(x, i_unit)).collect()).collect()))
                    };
                    let wc: Vec<&String> = c.fields.iter().filter(|f| v.contains(*f)).collect();
                    for j in 0..n {
                        let k: Vec<u64> = (0..dim).map(|mu| nonzero(&[TAG_K, seed, dim as u64, p, ci as u64, j as u64, mu as u64], p)).collect();
                        let mk: Vec<u64> = k.iter().map(|x| field.neg(*x)).collect();
                        let g_plus = inv_at(&k).map_err(|e| input(format!("component {} (D = {dim}): {e}", c.name())))?;
                        let g_minus = inv_at(&mk).map_err(|e| input(format!("component {} (D = {dim}): {e}", c.name())))?;
                        let (g_plus, g_minus) = match (g_plus, g_minus) {
                            (Ok(a), Ok(b)) => (a, b),
                            (Err(rank), _) | (_, Err(rank)) => {
                                singular.entry(c.name()).or_insert_with(|| {
                                    format!("{SINGULAR}: the two-leg form of {} is not invertible ({} {}, D = {dim}, seed {seed}, sample {j}, rank {rank} of {nr})", c.name(), dfield.name, p)
                                });
                                continue;
                            }
                        };
                        // mixing: blocks between vertex-carrying fields that are not partners
                        for x in &wc {
                            for y in &wc {
                                let (rx, cy) = if c.odd {
                                    if !c.cols.contains(*x) || !c.rows.contains(*y) {
                                        continue;
                                    }
                                    ((*x).clone(), (*y).clone())
                                } else {
                                    ((*x).clone(), (*y).clone())
                                };
                                if partner(table, &rx).as_deref() == Some(cy.as_str()) {
                                    continue;
                                }
                                // G's rows are the K's columns
                                let (go, gn) = (coff[&rx], shapes[&rx].size());
                                let (ho, hn) = (roff[&cy], shapes[&cy].size());
                                let zero = (0..gn).all(|a| (0..hn).all(|b| g_plus[go + a][ho + b] == 0));
                                ledger.note(pos(MIXING), &format!("{rx} {cy}"), fi, zero, || {
                                    format!("{MIXING}: the block of i K^-1 between {rx} and {cy} (vertex-carrying, not particle and antiparticle) is not zero ({} {}, D = {dim}, seed {seed}, sample {j}; component {})", dfield.name, p, c.name())
                                });
                            }
                        }
                        // the particles of this component
                        for pr in kept_particles.iter().filter(|q| q.field.as_ref().is_some_and(|f| c.fields.contains(f))) {
                            let x = pr.field.clone().expect("kept");
                            let Some(xbar) = partner(table, &x) else { continue };
                            let kin = Kinematics {
                                rep: &rep,
                                k: k.clone(),
                                param: &param,
                            };
                            let msq = match scalar_value(pr.mass_squared.as_view(), &kin) {
                                Ok(v) => v,
                                Err(e) => {
                                    texts.entry(format!("mass {}", pr.name)).or_insert_with(|| format!("{TEXT}: particle {}: its M^2 {}: {e}", pr.name, plain(pr.mass_squared.as_view())));
                                    continue;
                                }
                            };
                            // the mass against S0's pole: K singular on the shell k^2 = M^2
                            let mut salt = 0u64;
                            let kon: Vec<u64> = loop {
                                let mut kk: Vec<u64> = (0..dim)
                                    .map(|mu| nonzero(&[TAG_SHELL, seed, dim as u64, p, ci as u64, j as u64, mu as u64, salt], p))
                                    .collect();
                                // g_00 (k^0)^2 = M^2 - sum_{i >= 1} g_ii (k^i)^2
                                let mut s = msq;
                                for (mu, x) in kk.iter().enumerate().skip(1) {
                                    s = field.sub(s, field.mul(rep.metric()[mu], field.mul(*x, *x)));
                                }
                                s = field.mul(s, field.inv(rep.metric()[0]).map_err(|e| input(format!("g_00: {e}")))?);
                                if s == 0 {
                                    kk[0] = 0;
                                    break kk;
                                }
                                if field.is_nonzero_square(s) {
                                    kk[0] = field.sqrt(s).map_err(|e| input(format!("a square root: {e}")))?;
                                    break kk;
                                }
                                salt += 1;
                            };
                            report.on_shell += 1;
                            let on = inv_at(&kon).map_err(|e| input(format!("component {} on shell: {e}", c.name())))?;
                            ledger.note(pos(MASS), &pr.name, fi, on.is_err(), || {
                                format!("{MASS}: particle {} (M^2 = {}): its component {} is invertible on the shell k^2 = M^2 ({} {}, D = {dim}, seed {seed}, sample {j}): no pole of S0 there", pr.name, plain(pr.mass_squared.as_view()), c.name(), dfield.name, p)
                            });
                            // the entry FeynKit uses
                            let Some(&(ei, reversed)) = resolved.get(&pr.name) else { continue };
                            let e = &inputs.entries[ei];
                            // the denominator text of the entry, against M^2 of ITS particle
                            if let Some(ep) = inputs.particle(&e.particle) {
                                match (scalar_value(e.denominator.as_view(), &kin), scalar_value(ep.mass_squared.as_view(), &kin)) {
                                    (Ok(d), Ok(em2)) => {
                                        let want = field.sub(dot(field, &rep, &k, &k, Mask::Full), em2);
                                        ledger.note(pos(DENOMINATOR), &e.name, fi, d == want, || {
                                            format!("{DENOMINATOR}: entry {} (particle {}): the denominator {} is not P^2 - M^2 with M^2 = {} ({} {}, D = {dim}, seed {seed}, sample {j})", e.name, e.particle, plain(e.denominator.as_view()), plain(ep.mass_squared.as_view()), dfield.name, p)
                                        });
                                    }
                                    (Err(err), _) | (_, Err(err)) => {
                                        texts.entry(format!("den {}", e.name)).or_insert_with(|| format!("{TEXT}: entry {}: the denominator {}: {err}", e.name, plain(e.denominator.as_view())));
                                    }
                                }
                            }
                            // the written block: the template at P = k (idx(1,2) = x), or reversed (P = -k, transposed)
                            let sx = &shapes[&x];
                            let Some(sxb) = shapes.get(&xbar) else {
                                ledger.note(pos(VALUE), &pr.name, fi, false, || {
                                    format!("{VALUE}: particle {} (field {x}): its partner {xbar} is not in the component {} of S0: i K^-1 has no block for its line", pr.name, c.name())
                                });
                                continue;
                            };
                            if sx.internal() != sxb.internal() {
                                failures.push(format!("{INPUT}: the internal slots of {x} and {xbar} differ"));
                                continue;
                            }
                            let (row_sp, col_sp) = (sx.ls.map(|s| s.1), sxb.ls.map(|s| s.1));
                            let nmat = if reversed {
                                let kin_m = Kinematics {
                                    rep: &rep,
                                    k: mk.clone(),
                                    param: &param,
                                };
                                numerator_matrix(&e.numerator, &kin_m, col_sp, row_sp).map(|m| {
                                    let (r, cc) = (m.len(), m.first().map_or(0, Vec::len));
                                    (0..cc).map(|a| (0..r).map(|b| m[b][a]).collect()).collect::<Vec<Vec<u64>>>()
                                })
                            } else {
                                numerator_matrix(&e.numerator, &kin, row_sp, col_sp)
                            };
                            let nmat = match nmat {
                                Ok(m) => m,
                                Err(err) => {
                                    texts.entry(format!("num {} {}", e.name, pr.name)).or_insert_with(|| format!("{TEXT}: entry {} read for {} (reversed {reversed}): {err}", e.name, pr.name));
                                    continue;
                                }
                            };
                            let den = field.sub(dot(field, &rep, &k, &k, Mask::Full), msq);
                            let Ok(inv_den) = field.inv(den) else {
                                singular.entry(c.name()).or_insert_with(|| format!("{SINGULAR}: the two-leg form of {} is not invertible (a sample on the pole k^2 = M^2 of {})", c.name(), pr.name));
                                continue;
                            };
                            // the expected block: G[x][xbar](k) for x unbarred, G[xbar][x](-k)^T for x barred
                            let xb = table.field(&x).map(|i| barred(i.kind)).unwrap_or(false);
                            let expected = |a: usize, b: usize| -> u64 {
                                if xb {
                                    // G rows: K's columns; for odd K's columns are unbarred = xbar
                                    let (ro, co) = (coff[&xbar], roff[&x]);
                                    g_minus[ro + b][co + a]
                                } else {
                                    let (ro, co) = (coff[&x], roff[&xbar]);
                                    g_plus[ro + a][co + b]
                                }
                            };
                            let mut all = true;
                            let mut first: Option<(usize, usize, u64, u64)> = None;
                            for a in 0..sx.size() {
                                let (la, ia) = sx.split(a);
                                for b in 0..sxb.size() {
                                    let (lb, ib) = sxb.split(b);
                                    let w = if ia == ib { field.mul(nmat[la][lb], inv_den) } else { 0 };
                                    let ex = expected(a, b);
                                    report.values += 1;
                                    digest.update(fi.to_le_bytes());
                                    digest.update(ex.to_le_bytes());
                                    digest.update(w.to_le_bytes());
                                    if w != ex {
                                        all = false;
                                        first.get_or_insert((a, b, ex, w));
                                    }
                                }
                            }
                            ledger.note(pos(VALUE), &pr.name, fi, all, || {
                                let (a, b, ex, w) = first.unwrap_or_default();
                                format!(
                                    "{VALUE}: particle {} (field {x}, entry {}, reversed {reversed}): the written block over P^2 - M^2 differs from i K^-1 of component {} at ({a}, {b}): expected {ex}, written {w} ({} {}, D = {dim}, seed {seed}, sample {j})",
                                    pr.name, e.name, c.name(), dfield.name, p
                                )
                            });
                        }
                    }
                }
            }
        }
    }
    // 4. the decisions
    failures.extend(texts.into_values());
    failures.extend(singular.into_values());
    for ((order, key), zero) in &ledger.zero {
        let decided = decide_in_fields(|i, _| Ok::<bool, String>(zero[i]), |r| r.to_string());
        let name = ORDER[*order];
        let fail = match decided {
            Ok(true) => None,
            Ok(false) => Some(ledger.first.get(&(*order, key.clone())).cloned().unwrap_or_else(|| format!("{name}: {key}"))),
            Err(e) => Some(format!("{name}: {key}: the decision fields disagree ({e})")),
        };
        // for a mass the "zero" side is the pole (singular everywhere)
        if let Some(f) = fail {
            failures.push(f);
        }
    }
    sort_failures(&mut failures);
    report.failures = failures;
    report.digest = format!("{:x}", digest.finalize());
    Ok(report)
}

// ==================================================================================================== A4: the store route

/// The statement line once the gate has passed AND been attacked.
#[must_use]
pub fn statement(model_sha256: &str, run: &str, gauge: &str) -> String {
    format!("propagators: compared with S0 (M13-ng propagator gate, m13_ng::propagators) on {model_sha256}, run {run}; {gauge}")
}

// ---------------------------------------------------------------------------------------------------- the store route

/// Every occurrence of `f` read against the port's field table: as many slot labels as the field has slots, each label
/// of its slot's space (the label's head and its arguments but the number, [`crate::functional::fresh`]).
fn shaped_under(table: &FieldTable, f: &LocalFunctional) -> Result<(), String> {
    fn same_space(a: AtomView, b: AtomView) -> bool {
        match (a, b) {
            (AtomView::Fun(x), AtomView::Fun(y)) => {
                let n = x.get_nargs();
                x.get_symbol() == y.get_symbol() && n == y.get_nargs() && x.iter().zip(y.iter()).take(n.saturating_sub(1)).all(|(p, q)| p == q)
            }
            _ => false,
        }
    }
    for m in f.density().monomials().map_err(|e| e.to_string())? {
        for o in &m.occurrences {
            let info = table.field(&o.field).map_err(|e| e.to_string())?;
            if o.slots.len() != info.slots.len() {
                return Err(format!("an occurrence of {} has {} slot labels, the port's field {} slots", o.field, o.slots.len(), info.slots.len()));
            }
            for (l, slot) in o.slots.iter().zip(&info.slots) {
                if !same_space(l.as_view(), crate::functional::fresh(&slot.space).as_view()) {
                    return Err(format!("the label {l} of an occurrence of {} is not of the port's slot space {}", o.field, slot.space.key()));
                }
            }
        }
    }
    Ok(())
}

/// The store's `S0` entry ALONE, parsed under `spec`, equal by value to `Brst::new(spec).action()` (the gauge
/// parameter free, sampled like any parameter; decision fields; D = 4, 6, 8). Returns the store's `S0`.
///
/// # Errors
///
/// [`INPUT`] "S0 differs: ...": no `S0` entry, an `S0` that does not parse under the named port, keys other than
/// `(0, 0)`, a difference by value or a disagreement of the fields.
pub fn s0_cross_check(spec: &Model, store: &Value) -> Result<LocalFunctional, RulesRefusal> {
    let name = spec.name();
    let differs = |d: String| refuse(INPUT, format!("{INPUT}: S0 differs: {d}"));
    let s0 = store["entries"]
        .as_array()
        .into_iter()
        .flatten()
        .find(|e| e["name"] == "S0")
        .ok_or_else(|| differs("the store has no S0 entry".to_owned()))?;
    let mut mini = json!({ "target": store.get("target").cloned().unwrap_or(json!(1)), "entries": [s0] });
    if let Some(h) = store.get("header") {
        mini["header"] = h.clone();
    }
    let one = crate::store::OrderStore::from_value(spec, &mini)
        .map_err(|e| differs(format!("the store's S0 does not parse under the named port {name}: {e}")))?;
    let entry = one.entry("S0").ok_or_else(|| differs("no S0 after parsing".to_owned()))?;
    if entry.laurent.keys().any(|k| *k != (0, 0)) || entry.laurent.is_empty() {
        return Err(differs(format!("the store's S0 has the keys {:?}, not (0, 0) alone", entry.laurent.keys().collect::<Vec<_>>())));
    }
    let s0f = entry.laurent[&(0, 0)].clone();
    shaped_under(spec.fields(), &s0f).map_err(|e| differs(format!("the store's S0 does not parse under the named port {name}: {e}")))?;
    let brst = crate::brst::Brst::new(spec);
    let action = brst.action().map_err(|e| differs(format!("Brst::new(&spec).action() of {name}: {e}")))?;
    let mut zero = vec![true; decision_fields().len()];
    for (fi, d) in decision_fields().iter().enumerate() {
        for dim in crate::fingerprint::DEFAULT_DIMENSIONS {
            let fp = Fingerprinter::new(spec, d.field.clone(), dim).map_err(|e| differs(format!("the fingerprinter: {e}")))?;
            let eq = fp.equal(&s0f, action, 2).map_err(|e| differs(format!("the comparison (D = {dim}): {e}")))?;
            zero[fi] &= eq;
        }
    }
    match decide_in_fields(|i, _| Ok::<bool, String>(zero[i]), |r| r.to_string()) {
        Ok(true) => Ok(s0f),
        Ok(false) => Err(differs(format!(
            "the store's S0 and Brst::new(&spec).action() of the named port {name} differ by value (the gauge parameter free; decision fields; D = 4, 6, 8)"
        ))),
        Err(e) => Err(differs(format!("the decision fields disagree: {e}"))),
    }
}

/// The gate on a run model and the store it was written from, the CALLER naming the port model: the store's `S0`
/// cross-checked first ([`s0_cross_check`]), the model admitted ([`NetModel::from_text`]), `V` from the values
/// stage's `expected_nonzero` of the store's own vertex entries ([`super::diagnose`]) and S0's vertex classes, the
/// stage [`super::names`] on the same file (as [`super::admit`] runs it), then [`check`].
///
/// # Errors
///
/// [`INPUT`] (an unknown or symbolic port model, a store naming another model, "S0 differs", a store that does not
/// parse, a flavour mismatch); [`super::ADMISSION`]; the diagnostic's refusals.
pub fn gate_on_store_for_port(model_text: &str, store_text: &str, port: &str, run: &str) -> Result<PropagatorReport, RulesRefusal> {
    let input = |d: String| refuse(INPUT, format!("{INPUT}: {d}"));
    let model_sha256 = crate::group_graphs::sha256_hex(model_text.as_bytes());
    let store_sha256 = crate::group_graphs::sha256_hex(store_text.as_bytes());
    let spec = Model::builtin(port).map_err(|e| input(format!("the named port model {port}: {e}")))?;
    let doc: Value = serde_json::from_str(store_text).map_err(|e| input(format!("the store is not JSON: {e}")))?;
    if let Some(named) = doc.get("header").unwrap_or(&doc).get("model").and_then(Value::as_str)
        && named != port
    {
        return Err(input(format!("the store names the port model {named}; the caller names {port}")));
    }
    let s0 = s0_cross_check(&spec, &doc)?;
    if spec.is_symbolic() {
        return Err(input(format!("the named port model {port} has a symbolic multiplicity (not covered by slice A)")));
    }
    let lower = crate::store::OrderStore::from_json(&spec, store_text).map_err(|e| input(format!("the store (sha256 {store_sha256}): {e}")))?;
    // the stage `names`' regularization check on the file's JSON, before the model's admission, as `admit`
    // runs it
    if let Ok(d) = serde_json::from_str::<Value>(model_text) {
        super::names::first_failure(&super::names::regularization(&d))?;
    }
    let m = NetModel::from_text(model_text).map_err(|e| refuse(super::ADMISSION, format!("[{}] {}", e.name, e.detail)))?;
    if super::flavoured(&m)? != spec.is_symbolic() {
        return Err(input(format!("the run model's flavour group does not match the port model {port}")));
    }
    let required: BTreeSet<String> = lower.entries().iter().filter(|e| e.vertex).map(|e| e.name.clone()).collect();
    let expected = super::values::expected_of_store(&lower, &required);
    let meta = super::meta_of_store(&lower, &required);
    let diag = super::diagnose(&spec, model_text, &expected, &meta, &ValueOptions::default())?;
    // the stage `names` on the same file, as `admit` runs it: before the gate
    super::names::first_failure(&diag.names)?;
    let mut report = gate_on_admitted(&spec, &m, &s0, &diag.values.expected_nonzero)?;
    report.model_sha256 = model_sha256;
    report.store_sha256.clone_from(&store_sha256);
    report.port_model = format!("port model named by the caller: {port}");
    report.model_name = m.model.name().to_owned();
    report.s0_source = format!(
        "the S0 entry of the store (sha256 {store_sha256}), equal by value to Brst::new(&spec).action() of {port} (the gauge parameter free; decision fields; D = 4, 6, 8)"
    );
    report.run = run.to_owned();
    report.notes.push(format!(
        "V: the values stage's expected_nonzero ({} groups) of the store's vertex entries {required:?} (super::diagnose, the store as written) and S0's vertex classes",
        diag.values.expected_nonzero.len()
    ));
    report.notes.push(format!(
        "the diagnostic of the same run (NOT this gate's decision): coverage {} failures, metadata {}, values {} failures",
        diag.coverage.len(),
        diag.metadata.len(),
        diag.values.failures.len()
    ));
    Ok(report)
}

/// THE gate entry on an admitted run model `m` of the port `spec` (the crate-visible entry [`super::admit`] calls,
/// and `PublicationCheck` at its step 5; the store route calls it too): `V` from the values stage's
/// `expected_nonzero` and S0's vertex classes ([`s0_vertex_classes`], [`vertex_fields`]), then [`check`] on the
/// file's entries as FeynKit parsed them ([`PropagatorInputs::from_model`]). `s0` is the caller's: inside
/// [`super::admit`], the `S0` entry of the tagged path's store. Reads the spec, the [`NetModel`] and the
/// fingerprinter only.
///
/// # Errors
///
/// [`INPUT`]: a port with a symbolic multiplicity ([`NOT_RUN_NG`]); those of [`check`] and of the inputs.
pub fn gate_on_admitted(
    spec: &Model,
    m: &NetModel,
    s0: &LocalFunctional,
    expected_nonzero: &BTreeSet<super::Group>,
) -> Result<PropagatorReport, RulesRefusal> {
    if spec.is_symbolic() {
        return Err(refuse(INPUT, format!("{INPUT}: the port model {} has a symbolic multiplicity: {NOT_RUN_NG}", spec.name())));
    }
    let mut classes: Vec<Vec<String>> = expected_nonzero.iter().map(|g| g.fields.clone()).collect();
    classes.extend(s0_vertex_classes(spec.fields(), s0)?);
    let v = vertex_fields(spec.fields(), &classes);
    let inputs = PropagatorInputs::from_model(m)?;
    check(spec, s0, &inputs, &v, &ValueOptions::default())
}

/// [`gate_on_store_for_port`] with the port model the store names (`header.model`).
///
/// # Errors
///
/// [`INPUT`] "the store names no port model"; those of [`gate_on_store_for_port`].
pub fn gate_on_store(model_text: &str, store_text: &str, run: &str) -> Result<PropagatorReport, RulesRefusal> {
    let doc: Value = serde_json::from_str(store_text).map_err(|e| refuse(INPUT, format!("{INPUT}: the store is not JSON: {e}")))?;
    let Some(port) = doc.get("header").unwrap_or(&doc).get("model").and_then(Value::as_str) else {
        return Err(refuse(INPUT, format!("{INPUT}: the store names no port model (header.model)")));
    };
    gate_on_store_for_port(model_text, store_text, port, run)
}

// ==================================================================================================== the net

/// The net's refusal: beside the gate, never the gate.
pub const BLOCK_NET: &str = "m13ng_propagator_block_net";
/// The full sha256 of the one-family model file that [`block_net`] compares with (the unpacked fixture
/// `multiplet/sm1f_multiplet_exact_rank.json.gz`); it takes no other file on that side.
pub const ACCEPTED_RUN: &str = "829a8ed517ee4cb1d89a1c85c6922de31c3320da7d3756829a8d8c819066f5ae";

/// What [`block_net`] found: a distinct type, never the gate's [`PropagatorReport`]; it never sets a statement.
#[derive(Clone, Debug)]
pub struct NetReport {
    /// What the net states.
    pub name: String,
    /// sha256 of the compared model's text.
    pub model_sha256: String,
    /// sha256 of the reference model's text ([`ACCEPTED_RUN`]).
    pub accepted_sha256: String,
    /// Entries compared, equal in order.
    pub entries: usize,
}

/// THE NET: the `propagators` block of `model_text` equals the reference model's block, entry by entry IN ORDER
/// (FeynKit's lookup takes the first match), as JSON values. `accepted_text` must hash to `accepted_sha256`, and that
/// must be [`ACCEPTED_RUN`]. Reads the two texts' JSON only.
///
/// # Errors
///
/// [`BLOCK_NET`]: an accepted text that does not hash to the digest given, another accepted digest, a text that is not
/// JSON or has no `propagators` list, the first differing index with both entries (a missing entry included).
pub fn block_net(model_text: &str, accepted_text: &str, accepted_sha256: &str) -> Result<NetReport, RulesRefusal> {
    let net = |d: String| refuse(BLOCK_NET, format!("{BLOCK_NET}: {d}"));
    let got = crate::group_graphs::sha256_hex(accepted_text.as_bytes());
    if got != accepted_sha256 {
        return Err(net(format!("the accepted text's sha256 is {got}, not the {accepted_sha256} given")));
    }
    if accepted_sha256 != ACCEPTED_RUN {
        return Err(net(format!("{accepted_sha256} is not the one-family reference model {ACCEPTED_RUN}")));
    }
    let block = |t: &str, what: &str| -> Result<Vec<Value>, RulesRefusal> {
        let v: Value = serde_json::from_str(t).map_err(|e| net(format!("{what} is not JSON: {e}")))?;
        v.get("propagators")
            .and_then(Value::as_array)
            .cloned()
            .ok_or_else(|| net(format!("{what} has no propagators list")))
    };
    let (a, b) = (block(model_text, "the model")?, block(accepted_text, "the reference model")?);
    for i in 0..a.len().max(b.len()) {
        let (x, y) = (a.get(i), b.get(i));
        if x != y {
            let show = |e: Option<&Value>| e.map_or_else(|| "no entry".to_owned(), ToString::to_string);
            return Err(net(format!(
                "entry {i}: the model's {} | the reference model's {} ({} and {} entries)",
                show(x),
                show(y),
                a.len(),
                b.len()
            )));
        }
    }
    Ok(NetReport {
        name: "the N_g run model's propagator block is the block of the one-family reference model".to_owned(),
        model_sha256: crate::group_graphs::sha256_hex(model_text.as_bytes()),
        accepted_sha256: got,
        entries: a.len(),
    })
}
