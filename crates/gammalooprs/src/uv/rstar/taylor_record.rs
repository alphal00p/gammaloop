//! The R* Taylor step and mass rearrangement ON THE RECORD (lane-taylor,
//! ROOT/lane-taylor/DESIGN.md): a closure record that leaves `build()` with an
//! unapplied [`TaylorSpec`] becomes a PRE-EXPANDED record (vakint's
//! `Expansion`): no external momentum on an internal edge, the closing line
//! at its fixed mass, numerator blocks by grade (sums of factorised products of
//! the factors' graded pieces) and denominator patterns (raised powers with
//! the blocks they multiply). Nothing is contracted: a factor's graded piece is
//! the λ-derivative of that one factor after the linear substitution
//! `Q(e) -> Q(e) + λ Σ_j ξ_ej Q(x_j)`, `Q(x) -> λ image(x)`; the denominators'
//! binomial series is written with compact scalar products
//! `spenso::dot(Q(a, mink(D)), Q(b, mink(D)))` of the edge and leg momenta.
//!
//! Only the top grade at the fixed mass is kept (DESIGN §0: the classes
//! with an M² power cancel in the sum over a graph's records); vakint has no
//! Taylor step and no mass rearrangement of its own (lane-taylor, deleted
//! after the tag pre-removal/vakint-taylor).

use std::collections::BTreeMap;

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
};
use vakint::p_integral::factorized::{
    ClosureSpec, Expansion, ExpansionPattern, FactorLocation,
    FactorizedKind, FactorizedNumerator,
};

use super::uncontracted::Decline;

const MOMENTUM: &str = "gammalooprs::Q";
const MARKER: &str = "gammalooprs::ep";

/// The grades R*'s Taylor step keeps.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    /// The top grade at the fixed mass (DESIGN §0): the only production mode.
    Top,
    /// Tests only (the IR closure test's old route, `ir_closure`): every grade
    /// up to the degree, at the fixed mass.
    #[cfg(test)]
    AllGrades,
}

/// R*'s Taylor step of one record (before [`expand`]): the degree `w` in the
/// external momenta and the legs whose momenta are expanded (the R*
/// `root_edges`, together carrying every independent external momentum).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Step {
    pub(crate) degree: u32,
    pub(crate) scaled_edges: Vec<usize>,
}

fn lambda() -> Symbol {
    symbolica::symbol!("gammalooprs::rstar_taylor_lambda")
}

/// The grade tag `τ` of the pre-expanded numerator (`τ^g` marks grade g):
/// the record's data, by which vakint splits the contracted numerator.
fn grade_tag() -> Symbol {
    symbolica::symbol!("gammalooprs::rstar_taylor_grade")
}

/// The tag `X_e` of a moving marker's units on line `e` (a tag of the
/// pre-expanded numerator, like the grade tag).
fn units_tag(edge: usize) -> Symbol {
    symbolica::symbol!(format!("gammalooprs::rstar_taylor_units_{edge}"))
}

/// The symbolic exponent ν_e of a moving line's series, replaced per block by
/// `n_e + m_e ε`.
fn nu(edge: usize) -> Symbol {
    symbolica::symbol!(format!("gammalooprs::rstar_taylor_nu_{edge}"))
}

/// A piece split by the units of its moving markers (tags of `moving`):
/// (units by edge, the part with its tags removed). One entry with empty
/// units when no tag occurs.
fn split_units(piece: &Atom, moving: &[usize]) -> Vec<(BTreeMap<usize, i64>, Atom)> {
    let tags = moving
        .iter()
        .filter(|e| piece.contains_symbol(units_tag(**e)))
        .copied()
        .collect::<Vec<_>>();
    if tags.is_empty() {
        return vec![(BTreeMap::new(), piece.clone())];
    }
    let variables = tags.iter().map(|e| Atom::var(units_tag(*e))).collect::<Vec<_>>();
    let mut out = Vec::new();
    for (monomial, part) in piece.coefficient_list::<i16>(&variables) {
        let mut units = BTreeMap::new();
        for (e, x) in tags.iter().zip(&variables) {
            let m = match monomial.as_view() {
                _ if monomial == *x => 1,
                _ => power_of(&monomial, x),
            };
            if m != 0 {
                units.insert(*e, m);
            }
        }
        out.push((units, part));
    }
    out
}

/// The power of the variable `x` in a monomial of tags.
fn power_of(monomial: &Atom, x: &Atom) -> i64 {
    let one = |v: AtomView<'_>| -> i64 {
        match v {
            _ if v == x.as_view() => 1,
            AtomView::Pow(p) => {
                let (b, e) = p.get_base_exp();
                if b == x.as_view() { i64::try_from(e).unwrap_or(0) } else { 0 }
            }
            _ => 0,
        }
    };
    match monomial.as_view() {
        AtomView::Mul(m) => m.iter().map(one).sum(),
        v => one(v),
    }
}

fn decline(detail: impl Into<String>) -> Decline {
    Decline::new("rstar_taylor", detail.into())
}

/// The prefix of lane-rows2's opaque static insertion scalars
/// (`insertions/skeleton.rs` STATIC_SCALAR_PREFIX).
const STATIC_SCALAR_PREFIX: &str = "gammalooprs::rsigma_";

/// Whether a hole factor is on the OPAQUE form (R16-2): every summand of its
/// expansion carries an opaque static insertion scalar; a hole with one
/// written-out coefficient beside static scalars is written out.
fn fully_opaque(factor: &Atom) -> bool {
    let mentions = |view: AtomView<'_>| {
        let mut found = false;
        view.visitor(&mut |part| {
            if let AtomView::Var(v) = part
                && v.get_symbol().get_name().starts_with(STATIC_SCALAR_PREFIX)
            {
                found = true;
            }
            !found
        });
        found
    };
    let expanded = factor.expand();
    match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().all(mentions),
        view => !expanded.is_zero() && mentions(view),
    }
}

/// The refusal of a zero that may come from a truncated coefficient (R16-2).
fn bounded_zero(detail: String) -> Decline {
    Decline::new("rstar_taylor_bounded_zero", detail)
}

/// The namespace of R*'s own Taylor symbols (λ, the grade tag, the per-edge
/// unit tags and exponents): `gammalooprs::rstar_taylor_*`.
const RESERVED: &str = "gammalooprs::rstar_taylor_";

/// R16-3 (review 16 finding 3): the first field of `record` that names a
/// symbol of R*'s Taylor namespace ([`RESERVED`]), as `(field, symbol)`.
/// The step substitutes λ and prunes by λ and the tags, so an input symbol of
/// that name would be set to zero or graded as a tag: such a record is
/// REFUSED before any substitution, never expanded.
fn reserved_symbol(record: &FactorizedNumerator) -> Option<(String, String)> {
    let mut fields = Vec::<(String, &Atom)>::new();
    for edge in &record.edges {
        fields.push((format!("edge {} factor", edge.id), &edge.factor));
        fields.push((format!("edge {} mass", edge.id), &edge.mass_squared));
    }
    for vertex in &record.vertices {
        fields.push((format!("vertex {} factor", vertex.id), &vertex.factor));
    }
    for insertion in &record.insertions {
        fields.push((format!("insertion {} coefficient", insertion.vertex), &insertion.coefficient));
        fields.push((format!("insertion {} factor", insertion.vertex), &insertion.factor));
    }
    for (i, port) in record.ports.iter().enumerate() {
        fields.push((format!("port {i}"), port));
    }
    if let Some(projector) = &record.projector {
        fields.push(("projector".into(), &projector.tensor));
    }
    fields.push(("prefactor overall".into(), &record.prefactor.overall));
    fields.push(("prefactor scalars".into(), &record.prefactor.scalars));
    fields.push(("prefactor colour".into(), &record.prefactor.colour));
    if let FactorizedKind::Closure(spec) = &record.kind {
        fields.push(("closure mass".into(), &spec.mass_squared));
        fields.push(("closure auxiliary mass".into(), &spec.auxiliary_mass_squared));
    }
    for (field, atom) in fields {
        let mut found = None;
        atom.as_view().visitor(&mut |part| {
            let symbol = match part {
                AtomView::Var(v) => Some(v.get_symbol()),
                AtomView::Fun(f) => Some(f.get_symbol()),
                _ => None,
            };
            if let Some(symbol) = symbol
                && symbol.get_name().starts_with(RESERVED)
            {
                found = Some(symbol.get_name().to_string());
            }
            found.is_none()
        });
        if let Some(name) = found {
            return Some((field, name));
        }
    }
    None
}

/// `Q(id, slot)` with the head of `like`.
fn q(head: Symbol, id: usize, slot: AtomView<'_>) -> Atom {
    function!(head, Atom::num(id as i64), slot.to_owned())
}

/// The compact momentum `Q(id, mink(D))` (as `line_weight_markers` writes it).
fn compact(id: usize, dimension: Symbol) -> Atom {
    use spenso::structure::representation::{Minkowski, RepName};
    let mink = Minkowski {}.new_rep(dimension).to_symbolic([]);
    function!(crate::utils::GS.emr_mom, Atom::num(id as i64), mink)
}

fn dot(a: &Atom, b: &Atom) -> Atom {
    function!(spenso::network::tags::SPENSO_TAG.dot, a.clone(), b.clone())
}

/// The external image of a vector with external coefficients `xi`: Σ_j ξ_j Q(x_j, slot).
fn external_image(record: &FactorizedNumerator, xi: &[i64], head: Symbol, slot: AtomView<'_>) -> Result<Atom, Decline> {
    let mut image = Atom::Zero;
    for (j, c) in xi.iter().enumerate() {
        if *c != 0 {
            let leg = record.external_edges[j].ok_or_else(|| decline(format!("p({}) has no leg", j + 1)))?;
            image += Atom::num(*c) * q(head, leg, slot);
        }
    }
    Ok(image)
}

/// The factor after the linear λ substitution (every `Q(e, s)` of an internal
/// edge gains `λ Σ ξ Q(x, s)`, every leg `Q(x, s)` becomes `λ image(x)`) and
/// `R -> image`. A marker on a line that carries an external momentum is
/// tagged with its units ([`units_tag`]).
fn substituted(record: &FactorizedNumerator, factor: &Atom, reference: &Atom, mass_image: &Atom) -> Result<Atom, Decline> {
    let loops = record.loops();
    let lam = Atom::var(lambda());
    let mut error = None;
    let routed = factor.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        let symbol = f.get_symbol();
        let name = symbol.get_name();
        if name == MARKER {
            // a marker keeps its line (its Q is the line's loop momentum after
            // the step); on a line that carries an external momentum (a MOVING
            // marker) it is tagged with its units, which set the exponent
            // ν = n + mε of that line's series (expand)
            let mut args = f.iter();
            let edge = args
                .next()
                .and_then(|qv| match qv {
                    AtomView::Fun(qf) => qf.iter().next().and_then(|e| i64::try_from(e).ok()),
                    _ => None,
                })
                .and_then(|e| usize::try_from(e).ok())
                .and_then(|e| record.edge(e));
            let units = args.next().and_then(|m| i64::try_from(m).ok());
            match (edge, units) {
                (Some(edge), Some(m)) if edge.momentum[loops..].iter().any(|c| *c != 0) => {
                    **out = part.to_owned() * Atom::var(units_tag(edge.id)).pow(Atom::num(m));
                }
                (Some(_), Some(_)) => **out = part.to_owned(),
                _ => {
                    if error.is_none() {
                        error = Some(decline(format!(
                            "not a line marker ep(Q(e, mink(D)), m): {}",
                            part.to_owned().to_canonical_string()
                        )));
                    }
                    **out = part.to_owned();
                }
            }
            return;
        }
        if name != MOMENTUM || f.get_nargs() != 2 {
            return;
        }
        let mut args = f.iter();
        let (Some(e), Some(slot)) = (args.next(), args.next()) else { return };
        let Some(edge) = i64::try_from(e).ok().and_then(|e| usize::try_from(e).ok()).and_then(|e| record.edge(e)) else {
            return;
        };
        let xi = &edge.momentum[loops..];
        if xi.iter().all(|c| *c == 0) {
            return;
        }
        match external_image(record, xi, f.get_symbol(), slot) {
            Ok(image) => {
                **out = if edge.is_external() {
                    &lam * image
                } else {
                    part.to_owned() + &lam * image
                };
            }
            Err(e) => {
                if error.is_none() {
                    error = Some(e);
                }
            }
        }
    });
    if let Some(error) = error {
        return Err(error);
    }
    Ok(bilinear_dots(&routed).replace(reference.clone()).with(mass_image.clone()))
}

/// A compact scalar product `dot(a, b)` whose arguments carry λ (after the
/// substitution) written out bilinearly in λ: `Σ_ij λ^(i+j) dot(a_i, b_j)`,
/// so that the graded pieces ([`pieces`]) never differentiate through the
/// function head (symbolica would leave an unevaluated `der(..)`). Linear
/// in each argument, nothing contracted.
fn bilinear_dots(atom: &Atom) -> Atom {
    let l = lambda();
    let head = spenso::network::tags::SPENSO_TAG.dot;
    atom.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        if f.get_symbol() != head || f.get_nargs() != 2 || !part.contains_symbol(l) {
            return;
        }
        let mut args = f.iter();
        let (Some(a), Some(b)) = (args.next(), args.next()) else { return };
        let grades = |x: AtomView<'_>| x.to_owned().expand().coefficient_list::<i16>(&[Atom::var(l)]);
        let mut sum = Atom::Zero;
        for (ma, ca) in grades(a) {
            for (mb, cb) in grades(b) {
                sum += &ma * &mb * dot(&ca, &cb);
            }
        }
        **out = sum;
    })
}

/// The graded pieces `F^(g)`, g = 0..=w, of a factor polynomial in λ
/// (λ-derivatives at λ = 0 divided by g!: the product structure is kept).
fn pieces(factor: &Atom, w: u32) -> Vec<Atom> {
    let l = lambda();
    let zero = Atom::Zero;
    let mut out = Vec::new();
    let mut derivative = factor.clone();
    // R16-13: g! as an exact (arbitrary-precision) number, not an i64
    let mut factorial = Atom::num(1);
    for g in 0..=w {
        if g > 0 {
            derivative = derivative.derivative(l);
            factorial = factorial * Atom::num(i64::from(g));
        }
        let at_zero = derivative.replace(Atom::var(l)).with(zero.clone());
        out.push(if g < 2 { at_zero } else { at_zero / &factorial });
        if derivative.is_zero() {
            break;
        }
    }
    out
}

/// Whether a factor polynomial in λ has λ-degree at most `w`: its (w+1)-th
/// λ-derivative is zero (then the factor equals Σ_{k ≤ w} λ^k F^(k)
/// exactly). Not recognised as zero: false (the graded pieces are used).
fn degree_at_most(factor: &Atom, w: u32) -> bool {
    let l = lambda();
    let mut derivative = factor.clone();
    for _ in 0..=w {
        derivative = derivative.derivative(l);
        if derivative.is_zero() {
            return true;
        }
    }
    derivative.expand().is_zero()
}

/// `n!` exact (R16-13: arbitrary precision; the i64 product overflowed at 21).
fn factorial(n: i64) -> Atom {
    (1..=n).fold(Atom::num(1), |f, k| f * Atom::num(k))
}

/// One term of the denominators' series: raises, λ-degree, coefficient.
#[derive(Clone)]
struct DenTerm {
    raise: BTreeMap<usize, i64>,
    degree: u32,
    coefficient: Atom,
}


/// Turn a closure record with a Taylor step into a pre-expanded one; `epsilon`
/// is the evaluation's ε (the exponent `n + mε` of a moving marked line).
/// `Ok(false)`: no term of the kept grades survives, the record is an EXACT
/// zero (top mode: its whole value lies in the classes with an M² power,
/// DESIGN §0) and is not handed to vakint — decided only independently of
/// every truncated coefficient (R16-2): a skeleton hole that reads zero, or
/// an empty result of a record with a hole written out as its truncated
/// series (not the owner's opaque form), is the refusal
/// `rstar_taylor_bounded_zero`.
pub(crate) fn expand(record: &mut FactorizedNumerator, step: &Step, mode: Mode, epsilon: Symbol) -> Result<bool, Decline> {
    let FactorizedKind::Closure(spec) = &record.kind else {
        return Ok(true);
    };
    let spec: ClosureSpec = spec.clone();
    // R16-3: a record naming R*'s own Taylor symbols is refused before the
    // substitution (λ would be set to zero in it, a tag graded)
    if let Some((field, name)) = reserved_symbol(record) {
        return Err(decline(format!(
            "{field} names {name}, a symbol of R*'s Taylor step (namespace {RESERVED}*): refused before the expansion"
        )));
    }
    let loops = record.loops();
    let w = step.degree;
    let reference = spec.mass_squared.clone();
    let mass = spec.auxiliary_mass_squared.clone();
    let lam = Atom::var(lambda());
    let zero = Atom::Zero;
    // the mass rearrangement: the reference mass R is the closing line's
    // fixed mass (top grade only: no compensation term survives)
    let mass_image = mass.clone();
    // the internal lines that carry an external momentum
    let moving = record
        .edges
        .iter()
        .filter(|e| !e.is_external() && e.momentum[loops..].iter().any(|c| *c != 0))
        .map(|e| e.id)
        .collect::<Vec<_>>();
    // every location's choices; a location is IMPLICIT when its grade-0 piece
    // is one part without moving markers (the record's own factor stands for
    // it), else every term names its piece
    let mut locations: Vec<(FactorLocation, Atom)> = Vec::new();
    for edge in &record.edges {
        locations.push((FactorLocation::Edge(edge.id), edge.factor.clone()));
    }
    for vertex in &record.vertices {
        locations.push((FactorLocation::Vertex(vertex.id), vertex.factor.clone()));
    }
    for insertion in &record.insertions {
        locations.push((
            FactorLocation::Insertion(insertion.vertex),
            &insertion.coefficient * &insertion.factor,
        ));
    }
    // R16-2 (review 16 finding 2): the skeleton holes' factors (the `ins:`
    // vertex and its insertion) hold the TRUNCATED two-point row; a hole
    // written out as its series (no opaque static scalar, gammalooprs::rsigma_*)
    // can read zero only through its truncation
    // (the insertion at an `ins:` vertex; the vertex's own factor only where
    // no insertion sits on it)
    let is_hole = |location: &FactorLocation| {
        let (vertex, insertion) = match location {
            FactorLocation::Insertion(v) => (*v, true),
            FactorLocation::Vertex(v) => (*v, false),
            FactorLocation::Edge(_) => return false,
        };
        record.vertex(vertex).is_some_and(|x| x.rule.starts_with("ins:"))
            && (insertion || record.insertion(vertex).is_none())
    };
    let written_out_hole = locations
        .iter()
        .any(|(location, factor)| is_hole(location) && !fully_opaque(factor));
    // a marker on the closing line is its radial weight (vakint): it may not
    // move (vakint refuses it as well)
    let closing_tag = units_tag(spec.edge);
    // per location its graded pieces (moving-marker units still tagged) and
    // the (grade, units) keys they carry; a location is LISTED when it has a
    // piece of positive grade or a tagged unit, else the record's own factor
    // (its grade-0 piece) stands for it
    let mut table: Vec<(FactorLocation, bool, Vec<Atom>, Option<Atom>)> = Vec::new();
    let mut keys: Vec<(u32, BTreeMap<usize, i64>)> = vec![(0, BTreeMap::new())];
    for (location, factor) in &locations {
        let f = substituted(record, factor, &reference, &mass_image)?;
        if f.contains_symbol(closing_tag) {
            return Err(decline(
                "a marker on the closing line whose routed momentum carries an external momentum",
            ));
        }
        if f.is_zero() && is_hole(location) {
            // R16-2: a hole that reads zero is a BOUNDED zero (its truncated
            // series), never an exact one: refused, not dropped
            return Err(bounded_zero(format!(
                "the truncated hole factor at {location:?} reads zero: a bounded zero, not an exact one (R16-2: refused, never dropped)"
            )));
        }
        let graded = pieces(&f, w);
        if graded.iter().all(|piece| piece.is_zero()) {
            // a vanishing factor (an exact zero factor, or a factor whose
            // momentum structure starts above the degree): the record is zero
            return Ok(false);
        }
        let mut own = Vec::<(u32, BTreeMap<usize, i64>)>::new();
        for (g, piece) in graded.iter().enumerate() {
            if !piece.is_zero() {
                for (units, part) in split_units(piece, &moving) {
                    if !part.is_zero() {
                        own.push((g as u32, units));
                    }
                }
            }
        }
        let listed = own.iter().any(|(g, units)| *g > 0 || !units.is_empty());
        if listed {
            let mut next = Vec::new();
            for (grade, units) in &keys {
                for (g, u) in &own {
                    if grade + g > w {
                        continue;
                    }
                    let mut units = units.clone();
                    for (e, m) in u {
                        *units.entry(*e).or_insert(0) += m;
                    }
                    units.retain(|_, m| *m != 0);
                    let key = (grade + g, units);
                    if !next.contains(&key) {
                        next.push(key);
                    }
                }
            }
            keys = next;
        }
        // a factor of λ-degree ≤ w IS its truncated graded sum: written as
        // itself with λ -> τ (compact, the record's own momentum sums)
        let compact = (listed && degree_at_most(&f, w)).then(|| f.replace(lam.clone()).with(Atom::var(grade_tag())));
        table.push((*location, listed, graded, compact));
    }
    // The numerator of the listed locations: the PRODUCT of their graded
    // sums Σ_{k ≤ w} τ^k F^(k), one factor per location (grade tagged by τ,
    // the moving units by their own tags), NOT the truncated product
    // expanded into one node: each location stays its own node of vakint's
    // network, so its one contraction proceeds factor by factor as it did
    // with vakint's λ (INBOX 269: the merged node of a six-loop root's four
    // p-carrying vertices, 8.2 KB as factors, was 49.6 KB and stage a ≥ 5×
    // slower). vakint drops the contracted grades above w (a tag power above
    // every block's) and splits the rest by the blocks. A factor of λ-degree
    // ≤ w (every factor linear in the momenta when w ≥ 1) is written as
    // ITSELF with λ -> τ, exactly its graded sum: one sum per momentum slot
    // as in the record (the pieces F^(0) + τ F^(1) double a vertex's terms;
    // T282 142717 cut 14: idenso 503 -> 277 s, g42 239 s), τ beside each
    // external momentum, which vakint then contracts at τ = 1 (expanded.rs).
    let tau = Atom::var(grade_tag());
    let mut numerator = Atom::num(1);
    for (_, listed, graded, compact) in &table {
        if !*listed {
            continue;
        }
        if let Some(compact) = compact {
            numerator = numerator * compact;
            continue;
        }
        let mut sum = Atom::Zero;
        for (k, piece) in graded.iter().enumerate() {
            if k <= w as usize && !piece.is_zero() {
                sum = sum + tau.pow(Atom::num(k as i64)) * piece;
            }
        }
        numerator = numerator * sum;
    }
    let mut tags = vec![grade_tag()];
    tags.extend(moving.iter().map(|e| units_tag(*e)).filter(|t| numerator.contains_symbol(*t)));
    keys.sort();
    let block_index = keys
        .iter()
        .enumerate()
        .map(|(b, key)| (key.clone(), b))
        .collect::<BTreeMap<_, _>>();
    let blocks = keys
        .iter()
        .map(|(g, units)| {
            units.iter().fold(tau.pow(Atom::num(i64::from(*g))), |m, (e, u)| {
                m * Atom::var(units_tag(*e)).pow(Atom::num(*u))
            })
        })
        .collect::<Vec<_>>();
    let listed_locations = table
        .iter()
        .filter(|(_, listed, _, _)| *listed)
        .map(|(location, _, _, _)| *location)
        .collect::<Vec<_>>();
    // the denominators' series; a moving line at the symbolic exponent ν_e
    let dimension = record.dimension;
    let mut terms = vec![DenTerm {
        raise: BTreeMap::new(),
        degree: 0,
        coefficient: Atom::num(1),
    }];
    for edge in record.edges.iter().filter(|e| !e.is_external()) {
        if !moving.contains(&edge.id) {
            continue;
        }
        let mut r = Atom::Zero;
        for (j, c) in edge.momentum[loops..].iter().enumerate() {
            if *c != 0 {
                let leg = record.external_edges[j].ok_or_else(|| decline(format!("p({}) has no leg", j + 1)))?;
                r += Atom::num(*c) * compact(leg, dimension);
            }
        }
        let l = compact(edge.id, dimension);
        let b = Atom::num(2) * dot(&l, &r);
        let c = dot(&r, &r);
        let exponent = Atom::var(nu(edge.id));
        let wi = i64::from(w);
        let mut own = Vec::new();
        for bp in 0..=wi / 2 {
            for ap in 0..=(wi - 2 * bp) {
                if (ap > 0 && b.is_zero()) || (bp > 0 && c.is_zero()) {
                    continue;
                }
                let m = ap + bp;
                // (A + Bλ + Cλ²)^(−ν) = Σ (−1)^m (ν)_m / (a! b!) B^a C^b λ^(a+2b) / A^(ν+m)
                let mut coefficient = Atom::num(if m % 2 == 0 { 1 } else { -1 })
                    / (factorial(ap) * factorial(bp));
                for i in 0..m {
                    coefficient *= &exponent + Atom::num(i);
                }
                if ap > 0 {
                    coefficient *= b.pow(Atom::num(ap));
                }
                if bp > 0 {
                    coefficient *= c.pow(Atom::num(bp));
                }
                own.push((m, (ap + 2 * bp) as u32, coefficient));
            }
        }
        let mut next = Vec::new();
        for term in &terms {
            for (m, degree, coefficient) in &own {
                if term.degree + degree > w {
                    continue;
                }
                let mut raise = term.raise.clone();
                if *m != 0 {
                    raise.insert(edge.id, *m);
                }
                next.push(DenTerm {
                    raise,
                    degree: term.degree + degree,
                    coefficient: &term.coefficient * coefficient,
                });
            }
        }
        terms = next;
    }
    // patterns: per raise, the blocks with their coefficients (ν_e = n_e + m_e ε)
    let eps = Atom::var(epsilon);
    let mut patterns = BTreeMap::<BTreeMap<usize, i64>, BTreeMap<usize, Atom>>::new();
    for term in &terms {
        for ((g, units), index) in &block_index {
            let total = g + term.degree;
            let keep = match mode {
                Mode::Top => total == w,
                #[cfg(test)]
                Mode::AllGrades => total <= w,
            };
            if !keep {
                continue;
            }
            let mut coefficient = term.coefficient.clone();
            for e in &moving {
                let n = record.edge(*e).map_or(0, |edge| edge.power);
                let m = units.get(e).copied().unwrap_or(0);
                coefficient = coefficient
                    .replace(Atom::var(nu(*e)))
                    .with(Atom::num(n) + Atom::num(m) * &eps);
            }
            *patterns
                .entry(term.raise.clone())
                .or_default()
                .entry(*index)
                .or_insert(Atom::Zero) += coefficient;
        }
    }
    let patterns = patterns
        .into_iter()
        .map(|(raise, by_block)| ExpansionPattern {
            raise,
            terms: by_block
                .into_iter()
                .map(|(b, c)| (b, c.expand()))
                .filter(|(_, c)| !c.is_zero())
                .collect(),
        })
        .filter(|p| !p.terms.is_empty())
        .collect::<Vec<_>>();
    if patterns.is_empty() {
        // R16-2: an exact zero only INDEPENDENTLY of every truncated
        // coefficient. On the owner's opaque form (every summand of every hole
        // carries a static scalar, lane-rows2's only form since 381aeed837;
        // a static scalar is never zero and never outside its hole) the
        // emptiness of the kept grades reads no truncated value. A hole written
        // out as its truncated series has no such guarantee: its empty result
        // is refused (the contact and uniform-support exemptions of the
        // written-out form are gone with that form)
        if written_out_hole {
            return Err(bounded_zero(
                "no term of the kept grades survives in a record whose hole is written out as its truncated series (not the opaque static form): the zero may come from a truncated coefficient, a bounded zero (R16-2: refused, never dropped)"
                    .into(),
            ));
        }
        return Ok(false);
    }
    // the record's own atoms at λ = 0 (the base pieces; tags removed): an
    // implicit location's factor is its grade-0 piece, an explicit one's is
    // never used by vakint (every term names its piece) but keeps the record
    // valid; the insertions' coefficient and factor separately
    let untag = |atom: Atom| -> Atom {
        moving
            .iter()
            .fold(atom, |a, e| a.replace(Atom::var(units_tag(*e))).with(Atom::num(1)))
    };
    let at_zero = |atom: &Atom| -> Result<Atom, Decline> {
        Ok(untag(
            substituted(record, atom, &reference, &mass_image)?
                .replace(lam.clone())
                .with(zero.clone()),
        ))
    };
    // an explicit location keeps its OWN factor as written (R -> M² only),
    // whose index structure and momenta are the record's (its grade-0 piece
    // may vanish, e.g. a ghost vertex ∝ the external momentum); vakint never
    // uses it: every term names its piece there
    let at_one = |atom: &Atom| -> Result<Atom, Decline> { Ok(atom.replace(reference.clone()).with(mass.clone())) };
    let implicit = table
        .iter()
        .map(|(location, listed, _, _)| (*location, !*listed))
        .collect::<BTreeMap<_, _>>();
    let own = |location: FactorLocation, atom: &Atom| {
        if implicit[&location] { at_zero(atom) } else { at_one(atom) }
    };
    let edge_factors = record
        .edges
        .iter()
        .map(|e| own(FactorLocation::Edge(e.id), &e.factor))
        .collect::<Result<Vec<_>, _>>()?;
    let vertex_factors = record
        .vertices
        .iter()
        .map(|v| own(FactorLocation::Vertex(v.id), &v.factor))
        .collect::<Result<Vec<_>, _>>()?;
    let insertion_atoms = record
        .insertions
        .iter()
        .map(|i| {
            let location = FactorLocation::Insertion(i.vertex);
            Ok((own(location, &i.coefficient)?, own(location, &i.factor)?))
        })
        .collect::<Result<Vec<_>, Decline>>()?;
    drop(table);
    for (edge, factor) in record.edges.iter_mut().zip(edge_factors) {
        if !edge.is_external() {
            for c in edge.momentum[loops..].iter_mut() {
                *c = 0;
            }
        }
        if edge.mass_squared == reference {
            edge.mass_squared = mass.clone();
        }
        edge.factor = factor;
    }
    for (vertex, factor) in record.vertices.iter_mut().zip(vertex_factors) {
        vertex.factor = factor;
    }
    for (insertion, (coefficient, factor)) in record.insertions.iter_mut().zip(insertion_atoms) {
        insertion.coefficient = coefficient;
        insertion.factor = factor;
    }
    if let Some(projector) = record.projector.as_mut() {
        projector.tensor = projector.tensor.replace(reference.clone()).with(mass.clone());
    }
    record.prefactor.scalars = record.prefactor.scalars.replace(reference.clone()).with(mass.clone());
    let FactorizedKind::Closure(out) = &mut record.kind else { unreachable!() };
    out.mass_squared = mass.clone();
    out.auxiliary_mass_squared = mass;
    let mut locations = listed_locations;
    locations.sort();
    out.expansion = Some(Expansion {
        tags,
        locations,
        numerator,
        blocks,
        patterns,
    });
    Ok(true)
}

/// Test support (lane-taylor): the record fixtures are the emitter's records
/// BEFORE R*'s Taylor step; the emitted record is their pre-expansion, and a
/// stored per-record value maps to its top-grade class ([`massless_class`]).
#[cfg(test)]
pub(crate) mod fixtures {
    use super::*;

    /// A record fixture written BEFORE R*'s Taylor step (its `taylor
    /// degree=.. compensate_mass=.. scaled_edges=.. orders=all <M_aux>` line,
    /// the format vakint read until pre-removal/vakint-taylor): the record
    /// (read without validation: its lines still carry the external momenta)
    /// and its step; `None` for a fixture with `taylor none`.
    pub(crate) fn pre_step(text: &str) -> eyre::Result<(FactorizedNumerator, Option<Step>)> {
        let mut step = None;
        let mut auxiliary = None;
        let mut lines = Vec::new();
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("taylor\t")
                && rest != "none"
            {
                let fields = rest.split('\t').collect::<Vec<_>>();
                let get = |key: &str| {
                    fields
                        .iter()
                        .find_map(|f| f.strip_prefix(&format!("{key}=")))
                        .ok_or_else(|| eyre::eyre!("taylor line without {key}="))
                };
                eyre::ensure!(get("orders")? == "all", "a fixture with orders other than all");
                let list = get("scaled_edges")?;
                let scaled_edges = if list == "-" || list.is_empty() {
                    Vec::new()
                } else {
                    list.split(',').map(|e| e.parse::<usize>()).collect::<std::result::Result<Vec<_>, _>>()?
                };
                step = Some(Step { degree: get("degree")?.parse()?, scaled_edges });
                auxiliary = Some(symbolica::parse!(fields.last().copied().unwrap_or("")));
                lines.push("taylor\tnone".to_owned());
            } else {
                lines.push(line.to_owned());
            }
        }
        let mut record = FactorizedNumerator::parse_text(&(lines.join("\n") + "\n"))
            .map_err(|e| eyre::eyre!("pre-step fixture: {e}"))?;
        if let (Some(mass), FactorizedKind::Closure(spec)) = (auxiliary, &mut record.kind) {
            spec.auxiliary_mass_squared = mass;
        }
        Ok((record, step))
    }

    /// The fixture as R* hands it to vakint (top grade, fixed mass) and the
    /// closing mass whose class is kept (`None`: no Taylor step, unchanged).
    pub(crate) fn pre_expanded(record: &FactorizedNumerator, step: &Option<Step>) -> eyre::Result<(FactorizedNumerator, Option<Atom>)> {
        let Some(step) = step else {
            return Ok((record.clone(), None));
        };
        let FactorizedKind::Closure(spec) = &record.kind else {
            eyre::bail!("{}: a Taylor step on a record that is not a closure", record.label)
        };
        let mass = spec.auxiliary_mass_squared.clone();
        let mut out = record.clone();
        let survives = expand(&mut out, step, Mode::Top, symbolica::symbol!("gammalooprs::ε"))
            .map_err(|d| eyre::eyre!("{}: R* expansion declined: {} {}", record.label, d.code, d.detail))?;
        eyre::ensure!(survives, "{}: no term of the top grade survives", record.label);
        Ok((out, Some(mass)))
    }

    /// [`pre_step`] then [`pre_expanded`].
    pub(crate) fn pre_expanded_text(text: &str) -> eyre::Result<(FactorizedNumerator, Option<Atom>)> {
        let (record, step) = pre_step(text)?;
        pre_expanded(&record, &step)
    }

    /// The part of `value` without an integer power of `mass` (its logarithm
    /// kept): the top grade at the fixed mass (DESIGN §0).
    pub(crate) fn massless_class(value: &Atom, mass: &Atom) -> Atom {
        let log = function!(Symbol::LOG, mass.clone());
        let hidden = symbolica::symbol!("gammalooprs::taylor_test_log_mass");
        let v = value.replace(log.to_pattern()).with(Atom::var(hidden).to_pattern()).expand();
        let summands = match v.as_view() {
            AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
            _ => vec![v.clone()],
        };
        let Some(m) = mass.get_symbol() else { panic!("mass {mass} is not a symbol") };
        let mut out = Atom::Zero;
        for t in summands {
            if !t.contains_symbol(m) {
                out += t;
            }
        }
        out.replace(Atom::var(hidden)).with(log).expand()
    }

    /// The differences of two pre-expanded sections (atoms by an expanded
    /// difference: canonical order does not matter).
    pub(crate) fn expansion_differences(a: &Option<Expansion>, b: &Option<Expansion>) -> Vec<String> {
        let same = |x: &Atom, y: &Atom| (x - y).expand().is_zero();
        match (a, b) {
            (None, None) => Vec::new(),
            (Some(a), Some(b)) => {
                let mut out = Vec::new();
                if a.tags != b.tags {
                    out.push(format!("expansion tags {:?} vs {:?}", a.tags, b.tags));
                }
                if a.locations != b.locations {
                    out.push(format!("expansion locations {:?} vs {:?}", a.locations, b.locations));
                }
                if a.blocks.len() != b.blocks.len() || a.blocks.iter().zip(&b.blocks).any(|(x, y)| !same(x, y)) {
                    out.push(format!("expansion blocks {:?} vs {:?}", a.blocks, b.blocks));
                }
                let patterns_equal = a.patterns.len() == b.patterns.len()
                    && a.patterns.iter().zip(&b.patterns).all(|(p, q)| {
                        p.raise == q.raise
                            && p.terms.len() == q.terms.len()
                            && p.terms.iter().zip(&q.terms).all(|((i, x), (j, y))| i == j && same(x, y))
                    });
                if !patterns_equal {
                    out.push("expansion patterns".into());
                }
                if !same(&a.numerator, &b.numerator) {
                    out.push("expansion numerator".into());
                }
                out
            }
            _ => vec![format!("expansion {} vs {}", a.is_some(), b.is_some())],
        }
    }

    /// `value` mapped to its class when the fixture had a Taylor step.
    pub(crate) fn class_of(value: &Atom, mass: &Option<Atom>) -> Atom {
        match mass {
            Some(mass) => massless_class(value, mass),
            None => value.clone(),
        }
    }
}

/// R16-13 (review 16 finding 13): the Taylor coefficients are exact beyond
/// the i64 range of the factorials (degree 21 and above).
#[cfg(test)]
mod exact_coefficient_tests {
    use super::*;

    #[test]
    fn factorials_and_pieces_are_exact_beyond_degree_twenty() {
        assert_eq!(factorial(0), Atom::num(1));
        assert_eq!(factorial(21), symbolica::parse!("51090942171709440000"));
        assert_eq!(factorial(25), symbolica::parse!("15511210043330985984000000"));
        // the unit Taylor coefficient of λ^21 x and of λ^25 x is x exactly
        let x = Atom::var(symbolica::symbol!("gammalooprs::taylor_exact_test_x"));
        for n in [21u32, 25] {
            let factor = Atom::var(lambda()).pow(Atom::num(i64::from(n))) * &x;
            let graded = pieces(&factor, n);
            assert_eq!(graded.len(), n as usize + 1);
            assert_eq!(graded[n as usize], x, "degree {n}");
            assert!(graded[..n as usize].iter().all(|p| p.is_zero()));
        }
    }
}

/// Tests only: the IR closure probe (review 16, "Taylor and mass
/// rearrangement": one fixed-mass IR hard record times its soft quotient,
/// old route against new). Inside [`ir_closure::run`] with
/// [`ir_closure::Route::Old`] the K3 records keep every grade at the fixed
/// mass ([`Mode::AllGrades`], a test-only mode: all orders, no compensation) and the soft side keeps every outer order with the
/// compensation factor; with [`ir_closure::Route::New`] the K3 records keep
/// the top grade and the soft side only the top outer order (factor 1).
/// Outside a run nothing changes. The probe records every soft outer order
/// it sees (per forest, before the forests are summed) and every K3 term's
/// value (hard record times its soft side).
#[cfg(test)]
pub(crate) mod ir_closure {
    use std::cell::RefCell;

    use symbolica::atom::{Atom, AtomCore};

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(crate) enum Route {
        Old,
        New,
    }

    /// One non-zero outer order `[λ^order] z` of one forest `z = closure ·
    /// Z̃_F(E)` for an insertion structure of mass power `power`.
    #[derive(Clone, Debug)]
    pub(crate) struct SoftOrder {
        pub(crate) correction: usize,
        pub(crate) insertion: Atom,
        pub(crate) power: i64,
        pub(crate) loops: usize,
        pub(crate) weight: u32,
        pub(crate) forest: usize,
        pub(crate) order: usize,
        pub(crate) degree: usize,
        /// the lowest ε power of the order (`None`: no pole and no ε)
        pub(crate) pole: Option<i64>,
        pub(crate) value: Atom,
    }

    /// One K3 term's value: the hard record times its soft side.
    #[derive(Clone, Debug)]
    pub(crate) struct HardTerm {
        pub(crate) correction: usize,
        pub(crate) term: usize,
        pub(crate) attempt: usize,
        pub(crate) value: Atom,
    }

    #[derive(Debug, Default)]
    pub(crate) struct Probe {
        pub(crate) soft: Vec<SoftOrder>,
        pub(crate) hard: Vec<HardTerm>,
        /// K3 records expanded under the old route, and how many of them
        /// differ from their top-grade expansion
        pub(crate) old_records: usize,
        pub(crate) old_records_with_lower_grades: usize,
        /// the correction whose soft side is being computed, and its
        /// structure's (a, H, m)
        pub(crate) correction: usize,
        pub(crate) context: (i64, usize, u32),
        /// every structure the soft side computed: (mass power a, weight m,
        /// its coefficient is zero)
        pub(crate) structures: Vec<(i64, u32, bool)>,
    }

    pub(crate) fn structure(power: i64, weight: u32, zero: bool) {
        STATE.with(|s| {
            if let Some((_, probe)) = s.borrow_mut().as_mut() {
                probe.structures.push((power, weight, zero));
            }
        });
    }

    pub(crate) fn old_record(differs: bool) {
        STATE.with(|s| {
            if let Some((_, probe)) = s.borrow_mut().as_mut() {
                probe.old_records += 1;
                probe.old_records_with_lower_grades += usize::from(differs);
            }
        });
    }

    /// The soft side's context of the structure being computed: its
    /// correction, mass power a, remainder loops H and analytic weight m.
    pub(crate) fn set_context(correction: usize, power: i64, loops: usize, weight: u32) {
        STATE.with(|s| {
            if let Some((_, probe)) = s.borrow_mut().as_mut() {
                probe.correction = correction;
                probe.context = (power, loops, weight);
            }
        });
    }

    /// The outer orders `orders` (`[λ^b] z`, b = 0..=degree) of one forest:
    /// every non-zero one is recorded; under the old route the kept terms
    /// are every order times its compensation factor (`None`: not in a run,
    /// or the new route: production's top order stands).
    pub(crate) fn outer_orders(
        orders: &[Atom],
        degree: usize,
        insertion: &Atom,
        forest: usize,
        pole: &dyn Fn(&Atom) -> Option<i64>,
    ) -> Option<Vec<Atom>> {
        let (route, correction, (power, loops, weight)) =
            STATE.with(|s| s.borrow().as_ref().map(|(r, p)| (*r, p.correction, p.context)))?;
        let mut kept = Vec::new();
        for (order, value) in orders.iter().enumerate() {
            if value.is_zero() {
                continue;
            }
            soft(SoftOrder {
                correction,
                insertion: insertion.clone(),
                power,
                loops,
                weight,
                forest,
                order,
                degree,
                pole: pole(value),
                value: value.clone(),
            });
            // review 12 finding 6: the block's mass exponent is a − (H + m) ε
            let factor = compensation_factor(power, loops + weight as usize, order, degree);
            if !factor.is_zero() {
                kept.push(factor * value);
            }
        }
        (route == Route::Old).then_some(kept)
    }

    /// The old route's analytic compensated outer factor of the order `b`
    /// of an integral `∝ (M²)^{a−εL}` at total degree `degree`:
    /// `Σ_{k ≤ (degree−b)/2} (−1)^k binom(a − εL, k)` (production's
    /// `top_mass::compensation_factor` before D2, mode keep).
    pub(crate) fn compensation_factor(a: i64, loops: usize, order: usize, degree: usize) -> Atom {
        let x = Atom::num(a) - Atom::num(loops as i64) * Atom::var(crate::utils::GS.dim_epsilon);
        let mut sum = Atom::Zero;
        let mut binomial = Atom::num(1);
        let mut k = 0;
        while order + 2 * k <= degree {
            sum += Atom::num(if k % 2 == 0 { 1 } else { -1 }) * &binomial;
            binomial = binomial * (&x - Atom::num(k as i64)) / Atom::num(k as i64 + 1);
            k += 1;
        }
        sum
    }

    thread_local! {
        static STATE: RefCell<Option<(Route, Probe)>> = const { RefCell::new(None) };
    }

    /// `f` under `route`, and what the probe saw.
    pub(crate) fn run<T>(route: Route, f: impl FnOnce() -> T) -> (T, Probe) {
        STATE.with(|s| *s.borrow_mut() = Some((route, Probe::default())));
        let out = f();
        let probe = STATE.with(|s| s.borrow_mut().take()).map(|(_, p)| p).unwrap_or_default();
        (out, probe)
    }

    pub(crate) fn route() -> Option<Route> {
        STATE.with(|s| s.borrow().as_ref().map(|(r, _)| *r))
    }

    pub(crate) fn soft(order: SoftOrder) {
        STATE.with(|s| {
            if let Some((_, probe)) = s.borrow_mut().as_mut() {
                probe.soft.push(order);
            }
        });
    }

    pub(crate) fn hard(correction: usize, term: usize, attempt: usize, value: &Atom) {
        STATE.with(|s| {
            if let Some((_, probe)) = s.borrow_mut().as_mut() {
                probe.hard.push(HardTerm { correction, term, attempt, value: value.clone() });
            }
        });
    }
}
