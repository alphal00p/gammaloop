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
//! Two modes: [`Mode::Compensated`] reproduces vakint's Taylor step exactly
//! (R -> (1 − λ²) M², every order up to the degree that `orders` keeps);
//! [`Mode::Top`] keeps only the top grade at the fixed mass (DESIGN §0: the
//! classes with an M² power cancel in the sum over a graph's records).

use std::collections::BTreeMap;

use symbolica::{
    atom::{Atom, AtomCore, AtomView, Symbol},
    function,
};
use vakint::p_integral::factorized::{
    ClosureSpec, Expansion, ExpansionBlock, ExpansionPattern, ExpansionTerm, FactorLocation,
    FactorizedKind, FactorizedNumerator,
};

use super::uncontracted::Decline;

const MOMENTUM: &str = "gammalooprs::Q";
const MARKER: &str = "gammalooprs::ep";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Mode {
    /// vakint's Taylor step as it was: compensated mass when the record says
    /// so, the orders the record keeps.
    Compensated,
    /// Only the top grade, fixed mass.
    Top,
}

fn lambda() -> Symbol {
    symbolica::symbol!("gammalooprs::rstar_taylor_lambda")
}

/// The tag `X_e` of a moving marker's units on line `e` (removed by [`split_units`]).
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
    let mut factorial = 1i64;
    for g in 0..=w {
        if g > 0 {
            derivative = derivative.derivative(l);
            factorial *= i64::from(g);
        }
        let at_zero = derivative.replace(Atom::var(l)).with(zero.clone());
        out.push(if factorial == 1 { at_zero } else { at_zero / Atom::num(factorial) });
        if derivative.is_zero() {
            break;
        }
    }
    out
}

fn binomial(n: i64, k: i64) -> i64 {
    let mut out = 1i128;
    for i in 0..k {
        out = out * (i128::from(n) - i128::from(i)) / (i128::from(i) + 1);
    }
    out as i64
}

fn factorial(n: i64) -> i64 {
    (1..=n).product::<i64>().max(1)
}

/// One term of the denominators' series: raises, λ-degree, coefficient.
#[derive(Clone)]
struct DenTerm {
    raise: BTreeMap<usize, i64>,
    degree: u32,
    coefficient: Atom,
}

/// Whether the record has a Taylor step to apply.
pub(crate) fn applies(record: &FactorizedNumerator) -> bool {
    matches!(&record.kind, FactorizedKind::Closure(spec) if spec.taylor.is_some())
}

/// One choice of a location's piece: grade, moving-marker units, the part.
type Choice = (u32, BTreeMap<usize, i64>, Atom);

/// Turn a closure record with a Taylor step into a pre-expanded one; `epsilon`
/// is the evaluation's ε (the exponent `n + mε` of a moving marked line).
/// `Ok(false)`: no term of the kept grades survives, the record is an EXACT
/// zero (top mode: its whole value lies in the classes with an M² power,
/// DESIGN §0) and is not handed to vakint.
pub(crate) fn expand(record: &mut FactorizedNumerator, mode: Mode, epsilon: Symbol) -> Result<bool, Decline> {
    let FactorizedKind::Closure(spec) = &record.kind else {
        return Ok(true);
    };
    let Some(taylor) = spec.taylor.clone() else {
        return Ok(true);
    };
    let spec: ClosureSpec = spec.clone();
    let loops = record.loops();
    let w = taylor.degree;
    let reference = spec.mass_squared.clone();
    let mass = spec.auxiliary_mass_squared.clone();
    let lam = Atom::var(lambda());
    let zero = Atom::Zero;
    let compensated = mode == Mode::Compensated && taylor.compensate_mass && w > 0;
    let mass_image = if compensated {
        (Atom::num(1) - lam.pow(Atom::num(2))) * &mass
    } else {
        mass.clone()
    };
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
    // a marker on the closing line is its radial weight (vakint): it may not
    // move (vakint refuses it as well)
    let closing_tag = units_tag(spec.edge);
    let mut table: Vec<(FactorLocation, bool, Vec<Choice>)> = Vec::new();
    for (location, factor) in &locations {
        let f = substituted(record, factor, &reference, &mass_image)?;
        if f.contains_symbol(closing_tag) {
            return Err(decline(
                "a marker on the closing line whose routed momentum carries an external momentum",
            ));
        }
        let mut choices = Vec::new();
        for (g, piece) in pieces(&f, w).into_iter().enumerate() {
            if piece.is_zero() {
                continue;
            }
            for (units, part) in split_units(&piece, &moving) {
                if !part.is_zero() {
                    choices.push((g as u32, units, part));
                }
            }
        }
        let grade0 = choices.iter().filter(|(g, _, _)| *g == 0).collect::<Vec<_>>();
        let implicit = grade0.len() == 1 && grade0[0].1.is_empty();
        table.push((*location, implicit, choices));
    }
    // numerator blocks by (grade, units): Σ over the choices
    type State = (u32, BTreeMap<usize, i64>, Vec<(FactorLocation, Atom)>);
    let mut partial: Vec<State> = vec![(0, BTreeMap::new(), Vec::new())];
    for (location, implicit, choices) in &table {
        let mut next = Vec::new();
        for (grade, units, chosen) in &partial {
            if *implicit {
                next.push((*grade, units.clone(), chosen.clone()));
            }
            for (g, u, part) in choices {
                if (*implicit && *g == 0) || grade + g > w {
                    continue;
                }
                let mut units = units.clone();
                for (e, m) in u {
                    *units.entry(*e).or_insert(0) += m;
                }
                let mut chosen = chosen.clone();
                chosen.push((*location, part.clone()));
                next.push((grade + g, units, chosen));
            }
        }
        partial = next;
    }
    let mut block_index = BTreeMap::<(u32, BTreeMap<usize, i64>), usize>::new();
    let mut blocks: Vec<ExpansionBlock> = Vec::new();
    for (grade, units, mut chosen) in partial {
        chosen.sort_by_key(|(l, _)| *l);
        let index = *block_index.entry((grade, units)).or_insert_with(|| {
            blocks.push(ExpansionBlock::default());
            blocks.len() - 1
        });
        blocks[index].terms.push(ExpansionTerm {
            coefficient: Atom::num(1),
            pieces: chosen,
        });
    }
    // the denominators' series; a moving line at the symbolic exponent ν_e
    let dimension = record.dimension;
    let mut terms = vec![DenTerm {
        raise: BTreeMap::new(),
        degree: 0,
        coefficient: Atom::num(1),
    }];
    for edge in record.edges.iter().filter(|e| !e.is_external()) {
        let is_moving = moving.contains(&edge.id);
        let comp = edge.id == spec.edge && compensated;
        if !is_moving && !comp {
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
        let b = if is_moving { Atom::num(2) * dot(&l, &r) } else { Atom::Zero };
        let mut c = if is_moving { dot(&r, &r) } else { Atom::Zero };
        if comp {
            c += &mass;
        }
        let exponent = if is_moving { Atom::var(nu(edge.id)) } else { Atom::num(edge.power) };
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
                    / Atom::num(factorial(ap) * factorial(bp));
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
                Mode::Compensated => total <= w && taylor.orders.keeps(total),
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
        .map(|(location, implicit, _)| (*location, *implicit))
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
    out.taylor = None;
    out.mass_squared = mass.clone();
    out.auxiliary_mass_squared = mass;
    out.expansion = Some(Expansion { blocks, patterns });
    Ok(true)
}
