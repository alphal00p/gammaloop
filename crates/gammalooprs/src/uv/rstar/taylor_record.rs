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

fn decline(detail: impl Into<String>) -> Decline {
    Decline::new("rstar_taylor", detail.into())
}

/// `Q(id, slot)` with the head of `like`.
fn q(head: Symbol, id: usize, slot: AtomView<'_>) -> Atom {
    function!(head, Atom::num(id as i64), slot.to_owned())
}

fn compact(id: usize, dimension: Symbol) -> Atom {
    let mink = function!(symbolica::symbol!("spenso::mink"), Atom::var(dimension));
    function!(symbolica::symbol!(MOMENTUM), Atom::num(id as i64), mink)
}

fn dot(a: &Atom, b: &Atom) -> Atom {
    function!(symbolica::symbol!("spenso::dot"), a.clone(), b.clone())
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
/// refused (the tagged-line site, not in this slice).
fn substituted(record: &FactorizedNumerator, factor: &Atom, reference: &Atom, mass_image: &Atom) -> Result<Atom, Decline> {
    let loops = record.loops();
    let lam = Atom::var(lambda());
    let mut error = None;
    let routed = factor.replace_map(|part, _, out| {
        let AtomView::Fun(f) = part else { return };
        let symbol = f.get_symbol();
        let name = symbol.get_name();
        if name == MARKER {
            // a marker keeps its line; only a moving one would need the series
            let moving = f
                .iter()
                .next()
                .and_then(|qv| match qv {
                    AtomView::Fun(qf) => qf.iter().next().and_then(|e| i64::try_from(e).ok()),
                    _ => None,
                })
                .and_then(|e| usize::try_from(e).ok())
                .and_then(|e| record.edge(e))
                .is_some_and(|edge| edge.momentum[loops..].iter().any(|c| *c != 0));
            if moving && error.is_none() {
                error = Some(decline(format!(
                    "a line marker on a line that carries an external momentum: {}",
                    part.to_owned().to_canonical_string()
                )));
            }
            **out = part.to_owned();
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
    Ok(routed.replace(reference.clone()).with(mass_image.clone()))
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

/// Whether the record has a Taylor step and no marker on a line that carries
/// an external momentum (the tagged-line site is not moved yet).
pub(crate) fn applies(record: &FactorizedNumerator) -> bool {
    let FactorizedKind::Closure(spec) = &record.kind else { return false };
    if spec.taylor.is_none() {
        return false;
    }
    let loops = record.loops();
    let moving = |atom: &Atom| {
        let mut found = false;
        atom.visitor(&mut |part| {
            if let AtomView::Fun(f) = part
                && f.get_symbol().get_name() == MARKER
                && let Some(AtomView::Fun(qf)) = f.iter().next()
                && let Some(e) = qf.iter().next().and_then(|e| i64::try_from(e).ok()).and_then(|e| usize::try_from(e).ok())
                && record.edge(e).is_some_and(|edge| edge.momentum[loops..].iter().any(|c| *c != 0))
            {
                found = true;
            }
            !found
        });
        found
    };
    !(record.edges.iter().any(|e| moving(&e.factor))
        || record.vertices.iter().any(|v| moving(&v.factor))
        || record.insertions.iter().any(|i| moving(&i.factor) || moving(&i.coefficient)))
}

/// Turn a closure record with a Taylor step into a pre-expanded one.
pub(crate) fn expand(record: &mut FactorizedNumerator, mode: Mode) -> Result<(), Decline> {
    let FactorizedKind::Closure(spec) = &record.kind else {
        return Ok(());
    };
    let Some(taylor) = spec.taylor.clone() else {
        return Ok(());
    };
    let spec: ClosureSpec = spec.clone();
    let loops = record.loops();
    let w = taylor.degree;
    let reference = spec.mass_squared.clone();
    let mass = spec.auxiliary_mass_squared.clone();
    let lam = Atom::var(lambda());
    let compensated = mode == Mode::Compensated && taylor.compensate_mass && w > 0;
    let mass_image = if compensated {
        (Atom::num(1) - lam.pow(Atom::num(2))) * &mass
    } else {
        mass.clone()
    };
    // the factors' graded pieces
    let mut located: Vec<(FactorLocation, Vec<Atom>)> = Vec::new();
    for edge in &record.edges {
        let f = substituted(record, &edge.factor, &reference, &mass_image)?;
        located.push((FactorLocation::Edge(edge.id), pieces(&f, w)));
    }
    for vertex in &record.vertices {
        let f = substituted(record, &vertex.factor, &reference, &mass_image)?;
        located.push((FactorLocation::Vertex(vertex.id), pieces(&f, w)));
    }
    for insertion in &record.insertions {
        let f = substituted(record, &(&insertion.coefficient * &insertion.factor), &reference, &mass_image)?;
        located.push((FactorLocation::Insertion(insertion.vertex), pieces(&f, w)));
    }
    // the insertions' own coefficient and factor at λ = 0 (their product is the base piece)
    let zero = Atom::Zero;
    let mut insertion_base = Vec::new();
    for insertion in &record.insertions {
        let coefficient = substituted(record, &insertion.coefficient, &reference, &mass_image)?
            .replace(lam.clone())
            .with(zero.clone());
        let factor = substituted(record, &insertion.factor, &reference, &mass_image)?
            .replace(lam.clone())
            .with(zero.clone());
        insertion_base.push((coefficient, factor));
    }
    // numerator blocks by grade: Σ over grade assignments (only nonzero pieces)
    let mut partial: Vec<(u32, Vec<(FactorLocation, Atom)>)> = vec![(0, Vec::new())];
    for (location, graded) in &located {
        let mut next = Vec::new();
        for (grade, chosen) in &partial {
            next.push((*grade, chosen.clone()));
            for (g, piece) in graded.iter().enumerate().skip(1) {
                let g = g as u32;
                if grade + g > w || piece.is_zero() {
                    continue;
                }
                let mut chosen = chosen.clone();
                chosen.push((*location, piece.clone()));
                next.push((grade + g, chosen));
            }
        }
        partial = next;
    }
    let mut blocks = vec![ExpansionBlock::default(); w as usize + 1];
    for (grade, mut chosen) in partial {
        chosen.sort_by_key(|(l, _)| *l);
        blocks[grade as usize].terms.push(ExpansionTerm {
            coefficient: Atom::num(1),
            pieces: chosen,
        });
    }
    // the denominators' series
    let dimension = record.dimension;
    let mut terms = vec![DenTerm {
        raise: BTreeMap::new(),
        degree: 0,
        coefficient: Atom::num(1),
    }];
    for edge in record.edges.iter().filter(|e| !e.is_external()) {
        let xi = &edge.momentum[loops..];
        let closing = edge.id == spec.edge;
        let moving = xi.iter().any(|c| *c != 0);
        let comp = closing && compensated;
        if !moving && !comp {
            continue;
        }
        if closing && moving {
            return Err(decline("the closing line carries an external momentum"));
        }
        let mut r = Atom::Zero;
        for (j, c) in xi.iter().enumerate() {
            if *c != 0 {
                let leg = record.external_edges[j].ok_or_else(|| decline(format!("p({}) has no leg", j + 1)))?;
                r += Atom::num(*c) * compact(leg, dimension);
            }
        }
        let l = compact(edge.id, dimension);
        let b = if moving { Atom::num(2) * dot(&l, &r) } else { Atom::Zero };
        let mut c = if moving { dot(&r, &r) } else { Atom::Zero };
        if comp {
            c += &mass;
        }
        let n = edge.power;
        let wi = i64::from(w);
        let mut own = Vec::new();
        for bp in 0..=wi / 2 {
            for ap in 0..=(wi - 2 * bp) {
                if (ap > 0 && b.is_zero()) || (bp > 0 && c.is_zero()) {
                    continue;
                }
                let m = ap + bp;
                let number = binomial(n + m - 1, m) * factorial(m) / (factorial(ap) * factorial(bp))
                    * if m % 2 == 0 { 1 } else { -1 };
                let mut coefficient = Atom::num(number);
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
                    coefficient: (&term.coefficient * coefficient).expand(),
                });
            }
        }
        terms = next;
    }
    // patterns: per raise, the blocks with their summed coefficients
    let mut patterns = BTreeMap::<BTreeMap<usize, i64>, BTreeMap<usize, Atom>>::new();
    for term in &terms {
        for g in 0..=w {
            let total = g + term.degree;
            let keep = match mode {
                Mode::Top => total == w,
                Mode::Compensated => total <= w && taylor.orders.keeps(total),
            };
            if !keep || blocks[g as usize].terms.is_empty() {
                continue;
            }
            *patterns
                .entry(term.raise.clone())
                .or_default()
                .entry(g as usize)
                .or_insert(Atom::Zero) += &term.coefficient;
        }
    }
    let patterns = patterns
        .into_iter()
        .map(|(raise, by_block)| ExpansionPattern {
            raise,
            terms: by_block.into_iter().filter(|(_, c)| !c.is_zero()).collect(),
        })
        .filter(|p| !p.terms.is_empty())
        .collect::<Vec<_>>();
    if patterns.is_empty() {
        return Err(decline("no Taylor term survives (every pattern is zero)"));
    }
    // the record: λ = 0 momenta, base pieces, fixed closing mass, R -> M²
    for edge in record.edges.iter_mut() {
        if !edge.is_external() {
            for c in edge.momentum[loops..].iter_mut() {
                *c = 0;
            }
        }
        if edge.mass_squared == reference {
            edge.mass_squared = mass.clone();
        }
    }
    let base = located
        .into_iter()
        .map(|(location, graded)| (location, graded.into_iter().next().unwrap_or(Atom::Zero)))
        .collect::<BTreeMap<_, _>>();
    for edge in record.edges.iter_mut() {
        edge.factor = base[&FactorLocation::Edge(edge.id)].clone();
    }
    for vertex in record.vertices.iter_mut() {
        vertex.factor = base[&FactorLocation::Vertex(vertex.id)].clone();
    }
    for (insertion, (coefficient, factor)) in record.insertions.iter_mut().zip(insertion_base) {
        // the base piece of coefficient × factor: both at λ = 0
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
    Ok(())
}
