//! Sizes of a factorized record (the text form `pint6.factorized-numerator`)
//! and of its contraction by idenso, as the factorized entry contracts it,
//! and the same contraction with every edge momentum first written in the
//! loop-edge basis and the first external leg (the routing of the open-tensor
//! reduction).
//!
//!   row_record_describe <record file> [--skip-plain]
//!
//! For every factor (edges, vertices, projector, insertions): bytes, summands
//! at the top level and after expansion. For each contraction: seconds, bytes,
//! the top-level shape (the factors of a product with their bytes and
//! summands), then the expanded summands and bytes, the distinct dot products
//! and momenta, and the peak resident memory so far.

use std::collections::HashSet;
use std::time::Instant;

use idenso::{
    CookMode, CookSettings,
    dirac::GammaSimplifySettings,
    tensor::{AlgebraSettings, SymbolicTensor},
};
use symbolica::atom::{Atom, AtomCore, AtomView};
use vakint::p_integral::factorized::FactorizedNumerator;

fn peak_gib() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|status| {
            status
                .lines()
                .find(|line| line.starts_with("VmHWM:"))
                .and_then(|line| line.split_whitespace().nth(1))
                .and_then(|value| value.parse::<f64>().ok())
        })
        .map_or(0.0, |kib| kib / 1048576.0)
}

fn summands(atom: AtomView) -> usize {
    match atom {
        AtomView::Add(sum) => sum.get_nargs(),
        _ => 1,
    }
}

/// `bytes`, top-level summands and the summands after expansion of a small atom.
fn factor_line(what: &str, atom: &Atom) {
    let expanded = atom.expand();
    println!(
        "FACTOR {what} bytes={} summands={} expanded_summands={} expanded_bytes={}",
        atom.as_view().get_byte_size(),
        summands(atom.as_view()),
        summands(expanded.as_view()),
        expanded.as_view().get_byte_size()
    );
}

/// The shape of a (large) atom: its kind, and for a product its factors.
fn shape(what: &str, atom: &Atom) {
    let view = atom.as_view();
    let kind = match view {
        AtomView::Add(_) => "sum",
        AtomView::Mul(_) => "product",
        AtomView::Pow(_) => "power",
        AtomView::Fun(_) => "function",
        _ => "leaf",
    };
    println!(
        "SHAPE {what} kind={kind} bytes={} summands={}",
        view.get_byte_size(),
        summands(view)
    );
    if let AtomView::Mul(product) = view {
        let mut factors = product
            .iter()
            .map(|factor| (factor.get_byte_size(), summands(factor), factor))
            .collect::<Vec<_>>();
        factors.sort_by_key(|factor| std::cmp::Reverse(factor.0));
        println!("SHAPE {what} factors={}", factors.len());
        for (bytes, terms, factor) in factors.iter().take(8) {
            let text = if *bytes < 300 {
                format!(" = {factor}")
            } else {
                String::new()
            };
            println!("SHAPE {what}   factor bytes={bytes} summands={terms}{text}");
        }
    }
}

/// Distinct dot products (vakint's or spenso's `dot`, a metric of two
/// momenta) and momenta `Q(e, ..)` of an expression.
fn distinct(atom: &Atom) -> (usize, usize) {
    let is_momentum = |view: AtomView| matches!(view, AtomView::Fun(f) if f.get_symbol().get_name() == "gammalooprs::Q");
    let mut dots = HashSet::new();
    let mut momenta = HashSet::new();
    atom.as_view().visitor(&mut |part| {
        if let AtomView::Fun(f) = part {
            let symbol = f.get_symbol();
            let name = symbol.get_name();
            if (name == "spenso::dot" || name == "spenso::g")
                && f.get_nargs() == 2
                && f.iter().all(is_momentum)
            {
                dots.insert(part.to_owned());
            } else if is_momentum(part) {
                momenta.insert(part.to_owned());
            }
        }
        true
    });
    (dots.len(), momenta.len())
}

/// vakint's contraction of the factorized entry (`contract_with_idenso`
/// before its expansion): cook, infer_indexed, simplify_algebra (gamma
/// canonical, epsilon on, colour off), to_dots, uncook.
fn contract(expression: &Atom) -> Atom {
    let settings = AlgebraSettings {
        gamma: Some(GammaSimplifySettings::canonical()),
        epsilon: true,
        color: None,
        ..Default::default()
    };
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let cooked = cooking.try_cook(expression.as_view()).expect("cooking");
    let reduced = SymbolicTensor::infer_indexed(cooked)
        .and_then(|t| t.simplify_algebra(&settings))
        .and_then(|t| t.to_dots())
        .expect("idenso");
    cooking.uncook(reduced.expression().as_view())
}

fn run(what: &str, product: &Atom) {
    let started = Instant::now();
    let contracted = contract(product);
    let seconds = started.elapsed().as_secs_f64();
    println!(
        "CONTRACT {what} seconds={seconds:.1} peak_gib={:.1}",
        peak_gib()
    );
    shape(what, &contracted);
    let started = Instant::now();
    let expanded = contracted.expand();
    let (dots, momenta) = distinct(&expanded);
    println!(
        "EXPAND {what} seconds={:.1} summands={} bytes={} distinct_dots={dots} momenta={momenta} peak_gib={:.1}",
        started.elapsed().as_secs_f64(),
        summands(expanded.as_view()),
        expanded.as_view().get_byte_size(),
        peak_gib()
    );
}

fn main() {
    let args = std::env::args().collect::<Vec<_>>();
    let text = std::fs::read_to_string(&args[1]).expect("record file");
    let skip_plain = args.iter().any(|a| a == "--skip-plain");
    let value = FactorizedNumerator::from_text(&text).expect("a factorized record");
    let loops = value.loops();
    println!(
        "RECORD bytes={} loops={loops} edges={} vertices={} insertions={} ports={} projector={}",
        text.len(),
        value.edges.len(),
        value.vertices.len(),
        value.insertions.len(),
        value.ports.len(),
        value.projector.is_some()
    );
    for edge in &value.edges {
        factor_line(
            &format!("edge {} ({})", edge.id, edge.particle),
            &edge.factor,
        );
    }
    for vertex in &value.vertices {
        factor_line(
            &format!("vertex {} ({})", vertex.id, vertex.rule),
            &vertex.factor,
        );
    }
    for (i, insertion) in value.insertions.iter().enumerate() {
        factor_line(&format!("insertion {i} factor"), &insertion.factor);
        factor_line(
            &format!("insertion {i} coefficient"),
            &insertion.coefficient,
        );
    }
    let mut product = value.factor_product();
    if let Some(projector) = &value.projector {
        factor_line("projector", &projector.tensor);
        product *= &projector.tensor;
    }
    println!(
        "PRODUCT bytes={} summands={}",
        product.as_view().get_byte_size(),
        summands(product.as_view())
    );
    if !skip_plain {
        run("plain", &product);
    }
    // The routing of the open-tensor reduction: every edge momentum in the
    // loop-edge basis and the first external leg that carries the external
    // momentum (soft legs skipped).
    let q = symbolica::symbol!("gammalooprs::Q");
    let leg = value
        .edges
        .iter()
        .filter(|e| e.is_external() && e.momentum.iter().any(|c| *c != 0))
        .min_by_key(|e| e.id)
        .expect("an external leg with momentum");
    let along = leg.momentum[loops];
    let basis = value
        .loop_edges
        .iter()
        .map(|e| e.expect("a loop edge"))
        .collect::<Vec<_>>();
    let routed = product.replace_map(|part, _, out| {
        let AtomView::Fun(function) = part else {
            return;
        };
        if function.get_symbol() != q || function.get_nargs() != 2 {
            return;
        }
        let mut args = function.iter();
        let (Some(id), Some(slot)) = (args.next(), args.next()) else {
            return;
        };
        let Ok(id) = i64::try_from(id) else {
            return;
        };
        let id = id as usize;
        if id == leg.id || basis.contains(&id) {
            return;
        }
        let Some(edge) = value.edge(id) else {
            return;
        };
        let mut sum = Atom::Zero;
        for (i, c) in edge.momentum[..loops].iter().enumerate() {
            if *c != 0 {
                sum += Atom::num(*c) * symbolica::function!(q, Atom::num(basis[i] as i64), slot);
            }
        }
        let c = edge.momentum[loops] * along;
        if c != 0 {
            sum += Atom::num(c) * symbolica::function!(q, Atom::num(leg.id as i64), slot);
        }
        **out = sum;
    });
    println!(
        "ROUTED bytes={} summands={} leg={} basis={basis:?}",
        routed.as_view().get_byte_size(),
        summands(routed.as_view()),
        leg.id
    );
    run("routed", &routed);
}
