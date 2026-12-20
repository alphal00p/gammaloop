//! Direct recognition of four-loop master inputs, and the long-form helpers
//! that the five-loop master recognition shares.
//!
//! A four-loop scalar integral that equals a shipped four-loop master is
//! rewritten as that master's own long form before the ordinary matcher runs,
//! so the matcher sees the program's slot order and the program reduces the
//! master itself instead of a symmetric image (see
//! [`Vakint::transport_four_loop_master`]). The rewritten term is the same
//! integral.

use std::collections::BTreeMap;

use symbolica::atom::{Atom, AtomCore, AtomView};

use super::RustRedEvaluationError;
use crate::symbols::S;
use crate::utils::vakint_macros::{vk_parse, vk_symbol};
use crate::{Vakint, VakintError, VakintSettings, VakintTerm};

fn failure(error: impl std::fmt::Display) -> RustRedEvaluationError {
    RustRedEvaluationError::Reduction {
        detail: error.to_string(),
    }
}

/// Whether a request for `loops`-loop integrals is evaluated by RustRed under
/// `settings` (the first backend in the evaluation order that can own such an
/// integral is RustRed). The input rewrites below are value-neutral but only
/// serve RustRed's matcher and reduction, so other backends keep the input.
pub(crate) fn rustred_evaluates_loop(settings: &VakintSettings, loops: usize) -> bool {
    for method in &settings.evaluation_order.0 {
        match method {
            crate::EvaluationMethod::RustRed(_) => return true,
            crate::EvaluationMethod::AlphaLoop(_) | crate::EvaluationMethod::MATAD(_)
                if loops <= 3 =>
            {
                return false;
            }
            crate::EvaluationMethod::FMFT(_) if loops == 4 => return false,
            crate::EvaluationMethod::PySecDec(_) => return false,
            _ => {}
        }
    }
    false
}

pub(super) fn find<K: Ord + Copy>(root: &mut BTreeMap<K, K>, vertex: K) -> K {
    let mut current = vertex;
    while let Some(&next) = root.get(&current) {
        if next == current {
            break;
        }
        current = next;
    }
    root.insert(vertex, current);
    current
}

pub(super) fn union<K: Ord + Copy>(root: &mut BTreeMap<K, K>, left: K, right: K) {
    let (left, right) = (find(root, left), find(root, right));
    if left != right {
        root.insert(left, right);
    }
}

/// The input with every non-positive line contracted (vertices merged) and
/// negative powers moved into the scalar-product numerator, with its common
/// mass; `None` if it is not a unit-shaped long form with integer powers and
/// one nonzero mass, or if its numerator keeps open loop-momentum indices.
pub(super) fn contract(
    settings: &VakintSettings,
    integral: AtomView,
    numerator: AtomView,
) -> Result<Option<(Atom, Atom, Atom)>, VakintError> {
    let pattern = vk_parse!("prop(id_,edge(nl_,nr_),q_,m_,pow_)")
        .unwrap()
        .to_pattern();
    let mut lines = Vec::new();
    let mut original = Atom::one();
    for matched in integral.pattern_match(&pattern, None, None) {
        let (Some(id), Some(left), Some(right), Some(power)) = (
            crate::get_integer_from_atom(matched[&vk_symbol!("id_")].as_view()),
            crate::get_integer_from_atom(matched[&vk_symbol!("nl_")].as_view()),
            crate::get_integer_from_atom(matched[&vk_symbol!("nr_")].as_view()),
            crate::get_integer_from_atom(matched[&vk_symbol!("pow_")].as_view()),
        ) else {
            return Ok(None);
        };
        let momentum = matched[&vk_symbol!("q_")].clone();
        let mass = matched[&vk_symbol!("m_")].clone();
        original *= S.prop.call((
            Atom::num(id),
            S.edge.call((Atom::num(left), Atom::num(right))),
            &momentum,
            &mass,
            Atom::num(power),
        ));
        lines.push((left, right, momentum, mass, power));
    }
    if lines.is_empty() || S.topo.call(original).as_view() != integral {
        return Ok(None);
    }
    let mass = lines[0].3.clone();
    if mass.is_zero() || lines.iter().any(|line| line.3 != mass) {
        return Ok(None);
    }
    let mut numerator = VakintTerm::scalar_product_form(settings, numerator)?;
    let mut open_index = false;
    numerator.as_view().visitor(&mut |value| {
        if let AtomView::Fun(function) = value
            && function.get_symbol() == S.k
            && function.get_nargs() != 1
        {
            open_index = true;
        }
        true
    });
    if open_index {
        return Ok(None);
    }
    let mut root = BTreeMap::new();
    for (left, right, momentum, _, power) in &lines {
        if *power <= 0 {
            union(&mut root, *left, *right);
        }
        if *power < 0 {
            let exponent = u32::try_from(power.unsigned_abs()).map_err(failure)?;
            numerator *= (S.dot.call((momentum, momentum)) - &mass).pow(exponent);
        }
    }
    let mut labels = BTreeMap::new();
    let mut contracted = Atom::one();
    let mut id = 0usize;
    for (left, right, momentum, _, power) in &lines {
        if *power <= 0 {
            continue;
        }
        let (left, right) = (find(&mut root, *left), find(&mut root, *right));
        let next = labels.len() + 1;
        let left = *labels.entry(left).or_insert(next);
        let next = labels.len() + 1;
        let right = *labels.entry(right).or_insert(next);
        id += 1;
        contracted *= S.prop.call((
            id,
            S.edge.call((left, right)),
            momentum,
            Atom::one(),
            Atom::num(*power),
        ));
    }
    Ok(Some((S.topo.call(contracted), numerator, mass)))
}

/// Resource exhaustion (RAM/time budget, explicit diagnostic counts) is the
/// caller's error; every other failure only disables the recognition.
pub(super) fn resource_error(error: &VakintError) -> bool {
    matches!(
        error,
        VakintError::ResourceLimit(_)
            | VakintError::MomentumMatchResourceLimit { .. }
            | VakintError::RustRedEvaluation(RustRedEvaluationError::ResourceLimit(_))
    )
}

/// Substitute the loop momenta k(1..) of `numerator` simultaneously.
#[cfg(test)]
pub(super) fn transport_numerator(numerator: &Atom, images: &[Atom]) -> Atom {
    let placeholder =
        |axis: usize| Atom::var(vk_symbol!(format!("vakint_master_transport_{axis}")));
    let mut out = numerator.clone();
    for axis in 1..=images.len() {
        out = out
            .replace(S.k.call(axis).to_pattern())
            .with(placeholder(axis).to_pattern());
    }
    for (index, image) in images.iter().enumerate() {
        out = out
            .replace(placeholder(index + 1).to_pattern())
            .with(image.to_pattern());
    }
    out
}

/// Contracted long form (unit mass) of a four-loop program's integral with
/// `powers` on its physical slots, every non-positive line contracted.
fn four_loop_contracted(edges: &[(i64, i64)], momenta: &[Atom], powers: &[i64]) -> Atom {
    let mut root = BTreeMap::new();
    for ((left, right), power) in edges.iter().zip(powers) {
        if *power <= 0 {
            union(&mut root, *left, *right);
        }
    }
    let mut labels = BTreeMap::new();
    let mut integral = Atom::one();
    let mut id = 0usize;
    for (((left, right), momentum), power) in edges.iter().zip(momenta).zip(powers) {
        if *power <= 0 {
            continue;
        }
        let (left, right) = (find(&mut root, *left), find(&mut root, *right));
        let next = labels.len() + 1;
        let left = *labels.entry(left).or_insert(next);
        let next = labels.len() + 1;
        let right = *labels.entry(right).or_insert(next);
        id += 1;
        integral *= S.prop.call((
            id,
            S.edge.call((left, right)),
            momentum,
            Atom::one(),
            Atom::num(*power),
        ));
    }
    S.topo.call(integral)
}

/// The program's own long form of an integral (every physical slot, in slot
/// order, at mass `mass`), as its shipped test inputs write it.
fn four_loop_long_form(
    edges: &[(i64, i64)],
    momenta: &[Atom],
    powers: &[i64],
    mass: &Atom,
) -> Atom {
    let mut integral = Atom::one();
    for (slot, (((left, right), momentum), power)) in
        edges.iter().zip(momenta).zip(powers).enumerate()
    {
        integral *= S.prop.call((
            slot + 1,
            S.edge.call((Atom::num(*left), Atom::num(*right))),
            momentum,
            mass,
            Atom::num(*power),
        ));
    }
    S.topo.call(integral)
}

/// The denominators of a long form with positive powers: sorted (line
/// momentum up to sign as integer coefficients over `loops` loop momenta,
/// power), or `None` for another shape.
fn denominator_signature(integral: AtomView, loops: usize) -> Option<Vec<(Vec<i128>, i64)>> {
    let pattern = vk_parse!("prop(id_,edge(nl_,nr_),q_,m_,pow_)")
        .unwrap()
        .to_pattern();
    let variables = (1..=loops).map(|axis| S.k.call(axis)).collect::<Vec<_>>();
    let mut lines = integral
        .pattern_match(&pattern, None, None)
        .map(|matched| {
            let power = crate::get_integer_from_atom(matched[&vk_symbol!("pow_")].as_view())
                .filter(|power| *power > 0)?;
            let mut vector =
                crate::topologies::integer_line_vector(&matched[&vk_symbol!("q_")], &variables)?;
            if vector
                .iter()
                .find(|value| **value != 0)
                .is_some_and(|first| *first < 0)
            {
                vector.iter_mut().for_each(|value| *value = -*value);
            }
            Some((vector, power))
        })
        .collect::<Option<Vec<_>>>()?;
    lines.sort_unstable();
    Some(lines)
}

impl Vakint {
    /// Rewrite a four-loop scalar integral that equals a shipped four-loop
    /// master (positive powers only, no numerator) as a master's own long
    /// form, so the ordinary matcher sees the program's slot order (input
    /// propagator ids in another order made matching take ~20-30 s and could
    /// select a symmetric image that the program reduces by a walk). Returns
    /// whether it did.
    ///
    /// The data ships some integrals as masters of several families. The
    /// rewrite is deterministic: (1) an input already in a program's slot
    /// order is untouched; (2) an input with exactly the denominators of a
    /// shipped master's program form (up to propagator ids, vertex labels,
    /// orientations and contracted zero lines) is written as that master: the
    /// identity map, the input's own family; (3) otherwise the input is
    /// written as the first shipped master in manifest order that equals it
    /// under a verified power-preserving momentum map of the line matroid:
    /// one fixed representative per equivalence class. Only when RustRed
    /// evaluates four-loop integrals under `settings`.
    pub(crate) fn transport_four_loop_master(
        &self,
        settings: &VakintSettings,
        integral: &mut Atom,
        numerator: AtomView,
    ) -> Result<bool, VakintError> {
        match self.transport_four_loop_master_checked(settings, integral, numerator) {
            Err(error) if !resource_error(&error) => {
                log::debug!(target: "vakint::saved_application", "phase=four_loop_master_transport outcome=skipped error={error}");
                Ok(false)
            }
            result => result,
        }
    }

    fn transport_four_loop_master_checked(
        &self,
        settings: &VakintSettings,
        integral: &mut Atom,
        numerator: AtomView,
    ) -> Result<bool, VakintError> {
        if !rustred_evaluates_loop(settings, 4) {
            return Ok(false);
        }
        let Some(data) = self.rustred_data.as_ref() else {
            return Ok(false);
        };
        let (Some(programs), Some(pack)) = (data.four_loop.as_ref(), data.loops.get(&4)) else {
            return Ok(false);
        };
        let started = std::time::Instant::now();
        // Already written in a program's own slot order: nothing to do.
        if let AtomView::Fun(topo) = integral.as_view()
            && topo.get_symbol() == S.topo
            && topo.get_nargs() == 1
        {
            let pattern = vk_parse!("prop(id_,edge(nl_,nr_),q_,m_,pow_)")
                .unwrap()
                .to_pattern();
            let mut lines = integral
                .as_view()
                .pattern_match(&pattern, None, None)
                .map(|matched| {
                    (
                        crate::get_integer_from_atom(matched[&vk_symbol!("id_")].as_view()),
                        crate::get_integer_from_atom(matched[&vk_symbol!("nl_")].as_view()),
                        crate::get_integer_from_atom(matched[&vk_symbol!("nr_")].as_view()),
                        matched[&vk_symbol!("q_")].clone(),
                    )
                })
                .collect::<Vec<_>>();
            lines.sort_by_key(|line| line.0);
            let mut index = 0;
            while let (Some((_, edges)), Some(momenta)) = (
                programs.physical_edges(index),
                programs.physical_momenta(index),
            ) {
                if lines.len() == momenta.len()
                    && lines.iter().zip(edges.iter().zip(momenta)).enumerate().all(
                        |(slot, ((id, left, right, q), ((l, r), momentum)))| {
                            *id == Some(slot as i64 + 1)
                                && *left == Some(*l)
                                && *right == Some(*r)
                                && q == momentum
                        },
                    )
                {
                    return Ok(false);
                }
                index += 1;
            }
        }
        let Some((contracted, contracted_numerator, mass)) =
            contract(settings, integral.as_view(), numerator)?
        else {
            return Ok(false);
        };
        if contracted_numerator.contains_symbol(S.k) {
            return Ok(false);
        }
        let forms = programs.master_forms.get_or_init(|| {
            let mut forms = Vec::new();
            for master in &pack.manifest.masters {
                let (Some(alias), Some(powers)) = (
                    master.get("alias").and_then(|alias| alias.as_str()),
                    master
                        .get("powers")
                        .and_then(|powers| serde_json::from_value::<Vec<i64>>(powers.clone()).ok()),
                ) else {
                    continue;
                };
                let label = format!("four-loop-{}", alias.trim_start_matches("4L_"));
                let mut index = 0;
                while let Some((program_label, edges)) = programs.physical_edges(index) {
                    if program_label == label {
                        let momenta = programs.physical_momenta(index).unwrap_or_default();
                        // Scalar masters only: a master with a numerator
                        // (negative power) is not a scalar input's image.
                        if powers.len() >= momenta.len()
                            && powers[momenta.len()..].iter().all(|power| *power == 0)
                            && powers[..momenta.len()].iter().all(|power| *power >= 0)
                        {
                            let powers = powers[..momenta.len()].to_vec();
                            let contracted = four_loop_contracted(edges, momenta, &powers);
                            if let (Ok(Some(profile)), Some(lines)) = (
                                crate::topologies::power_colored_matroid_profile(
                                    contracted.as_view(),
                                    4,
                                ),
                                denominator_signature(contracted.as_view(), 4),
                            ) {
                                forms.push(super::four_loop::MasterFormFourLoop {
                                    program: index,
                                    powers,
                                    profile,
                                    lines,
                                    contracted,
                                });
                            }
                        }
                        break;
                    }
                    index += 1;
                }
            }
            log::debug!(target: "vakint::saved_application", "phase=four_loop_master_forms masters={}", forms.len());
            forms
        });
        let rewrite = |integral: &mut Atom,
                       form: &super::four_loop::MasterFormFourLoop,
                       rule: &str| {
            let (Some((_, edges)), Some(momenta)) = (
                programs.physical_edges(form.program),
                programs.physical_momenta(form.program),
            ) else {
                return false;
            };
            *integral = four_loop_long_form(edges, momenta, &form.powers, &mass);
            log::debug!(target: "vakint::saved_application", "phase=four_loop_master_transport rule={rule} program={} powers={:?} elapsed_seconds={:.6}", form.program, form.powers, started.elapsed().as_secs_f64());
            true
        };
        // (2) The input's own family: a master with exactly its denominators.
        if let Some(lines) = denominator_signature(contracted.as_view(), 4)
            && let Some(form) = forms.iter().find(|form| form.lines == lines)
        {
            return Ok(rewrite(integral, form, "own_denominators"));
        }
        // (3) The class representative: the first equal master in manifest
        // order under a verified map of the line matroid.
        let profile =
            match crate::topologies::power_colored_matroid_profile(contracted.as_view(), 4) {
                Ok(Some(profile)) => profile,
                Ok(None) | Err(VakintError::InvalidIntegralFormat(_)) => return Ok(false),
                Err(error) => return Err(error),
            };
        for form in forms.iter().filter(|form| form.profile == profile) {
            match crate::topologies::find_power_preserving_matroid_momentum_map(
                contracted.as_view(),
                form.contracted.as_view(),
                4,
                |_| Ok(true),
            ) {
                Ok(Some(true)) => return Ok(rewrite(integral, form, "class_representative")),
                Ok(_) | Err(VakintError::InvalidIntegralFormat(_)) => continue,
                Err(error) => return Err(error),
            }
        }
        Ok(false)
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;

    /// The lines `(id, left, right, momentum, mass, power)` of a long form.
    pub(crate) fn lines(integral: &Atom) -> Vec<(i64, i64, i64, Atom, Atom, Atom)> {
        let pattern = vk_parse!("prop(id_,edge(nl_,nr_),q_,m_,pow_)")
            .unwrap()
            .to_pattern();
        integral
            .pattern_match(&pattern, None, None)
            .map(|matched| {
                let integer = |name: &str| {
                    crate::get_integer_from_atom(matched[&vk_symbol!(name)].as_view()).unwrap()
                };
                (
                    integer("id_"),
                    integer("nl_"),
                    integer("nr_"),
                    matched[&vk_symbol!("q_")].clone(),
                    matched[&vk_symbol!("m_")].clone(),
                    matched[&vk_symbol!("pow_")].clone(),
                )
            })
            .collect()
    }

    pub(crate) fn long_form(lines: &[(i64, i64, i64, Atom, Atom, Atom)]) -> Atom {
        S.topo.call(
            lines
                .iter()
                .map(|(id, left, right, q, m, power)| {
                    S.prop
                        .call((*id, S.edge.call((*left, *right)), q, m, power))
                })
                .product::<Atom>(),
        )
    }

    /// Every shipped scalar four-loop master: its program form is left
    /// untouched; with reversed propagator ids, or contracted with relabelled
    /// vertices and flipped orientations (its own denominators) it is written
    /// as exactly its own program form; under loop relabellings it is written
    /// as one fixed shipped master (the class representative, the same for
    /// every relabelling) that equals it under a verified map; a dotted variant
    /// is rewritten only onto a shipped master equal to it under such a map.
    #[test]
    #[ignore = "loads the official four-loop data"]
    fn every_four_loop_master_form_is_written_in_its_program_form() {
        let engine = super::super::test_data::external_engine();
        let settings = VakintSettings {
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions::default(),
            )]),
            ..Default::default()
        };
        let data = engine.rustred_data.as_ref().unwrap();
        let programs = data.four_loop.as_ref().unwrap();
        let k = |axis: usize| S.k.call(axis);
        let relabel_a =
            |atom: &Atom| transport_numerator(atom, &[k(2), k(1) + k(3), -k(3), k(4) - k(1)]);
        let relabel_b =
            |atom: &Atom| transport_numerator(atom, &[-k(4), k(3), k(1) - k(2), k(2) + k(4)]);
        let one = Atom::one();
        let rewritten = |input: &Atom| {
            let mut integral = input.clone();
            let moved = engine
                .transport_four_loop_master(&settings, &mut integral, one.as_view())
                .unwrap();
            (moved, integral)
        };
        let shipped = |integral: &Atom| {
            programs.master_forms.get().unwrap().iter().any(|form| {
                let (_, edges) = programs.physical_edges(form.program).unwrap();
                let momenta = programs.physical_momenta(form.program).unwrap();
                four_loop_long_form(edges, momenta, &form.powers, &Atom::one()) == *integral
            })
        };
        // A verified power-preserving matroid-level map between two inputs.
        let equal = |left: &Atom, right: &Atom| {
            let contracted = |input: &Atom| {
                contract(&settings, input.as_view(), one.as_view())
                    .unwrap()
                    .unwrap()
                    .0
            };
            crate::topologies::find_power_preserving_matroid_momentum_map(
                contracted(left).as_view(),
                contracted(right).as_view(),
                4,
                |_| Ok(true),
            )
            .unwrap()
                == Some(true)
        };
        let mut checked = 0;
        for master in &data.loops[&4].manifest.masters {
            let alias = master["alias"].as_str().unwrap();
            let powers: Vec<i64> = serde_json::from_value(master["powers"].clone()).unwrap();
            let label = format!("four-loop-{}", alias.trim_start_matches("4L_"));
            let index = (0..4)
                .find(|index| programs.physical_edges(*index).unwrap().0 == label)
                .unwrap();
            let (_, edges) = programs.physical_edges(index).unwrap();
            let momenta = programs.physical_momenta(index).unwrap();
            let powers = &powers[..momenta.len()];
            let own = four_loop_long_form(edges, momenta, powers, &Atom::one());
            // The program form itself is left untouched.
            assert_eq!(
                rewritten(&own),
                (false, own.clone()),
                "{alias} {powers:?} program form"
            );
            if powers.iter().any(|power| *power < 0) {
                // Masters with numerators are not scalar images.
                continue;
            }
            let reversed = {
                let mut lines = lines(&own);
                let n = lines.len() as i64;
                for line in &mut lines {
                    line.0 = n + 1 - line.0;
                }
                long_form(&lines)
            };
            let (contracted_own, _, _) = contract(&settings, own.as_view(), one.as_view())
                .unwrap()
                .unwrap();
            let (generated, _) = {
                // Vertex labels, ids and orientations only: the own denominators.
                let mut lines = lines(&contracted_own);
                let vertices = lines
                    .iter()
                    .flat_map(|line| [line.1, line.2])
                    .max()
                    .unwrap();
                for (position, line) in lines.iter_mut().enumerate() {
                    (line.1, line.2) = (vertices + 1 - line.2, vertices + 1 - line.1);
                    if position % 2 == 0 {
                        line.3 = -&line.3;
                        (line.1, line.2) = (line.2, line.1);
                    }
                }
                (long_form(&lines), ())
            };
            for (form, input) in [("reversed", reversed), ("generator", generated)] {
                assert_eq!(
                    rewritten(&input),
                    (true, own.clone()),
                    "{alias} {powers:?} {form}"
                );
            }
            let (moved_a, representative) = rewritten(&relabel_a(&own));
            let (moved_b, other) = rewritten(&relabel_b(&own));
            assert!(moved_a && moved_b, "{alias} {powers:?} relabelled");
            assert_eq!(
                representative, other,
                "{alias} {powers:?}: one representative"
            );
            assert!(
                shipped(&representative),
                "{alias} {powers:?}: {representative}"
            );
            assert!(
                equal(&own, &representative),
                "{alias} {powers:?}: {representative}"
            );
            // A dotted variant is rewritten only onto a shipped master that
            // equals it (it can equal one only under a symmetry).
            let mut dotted = powers.to_vec();
            let first = dotted.iter().position(|power| *power > 0).unwrap();
            dotted[first] += 1;
            let input = four_loop_long_form(edges, momenta, &dotted, &Atom::one());
            let (moved, integral) = rewritten(&relabel_a(&input));
            if moved {
                assert!(
                    shipped(&integral) && equal(&input, &integral),
                    "{alias} dotted {dotted:?} rewritten onto {integral}"
                );
            }
            checked += 1;
        }
        assert!(checked > 0);
    }
}
