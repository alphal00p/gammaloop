//! Direct recognition of five-loop master inputs.
//!
//! A scalar term that is a package master in any momentum routing, line
//! labelling, numerator spelling, graph embedding or with its non-positive
//! lines given either as zero/negative-power propagators or contracted (the
//! form a graph generator emits), is rewritten as that master's own
//! common-basis representation before witness selection, so it is reduced as
//! the master itself instead of by an IBP walk from a symmetric image.
//!
//! The witness enumeration only sees the automorphisms of the graph that the
//! input is written on. A contracted input is matched to the census embedding
//! of its graph class and a parent-form input to its own parent; when the
//! master lives in another embedding of the same graph (master P387: census
//! `I5L_32745_pinch_4_6` versus the master's slots), or in a 2-isomorphic one
//! (a Whitney twist at a 2-vertex cut: same line momenta, non-isomorphic
//! incidence graph), no enumerated witness is the master and the
//! terminal-first selection cannot help.
//!
//! Recognition: contract every non-positive line (negative powers become
//! numerator factors) and compare the power-colored canonical incidence graph
//! with those of the package masters; masters on another graph with the same
//! power-colored line-matroid profile are compared at the matroid level. For
//! every verified power-preserving unimodular momentum map onto a candidate
//! (FeynKit verifies every denominator and the Jacobian), the transported
//! numerator is lowered over the master's denominators under the identity
//! witness of the master's defining parent. The term is rewritten as that
//! parent form, with that witness, when the lowering lies on remaining
//! terminals only; no automorphism enumeration and no entry admission are
//! involved, and a request made of remaining terminals only is then built
//! without the native walk (see `SavedApplication::evaluate_ordered_batch`).
//! The rewritten term is the same integral. Every other input keeps its
//! original path; a candidate whose first lowering has another numerator
//! degree than the master is abandoned (every map preserves the degree), and
//! non-master outcomes are memoized per contracted input.

use std::collections::{BTreeMap, VecDeque};
use std::sync::Arc;
use std::time::Instant;

use rustred::family::IntegralKey;
use rustred::scalar_numerator::FamilyScalarNumeratorService;
use sha2::{Digest, Sha256};
use symbolica::atom::{Atom, AtomCore, AtomView};

use super::{SavedApplication, WitnessPolicy, native_failure, poisoned, select};
use crate::execution;
use crate::rustred_evaluation::RustRedEvaluationError;
use crate::rustred_evaluation::master_transport::{
    contract, find, resource_error, transport_numerator, union,
};
use crate::rustred_evaluation::numerator::{MatchedScalarInput, ScalarNumeratorForm};
use crate::symbols::S;
use crate::topologies;
use crate::topologies::RegistryIdentity;
use crate::topologies::five_loop::common_momentum_rows;
use crate::topologies::five_loop::data as census;
use crate::{ReplacementRules, Topology, Vakint, VakintError, VakintSettings};

/// One package master in its own contracted long form.
pub(crate) struct MasterForm {
    key: IntegralKey,
    parent: usize,
    canonical: symbolica::graph::Graph<u8, symbolica::graph::Empty>,
    /// Power-colored profile of its line matroid (matroid-level candidates).
    profile: Option<crate::topologies::MatroidProfile>,
    /// Numerator degree in scalar products: the sum of its negative powers.
    degree: usize,
    contracted: Atom,
}

fn first_parent(key: &IntegralKey) -> Option<usize> {
    census::PARENTS.iter().position(|parent| {
        key.powers()
            .iter()
            .enumerate()
            .all(|(slot, power)| *power <= 0 || parent.physical_slots.contains(&slot))
    })
}

fn momentum(slot: usize) -> Atom {
    common_momentum_rows()[slot]
        .iter()
        .enumerate()
        .map(|(axis, coefficient)| Atom::num(*coefficient) * S.k.call(axis + 1))
        .sum()
}

fn incidence(parent: usize, slot: usize) -> Option<(usize, usize)> {
    let vertices = &census::PARENTS[parent].vertices;
    let signed = (slot + 1) as i64;
    Some((
        vertices
            .iter()
            .position(|vertex| vertex.contains(&signed))?,
        vertices
            .iter()
            .position(|vertex| vertex.contains(&-signed))?,
    ))
}

/// The master's positive lines in its first defining parent with every other
/// physical line contracted, at unit mass.
fn contracted_form(key: &IntegralKey, parent: usize) -> Option<Atom> {
    let physical = &census::PARENTS[parent].physical_slots;
    let mut root = BTreeMap::new();
    for slot in physical {
        if key.powers()[*slot] <= 0 {
            let (left, right) = incidence(parent, *slot)?;
            union(&mut root, left, right);
        }
    }
    let mut labels = BTreeMap::new();
    let mut integral = Atom::one();
    let mut id = 0usize;
    for slot in physical {
        let power = key.powers()[*slot];
        if power <= 0 {
            continue;
        }
        let (left, right) = incidence(parent, *slot)?;
        let (left, right) = (find(&mut root, left), find(&mut root, right));
        let next = labels.len() + 1;
        let left = *labels.entry(left).or_insert(next);
        let next = labels.len() + 1;
        let right = *labels.entry(right).or_insert(next);
        id += 1;
        integral *= S.prop.call((
            id,
            S.edge.call((left, right)),
            momentum(*slot),
            Atom::one(),
            Atom::num(power),
        ));
    }
    Some(S.topo.call(integral))
}

/// The master's defining-parent long form (every physical line, non-positive
/// ones at power zero) at the input's mass, and its positive base key.
fn parent_form(key: &IntegralKey, parent: usize, mass: &Atom) -> Option<(Atom, IntegralKey)> {
    let mut integral = Atom::one();
    for (index, slot) in census::PARENTS[parent].physical_slots.iter().enumerate() {
        let (left, right) = incidence(parent, *slot)?;
        integral *= S.prop.call((
            index + 1,
            S.edge.call((left + 1, right + 1)),
            momentum(*slot),
            mass,
            Atom::num(key.powers()[*slot].max(0)),
        ));
    }
    let base = IntegralKey::try_new(
        key.powers()
            .iter()
            .map(|power| (*power).max(0))
            .collect::<Vec<_>>(),
    )
    .ok()?;
    Some((S.topo.call(integral), base))
}

/// Largest numerator degree (in scalar products) among lowered keys, measured
/// from the positive `base` of the target form: a monomial `D^a` lowers to
/// `base - a`; `None` if a key lies above the base.
fn lowered_degree(base: &IntegralKey, keys: &[IntegralKey]) -> Option<usize> {
    keys.iter()
        .map(|key| {
            base.powers()
                .iter()
                .zip(key.powers())
                .try_fold(0usize, |sum, (base, power)| {
                    usize::try_from(base - power).ok().map(|step| sum + step)
                })
        })
        .try_fold(0usize, |degree, key| key.map(|key| degree.max(key)))
}

/// Memo key of a contracted scalar input (integral, numerator, mass).
fn memo_key(contracted: &Atom, numerator: &Atom, mass: &Atom) -> [u8; 32] {
    let mut hasher = Sha256::new();
    for atom in [contracted, numerator, mass] {
        hasher.update(atom.to_canonical_string().as_bytes());
        hasher.update([0u8]);
    }
    hasher.finalize().into()
}

/// Bound on the memoized non-master inputs of one loaded package.
const MAX_MISSES: usize = 1024;

/// Key of one memoized non-master input: the matcher registry and the
/// matching and lowering policy it was ruled out under, and the contracted
/// input itself.
#[derive(PartialEq, Eq)]
struct MissKey {
    registry: RegistryIdentity,
    policy: WitnessPolicy,
    input: [u8; 32],
}

/// Bounded first-in-first-out memo of contracted inputs that no package
/// master accepts under a given registry and policy.
#[derive(Default)]
pub(super) struct MasterTransportMisses {
    entries: VecDeque<MissKey>,
}

impl MasterTransportMisses {
    fn contains(&self, key: &MissKey) -> bool {
        self.entries.contains(key)
    }

    fn insert(&mut self, key: MissKey) {
        if self.contains(&key) {
            return;
        }
        while self.entries.len() >= MAX_MISSES {
            self.entries.pop_front();
        }
        self.entries.push_back(key);
    }

    pub(super) fn clear(&mut self) {
        self.entries.clear();
    }

    #[cfg(test)]
    fn len(&self) -> usize {
        self.entries.len()
    }
}

/// Whether `error` stops the request instead of only disabling the
/// recognition: a resource limit ([`resource_error`]), or a poisoned lock,
/// whose state is not used again.
fn fatal_error(error: &VakintError) -> bool {
    resource_error(error)
        || matches!(
            error,
            VakintError::RustRedEvaluation(RustRedEvaluationError::CacheLockPoisoned)
        )
}

/// A structural failure is an absent value; fatal errors propagate.
fn structural<T>(result: Result<Option<T>, VakintError>) -> Result<Option<T>, VakintError> {
    match result {
        Err(error) if !fatal_error(&error) => Ok(None),
        result => result,
    }
}

/// The master's contracted form, or `None` when it has no contracted
/// canonical graph. Only fatal errors ([`fatal_error`]) are errors.
fn master_form(key: &IntegralKey) -> Result<Option<MasterForm>, VakintError> {
    let Some(parent) = first_parent(key) else {
        return Ok(None);
    };
    let Some(contracted) = contracted_form(key, parent) else {
        return Ok(None);
    };
    let Some(canonical) = structural(topologies::power_colored_canonical_graph(
        contracted.as_view(),
        5,
    ))?
    else {
        return Ok(None);
    };
    let profile = structural(topologies::power_colored_matroid_profile(
        contracted.as_view(),
        5,
    ))?;
    let degree = key
        .powers()
        .iter()
        .filter(|power| **power < 0)
        .map(|power| power.unsigned_abs() as usize)
        .sum();
    Ok(Some(MasterForm {
        key: key.clone(),
        parent,
        canonical,
        profile,
        degree,
        contracted,
    }))
}

impl SavedApplication {
    /// The package masters in their contracted long forms, computed once.
    /// A stopped computation (cancellation or a resource limit) is not
    /// retained: the next call computes the forms again.
    fn master_forms(&self) -> Result<Arc<Vec<MasterForm>>, VakintError> {
        if let Some(forms) = self.master_forms.lock().map_err(poisoned)?.as_ref() {
            return Ok(Arc::clone(forms));
        }
        let started = Instant::now();
        let mut forms = Vec::new();
        let mut skipped = 0;
        for key in self.own_terminals().keys() {
            execution::checkpoint()?;
            match master_form(key)? {
                Some(form) => forms.push(form),
                None => skipped += 1,
            }
        }
        log::debug!(target: "vakint::saved_application", "phase=master_forms masters={} skipped={skipped} elapsed_seconds={:.6}", forms.len(), started.elapsed().as_secs_f64());
        // A concurrent first computation may have finished first; keep it.
        let mut slot = self.master_forms.lock().map_err(poisoned)?;
        Ok(Arc::clone(slot.get_or_insert_with(|| Arc::new(forms))))
    }
}

impl Vakint {
    /// The exact lowered keys of a scalar numerator under one witness, without
    /// the saved entry-union admission check of [`Self::matched_input_key_with`]
    /// (a remaining terminal reduces to itself whether or not its own key is
    /// inside the recorded entry predicates). Used by the tests; evaluation
    /// shares one lowering service per call ([`Self::witness_keys_with`]).
    #[cfg(test)]
    pub(super) fn witness_keys_unchecked(
        &self,
        settings: &VakintSettings,
        application: &SavedApplication,
        numerator: AtomView,
        matched: &ReplacementRules,
    ) -> Result<Vec<IntegralKey>, VakintError> {
        let scalar = application.scalar_numerator_service(settings)?;
        self.witness_keys_with(settings, &scalar, numerator, matched)
    }

    /// The exact lowered keys of a scalar numerator under one witness, without
    /// the saved entry-union admission check, with a prepared lowering service.
    fn witness_keys_with(
        &self,
        settings: &VakintSettings,
        scalar: &FamilyScalarNumeratorService<'_>,
        numerator: AtomView,
        matched: &ReplacementRules,
    ) -> Result<Vec<IntegralKey>, VakintError> {
        let mut matched = matched.clone();
        matched.apply_replacement_rules()?;
        let mut term = crate::VakintTerm {
            integral: Atom::one(),
            numerator: numerator.to_owned(),
            vectors: Vec::new(),
        };
        term.apply_scalar_numerator_replacement_rules(&matched, settings)?;
        let descriptor = select(&matched.canonical_topology)?;
        let input = MatchedScalarInput::prepare(
            term.numerator.as_view(),
            &matched,
            &descriptor.momenta,
            descriptor.physical_slots,
            15,
            settings,
            ScalarNumeratorForm::PreserveProducts,
        )?;
        let lowered = scalar
            .lower_weighted(&input.numerator, &input.target, &input.mass_squared)
            .map_err(native_failure)?;
        Ok(lowered
            .terms()
            .iter()
            .map(|term| term.integral().clone())
            .collect())
    }

    /// Rewrite a five-loop scalar term that equals a package master as that
    /// master's own common-basis representation (see the module
    /// documentation) and return the witness to use for the rewritten term:
    /// the ordinary first (incidence) witness of the rewritten term, which is
    /// the identity map onto its defining parent's census topology, accepted
    /// only if the numerator lowers under it onto remaining terminals only. A
    /// terminal-only key of one integral is unique, so this is the key the
    /// terminal-first selection returns, without enumerating automorphisms.
    /// `None` leaves the term untouched.
    pub(crate) fn transport_rustred_master_term(
        &self,
        settings: &VakintSettings,
        integral: &mut Atom,
        numerator: &mut Atom,
    ) -> Result<Option<ReplacementRules>, VakintError> {
        // Recognition is an optimization: a structural failure on an input
        // the ordinary path accepts leaves the term untouched; only resource
        // limits and poisoned locks propagate.
        match self.transport_rustred_master_term_checked(settings, integral, numerator) {
            Err(error) if !fatal_error(&error) => {
                log::debug!(target: "vakint::saved_application", "phase=master_transport outcome=skipped error={error}");
                Ok(None)
            }
            result => result,
        }
    }

    fn transport_rustred_master_term_checked(
        &self,
        settings: &VakintSettings,
        integral: &mut Atom,
        numerator: &mut Atom,
    ) -> Result<Option<ReplacementRules>, VakintError> {
        if settings.rustred_artifact_path.is_none() && !self.has_rustred_loop(5) {
            return Ok(None);
        }
        let started = std::time::Instant::now();
        let outcome = |outcome: &str, candidates: usize, maps: usize| {
            log::debug!(target: "vakint::saved_application", "phase=master_transport outcome={outcome} candidates={candidates} maps={maps} elapsed_seconds={:.6}", started.elapsed().as_secs_f64());
        };
        let Some((contracted, contracted_numerator, mass)) =
            contract(settings, integral.as_view(), numerator.as_view())?
        else {
            outcome("not_a_long_form", 0, 0);
            return Ok(None);
        };
        let canonical =
            match crate::topologies::power_colored_canonical_graph(contracted.as_view(), 5) {
                Ok(Some(canonical)) => canonical,
                Ok(None) | Err(VakintError::InvalidIntegralFormat(_)) => {
                    outcome("no_canonical_form", 0, 0);
                    return Ok(None);
                }
                Err(error) => return Err(error),
            };
        let application = self.saved_application(settings)?;
        let forms = application.master_forms()?;
        // Masters on the same colored graph first; then masters on another
        // graph with the same colored line-matroid profile (2-isomorphic
        // embeddings), compared by matroid-level maps.
        let profile =
            match crate::topologies::power_colored_matroid_profile(contracted.as_view(), 5) {
                Ok(profile) => profile,
                Err(VakintError::InvalidIntegralFormat(_)) => None,
                Err(error) => return Err(error),
            };
        let candidates = forms
            .iter()
            .filter(|form| form.canonical == canonical)
            .map(|form| (form, false))
            .chain(
                forms
                    .iter()
                    .filter(|form| {
                        form.canonical != canonical && profile.is_some() && form.profile == profile
                    })
                    .map(|form| (form, true)),
            )
            .collect::<Vec<_>>();
        if candidates.is_empty() {
            outcome("no_candidate", 0, 0);
            return Ok(None);
        }
        // A miss holds for the registry the candidates were matched in and
        // for the matching and lowering policy they were ruled out under.
        let memo = MissKey {
            registry: self.topologies.registry_identity(),
            policy: WitnessPolicy::from(settings),
            input: memo_key(&contracted, &contracted_numerator, &mass),
        };
        if application
            .master_transport_misses
            .lock()
            .map_err(poisoned)?
            .contains(&memo)
        {
            outcome("not_a_master_memoized", candidates.len(), 0);
            return Ok(None);
        }
        let terminals = application.own_terminals();
        // One lowering service for every map of this call.
        let scalar = application.scalar_numerator_service(settings)?;
        let mut tried = 0;
        // Whether every candidate was ruled out by the master test itself;
        // a candidate abandoned on a structural failure leaves the input
        // undecided, and an undecided input is not memoized.
        let mut definitive = true;
        for (form, matroid) in &candidates {
            let Some((target, base)) = parent_form(&form.key, form.parent, &mass) else {
                definitive = false;
                continue;
            };
            let Some(witness) = self
                .topologies
                .match_topologies_to_user_input(target.as_view(), settings.allow_unknown_integrals)?
                .filter(|witness| matches!(witness.canonical_topology, Topology::FiveLoop(_)))
            else {
                definitive = false;
                continue;
            };
            // The maps are offered lazily: the first map whose transported
            // numerator lowers onto remaining terminals only ends the search
            // (highly symmetric product graphs have many). Every map
            // preserves the numerator degree, so a first lowering of another
            // degree than the master's ends this candidate.
            let mut accepted = None;
            let mut first = true;
            let mut accept = |images: &[Atom]| -> Result<bool, VakintError> {
                tried += 1;
                let transported = transport_numerator(&contracted_numerator, images);
                let keys = match self.witness_keys_with(
                    settings,
                    &scalar,
                    transported.as_view(),
                    &witness,
                ) {
                    Ok(keys) => keys,
                    Err(error) if fatal_error(&error) => return Err(error),
                    Err(_) => {
                        definitive = false;
                        return Ok(false);
                    }
                };
                if !keys.is_empty() && keys.iter().all(|key| terminals.contains_key(key)) {
                    accepted = Some((transported, keys.len()));
                    return Ok(true);
                }
                Ok(std::mem::take(&mut first) && lowered_degree(&base, &keys) != Some(form.degree))
            };
            let found = if *matroid {
                crate::topologies::find_power_preserving_matroid_momentum_map(
                    contracted.as_view(),
                    form.contracted.as_view(),
                    5,
                    &mut accept,
                )
            } else {
                crate::topologies::find_power_preserving_momentum_map(
                    contracted.as_view(),
                    form.contracted.as_view(),
                    5,
                    &mut accept,
                )
            };
            match found {
                Ok(Some(_)) => {}
                // The search does not support this input: nothing is ruled out.
                Ok(None) | Err(VakintError::InvalidIntegralFormat(_)) => definitive = false,
                Err(error) => return Err(error),
            }
            let Some((transported, keys)) = accepted else {
                continue;
            };
            log::debug!(target: "vakint::five_loop_match", "phase=master_transport_selected master={:?} keys={keys} matroid={matroid}", form.key.powers());
            *integral = target;
            *numerator = transported;
            outcome("master", candidates.len(), tried);
            return Ok(Some(witness));
        }
        if definitive {
            application
                .master_transport_misses
                .lock()
                .map_err(poisoned)?
                .insert(memo);
            outcome("not_a_master", candidates.len(), tried);
        } else {
            outcome("undecided", candidates.len(), tried);
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::fs;
    use std::panic::{self, AssertUnwindSafe};
    use std::sync::Mutex;

    use rustred::solver::CandidateRoutedApplicationObserver;

    use super::*;
    use crate::rustred_evaluation::master_transport::tests::{lines, long_form};
    use crate::rustred_evaluation::test_data;
    use crate::topologies::Topologies;
    use crate::utils::vakint_macros::{vk_parse, vk_symbol};

    fn miss(registry: &RegistryIdentity, settings: &VakintSettings, index: u16) -> MissKey {
        let mut input = [0u8; 32];
        input[..2].copy_from_slice(&index.to_le_bytes());
        MissKey {
            registry: registry.clone(),
            policy: WitnessPolicy::from(settings),
            input,
        }
    }

    /// A memoized non-master holds only for its registry and policy, and the
    /// memo keeps the newest [`MAX_MISSES`] inputs.
    #[test]
    fn non_master_memo_is_bounded_and_keyed_by_registry_and_policy() {
        Vakint::initialize_vakint_symbols();
        let registry = Topologies::generate_topologies()
            .unwrap()
            .registry_identity();
        let other = Topologies::generate_topologies()
            .unwrap()
            .registry_identity();
        let settings = VakintSettings::default();
        let strict = VakintSettings {
            verify_numerator_identification: true,
            ..Default::default()
        };
        let indexed = VakintSettings {
            use_dot_product_notation: !settings.use_dot_product_notation,
            ..Default::default()
        };
        let mut misses = MasterTransportMisses::default();
        misses.insert(miss(&registry, &settings, 0));
        misses.insert(miss(&registry, &settings, 0));
        assert_eq!(misses.len(), 1);
        assert!(misses.contains(&miss(&registry, &settings, 0)));
        assert!(!misses.contains(&miss(&other, &settings, 0)));
        assert!(!misses.contains(&miss(&registry, &strict, 0)));
        assert!(!misses.contains(&miss(&registry, &indexed, 0)));
        let last = u16::try_from(MAX_MISSES).unwrap();
        for index in 1..=last {
            misses.insert(miss(&registry, &settings, index));
        }
        assert_eq!(misses.len(), MAX_MISSES);
        assert!(!misses.contains(&miss(&registry, &settings, 0)));
        assert!(misses.contains(&miss(&registry, &settings, 1)));
        assert!(misses.contains(&miss(&registry, &settings, last)));
        misses.clear();
        assert_eq!(misses.len(), 0);
    }

    /// A common-basis integrand in its first defining parent, as
    /// `admission_census_tests::input_for_key` builds it.
    fn parent_input(key: &IntegralKey) -> Option<(Atom, Atom)> {
        let (integral, _) = parent_form(key, first_parent(key)?, &Atom::one())?;
        let mut numerator = Atom::one();
        for (slot, power) in key.powers().iter().enumerate() {
            if *power < 0 {
                numerator *= (S.dot.call((momentum(slot), momentum(slot))) - Atom::one())
                    .pow(power.unsigned_abs() as u32);
            }
        }
        Some((integral, numerator))
    }

    /// A unimodular loop-momentum relabelling: k1->k2, k2->k1+k3, k3->-k3,
    /// k4->k5, k5->k4-k2.
    fn relabel(atom: &Atom) -> Atom {
        let k = |axis: usize| S.k.call(axis);
        transport_numerator(atom, &[k(2), k(1) + k(3), -k(3), k(5), k(4) - k(2)])
    }

    fn canonical(input: &Atom) -> symbolica::graph::Graph<u8, symbolica::graph::Empty> {
        crate::topologies::power_colored_canonical_graph(input.as_view(), 5)
            .unwrap()
            .unwrap()
    }

    /// A deterministic pseudo-random graph-generator spelling of a long form
    /// and its numerator: vertices relabelled, propagator ids permuted, line
    /// orientations flipped (momentum negated) and a unimodular loop
    /// relabelling applied to both.
    fn generator_form(integral: &Atom, numerator: &Atom, loops: usize, seed: u64) -> (Atom, Atom) {
        let mut state = seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) | 1;
        let mut next = move |modulus: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 33) as usize) % modulus.max(1)
        };
        let mut images = (1..=loops).map(|axis| S.k.call(axis)).collect::<Vec<_>>();
        for _ in 0..8 {
            let (i, j) = (next(loops), next(loops));
            match next(3) {
                0 if i != j => {
                    let sign = if next(2) == 0 { 1 } else { -1 };
                    images[i] = &images[i] + Atom::num(sign) * &images[j];
                }
                1 => images.swap(i, j),
                _ => images[i] = -&images[i],
            }
        }
        let mut lines = lines(integral);
        let vertices = lines
            .iter()
            .flat_map(|line| [line.1, line.2])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let mut labels = vertices.clone();
        for index in (1..labels.len()).rev() {
            labels.swap(index, next(index + 1));
        }
        let relabel = |vertex: i64| labels[vertices.iter().position(|v| *v == vertex).unwrap()];
        let mut ids = (1..=lines.len() as i64).collect::<Vec<_>>();
        for index in (1..ids.len()).rev() {
            ids.swap(index, next(index + 1));
        }
        for (line, id) in lines.iter_mut().zip(ids) {
            line.0 = id;
            let (left, right) = (relabel(line.1), relabel(line.2));
            if next(2) == 0 {
                (line.1, line.2) = (left, right);
            } else {
                (line.1, line.2) = (right, left);
                line.3 = -&line.3;
            }
        }
        (
            transport_numerator(&long_form(&lines), &images),
            transport_numerator(numerator, &images),
        )
    }

    /// The Whitney twists of a contracted long form (a 2-vertex cut {u, v} and
    /// a component C of the rest: the C-side lines exchange u and v and are
    /// reversed, momenta unchanged; the same denominators, a valid routing)
    /// whose power-colored incidence graph is not isomorphic to the input's.
    fn whitney_twists(integral: &Atom) -> Vec<Atom> {
        let lines = lines(integral);
        let vertices = lines
            .iter()
            .flat_map(|line| [line.1, line.2])
            .collect::<BTreeSet<_>>();
        let original = canonical(integral);
        let mut twists = Vec::new();
        for &u in &vertices {
            for &v in vertices.range(u + 1..) {
                let mut root = BTreeMap::new();
                for line in &lines {
                    if ![u, v].contains(&line.1) && ![u, v].contains(&line.2) {
                        union(&mut root, line.1, line.2);
                    }
                }
                let components = vertices
                    .iter()
                    .filter(|vertex| ![u, v].contains(vertex))
                    .map(|vertex| find(&mut root, *vertex))
                    .collect::<BTreeSet<_>>();
                if components.len() < 2 {
                    continue;
                }
                for component in components {
                    let mut twisted = lines.clone();
                    for line in &mut twisted {
                        let inside = |vertex: i64, root: &mut BTreeMap<i64, i64>| {
                            ![u, v].contains(&vertex) && find(root, vertex) == component
                        };
                        if inside(line.1, &mut root) || inside(line.2, &mut root) {
                            let swap = |vertex: i64| match vertex {
                                x if x == u => v,
                                x if x == v => u,
                                x => x,
                            };
                            (line.1, line.2) = (swap(line.2), swap(line.1));
                        }
                    }
                    let twisted = long_form(&twisted);
                    if canonical(&twisted) != original
                        && !twists
                            .iter()
                            .any(|other| canonical(other) == canonical(&twisted))
                    {
                        twists.push(twisted);
                    }
                }
            }
        }
        twists
    }

    /// Package-free: contraction, power-colored canonical forms and the
    /// verified power-preserving maps of the five-loop master P387.
    #[test]
    fn power_preserving_maps_find_relabelled_copies_and_respect_powers() {
        Vakint::initialize_vakint_symbols();
        let key = IntegralKey::try_new(vec![1, 1, 0, 1, 2, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1]).unwrap();
        let parent = first_parent(&key).unwrap();
        let contracted = contracted_form(&key, parent).unwrap();
        // Contracting the parent form with the negative power written on its
        // line reproduces the master's contracted graph and moves that power
        // into the numerator, as `parent_input` writes it.
        let (_, numerator) = parent_input(&key).unwrap();
        let mut signed = Atom::one();
        for (index, slot) in census::PARENTS[parent].physical_slots.iter().enumerate() {
            let (left, right) = incidence(parent, *slot).unwrap();
            signed *= S.prop.call((
                index + 1,
                S.edge.call((left + 1, right + 1)),
                momentum(*slot),
                Atom::one(),
                Atom::num(key.powers()[*slot]),
            ));
        }
        let signed = S.topo.call(signed);
        let one = Atom::one();
        let (from_parent, moved, mass) =
            contract(&VakintSettings::default(), signed.as_view(), one.as_view())
                .unwrap()
                .unwrap();
        assert_eq!(mass, Atom::one());
        assert_eq!(canonical(&from_parent), canonical(&contracted));
        assert_eq!(moved, numerator);
        // A relabelled copy maps back, by maps that are verified and unimodular.
        let relabelled = relabel(&contracted);
        assert_eq!(canonical(&relabelled), canonical(&contracted));
        let maps = crate::topologies::power_preserving_momentum_maps(
            relabelled.as_view(),
            contracted.as_view(),
            5,
        )
        .unwrap()
        .unwrap();
        assert!(!maps.is_empty());
        // Transporting the relabelled numerator by any map gives back a
        // numerator over the master's lines (the inverse relabelling).
        assert!(maps.iter().all(|images| images.len() == 5));
        // Another power pattern on the same graph has a different colored
        // canonical form and no power-preserving map.
        let other =
            IntegralKey::try_new(vec![1, 1, 0, 1, 3, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1]).unwrap();
        let other = contracted_form(&other, first_parent(&other).unwrap()).unwrap();
        assert_ne!(canonical(&other), canonical(&contracted));
        assert!(
            crate::topologies::power_preserving_momentum_maps(
                other.as_view(),
                contracted.as_view(),
                5
            )
            .unwrap()
            .unwrap()
            .is_empty()
        );
        // The pseudo-random graph-generator spelling is the same colored graph.
        let (generated, _) = generator_form(&contracted, &Atom::one(), 5, 7);
        assert_eq!(canonical(&generated), canonical(&contracted));
    }

    /// Package-free: the matroid-level maps recognise Whitney-twisted
    /// embeddings of masters (no graph isomorphism exists), every map they
    /// offer is verified, and they respect powers.
    #[test]
    fn matroid_maps_recognise_whitney_twists_and_respect_powers() {
        Vakint::initialize_vakint_symbols();
        for powers in [
            // The five-loop masters P472, P463, P536 and P426.
            [1, 1, 2, 0, 0, 1, 1, 1, 1, 1, 0, 1, 0, 1, 1],
            [1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1],
            [2, 1, 1, 0, 0, 1, 1, 0, 0, 1, 0, 1, 1, 0, 1],
            [1, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 1, 1, 0],
        ] {
            let key = IntegralKey::try_new(powers.to_vec()).unwrap();
            let contracted = contracted_form(&key, first_parent(&key).unwrap()).unwrap();
            let twists = whitney_twists(&contracted);
            assert!(!twists.is_empty(), "{powers:?} has a non-isomorphic twist");
            let profile = |input: &Atom| {
                crate::topologies::power_colored_matroid_profile(input.as_view(), 5)
                    .unwrap()
                    .unwrap()
            };
            for twist in twists.iter().chain([&contracted]) {
                let (generated, _) = generator_form(twist, &Atom::one(), 5, 11);
                for input in [twist.clone(), generated] {
                    assert_eq!(profile(&input), profile(&contracted));
                    let mut maps = 0;
                    let found = crate::topologies::find_power_preserving_matroid_momentum_map(
                        input.as_view(),
                        contracted.as_view(),
                        5,
                        |images| {
                            maps += 1;
                            assert_eq!(images.len(), 5);
                            Ok(false)
                        },
                    )
                    .unwrap();
                    assert_eq!(found, Some(false));
                    assert!(maps > 0, "{powers:?}: no matroid map from {input}");
                    // The colored-graph search cannot see a twist.
                    if canonical(&input) != canonical(&contracted) {
                        assert_eq!(
                            crate::topologies::find_power_preserving_momentum_map(
                                input.as_view(),
                                contracted.as_view(),
                                5,
                                |_| Ok(true),
                            )
                            .unwrap(),
                            Some(false)
                        );
                    }
                }
            }
            // Another power on one line: no power-preserving map.
            let mut dotted = powers;
            let slot = dotted.iter().position(|power| *power == 1).unwrap();
            dotted[slot] = 2;
            let dotted = IntegralKey::try_new(dotted.to_vec()).unwrap();
            let dotted = contracted_form(&dotted, first_parent(&dotted).unwrap()).unwrap();
            assert_eq!(
                crate::topologies::find_power_preserving_matroid_momentum_map(
                    twists[0].as_view(),
                    dotted.as_view(),
                    5,
                    |_| Ok(true),
                )
                .unwrap(),
                Some(false)
            );
        }
    }

    /// Leave `lock` poisoned, as a panic while it is held does.
    fn poison<T>(lock: &Mutex<T>) {
        let poisoned = panic::catch_unwind(AssertUnwindSafe(|| {
            let _guard = lock.lock().unwrap();
            panic!("intentional lock poisoning control");
        }));
        assert!(poisoned.is_err());
    }

    fn assert_poisoned(result: Result<Option<ReplacementRules>, VakintError>) {
        assert!(matches!(
            result,
            Err(VakintError::RustRedEvaluation(
                RustRedEvaluationError::CacheLockPoisoned
            ))
        ));
    }

    /// The contracted form of the five-loop master P463 and a Whitney twist
    /// of it (the same integral, a non-isomorphic graph).
    fn contracted_and_twist() -> (Atom, Atom) {
        let key = IntegralKey::try_new(vec![1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 0, 1, 0, 0, 1]).unwrap();
        let contracted = contracted_form(&key, first_parent(&key).unwrap()).unwrap();
        let twist = whitney_twists(&contracted).swap_remove(0);
        (contracted, twist)
    }

    /// Every loop momentum doubled: the lines keep their matroid, but no
    /// basis of them is unimodular.
    fn doubled(atom: &Atom) -> Atom {
        let images = (1..=5)
            .map(|axis| Atom::num(2) * S.k.call(axis))
            .collect::<Vec<_>>();
        transport_numerator(atom, &images)
    }

    /// Package-free: a poisoned lock stops the request; it is not a
    /// structural failure that leaves the term to the ordinary path.
    #[test]
    fn a_poisoned_lock_is_not_an_unrecognised_master() {
        Vakint::initialize_vakint_symbols();
        let package = tempfile::tempdir().unwrap();
        fs::write(package.path().join("application.json"), "{}").unwrap();
        let settings = VakintSettings {
            rustred_artifact_path: Some(package.path().to_owned()),
            ..Default::default()
        };
        let engine = Vakint::new().unwrap();
        let (mut integral, _) = contracted_and_twist();
        let mut numerator = Atom::one();
        // An unreadable package only disables the recognition.
        assert!(
            engine
                .transport_rustred_master_term(&settings, &mut integral, &mut numerator)
                .unwrap()
                .is_none()
        );
        poison(&engine.rustred_application);
        assert_poisoned(engine.transport_rustred_master_term(
            &settings,
            &mut integral,
            &mut numerator,
        ));
    }

    /// Package-free: an input that is a matroid-level candidate of a master
    /// (equal profiles) but has no unimodular line basis is not searched;
    /// `None` is not the `Some(false)` of a completed search.
    #[test]
    fn a_matroid_candidate_without_a_unimodular_basis_is_not_searched() {
        Vakint::initialize_vakint_symbols();
        let (contracted, twist) = contracted_and_twist();
        let doubled = doubled(&twist);
        let profile = |input: &Atom| {
            topologies::power_colored_matroid_profile(input.as_view(), 5)
                .unwrap()
                .unwrap()
        };
        assert_eq!(profile(&doubled), profile(&contracted));
        assert_ne!(canonical(&doubled), canonical(&contracted));
        assert_eq!(
            topologies::find_power_preserving_matroid_momentum_map(
                doubled.as_view(),
                contracted.as_view(),
                5,
                |_| Ok(true),
            )
            .unwrap(),
            None
        );
    }

    /// Only a completed search memoizes a non-master, and a poisoned
    /// recognition state of the loaded package stops the request.
    #[test]
    #[ignore = "loads the official five-loop saved application (minutes)"]
    fn unsupported_searches_are_not_memoized_and_poisoned_state_is_an_error() {
        let directory = test_data::external_path_through(5).join("5L/ibps");
        let mut settings = VakintSettings::default();
        let engine = Vakint::new()
            .unwrap()
            .with_rustred_application(&mut settings, &directory)
            .unwrap();
        let application = engine.saved_application(&settings).unwrap();
        let transport = |integral: &Atom, numerator: &Atom| {
            engine.transport_rustred_master_term(
                &settings,
                &mut integral.clone(),
                &mut numerator.clone(),
            )
        };
        let misses = || application.master_transport_misses.lock().unwrap().len();
        let (_, twist) = contracted_and_twist();
        assert!(transport(&twist, &Atom::one()).unwrap().is_some());
        assert!(transport(&doubled(&twist), &Atom::one()).unwrap().is_none());
        assert_eq!(misses(), 0);
        // P387 with its numerator squared is a decided non-master.
        let key = IntegralKey::try_new(vec![1, 1, 0, 1, 2, -2, 1, 1, 1, 1, 0, 1, 0, 0, 1]).unwrap();
        let (integral, numerator) = parent_input(&key).unwrap();
        assert!(transport(&integral, &numerator).unwrap().is_none());
        assert_eq!(misses(), 1);

        poison(&application.master_transport_misses);
        assert_poisoned(transport(&integral, &numerator));
        poison(&application.master_forms);
        assert_poisoned(transport(&twist, &Atom::one()));
    }

    /// Every package master in its parent form, contracted, and relabelled in
    /// both forms is rewritten as the master itself (its identity witness
    /// lowers to exactly the master key); the P387-sector non-masters V1-V3
    /// (numerator squared, extra dots) keep their ordinary path; any rewrite
    /// of a dotted or numerator variant of a master lands on a single master.
    #[test]
    #[ignore = "loads the official five-loop saved application (minutes)"]
    fn every_master_input_form_is_transported_to_the_master_and_variants_are_not() {
        let directory = super::super::super::test_data::external_path_through(5).join("5L/ibps");
        let mut settings = VakintSettings::default();
        let engine = super::super::super::test_data::external_engine()
            .with_rustred_application(&mut settings, &directory)
            .unwrap();
        let application = engine.saved_application(&settings).unwrap();
        let terminals = application
            .own_terminals()
            .keys()
            .cloned()
            .collect::<BTreeSet<_>>();
        let transported_keys = |integral: &Atom, numerator: &Atom| {
            let (mut integral, mut numerator) = (integral.clone(), numerator.clone());
            engine
                .transport_rustred_master_term(&settings, &mut integral, &mut numerator)
                .unwrap()
                .map(|witness| {
                    engine
                        .witness_keys_unchecked(
                            &settings,
                            &application,
                            numerator.as_view(),
                            &witness,
                        )
                        .unwrap()
                })
        };
        let mut checked = 0;
        for key in &terminals {
            let (integral, numerator) = parent_input(key).unwrap();
            let (contracted, contracted_numerator, _) =
                contract(&settings, integral.as_view(), numerator.as_view())
                    .unwrap()
                    .unwrap();
            let mut forms = vec![
                (integral.clone(), numerator.clone()),
                (contracted.clone(), contracted_numerator.clone()),
                (relabel(&contracted), relabel(&contracted_numerator)),
                (relabel(&integral), relabel(&numerator)),
            ];
            forms.extend(
                whitney_twists(&contracted)
                    .into_iter()
                    .map(|twist| (twist, contracted_numerator.clone())),
            );
            for (form, (integral, numerator)) in forms.iter().enumerate() {
                assert_eq!(
                    transported_keys(integral, numerator),
                    Some(vec![key.clone()]),
                    "master {:?}, form {form}",
                    key.powers()
                );
            }
            let first_positive = key.powers().iter().position(|power| *power > 0).unwrap();
            let first_free = key.powers().iter().position(|power| *power <= 0).unwrap();
            for (slot, delta) in [(first_positive, 1), (first_free, -1)] {
                let mut powers = key.powers().to_vec();
                powers[slot] += delta;
                let variant = IntegralKey::try_new(powers).unwrap();
                let Some((integral, numerator)) = parent_input(&variant) else {
                    continue;
                };
                if let Some(keys) = transported_keys(&integral, &numerator) {
                    assert!(
                        keys.len() == 1 && terminals.contains(&keys[0]),
                        "variant {:?} rewritten onto {keys:?}",
                        variant.powers()
                    );
                }
            }
            checked += 1;
        }
        assert_eq!(checked, terminals.len());
        for powers in [
            [1, 1, 0, 1, 2, -2, 1, 1, 1, 1, 0, 1, 0, 0, 1],
            [1, 1, 0, 1, 3, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1],
            [2, 1, 0, 1, 2, -1, 1, 1, 1, 1, 0, 1, 0, 0, 1],
        ] {
            let variant = IntegralKey::try_new(powers.to_vec()).unwrap();
            let (integral, numerator) = parent_input(&variant).unwrap();
            let (contracted, contracted_numerator, _) =
                contract(&settings, integral.as_view(), numerator.as_view())
                    .unwrap()
                    .unwrap();
            assert_eq!(transported_keys(&integral, &numerator), None, "{powers:?}");
            assert_eq!(
                transported_keys(&contracted, &contracted_numerator),
                None,
                "{powers:?} contracted"
            );
        }
    }

    /// End to end, as an evaluation runs: every package master given in its
    /// parent form, contracted (a graph generator's form), in a pseudo-random
    /// graph-generator spelling (ids, vertex labels, orientations, loop
    /// momenta) and as a non-isomorphic Whitney twist of its contraction is
    /// reduced as the master itself, through `evaluate_rustred_symbolic` (Retain)
    /// and through the public `evaluate` (Numerical), with no native walk:
    /// either no native request (a request of remaining terminals only) or at
    /// most two processed keys. Every form gives the parent form's value; a
    /// non-product master's Retain value is that master alone.
    #[test]
    #[ignore = "loads the official five-loop package and evaluates every master (minutes)"]
    fn every_master_input_form_is_reduced_as_the_master_without_a_walk() {
        let root = super::super::super::test_data::external_path_through(5);
        let mut engine = Vakint::new().unwrap();
        engine.load_external_data(&root, 5).unwrap();
        let settings = |mode: crate::RustRedMasterMode| VakintSettings {
            form_exe_path: "/master-transport-test-must-not-use-form".into(),
            evaluation_order: crate::EvaluationOrder(vec![crate::EvaluationMethod::RustRed(
                crate::RustRedEvaluationOptions { master_mode: mode },
            )]),
            number_of_terms_in_epsilon_expansion: 6,
            ..Default::default()
        };
        let retain = settings(crate::RustRedMasterMode::Retain);
        let numerical = settings(crate::RustRedMasterMode::Numerical);
        let application = engine.saved_application(&retain).unwrap();
        let (fingerprint, products) = {
            let prepared = application.prepared.lock().unwrap();
            let fingerprint = prepared.family().fingerprint().to_owned();
            let products = prepared
                .remaining_terminals()
                .iter()
                .filter(|terminal| {
                    terminal.family_fingerprint() == fingerprint
                        && (prepared.terminal_product(terminal).is_some()
                            || prepared.terminal_product_chart(terminal).is_some())
                })
                .map(|terminal| terminal.integral().clone())
                .collect::<BTreeSet<_>>();
            (fingerprint, products)
        };
        let terminals = application
            .own_terminals()
            .keys()
            .cloned()
            .collect::<BTreeSet<_>>();
        let masters = vk_parse!("RustRedMaster(args__)").unwrap().to_pattern();
        // The identity of a master the loaded package declares without any
        // coefficient (every five-loop terminal up to data v0.2.0; none from
        // v0.2.1 on), read off the loaded catalog.
        let catalog = engine.rustred_data().unwrap();
        let uncomputed_identity = |key: &IntegralKey| -> Option<String> {
            let symbol = SavedApplication::symbolic_integral(
                &fingerprint,
                key,
                vk_symbol!("RustRedMaster"),
                &mut BTreeMap::new(),
            );
            catalog
                .masters
                .masters
                .get(&symbol)
                .filter(|master| master.coefficients.is_empty())
                .map(|master| master.identity.clone())
        };
        // One evaluation with a fresh observer: (value, native processed keys).
        // A public numerical result that needs master orders the package does
        // not ship fails closed naming the master: that error is the value.
        // So is the final-substitution error of a master the package declares
        // without coefficients (`uncomputed`), which must name that master;
        // any other error fails the test. Such a master may also evaluate:
        // a declared product of lower-loop masters (T1^5 among the v0.2.0
        // terminals) is substituted through its factors.
        let evaluate = |public: bool,
                        input: &Atom,
                        uncomputed: Option<&str>|
         -> (Result<Atom, String>, Option<usize>) {
            let mut callback = |_: &rustred::solver::CandidateRoutedApplicationEnvelope<'_>| {
                Ok(rustred::solver::CandidateRoutedObserverControl::Continue)
            };
            let mut observer = CandidateRoutedApplicationObserver::new(
                rustred::solver::CandidateRoutedObservationOptions::default(),
                &mut callback,
            );
            let value = if public {
                match engine.evaluate_observed(
                    &numerical,
                    input.as_view(),
                    Some(&mut observer),
                    None,
                ) {
                    Ok(value) => Ok(value),
                    Err(VakintError::MissingMasterOrders(missing)) => Err(format!("{missing:?}")),
                    Err(error)
                        if uncomputed.is_some_and(|identity| {
                            error.to_string().contains(&format!(
                                "{identity}: declared terminal has no computed coefficients"
                            ))
                        }) =>
                    {
                        Err(error.to_string())
                    }
                    Err(error) => panic!("public evaluation of {input}: {error}"),
                }
            } else {
                Ok(engine
                    .evaluate_rustred_symbolic_observed(
                        &retain,
                        input.as_view(),
                        Some(&mut observer),
                        None,
                    )
                    .unwrap()
                    .value)
            };
            (
                value,
                observer
                    .last_ordered_progress()
                    .map(|progress| progress.processed_keys),
            )
        };
        let mut checked = 0;
        for (index, key) in terminals.iter().enumerate() {
            let (integral, numerator) = parent_input(key).unwrap();
            let (contracted, contracted_numerator, _) =
                contract(&retain, integral.as_view(), numerator.as_view())
                    .unwrap()
                    .unwrap();
            let mut forms = vec![
                ("parent", integral.clone() * &numerator),
                ("contracted", contracted.clone() * &contracted_numerator),
            ];
            let (generated, generated_numerator) =
                generator_form(&contracted, &contracted_numerator, 5, index as u64 + 1);
            forms.push(("generator", generated * generated_numerator));
            if let Some(twist) = whitney_twists(&contracted).into_iter().next() {
                forms.push(("twist", twist * &contracted_numerator));
            }
            let uncomputed = uncomputed_identity(key);
            let mut expected: [Option<Result<Atom, String>>; 2] = [None, None];
            for (name, input) in &forms {
                for public in [false, true] {
                    let _ = engine.clear_rustred_application_witness_cache();
                    let (value, processed) = evaluate(public, input, uncomputed.as_deref());
                    assert!(
                        processed.is_none_or(|processed| processed <= 2),
                        "master {:?} form {name} public={public}: {processed:?} processed keys",
                        key.powers()
                    );
                    let slot = &mut expected[usize::from(public)];
                    match slot {
                        None => {
                            if let Ok(value) = &value
                                && !public
                                && !products.contains(key)
                            {
                                let symbol = SavedApplication::symbolic_integral(
                                    &fingerprint,
                                    key,
                                    vk_symbol!("RustRedMaster"),
                                    &mut BTreeMap::new(),
                                );
                                assert!(
                                    value.contains(symbol.as_view())
                                        && value.pattern_match(&masters, None, None).count() == 1,
                                    "master {:?}: Retain value {value}",
                                    key.powers()
                                );
                            }
                            *slot = Some(value);
                        }
                        Some(expected) => assert_eq!(
                            &value,
                            expected,
                            "master {:?} form {name} public={public}",
                            key.powers()
                        ),
                    }
                }
            }
            checked += 1;
        }
        assert_eq!(checked, terminals.len());
    }
}
