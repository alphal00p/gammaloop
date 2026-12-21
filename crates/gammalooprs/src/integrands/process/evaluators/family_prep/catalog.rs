//! Validated catalog of shared numerator families and formal-argument helpers.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use color_eyre::Result;
use eyre::eyre;
use idenso::representations::{ColorAdjoint, ColorFundamental, ColorSextet};
use idenso::tensor::SymbolicTensor;
use spenso::network::parsing::{AtomStructureExt, StrictTensorFilter};
use spenso::shadowing::{ANTISYM, CYCLIC, SYM};
use spenso::structure::IndexedStructure;
use spenso::structure::representation::{LibraryRep, Lorentz, Minkowski, RepName};
use spenso::structure::slot::{IsAbstractSlot, Slot};
use symbolica::atom::representation::FunView;
use symbolica::evaluate::InliningPolicy;
use symbolica::get_symbol;
use symbolica::prelude::*;

use crate::integrands::process::ParamBuilder;
use crate::integrands::process::param_builder::NumeratorDefinition;
use crate::numerator::aind::Aind;

use super::CacheFormals;

/// Head symbol and tags identifying one registered family.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) struct FamilyKey {
    pub(super) head: Symbol,
    pub(super) tags: Vec<Atom>,
}

/// Flat catalog of the shared numerator families of one preparation.
///
/// Definitions keep their supplied positions, including repeated equal
/// definitions, so a family index addresses the same definition in every phase.
#[derive(Clone, Debug)]
pub(crate) struct FamilyCatalog {
    definitions: Vec<Arc<NumeratorDefinition>>,
    index: HashMap<FamilyKey, usize>,
    tag_counts: HashMap<Symbol, usize>,
}

/// Families referenced by the outer atoms and their distinct call arguments.
#[derive(Clone, Debug, Default)]
pub(super) struct CallSurvey {
    pub(super) referenced: HashSet<usize>,
    /// Distinct argument tuples of every family with formal arguments.
    pub(super) unique_call_args: HashMap<usize, HashSet<Vec<Atom>>>,
    /// Number of call sites of every referenced family.
    pub(super) call_sites: HashMap<usize, usize>,
}

impl FamilyCatalog {
    /// Validate the flat physical family catalog before selecting bodies.
    ///
    /// Unused Taylor coefficients need no tensor contraction, but malformed
    /// signatures and conflicting definitions must remain errors.
    pub(crate) fn new(definitions: &[Arc<NumeratorDefinition>]) -> Result<Self> {
        let mut index: HashMap<FamilyKey, usize> = HashMap::new();
        let mut tag_counts = HashMap::new();
        for (family_index, definition) in definitions.iter().enumerate() {
            let head = definition
                .lhs
                .as_fun_view()
                .ok_or_else(|| eyre!("shared numerator definition requires a function call"))?
                .get_symbol();
            if let Some(tag_count) = tag_counts.insert(head, definition.tags.len())
                && tag_count != definition.tags.len()
            {
                return Err(eyre!("inconsistent shared numerator tag count"));
            }
            let key = FamilyKey {
                head,
                tags: definition.tags.clone(),
            };
            if let Some(previous) = index.get(&key) {
                if definitions[*previous] != *definition {
                    return Err(eyre!("conflicting shared numerator definitions"));
                }
                continue;
            }
            index.insert(key, family_index);
            let formal_args = definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>();
            if definition.lhs
                != FunctionBuilder::new(head)
                    .add_args(&definition.tags)
                    .add_args(&formal_args)
                    .finish()
            {
                return Err(eyre!(
                    "shared numerator tags and formal arguments do not match its call"
                ));
            }
            if formal_args.iter().collect::<HashSet<_>>().len() != formal_args.len() {
                return Err(eyre!("shared numerator formal arguments must be distinct"));
            }
        }
        if definitions.iter().any(|definition| {
            tag_counts
                .keys()
                .any(|head| definition.rhs.expression().contains_symbol(*head))
        }) {
            return Err(eyre!("nested shared numerator families are unsupported"));
        }
        Ok(Self {
            definitions: definitions.to_vec(),
            index,
            tag_counts,
        })
    }

    /// Definitions in family-index order.
    pub(crate) fn definitions(&self) -> &[Arc<NumeratorDefinition>] {
        &self.definitions
    }

    /// Tag count of a registered family head.
    pub(super) fn tag_count(&self, head: Symbol) -> Option<usize> {
        self.tag_counts.get(&head).copied()
    }

    /// Whether `head` is a registered family head.
    pub(super) fn is_family_head(&self, head: Symbol) -> bool {
        self.tag_counts.contains_key(&head)
    }

    /// Registered family heads, in unspecified order.
    pub(super) fn heads(&self) -> impl Iterator<Item = Symbol> + '_ {
        self.tag_counts.keys().copied()
    }

    /// Family of a call with a registered head and known tags, at any arity.
    pub(super) fn lookup(&self, call: FunView<'_>) -> Option<usize> {
        let head = call.get_symbol();
        let tag_count = self.tag_count(head)?;
        let tags = call
            .iter()
            .take(tag_count)
            .map(|arg| arg.to_owned())
            .collect();
        self.index.get(&FamilyKey { head, tags }).copied()
    }

    /// Family of a call with known tags and the family's complete signature.
    pub(super) fn resolve(&self, call: FunView<'_>) -> Option<usize> {
        let family = self.lookup(call)?;
        let tag_count = self.tag_counts[&call.get_symbol()];
        (call.get_nargs() == tag_count + self.definitions[family].args.len()).then_some(family)
    }

    /// Arguments following the tags of a call with a registered head.
    pub(super) fn call_args(&self, call: FunView<'_>) -> Vec<Atom> {
        let tag_count = self
            .tag_count(call.get_symbol())
            .expect("family calls have a registered head");
        call.iter()
            .skip(tag_count)
            .map(|arg| arg.to_owned())
            .collect()
    }

    /// Register a new family and return its index.
    pub(super) fn register(
        &mut self,
        key: FamilyKey,
        definition: Arc<NumeratorDefinition>,
    ) -> usize {
        let family = self.definitions.len();
        self.tag_counts.insert(key.head, key.tags.len());
        self.index.insert(key, family);
        self.definitions.push(definition);
        family
    }

    /// Formal arguments of a family as atoms.
    pub(super) fn formal_args(&self, family: usize) -> Vec<Atom> {
        self.definitions[family]
            .args
            .iter()
            .cloned()
            .map(Atom::from)
            .collect()
    }

    /// Whether a family body may be rewritten at its call sites: no parameter
    /// alias captures a formal, and no tensor slot depends on a formal.
    pub(super) fn is_rewritable(&self, family: usize, param_builder: &ParamBuilder) -> bool {
        let definition = &self.definitions[family];
        let formal_args = self.formal_args(family);
        let captured = formal_args.iter().any(|formal| {
            param_builder
                .reps
                .iter()
                .any(|entry| entry.rhs.contains(formal))
        });
        let mut parameterized_slot =
            definition
                .rhs
                .structure()
                .logical_slots()
                .iter()
                .any(|slot| {
                    let slot_atom = slot.to_atom();
                    formal_args.iter().any(|formal| slot_atom.contains(formal))
                });
        if !parameterized_slot {
            definition.rhs.expression().visitor(&mut |part| {
                if Slot::<LibraryRep, Aind>::try_from(part).is_ok() {
                    parameterized_slot |= formal_args.iter().any(|formal| part.contains(formal));
                }
                !parameterized_slot
            });
        }
        !captured && !parameterized_slot
    }

    /// Families with an open tensor interface that `atoms` call directly.
    pub(super) fn called_open_families(&self, atoms: &[Atom]) -> HashSet<usize> {
        let mut called = HashSet::new();
        for atom in atoms {
            atom.as_view().visitor(&mut |view| {
                if let AtomView::Fun(call) = view
                    && let Some(family) = self.lookup(call)
                    && !self.definitions[family].rhs.is_scalar()
                {
                    called.insert(family);
                }
                true
            });
        }
        called
    }

    /// Survey the family calls of the outer atoms.
    ///
    /// Every call with a registered head must name a known family with its
    /// complete signature. Family definitions are flat, so calls hidden inside
    /// existing parameter functions cannot be lowered through the outer tensor
    /// interface.
    pub(super) fn survey(
        &self,
        atoms: &[Atom],
        param_builder: &ParamBuilder,
    ) -> Result<CallSurvey> {
        let mut survey = CallSurvey::default();
        let mut reference_error = None;
        for atom in atoms {
            atom.as_view().visitor(&mut |view| {
                let AtomView::Fun(call) = view else {
                    return true;
                };
                let Some(tag_count) = self.tag_count(call.get_symbol()) else {
                    return true;
                };
                let Some(index) = self.lookup(call) else {
                    reference_error = Some("unknown shared numerator family tags");
                    return false;
                };
                if call.get_nargs() != tag_count + self.definitions[index].args.len() {
                    reference_error = Some("invalid shared numerator family argument count");
                    return false;
                }
                survey.referenced.insert(index);
                *survey.call_sites.entry(index).or_default() += 1;
                if !self.definitions[index].args.is_empty() {
                    survey
                        .unique_call_args
                        .entry(index)
                        .or_default()
                        .insert(self.call_args(call));
                }
                true
            });
        }
        if let Some(error) = reference_error {
            return Err(eyre!(error));
        }
        if param_builder
            .reps
            .iter()
            .any(|entry| self.heads().any(|head| entry.rhs.contains_symbol(head)))
        {
            return Err(eyre!(
                "shared numerator calls inside parameter functions are unsupported"
            ));
        }
        Ok(survey)
    }
}

/// Positions of formal arguments, looked up by their exact atom bytes.
#[derive(Clone, Debug, Default)]
pub(super) struct FormalBinding {
    positions: HashMap<Atom, usize>,
    /// Largest formal encoding; longer views are never formals.
    max_bytes: usize,
}

impl FormalBinding {
    pub(super) fn new(formals: &[Atom]) -> Self {
        let positions = formals
            .iter()
            .cloned()
            .enumerate()
            .map(|(index, atom)| (atom, index))
            .collect::<HashMap<_, _>>();
        let max_bytes = positions
            .keys()
            .map(|formal| formal.as_view().get_data().len())
            .max()
            .unwrap_or(0);
        Self {
            positions,
            max_bytes,
        }
    }

    pub(super) fn is_empty(&self) -> bool {
        self.positions.is_empty()
    }

    /// Formal position of `view`, if it is exactly a formal.
    pub(super) fn position(&self, view: AtomView<'_>) -> Option<usize> {
        if view.get_data().len() <= self.max_bytes {
            self.positions.get(view.get_data()).copied()
        } else {
            None
        }
    }

    /// Replace every formal by its positional cache variable.
    pub(super) fn normalize(&self, atom: &Atom, cache_vars: &[Symbol]) -> Atom {
        if self.is_empty() {
            return atom.clone();
        }
        atom.replace_map(|view, _, out| {
            if let Some(position) = self.position(view) {
                **out = Atom::var(cache_vars[position]);
            }
        })
    }

    /// Bind every formal of `template` to its call argument simultaneously,
    /// so inserted arguments are never visited or substituted a second time.
    pub(super) fn bind(&self, template: &Atom, arguments: &[AtomView<'_>]) -> Atom {
        template.replace_map(|part, _, output| {
            if let Some(position) = self.position(part) {
                output.set_from_view(&arguments[position]);
            }
        })
    }
}

/// Fresh private contraction indices that collide with no existing symbol.
#[derive(Clone, Debug)]
pub(super) struct PrivateIndexAllocator {
    prefix: String,
    next: usize,
}

impl PrivateIndexAllocator {
    pub(super) fn new(prefix: &str) -> Self {
        Self {
            prefix: prefix.to_owned(),
            next: 0,
        }
    }

    /// Rename the indices of `expr` outside `interface` to fresh indices.
    pub(super) fn freshen(&mut self, expr: &Atom, interface: &[Atom]) -> Atom {
        let mut private_indices = HashMap::new();
        map_private_indices(expr, interface, |slot| {
            private_indices
                .entry(slot.aind())
                .or_insert_with(|| {
                    loop {
                        let name = format!("{}_index_{}", self.prefix, self.next);
                        self.next += 1;
                        if get_symbol!(name.as_str()).is_none() {
                            break Atom::var(symbol!(&name));
                        }
                    }
                })
                .clone()
        })
    }
}

/// Replace the index of every tensor slot of `expr` outside `interface` by
/// `index(slot)`. Scalar function payloads stay opaque to the tensor interface.
fn map_private_indices(
    expr: &Atom,
    interface: &[Atom],
    mut index: impl FnMut(&Slot<LibraryRep, Aind>) -> Atom,
) -> Atom {
    expr.replace_map(|part, _, output| {
        if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
            if !interface.contains(&part.to_owned()) {
                **output = slot.rep().to_symbolic([index(&slot)]);
            } else {
                output.set_from_view(&part);
            }
        } else if let AtomView::Fun(function) = part
            && !part.is_tensorial(StrictTensorFilter::Tagged)
            && ![*SYM, *ANTISYM, *CYCLIC].contains(&function.get_symbol())
        {
            output.set_from_view(&part);
        }
    })
}

/// Dense component count of the open interface of `tensor`, if finite.
pub(super) fn open_interface_component_count(
    tensor: &SymbolicTensor<IndexedStructure>,
) -> Option<usize> {
    tensor
        .structure()
        .logical_slots()
        .into_iter()
        .try_fold(1usize, |product, slot| {
            usize::try_from(slot.dim())
                .ok()
                .and_then(|dim| product.checked_mul(dim))
        })
}

pub(super) fn is_color_rep(rep: LibraryRep) -> bool {
    let base = rep.base();
    base == LibraryRep::from(ColorFundamental {})
        || base == LibraryRep::from(ColorAdjoint {})
        || base == LibraryRep::from(ColorSextet {})
}

pub(super) fn is_lorentz_rep(rep: LibraryRep) -> bool {
    let base = rep.base();
    base == LibraryRep::from(Minkowski {}) || base == LibraryRep::from(Lorentz {})
}

/// Structural fingerprint of an expression with every formal argument and
/// private tensor index erased without running algebraic simplification.
///
/// Unlike symbolic substitution to a single placeholder variable, this preserves
/// difference factors such as `s - t` and antisymmetric private-index factors
/// instead of simplifying them to zero.
#[derive(PartialEq, Eq, Hash, PartialOrd, Ord)]
enum ErasedFactorFingerprint {
    Formal,
    PrivateIndex(Atom),
    Atom(Atom),
    Pow(Box<Self>, Box<Self>),
    Fun(u32, Vec<Self>),
    Add(Vec<Self>),
    Mul(Vec<Self>),
}

fn fingerprint_erased(
    view: AtomView<'_>,
    formal_vars: &HashSet<Symbol>,
    interface: &[Atom],
    in_scalar_fn: bool,
) -> ErasedFactorFingerprint {
    if !in_scalar_fn && let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(view) {
        return if interface.contains(&view.to_owned()) {
            ErasedFactorFingerprint::Atom(view.to_owned())
        } else {
            ErasedFactorFingerprint::PrivateIndex(slot.rep().to_symbolic([Atom::num(0)]))
        };
    }
    match view {
        AtomView::Var(var) if formal_vars.contains(&var.get_symbol()) => {
            ErasedFactorFingerprint::Formal
        }
        AtomView::Add(sum) => {
            let mut items = sum
                .iter()
                .map(|term| fingerprint_erased(term, formal_vars, interface, in_scalar_fn))
                .collect::<Vec<_>>();
            items.sort();
            ErasedFactorFingerprint::Add(items)
        }
        AtomView::Mul(product) => {
            let mut items = product
                .iter()
                .map(|factor| fingerprint_erased(factor, formal_vars, interface, in_scalar_fn))
                .collect::<Vec<_>>();
            items.sort();
            ErasedFactorFingerprint::Mul(items)
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            ErasedFactorFingerprint::Pow(
                Box::new(fingerprint_erased(
                    base,
                    formal_vars,
                    interface,
                    in_scalar_fn,
                )),
                Box::new(fingerprint_erased(
                    exponent,
                    formal_vars,
                    interface,
                    in_scalar_fn,
                )),
            )
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            let child_in_scalar_fn = in_scalar_fn
                || (!view.is_tensorial(StrictTensorFilter::Tagged)
                    && ![*SYM, *ANTISYM, *CYCLIC].contains(&symbol));
            let mut args = function
                .iter()
                .map(|arg| fingerprint_erased(arg, formal_vars, interface, child_in_scalar_fn))
                .collect::<Vec<_>>();
            if symbol.is_symmetric() || symbol.is_antisymmetric() {
                args.sort();
            }
            ErasedFactorFingerprint::Fun(symbol.get_id(), args)
        }
        _ => ErasedFactorFingerprint::Atom(view.to_owned()),
    }
}

#[derive(PartialEq, Eq, Hash)]
enum SharedFactorKey {
    /// Body with distinct positional formals and sequentially renamed private
    /// indices after stripping pure-scalar formal-free prefactors.
    PositionalCore(Atom),
    /// Non-bare formal-dependent top-level factor (or power base) fingerprinted
    /// structurally with formals and private indices erased without algebraic
    /// simplification.
    ErasedFactor(ErasedFactorFingerprint),
}

/// Shadow-reuse metadata for one referenced family.
pub(crate) struct FamilyShadowInfo<'a, K> {
    /// Exact canonical shadow key (`None` if the family cannot share a shadow,
    /// for example because it captures an outer parameter alias).
    pub(crate) canonical_key: Option<K>,
    /// Effective inlining policy of the lowered family.
    pub(crate) inlining: InliningPolicy,
    /// Distinct formal-argument tuples at which this family is called.
    pub(crate) unique_call_args: Option<&'a HashSet<Vec<Atom>>>,
}

#[derive(PartialEq, Eq)]
struct StructuralShadowIdentity {
    body: Atom,
    arity: usize,
    inlining: InliningPolicy,
    interface: Vec<Atom>,
}

fn members_may_diverge<K: Eq>(
    a: usize,
    b: usize,
    identities: &HashMap<usize, StructuralShadowIdentity>,
    shadow_infos: &HashMap<usize, FamilyShadowInfo<'_, K>>,
) -> bool {
    let info_a = &shadow_infos[&a];
    let info_b = &shadow_infos[&b];
    if let (Some(key_a), Some(key_b)) = (&info_a.canonical_key, &info_b.canonical_key)
        && key_a == key_b
    {
        return false;
    }
    if identities[&a] != identities[&b] {
        return true;
    }
    if info_a.canonical_key.is_none() || info_b.canonical_key.is_none() {
        return true;
    }
    match (info_a.unique_call_args, info_b.unique_call_args) {
        (Some(calls_a), Some(calls_b)) => !calls_a.is_disjoint(calls_b),
        _ => true,
    }
}

/// Referenced families that share a formal-dependent factor or positional
/// non-prefactor core with a referenced family whose lowered representation may
/// diverge at a shared evaluation point, such as an integrand and its local
/// counterterms, or families differing only by a coupling power.
///
/// Such families cancel against each other through their common factored sums,
/// for example the Minkowski products outside a UV subgraph, and this
/// cancellation may be exact. Monomial-basis slices multiply these sums out
/// separately per family, so the cancellation is lost to rounding; these
/// families keep their joint-component lowering.
///
/// Two families in the same group do not trigger protection when:
/// - both produce equal `Some(canonical_key)` (they reuse one lowered shadow),
///   or
/// - they have identical `(body, arity, effective inlining, interface)`, both
///   have `Some(canonical_key)` (differing only in inferred call-argument
///   domains), and their observed call-argument sets are disjoint.
///
/// Two complementary keys are indexed for each family:
/// - `PositionalCore`: the body with distinct positional formals and
///   sequentially renamed private indices (never colliding distinct formals or
///   private indices), after stripping function-free formal-free scalar
///   prefactors.
/// - `ErasedFactor`: top-level multiplicative factors (or power bases) that
///   depend on a formal argument beyond being a bare formal, fingerprinted
///   structurally without algebraic simplification so reordered difference
///   factors like `s - t` and antisymmetric private-index tensors cannot
///   annihilate.
///
/// `cache_formals` must cover every referenced formal position. Overmatching
/// only disables an optimization.
pub(crate) fn shared_factor_families<'a, K: Eq>(
    definitions: &[Arc<NumeratorDefinition>],
    referenced: &HashSet<usize>,
    cache_formals: &CacheFormals,
    shadow_info: impl Fn(usize) -> FamilyShadowInfo<'a, K>,
) -> HashSet<usize> {
    let mut private_index_pool = Vec::<Atom>::new();
    let mut identities = HashMap::<usize, StructuralShadowIdentity>::new();
    let mut shadow_infos = HashMap::<usize, FamilyShadowInfo<'a, K>>::new();
    let mut families_by_key = HashMap::<SharedFactorKey, Vec<usize>>::new();
    for &family_index in referenced {
        let definition = &definitions[family_index];
        let formal_count = definition.args.len();
        let formal_vars = cache_formals.vars(formal_count);
        let formal_var_set = formal_vars.iter().copied().collect::<HashSet<_>>();
        let formals = FormalBinding::new(
            &definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>(),
        );
        let expression = definition.rhs.expression();
        let body = formals.normalize(expression, formal_vars);
        let interface = definition
            .rhs
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| slot.to_atom())
            .collect::<Vec<_>>();
        let mut seen_private = HashMap::new();
        let canonical_private = map_private_indices(&body, &interface, |slot| {
            let next_slot = seen_private.len();
            let position = *seen_private.entry(slot.aind()).or_insert(next_slot);
            if position == private_index_pool.len() {
                private_index_pool.push(Atom::var(symbol!(&format!(
                    "gammalooprs::numerator_shared_factor_private_{position}"
                ))));
            }
            private_index_pool[position].clone()
        });
        let is_prefactor = |factor: AtomView<'_>| {
            let mut prefactor = true;
            factor.visitor(&mut |part| {
                prefactor &= match part {
                    AtomView::Fun(_) => false,
                    AtomView::Var(var) => !formal_var_set.contains(&var.get_symbol()),
                    _ => true,
                };
                prefactor
            });
            prefactor
        };
        let positional_core = match canonical_private.as_view() {
            AtomView::Mul(product) => {
                Atom::product(product.iter().filter(|factor| !is_prefactor(*factor)))
            }
            _ => canonical_private,
        };
        families_by_key
            .entry(SharedFactorKey::PositionalCore(positional_core))
            .or_default()
            .push(family_index);

        let factors = match body.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            factor => vec![factor],
        };
        for factor in factors {
            let base = match factor {
                AtomView::Pow(power) => power.get_base_exp().0,
                _ => factor,
            };
            let is_bare_formal =
                matches!(base, AtomView::Var(var) if formal_var_set.contains(&var.get_symbol()));
            let depends_on_formal = formal_var_set
                .iter()
                .any(|&formal| base.contains_symbol(formal));
            if !is_bare_formal && depends_on_formal {
                let fingerprint = fingerprint_erased(base, &formal_var_set, &interface, false);
                families_by_key
                    .entry(SharedFactorKey::ErasedFactor(fingerprint))
                    .or_default()
                    .push(family_index);
            }
        }
        let info = shadow_info(family_index);
        identities.insert(
            family_index,
            StructuralShadowIdentity {
                body,
                arity: formal_count,
                inlining: info.inlining,
                interface,
            },
        );
        shadow_infos.insert(family_index, info);
    }
    families_by_key
        .into_values()
        .filter(|members| {
            members.iter().enumerate().any(|(i, &a)| {
                members[i + 1..]
                    .iter()
                    .any(|&b| members_may_diverge(a, b, &identities, &shadow_infos))
            })
        })
        .flatten()
        .collect()
}
