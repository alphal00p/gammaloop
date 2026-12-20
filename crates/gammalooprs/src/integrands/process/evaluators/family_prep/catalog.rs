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

/// Referenced families that share a formal-dependent factor with a referenced
/// family of a different body, such as an integrand and its local
/// counterterms, or families differing only by a coupling power.
///
/// Such families cancel against each other through their common factored sums,
/// for example the Minkowski products outside a UV subgraph, and this
/// cancellation may be exact. Monomial-basis slices multiply these sums out
/// separately per family, so the cancellation is lost to rounding; these
/// families keep their joint-component lowering. Families with equal bodies
/// share their lowered shadow and stay eligible. `cache_formals` must cover
/// every referenced formal position.
///
/// Factors are the top-level multiplicative factors, or the bases of their
/// powers, that depend on a formal argument beyond being a bare formal. They
/// are compared after replacing every formal argument by one placeholder and
/// every private tensor index by another, so argument order and the private
/// index names of combined families do not hide a shared factor. Overmatching
/// only disables an optimization.
pub(crate) fn shared_factor_families(
    definitions: &[Arc<NumeratorDefinition>],
    referenced: &HashSet<usize>,
    cache_formals: &CacheFormals,
) -> HashSet<usize> {
    let formal_placeholder = symbol!("gammalooprs::numerator_shared_factor_formal");
    let index_placeholder = Atom::var(symbol!("gammalooprs::numerator_shared_factor_index"));
    let mut bodies = HashMap::new();
    let mut families_by_factor = HashMap::<Atom, Vec<usize>>::new();
    for &family_index in referenced {
        let definition = &definitions[family_index];
        let formal_count = definition.args.len();
        let formals = FormalBinding::new(
            &definition
                .args
                .iter()
                .cloned()
                .map(Atom::from)
                .collect::<Vec<_>>(),
        );
        let expression = definition.rhs.expression();
        bodies.insert(
            family_index,
            formals.normalize(expression, cache_formals.vars(formal_count)),
        );
        let interface = definition
            .rhs
            .structure()
            .logical_slots()
            .into_iter()
            .map(|slot| slot.to_atom())
            .collect::<Vec<_>>();
        let erased = formals.normalize(
            &map_private_indices(expression, &interface, |_| index_placeholder.clone()),
            &vec![formal_placeholder; formal_count],
        );
        let factors = match erased.as_view() {
            AtomView::Mul(product) => product.iter().collect::<Vec<_>>(),
            body => vec![body],
        };
        for factor in factors {
            let base = match factor {
                AtomView::Pow(power) => power.get_base_exp().0,
                _ => factor,
            };
            let is_bare_formal =
                matches!(base, AtomView::Var(var) if var.get_symbol() == formal_placeholder);
            if !is_bare_formal && base.contains_symbol(formal_placeholder) {
                families_by_factor
                    .entry(base.to_owned())
                    .or_default()
                    .push(family_index);
            }
        }
    }
    families_by_factor
        .into_values()
        .filter(|members| {
            members
                .iter()
                .any(|member| bodies[member] != bodies[&members[0]])
        })
        .flatten()
        .collect()
}
