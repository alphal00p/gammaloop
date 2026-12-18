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
    /// Scalar function payloads stay opaque to the tensor interface.
    pub(super) fn freshen(&mut self, expr: &Atom, interface: &[Atom]) -> Atom {
        let mut private_indices = HashMap::new();
        expr.replace_map(|part, _, output| {
            if let Ok(slot) = Slot::<LibraryRep, Aind>::try_from(part) {
                if !interface.contains(&part.to_owned()) {
                    let fresh = private_indices.entry(slot.aind()).or_insert_with(|| {
                        loop {
                            let name = format!("{}_index_{}", self.prefix, self.next);
                            self.next += 1;
                            if get_symbol!(name.as_str()).is_none() {
                                break Atom::var(symbol!(&name));
                            }
                        }
                    });
                    **output = slot.rep().to_symbolic([fresh.clone()]);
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

/// Referenced families whose bodies differ from another referenced family's body
/// only by a scalar prefactor, such as an integrand and its counterterm with
/// different coupling powers.
///
/// Their contributions may cancel exactly between the families. Monomial-basis
/// slices are separate per family and lose such cancellations to rounding, so
/// these families keep their joint-component lowering. `cache_formals` must
/// cover every referenced formal position.
///
/// Matching is structural after renaming formal arguments: prefactors are
/// function-free multiplicative factors, and private tensor indices are compared
/// by name. Pairs differing by scalar function prefactors or renamed private
/// indices are not grouped; overmatching only disables an optimization.
pub(crate) fn scalar_proportional_families(
    definitions: &[Arc<NumeratorDefinition>],
    referenced: &HashSet<usize>,
    cache_formals: &CacheFormals,
) -> HashSet<usize> {
    let mut bodies_by_cofactor = HashMap::<Atom, Vec<(usize, Atom)>>::new();
    for &family_index in referenced {
        let definition = &definitions[family_index];
        let formals = definition
            .args
            .iter()
            .cloned()
            .map(Atom::from)
            .collect::<Vec<_>>();
        let formal_vars = cache_formals.vars(formals.len());
        let formal_var_set = formal_vars.iter().copied().collect::<HashSet<_>>();
        let body = definition.rhs.expression().replace_map(|view, _, out| {
            if let Some(position) = formals.iter().position(|formal| formal.as_view() == view) {
                **out = Atom::var(formal_vars[position]);
            }
        });
        // Prefactor factors contain no formal argument and no function.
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
        let cofactor = match body.as_view() {
            AtomView::Mul(product) => {
                Atom::product(product.iter().filter(|factor| !is_prefactor(*factor)))
            }
            _ => body.clone(),
        };
        bodies_by_cofactor
            .entry(cofactor)
            .or_default()
            .push((family_index, body));
    }
    bodies_by_cofactor
        .into_values()
        .filter(|members| members.iter().any(|(_, body)| *body != members[0].1))
        .flat_map(|members| members.into_iter().map(|(family_index, _)| family_index))
        .collect()
}
