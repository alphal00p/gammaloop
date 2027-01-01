//! Expand selected compact loop momenta at their actual contraction scopes.

use super::{BmhvError, BmhvSpaces, LorentzSpace};
use crate::dirac::AGS;
use crate::epsilon::EPSILON_SYMBOL;
use crate::tensor::SymbolicTensor;
use crate::tensor::composition::{self, SeparatedDummies};
use crate::tensor::inference::InterfaceInference;
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::slot::ParseableAind;
use std::cell::RefCell;
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

#[derive(Clone, Copy)]
pub(super) enum LinearPort {
    Lorentz,
    Matrix,
}

impl LinearPort {
    fn at(head: Symbol, position: usize) -> Option<Self> {
        if head == *EPSILON_SYMBOL
            || [ETS.proj, ETS.metric, SPENSO_TAG.dot].contains(&head)
            || (position == 2 && [AGS.gamma, AGS.gammaconj, AGS.gammaadj].contains(&head))
        {
            Some(Self::Lorentz)
        } else if (head == SPENSO_TAG.chain && position >= 2)
            || (head == SPENSO_TAG.trace && position >= 1)
            || shadowing::is_factor_container(head)
        {
            Some(Self::Matrix)
        } else {
            None
        }
    }

    /// Whether `head` is linear in its `argument` at `position`: a port
    /// [`Self::at`], the index or the compact vector of a tensor, or a bracket.
    /// No other argument is known to be linear, such as the label of a tensor.
    pub(super) fn holds(
        spaces: &BmhvSpaces,
        head: Symbol,
        position: usize,
        argument: AtomView<'_>,
    ) -> bool {
        let port = spaces.slot_parts(argument).is_some()
            || spaces.compact_space(argument).is_some()
            || spaces.compact_vector_space(argument).is_some();
        Self::at(head, position).is_some()
            || head == SPENSO_TAG.bracket
            || port && InterfaceInference::structural_port_position(head, position)
    }
}

pub(super) struct MomentumEmbedding<'a> {
    spaces: &'a BmhvSpaces,
    vectors: Vec<Atom>,
    full_rep: Atom,
    dummies: ParseState<AbstractIndex>,
    /// The fresh dummies with which a raised rewritten base keeps the pairs of
    /// its copies apart, transported onto the published result.
    separated: RefCell<SeparatedDummies<'a>>,
}

impl<'a> MomentumEmbedding<'a> {
    pub(super) fn new(
        spaces: &'a BmhvSpaces,
        vectors: impl IntoIterator<Item = Atom>,
        tensor: &'a SymbolicTensor<PartialStructure>,
    ) -> Self {
        Self {
            spaces,
            vectors: vectors.into_iter().collect(),
            full_rep: spaces.full_rep().to_symbolic([]),
            dummies: SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]),
            separated: RefCell::new(SeparatedDummies::of(tensor)),
        }
    }

    /// The record of the fresh dummies which [`Self::rewrite`] allocated.
    pub(super) fn into_separated(self) -> SeparatedDummies<'a> {
        self.separated.into_inner()
    }

    fn selected(&self, node: AtomView<'_>) -> bool {
        let AtomView::Fun(f) = node else { return false };
        if !f.get_symbol().has_tag(&SPENSO_TAG.rank1) || f.get_nargs() == 0 {
            return false;
        }
        self.vectors.iter().any(|vector| {
            let AtomView::Fun(v) = vector.as_view() else {
                return false;
            };
            // A component of a hatted coordinate vector counts from the fifth
            // coordinate, so it is not an occurrence of the full vector.
            if f.get_symbol() == ETS.delta
                && f.iter().last().is_some_and(|port| {
                    self.spaces.representation_space(port) == Some(Some(LorentzSpace::Hat))
                })
            {
                return false;
            }
            f.get_symbol() == v.get_symbol()
                && f.get_nargs() == v.get_nargs()
                && v.iter().last() == Some(self.full_rep.as_view())
                && f.iter()
                    .zip(v.iter())
                    .take(f.get_nargs() - 1)
                    .all(|(a, b)| a == b)
        })
    }

    fn contains_selected(&self, node: AtomView<'_>) -> bool {
        let mut found = false;
        node.visitor(&mut |part| {
            found |= self.selected(part);
            !found
        });
        found
    }

    fn component(&self, vector: AtomView<'_>, space: LorentzSpace, index: Atom) -> Atom {
        let slot = self.spaces.slot(space, index);
        if space == LorentzSpace::Full || !self.selected(vector) {
            return BmhvSpaces::vector_on(vector, slot.clone())
                .unwrap_or_else(|| ETS.proj_literal(slot, vector));
        }
        let full = self
            .spaces
            .slot(LorentzSpace::Full, self.dummies.fresh_index().to_atom());
        BmhvSpaces::embedding(full.clone(), slot) * BmhvSpaces::with_last_argument(vector, full)
    }

    /// Each invocation starts a fresh multiplication scope, including each
    /// argument of an opaque function and each summand.
    pub(super) fn rewrite(&self, node: AtomView<'_>) -> Result<Atom, BmhvError> {
        if !self.contains_selected(node) {
            return Ok(node.to_owned());
        }
        let mut coefficient = Atom::one();
        let value = self.in_product(node, &mut coefficient)?;
        Ok(coefficient * value)
    }

    fn in_product(&self, node: AtomView<'_>, coefficient: &mut Atom) -> Result<Atom, BmhvError> {
        match node {
            AtomView::Add(sum) => sum
                .iter()
                .try_fold(Atom::Zero, |sum, term| Ok(sum + self.rewrite(term)?)),
            AtomView::Mul(product) => product.iter().try_fold(Atom::one(), |acc, factor| {
                Ok(acc * self.in_product(factor, coefficient)?)
            }),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let rewritten = self.rewrite(base)?;
                let exponent = self.rewrite(exponent)?;
                if rewritten.as_view() != base {
                    Ok(composition::rewritten_power(
                        base,
                        rewritten,
                        exponent.as_view(),
                        &mut self.separated.borrow_mut(),
                        &mut || self.dummies.fresh_index(),
                    )?)
                } else {
                    Ok(rewritten.pow(exponent))
                }
            }
            AtomView::Fun(f) => self.function(node, f, coefficient),
            _ => Ok(node.to_owned()),
        }
    }

    fn function(
        &self,
        node: AtomView<'_>,
        f: FunView<'_>,
        coefficient: &mut Atom,
    ) -> Result<Atom, BmhvError> {
        let head = f.get_symbol();
        if self.selected(node) {
            let last = f
                .iter()
                .last()
                .expect("selected vectors have a final argument");
            if let Some((Some(space @ (LorentzSpace::Bar | LorentzSpace::Hat)), index)) =
                self.spaces.slot_parts(last)
            {
                return Ok(self.component(node, space, index.to_owned()));
            }
            if matches!(
                self.spaces.vector_space(node),
                Some(LorentzSpace::Bar | LorentzSpace::Hat)
            ) {
                return Err(BmhvError::UnsupportedVectorPosition(
                    node.to_canonical_string(),
                ));
            }
            return Ok(node.to_owned());
        }
        let metric = head == ETS.metric || head == SPENSO_TAG.dot;
        if metric && let Some(product) = self.scalar_product(node, f)? {
            return Ok(product);
        }
        // Split a linear combination through its entire matrix word first.
        // Moving a summed slash through just the inner gamma or cyclic wrapper
        // would leave the loop-momentum components trapped inside the trace.
        if let Some(terms) = self.linear_terms(f)? {
            return terms
                .into_iter()
                .try_fold(Atom::Zero, |sum, (weight, term)| {
                    Ok(sum + self.rewrite(weight.as_view())? * self.rewrite(term.as_view())?)
                });
        }
        let mut builder = FunctionBuilder::new(head);
        for (position, argument) in f.iter().enumerate() {
            let port = LinearPort::at(head, position);
            let value = if matches!(port, Some(LinearPort::Lorentz))
                && self.selected(argument)
                && let Some(space) = self.spaces.vector_space(argument)
            {
                let index = self.dummies.fresh_index().to_atom();
                *coefficient *= self.component(argument, space, index.clone());
                self.spaces.slot(space, index)
            } else if matches!(port, Some(LinearPort::Matrix)) {
                self.in_product(argument, coefficient)?
            } else {
                self.rewrite(argument)?
            };
            builder = builder.add_arg(value);
        }
        Ok(builder.finish())
    }

    /// Find the first weighted or additive operand that selects a momentum,
    /// following only multilinear matrix/slot positions. Rebuild the outer
    /// word for each choice. Other arguments, especially scalar functions and
    /// scalar sums multiplying a vector, retain their original scope.
    fn linear_terms(&self, f: FunView<'_>) -> Result<Option<Vec<(Atom, Atom)>>, BmhvError> {
        let head = f.get_symbol();
        let project_pair = [SPENSO_TAG.dot, ETS.metric].contains(&head)
            && f.iter().any(|arg| self.carries_selected(arg));
        for (position, arg) in f.iter().enumerate() {
            let Some(port) = LinearPort::at(head, position) else {
                continue;
            };
            // A dot needs both complete operands in the same subspace.
            // Distribute a sum or weight in the partner even if only the
            // other operand contains a selected vector.
            if !(self.carries_selected(arg) || (project_pair && self.is_carrier(arg, port))) {
                continue;
            }
            let terms = match arg {
                AtomView::Add(sum) => sum
                    .iter()
                    .map(|term| (Atom::one(), term.to_owned()))
                    .collect(),
                AtomView::Mul(product) => {
                    // Identify the vector/matrix carrier even when its shape
                    // is itself a sum, as in s*(p+k) or s*(slash(p)+slash(k)).
                    let carrier = product.iter().find(|part| self.is_carrier(*part, port));
                    let Some(carrier) = carrier else { continue };
                    let weight = product
                        .iter()
                        .filter(|part| *part != carrier)
                        .fold(Atom::one(), |acc, factor| acc * factor);
                    let weight = SymbolicTensor::infer(weight)?;
                    if !weight.is_scalar() {
                        return Err(BmhvError::UnsupportedVectorPosition(
                            arg.to_canonical_string(),
                        ));
                    }
                    vec![(weight.into_expression(), carrier.to_owned())]
                }
                AtomView::Fun(child) if matches!(port, LinearPort::Matrix) => {
                    let Some(terms) = self.linear_terms(child)? else {
                        continue;
                    };
                    terms
                }
                _ => continue,
            };
            return Ok(Some(
                terms
                    .into_iter()
                    .map(|(weight, operand)| {
                        let word = FunctionBuilder::new(head)
                            .add_args(f.iter().enumerate().map(|(i, other)| {
                                if i == position {
                                    operand.as_view()
                                } else {
                                    other
                                }
                            }))
                            .finish();
                        (weight, word)
                    })
                    .collect(),
            ));
        }
        Ok(None)
    }

    /// The matrix carrying a word's local spin endpoints can be multiplied
    /// by a Lorentz scalar that contains the selected momentum. Decide which
    /// factor carries the port independently of the momentum selection.
    fn is_carrier(&self, node: AtomView<'_>, port: LinearPort) -> bool {
        match node {
            AtomView::Add(sum) => sum.iter().any(|term| self.is_carrier(term, port)),
            AtomView::Mul(product) => product.iter().any(|factor| self.is_carrier(factor, port)),
            AtomView::Fun(f) => match port {
                LinearPort::Lorentz => self.spaces.compact_vector_space(node).is_some(),
                LinearPort::Matrix => {
                    if shadowing::is_factor_container(f.get_symbol()) {
                        return f.iter().any(|factor| self.is_carrier(factor, port));
                    }
                    let endpoint = |symbol| {
                        f.iter().any(
                            |arg| matches!(arg, AtomView::Var(var) if var.get_symbol() == symbol),
                        )
                    };
                    endpoint(SPENSO_TAG.chain_in) && endpoint(SPENSO_TAG.chain_out)
                }
            },
            _ => false,
        }
    }

    /// Follow actual multilinear ports in a weight as well as in its carrier.
    /// Opaque scalar functions keep their own contraction scope.
    fn carries_selected(&self, node: AtomView<'_>) -> bool {
        match node {
            AtomView::Add(sum) => sum.iter().any(|part| self.carries_selected(part)),
            AtomView::Mul(product) => product.iter().any(|part| self.carries_selected(part)),
            AtomView::Pow(power) => self.carries_selected(power.get_base()),
            AtomView::Fun(_) if self.selected(node) => true,
            AtomView::Fun(function) => function.iter().enumerate().any(|(position, argument)| {
                LinearPort::at(function.get_symbol(), position).is_some()
                    && self.carries_selected(argument)
            }),
            _ => false,
        }
    }

    fn scalar_product(
        &self,
        node: AtomView<'_>,
        f: FunView<'_>,
    ) -> Result<Option<Atom>, BmhvError> {
        let mut args = f.iter();
        let (Some(left), Some(right), None) = (args.next(), args.next(), args.next()) else {
            return Ok(None);
        };
        if !self.selected(left) && !self.selected(right) {
            return Ok(None);
        }
        let left_space = self.spaces.compact_vector_space(left);
        let right_space = self.spaces.compact_vector_space(right);
        let unknown_dimension = |arg, space| {
            space == Some(None) || matches!(self.spaces.slot_parts(arg), Some((None, _)))
        };
        if (left_space.flatten().is_some() && unknown_dimension(right, right_space))
            || (right_space.flatten().is_some() && unknown_dimension(left, left_space))
        {
            return Err(BmhvError::UnsupportedVectorPosition(
                node.to_canonical_string(),
            ));
        }
        Ok(match (left_space.flatten(), right_space.flatten()) {
            (Some(LorentzSpace::Full), Some(LorentzSpace::Full)) => Some(node.to_owned()),
            (Some(a), Some(b)) => {
                let common = match (a, b) {
                    (LorentzSpace::Full, space) | (space, LorentzSpace::Full) => space,
                    (space, other) if space == other => space,
                    _ => return Ok(Some(Atom::Zero)),
                };
                let index = self.dummies.fresh_index().to_atom();
                Some(
                    self.component(left, common, index.clone())
                        * self.component(right, common, index),
                )
            }
            (Some(space), None) => self.metric_component(left, space, right),
            (None, Some(space)) => self.metric_component(right, space, left),
            (None, None) => None,
        })
    }

    fn metric_component(
        &self,
        vector: AtomView<'_>,
        vector_space: LorentzSpace,
        slot: AtomView<'_>,
    ) -> Option<Atom> {
        let (Some(slot_space), index) = self.spaces.slot_parts(slot)? else {
            return None;
        };
        // The explicit slot is the free port of the component. When that
        // port is full, a subspace vector needs an embedding back into it.
        Some(
            if slot_space == vector_space || vector_space == LorentzSpace::Full {
                self.component(vector, slot_space, index.to_owned())
            } else if slot_space == LorentzSpace::Full {
                let sub = self.dummies.fresh_index().to_atom();
                BmhvSpaces::embedding(slot.to_owned(), self.spaces.slot(vector_space, sub.clone()))
                    * self.component(vector, vector_space, sub)
            } else {
                Atom::Zero
            },
        )
    }
}
