//! Declare rank-one vectors four-dimensional at their contraction ports.

use super::{BMHV, BmhvError, BmhvSpaces, LorentzSpace};
use crate::dirac::AGS;
use crate::epsilon::EPSILON_SYMBOL;
use crate::tensor::composition::ExplicitIndexOccurrences;
use crate::tensor::{SymbolicTensor, TensorProofs};
use spenso::network::library::symbolic::ETS;
use spenso::network::parsing::ParseState;
use spenso::network::tags::SPENSO_TAG;
use spenso::shadowing::{ANTISYM, CYCLIC, SYM};
use spenso::structure::TensorStructure;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::slot::ParseableAind;
use symbolica::atom::representation::FunView;
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, Symbol};

/// One weighted term of a linear Lorentz operand.
type LinearTerm<'a> = (Atom, AtomView<'a>);

pub(super) struct Declaration<'a> {
    spaces: &'a BmhvSpaces,
    tensor: &'a SymbolicTensor<PartialStructure>,
    /// The producer's retained facts, which also receive renamed power copies.
    facts: &'a TensorProofs,
    vectors: &'a [Symbol],
    dummies: ParseState<AbstractIndex>,
}

impl<'a> Declaration<'a> {
    pub(super) fn new(
        spaces: &'a BmhvSpaces,
        tensor: &'a SymbolicTensor<PartialStructure>,
        facts: &'a TensorProofs,
        vectors: &'a [Symbol],
    ) -> Self {
        Self {
            spaces,
            tensor,
            facts,
            vectors,
            dummies: SymbolicTensor::<PartialStructure>::reserved_dummies([tensor]),
        }
    }

    /// Each invocation starts a fresh multiplication scope, including each
    /// argument of an opaque function and each summand.
    pub(super) fn rewrite(&self, node: AtomView<'_>) -> Result<Atom, BmhvError> {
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
                if let Ok(copies @ 2..) = i64::try_from(exponent)
                    && self.changes(base)
                {
                    // Every copy of a repeated component gets its own dummy.
                    return Ok((0..copies).fold(Atom::one(), |product, _| {
                        product
                            * self
                                .component(base)
                                .expect("the declaration applies to every copy")
                    }));
                }
                let rewritten = self.rewrite(base)?;
                let exponent = self.rewrite(exponent)?;
                if rewritten.as_view() == base {
                    return Ok(rewritten.pow(exponent));
                }
                // Each copy of a rewritten base keeps its own contraction scope.
                Ok(ExplicitIndexOccurrences::rewritten_power(
                    base,
                    rewritten,
                    exponent.as_view(),
                    Some(self.facts),
                    &mut || self.dummies.fresh_index(),
                )?)
            }
            AtomView::Fun(function) => self.function(node, function, coefficient),
            _ => Ok(node.to_owned()),
        }
    }

    fn function(
        &self,
        node: AtomView<'_>,
        function: FunView<'_>,
        coefficient: &mut Atom,
    ) -> Result<Atom, BmhvError> {
        if self.changes(node) {
            return Ok(self.free_occurrence(node));
        }
        let head = function.get_symbol();
        if [ETS.metric, SPENSO_TAG.dot].contains(&head)
            && let (Some(left), Some(right), None) = {
                let mut operands = function.iter();
                (operands.next(), operands.next(), operands.next())
            }
            && (self.carries(left) || self.carries(right))
        {
            return self.scalar_product(head, left, right);
        }
        let mut rebuilt = FunctionBuilder::new(head);
        for (position, argument) in function.iter().enumerate() {
            let scalar_argument = self.is_scalar(argument);
            let preserves_port = !scalar_argument
                && ([*EPSILON_SYMBOL, ETS.flat, AGS.sigma, BMHV.bar, BMHV.hat].contains(&head)
                    || (head == SPENSO_TAG.chain && position < 2));
            let rewritten = if preserves_port && self.carries(argument) {
                if self.port_space(argument) == Some(LorentzSpace::Hat) {
                    // A hatted port stays hatted: declared hatted terms vanish
                    // and any surviving undeclared hatted terms keep their space.
                    let value = self.rewrite(argument)?;
                    if value.is_zero() {
                        return Ok(Atom::Zero);
                    }
                    value
                } else {
                    // Equal-port, embedding, and chain-endpoint ports keep full
                    // slots; the embedding carries the barred part outside.
                    let slot = self
                        .spaces
                        .slot(LorentzSpace::Full, self.dummies.fresh_index().to_atom());
                    *coefficient *= self.port_component(argument, slot.as_view())?;
                    slot
                }
            } else if Self::consumes_compact_vector(head)
                && self.changes(argument)
                && self.spaces.vector_space(argument).is_some()
            {
                // A compact operand of a non-rank-one tensor head (such as a
                // slash `gamma(p)`) is consumed at its port. Broadcast wrappers
                // expose their argument's port and fall through to `rewrite`.
                let declared = self
                    .component(argument)
                    .expect("a changing occurrence has a declared form");
                if declared.is_zero() {
                    return Ok(Atom::Zero);
                }
                declared
            } else {
                let value = self.rewrite(argument)?;
                if value.is_zero() {
                    if head.has_tag(&SPENSO_TAG.broadcast) {
                        return Err(BmhvError::UnsupportedVectorPosition(
                            node.to_canonical_string(),
                        ));
                    }
                    let matrix_factor = [*CYCLIC, *SYM, *ANTISYM].contains(&head)
                        || (head == SPENSO_TAG.chain && position >= 2)
                        || (head == SPENSO_TAG.trace && position >= 1);
                    let lorentz_port = !scalar_argument
                        && self.port_space(argument).is_some()
                        && (preserves_port
                            || [
                                ETS.metric,
                                SPENSO_TAG.dot,
                                AGS.gamma,
                                AGS.gammaconj,
                                AGS.gammaadj,
                            ]
                            .contains(&head));
                    if matrix_factor || lorentz_port {
                        return Ok(Atom::Zero);
                    }
                }
                value
            };
            rebuilt = rebuilt.add_arg(rewritten);
        }
        Ok(rebuilt.finish())
    }

    /// Whether `head` consumes a direct compact vector operand rather than
    /// exposing its Lorentz port (as a broadcast wrapper does).
    fn consumes_compact_vector(head: Symbol) -> bool {
        head.has_tag(&SPENSO_TAG.tensor)
            && !head.has_tag(&SPENSO_TAG.rank1)
            && !head.has_tag(&SPENSO_TAG.broadcast)
    }

    /// The Lorentz space of a linear port operand, read from its vector terms.
    fn port_space(&self, node: AtomView<'_>) -> Option<LorentzSpace> {
        match node {
            AtomView::Add(sum) => sum.iter().find_map(|term| self.port_space(term)),
            AtomView::Mul(product) => product.iter().find_map(|factor| self.port_space(factor)),
            _ => self.spaces.vector_space(node),
        }
    }

    fn declared(&self, node: AtomView<'_>) -> bool {
        matches!(node, AtomView::Fun(function)
            if function.get_symbol().has_tag(&SPENSO_TAG.rank1)
                && function.get_nargs() > 0
                && self.vectors.contains(&function.get_symbol()))
    }

    /// Whether the declaration rewrites this occurrence: a declared vector
    /// with a full or hatted component or compact representation. This reads
    /// only the head and the last argument.
    fn changes(&self, node: AtomView<'_>) -> bool {
        let AtomView::Fun(function) = node else {
            return false;
        };
        if !self.declared(node) {
            return false;
        }
        let space = match function.iter().last() {
            Some(last) => match self.spaces.slot_parts(last) {
                Some((space, _)) => space,
                None => self.spaces.vector_space(node),
            },
            None => None,
        };
        matches!(space, Some(LorentzSpace::Full | LorentzSpace::Hat))
    }

    /// The declared form of an occurrence that exposes its port. A free compact
    /// full vector keeps its full port: `V(mink(d)) = PiBar(mink(d), mink(4, x))
    /// V(mink(4, x))`. Components and hatted occurrences follow [`Self::component`].
    fn free_occurrence(&self, node: AtomView<'_>) -> Atom {
        if let AtomView::Fun(function) = node
            && self.spaces.vector_space(node) == Some(LorentzSpace::Full)
            && let Some(full) = function.iter().last()
        {
            let sub = self
                .spaces
                .slot(LorentzSpace::Bar, self.dummies.fresh_index().to_atom());
            return BmhvSpaces::embedding(LorentzSpace::Bar, full.to_owned(), sub.clone())
                * BmhvSpaces::with_last_argument(node, sub);
        }
        self.component(node)
            .expect("a changing occurrence has a declared form")
    }

    /// A rank-one vector written with an explicit slot, such as `q(mink(d, i))`.
    fn indexed(&self, node: AtomView<'_>) -> Option<LorentzSpace> {
        let AtomView::Fun(function) = node else {
            return None;
        };
        if !function.get_symbol().has_tag(&SPENSO_TAG.rank1) {
            return None;
        }
        self.spaces.slot_parts(function.iter().last()?)?.0
    }

    /// The declared form of one occurrence: a hatted occurrence vanishes, a
    /// full component reads its barred part through an embedding and a compact
    /// full vector becomes barred. `None` leaves the occurrence unchanged.
    fn component(&self, node: AtomView<'_>) -> Option<Atom> {
        if !self.declared(node) {
            return None;
        }
        let AtomView::Fun(function) = node else {
            return None;
        };
        let last = function.iter().last()?;
        if let Some((space, index)) = self.spaces.slot_parts(last) {
            match space? {
                LorentzSpace::Hat => Some(Atom::Zero),
                LorentzSpace::Full => {
                    let sub = self
                        .spaces
                        .slot(LorentzSpace::Bar, self.dummies.fresh_index().to_atom());
                    Some(
                        BmhvSpaces::embedding(
                            LorentzSpace::Bar,
                            self.spaces.slot(LorentzSpace::Full, index.to_owned()),
                            sub.clone(),
                        ) * BmhvSpaces::with_last_argument(node, sub),
                    )
                }
                LorentzSpace::Bar => None,
            }
        } else {
            match self.spaces.vector_space(node)? {
                LorentzSpace::Hat => Some(Atom::Zero),
                LorentzSpace::Full => Some(self.spaces.compact_vector_in(node, LorentzSpace::Bar)),
                LorentzSpace::Bar => None,
            }
        }
    }

    /// Whether the linear operand `node` holds a declared vector that changes.
    fn carries(&self, node: AtomView<'_>) -> bool {
        match node {
            AtomView::Add(sum) => sum.iter().any(|term| self.carries(term)),
            AtomView::Mul(product) => product.iter().any(|factor| self.carries(factor)),
            _ => self.changes(node),
        }
    }

    /// Distribute a scalar product over the sums and scalar weights of both
    /// operands. A declared vector is barred, so each product reads only the
    /// barred part of its partner: `p.q = pbar.qbar`, `p.qhat = 0`, and an
    /// explicit slot gives the declared component `p_mu`.
    fn scalar_product(
        &self,
        head: Symbol,
        left: AtomView<'_>,
        right: AtomView<'_>,
    ) -> Result<Atom, BmhvError> {
        let mut sum = Atom::Zero;
        for (left_weight, left) in self.linear_terms(left)? {
            for (right_weight, right) in self.linear_terms(right)? {
                sum += left_weight.clone() * right_weight * self.pair(head, left, right)?;
            }
        }
        Ok(sum)
    }

    fn pair(
        &self,
        head: Symbol,
        left: AtomView<'_>,
        right: AtomView<'_>,
    ) -> Result<Atom, BmhvError> {
        let unchanged = || {
            FunctionBuilder::new(head)
                .add_arg(left)
                .add_arg(right)
                .finish()
        };
        let (declared, partner) = if self.changes(left) {
            (left, right)
        } else if self.changes(right) {
            (right, left)
        } else {
            return Ok(unchanged());
        };
        if self.spaces.slot_parts(partner).is_some() {
            let component = BmhvSpaces::with_last_argument(declared, partner.to_owned());
            return Ok(self.component(component.as_view()).unwrap_or(component));
        }
        if let Some(space) = self.indexed(left).or_else(|| self.indexed(right)) {
            // The product binds an indexed operand's label. A fresh label keeps
            // that scope local in the explicit contraction, also when an outer
            // spectator writes the same label.
            let slot = self
                .spaces
                .slot(space, self.dummies.fresh_index().to_atom());
            let factor = |operand: AtomView<'_>| {
                let component = BmhvSpaces::with_last_argument(operand, slot.clone());
                self.component(component.as_view()).unwrap_or(component)
            };
            return Ok(factor(left) * factor(right));
        }
        let barred = |operand: AtomView<'_>| match self.spaces.vector_space(operand) {
            Some(LorentzSpace::Hat) => Ok(None),
            Some(LorentzSpace::Full) => Ok(Some(
                self.spaces.compact_vector_in(operand, LorentzSpace::Bar),
            )),
            Some(LorentzSpace::Bar) => Ok(Some(operand.to_owned())),
            None => Err(BmhvError::UnsupportedVectorPosition(
                operand.to_canonical_string(),
            )),
        };
        let (Some(left), Some(right)) = (barred(left)?, barred(right)?) else {
            return Ok(Atom::Zero);
        };
        Ok(FunctionBuilder::new(head)
            .add_arg(left)
            .add_arg(right)
            .finish())
    }

    /// The component of the linear operand `node` at the full port `slot`.
    fn port_component(&self, node: AtomView<'_>, slot: AtomView<'_>) -> Result<Atom, BmhvError> {
        self.linear_terms(node)?
            .into_iter()
            .try_fold(Atom::Zero, |sum, (weight, vector)| {
                let component = match self.spaces.vector_space(vector) {
                    Some(LorentzSpace::Hat) if self.declared(vector) => Atom::Zero,
                    Some(LorentzSpace::Full) if !self.declared(vector) => {
                        BmhvSpaces::with_last_argument(vector, slot.to_owned())
                    }
                    Some(space) => {
                        let space = if self.declared(vector) {
                            LorentzSpace::Bar
                        } else {
                            space
                        };
                        let sub = self
                            .spaces
                            .slot(space, self.dummies.fresh_index().to_atom());
                        BmhvSpaces::embedding(space, slot.to_owned(), sub.clone())
                            * BmhvSpaces::with_last_argument(vector, sub)
                    }
                    None => {
                        return Err(BmhvError::UnsupportedVectorPosition(
                            vector.to_canonical_string(),
                        ));
                    }
                };
                Ok(sum + weight * component)
            })
    }

    /// Split a linear Lorentz operand into weighted compact vectors, indexed
    /// vectors or explicit slots. Every weight must have a retained scalar
    /// interface; it is declared in its own multiplication scope.
    fn linear_terms<'b>(&self, node: AtomView<'b>) -> Result<Vec<LinearTerm<'b>>, BmhvError> {
        match node {
            AtomView::Add(sum) => sum.iter().try_fold(Vec::new(), |mut terms, term| {
                terms.extend(self.linear_terms(term)?);
                Ok(terms)
            }),
            AtomView::Mul(product) => {
                let mut carrier = None;
                let mut weight = Atom::one();
                for factor in product.iter() {
                    if carrier.is_none() && self.is_linear(factor) {
                        carrier = Some(factor);
                    } else if self.is_scalar(factor) {
                        // A scalar weight is declared in its own multiplication scope.
                        weight *= self.rewrite(factor)?;
                    } else {
                        return Err(BmhvError::UnsupportedVectorPosition(
                            node.to_canonical_string(),
                        ));
                    }
                }
                let carrier = carrier.ok_or_else(|| {
                    BmhvError::UnsupportedVectorPosition(node.to_canonical_string())
                })?;
                Ok(self
                    .linear_terms(carrier)?
                    .into_iter()
                    .map(|(inner, term)| (weight.clone() * inner, term))
                    .collect())
            }
            _ if self.spaces.vector_space(node).is_some()
                || self.spaces.slot_parts(node).is_some()
                || self.indexed(node).is_some() =>
            {
                Ok(vec![(Atom::one(), node)])
            }
            _ => Err(BmhvError::UnsupportedVectorPosition(
                node.to_canonical_string(),
            )),
        }
    }

    fn is_linear(&self, node: AtomView<'_>) -> bool {
        match node {
            AtomView::Add(sum) => sum.iter().all(|term| {
                self.spaces.vector_space(term).is_some()
                    || matches!(term, AtomView::Mul(product) if product.iter().any(|factor| self.is_linear(factor)))
            }),
            _ => {
                self.spaces.vector_space(node).is_some()
                    || self.spaces.slot_parts(node).is_some()
                    || self.indexed(node).is_some()
            }
        }
    }

    /// A weight is scalar by its retained regional interface, never by
    /// inferring an interface for the extracted syntax.
    fn is_scalar(&self, node: AtomView<'_>) -> bool {
        self.tensor
            .admitted_interface(node)
            .is_some_and(|interface| interface.canonical().is_scalar())
    }
}
