//! Symbolic Lorentz contractions on factorized expressions.

use std::collections::BTreeMap;

use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::{
        dimension::SliceDimension,
        representation::{BaseRepName, Minkowski},
        slot::SlotMatcher,
    },
};
use symbolica::atom::{Atom, AtomCore, AtomView, FunctionBuilder, representation::FunView};

use crate::{VakintError, VakintTerm, symbols::S};

/// Index multiplicities describe the original expression, before contraction.
/// Keeping consumed indices prevents a power or metric trace from hiding an
/// overcontracted index in its enclosing product.
pub(crate) struct LorentzTensor {
    pub(crate) expression: Atom,
    indices: BTreeMap<Atom, u8>,
}

impl LorentzTensor {
    pub(crate) fn parse(view: AtomView<'_>, dimension: &Atom) -> Result<Self, VakintError> {
        match view {
            AtomView::Add(sum) => {
                let terms = sum
                    .iter()
                    .map(|term| Self::parse(term, dimension))
                    .collect::<Result<Vec<_>, _>>()?;
                Self::sum(terms)
            }
            AtomView::Mul(product) => Self::product(
                product
                    .iter()
                    .map(|factor| Self::parse(factor, dimension))
                    .collect::<Result<Vec<_>, _>>()?,
                dimension,
            ),
            AtomView::Pow(power) => {
                let (base, exponent) = power.get_base_exp();
                let base = Self::parse(base, dimension)?;
                let exponent = Self::parse(exponent, dimension)?;
                if !exponent.is_scalar() {
                    return Err(VakintError::InvalidNumerator(format!(
                        "open Lorentz indices inside a scalar exponent: {view}"
                    )));
                }
                if base.is_scalar() {
                    return Ok(Self {
                        expression: base.expression.pow(exponent.expression),
                        indices: base.indices,
                    });
                }
                if !matches!(i64::try_from(exponent.expression.as_view()), Ok(2)) {
                    return Err(VakintError::InvalidNumerator(format!(
                        "an indexed tensor can only have power two: {view}"
                    )));
                }
                // A tensor square contracts the two copies' free slots. Scalar
                // contractions already completed inside each copy stay local.
                let mut copy = Self::parse(base.expression.as_view(), dimension)?;
                copy.indices.retain(|_, count| *count == 1);
                let other = Self {
                    expression: copy.expression.clone(),
                    indices: copy.indices.clone(),
                };
                Self::product(vec![copy, other], dimension)
            }
            AtomView::Fun(function) if function.get_symbol() == S.tensor => {
                if function.get_nargs() < 2 || function.get(0).get_all_symbols(true).contains(&S.k)
                {
                    return Err(VakintError::InvalidNumerator(
                        "tensor(body, slot, ...) requires a loop-independent body and explicit Lorentz slots".into(),
                    ));
                }
                let mut indices = BTreeMap::new();
                for index in function.iter().skip(1) {
                    let count = indices.entry(index.to_owned()).or_insert(0_u8);
                    *count += 1;
                    if *count > 2 {
                        return Err(VakintError::InvalidNumerator(format!(
                            "Lorentz index {index} is contracted more than once"
                        )));
                    }
                }
                Ok(Self {
                    expression: view.to_owned(),
                    indices,
                })
            }
            AtomView::Fun(function) if function.get_symbol() == S.g => {
                if function.get_nargs() != 2 {
                    return Err(VakintError::InvalidNumerator(format!(
                        "a Lorentz metric requires two indices: {view}"
                    )));
                }
                let left = function.get(0).to_owned();
                let right = function.get(1).to_owned();
                if Self::part_of_space(left.as_view()) != Self::part_of_space(right.as_view()) {
                    return Err(VakintError::InvalidNumerator(format!(
                        "the indices of the metric {view} are in different parts of the space"
                    )));
                }
                let mut indices = BTreeMap::new();
                *indices.entry(left.clone()).or_insert(0) += 1;
                *indices.entry(right.clone()).or_insert(0) += 1;
                Ok(Self {
                    expression: if left == right {
                        Self::trace(left.as_view(), dimension)
                    } else {
                        view.to_owned()
                    },
                    indices,
                })
            }
            AtomView::Fun(function)
                if [S.k, S.p].contains(&function.get_symbol()) && function.get_nargs() == 2 =>
            {
                if function.get_symbol() == S.k && Self::part_of_space(function.get(1)).is_some() {
                    return Err(VakintError::InvalidNumerator(format!(
                        "the loop momentum {view} is in a part of the space, which the integral does not keep: write it in {dimension} dimensions"
                    )));
                }
                Ok(Self {
                    expression: view.to_owned(),
                    indices: BTreeMap::from([(function.get(1).to_owned(), 1)]),
                })
            }
            AtomView::Fun(function)
                if function.get_symbol().has_tag(&SPENSO_TAG.tensor)
                    && ![S.k, S.p].contains(&function.get_symbol()) =>
            {
                if view.contains_symbol(S.k) {
                    return Err(VakintError::InvalidNumerator(
                        "loop-dependent native tensor leaves require tensor reduction before scalar evaluation".into(),
                    ));
                }
                let mut indices = BTreeMap::new();
                for argument in function.iter() {
                    if VakintTerm::spenso_minkowski_slot_parts(argument).is_some()
                        || matches!(argument, AtomView::Fun(index) if index.get_symbol() == S.tensor_index)
                    {
                        // Universal projectors replace complete source slots
                        // by their declared marker until the caller restores
                        // native representations. It remains the same port.
                        *indices.entry(argument.to_owned()).or_insert(0_u8) += 1;
                    } else if argument.contains_symbol(Minkowski::selfless_symbol())
                        || argument.contains_symbol(S.tensor_index)
                    {
                        // A compact vector is consumed by a native tensor leaf.
                        // Bindings hidden inside compound chain/trace bodies
                        // require their owning tensor algebra before this scalar
                        // boundary; do not guess that they have no open ports.
                        let compact_vector = matches!(argument, AtomView::Fun(vector)
                            if (vector.get_symbol().has_tag(&SPENSO_TAG.rank1)
                                || vector.get_symbol() == S.p)
                                && vector.iter().any(VakintTerm::is_compact_spenso_minkowski_representation)
                                && !vector.iter().any(|argument| VakintTerm::spenso_minkowski_slot_parts(argument).is_some()));
                        let fixed_basis = SlotMatcher::default()
                            .fixed_basis_vector(argument)
                            .is_some_and(|(_, representation)| {
                                representation.head() == Minkowski::selfless_symbol()
                            });
                        if !compact_vector && !fixed_basis {
                            return Err(VakintError::InvalidNumerator(
                                "compound native tensor interfaces must be materialized before scalar evaluation".into(),
                            ));
                        }
                    }
                }
                if function.get_symbol() == ETS.metric && !indices.is_empty() {
                    return Self::parse(
                        FunctionBuilder::new(S.g)
                            .add_args(function.iter())
                            .finish()
                            .as_view(),
                        dimension,
                    );
                }
                if indices.values().any(|count| *count > 2) {
                    return Err(VakintError::InvalidNumerator(
                        "a native Lorentz index is contracted more than once".into(),
                    ));
                }
                Ok(Self {
                    expression: view.to_owned(),
                    indices,
                })
            }
            AtomView::Fun(function) => {
                let mut result = FunctionBuilder::new(function.get_symbol());
                let in_one_slice = Self::is_dot_in_one_slice(function);
                for argument in function {
                    // A fixed coordinate vector, or each of two vectors in one
                    // slice of the space, is an operand of an index-free dot,
                    // not a standalone scalar. Its representation must remain
                    // intact until the caller restores native notation.
                    if in_one_slice
                        || [S.dot, SPENSO_TAG.dot].contains(&function.get_symbol())
                            && function.get_nargs() == 2
                            && SlotMatcher::default()
                                .fixed_basis_vector(argument)
                                .is_some_and(|(_, representation)| {
                                    representation.head() == Minkowski::selfless_symbol()
                                })
                    {
                        if view.contains_symbol(S.k) {
                            return Err(VakintError::InvalidNumerator(format!(
                                "a dot of a loop momentum with a slice or a fixed component is not supported here: {view}"
                            )));
                        }
                        result = result.add_arg(argument);
                        continue;
                    }
                    let argument = Self::parse(argument, dimension)?;
                    if !argument.is_scalar() {
                        return Err(VakintError::InvalidNumerator(format!(
                            "open Lorentz indices inside a scalar function: {view}"
                        )));
                    }
                    result = result.add_arg(argument.expression);
                }
                Ok(Self::scalar(result.finish()))
            }
            _ => Ok(Self::scalar(view.to_owned())),
        }
    }

    /// The slice in a slot or a representation of a part of the space, such as `slice(D,0,4)`.
    /// The tensor reduction by [`VakintTerm::bridged_dimension`] keeps the same spaces apart.
    pub(crate) fn part_of_space(space: AtomView<'_>) -> Option<SliceDimension> {
        match space {
            AtomView::Fun(slot) if VakintTerm::is_spenso_minkowski_representation(space) => {
                SliceDimension::try_from(slot.get(0)).ok()
            }
            _ => None,
        }
    }

    /// The trace of the metric over `space`.
    fn trace(space: AtomView<'_>, dimension: &Atom) -> Atom {
        Self::part_of_space(space)
            .map_or_else(|| dimension.clone(), |part| part.len().to_symbolic())
    }

    /// Whether `function` is a dot of two vectors without an index in the same slice of the
    /// space, such as `p(3,mink(slice(D,4,2)))`.
    fn is_dot_in_one_slice(function: FunView<'_>) -> bool {
        if ![S.dot, SPENSO_TAG.dot].contains(&function.get_symbol()) || function.get_nargs() != 2 {
            return false;
        }
        let [left, right] = [function.get(0), function.get(1)].map(|vector| {
            VakintTerm::compact_spenso_minkowski_vector_representation(vector).filter(|space| {
                vector
                    .get_symbol()
                    .is_some_and(|head| head.has_tag(&SPENSO_TAG.rank1) && head != ETS.delta)
                    && Self::part_of_space(*space).is_some()
            })
        });
        left.is_some() && left == right
    }

    fn scalar(expression: Atom) -> Self {
        Self {
            expression,
            indices: BTreeMap::new(),
        }
    }

    pub(crate) fn is_scalar(&self) -> bool {
        self.indices.values().all(|count| *count == 2)
    }

    fn shared_indices(&self, other: &Self) -> Vec<Atom> {
        self.indices
            .iter()
            .filter(|(_, count)| **count == 1)
            .filter(|(index, _)| other.indices.get(*index) == Some(&1))
            .map(|(index, _)| index.clone())
            .collect()
    }

    fn sum(terms: Vec<Self>) -> Result<Self, VakintError> {
        let mut indices = BTreeMap::new();
        let mut external = None;
        let mut expression = Atom::zero();
        for term in terms {
            let free = term
                .indices
                .iter()
                .filter(|(_, count)| **count == 1)
                .map(|(index, _)| index.clone())
                .collect::<Vec<_>>();
            if external.as_ref().is_some_and(|expected| expected != &free) {
                return Err(VakintError::InvalidNumerator(
                    "summands have different open Lorentz indices".into(),
                ));
            }
            external = Some(free);
            indices.extend(term.indices);
            expression += term.expression;
        }
        Ok(Self {
            expression,
            indices,
        })
    }

    fn product(mut factors: Vec<Self>, dimension: &Atom) -> Result<Self, VakintError> {
        let mut indices = BTreeMap::new();
        for factor in &factors {
            for (index, count) in &factor.indices {
                let total = indices.entry(index.clone()).or_insert(0_u8);
                *total += count;
                if *total > 2 {
                    return Err(VakintError::InvalidNumerator(format!(
                        "Lorentz index {index} is contracted more than once"
                    )));
                }
            }
        }

        // Contract only factors in the same connected index component. Scalar
        // spectators and independent closed contractions never enter the
        // bilinear recursion, so their products of sums remain factorized.
        loop {
            let pair = (0..factors.len())
                .flat_map(|left| (left + 1..factors.len()).map(move |right| (left, right)))
                .map(|(left, right)| {
                    (
                        factors[left].shared_indices(&factors[right]).len(),
                        left,
                        right,
                    )
                })
                .filter(|(shared, _, _)| *shared != 0)
                .max();
            let Some((_, left, right)) = pair else {
                break;
            };
            let right = factors.remove(right);
            let left = factors.remove(left);
            factors.push(left.contract(right, dimension)?);
        }
        Ok(Self {
            expression: factors
                .into_iter()
                .fold(Atom::one(), |product, factor| product * factor.expression),
            indices,
        })
    }

    fn contract(self, other: Self, dimension: &Atom) -> Result<Self, VakintError> {
        if self.expression.is_zero() || other.expression.is_zero() {
            let mut indices = BTreeMap::new();
            for tensor in [&self, &other] {
                for (index, count) in &tensor.indices {
                    if *count == 1 {
                        *indices.entry(index.clone()).or_insert(0) += 1;
                    }
                }
            }
            return Ok(Self {
                expression: Atom::zero(),
                indices,
            });
        }
        let shared = self.shared_indices(&other);
        if [&self.expression, &other.expression]
            .iter()
            .any(|expression| {
                let native_attachment = |factor| {
                    // Earlier attachments turn a native leaf into a product.
                    // Only declared Lorentz ports make this contraction opaque;
                    // scalar payloads may also equal a raw dummy label.
                    matches!(factor, AtomView::Fun(leaf)
                        if leaf.get_symbol().has_tag(&SPENSO_TAG.tensor)
                            && ![S.k, S.p].contains(&leaf.get_symbol())
                            && leaf.iter().any(|argument| {
                                let is_port = VakintTerm::spenso_minkowski_slot_parts(argument).is_some()
                                    || matches!(argument, AtomView::Fun(index) if index.get_symbol() == S.tensor_index);
                                is_port && shared.iter().any(|index| index.as_view() == argument)
                            }))
                };
                expression.get_all_symbols(true).contains(&S.tensor)
                    || match expression.as_view() {
                        AtomView::Mul(product) => product.iter().any(native_attachment),
                        factor => native_attachment(factor),
                    }
            })
        {
            // A declared tensor's algebra belongs to its caller. Only metrics
            // rename its complete Lorentz slots; other contractions retain the
            // product, including any loop momenta needed by vacuum projection.
            for (metric, tensor) in [(&self, &other), (&other, &self)] {
                if let AtomView::Fun(metric) = metric.expression.as_view()
                    && metric.get_symbol() == S.g
                {
                    let replacement = metric
                        .iter()
                        .find(|index| *index != shared[0].as_view())
                        .unwrap();
                    let expression = tensor
                        .expression
                        .replace(shared[0].to_pattern())
                        .with(replacement.to_owned());
                    return Self::parse(expression.as_view(), dimension);
                }
            }
            let mut indices = self.indices;
            for (index, count) in other.indices {
                *indices.entry(index).or_insert(0) += count;
            }
            return Ok(Self {
                expression: self.expression * other.expression,
                indices,
            });
        }
        for (left, right) in [(&self, &other), (&other, &self)] {
            match left.expression.as_view() {
                AtomView::Mul(product) => {
                    let mut factors = product
                        .iter()
                        .map(|factor| Self::parse(factor, dimension))
                        .collect::<Result<Vec<_>, _>>()?;
                    // The factors may share more indices with each other than with `right`, and
                    // stay as they are: take the one that shares the most with `right`.
                    let right = Self::parse(right.expression.as_view(), dimension)?;
                    let nearest = (0..factors.len())
                        .max_by_key(|&index| factors[index].shared_indices(&right).len());
                    let right = match nearest {
                        Some(index) => factors.remove(index).contract(right, dimension)?,
                        None => right,
                    };
                    factors.push(right);
                    return Self::product(factors, dimension);
                }
                AtomView::Add(sum) => {
                    return Self::sum(
                        sum.iter()
                            .map(|term| {
                                Self::parse(term, dimension)?.contract(
                                    Self::parse(right.expression.as_view(), dimension)?,
                                    dimension,
                                )
                            })
                            .collect::<Result<Vec<_>, _>>()?,
                    );
                }
                _ => {}
            }
        }
        let (AtomView::Fun(left), AtomView::Fun(right)) =
            (self.expression.as_view(), other.expression.as_view())
        else {
            return Err(VakintError::InvalidNumerator(format!(
                "cannot contract {} with {}",
                self.expression, other.expression
            )));
        };
        let expression = if left.get_symbol() == S.g && right.get_symbol() == S.g {
            if shared.len() == 2 {
                Self::trace(shared[0].as_view(), dimension)
            } else {
                FunctionBuilder::new(S.g)
                    .add_arg(
                        left.iter()
                            .find(|index| *index != shared[0].as_view())
                            .unwrap(),
                    )
                    .add_arg(
                        right
                            .iter()
                            .find(|index| *index != shared[0].as_view())
                            .unwrap(),
                    )
                    .finish()
            }
        } else if left.get_symbol() == S.g || right.get_symbol() == S.g {
            // metric contraction
            let (metric, vector) = if left.get_symbol() == S.g {
                (left, right)
            } else {
                (right, left)
            };
            FunctionBuilder::new(vector.get_symbol())
                .add_arg(vector.get(0))
                .add_arg(
                    metric
                        .iter()
                        .find(|index| *index != shared[0].as_view())
                        .unwrap(),
                )
                .finish()
        } else {
            // A scalar product of this notation is one of full momenta.
            if Self::part_of_space(shared[0].as_view()).is_some() {
                return Err(VakintError::InvalidNumerator(format!(
                    "{} and {} are contracted in a part of the space, which their scalar product does not keep",
                    self.expression, other.expression
                )));
            }
            S.dot(
                FunctionBuilder::new(left.get_symbol())
                    .add_arg(left.get(0))
                    .finish(),
                FunctionBuilder::new(right.get_symbol())
                    .add_arg(right.get(0))
                    .finish(),
            )
        };
        Self::parse(expression.as_view(), dimension)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::vakint_macros::vk_parse;

    #[test]
    fn fixed_coordinate_vectors_are_consumed_only_by_closed_dots() {
        use spenso::structure::{abstract_index::AIND_SYMBOLS, representation::RepName};
        use symbolica::{function, symbol};

        let dimension = Atom::var(symbol!("fixed_coordinate_dimension"));
        let representation = Minkowski {}.to_symbolic([dimension.clone()]);
        let spectator = vk_parse!("(a+b)*(c+d)^11").unwrap();
        for component in 0..4 {
            let basis = function!(
                ETS.delta,
                function!(AIND_SYMBOLS.cind, component),
                &representation
            );
            for dot in [S.dot, SPENSO_TAG.dot] {
                let source = &spectator * function!(dot, &basis, function!(S.p, 3));
                let parsed = LorentzTensor::parse(source.as_view(), &dimension).unwrap();
                assert!(parsed.is_scalar());
                assert_eq!(parsed.expression, source);
                assert_eq!(
                    crate::projection::ScalarTerms::parse(parsed.expression.as_view())
                        .unwrap()
                        .expression(),
                    source
                );
            }
            assert!(LorentzTensor::parse(basis.as_view(), &dimension).is_err());
            let loop_dot = S.dot(&basis, &function!(S.k, 1));
            assert!(LorentzTensor::parse(loop_dot.as_view(), &dimension).is_err());
            let open = S.dot(&basis, &function!(S.p, 3, 2));
            assert!(LorentzTensor::parse(open.as_view(), &dimension).is_err());
        }
        let invalid = function!(ETS.delta, function!(AIND_SYMBOLS.cind, 4), representation);
        assert!(
            LorentzTensor::parse(S.dot(invalid, function!(S.p, 3)).as_view(), &dimension).is_err()
        );
    }

    /// A tensor leaf that shares two indices with a sum is the pair with the most shared
    /// indices each time. The vector that shares the third index must still get its turn.
    #[test]
    fn a_vector_reaches_a_sum_attached_to_a_tensor() {
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};

        let _ = &*S;
        let dimension = Atom::num(4);
        let [a, b, c] = ["attached_a", "attached_b", "attached_c"].map(|name| {
            Minkowski {}
                .new_rep(4)
                .to_symbolic([Atom::var(symbol!(name))])
        });
        let tensor = function!(spenso::tensor_symbol!("attached_tensor"), &a, &b);
        let p = |id: i64, index: &Atom| function!(S.p, id, index);
        let [first, second] = [p(3, &a) * p(4, &b), p(4, &a) * p(5, &b)];
        let loop_vector = function!(S.k, 1, &c);
        let input = &tensor * (&first * p(1, &c) + &second * p(2, &c)) * loop_vector;
        let dot = |id: i64| S.dot(function!(S.p, id), function!(S.k, 1));
        let expected = tensor * (first * dot(1) + second * dot(2));
        // Without the sum, each tensor meets the vector directly.
        for input in [input.expand(), input] {
            let value = LorentzTensor::parse(input.as_view(), &dimension).unwrap();
            assert!(value.is_scalar());
            assert_eq!(value.expression.expand(), expected.expand());
        }
    }

    #[test]
    fn external_dots_keep_the_part_of_their_space() {
        use crate::{TensorReductionMethod, Vakint, VakintSettings};
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};

        let _ = &*S;
        let dimension_symbol = symbol!("split_dot_dimension");
        let dimension = Atom::var(dimension_symbol);
        let full = Minkowski {}.new_rep(dimension_symbol);
        let bar = full.slice(0, 4).unwrap();
        let hat = full.slice(4, symbol!("split_dot_rest")).unwrap();
        let native = spenso::vector_symbol!("split_dot_momentum");
        let momenta = |space: &Atom| [function!(S.p, 3, space), function!(native, 1, space)];
        let [bar, hat] = [bar, hat].map(|space| space.to_symbolic([]));
        for (space, other) in [(&bar, &hat), (&hat, &bar)] {
            for (momentum, in_other) in momenta(space).iter().zip(momenta(other)) {
                for dot in [S.dot, SPENSO_TAG.dot] {
                    let square = function!(dot, momentum, momentum);
                    let parsed = LorentzTensor::parse(square.as_view(), &dimension).unwrap();
                    assert!(parsed.is_scalar());
                    assert_eq!(parsed.expression, square);
                    // Both momenta have to be in the same part.
                    for second in [&in_other, &function!(S.p, 4)] {
                        let mixed = function!(dot, momentum, second);
                        assert!(LorentzTensor::parse(mixed.as_view(), &dimension).is_err());
                    }
                }
                // The loop momentum belongs to the tensor reduction.
                let loop_dot = S.dot(momentum, &function!(S.k, 1, space));
                let error = LorentzTensor::parse(loop_dot.as_view(), &dimension)
                    .err()
                    .unwrap();
                let named = format!("not supported here: {loop_dot}");
                assert!(error.to_string().contains(&named), "{error}");
            }
        }
        // Another number of dimensions is not a part of the space.
        for dimensions in [3, 4] {
            let space = Minkowski {}.new_rep(dimensions).to_symbolic([]);
            for momentum in momenta(&space) {
                let square = S.dot(&momentum, &momentum);
                assert!(LorentzTensor::parse(square.as_view(), &dimension).is_err());
            }
        }
        let vakint = Vakint::new().unwrap();
        let [in_bar, in_hat] = [&bar, &hat].map(|space| function!(S.p, 3, space));
        // pySecDec contracts over all dimensions.
        let square = S.dot(&in_bar, &in_bar);
        let settings = VakintSettings::default();
        assert!(
            vakint
                .scalar_numerator(&settings, square.as_view())
                .is_err()
        );
        // The reduction with FORM accepts and refuses the same inputs in both notations of its output.
        for use_dot_product_notation in [true, false] {
            let settings = VakintSettings {
                tensor_reduction_method: TensorReductionMethod::AlphaLoop,
                use_dot_product_notation,
                ..VakintSettings::default()
            };
            let reduced = |second: &Atom| {
                let integral = S.dot(&in_bar, second) * vk_parse!("topo(I1L(m,1))").unwrap();
                vakint.tensor_reduce(&settings, integral.as_view())
            };
            assert!(reduced(&in_bar).is_ok());
            assert!(reduced(&in_hat).is_err());
            assert!(reduced(&function!(S.p, 4)).is_err());
        }
    }

    /// These six ways refuse a contraction that would lose the slice, and take its size for a
    /// trace.
    #[test]
    fn every_way_keeps_a_slice_or_refuses_it() {
        use crate::{EvaluationOrder, TensorReductionMethod, Vakint, VakintSettings};
        use std::collections::HashMap;

        let vakint = Vakint::new().unwrap();
        let settings = |evaluation_order, terms| VakintSettings {
            evaluation_order,
            tensor_reduction_method: TensorReductionMethod::AlphaLoop,
            number_of_terms_in_epsilon_expansion: terms,
            ..VakintSettings::default()
        };
        // The four-loop integral is finite: its first four terms are zero.
        let four_loops = "I4L_H(m,1,1,1,1,1,1,1,1,1)";
        let backends = [
            (
                "AlphaLoop",
                EvaluationOrder::alphaloop_only(),
                4,
                "I1L(m,1)",
            ),
            ("MATAD", EvaluationOrder::matad_only(None), 4, "I1L(m,1)"),
            ("FMFT", EvaluationOrder::fmft_only(None), 5, four_loops),
        ]
        .map(|(name, order, terms, topology)| (name, settings(order, terms), topology));
        let form = &backends[0].1;
        let momenta = HashMap::from([(3, (2., 1., 0., 0.)), (4, (3., 0., 1., 0.))]);
        let momenta = vakint.externals_from_f64(form, &momenta);
        let parse = |text: &str| vk_parse!(text).unwrap();
        let on_one_loop = |numerator: &str| parse(&format!("({numerator})*topo(I1L(m,1))"));
        // The results as text, since a number has no `Atom`.
        let ways = |numerator: &str| {
            let on = |topology: &str| parse(&format!("({numerator})*topo({topology})"));
            let mut results = backends
                .iter()
                .map(|(name, settings, topology)| {
                    let value = vakint.evaluate_integral(settings, on(topology).as_view());
                    (*name, value.map(|value| value.expand().to_string()))
                })
                .collect::<Vec<_>>();
            let value = vakint.tensor_reduce(form, on_one_loop(numerator).as_view());
            results.push(("FORM", value.map(|value| value.expand().to_string())));
            let value = vakint.scalar_numerator(form, parse(numerator).as_view());
            results.push(("pySecDec", value.map(|value| value.expand().to_string())));
            let (none, no_complex) = (HashMap::default(), HashMap::default());
            let value = parse(numerator);
            let value = vakint.numerical_evaluation(
                form,
                value.as_view(),
                &none,
                &no_complex,
                Some(&momenta),
            );
            results.push(("number", value.map(|(value, _)| value.to_string())));
            results
        };
        let [bar, hat] = ["slice(4-2*ε,0,4)", "slice(4-2*ε,4,-2*ε)"];
        let gamma = "spenso::gamma(spenso::bis(4,a),spenso::bis(4,b)";
        // An external momentum that meets no other one is a coefficient of the integral and
        // keeps its slice. These sizes have no epsilon, which the expansion would refuse.
        for slice in ["slice(D,0,4)", "slice(D,4,H)"] {
            let [mu, nu] =
                ["mu", "nu"].map(|index| format!("spenso::mink(spenso::{slice},{index})"));
            let (open, contracted) = (format!("p(3,{mu})"), format!("{gamma},{mu})*p(3,{mu})"));
            for (numerator, coefficient) in [
                (open.clone(), open),
                (contracted.clone(), contracted.clone()),
                (format!("{gamma},{mu})*p(3,{nu})*g({mu},{nu})"), contracted),
            ] {
                // The metric may keep either of its two indices.
                let keeps = |value: Atom, one: Atom| {
                    let value = value.replace(parse("nu").to_pattern()).with(parse("mu"));
                    assert_eq!(
                        value.expand(),
                        (one * parse(&coefficient)).expand(),
                        "{numerator}"
                    );
                };
                for (_, settings, topology) in &backends {
                    let on = |numerator: &str| parse(&format!("({numerator})*topo({topology})"));
                    let value = |numerator| {
                        vakint
                            .evaluate_integral(settings, on(numerator).as_view())
                            .unwrap()
                    };
                    keeps(value(&numerator), value("1"));
                }
                let value = vakint.tensor_reduce(form, on_one_loop(&numerator).as_view());
                keeps(value.unwrap(), on_one_loop("1"));
            }
        }
        for (slice, other, size) in [(bar, hat, "4"), (hat, bar, "-2*ε")] {
            let slot = |slice: &str, index: &str| format!("spenso::mink(spenso::{slice},{index})");
            let (mu, nu, in_other) = (slot(slice, "mu"), slot(slice, "nu"), slot(other, "nu"));
            let [space, other] =
                [slice, other].map(|slice| format!("spenso::mink(spenso::{slice})"));
            let full = "spenso::mink(4-2*ε,nu)";
            let second_gamma = "spenso::gamma(spenso::bis(4,c),spenso::bis(4,d)";
            let (part, open) = ("of the space", "open Lorentz indices");
            for (numerator, reason) in [
                (format!("k(1,{mu})^2"), part),
                (format!("k(1,{mu})*k(1,{nu})*g({mu},{nu})"), part),
                (format!("k(1,{mu})*{gamma},{mu})"), part),
                // Zero, but the reduction gave on main the value of two matrices in one part.
                (
                    format!("k(1,{mu})*k(1,{in_other})*{gamma},{mu})*{second_gamma},{in_other})"),
                    part,
                ),
                (format!("p(3,{mu})^2"), part),
                (format!("p(3,{mu})*p(4,{mu})"), part),
                (format!("g({mu},nu)^2"), part),
                (format!("{gamma},{mu})*g({mu},{full})*p(3,{full})"), part),
                // A representation without an index serves as one outside a dot.
                (format!("k(1,{space})^2"), part),
                (format!("p(3,{space})*p(4,{space})"), part),
                (format!("g({space},{other})"), part),
                (format!("dot(p(3,{space}),p(3,{other}))"), open),
                (format!("dot(p(3,{space}),p(4))"), open),
            ] {
                let mut results = ways(&numerator);
                results.retain(|(_, result)| {
                    !matches!(result, Err(VakintError::InvalidNumerator(text))
                        if text.contains(reason))
                });
                let others = results.iter().map(|(name, _)| name).collect::<Vec<_>>();
                assert!(
                    others.is_empty(),
                    "{numerator}: not refused as a slice by {others:?}"
                );
            }
            for trace in [
                format!("g({mu},{mu})"),
                format!("g({mu},{nu})^2"),
                format!("g({space},{space})"),
            ] {
                for ((name, value), (_, expected)) in ways(&trace).into_iter().zip(ways(size)) {
                    assert_eq!(value.unwrap(), expected.unwrap(), "{trace} by {name}");
                }
            }
        }
    }
    #[test]
    fn native_projector_markers_remain_lorentz_ports() {
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};
        let _ = &*S;
        let dimension = Atom::num(4);
        let mu = Minkowski {}
            .new_rep(4)
            .to_symbolic([Atom::var(symbol!("native_marker_mu"))]);
        let marker = function!(S.tensor_index, symbol!("native_marker_family"), 1, 0);
        let gamma = spenso::tensor_symbol!("native_marker_gamma");
        let source = function!(gamma, &mu) * function!(S.g, &mu, &marker);
        let marked = LorentzTensor::parse(source.as_view(), &dimension).unwrap();
        assert_eq!(marked.expression, function!(gamma, &marker));
        assert!(
            !marked.is_scalar(),
            "the projected gamma retains its declared open Lorentz port"
        );
        let closed = &marked.expression * function!(S.p, 0, &marker) + Atom::one();
        assert!(
            LorentzTensor::parse(closed.as_view(), &dimension)
                .unwrap()
                .is_scalar()
        );
        let hidden = function!(SPENSO_TAG.chain, marked.expression);
        assert!(LorentzTensor::parse(hidden.as_view(), &dimension).is_err());
    }

    #[test]
    fn native_tensor_coefficients_keep_their_connected_lorentz_interface() {
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};

        let _ = &*S;
        let dimension_symbol = symbol!("native_coefficient_dimension");
        let dimension = Atom::var(dimension_symbol);
        let mink = Minkowski {}.new_rep(dimension_symbol);
        let mu = mink.to_symbolic([Atom::var(symbol!("native_coefficient_mu"))]);
        let nu = mink.to_symbolic([Atom::var(symbol!("native_loop_nu"))]);
        let gamma = spenso::tensor_symbol!("native_coefficient_gamma");
        let identity = spenso::tensor_symbol!("native_coefficient_identity");
        let spin = function!(gamma, &mu) * function!(S.p, 0, &mu)
            + Atom::var(symbol!("native_coefficient_mass")) * function!(identity);
        let spectator = vk_parse!("(a+b)*(c+d)^11").unwrap();
        let loop_dot = S.dot(function!(S.k, 1), function!(S.p, 1));
        let expected = &spectator * &spin * &loop_dot;
        for scalar_loop in [loop_dot, function!(S.k, 1, &nu) * function!(S.p, 1, &nu)] {
            let input = &spectator * &spin * scalar_loop;
            let parsed = LorentzTensor::parse(input.as_view(), &dimension).unwrap();
            assert!(parsed.is_scalar());
            assert_eq!(parsed.expression, expected);
            let terms = crate::projection::ScalarTerms::parse(parsed.expression.as_view()).unwrap();
            assert_eq!(terms.expression(), expected);
        }
        // A native scalar coefficient in an additive index component must
        // not prevent the attached raw k-p pair from becoming one loop dot.
        let connected = (&spin * function!(S.k, 1, &nu)
            + function!(identity) * function!(S.k, 1, &nu))
            * function!(S.p, 1, &nu);
        let connected = LorentzTensor::parse(connected.as_view(), &dimension).unwrap();
        assert_eq!(
            crate::projection::ScalarTerms::parse(connected.expression.as_view())
                .unwrap()
                .expression(),
            (&spin + function!(identity)) * S.dot(function!(S.k, 1), function!(S.p, 1))
        );
        let compact_slash = function!(gamma, function!(S.p, 0, mink.to_symbolic([])));
        assert!(
            LorentzTensor::parse(compact_slash.as_view(), &dimension)
                .unwrap()
                .is_scalar()
        );
        for invalid in [
            function!(gamma, function!(S.k, 1, mink.to_symbolic([]))),
            function!(SPENSO_TAG.chain, function!(gamma, &mu)),
            function!(gamma, &mu) + function!(gamma, &nu),
        ] {
            assert!(LorentzTensor::parse(invalid.as_view(), &dimension).is_err());
        }
        for unresolved_loop in [
            function!(gamma, &mu) * function!(S.k, 1, &mu),
            function!(S.k, 1, &mu),
            S.dot(function!(S.k, 1), function!(S.k, 1)).pow(-1),
        ] {
            let parsed = LorentzTensor::parse(unresolved_loop.as_view(), &dimension).unwrap();
            assert!(crate::projection::ScalarTerms::parse(parsed.expression.as_view()).is_err());
        }
    }

    #[test]
    fn native_tensor_multiple_attachments_keep_their_lorentz_interface() {
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};

        let _ = &*S;
        let mink = Minkowski {}.new_rep(symbol!("native_attachment_dimension"));
        let slots = [
            "native_attachment_mu",
            "native_attachment_nu",
            "native_attachment_rho",
        ]
        .map(|name| mink.to_symbolic([Atom::var(symbol!(name))]));
        let tensor = spenso::tensor_symbol!("native_attachment_tensor");
        for count in [2, 3] {
            let input = FunctionBuilder::new(tensor)
                .add_args(slots.iter().take(count))
                .finish()
                * slots
                    .iter()
                    .take(count)
                    .enumerate()
                    .fold(Atom::one(), |product, (i, slot)| {
                        product * function!(S.k, i + 1, slot)
                    });
            assert!(!input.get_all_symbols(true).contains(&S.tensor));
            let parsed = LorentzTensor::parse(input.as_view(), &Atom::num(4)).unwrap();
            assert!(parsed.is_scalar());
            assert_eq!(parsed.expression, input);
        }
    }

    #[test]
    fn native_scalar_arguments_are_not_lorentz_ports() {
        use symbolica::{function, symbol};

        let _ = &*S;
        let coefficient = spenso::tensor_symbol!("native_scalar_coefficient");
        let mu = Atom::var(symbol!("native_scalar_mu"));
        let nu = Atom::var(symbol!("native_scalar_nu"));
        for index in [Atom::num(1), mu] {
            let coefficient = function!(coefficient, &index);
            let numerator = &coefficient * function!(S.k, 1, &index) + function!(S.k, 2, &index);
            let metric = &numerator * function!(S.g, &index, &nu);
            let expected = &coefficient * function!(S.k, 1, &nu) + function!(S.k, 2, &nu);
            assert_eq!(
                LorentzTensor::parse(metric.as_view(), &Atom::num(4))
                    .unwrap()
                    .expression,
                expected,
            );
            let dot = &numerator * function!(S.k, 3, &index);
            let expected = &coefficient * S.dot(function!(S.k, 1), function!(S.k, 3))
                + S.dot(function!(S.k, 2), function!(S.k, 3));
            assert_eq!(
                LorentzTensor::parse(dot.as_view(), &Atom::num(4))
                    .unwrap()
                    .expression,
                expected,
            );
        }
    }

    #[test]
    fn native_metric_renaming_preserves_coincident_scalar_payloads_and_vector_ids() {
        use spenso::structure::representation::RepName;
        use symbolica::{function, symbol};

        let _ = &*S;
        let mink = Minkowski {}.new_rep(symbol!("native_payload_dimension"));
        let tensor = spenso::tensor_symbol!("native_payload_tensor");
        let family = Atom::var(symbol!("native_payload_family"));
        let other = Atom::var(symbol!("native_payload_other"));
        let replacement = Atom::var(symbol!("native_payload_replacement"));
        for payload in [Atom::num(1), Atom::var(symbol!("native_payload_label"))] {
            for [source, attached, target] in [
                [
                    mink.to_symbolic([payload.clone()]),
                    mink.to_symbolic([other.clone()]),
                    mink.to_symbolic([replacement.clone()]),
                ],
                [
                    function!(S.tensor_index, &family, &payload, 0),
                    function!(S.tensor_index, &family, &other, 0),
                    function!(S.tensor_index, &family, &replacement, 0),
                ],
            ] {
                let input = function!(S.g, &source, &target)
                    * function!(tensor, &payload, &source, &attached)
                    * function!(S.k, &payload, &attached);
                let expected = function!(tensor, &payload, &target, &attached)
                    * function!(S.k, &payload, &attached);
                let parsed = LorentzTensor::parse(input.as_view(), &Atom::num(4)).unwrap();
                assert_eq!(parsed.expression, expected);
                assert!(!parsed.is_scalar());
            }
        }
    }

    #[test]
    fn opaque_tensor_slots_validate_factorized_production_sums() {
        let _ = &*S;
        let dimension = Atom::num(4);
        let input = vk_parse!(
            "(a+b)*(c+d)*((tensor(gamma(mu),mu)*k(1,mu)-tensor(gamma(nu),nu)*k(1,nu))*k(1,rho)+tensor(gamma(rho),rho)*dot(k(1),k(1)))"
        ).unwrap();
        let parsed = LorentzTensor::parse(input.as_view(), &dimension).unwrap();
        assert_eq!(parsed.expression, input);
        assert!(!parsed.is_scalar());
        let input = vk_parse!("tensor(gamma(mu),mu)*(k(1,mu)+p(1,mu))").unwrap();
        let parsed = LorentzTensor::parse(input.as_view(), &dimension).unwrap();
        assert_eq!(parsed.expression, input);
        assert!(parsed.is_scalar());
        let invalid = vk_parse!("tensor(gamma(mu),mu)+tensor(gamma(nu),nu)").unwrap();
        assert!(LorentzTensor::parse(invalid.as_view(), &dimension).is_err());
        let hidden_loop = vk_parse!("tensor(gamma(k(1,mu)),mu)").unwrap();
        assert!(LorentzTensor::parse(hidden_loop.as_view(), &dimension).is_err());
    }

    #[test]
    fn metrics_rename_only_declared_complete_lorentz_slots() {
        let _ = &*S;
        let input = vk_parse!(
            "g(mink(D,a),mink(D,c))*tensor(gamma(bis(4,a),bis(4,b),mink(D,a)),mink(D,a))"
        )
        .unwrap();
        let expected = vk_parse!("tensor(gamma(bis(4,a),bis(4,b),mink(D,c)),mink(D,c))").unwrap();
        let parsed = LorentzTensor::parse(input.as_view(), &Atom::num(4)).unwrap();
        assert_eq!(parsed.expression, expected);
        // The bispinor dummy named a is independent of the Minkowski slot a.
        assert_eq!(
            LorentzTensor::parse(parsed.expression.as_view(), &Atom::num(4))
                .unwrap()
                .expression,
            expected,
        );
    }
}
