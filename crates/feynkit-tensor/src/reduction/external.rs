//! Covariant reduction by separating the external span from its orthogonal
//! complement. Only the complement is rotationally averaged. Scalar products
//! with basis momenta remain numerator invariants for subsequent IBP reduction.

use super::{
    Outside, ProjectedTerm, TensorMonomial, TensorReducer, TensorReductionError, dot,
    indexed_vector, outside_pair, vector_with_representation,
};
use std::collections::HashMap;
use symbolica::{
    atom::{Atom, AtomCore, AtomView},
    symbol,
};

pub(super) struct ExternalProjector {
    basis: Vec<Atom>,
    inverse: Vec<Atom>,
}

fn basis_for_outside(basis_vector: &Atom, side: &Outside) -> Atom {
    if let Outside::Vector(vector) = side
        && let AtomView::Fun(function) = vector.as_view()
        && let Some(representation @ AtomView::Fun(_)) = function.iter().last()
    {
        return vector_with_representation(basis_vector, &representation.to_owned());
    }
    basis_vector.clone()
}

impl ExternalProjector {
    fn parallel_pair(&self, left: &Outside, right: &Outside) -> Atom {
        let mut result = Atom::Zero;
        for (i, p) in self.basis.iter().enumerate() {
            for (j, q) in self.basis.iter().enumerate() {
                result += outside_pair(left, &Outside::Vector(basis_for_outside(p, left)))
                    * &self.inverse[i * self.basis.len() + j]
                    * outside_pair(&Outside::Vector(basis_for_outside(q, right)), right);
            }
        }
        result.together()
    }
}

impl TensorReducer {
    pub(super) fn external_projector(
        &self,
    ) -> Result<Option<ExternalProjector>, TensorReductionError> {
        if self.external_vectors.is_empty() {
            return Ok(None);
        }
        let basis = self.external_vectors.iter().cloned().collect::<Vec<_>>();
        if let Ok(cardinality) = usize::try_from(self.cardinality.as_view())
            && basis.len() > cardinality
        {
            return Err(TensorReductionError::ExternalGram(
                "more basis vectors than Lorentz dimensions".into(),
            ));
        }
        let probe_index = symbol!("FeynKit::ExternalBasisProbeIndex").to_atom();
        for vector in &basis {
            let indexed = indexed_vector(vector, &probe_index);
            let valid = self
                .indexed_vector(indexed.as_view())?
                .is_some_and(|parsed| parsed.compact == *vector);
            if !valid {
                return Err(TensorReductionError::InvalidExternalVector(vector.clone()));
            }
        }
        let variables = (0..basis.len())
            .map(|i| symbol!(&format!("FeynKit::GramCoefficient{i}")).to_atom())
            .collect::<Vec<_>>();
        let equations = basis
            .iter()
            .map(|p| {
                basis
                    .iter()
                    .zip(&variables)
                    .map(|(q, x)| dot(p, q) * x)
                    .sum::<Atom>()
            })
            .collect::<Vec<_>>();
        let (matrix, _) = Atom::system_to_matrix::<u16, _, _>(&equations, &variables)
            .map_err(|error| TensorReductionError::ExternalGram(error.to_string()))?;
        let inverse = matrix
            .inv()
            .map_err(|error| TensorReductionError::ExternalGram(error.to_string()))?
            .into_vec()
            .into_iter()
            .map(|value| value.to_expression())
            .collect();
        Ok(Some(ExternalProjector { basis, inverse }))
    }

    pub(super) fn reduce_external_monomial(
        &self,
        monomial: TensorMonomial,
        projector: &ExternalProjector,
    ) -> Result<Vec<ProjectedTerm>, TensorReductionError> {
        if monomial.integrated.is_empty() {
            return self.reduce_monomial(monomial);
        }
        let mut transverse_pairs = HashMap::new();
        for vectors in [
            monomial
                .integrated
                .iter()
                .cloned()
                .map(Outside::Vector)
                .collect::<Vec<_>>(),
            monomial.outside.clone(),
        ] {
            for (i, left) in vectors.iter().enumerate() {
                for right in &vectors[i..] {
                    let pair = outside_pair(left, right);
                    let transverse = (&pair - projector.parallel_pair(left, right)).together();
                    transverse_pairs.insert(pair, transverse);
                }
            }
        }
        // Keep longitudinal factors unexpanded. The same configured budget
        // limits intermediate assignments and the final projector terms.
        let transverse_cardinality = &self.cardinality - Atom::num(projector.basis.len());
        let mut assignments = vec![(Atom::one(), Vec::new(), Vec::new())];
        for (integrated, outside) in monomial.integrated.iter().zip(&monomial.outside) {
            let parallel = projector.parallel_pair(&Outside::Vector(integrated.clone()), outside);
            let transverse_is_zero = transverse_cardinality.is_zero()
                || matches!(outside, Outside::Vector(vector) if self.is_external(vector));
            let mut next = Vec::new();
            for (factor, integrated_terms, outside_terms) in assignments {
                if !parallel.is_zero() {
                    next.push((
                        &factor * &parallel,
                        integrated_terms.clone(),
                        outside_terms.clone(),
                    ));
                }
                if !transverse_is_zero {
                    let mut integrated_terms = integrated_terms;
                    let mut outside_terms = outside_terms;
                    integrated_terms.push(integrated.clone());
                    outside_terms.push(outside.clone());
                    next.push((factor, integrated_terms, outside_terms));
                }
                if next.len() > self.output_term_limit {
                    return Err(TensorReductionError::OutputLimit {
                        terms: next.len(),
                        limit: self.output_term_limit,
                    });
                }
            }
            assignments = next;
        }
        let mut transverse_reducer = self.clone();
        // Slots keep their dimension; only the averaged coordinates shrink.
        transverse_reducer.cardinality = transverse_cardinality;
        let mut result = Vec::new();
        for (parallel, integrated, outside) in assignments {
            if integrated.len() % 2 == 1 {
                continue;
            }
            let terms = transverse_reducer.reduce_monomial(TensorMonomial {
                scalar: Atom::one(),
                integrated,
                outside,
            })?;
            for term in terms {
                let transverse = term.tensor.replace_map(|view, _, output| {
                    if let Some(value) = transverse_pairs.get(&view.to_owned()) {
                        **output = value.clone();
                    }
                });
                let tensor = &monomial.scalar * &parallel * transverse;
                if !tensor.is_zero() {
                    result.push(ProjectedTerm {
                        coefficient: term.coefficient,
                        tensor,
                        // The invariants now contain longitudinal subtractions,
                        // so vacuum contraction-orbit metadata does not apply.
                        integrated_orbit: None,
                        projector_orbit: None,
                    });
                }
                if result.len() > self.output_term_limit {
                    return Err(TensorReductionError::OutputLimit {
                        terms: result.len(),
                        limit: self.output_term_limit,
                    });
                }
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::tensor::SymbolicTensor;
    use spenso::network::library::symbolic::ETS;
    use spenso::structure::dimension::Dimension;
    use spenso::structure::partial::PartialStructureExt;
    use spenso::structure::representation::{Minkowski, RepName};
    use spenso::vector_symbol;
    use symbolica::function;

    #[test]
    fn one_external_direction_rank_one_and_mixed_rank_two() {
        let d = symbol!("external_test::D");
        let rep = Minkowski {}.new_rep(d);
        let [k, q, p] = [
            spenso::vector_symbol!("external_test::k"),
            spenso::vector_symbol!("external_test::q"),
            spenso::vector_symbol!("external_test::p"),
        ]
        .map(|head| rep.vector(head.to_atom().as_view(), []));
        let [mu, nu] = [
            symbol!("external_test::mu").to_atom(),
            symbol!("external_test::nu").to_atom(),
        ];
        let [km, qn, pm, pn] = [
            indexed_vector(&k, &mu),
            indexed_vector(&q, &nu),
            indexed_vector(&p, &mu),
            indexed_vector(&p, &nu),
        ];
        let reducer = TensorReducer::new(d.to_atom())
            .with_integrated_vector(k.clone())
            .unwrap()
            .with_integrated_vector(q.clone())
            .unwrap()
            .with_external_vector(p.clone())
            .unwrap();
        let rank_one = reducer
            .reduce(&SymbolicTensor::infer((km.as_view()).to_owned()).unwrap())
            .unwrap()
            .into_expression()
            .unwrap()
            .into_expression();
        assert!(
            (rank_one - dot(&k, &p) / dot(&p, &p) * &pm)
                .together()
                .is_zero()
        );
        let rank_two = reducer
            .reduce(&SymbolicTensor::infer(((&km * &qn).as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(!rank_two.is_fully_contracted());
        let transverse_metric =
            function!(ETS.metric, rep.pattern(mu), rep.pattern(nu)) - &pm * &pn / dot(&p, &p);
        let expected = (dot(&k, &q) - dot(&k, &p) * dot(&q, &p) / dot(&p, &p)) / (d.to_atom() - 1)
            * transverse_metric
            + dot(&k, &p) * dot(&q, &p) / dot(&p, &p).pow(2) * pm * pn;
        assert!(
            (rank_two.into_expression().unwrap().into_expression() - expected)
                .together()
                .is_zero()
        );
    }

    #[test]
    fn rank_three_reuses_transverse_vacuum_moments() {
        let d = symbol!("external_rank3::D");
        let rep = Minkowski {}.new_rep(d);
        let [k, p, r] = [
            spenso::vector_symbol!("external_rank3::k"),
            spenso::vector_symbol!("external_rank3::p"),
            spenso::vector_symbol!("external_rank3::r"),
        ]
        .map(|head| rep.vector(head.to_atom().as_view(), []));
        let reducer = TensorReducer::new(d.to_atom())
            .with_integrated_vector(k.clone())
            .unwrap()
            .with_external_vector(p.clone())
            .unwrap();
        let mut numerator = Atom::one();
        for name in [
            "external_rank3::mu",
            "external_rank3::nu",
            "external_rank3::rho",
        ] {
            let index = symbol!(name).to_atom();
            numerator *= indexed_vector(&k, &index) * indexed_vector(&r, &index);
        }
        let longitudinal = dot(&k, &p) * dot(&r, &p) / dot(&p, &p);
        let transverse = (dot(&k, &k) - dot(&k, &p).pow(2) / dot(&p, &p))
            * (dot(&r, &r) - dot(&r, &p).pow(2) / dot(&p, &p));
        let expected = longitudinal.clone().pow(3)
            + Atom::num(3) * longitudinal * transverse / (d.to_atom() - 1);
        let result = reducer
            .reduce(&SymbolicTensor::infer((numerator.as_view()).to_owned()).unwrap())
            .unwrap();
        assert!(result.is_fully_contracted());
        assert!(
            (result.into_expression().unwrap().into_expression() - expected)
                .together()
                .is_zero()
        );
    }

    #[test]
    fn two_direction_gram_inverse_and_full_span() {
        let rep = Minkowski {}.new_rep(2);
        let [k, p, r] = [
            spenso::vector_symbol!("external_full::k"),
            spenso::vector_symbol!("external_full::p"),
            spenso::vector_symbol!("external_full::r"),
        ]
        .map(|head| rep.vector(head.to_atom().as_view(), []));
        let mu = symbol!("external_full::mu").to_atom();
        let nu = symbol!("external_full::nu").to_atom();
        let reducer = TensorReducer::new(Atom::num(2))
            .with_integrated_vector(k.clone())
            .unwrap()
            .with_external_vector(p.clone())
            .unwrap()
            .with_external_vector(r.clone())
            .unwrap();
        let determinant = dot(&p, &p) * dot(&r, &r) - dot(&p, &r).pow(2);
        let parallel = |index: &Atom| {
            ((dot(&k, &p) * dot(&r, &r) - dot(&k, &r) * dot(&p, &r)) * indexed_vector(&p, index)
                + (dot(&k, &r) * dot(&p, &p) - dot(&k, &p) * dot(&p, &r))
                    * indexed_vector(&r, index))
                / &determinant
        };
        let numerator = indexed_vector(&k, &mu) * indexed_vector(&k, &nu);
        let result = reducer
            .reduce(&SymbolicTensor::infer((numerator.as_view()).to_owned()).unwrap())
            .unwrap()
            .into_expression()
            .unwrap()
            .into_expression();
        assert!(
            (result - parallel(&mu) * parallel(&nu))
                .together()
                .is_zero()
        );
        let too_many = reducer.with_external_vector(k.clone()).unwrap();
        assert!(matches!(
            too_many.reduce(&SymbolicTensor::infer((numerator.as_view()).to_owned()).unwrap()),
            Err(TensorReductionError::ExternalGram(_))
        ));
    }

    #[test]
    fn sliced_dimensions_project_over_the_transverse_slice_length() {
        let d = symbol!("external_slice::D");
        let root = Dimension::from(d);
        let extra_length = d.to_atom() - Atom::num(4);
        let [mu, nu] = [
            symbol!("external_slice::mu").to_atom(),
            symbol!("external_slice::nu").to_atom(),
        ];
        for (slice, length) in [
            (root.slice(0, 4).unwrap(), Atom::num(4)),
            (
                root.slice(4, Dimension::try_from(extra_length.as_view()).unwrap())
                    .unwrap(),
                extra_length.clone(),
            ),
        ] {
            assert!(matches!(slice, Dimension::Slice(_)));
            let rep = Minkowski {}.new_rep(slice);
            let [k, q, p] = [
                vector_symbol!("external_slice::k"),
                vector_symbol!("external_slice::q"),
                vector_symbol!("external_slice::p"),
            ]
            .map(|head| rep.vector(head.to_atom().as_view(), []));
            let [km, qn, pm, pn] = [
                indexed_vector(&k, &mu),
                indexed_vector(&q, &nu),
                indexed_vector(&p, &mu),
                indexed_vector(&p, &nu),
            ];
            let reducer = TensorReducer::new(slice.to_symbolic())
                .with_integrated_vector(k.clone())
                .unwrap()
                .with_integrated_vector(q.clone())
                .unwrap()
                .with_external_vector(p.clone())
                .unwrap();
            let source = SymbolicTensor::infer(&km * &qn).unwrap();
            let rank_two = reducer.reduce(&source).unwrap().into_expression().unwrap();
            assert_eq!(
                rank_two.structure().logical_slots(),
                source.structure().logical_slots()
            );
            let transverse_metric =
                function!(ETS.metric, rep.pattern(&mu), rep.pattern(&nu)) - &pm * &pn / dot(&p, &p);
            // One external direction leaves `length - 1` transverse coordinates,
            // 3 for `slice(D, 0, 4)`.
            let expected = (dot(&k, &q) - dot(&k, &p) * dot(&q, &p) / dot(&p, &p))
                / (&length - Atom::num(1))
                * transverse_metric
                + dot(&k, &p) * dot(&q, &p) / dot(&p, &p).pow(2) * pm * pn;
            assert!((rank_two.into_expression() - expected).together().is_zero());
        }

        // `slice(D, 0, 4)` has four coordinates, so five basis vectors cannot be independent.
        let rep = Minkowski {}.new_rep(root.slice(0, 4).unwrap());
        let [k, p0, p1, p2, p3, p4] = [
            vector_symbol!("external_slice::k"),
            vector_symbol!("external_slice::p0"),
            vector_symbol!("external_slice::p1"),
            vector_symbol!("external_slice::p2"),
            vector_symbol!("external_slice::p3"),
            vector_symbol!("external_slice::p4"),
        ]
        .map(|head| rep.vector(head.to_atom().as_view(), []));
        let reducer = [p0, p1, p2, p3, p4].into_iter().fold(
            TensorReducer::new(rep.dim.to_symbolic())
                .with_integrated_vector(k.clone())
                .unwrap(),
            |reducer, external| reducer.with_external_vector(external).unwrap(),
        );
        let numerator = indexed_vector(&k, &mu) * indexed_vector(&k, &nu);
        assert!(matches!(
            reducer.reduce(&SymbolicTensor::infer(numerator).unwrap()),
            Err(TensorReductionError::ExternalGram(message))
                if message.contains("more basis vectors")
        ));
    }
}
