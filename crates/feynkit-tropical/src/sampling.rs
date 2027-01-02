use itertools::{Itertools, izip};
use thiserror::Error;

use super::TropicalSubgraphTable;
use crate::float::{MomTropFloat, is_finite};
use crate::gamma::{GammaError, inverse_gamma_lr};
use crate::matrix::{MatrixError, SquareMatrix};
use crate::mimic_rng::MimicRng;
use crate::vector::Vector;
use crate::{Metadata, TropicalSampleResult, TropicalSamplingSettings};

fn box_muller<T: MomTropFloat>(x1: &T, x2: &T) -> (T, T) {
    let r = (-x1.from_isize(2) * x1.ln()).sqrt();
    let theta = x1.from_isize(2) * x1.PI() * x2;
    (theta.cos() * &r, theta.sin() * &r)
}

/// Error type for when a sample point cannot be generated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Error)]
pub enum SamplingError {
    /// The matrix L could not be decomposed.
    #[error(transparent)]
    MatrixError(#[from] MatrixError),
    /// The parameter lambda could not be sampled.
    #[error(transparent)]
    GammaError(#[from] GammaError),
    /// The number of unit hypercube coordinates differs from the sampler's dimension.
    #[error("expected {expected} unit hypercube coordinates, but received {actual}")]
    WrongNumberOfCoordinates {
        /// Dimension of the unit hypercube.
        expected: usize,
        /// Number of coordinates received.
        actual: usize,
    },
    /// A coordinate is not strictly between zero and one.
    #[error("unit hypercube coordinate {index} is not strictly between zero and one")]
    CoordinateOutOfRange {
        /// Position of the coordinate in the sample point.
        index: usize,
    },
    /// The random number generator only returned variates on the boundary of the unit hypercube.
    #[error("the random number generator returns no variates strictly between zero and one")]
    DegenerateRng,
    /// The number of masses and shifts differs from the number of edges.
    #[error("expected a mass and a shift for each of {expected} edges, but received {actual}")]
    WrongNumberOfEdges {
        /// Number of edges of the sampler's graph.
        expected: usize,
        /// Number of edge data entries received.
        actual: usize,
    },
    /// The forced sector does not list every edge of the graph exactly once.
    #[error("the forced sector is not a permutation of the edges")]
    InvalidSector,
    /// A loop momentum or the Jacobian is infinite or NaN.
    #[error("the loop momenta or the Jacobian of the sample are not finite")]
    NonFiniteSample,
}

/// Whether `x` can be used as a unit hypercube coordinate. The boundary has measure zero, and
/// the Box-Muller transform and the quantiles of lambda diverge there. Rejects NaN.
pub fn is_in_open_unit_interval<T: MomTropFloat>(x: &T) -> bool {
    x > &x.zero() && x < &x.one()
}

/// Check that `edge_data` has one entry for each edge of the sampler's graph.
pub fn check_edge_data<E>(
    tropical_subgraph_table: &TropicalSubgraphTable,
    edge_data: &[E],
) -> Result<(), SamplingError> {
    let expected = tropical_subgraph_table.tropical_graph.topology.len();
    if edge_data.len() == expected {
        Ok(())
    } else {
        Err(SamplingError::WrongNumberOfEdges {
            expected,
            actual: edge_data.len(),
        })
    }
}

fn check_x_space_point<T: MomTropFloat>(
    tropical_subgraph_table: &TropicalSubgraphTable,
    x_space_point: &[T],
) -> Result<(), SamplingError> {
    let expected = tropical_subgraph_table.get_num_variables();
    if x_space_point.len() != expected {
        return Err(SamplingError::WrongNumberOfCoordinates {
            expected,
            actual: x_space_point.len(),
        });
    }

    match x_space_point
        .iter()
        .position(|x| !is_in_open_unit_interval(x))
    {
        Some(index) => Err(SamplingError::CoordinateOutOfRange { index }),
        None => Ok(()),
    }
}

fn check_sector(
    tropical_subgraph_table: &TropicalSubgraphTable,
    sector: &[usize],
) -> Result<(), SamplingError> {
    let num_edges = tropical_subgraph_table.tropical_graph.topology.len();
    if sector.len() == num_edges && (0..num_edges).all(|edge| sector.contains(&edge)) {
        Ok(())
    } else {
        Err(SamplingError::InvalidSector)
    }
}

pub fn sample<T: MomTropFloat, const D: usize>(
    tropical_subgraph_table: &TropicalSubgraphTable,
    x_space_point: &[T],
    loop_signature: &[Vec<isize>],
    edge_data: &[(Option<T>, Vector<T, D>)],
    settings: &TropicalSamplingSettings,
    force_sector: Option<&[usize]>,
) -> Result<TropicalSampleResult<T, D>, SamplingError> {
    check_x_space_point(tropical_subgraph_table, x_space_point)?;
    check_edge_data(tropical_subgraph_table, edge_data)?;
    if let Some(sector) = force_sector {
        check_sector(tropical_subgraph_table, sector)?;
    }

    let num_loops = tropical_subgraph_table.tropical_graph.num_loops;

    let mut mimic_rng = MimicRng::new(x_space_point);
    let const_builder = mimic_rng.zero();

    let permatuhedral_sample = if let Some(sector) = force_sector {
        sample_feynman_parameters_in_sector(
            tropical_subgraph_table,
            sector,
            &mut mimic_rng,
            settings,
        )
    } else {
        permatuhedral_sampling(tropical_subgraph_table, &mut mimic_rng, settings)
    };

    let l_matrix = compute_l_matrix(&permatuhedral_sample.x, loop_signature);
    let decomposed_l_matrix = l_matrix.decompose_for_tropical(settings)?;

    let lambda = inverse_gamma_lr(
        &const_builder.from_f64(tropical_subgraph_table.tropical_graph.dod),
        mimic_rng.get_random_number(Some("sample lambda")),
        50,
        &const_builder.from_f64(5.0),
    )?;

    if settings.print_debug_info {
        println!("lambda: {:?}", lambda);
    }

    let (edge_masses, edge_shifts): (Vec<T>, Vec<&Vector<T, D>>) = edge_data
        .iter()
        .map(|(option_mass, edge_shift)| {
            if let Some(mass) = option_mass {
                (mass.clone(), edge_shift)
            } else {
                (const_builder.zero(), edge_shift)
            }
        })
        .unzip();

    let q_vectors = sample_q_vectors(&mut mimic_rng, tropical_subgraph_table.dimension, num_loops);
    let u_vectors = compute_u_vectors(&permatuhedral_sample.x, loop_signature, &edge_shifts);

    let v_polynomial = compute_v_polynomial(
        &permatuhedral_sample.x,
        &u_vectors,
        &decomposed_l_matrix.inverse,
        &edge_shifts,
        &edge_masses,
    );

    let loop_momenta = compute_loop_momenta(
        &v_polynomial,
        &lambda,
        &decomposed_l_matrix.q_transposed_inverse,
        &q_vectors,
        &decomposed_l_matrix.inverse,
        &u_vectors,
    );

    if settings.print_debug_info {
        println!("v: {:?}", v_polynomial);
        println!("u: {:?}", decomposed_l_matrix.determinant);
    }

    let u_trop = permatuhedral_sample.u_trop;
    let v_trop = permatuhedral_sample.v_trop;
    let u = &decomposed_l_matrix.determinant;
    let v = v_polynomial;

    let jacobian = (u_trop.ref_div(u))
        .powf(&const_builder.from_f64(tropical_subgraph_table.dimension as f64 / 2.0))
        * (v_trop.ref_div(&v))
            .powf(&const_builder.from_f64(tropical_subgraph_table.tropical_graph.dod))
        * const_builder.from_f64(tropical_subgraph_table.cached_factor);

    let are_momenta_finite = loop_momenta
        .iter()
        .all(|momentum| (0..D).all(|component| is_finite(&momentum[component])));
    if !(are_momenta_finite && is_finite(&jacobian)) {
        return Err(SamplingError::NonFiniteSample);
    }

    let metadata = if settings.return_metadata {
        Some(Metadata {
            l_matrix,
            q_vectors,
            lambda,
            shift: compute_only_shift(&decomposed_l_matrix.inverse, &u_vectors),
            decomposition_result: decomposed_l_matrix.clone(),
            u_vectors,
        })
    } else {
        None
    };

    Ok(TropicalSampleResult {
        loop_momenta,
        u_trop,
        v_trop,
        u: decomposed_l_matrix.determinant,
        v,
        jacobian,
        metadata,
    })
}

struct PermatuhedralSamplingResult<T: MomTropFloat> {
    x: Vec<T>,
    u_trop: T,
    v_trop: T,
}

fn sample_feynman_parameters_in_sector<T: MomTropFloat>(
    tropical_subgraph_table: &TropicalSubgraphTable,
    sector: &[usize],
    rng: &mut MimicRng<T>,
    settings: &TropicalSamplingSettings,
) -> PermatuhedralSamplingResult<T> {
    let mut kappa = rng.one();
    let mut x_vec = vec![rng.zero(); tropical_subgraph_table.tropical_graph.topology.len()];
    let mut u_trop = rng.one();
    let mut v_trop = rng.one();

    let mut graph = tropical_subgraph_table
        .tropical_graph
        .get_full_subgraph_id();

    for &edge_id in sector.iter() {
        let graph_without_edge = graph.pop_edge(edge_id);
        x_vec[edge_id] = kappa.clone();

        if tropical_subgraph_table.table[graph.get_id()].mass_momentum_spanning
            && !tropical_subgraph_table.table[graph_without_edge.get_id()].mass_momentum_spanning
        {
            v_trop = x_vec[edge_id].clone();
        }

        if tropical_subgraph_table.table[graph_without_edge.get_id()].loop_number
            < tropical_subgraph_table.table[graph.get_id()].loop_number
        {
            u_trop *= &x_vec[edge_id];
        }

        graph = graph_without_edge;
        if graph.is_empty() {
            break;
        }

        let xi = rng.get_random_number(Some("sample xi"));
        kappa *= &xi.powf(
            &xi.from_f64(tropical_subgraph_table.table[graph.get_id()].generalized_dod)
                .inv(),
        );
    }

    let xi_trop = u_trop.ref_mul(&v_trop);

    // perform rescaling for numerical stability
    let target = u_trop.powf(&xi_trop.from_f64(-(tropical_subgraph_table.dimension as f64 / 2.0)))
        * (u_trop.ref_div(&xi_trop))
            .powf(&xi_trop.from_f64(tropical_subgraph_table.tropical_graph.dod));

    let loop_number = tropical_subgraph_table.table.last().unwrap().loop_number;
    let scaling = target.powf(
        &xi_trop
            .from_f64(
                tropical_subgraph_table.dimension as f64 / 2.0 * loop_number as f64
                    + tropical_subgraph_table.tropical_graph.dod,
            )
            .inv(),
    );

    if settings.print_debug_info {
        println!("feynman parameters before rescaling: {:?}", x_vec);
    }

    x_vec.iter_mut().for_each(|x| *x *= &scaling);

    if settings.print_debug_info {
        println!("sampled feynman parameters: {:?}", x_vec);
        println!("u_trop before rescaling: {:?}", u_trop);
        println!("v_trop before rescaling: {:?}", v_trop);
    }

    u_trop = u_trop.one();
    v_trop = v_trop.one();

    PermatuhedralSamplingResult {
        x: x_vec,
        u_trop,
        v_trop,
    }
}

/// This function returns the feynman parameters for a given graph and sample point, it also computes u_trop and v_trop.
/// A rescaling is performed for numerical stability, with this rescaling u_trop and v_trop always evaluate to 1.
#[inline]
fn permatuhedral_sampling<T: MomTropFloat>(
    tropical_subgraph_table: &TropicalSubgraphTable,
    rng: &mut MimicRng<T>,
    settings: &TropicalSamplingSettings,
) -> PermatuhedralSamplingResult<T> {
    let mut graph = tropical_subgraph_table
        .tropical_graph
        .get_full_subgraph_id();

    let mut sector = Vec::with_capacity(tropical_subgraph_table.tropical_graph.topology.len());
    while !graph.is_empty() {
        let (edge, graph_without_edge) = if graph.has_one_edge() {
            let edge = graph
                .contains_edges()
                .next()
                .unwrap_or_else(|| unreachable!());
            let graph_without_edge = graph.pop_edge(edge);
            (edge, graph_without_edge)
        } else {
            tropical_subgraph_table.sample_edge(rng.get_random_number(Some("sample_edge")), &graph)
        };

        sector.push(edge);
        graph = graph_without_edge;
    }

    sample_feynman_parameters_in_sector(tropical_subgraph_table, &sector, rng, settings)
}

/// Compute the L x L matrix from the feynman parameters and the signature matrix
#[inline]
fn compute_l_matrix<T: MomTropFloat>(
    x_vec: &[T],
    signature_matrix: &[Vec<isize>],
) -> SquareMatrix<T> {
    let num_edges = signature_matrix.len();
    let num_loops = signature_matrix[0].len();

    let mut temp_l_matrix = SquareMatrix::new_zeros_from_num(&x_vec[0], num_loops);

    for i in 0..num_loops {
        for j in i..num_loops {
            for e in 0..num_edges {
                let add = x_vec[e].from_isize(signature_matrix[e][i] * signature_matrix[e][j])
                    * &x_vec[e];
                if i == j {
                    temp_l_matrix[(i, j)] += &add;
                } else {
                    temp_l_matrix[(i, j)] += &add;
                    temp_l_matrix[(j, i)] += &add;
                }
            }
        }
    }

    temp_l_matrix
}

/// Sample Gaussian distributed vectors, using the Box-Muller transform
#[inline]
fn sample_q_vectors<T: MomTropFloat, const D: usize>(
    rng: &mut MimicRng<T>,
    dimension: usize,
    num_loops: usize,
) -> Vec<Vector<T, D>> {
    let token = Some("box muller");
    let num_variables = dimension * num_loops;

    let builder = rng.zero();

    let num_uniform_variables = num_variables + num_variables % 2;
    let mut gaussians = (0..num_uniform_variables / 2).flat_map(|_| {
        let (box_muller_1, box_muller_2) =
            box_muller(rng.get_random_number(token), rng.get_random_number(token));

        [box_muller_1, box_muller_2]
    });

    let mut res = Vec::with_capacity(num_loops);

    for _ in 0..num_loops {
        let mut vec = Vector::<T, D>::new_from_num(&builder);
        for i in 0..D {
            vec[i] = gaussians.next().unwrap_or_else(|| unreachable!());
        }
        res.push(vec);
    }

    res
}

/// Compute the vectors u, according to the formula in the notes
#[inline]
fn compute_u_vectors<T: MomTropFloat, const D: usize>(
    x_vec: &[T],
    signature_marix: &[Vec<isize>],
    edge_shifts: &[&Vector<T, D>],
) -> Vec<Vector<T, D>> {
    let num_loops = signature_marix[0].len();
    let num_edges = signature_marix.len();
    let const_builder = &x_vec[0];

    (0..num_loops)
        .map(|l| {
            (0..num_edges).fold(
                Vector::new_from_num(const_builder),
                |acc: Vector<T, D>, e| {
                    &acc + &(edge_shifts[e]
                        * (const_builder.from_isize(signature_marix[e][l]) * &x_vec[e]))
                },
            )
        })
        .collect_vec()
}

/// Compute the polynomial v, according to the formula in the notes
#[inline]
fn compute_v_polynomial<T: MomTropFloat, const D: usize>(
    x_vec: &[T],
    u_vectors: &[Vector<T, D>],
    inverse_l: &SquareMatrix<T>,
    edge_shifts: &[&Vector<T, D>],
    edge_masses: &[T],
) -> T {
    let num_loops = inverse_l.get_dim();
    let const_builder = &x_vec[0];

    let mut res = izip!(x_vec, edge_masses, edge_shifts)
        .map(|(x_e, mass, shift)| (mass.ref_mul(mass) + shift.squared()) * x_e)
        .fold(const_builder.zero(), |acc, x| acc + x);

    for l in 0..num_loops {
        res -= &(u_vectors[l].squared() * &inverse_l[(l, l)]);
    }

    for i in 0..num_loops {
        for j in i + 1..num_loops {
            res -= &(const_builder.from_isize(2)
                * u_vectors[i].dot(&u_vectors[j])
                * &inverse_l[(i, j)]);
        }
    }

    res
}

/// Compute the loop momenta, according to the formula in the notes
#[inline]
fn compute_loop_momenta<T: MomTropFloat, const D: usize>(
    v: &T,
    lambda: &T,
    q_t_inverse: &SquareMatrix<T>,
    q_vectors: &[Vector<T, D>],
    l_inverse: &SquareMatrix<T>,
    u_vectors: &[Vector<T, D>],
) -> Vec<Vector<T, D>> {
    let num_loops = q_t_inverse.get_dim();
    // For small `lambda`, sqrt(v / (2 lambda)) can overflow although its products with the Gaussian
    // variates do not. For small `v`, products without sqrt(1 / (2 lambda)) can underflow.
    let sqrt_v = v.sqrt();
    let inverse_width = (lambda.from_isize(2) * lambda).sqrt().inv();

    (0..num_loops)
        .map(|l| {
            let (raw_gaussian, shift) = q_vectors.iter().zip(u_vectors.iter()).enumerate().fold(
                (q_vectors[0].new(), q_vectors[0].new()),
                |(gaussian, shift), (l_prime, (q, u))| {
                    let q_part: Vector<T, D> = q * &q_t_inverse[(l, l_prime)];
                    let u_part: Vector<T, D> = u * &l_inverse[(l, l_prime)];

                    (&gaussian + &q_part, &shift + &u_part)
                },
            );

            let mut gaussian = q_vectors[0].new();
            for component in 0..D {
                gaussian[component] =
                    balanced_product([&raw_gaussian[component], &sqrt_v, &inverse_width]);
            }

            &gaussian - &shift
        })
        .collect_vec()
}

/// Multiply `factors` in an order whose intermediate results only overflow or underflow if the
/// product does.
///
/// Factors below and above one are applied in turn, so that the intermediate results stay within the
/// range of the factors until only one kind is left. From then on, they approach the product
/// monotonically.
#[inline]
fn balanced_product<T: MomTropFloat, const N: usize>(factors: [&T; N]) -> T {
    let one = factors[0].one();
    let is_large = |factor: &&&T| factor.abs() > one;
    let mut large = factors.iter().filter(is_large);
    let mut small = factors.iter().filter(|factor| !is_large(factor));

    let mut product = one.clone();
    while let Some(factor) = if product.abs() > one {
        small.next().or_else(|| large.next())
    } else {
        large.next().or_else(|| small.next())
    } {
        product *= factor;
    }
    product
}

fn compute_only_shift<T: MomTropFloat, const D: usize>(
    l_inverse: &SquareMatrix<T>,
    u_vectors: &[Vector<T, D>],
) -> Vec<Vector<T, D>> {
    let num_loops = l_inverse.get_dim();

    (0..num_loops)
        .map(|l| {
            u_vectors.iter().enumerate().fold(
                Vector::new_from_num(&l_inverse.zero()),
                |acc, (l_prime, u)| {
                    let u_part: Vector<T, D> = u * &l_inverse[(l, l_prime)];
                    &acc + &u_part
                },
            )
        })
        .collect_vec()
}

#[cfg(test)]
mod tests {
    use std::iter::repeat_with;

    use itertools::{Itertools, izip};
    use rand::Rng;
    use rand::rngs::mock::StepRng;

    use super::balanced_product;
    use crate::float::MomTropFloat;
    use crate::test_float::TestFloat;
    use crate::vector::Vector;
    use crate::{
        Edge, Graph, SampleGenerator, SamplingError, TropicalSampleResult,
        TropicalSamplingSettings, assert_approx_eq,
    };

    const NUM_EDGES: usize = 5;
    const NUM_LOOPS: usize = 2;
    const METADATA: TropicalSamplingSettings = TropicalSamplingSettings {
        matrix_stability_test: None,
        print_debug_info: false,
        return_metadata: true,
    };

    fn graph(vertices: &[(u8, u8)]) -> Graph {
        Graph {
            edges: vertices
                .iter()
                .map(|&vertices| Edge {
                    vertices,
                    is_massive: false,
                    weight: 0.7,
                })
                .collect(),
            externals: vec![0, 1],
        }
    }

    fn massive_bubble(weights: [f64; 2]) -> Graph {
        Graph {
            edges: weights
                .iter()
                .map(|&weight| Edge {
                    vertices: (0, 1),
                    is_massive: true,
                    weight,
                })
                .collect(),
            externals: vec![0, 1],
        }
    }

    fn sample_massive_bubble(
        sampler: &SampleGenerator<3>,
        x_space_point: &[f64],
    ) -> Result<TropicalSampleResult<f64, 3>, SamplingError> {
        let edge_data = edge_data(&0.0, 2)
            .into_iter()
            .map(|(_, shift)| (Some(1.0), shift))
            .collect();
        sampler.generate_sample_from_x_space_point(x_space_point, edge_data, &METADATA, None)
    }

    fn double_triangle() -> Graph {
        graph(&[(0, 2), (0, 3), (2, 3), (2, 1), (3, 1)])
    }

    fn double_triangle_signature() -> Vec<Vec<isize>> {
        vec![
            vec![1, 0],
            vec![-1, 0],
            vec![1, -1],
            vec![0, 1],
            vec![0, -1],
        ]
    }

    fn sampler() -> SampleGenerator<3> {
        double_triangle()
            .build_sampler(double_triangle_signature())
            .unwrap()
    }

    fn edge_data<T: MomTropFloat>(builder: &T, len: usize) -> Vec<(Option<T>, Vector<T, 3>)> {
        (0..len)
            .map(|edge| {
                let shift = [0.5, -1.0, 2.0].map(|x| builder.from_f64(x * edge as f64));
                (None, Vector::from_array(shift))
            })
            .collect()
    }

    fn sample_at(
        x_space_point: &[f64],
        num_edges: usize,
        sector: Option<&[usize]>,
    ) -> Result<TropicalSampleResult<f64, 3>, SamplingError> {
        sampler().generate_sample_from_x_space_point(
            x_space_point,
            edge_data(&0.0, num_edges),
            &METADATA,
            sector,
        )
    }

    fn interior_point() -> Vec<f64> {
        (0..sampler().get_dimension())
            .map(|i| (0.37 * (i + 1) as f64).fract())
            .collect()
    }

    fn assert_finite(sample: &TropicalSampleResult<f64, 3>, num_loops: usize) {
        assert!(sample.jacobian.is_finite(), "{sample:?}");
        assert_eq!(sample.loop_momenta.len(), num_loops);
        for momentum in &sample.loop_momenta {
            assert!(
                momentum.get_elements().iter().all(|x| x.is_finite()),
                "{sample:?}"
            );
        }
    }

    #[test]
    fn test_build_sampler_rejects_malformed_loop_signatures() {
        let signature = double_triangle_signature();
        let mut missing_row = signature.clone();
        missing_row.pop();
        let mut additional_row = signature.clone();
        additional_row.push(vec![1, 1]);
        let mut short_row = signature.clone();
        short_row[3].pop();
        let mut long_row = signature.clone();
        long_row[0].push(1);

        for (signature, expected) in [
            (
                vec![],
                "Loop signature has 0 rows, but the graph has 5 edges",
            ),
            (
                missing_row,
                "Loop signature has 4 rows, but the graph has 5 edges",
            ),
            (
                additional_row,
                "Loop signature has 6 rows, but the graph has 5 edges",
            ),
            (
                short_row,
                "Loop signature of edge 3 has 1 entries, but the graph has 2 loops",
            ),
            (
                long_row,
                "Loop signature of edge 0 has 3 entries, but the graph has 2 loops",
            ),
            (
                vec![vec![]; NUM_EDGES],
                "Loop signature of edge 0 has 0 entries, but the graph has 2 loops",
            ),
        ] {
            let error = double_triangle().build_sampler::<3>(signature).unwrap_err();
            assert_eq!(error, expected);
        }
    }

    #[test]
    fn test_build_sampler_rejects_graphs_without_loops() {
        let error = graph(&[(0, 1)])
            .build_sampler::<3>(vec![vec![]])
            .unwrap_err();
        assert_eq!(
            error,
            "Graph has no loops, so there are no loop momenta to sample"
        );
        assert!(graph(&[]).build_sampler::<3>(vec![]).is_err());
    }

    #[test]
    fn test_build_sampler_rejects_zero_dimensions() {
        let error = massive_bubble([0.1, 2.2])
            .build_sampler::<0>(vec![vec![1]; 2])
            .unwrap_err();
        assert_eq!(error, "Loop momenta must have at least one dimension");
    }

    #[test]
    fn test_build_sampler_rejects_normalizations_outside_of_binary64() {
        for weights in [[1.0e-310, 2.0], [2.0, 1.0e-310], [100.0, 100.0]] {
            let error = massive_bubble(weights)
                .build_sampler::<3>(vec![vec![1]; 2])
                .unwrap_err();
            assert!(
                error.contains("not positive and finite"),
                "unexpected error: {error}"
            );
        }
    }

    #[test]
    fn test_largest_coordinate_selects_the_last_sector() {
        // The probabilities of the two sectors add up to less than this coordinate.
        let largest = 1.0 - f64::EPSILON / 2.0;
        let sampler = massive_bubble([0.1, 2.2])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        for first in [largest, 1.0 - f64::EPSILON] {
            let mut point = vec![0.5; sampler.get_dimension()];
            point[0] = first;
            assert_finite(&sample_massive_bubble(&sampler, &point).unwrap(), 1);
        }
    }

    #[test]
    fn test_small_lambda_coordinates_have_finite_loop_momenta() {
        // The degree of divergence is one, so lambda follows the exponential distribution.
        let sampler = massive_bubble([1.0, 1.5])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        assert_eq!(sampler.get_dod(), 1.0);
        let mut point = vec![0.5; sampler.get_dimension()];
        // One coordinate selects the sector and one gives the Feynman parameters.
        point[2] = 1.0e-20;
        let sample = sample_massive_bubble(&sampler, &point).unwrap();
        assert_finite(&sample, 1);
        assert_eq!(sample.metadata.unwrap().lambda, 1.0e-20);
    }

    #[test]
    fn test_smallest_lambda_coordinates_have_finite_loop_momenta() {
        let sampler = massive_bubble([1.0, 1.5])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        let mut point = vec![0.5; sampler.get_dimension()];
        // The ratio of the V polynomial and lambda overflows, but its square root does not.
        point[2] = 1.0e-310;
        let sample = sample_massive_bubble(&sampler, &point).unwrap();
        assert_finite(&sample, 1);
        let largest_component = sample.loop_momenta[0]
            .get_elements()
            .into_iter()
            .fold(0.0, |largest: f64, component| largest.max(component.abs()));
        assert!(
            (1.0e154..1.0e156).contains(&largest_component),
            "{sample:?}"
        );
        assert_eq!(sample.metadata.unwrap().lambda, 1.0e-310);
    }

    #[test]
    fn test_momenta_close_to_the_largest_number_do_not_overflow_intermediates() {
        let sampler = massive_bubble([1.0, 1.5])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        let mut point = vec![0.5; sampler.get_dimension()];
        point[2] = 1.0e-310;
        // With the smaller Gaussian variates, sqrt(v / (2 lambda)) overflows as well.
        for (gaussian, mass, expected) in [
            (0.5, 1.5e153, -1.248_83e308),
            (0.99, 1.0e154, -1.002_52e308),
        ] {
            // The radial coordinates of the two Box-Muller transforms.
            point[3] = gaussian;
            point[5] = gaussian;
            let edge_data = vec![(Some(mass), Vector::new_from_num(&0.0)); 2];
            let sample = sampler
                .generate_sample_from_x_space_point(&point, edge_data, &METADATA, None)
                .unwrap();
            assert_finite(&sample, 1);

            let builder = TestFloat::new(113, 0.0);
            let wide_point = point.iter().map(|&x| builder.from_f64(x)).collect_vec();
            let edge_data = vec![(Some(builder.from_f64(mass)), Vector::new_from_num(&builder)); 2];
            let reference = sampler
                .generate_sample_from_x_space_point(&wide_point, edge_data, &METADATA, None)
                .unwrap();
            let momentum = sample.loop_momenta[0][0];
            assert_approx_eq(&momentum, &expected, &1.0e-5);
            assert_approx_eq(&momentum, &reference.loop_momenta[0][0].to_f64(), &1.0e-14);
        }
    }

    #[test]
    fn test_cancelling_gaussian_terms_do_not_overflow_loop_momenta() {
        let edge = Edge {
            vertices: (0, 1),
            is_massive: true,
            weight: 2.0 / 3.0,
        };
        let sampler = Graph {
            edges: vec![edge; 3],
            externals: vec![0, 1],
        }
        .build_sampler::<1>(vec![vec![-1, 0], vec![0, 1], vec![1, -1]])
        .unwrap();
        // The scaled contributions of the two Gaussian variates to a loop momentum overflow
        // individually, but their sum does not.
        let point = [0.5, 0.5, 0.99, 0.99, 1.0e-310, 0.5, 0.42];
        let mass = 2.5e153;
        let edge_data = vec![(Some(mass), Vector::new_from_num(&0.0)); 3];
        let sample = sampler
            .generate_sample_from_x_space_point(&point, edge_data, &METADATA, None)
            .unwrap();

        let builder = TestFloat::new(160, 0.0);
        let wide_point = point.map(|x| builder.from_f64(x));
        let edge_data = vec![(Some(builder.from_f64(mass)), Vector::new_from_num(&builder)); 3];
        let reference = sampler
            .generate_sample_from_x_space_point(&wide_point, edge_data, &METADATA, None)
            .unwrap();

        for (momentum, reference, expected) in izip!(
            &sample.loop_momenta,
            &reference.loop_momenta,
            [-1.539_800_31e308, 1.413_449_73e308],
        ) {
            assert!(momentum[0].is_finite(), "{sample:?}");
            assert_approx_eq(&momentum[0], &expected, &1.0e-8);
            assert_approx_eq(&momentum[0], &reference[0].to_f64(), &1.0e-13);
        }
    }

    #[test]
    fn test_momenta_do_not_underflow_for_tiny_masses_and_lambda() {
        let sampler = massive_bubble([1.0, 1.5])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        let mut point = vec![0.5; sampler.get_dimension()];
        point[2] = 1.0e-310;
        // The angle of the first Box-Muller transform, which makes the second variate tiny.
        point[4] = 1.0e-180;
        let edge_data = vec![(Some(1.0e-150), Vector::new_from_num(&0.0)); 2];
        let sample = sampler
            .generate_sample_from_x_space_point(&point, edge_data, &METADATA, None)
            .unwrap();
        assert_finite(&sample, 1);
        assert_approx_eq(
            &sample.loop_momenta[0][1],
            &5.231_094_900_251e-175,
            &1.0e-12,
        );
    }

    #[test]
    fn test_balanced_product_only_overflows_or_underflows_with_the_result() {
        for factors in [
            [1.0e-200, 1.0e-200, 1.0e200, 1.0e200],
            [1.0e-300, 1.0e-10, 1.0e150, 1.0e160],
            [-1.0e300, 1.0e-150, 1.0e10, -1.0e-160],
        ] {
            for [a, b, c, d] in factors.iter().permutations(4).map(|permutation| {
                <[&f64; 4]>::try_from(permutation).expect("a permutation has all four factors")
            }) {
                assert_approx_eq(&balanced_product([a, b, c, d]), &1.0, &1.0e-14);
            }
        }
        assert_eq!(balanced_product([&1.0e200, &1.0e200]), f64::INFINITY);
        assert_eq!(balanced_product([&1.0e-200, &1.0e-200]), 0.0);
        assert!(balanced_product([&f64::NAN, &0.0, &2.0]).is_nan());
    }

    #[test]
    fn test_small_degree_of_divergence_has_a_representable_lambda() {
        // The degree of divergence is 1/256.
        let sampler = massive_bubble([1.0, 0.503_906_25])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        let point = vec![0.5; sampler.get_dimension()];
        let sample = sample_massive_bubble(&sampler, &point).unwrap();
        assert_finite(&sample, 1);
        assert_approx_eq(&sample.metadata.unwrap().lambda, &4.864_432_35e-78, &1.0e-8);
    }

    #[test]
    fn test_tiny_degree_of_divergence_samples_the_upper_tail_of_lambda() {
        // This degree of divergence is exact, and lambda is not resolved by 1 - P(a, lambda).
        let dod = 2.0_f64.powi(-46);
        let sampler = massive_bubble([1.0, 0.5 + dod])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        assert_eq!(sampler.get_dod(), dod);
        let mut point = vec![0.5; sampler.get_dimension()];
        point[2] = 1.0 - 37.0 * 2.0_f64.powi(-53);
        let sample = sample_massive_bubble(&sampler, &point).unwrap();
        assert_finite(&sample, 1);
        assert_approx_eq(&sample.metadata.unwrap().lambda, &0.840_078_650_4, &1.0e-10);
    }

    #[test]
    fn test_samples_that_are_not_finite_are_an_error() {
        let sampler = massive_bubble([1.0, 1.5])
            .build_sampler::<3>(vec![vec![1]; 2])
            .unwrap();
        let point = vec![0.5; sampler.get_dimension()];
        for mass in [1.0e200, f64::INFINITY, f64::NAN] {
            let edge_data = vec![(Some(mass), Vector::new_from_num(&0.0)); 2];
            let error = sampler
                .generate_sample_from_x_space_point(&point, edge_data, &METADATA, None)
                .unwrap_err();
            assert_eq!(error, SamplingError::NonFiniteSample, "mass {mass}");
        }
    }

    #[test]
    fn test_degenerate_rng_is_an_error() {
        let error = sampler()
            .generate_sample_from_rng(
                edge_data(&0.0, NUM_EDGES),
                &METADATA,
                &mut StepRng::new(0, 0),
            )
            .unwrap_err();
        assert_eq!(error, SamplingError::DegenerateRng);
    }

    #[test]
    fn test_rejects_points_of_another_dimension() {
        let point = interior_point();
        let expected = point.len();
        for actual in [0, 1, expected - 1, expected + 1] {
            let point = point.iter().copied().cycle().take(actual).collect_vec();
            assert_eq!(
                sample_at(&point, NUM_EDGES, None).unwrap_err(),
                SamplingError::WrongNumberOfCoordinates { expected, actual }
            );
        }
        assert_finite(&sample_at(&point, NUM_EDGES, None).unwrap(), NUM_LOOPS);
    }

    #[test]
    fn test_rejects_edge_data_of_another_length() {
        for actual in [0, 1, NUM_EDGES - 1, NUM_EDGES + 1] {
            let expected = SamplingError::WrongNumberOfEdges {
                expected: NUM_EDGES,
                actual,
            };
            assert_eq!(
                sample_at(&interior_point(), actual, None).unwrap_err(),
                expected
            );

            let mut rng = StepRng::new(1 << 62, 0x9e37_79b9_7f4a_7c15);
            let error = sampler()
                .generate_sample_from_rng(edge_data(&0.0, actual), &METADATA, &mut rng)
                .unwrap_err();
            assert_eq!(error, expected);
        }
    }

    #[test]
    fn test_rejects_coordinates_outside_the_open_unit_interval() {
        let point = interior_point();
        for index in 0..point.len() {
            for coordinate in [0.0, -0.0, 1.0, -0.25, 1.25, f64::NAN, f64::INFINITY] {
                let mut point = point.clone();
                point[index] = coordinate;
                assert_eq!(
                    sample_at(&point, NUM_EDGES, None).unwrap_err(),
                    SamplingError::CoordinateOutOfRange { index },
                    "coordinate {coordinate}"
                );
            }
        }
    }

    #[test]
    fn test_smallest_box_muller_coordinates_are_finite() {
        let mut point = interior_point();
        let num_gaussians = 3 * NUM_LOOPS;
        let first_gaussian = point.len() - num_gaussians;
        for coordinate in point[first_gaussian..].iter_mut().step_by(2) {
            *coordinate = f64::MIN_POSITIVE;
        }
        assert_finite(&sample_at(&point, NUM_EDGES, None).unwrap(), NUM_LOOPS);
    }

    #[test]
    fn test_rng_draws_boundary_variates_again() {
        // `StepRng` starts with zero, which `gen::<f64>` maps to the coordinate zero.
        let rng = StepRng::new(0, 0x9e37_79b9_7f4a_7c15);
        let mut draws = rng.clone();
        assert_eq!(draws.r#gen::<f64>(), 0.0);
        let point = repeat_with(|| draws.r#gen::<f64>())
            .take(sampler().get_dimension())
            .collect_vec();

        let sample = sampler()
            .generate_sample_from_rng(edge_data(&0.0, NUM_EDGES), &METADATA, &mut rng.clone())
            .unwrap();
        assert_finite(&sample, NUM_LOOPS);
        let expected = sample_at(&point, NUM_EDGES, None).unwrap();
        assert_eq!(sample.jacobian, expected.jacobian);
        for (momentum, expected) in sample.loop_momenta.iter().zip(&expected.loop_momenta) {
            assert_eq!(momentum.get_elements(), expected.get_elements());
        }
    }

    #[test]
    fn test_forced_sector_must_be_a_permutation_of_the_edges() {
        let point = interior_point();
        for sector in [
            &[][..],
            &[0, 1, 2, 3],
            &[0, 1, 2, 3, 3],
            &[0, 1, 2, 3, 5],
            &[0, 1, 2, 3, 4, 4],
        ] {
            assert_eq!(
                sample_at(&point, NUM_EDGES, Some(sector)).unwrap_err(),
                SamplingError::InvalidSector
            );
        }
        assert_finite(
            &sample_at(&point, NUM_EDGES, Some(&[2, 0, 4, 1, 3])).unwrap(),
            NUM_LOOPS,
        );
    }

    #[test]
    fn test_metadata_contains_the_decomposition_result() {
        let sample = sample_at(&interior_point(), NUM_EDGES, None).unwrap();
        let metadata = sample.metadata.unwrap();
        let identity = &metadata.decomposition_result.inverse * &metadata.l_matrix;
        for row in 0..NUM_LOOPS {
            for column in 0..NUM_LOOPS {
                let expected = if row == column { 1.0 } else { 0.0 };
                assert_approx_eq(&identity[(row, column)], &expected, &1.0e-12);
            }
        }
        assert_eq!(metadata.decomposition_result.determinant, sample.u);
    }

    #[test]
    fn test_samples_keep_the_precision_of_their_type() {
        let sample = |precision| {
            let point = interior_point()
                .into_iter()
                .map(|x| TestFloat::new(precision, x))
                .collect_vec();
            let edge_data = edge_data(&point[0], NUM_EDGES);
            sampler()
                .generate_sample_from_x_space_point(&point, edge_data, &METADATA, None)
                .unwrap()
        };
        let quadruple = sample(113);
        let reference = sample(400);
        let tolerance = TestFloat::new(400, 2.0_f64.powi(-95));
        let widen = |x: &TestFloat| reference.jacobian.zero() + x;

        for (actual, expected) in quadruple.loop_momenta.iter().zip(&reference.loop_momenta) {
            for (actual, expected) in actual
                .get_elements()
                .iter()
                .zip_eq(&expected.get_elements())
            {
                assert_approx_eq(&widen(actual), expected, &tolerance);
            }
        }
        assert_approx_eq(&widen(&quadruple.jacobian), &reference.jacobian, &tolerance);
        assert_approx_eq(
            &widen(&quadruple.metadata.unwrap().lambda),
            &reference.metadata.unwrap().lambda,
            &tolerance,
        );
    }
}
