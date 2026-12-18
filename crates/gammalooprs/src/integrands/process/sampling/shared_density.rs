//! Shared, certified binary64 inverse densities of ordinary spherical LMB
//! channels.
//!
//! An ordinary spherical channel with the linear radial mapping, alone or
//! behind an affine frame, has the inverse density
//!
//! ```text
//! q(x) = |det M|^-1 prod_b rho(|k_b(x)|),  rho(k) = E b / (4 pi k^2 (E b + k)^2),
//! ```
//!
//! where every block `k_b(x) = M^-1_b (x - t)` is the momentum of one edge of
//! the channel's basis: an integer combination of the raw coordinates `x` plus
//! a constant shift. The channels of a graph share most of these edge
//! momenta, up to their orientation, so each distinct block is evaluated once
//! per point for all channels.
//!
//! The blocks are evaluated in binary64 together with a rigorous bound of
//! their relative error with respect to the exact density at the raw point of
//! the working precision. A block is certified only if its spherical
//! coordinates are a margin of `2^-40` inside the unit cube, so that the exact
//! inverse at any working precision has the same support. A channel whose
//! density is not certified within the budget falls back to its exact inverse
//! density. Every channel score is therefore a deterministic function of the
//! raw point, whichever channel generated it, and the scores of a partition
//! keep summing to one.

use std::collections::HashMap;

use super::selection::{CompiledSamplingChannel, CompiledSamplingMap};
use crate::settings::runtime::{ParameterizationMapping, ParameterizationMode};
use crate::utils::{F, FloatLike};

const UNIT_ROUNDOFF: f64 = f64::EPSILON / 2.0;
/// Relative distance of certified spherical coordinates from the boundary of
/// their support, and of certified radii from zero and infinity relative to
/// the mapping scale.
const MARGIN: f64 = 1.0 / (1u64 << 40) as f64;
/// Largest relative error of the squared radius of a certified block.
const MAX_SQUARED_RADIUS_ERROR: f64 = 1.0 / (1u64 << 41) as f64;
/// Largest relative error of a certified channel density.
pub(crate) const MAX_DENSITY_ERROR: f64 = 1.0e-12;
/// Largest magnitude of an integer coefficient of a shared block.
const MAX_COEFFICIENT: f64 = (1u64 << 20) as f64;

/// One edge momentum of a channel basis in the raw frame.
#[derive(Clone, Debug)]
struct Block {
    /// The integer coefficients `M^-1_ij` of each component over the raw
    /// coordinates `j`.
    rows: [Vec<(usize, f64)>; 3],
    /// `sum_j M^-1_ij t_j`, rounded to binary64, which the block subtracts.
    shifts: [f64; 3],
    /// `sum_j |M^-1_ij t_j|`, which bounds the rounding error of the shift at
    /// the working precision.
    shift_scales: [f64; 3],
    e_cm: f64,
    b: f64,
}

/// Identity of a block up to its orientation.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
struct BlockKey {
    rows: [Vec<(usize, i64)>; 3],
    shifts: [u64; 3],
    e_cm: u64,
    b: u64,
}

impl Block {
    /// Orient the block so that its first coefficient is positive. The
    /// density and the certification margins only depend on `|k|`, `|k_y|`
    /// and `|k_z|`.
    fn oriented(mut self) -> Self {
        let negative = self
            .rows
            .iter()
            .flatten()
            .next()
            .is_some_and(|(_, coefficient)| *coefficient < 0.0);
        if negative {
            for row in &mut self.rows {
                for (_, coefficient) in row {
                    *coefficient = -*coefficient;
                }
            }
            for shift in &mut self.shifts {
                *shift = -*shift;
            }
        }
        self
    }

    fn key(&self) -> BlockKey {
        BlockKey {
            rows: self.rows.clone().map(|row| {
                row.into_iter()
                    .map(|(column, coefficient)| (column, coefficient as i64))
                    .collect()
            }),
            // Adding zero identifies the two signed zeros.
            shifts: self.shifts.map(|shift| (shift + 0.0).to_bits()),
            e_cm: self.e_cm.to_bits(),
            b: self.b.to_bits(),
        }
    }

    /// The density of this block at the binary64 rounding `x` of a raw point,
    /// with a bound of its relative error with respect to the exact density at
    /// the raw point, or `None` if the block cannot be certified there.
    fn density(&self, x: &[f64]) -> Option<(f64, f64)> {
        let u = UNIT_ROUNDOFF;
        let mut momentum = [0.0; 3];
        let mut errors = [0.0; 3];
        for (component, ((row, shift), shift_scale)) in self
            .rows
            .iter()
            .zip(&self.shifts)
            .zip(&self.shift_scales)
            .enumerate()
        {
            let mut value = -shift;
            let mut scale = shift.abs();
            for &(column, coefficient) in row {
                value += coefficient * x[column];
                scale += coefficient.abs() * x[column].abs();
            }
            // Each rounded raw coordinate and the rounded shift are within
            // 2u of their exact values, and the recursive summation of
            // `terms` products adds at most (terms + 1)u of the sum of their
            // magnitudes. The absolute terms cover subnormal coordinates and
            // the error of the shift at the working precision.
            let terms = row.len() + 1;
            errors[component] = 1.01
                * ((terms as f64 + 4.0) * u * scale
                    + terms as f64 * MAX_COEFFICIENT * f64::from_bits(1)
                    + shift_scale * f64::powi(2.0, -80));
            momentum[component] = value;
        }
        let squared_radius = momentum.iter().map(|value| value * value).sum::<f64>();
        if !squared_radius.is_normal() {
            return None;
        }
        let squared_radius_error = (momentum
            .iter()
            .zip(&errors)
            .map(|(value, error)| 2.0 * value.abs() * error + error * error)
            .sum::<f64>()
            + 5.0 * u * squared_radius)
            / squared_radius
            * 1.01;
        if squared_radius_error.is_nan() || squared_radius_error > MAX_SQUARED_RADIUS_ERROR {
            return None;
        }
        let radius = squared_radius.sqrt();
        // Both the exact radius and every exact component lie within these
        // bounds of the computed ones.
        let radius_error = squared_radius_error + u;
        let (radius_low, radius_high) =
            (radius * (1.0 - radius_error), radius * (1.0 + radius_error));
        let scale = self.e_cm * self.b;
        // The azimuth reaches the boundary of its unit interval only at
        // k_y = 0 and the polar angle at |k_z| = |k|; the radial coordinate
        // k / (E b + k) only at k = 0 and k = infinity.
        let interior = momentum[1].abs() - errors[1] >= MARGIN * radius_high
            && momentum[2].abs() + errors[2] <= (1.0 - MARGIN) * radius_low
            && radius_low >= MARGIN * scale
            && radius_high <= scale / MARGIN;
        if !interior {
            return None;
        }
        let sum = scale + radius;
        let density = scale / (sum * sum * squared_radius * (4.0 * std::f64::consts::PI));
        if !density.is_normal() {
            return None;
        }
        // To first order: the scale, which the working precision may round
        // differently from its binary64 settings, 3u; the square of the sum,
        // 2(radius_error + 4u) + u; the squared radius, squared_radius_error;
        // the products with it and with 4 pi, rounded, 4u; the division, u.
        let error = 1.01 * (2.0 * radius_error + squared_radius_error + 18.0 * u);
        Some((density, error))
    }
}

/// The blocks of one channel and its frame density.
#[derive(Clone, Debug)]
struct ChannelBlocks {
    blocks: Vec<usize>,
    /// `|det M|^-1`, rounded to binary64.
    frame_density: f64,
}

/// The distinct blocks of the ordinary spherical channels of a partition and,
/// for every channel in catalogue order, its blocks, or `None` for a channel
/// of another kind, which always uses its exact inverse density.
#[derive(Clone, Debug, Default)]
pub(crate) struct SharedChannelDensities {
    blocks: Vec<Block>,
    channels: Vec<Option<ChannelBlocks>>,
}

impl SharedChannelDensities {
    pub(crate) fn new<T: FloatLike>(channels: &[CompiledSamplingChannel<T>]) -> Self {
        let mut shared = Self::default();
        let mut index = HashMap::new();
        for channel in channels {
            let blocks = channel_blocks(&channel.map).map(|(blocks, frame_density)| {
                let blocks = blocks
                    .into_iter()
                    .map(|block| {
                        *index.entry(block.key()).or_insert_with(|| {
                            shared.blocks.push(block);
                            shared.blocks.len() - 1
                        })
                    })
                    .collect();
                ChannelBlocks {
                    blocks,
                    frame_density,
                }
            });
            shared.channels.push(blocks);
        }
        shared
    }

    /// The number of distinct blocks shared by the channels.
    #[cfg(test)]
    pub(crate) fn block_count(&self) -> usize {
        self.blocks.len()
    }

    /// Whether any channel has a shared density.
    pub(crate) fn is_empty(&self) -> bool {
        self.blocks.is_empty()
    }

    /// The inverse density of every channel at `point`, certified to a
    /// relative error of at most `budget` with respect to its exact density at
    /// `point`, or `None` for a channel without such a density there.
    pub(crate) fn certified<T: FloatLike>(&self, point: &[T], budget: f64) -> Vec<Option<f64>> {
        let uncertified = || vec![None; self.channels.len()];
        if self.is_empty() || budget.is_nan() || budget <= 0.0 {
            return uncertified();
        }
        let x = point.iter().map(FloatLike::into_f64).collect::<Vec<_>>();
        if x.iter().any(|value| !value.is_finite()) {
            return uncertified();
        }
        let blocks = self
            .blocks
            .iter()
            .map(|block| block.density(&x))
            .collect::<Vec<_>>();
        self.channels
            .iter()
            .map(|channel| {
                let channel = channel.as_ref()?;
                // The frame density is rounded once from the working precision.
                let (density, error) = channel.blocks.iter().try_fold(
                    (channel.frame_density, 2.0 * UNIT_ROUNDOFF),
                    |(density, error), &block| {
                        let (block_density, block_error) = blocks[block]?;
                        Some((density * block_density, error + block_error + UNIT_ROUNDOFF))
                    },
                )?;
                (density.is_normal() && 1.01 * error <= budget).then_some(density)
            })
            .collect()
    }
}

/// The blocks and frame density of an ordinary spherical channel with the
/// linear radial mapping whose frame has an integer inverse.
fn channel_blocks<T: FloatLike>(map: &CompiledSamplingMap<T>) -> Option<(Vec<Block>, f64)> {
    let (kernel, frame) = match map {
        CompiledSamplingMap::Lmb(kernel) => (kernel, None),
        CompiledSamplingMap::Affine { map, frame } => match map.as_ref() {
            CompiledSamplingMap::Lmb(kernel) => (kernel, Some(frame)),
            _ => return None,
        },
        _ => return None,
    };
    let settings = kernel.settings();
    if settings.mode != ParameterizationMode::Spherical
        || !matches!(settings.mapping, ParameterizationMapping::Linear)
        || !(settings.b.is_finite() && settings.b > 0.0)
    {
        return None;
    }
    let dimension = kernel.dimensions();
    let (rows, shifts, shift_scales, frame_density) = match frame {
        None => (
            (0..dimension).map(|row| vec![(row, 1.0)]).collect(),
            vec![0.0; dimension],
            vec![0.0; dimension],
            1.0,
        ),
        Some(frame) => {
            if frame.dimension() != dimension {
                return None;
            }
            let inverse = frame.inverse_matrix();
            let translation = frame.translation();
            let mut rows = Vec::with_capacity(dimension);
            let mut shifts = Vec::with_capacity(dimension);
            let mut shift_scales = Vec::with_capacity(dimension);
            for row in inverse.chunks(dimension) {
                let mut coefficients = Vec::new();
                let mut shift = F(translation[0].zero());
                let mut shift_scale = 0.0;
                for (column, (coefficient, translation)) in row.iter().zip(translation).enumerate()
                {
                    if coefficient.is_zero() {
                        continue;
                    }
                    let integer = coefficient.into_f64();
                    if !(integer.fract() == 0.0 && integer.abs() <= MAX_COEFFICIENT)
                        || F(T::from_f64_exact_binary(integer)) != F(coefficient.clone())
                    {
                        return None;
                    }
                    coefficients.push((column, integer));
                    let term = F(coefficient.clone()) * F(translation.clone());
                    shift_scale += term.abs().0.into_f64();
                    shift += term;
                }
                rows.push(coefficients);
                shifts.push(shift.0.into_f64());
                // Each magnitude is rounded to binary64 once.
                shift_scales.push(shift_scale * (1.0 + 2.0 * dimension as f64 * UNIT_ROUNDOFF));
            }
            let determinant = F(frame.determinant());
            let frame_density = (determinant.one() / determinant).abs().0.into_f64();
            (rows, shifts, shift_scales, frame_density)
        }
    };
    if !frame_density.is_normal()
        || shifts
            .iter()
            .chain(&shift_scales)
            .any(|value| !value.is_finite())
    {
        return None;
    }
    let blocks = (0..dimension / 3)
        .map(|block| {
            let components = 3 * block..3 * block + 3;
            let pick = |values: &[f64]| -> [f64; 3] {
                values[components.clone()]
                    .try_into()
                    .expect("three components")
            };
            let block_rows: [Vec<(usize, f64)>; 3] = rows[components.clone()]
                .to_vec()
                .try_into()
                .expect("three components");
            Block {
                rows: block_rows,
                shifts: pick(&shifts),
                shift_scales: pick(&shift_scales),
                e_cm: kernel.e_cm(),
                b: settings.b,
            }
            .oriented()
        })
        .collect();
    Some((blocks, frame_density))
}

#[cfg(test)]
mod tests {
    use super::super::context::SamplingMapContext;
    use super::super::selection::{
        CompiledSamplingChannel, CompiledSamplingMap, SamplingChannelBridge, SamplingChannelId,
    };
    use super::super::{
        SamplingMapAffine, SamplingMapComponent, SamplingMapDefinition, SamplingMapKernel,
    };
    use super::{MAX_DENSITY_ERROR, SharedChannelDensities};
    use crate::settings::runtime::{
        ParameterizationMapping, ParameterizationMode, ParameterizationSettings,
    };
    use crate::utils::{F, FloatLike, QuadFloat};

    const E_CM: f64 = 500.0;
    const EXTERNAL: [f64; 3] = [30.0, -40.0, 120.0];

    fn quad(value: f64) -> QuadFloat {
        QuadFloat::from_f64_exact_binary(value)
    }

    /// Two loops with the edge momenta `k1`, `k2` and `k1 + k2 + p`, in the
    /// bases `(k1, k2)`, `(k1, k1 + k2 + p)` and `(-k2, k1 + k2 + p)`, the last
    /// with one reversed edge: three distinct edge momenta in six blocks.
    fn channels() -> Vec<CompiledSamplingChannel<QuadFloat>> {
        let settings = ParameterizationSettings {
            mode: ParameterizationMode::Spherical,
            mapping: ParameterizationMapping::Linear,
            b: 0.7,
            ..Default::default()
        };
        let kernel = || {
            SamplingMapKernel::new(
                SamplingMapDefinition::Lmb(vec![1, 2]),
                settings.clone(),
                E_CM,
                2,
            )
            .unwrap()
        };
        // `point = M q + t` for 3x3 blocks `M = [[a, b], [c, d]] x identity`.
        let frame = |blocks: [[f64; 2]; 2], translation: [[f64; 3]; 2]| {
            let matrix = (0..6)
                .map(|row| {
                    (0..6)
                        .map(|column| {
                            if row % 3 == column % 3 {
                                quad(blocks[row / 3][column / 3])
                            } else {
                                quad(0.0)
                            }
                        })
                        .collect()
                })
                .collect();
            let translation = translation.into_iter().flatten().map(quad).collect();
            SamplingMapAffine::new(matrix, translation).unwrap()
        };
        let minus_p = EXTERNAL.map(|component| -component);
        let maps = [
            CompiledSamplingMap::Lmb(kernel()),
            // q = (k1, k1 + k2 + p): k1 = q1, k2 = q2 - q1 - p.
            CompiledSamplingMap::Affine {
                map: Box::new(CompiledSamplingMap::Lmb(kernel())),
                frame: frame([[1.0, 0.0], [-1.0, 1.0]], [[0.0; 3], minus_p]),
            },
            // q = (-k2, k1 + k2 + p): k1 = q1 + q2 - p, k2 = -q1.
            CompiledSamplingMap::Affine {
                map: Box::new(CompiledSamplingMap::Lmb(kernel())),
                frame: frame([[1.0, 1.0], [-1.0, 0.0]], [minus_p, [0.0; 3]]),
            },
        ];
        maps.into_iter()
            .enumerate()
            .map(|(index, map)| CompiledSamplingChannel {
                name: format!("lmb{index}"),
                master_graph: "G".into(),
                basis_id: Some(index),
                definition: SamplingMapDefinition::Lmb(vec![1, 2]),
                embedded_edges: vec![1, 2],
                map,
                partition_mode: None,
                singularity_proxy: None,
            })
            .collect()
    }

    fn exact_density(channel: &CompiledSamplingChannel<QuadFloat>, point: &[QuadFloat]) -> f64 {
        channel
            .map
            .inverse_density(point, &mut SamplingMapContext::detached(&[]))
            .unwrap()
            .unwrap()
            .into_f64()
    }

    fn point(k1: [f64; 3], k2: [f64; 3]) -> Vec<QuadFloat> {
        k1.into_iter().chain(k2).map(quad).collect()
    }

    /// `k2` such that `k1 + k2 + p = scale * (0.3, 0.5, -0.8)`.
    fn soft_third_edge(k1: [f64; 3], scale: f64) -> [f64; 3] {
        let direction = [0.3, 0.5, -0.8];
        std::array::from_fn(|axis| direction[axis] * scale - k1[axis] - EXTERNAL[axis])
    }

    #[test]
    fn certified_densities_agree_with_exact_quad_densities() {
        let channels = channels();
        let shared = SharedChannelDensities::new(&channels);
        assert_eq!(shared.block_count(), 3);
        let generic = (0..40).map(|index| {
            let value = |axis: usize| {
                let phase = (index * 7 + axis * 13) as f64 * 0.61803398875;
                (phase.fract() - 0.5) * 900.0 + 1.0
            };
            point(
                std::array::from_fn(value),
                std::array::from_fn(|axis| value(axis + 3)),
            )
        });
        let k1 = [150.0, -220.0, 60.0];
        // Near the singular point of the third edge, with ever larger
        // cancellation in its momentum, and next to that of the first edge,
        // a basis momentum of two channels.
        let near_singular = [30.0, 1.0e-1, 1.0e-3, 1.0e-6]
            .map(|scale| point(k1, soft_third_edge(k1, scale)))
            .into_iter()
            .chain([point([3.0e-6, -2.0e-6, 4.0e-6], [-75.0, 130.0, 210.0])]);
        let mut certified_count = 0;
        let mut near_singular_certified = 0;
        for (index, point) in generic.chain(near_singular).enumerate() {
            let certified = shared.certified(&point, MAX_DENSITY_ERROR);
            for (channel, certified) in channels.iter().zip(certified) {
                let exact = exact_density(channel, &point);
                if let Some(certified) = certified {
                    certified_count += 1;
                    near_singular_certified += usize::from(index >= 40);
                    let relative = (certified - exact).abs() / exact;
                    assert!(
                        relative < 1.0e-12,
                        "{}: {certified:e} instead of {exact:e} ({relative:e})",
                        channel.name
                    );
                }
            }
        }
        // Every generic density is certified; next to the singular points,
        // all densities of the moderate cancellation and of the soft basis
        // momentum, and those of the first channel, without the third edge.
        assert_eq!(near_singular_certified, 3 + 3 + 3);
        assert_eq!(certified_count, 40 * 3 + near_singular_certified);
        // The strongest cancellation leaves the channels with the soft edge
        // to their exact densities.
        let certified = shared.certified(&point(k1, soft_third_edge(k1, 1.0e-6)), 1.0e-12);
        assert!(certified[0].is_some());
        assert!(certified[1].is_none() && certified[2].is_none());
    }

    #[test]
    fn certification_falls_back_near_the_boundaries_of_the_support() {
        let channels = channels();
        let shared = SharedChannelDensities::new(&channels);
        let generic_k2 = [-75.0, 130.0, 210.0];
        let certified = |k1: [f64; 3]| shared.certified(&point(k1, generic_k2), MAX_DENSITY_ERROR);
        assert!(certified([110.0, -80.0, 40.0]).iter().all(Option::is_some));
        // The two channels with k1 in their basis fall back; so does the third
        // when its momentum k1 + k2 + p is hard as well.
        for (label, k1, third) in [
            // On the azimuthal boundary k_y = 0, and just next to it.
            ("azimuth", [110.0, 0.0, 40.0], true),
            ("near azimuth", [110.0, 1.0e-12, 40.0], true),
            // On the polar axis.
            ("polar axis", [0.0, 0.0, 40.0], true),
            // At radii negligible or overwhelming next to the mapping scale.
            ("soft", [0.0, 1.0e-11, 0.0], true),
            ("hard", [3.0e16, 4.0e16, 1.0e16], false),
        ] {
            let certified = certified(k1);
            assert!(
                certified[0].is_none() && certified[1].is_none(),
                "{label}: {certified:?}"
            );
            assert_eq!(certified[2].is_some(), third, "{label}: {certified:?}");
        }
        // A budget below every bound, or binary64 inputs which are not
        // finite, leave every channel to its exact density.
        assert!(
            shared
                .certified(&point([110.0, -80.0, 40.0], generic_k2), 1.0e-17)
                .iter()
                .all(Option::is_none)
        );
        let mut overflowing = point([110.0, -80.0, 40.0], generic_k2);
        overflowing[0] = (F(quad(f64::MAX)) * F(quad(4.0))).0;
        assert!(
            shared
                .certified(&overflowing, 1.0)
                .iter()
                .all(Option::is_none)
        );
    }

    /// The partition scores of a bridge with an accuracy budget take the
    /// certified densities, for the generating channel as for the others, and
    /// stay within their bound of the exact scores of a bridge without one.
    #[test]
    fn bridge_partition_shares_certified_scores_between_generating_channels() {
        let exact = SamplingChannelBridge::new(channels()).unwrap();
        let budgeted = exact
            .clone()
            .with_relative_density_tolerance(1.0e-8)
            .unwrap();
        let k1 = [150.0, -220.0, 60.0];
        for raw in [
            point(k1, [-75.0, 130.0, 210.0]),
            point(k1, soft_third_edge(k1, 1.0e-6)),
        ] {
            let scores = |bridge: &SamplingChannelBridge<QuadFloat>, channel| {
                bridge
                    .inverse(SamplingChannelId(channel), &raw)
                    .unwrap()
                    .unwrap()
                    .partition
                    .log_scores
                    .into_iter()
                    .map(|score| score.unwrap())
                    .collect::<Vec<_>>()
            };
            let reference = scores(&exact, 0);
            let shared = scores(&budgeted, 0);
            for channel in 1..3 {
                assert_eq!(scores(&exact, channel), reference);
                assert_eq!(scores(&budgeted, channel), shared);
            }
            for (shared, exact) in shared.iter().zip(&reference) {
                let difference = (F(*shared) - F(*exact)).abs().0.into_f64();
                assert!(difference < 1.0e-12, "{difference:e}");
            }
            // The exact scores remain where nothing is certified.
            let certified =
                SharedChannelDensities::new(&channels()).certified(&raw, MAX_DENSITY_ERROR);
            for ((certified, shared), exact) in certified.iter().zip(&shared).zip(&reference) {
                if certified.is_none() {
                    assert_eq!(shared, exact);
                } else {
                    assert_ne!(shared, exact);
                }
            }
        }
    }
}
