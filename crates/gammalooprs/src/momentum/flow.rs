//! Path of the Local Unitarity rescaling.
//!
//! Every cut is evaluated where one common path through the sampled loop momenta crosses its energy surface. The path has
//! to start inside all cut surfaces. By default all loop momenta scale about zero, `k(t) = t k`, so every cut has its own
//! momenta and a distribution needs the weights of the single cuts.
//!
//! With `GL_LU_FLOW=s1,s2,...;a1,a2,...;P` the momentum `p = sum_i s_i k_i` of one line stays the same, and the others scale
//! about `C_i = a_i p`: `k(t) = C + t (k - C)`. If this line belongs to every cut, all cuts of a point have the same `p`.
//! A distribution in `p` is then filled with the complete weight of the point: nothing cancels between different bins,
//! and the derivative of a raised cut does not act on the observable.
//!
//! This holds for `|p| <= P`. At the end of the spectrum of `p` the cut surfaces shrink to the point `C`, the energies hardly
//! depend on `t`, and raised cuts give large weights of both signs. For `|p| > P` all momenta, also `p`, therefore scale
//! about `C_i = a_i P p/|p|`. Then `|p| - P` is proportional to `t` and stays positive: the cuts of a point have different
//! `|p| > P`, but the same direction, and the sum over all `|p| > P` is still exact.
use super::ThreeMomentum;
use super::sample::{LoopIndex, LoopMomenta};
use super::signature::LoopSignature;
use crate::utils::hyperdual_utils::new_constant;
use crate::utils::{F, FloatLike};
use linnet::num_traits::SignOrZero;
use std::sync::OnceLock;
use symbolica::domains::dual::HyperDual;

pub(crate) struct LuFlow {
    /// signs of the loop momenta in the momentum `p` of the fixed line
    line: Vec<f64>,
    /// start `C/p` of the path for every loop momentum
    center: Vec<f64>,
    /// largest `|p|` that stays the same
    limit: f64,
}

fn sign(x: &SignOrZero) -> f64 {
    match x {
        SignOrZero::Zero => 0.0,
        SignOrZero::Plus => 1.0,
        SignOrZero::Minus => -1.0,
    }
}

fn one<T: FloatLike>(shape: &HyperDual<F<T>>) -> HyperDual<F<T>> {
    new_constant(shape, &shape.values[0].one())
}

impl LuFlow {
    /// The path with a fixed line, or `None` for the scaling about zero.
    pub(crate) fn get() -> Option<&'static Self> {
        static FLOW: OnceLock<Option<LuFlow>> = OnceLock::new();
        FLOW.get_or_init(|| {
            let text = std::env::var("GL_LU_FLOW").ok()?;
            let row = |x: &str| -> Vec<f64> {
                x.split(',')
                    .map(|v| v.trim().parse().expect("GL_LU_FLOW needs numbers"))
                    .collect()
            };
            let rows: Vec<&str> = text.split(';').collect();
            let [line, center, limit] = rows[..] else {
                panic!("GL_LU_FLOW needs the form s1,s2,...;a1,a2,...;P")
            };
            let flow = Self {
                line: row(line),
                center: row(center),
                limit: row(limit)[0],
            };
            assert_eq!(
                flow.line.len(),
                flow.center.len(),
                "GL_LU_FLOW needs two rows of the same length"
            );
            let own: f64 = flow.line.iter().zip(&flow.center).map(|(s, a)| s * a).sum();
            assert!(
                (own - 1.0).abs() < 1e-12,
                "the center of GL_LU_FLOW must keep the momentum of the fixed line"
            );
            Some(flow)
        })
        .as_ref()
    }

    /// Whether a line has the momentum of the fixed line, up to the sign.
    pub(crate) fn fixes(&self, signature: &LoopSignature) -> bool {
        let equal = |s: f64| {
            signature
                .iter()
                .zip(&self.line)
                .all(|(x, y)| sign(x) == s * y)
        };
        equal(1.0) || equal(-1.0)
    }

    /// Momentum of a line at the start of the path, in units of the momentum of the fixed line there.
    pub(crate) fn share(&self, signature: &LoopSignature) -> f64 {
        signature
            .iter()
            .zip(&self.center)
            .map(|(x, a)| sign(x) * a)
            .sum()
    }

    /// Momentum `p` of the fixed line.
    pub(crate) fn fixed<T: FloatLike>(&self, k: &LoopMomenta<F<T>>) -> ThreeMomentum<F<T>> {
        let zero = k[LoopIndex(0)].px.zero();
        let start = ThreeMomentum::new(zero.clone(), zero.clone(), zero);
        k.iter().zip(&self.line).fold(start, |p, (k, s)| match *s {
            0.0 => p,
            s => p + k * F::<T>::from_f64(s),
        })
    }

    /// `|p|` where it is above the limit and changes along the path.
    fn moving<T: FloatLike>(&self, k: &LoopMomenta<F<T>>) -> Option<F<T>> {
        let square = self.fixed(k).norm_squared();
        (square > F::<T>::from_f64(self.limit * self.limit)).then(|| square.sqrt())
    }

    /// Whether the fixed line has the same momentum at all scales.
    pub(crate) fn is_constant<T: FloatLike>(&self, k: &LoopMomenta<F<T>>) -> bool {
        self.moving(k).is_none()
    }

    /// Momentum of the fixed line at the start of the path through `k`.
    pub(crate) fn first<T: FloatLike>(&self, k: &LoopMomenta<F<T>>) -> ThreeMomentum<F<T>> {
        let p = self.fixed(k);
        match self.moving(k) {
            Some(size) => p * (F::<T>::from_f64(self.limit) / size),
            None => p,
        }
    }

    /// Start `C` of the path through `k`.
    pub(crate) fn center<T: FloatLike>(&self, k: &LoopMomenta<F<T>>) -> LoopMomenta<F<T>> {
        let p = self.first(k);
        self.center
            .iter()
            .map(|a| &p * F::<T>::from_f64(*a))
            .collect()
    }

    /// `C + t (k - C)`
    pub(crate) fn rescaled<T: FloatLike>(
        &self,
        k: &LoopMomenta<F<T>>,
        t: &F<T>,
    ) -> LoopMomenta<F<T>> {
        let center = self.center(k);
        k.iter()
            .zip(center.iter())
            .map(|(k, c)| (k - c) * t + c)
            .collect()
    }

    /// `C + t (k - C)` with the derivatives in `t`
    pub(crate) fn rescaled_dual<T: FloatLike>(
        &self,
        k: &LoopMomenta<F<T>>,
        t: &HyperDual<F<T>>,
    ) -> LoopMomenta<HyperDual<F<T>>> {
        let center = self.center(k);
        let point = |(k, c): (&ThreeMomentum<F<T>>, &ThreeMomentum<F<T>>)| {
            (k - c).map_ref(&|x| new_constant(t, x) * t) + c.map_ref(&|x| new_constant(t, x))
        };
        k.iter().zip(center.iter()).map(point).collect()
    }

    /// Start point of a counterterm ray that follows the path, `C + s (x - C)`. `shares` are the momenta of its
    /// coordinates at the start of the path, see [`Self::share`], and `p` is the momentum of the fixed line there.
    pub(crate) fn moved_center<T: FloatLike>(
        center: &LoopMomenta<F<T>>,
        shares: &[f64],
        p: &ThreeMomentum<F<T>>,
        scale: &HyperDual<F<T>>,
    ) -> LoopMomenta<HyperDual<F<T>>> {
        let rest = one(scale) - scale;
        let point = |(x, a): (&ThreeMomentum<F<T>>, &f64)| {
            let start = p * F::<T>::from_f64(*a);
            x.map_ref(&|x| new_constant(scale, x) * scale)
                + start.map_ref(&|x| new_constant(scale, x) * &rest)
        };
        center.iter().zip(shares).map(point).collect()
    }

    /// The generated integrands contain the Jacobian `t^(3L)` of the scaling about zero. It is `t^(3L-3)` where the fixed
    /// line keeps its momentum, and `t^(3L-2) (|p(t)|/|p|)^2` above the limit, because only the size of `p` changes.
    pub(crate) fn measure<T: FloatLike>(&self, k: &LoopMomenta<F<T>>, t: &F<T>) -> F<T> {
        match self.moving(k) {
            Some(size) => {
                let limit = F::<T>::from_f64(self.limit);
                let ratio = (&limit + (&size - &limit) * t) / (size * t);
                &ratio * &ratio
            }
            None => (t * t * t).inv(),
        }
    }
    pub(crate) fn measure_dual<T: FloatLike>(
        &self,
        k: &LoopMomenta<F<T>>,
        t: &HyperDual<F<T>>,
    ) -> HyperDual<F<T>> {
        match self.moving(k) {
            Some(size) => {
                let limit = F::<T>::from_f64(self.limit);
                let slope = new_constant(t, &(&size - &limit));
                let ratio = (new_constant(t, &limit) + slope * t) / (new_constant(t, &size) * t);
                ratio.clone() * &ratio
            }
            None => one(t) / (t.clone() * t * t),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils::hyperdual_utils::simple_n_deriv_shape;

    type Point = [f64; 12];

    /// Four loops, `p = k_1 - k_2`, limit 100.
    fn flow() -> LuFlow {
        LuFlow {
            line: vec![1.0, -1.0, 0.0, 0.0],
            center: vec![0.5, -0.5, 0.5, 0.0],
            limit: 100.0,
        }
    }
    fn momenta(x: &Point) -> LoopMomenta<F<f64>> {
        x.chunks(3)
            .map(|k| ThreeMomentum::new(F(k[0]), F(k[1]), F(k[2])))
            .collect()
    }
    fn point(k: &LoopMomenta<F<f64>>) -> Point {
        let x: Vec<f64> = k.iter().flat_map(|k| [k.px.0, k.py.0, k.pz.0]).collect();
        x.try_into().unwrap()
    }
    /// One point with a constant momentum `p` and one above the limit.
    fn points() -> [Point; 2] {
        let k = [
            30.0, -12.0, 7.0, -22.0, 41.0, 5.0, 80.0, 3.0, -64.0, 11.0, 19.0, -2.0,
        ];
        [k, k.map(|x| 2.1 * x)]
    }
    fn determinant(mut a: Vec<Vec<f64>>) -> f64 {
        let mut product = 1.0;
        for i in 0..a.len() {
            let pivot = (i..a.len())
                .max_by(|x, y| a[*x][i].abs().total_cmp(&a[*y][i].abs()))
                .unwrap();
            if pivot != i {
                a.swap(i, pivot);
                product = -product;
            }
            product *= a[i][i];
            for j in i + 1..a.len() {
                let f = a[j][i] / a[i][i];
                for c in i..a.len() {
                    a[j][c] -= f * a[i][c];
                }
            }
        }
        product
    }

    #[test]
    fn measure_is_the_jacobian_of_the_path() {
        let flow = flow();
        for (x, constant) in points().iter().zip([true, false]) {
            assert_eq!(flow.is_constant(&momenta(x)), constant);
            for t in [0.6, 1.7] {
                let step = 1e-4;
                let columns = (0..12).map(|i| {
                    let moved = |s: f64| {
                        let mut y = *x;
                        y[i] += s * step;
                        point(&flow.rescaled(&momenta(&y), &F(t)))
                    };
                    let (a, b) = (moved(1.0), moved(-1.0));
                    (0..12).map(|j| (a[j] - b[j]) / (2.0 * step)).collect()
                });
                let expected = t.powi(12) * flow.measure(&momenta(x), &F(t)).0;
                let found = determinant(columns.collect());
                assert!(
                    (found / expected - 1.0).abs() < 1e-6,
                    "{found} instead of {expected}"
                );
            }
        }
    }

    #[test]
    fn scalings_along_the_path_can_be_combined() {
        let flow = flow();
        for (x, constant) in points().iter().zip([true, false]) {
            let twice = flow.rescaled(&flow.rescaled(&momenta(x), &F(0.7)), &F(1.9));
            let once = flow.rescaled(&momenta(x), &F(0.7 * 1.9));
            for (a, b) in point(&twice).iter().zip(point(&once)) {
                assert!((a - b).abs() < 1e-11);
            }
            let size = |k: &LoopMomenta<F<f64>>| flow.fixed(k).norm().0;
            assert_eq!(size(&momenta(x)) <= flow.limit, constant);
            assert!(if constant {
                (size(&once) - size(&momenta(x))).abs() < 1e-11
            } else {
                size(&once) > flow.limit
            });
        }
    }

    #[test]
    fn derivatives_follow_the_path() {
        let flow = flow();
        let (t, step) = (1.3, 1e-5);
        for x in points() {
            let k = momenta(&x);
            let dual = HyperDual::<F<f64>>::new(simple_n_deriv_shape(1)).variable(0, F(t));
            let at = |t: f64| point(&flow.rescaled(&k, &F(t)));
            let (a, b) = (at(t + step), at(t - step));
            let found = flow.rescaled_dual(&k, &dual);
            let found: Vec<_> = found.iter().flat_map(|k| [&k.px, &k.py, &k.pz]).collect();
            for i in 0..12 {
                assert!((found[i].values[0].0 - at(t)[i]).abs() < 1e-11);
                assert!((found[i].values[1].0 - (a[i] - b[i]) / (2.0 * step)).abs() < 1e-6);
            }
            let measure = flow.measure_dual(&k, &dual);
            let slope = (flow.measure(&k, &F(t + step)).0 - flow.measure(&k, &F(t - step)).0)
                / (2.0 * step);
            assert!((measure.values[0].0 - flow.measure(&k, &F(t)).0).abs() < 1e-14);
            assert!((measure.values[1].0 - slope).abs() < 1e-8);
        }
    }
}
