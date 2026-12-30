//! Start points of the counterterm rays in binary64: the deepest common point of the thresholds of one solve group, or
//! one point per maximal overlap group where no common point exists.
//!
//! The point minimises `max_j f_j(X) + p |X|^2/2`. Its structure (which thresholds bind, which massless lines are at
//! rest) repeats from point to point, so a few Newton steps for a structure seen before give the candidate, and the
//! optimality conditions of this convex problem prove it. Everything else goes to the direct solver of
//! `subtraction::overlap_subspace::minimax`, whose answer teaches a new structure.
use super::sampler::V3;
use crate::subtraction::overlap_subspace::minimax::Problem;
use smallvec::SmallVec;

pub(crate) const MOST: usize = 8;
type Small = SmallVec<[usize; 6]>;

/// Lines of a threshold which move with the loops, with the signs of momentum conservation `sum_i c_i p_i = const`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Surface {
    pub(crate) moving: Small,
    pub(crate) relation: SmallVec<[f64; 6]>,
    pub(crate) fixed: Small,
    /// sum of the masses of the moving lines
    mass: f64,
    /// `X_l = sum_i inverse[l][i] (p_i - b_i)`, the smallest `X` for given momenta of the moving lines
    inverse: [[f64; 6]; 2],
}

/// One counterterm space: lines `E_i = sqrt(m_i^2 + (sum_l signs_il X_l + b_i)^2)` and thresholds `sum_i E_i = energy`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Space {
    pub(crate) loops: usize,
    pub(crate) signs: Vec<[f64; 2]>,
    pub(crate) mass: Vec<f64>,
    pub(crate) surfaces: Vec<Surface>,
    pub(crate) energy: f64,
    /// weak pull to the origin, which makes the point unique, in units of `1/energy`
    pub(crate) pull: f64,
    /// prefer a point with a line at rest that makes thresholds merge (two-loop spaces)
    pub(crate) rest: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Starts {
    pub(crate) count: usize,
    pub(crate) mask: [u32; MOST],
    pub(crate) center: [[V3; 2]; MOST],
    /// thresholds that exist
    pub(crate) existing: u32,
    /// the solver failed or a decision is too close
    pub(crate) uncertain: bool,
    /// minimiser over all existing thresholds, also where it is not inside all of them
    pub(crate) deepest: [V3; 2],
}

/// Binding thresholds with their multipliers and massless lines at rest.
#[derive(Clone, Debug, PartialEq)]
struct Structure {
    binding: SmallVec<[usize; 4]>,
    multipliers: SmallVec<[f64; 4]>,
    rest: SmallVec<[usize; 4]>,
    uses: u64,
}

/// Structures seen so far for the sets of thresholds of one space, and the lines whose rest makes thresholds merge.
#[derive(Clone, Debug, Default)]
pub(crate) struct Memory {
    known: Vec<(u32, usize, Vec<Structure>)>,
    merging: Vec<(u32, Small)>,
    /// deepest points of sets of thresholds at the last fixed momenta
    pub(crate) meeting: Vec<(u32, smallvec::SmallVec<[V3; 4]>, Option<([V3; 2], f64)>)>,
    pub(crate) solved: u64,
    pub(crate) direct: u64,
    pub(crate) failed: u64,
}

/// Largest value of a threshold at a point that counts as inside.
const INSIDE: f64 = -1e-6;
const NONE: usize = usize::MAX;

#[inline(always)]
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline(always)]
fn axpy(s: f64, x: V3, y: V3) -> V3 {
    [s * x[0] + y[0], s * x[1] + y[1], s * x[2] + y[2]]
}
/// Cholesky solve of `m x = v` for symmetric positive `m` (lower triangle), first `n` entries.
#[inline]
fn cholesky(m: &mut [[f64; 6]; 6], v: &mut [[f64; 6]], n: usize) -> bool {
    for a in 0..n {
        for b in 0..=a {
            let mut sum = m[a][b];
            for c in 0..b {
                sum -= m[a][c] * m[b][c];
            }
            if a == b {
                if !(sum > 0.0) {
                    return false;
                }
                m[a][a] = 1.0 / sum.sqrt();
            } else {
                m[a][b] = sum * m[b][b];
            }
        }
    }
    for v in v {
        for a in 0..n {
            for c in 0..a {
                v[a] -= m[a][c] * v[c];
            }
            v[a] *= m[a][a];
        }
        for a in (0..n).rev() {
            for c in a + 1..n {
                v[a] -= m[c][a] * v[c];
            }
            v[a] *= m[a][a];
        }
    }
    true
}
/// Gauss elimination with pivoting for up to three unknowns.
fn small_solve(m: &mut [[f64; 3]; 3], v: &mut [f64; 3], n: usize) -> bool {
    for a in 0..n {
        let pivot = (a..n).max_by(|x, y| m[*x][a].abs().total_cmp(&m[*y][a].abs())).unwrap();
        if m[pivot][a].abs() < 1e-14 {
            return false;
        }
        m.swap(a, pivot);
        v.swap(a, pivot);
        for b in a + 1..n {
            let f = m[b][a] / m[a][a];
            for c in a..n {
                m[b][c] -= f * m[a][c];
            }
            v[b] -= f * v[a];
        }
    }
    for a in (0..n).rev() {
        for c in a + 1..n {
            v[a] -= m[a][c] * v[c];
        }
        v[a] /= m[a][a];
    }
    true
}

/// `X_l = slope_l y + offset_l` for the loop momenta that keep some lines at rest; `free` counts the loops left.
struct Frame {
    free: usize,
    slope: [f64; 2],
    offset: [V3; 2],
}

impl Surface {
    pub(crate) fn new(moving: Small, relation: SmallVec<[f64; 6]>, fixed: Small, space: &Space) -> Self {
        let mass = moving.iter().map(|i| space.mass[*i]).sum();
        let mut inverse = [[0.0; 6]; 2];
        let s = |i: usize| space.signs[moving[i]];
        let n = moving.len();
        let (mut a, mut b, mut c) = (0.0, 0.0, 0.0);
        for i in 0..n {
            a += s(i)[0] * s(i)[0];
            b += s(i)[0] * s(i)[1];
            c += s(i)[1] * s(i)[1];
        }
        let det = a * c - b * b;
        for i in 0..n {
            let [x, y] = s(i);
            if det > 0.5 {
                inverse[0][i] = (c * x - b * y) / det;
                inverse[1][i] = (a * y - b * x) / det;
            } else {
                // rank one: every line has the same combination of the loop momenta up to a sign
                inverse[0][i] = x / (a + c);
                inverse[1][i] = y / (a + c);
            }
        }
        Self { moving, relation, fixed, mass, inverse }
    }
}

impl Space {
    #[inline]
    fn momentum(&self, i: usize, x: &[V3; 2], b: &[V3]) -> V3 {
        let s = self.signs[i];
        axpy(s[1], x[1], axpy(s[0], x[0], b[i]))
    }
    #[inline]
    fn line_energy(&self, i: usize, p: V3) -> f64 {
        (self.mass[i] * self.mass[i] + dot(p, p)).sqrt()
    }
    /// `sum_i E_i - energy` of threshold `j`.
    pub(crate) fn value_at(&self, j: usize, x: &[V3; 2], b: &[V3]) -> f64 {
        self.value(j, x, b)
    }
    fn value(&self, j: usize, x: &[V3; 2], b: &[V3]) -> f64 {
        let s = &self.surfaces[j];
        s.moving.iter().chain(&s.fixed).map(|i| self.line_energy(*i, self.momentum(*i, x, b))).sum::<f64>()
            - self.energy
    }
    /// Total momentum of the moving lines of threshold `j`.
    fn total(&self, j: usize, b: &[V3]) -> V3 {
        let s = &self.surfaces[j];
        s.moving.iter().zip(&s.relation).fold([0.0; 3], |p, (i, c)| axpy(*c, b[*i], p))
    }
    /// Minimum of threshold `j` over the loop momenta.
    pub(crate) fn minimum(&self, j: usize, b: &[V3]) -> f64 {
        let s = &self.surfaces[j];
        let p = self.total(j, b);
        let fixed: f64 = s.fixed.iter().map(|i| self.line_energy(*i, b[*i])).sum();
        (s.mass * s.mass + dot(p, p)).sqrt() + fixed - self.energy
    }

    /// Where threshold `j` alone is lowest (without the pull) and its lines at rest there: all moving lines have the
    /// same velocity. `hold` is a line kept at rest.
    fn alone(&self, j: usize, b: &[V3]) -> Option<([V3; 2], SmallVec<[usize; 4]>)> {
        let s = &self.surfaces[j];
        let p = self.total(j, b);
        let mut rest: SmallVec<[usize; 4]> = SmallVec::new();
        let at = |share: &dyn Fn(usize) -> f64| -> [V3; 2] {
            let mut x = [[0.0; 3]; 2];
            for (n, (&i, c)) in s.moving.iter().zip(&s.relation).enumerate() {
                let q = axpy(c * share(n), p, [-b[i][0], -b[i][1], -b[i][2]]);
                for l in 0..self.loops {
                    x[l] = axpy(s.inverse[l][n], q, x[l]);
                }
            }
            x
        };
        if s.mass > 0.0 {
            rest.extend(s.moving.iter().copied().filter(|i| self.mass[*i] == 0.0));
            return Some((at(&|n| self.mass[s.moving[n]] / s.mass), rest));
        }
        if s.moving.len() != 2 {
            return None;
        }
        // Two massless lines: constant between the two rest points, so the pull decides.
        let (first, second) = (at(&|n| if n == 0 { 1.0 } else { 0.0 }), at(&|n| if n == 1 { 1.0 } else { 0.0 }));
        let d: [V3; 2] = std::array::from_fn(|l| axpy(-1.0, first[l], second[l]));
        let square = dot(d[0], d[0]) + dot(d[1], d[1]);
        let t = if square > 0.0 { -(dot(first[0], d[0]) + dot(first[1], d[1])) / square } else { 0.0 };
        Some(if t <= 0.0 {
            // the second line carries nothing
            (first, SmallVec::from_slice(&[s.moving[1]]))
        } else if t >= 1.0 {
            (second, SmallVec::from_slice(&[s.moving[0]]))
        } else {
            (std::array::from_fn(|l| axpy(t, d[l], first[l])), rest)
        })
    }

    /// Loop momenta that keep the lines `rest` at rest.
    fn frame(&self, rest: &[usize], b: &[V3]) -> Option<Frame> {
        let zero = [[0.0; 3]; 2];
        let Some(&first) = rest.first() else {
            return Some(Frame { free: self.loops, slope: [1.0, 0.0], offset: zero });
        };
        let s = self.signs[first];
        if self.loops == 1 {
            let mut offset = zero;
            offset[0] = b[first].map(|x| -x / s[0]);
            return Some(Frame { free: 0, slope: [0.0; 2], offset });
        }
        for &second in &rest[1..] {
            let t = self.signs[second];
            let det = s[0] * t[1] - s[1] * t[0];
            if det.abs() > 0.5 {
                let (p, q) = (b[first], b[second]);
                return Some(Frame {
                    free: 0,
                    slope: [0.0; 2],
                    offset: [
                        std::array::from_fn(|c| (-p[c] * t[1] + q[c] * s[1]) / det),
                        std::array::from_fn(|c| (-q[c] * s[0] + p[c] * t[0]) / det),
                    ],
                });
            }
        }
        // one condition: the loop momentum with a coefficient is eliminated
        let (pivot, other) = if s[0] != 0.0 { (0, 1) } else { (1, 0) };
        if s[pivot] == 0.0 {
            return None;
        }
        let mut frame = Frame { free: 1, slope: [0.0; 2], offset: zero };
        frame.slope[other] = 1.0;
        frame.slope[pivot] = -s[other] / s[pivot];
        frame.offset[pivot] = b[first].map(|x| -x / s[pivot]);
        Some(frame)
    }

    /// Newton steps for a given structure from `start`, then the proof of optimality for the thresholds in `set`.
    /// `hold` is a line at rest by construction, for which nothing has to be proved. Returns the point and its value.
    #[allow(clippy::too_many_arguments)]
    fn try_structure(
        &self,
        b: &[V3],
        set: u32,
        binding: &[usize],
        multipliers: &mut [f64],
        rest: &[usize],
        start: &[V3; 2],
        hold: usize,
        patience: usize,
    ) -> Option<([V3; 2], f64)> {
        let frame = self.frame(rest, b)?;
        let pull = self.pull / self.energy;
        let n = 3 * frame.free;
        let count = binding.len();
        let mut y = match (frame.free, frame.slope) {
            (1, [s, _]) if self.loops == 2 => [start[if s == 1.0 { 0 } else { 1 }], [0.0; 3]],
            _ => *start,
        };
        // Coefficient of `y_m` in `X_l`.
        let coefficient = |l: usize, m: usize| -> f64 {
            if frame.free == self.loops {
                (l == m) as usize as f64
            } else if m == 0 {
                frame.slope[l]
            } else {
                0.0
            }
        };
        let point = |y: &[V3; 2]| -> [V3; 2] {
            match frame.free {
                0 => frame.offset,
                f if f == self.loops => *y,
                _ => std::array::from_fn(|l| axpy(frame.slope[l], y[0], frame.offset[l])),
            }
        };
        let mut x = point(&y);
        if n > 0 {
            let mut last = f64::INFINITY;
            let mut converged = false;
            for iteration in 0..patience {
                let mut values = [0.0; 4];
                let mut gradients = [[0.0; 6]; 4];
                let mut h = [[0.0; 6]; 6];
                for (a, &j) in binding.iter().enumerate() {
                    let s = &self.surfaces[j];
                    let mut value = -self.energy;
                    for &i in &s.fixed {
                        value += self.line_energy(i, b[i]);
                    }
                    for &i in &s.moving {
                        if rest.contains(&i) {
                            continue;
                        }
                        let p = self.momentum(i, &x, b);
                        let e = self.line_energy(i, p);
                        value += e;
                        let inverse = 1.0 / e;
                        let v = p.map(|x| x * inverse);
                        let weight = multipliers[a] * inverse;
                        let mut c = [0.0; 2];
                        for (m, c) in c.iter_mut().enumerate().take(frame.free) {
                            *c = (0..self.loops).map(|l| self.signs[i][l] * coefficient(l, m)).sum();
                        }
                        for m in 0..frame.free {
                            for r in 0..3 {
                                gradients[a][3 * m + r] += c[m] * v[r];
                                for m2 in 0..=m {
                                    for r2 in 0..3 {
                                        let one = if r == r2 { 1.0 } else { 0.0 };
                                        h[3 * m + r][3 * m2 + r2] += weight * c[m] * c[m2] * (one - v[r] * v[r2]);
                                    }
                                }
                            }
                        }
                    }
                    values[a] = value;
                }
                let mut g = [0.0; 6];
                for m in 0..frame.free {
                    for l in 0..self.loops {
                        let c = coefficient(l, m);
                        for r in 0..3 {
                            g[3 * m + r] += pull * c * x[l][r];
                        }
                        for m2 in 0..=m {
                            for r in 0..3 {
                                h[3 * m + r][3 * m2 + r] += pull * c * coefficient(l, m2);
                            }
                        }
                    }
                    for a in 0..count {
                        for r in 0..3 {
                            g[3 * m + r] += multipliers[a] * gradients[a][3 * m + r];
                        }
                    }
                }
                // Differences to the first binding threshold are the constraints.
                let mut rows = [[0.0; 6]; 4];
                rows[0] = g;
                for a in 1..count {
                    for d in 0..n {
                        rows[a][d] = gradients[a][d] - gradients[0][d];
                    }
                }
                let constraints = rows;
                if !cholesky(&mut h, &mut rows[..count], n) {
                    return None;
                }
                let product = |u: &[f64; 6], v: &[f64; 6]| (0..n).map(|d| u[d] * v[d]).sum::<f64>();
                let mut change = [0.0; 3];
                if count > 1 {
                    let mut schur = [[0.0; 3]; 3];
                    for a in 1..count {
                        change[a - 1] = values[a] - values[0] - product(&constraints[a], &rows[0]);
                        for c in 1..count {
                            schur[a - 1][c - 1] = product(&constraints[a], &rows[c]);
                        }
                    }
                    if !small_solve(&mut schur, &mut change, count - 1) {
                        return None;
                    }
                }
                let mut step = [0.0_f64; 6];
                let mut size = 0.0_f64;
                for d in 0..n {
                    step[d] = -rows[0][d] - (1..count).map(|a| rows[a][d] * change[a - 1]).sum::<f64>();
                    size = size.max(step[d].abs());
                }
                if !size.is_finite() || (iteration > patience / 4 && size > 0.5 * last && size > 1e-9 * self.energy) {
                    return None;
                }
                // A long step leaves the region where the quadratic model holds.
                let shrink = (0.5 * self.energy / size).min(1.0);
                for m in 0..frame.free {
                    for r in 0..3 {
                        y[m][r] += shrink * step[3 * m + r];
                    }
                }
                for a in 1..count {
                    multipliers[a] += shrink * change[a - 1];
                    multipliers[0] -= shrink * change[a - 1];
                }
                x = point(&y);
                last = size;
                if size < 1e-11 * self.energy {
                    converged = true;
                    break;
                }
            }
            if !converged && last > 1e-9 * self.energy {
                return None;
            }
        }
        if multipliers.iter().any(|m| !(*m >= -1e-9)) {
            return None;
        }
        let value = binding.iter().map(|j| self.value(*j, &x, b)).fold(f64::NEG_INFINITY, f64::max);
        let tolerance = 2e-10 * self.energy;
        for j in (0..self.surfaces.len()).filter(|j| set >> j & 1 == 1) {
            let v = self.value(j, &x, b);
            if !(v <= value + tolerance) || (binding.contains(&j) && v < value - tolerance) {
                return None;
            }
        }
        // Stationarity: the pull of the other lines on every line at rest must be below its own slope.
        let mut g = [[0.0; 3]; 2];
        let mut weights = [0.0; 4];
        // The direction of a very soft line is only known to rounding over its momentum.
        let mut allowed = [1e-12; 2];
        if rest.len() > 4 {
            return None;
        }
        for (a, &j) in binding.iter().enumerate() {
            for &i in &self.surfaces[j].moving {
                if let Some(z) = rest.iter().position(|z| *z == i) {
                    weights[z] += multipliers[a];
                    continue;
                }
                let p = self.momentum(i, &x, b);
                let v = multipliers[a] / self.line_energy(i, p);
                for l in 0..self.loops {
                    g[l] = axpy(self.signs[i][l] * v, p, g[l]);
                    allowed[l] += self.signs[i][l].abs() * v.abs() * 2e-15 * self.energy;
                }
            }
        }
        for l in 0..self.loops {
            g[l] = axpy(pull, x[l], g[l]);
        }
        if !rest.is_empty() {
            for (z, i) in rest.iter().enumerate() {
                let p = self.momentum(*i, &x, b);
                if dot(p, p) > 1e-18 * self.energy * self.energy {
                    return None;
                }
                if *i == hold {
                    // held by construction: as steep as needed
                    weights[z] = 1e9;
                }
            }
            // The smallest pulls that balance the rest: `w_z = c_z s_z lambda`, with `sum_z s_z w_z = -g`.
            let mut m = [[0.0; 2]; 2];
            for (z, i) in rest.iter().enumerate() {
                let s = self.signs[*i];
                for r in 0..2 {
                    for c in 0..2 {
                        m[r][c] += weights[z] * s[r] * s[c];
                    }
                }
            }
            let det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
            let trace = m[0][0] + m[1][1];
            if trace <= 0.0 {
                return None;
            }
            let lambda: [V3; 2] = if det > 1e-9 * trace * trace {
                std::array::from_fn(|r| {
                    std::array::from_fn(|c| -(m[1 - r][1 - r] * g[r][c] - m[0][1] * g[1 - r][c]) / det)
                })
            } else {
                // one direction only: `lambda` along the common combination of the loops
                let s = self.signs[rest[0]];
                let square = s[0] * s[0] + s[1] * s[1];
                let along: V3 = std::array::from_fn(|c| (s[0] * g[0][c] + s[1] * g[1][c]) / (square * trace));
                std::array::from_fn(|r| std::array::from_fn(|c| -s[r] * along[c]))
            };
            for i in rest.iter().filter(|i| **i != hold) {
                let s = self.signs[*i];
                let w = axpy(s[1], lambda[1], lambda[0].map(|x| x * s[0]));
                if !(dot(w, w) <= 1.0 + 1e-9) {
                    return None;
                }
            }
            for (z, i) in rest.iter().enumerate() {
                let s = self.signs[*i];
                let w = axpy(s[1], lambda[1], lambda[0].map(|x| x * s[0]));
                for l in 0..self.loops {
                    g[l] = axpy(weights[z] * s[l], w, g[l]);
                }
            }
        }
        let still = (0..self.loops).all(|l| g[l].iter().all(|x| x.abs() < allowed[l]));
        still.then_some((x, value))
    }

    /// Minimiser and value over `set`, if one of the known structures is right.
    fn known(&self, b: &[V3], set: u32, hold: usize, known: &mut [Structure]) -> Option<([V3; 2], f64)> {
        // The threshold with the highest minimum, if its lowest point is below all others.
        let surfaces = (0..self.surfaces.len()).filter(|j| set >> j & 1 == 1);
        if hold == NONE {
            let highest = surfaces
                .map(|j| (self.minimum(j, b), j))
                .max_by(|x, y| x.0.total_cmp(&y.0))?
                .1;
            if let Some((start, rest)) = self.alone(highest, b) {
                let below = (0..self.surfaces.len())
                    .filter(|j| set >> j & 1 == 1 && *j != highest)
                    .all(|j| self.value(j, &start, b) < self.value(highest, &start, b) + 1e-3 * self.energy);
                if below && let Some(found) = self.try_structure(b, set, &[highest], &mut [1.0], &rest, &start, hold, 14) {
                    return Some(found);
                }
            }
        }
        for index in 0..known.len() {
            let s = &mut known[index];
            let mut start = [[0.0; 3]; 2];
            let mut multipliers = s.multipliers.clone();
            for (j, m) in s.binding.iter().zip(&multipliers) {
                let (x, _) = self.alone(*j, b)?;
                for l in 0..self.loops {
                    start[l] = axpy(*m, x[l], start[l]);
                }
            }
            if let Some(found) = self.try_structure(b, set, &s.binding, &mut multipliers, &s.rest, &start, hold, 14) {
                s.uses += 1;
                s.multipliers = multipliers;
                if index > 0 && known[index].uses > known[index - 1].uses {
                    known.swap(index, index - 1);
                }
                return Some(found);
            }
        }
        None
    }

    /// Find the structure of a point found by the direct solver.
    /// `tolerance` in units of the energy decides which thresholds bind and which lines are at rest at `x`.
    fn learn(&self, b: &[V3], set: u32, hold: usize, x: &[V3; 2], tolerance: f64) -> Option<(Structure, [V3; 2], f64)> {
        let values: SmallVec<[(usize, f64); 16]> =
            (0..self.surfaces.len()).filter(|j| set >> j & 1 == 1).map(|j| (j, self.value(j, x, b))).collect();
        let largest = values.iter().fold(f64::NEG_INFINITY, |m, v| m.max(v.1));
        let binding: Small = values.iter().filter(|v| v.1 > largest - tolerance * self.energy).map(|v| v.0).collect();
        let mut rest: SmallVec<[usize; 4]> = SmallVec::new();
        for i in binding.iter().flat_map(|j| self.surfaces[*j].moving.iter().copied()) {
            let p = self.momentum(i, x, b);
            if self.mass[i] == 0.0 && dot(p, p) < (0.1 * tolerance * self.energy).powi(2) && !rest.contains(&i) {
                rest.push(i);
            }
        }
        if hold != NONE && !rest.contains(&hold) {
            rest.insert(0, hold);
        }
        // Subsets of up to four binding thresholds, small ones first.
        let n = binding.len();
        let mut sets: Vec<u32> = (1_u32..1 << n.min(16)).filter(|s| s.count_ones() <= 4).collect();
        sets.sort_by_key(|s| s.count_ones());
        for chosen in sets.into_iter().take(1200) {
            let binding: SmallVec<[usize; 4]> = (0..n).filter(|a| chosen >> a & 1 == 1).map(|a| binding[a]).collect();
            let count = binding.len();
            // Multipliers from the stationarity along the free loops at `x`.
            let mut multipliers: SmallVec<[f64; 4]> = SmallVec::from_elem(1.0 / count as f64, count);
            if count > 1 {
                let gradient = |j: usize| -> [f64; 6] {
                    let mut g = [0.0; 6];
                    for &i in self.surfaces[j].moving.iter().filter(|i| !rest.contains(i)) {
                        let p = self.momentum(i, x, b);
                        let e = self.line_energy(i, p);
                        for l in 0..self.loops {
                            for c in 0..3 {
                                g[3 * l + c] += self.signs[i][l] * p[c] / e;
                            }
                        }
                    }
                    // Directions which move a line at rest do not count.
                    for i in &rest {
                        let s = self.signs[*i];
                        let square = s[0] * s[0] + s[1] * s[1];
                        for c in 0..3 {
                            let along = (s[0] * g[c] + s[1] * g[3 + c]) / square;
                            g[c] -= along * s[0];
                            g[3 + c] -= along * s[1];
                        }
                    }
                    g
                };
                let g: SmallVec<[[f64; 6]; 4]> = binding.iter().map(|j| gradient(*j)).collect();
                let product = |u: &[f64; 6], v: &[f64; 6]| (0..6).map(|d| u[d] * v[d]).sum::<f64>();
                let mut m = [[0.0; 3]; 3];
                let mut v = [0.0; 3];
                let difference = |a: usize| -> [f64; 6] { std::array::from_fn(|d| g[a][d] - g[0][d]) };
                for a in 1..count {
                    v[a - 1] = -product(&difference(a), &g[0]);
                    for c in 1..count {
                        m[a - 1][c - 1] = product(&difference(a), &difference(c));
                    }
                    m[a - 1][a - 1] += 1e-12;
                }
                // Almost equal thresholds leave their shares open here; the Newton steps find them.
                let clear = small_solve(&mut m, &mut v, count - 1);
                let inside = |x: &f64| (-0.05..=1.05).contains(x);
                if clear && v[..count - 1].iter().all(inside) && inside(&(1.0 - v[..count - 1].iter().sum::<f64>())) {
                    multipliers[1..].copy_from_slice(&v[..count - 1]);
                    multipliers[0] = 1.0 - v[..count - 1].iter().sum::<f64>();
                } else if tolerance <= 1e-7 {
                    continue;
                }
            }
            let mut found = multipliers.clone();
            if let Some((point, value)) = self.try_structure(b, set, &binding, &mut found, &rest, x, hold, 40) {
                return Some((Structure { binding, multipliers: found, rest, uses: 1 }, point, value));
            }
        }
        None
    }

    /// Geometry of a problem (diagnostics).
    pub(crate) fn describe(&self, b: &[V3], set: u32) -> String {
        let mut out = String::new();
        for j in (0..self.surfaces.len()).filter(|j| set >> j & 1 == 1) {
            let s = &self.surfaces[j];
            let p = self.total(j, b);
            out += &format!("[{:?}+{:?} m {} |P| {:.3e} min {:.6e}] ", s.moving, s.fixed, s.mass, dot(p, p).sqrt(), self.minimum(j, b));
        }
        let x = if self.loops == 1 { self.near::<1>(b, set, NONE) } else { self.near::<2>(b, set, NONE) };
        if let Some(x) = x {
            out += &format!("near {x:?}");
            for j in (0..self.surfaces.len()).filter(|j| set >> j & 1 == 1) {
                let p: Vec<f64> = self.surfaces[j].moving.iter().map(|i| dot(self.momentum(*i, &x, b), self.momentum(*i, &x, b)).sqrt()).collect();
                out += &format!(" f{j} = {:.10e} lines {p:?};", self.value(j, &x, b));
            }
        }
        out.push_str(&format!("masses {:?} signs {:?} b {:?}", self.mass, self.signs, &b[..self.mass.len()]));
        out
    }

    fn problem<const N: usize>(&self, b: &[V3], set: u32) -> Problem<N> {
        let mut used = [u32::MAX; 32];
        let mut terms = SmallVec::new();
        let mut members = SmallVec::new();
        let mut scale = self.energy;
        let mut surfaces = 0;
        for s in self.surfaces.iter().enumerate().filter(|(j, _)| set >> j & 1 == 1).map(|(_, s)| s) {
            for &i in s.moving.iter().chain(&s.fixed) {
                if used[i] == u32::MAX {
                    used[i] = terms.len() as u32;
                    scale = b[i].iter().fold(scale, |s, x| s.max(x.abs()));
                    let signs = std::array::from_fn(|l| self.signs[i][l]);
                    terms.push(Problem::<N>::term(signs, b[i], self.mass[i] * self.mass[i]));
                }
                members.push((surfaces, used[i], 1.0));
            }
            surfaces += 1;
        }
        let shifts = std::iter::repeat_n(-self.energy, surfaces as usize).collect();
        Problem::from_parts(terms, members, shifts, scale)
    }

    /// Minimiser over `set`, with the line `hold` at rest if there is one.
    fn minimise(&self, b: &[V3], set: u32, hold: usize, memory: &mut Memory) -> Option<([V3; 2], f64)> {
        memory.solved += 1;
        let entry = match memory.known.iter().position(|x| x.0 == set && x.1 == hold) {
            Some(entry) => entry,
            None => {
                memory.known.push((set, hold, Vec::new()));
                memory.known.len() - 1
            }
        };
        if let Some(found) = self.known(b, set, hold, &mut memory.known[entry].2) {
            return Some(found);
        }
        memory.direct += 1;
        let x = if self.loops == 1 { self.direct::<1>(b, set, hold) } else { self.direct::<2>(b, set, hold) };
        let learnt = match &x {
            Some(x) => self.learn(b, set, hold, x, 1e-7),
            None => {
                let x = if self.loops == 1 { self.near::<1>(b, set, hold) } else { self.near::<2>(b, set, hold) };
                x.and_then(|x| [1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2].iter().find_map(|t| self.learn(b, set, hold, &x, *t)))
            }
        };
        if let Some((structure, x, value)) = learnt {
            let known = &mut memory.known[entry].2;
            if known.len() < 12 && !known.iter().any(|s| s.binding == structure.binding && s.rest == structure.rest) {
                known.push(structure);
            }
            return Some((x, value));
        }
        let Some(x) = x else {
            memory.failed += 1;
            return None;
        };
        let value = (0..self.surfaces.len())
            .filter(|j| set >> j & 1 == 1)
            .map(|j| self.value(j, &x, b))
            .fold(f64::NEG_INFINITY, f64::max);
        Some((x, value))
    }

    fn direct<const N: usize>(&self, b: &[V3], set: u32, hold: usize) -> Option<[V3; 2]> {
        let problem = self.problem::<N>(b, set);
        let pull = self.pull / self.energy;
        let k = if hold == NONE {
            problem.minimise_or_tip(pull, self.energy)?
        } else {
            let signs = std::array::from_fn(|l| self.signs[hold][l]);
            problem.minimise_with_rest(signs, b[hold], pull)?
        };
        let mut out = [[0.0; 3]; 2];
        out[..N].copy_from_slice(&k);
        Some(out)
    }

    /// A point close to the minimiser where the direct solver gives up.
    fn near<const N: usize>(&self, b: &[V3], set: u32, hold: usize) -> Option<[V3; 2]> {
        let rest = (hold != NONE).then(|| (std::array::from_fn(|l| self.signs[hold][l]), b[hold]));
        let k = self.problem::<N>(b, set).approximate(rest, self.pull / self.energy)?;
        let mut out = [[0.0; 3]; 2];
        out[..N].copy_from_slice(&k);
        Some(out)
    }

    /// Lines whose rest makes two thresholds of `set` equal.
    fn merging_lines(&self, b: &[V3], set: u32) -> Small {
        let mut out = Small::new();
        for i in 0..self.signs.len() {
            let used = (0..self.surfaces.len()).any(|j| set >> j & 1 == 1 && self.surfaces[j].moving.contains(&i));
            if self.mass[i] != 0.0 || !used {
                continue;
            }
            let signs = std::array::from_fn(|l| self.signs[i][l]);
            if self.problem::<2>(b, set).merges_with_rest(signs, b[i]) {
                out.push(i);
            }
        }
        out
    }

    /// Deepest point of the thresholds in `set` and the largest threshold value there; `None` if the solver fails.
    pub(crate) fn deepest(&self, b: &[V3], set: u32, memory: &mut Memory) -> Option<([V3; 2], f64)> {
        let mut best = None;
        if self.rest && self.loops == 2 {
            let lines = match memory.merging.iter().find(|x| x.0 == set) {
                Some(x) => x.1.clone(),
                None => {
                    let lines = self.merging_lines(b, set);
                    memory.merging.push((set, lines.clone()));
                    lines
                }
            };
            for i in lines {
                if let Some((x, value)) = self.minimise(b, set, i, memory)
                    // as REST_MARGIN of the solver
                    && value < -1e-8 * self.energy
                    && best.is_none_or(|(_, v)| value < v)
                {
                    best = Some((x, value));
                }
            }
        }
        let (mut x, value) = match best {
            Some(best) => best,
            None => self.minimise(b, set, NONE, memory)?,
        };
        // A coordinate at rest is exactly zero: the recorded evaluations treat such components as constants.
        for x in x.iter_mut().flatten() {
            if x.abs() < 1e-9 {
                *x = 0.0;
            }
        }
        Some((x, value))
    }

    /// Start points for the thresholds in `existing`, as GammaLoop chooses them.
    pub(crate) fn starts(&self, b: &[V3], existing: u32, memory: &mut Memory) -> Starts {
        let mut out = Starts { existing, ..Default::default() };
        if existing == 0 {
            return out;
        }
        let Some((center, depth)) = self.deepest(b, existing, memory) else {
            out.uncertain = true;
            return out;
        };
        out.deepest = center;
        out.uncertain = (depth - INSIDE).abs() < 1e-9;
        if depth < INSIDE {
            out.count = 1;
            out.mask[0] = existing;
            out.center[0] = center;
            return out;
        }
        // Candidate sets from the largest size down; a set with a common point is accepted and its subsets are skipped.
        let present: SmallVec<[u32; 16]> =
            (0..self.surfaces.len() as u32).filter(|j| existing >> j & 1 == 1).collect();
        let n = present.len();
        let expand = |set: u32| (0..n).filter(|a| set >> a & 1 == 1).map(|a| 1_u32 << present[a]).sum::<u32>();
        let mut solve = |set: u32| -> Option<[V3; 2]> {
            match self.deepest(b, expand(set), memory) {
                Some((center, depth)) => {
                    out.uncertain |= (depth - INSIDE).abs() < 1e-9;
                    (depth < INSIDE).then_some(center)
                }
                None => {
                    out.uncertain = true;
                    None
                }
            }
        };
        let mut disjoint: Vec<u32> = Vec::new();
        for a in 0..n {
            for c in a + 1..n {
                let set = 1_u32 << a | 1 << c;
                if solve(set).is_none() {
                    disjoint.push(set);
                }
            }
        }
        let mut sets: Vec<u32> = (1_u32..1 << n).collect();
        sets.sort_by_key(|x| (std::cmp::Reverse(x.count_ones()), *x));
        let mut found: Vec<(u32, [V3; 2])> = Vec::new();
        for set in sets {
            if found.len() == MOST {
                break;
            }
            if found.iter().any(|f| f.0 & set == set) || disjoint.iter().any(|d| d & set == *d) {
                continue;
            }
            if let Some(center) = solve(set) {
                found.push((set, center));
            }
        }
        out.count = found.len();
        for (g, (set, center)) in found.into_iter().enumerate() {
            out.mask[g] = expand(set);
            out.center[g] = center;
        }
        out
    }
}
