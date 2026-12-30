//! A direct solver for the center of a set of threshold surfaces.
//!
//! The threshold SOCP asks for the point `k` that minimises the largest surface value
//! `max_j f_j(k)`, `f_j(k) = sum_i c_ji e_i(k) + s_j`, `e_i(k) = sqrt(|sum_l sigma_il k_l + p_i|^2 + m_i^2)`, for one to
//! three loop momenta. That point is not unique if the binding surfaces do not depend on every loop momentum, so this
//! module minimises `max_j f_j(k) + eps |k|^2/(2 e_cm)` with a small `eps`: a line that no binding surface constrains
//! stays at rest. Its answer is only a proposal: the caller accepts it if the strict interior test passes and otherwise
//! solves the full conic problem, so a failure here never decides that surfaces are disjoint.
use super::ThresholdSocp;
use clarabel::solver::{NonnegativeConeT, SecondOrderConeT};
use smallvec::SmallVec;

pub(crate) struct Term<const N: usize> {
    /// coefficients of the loop momenta
    signs: [f64; N],
    offset: [f64; 3],
    mass_squared: f64,
}

pub(crate) struct Problem<const N: usize> {
    terms: SmallVec<[Term<N>; 16]>,
    /// (surface, term, multiplicity), ordered by surface
    members: SmallVec<[(u32, u32, f64); 48]>,
    shifts: SmallVec<[f64; 16]>,
    scale: f64,
}

type Values = SmallVec<[f64; 16]>;

impl<const N: usize> Problem<N> {
    pub(crate) fn term(signs: [f64; N], offset: [f64; 3], mass_squared: f64) -> Term<N> {
        Term { signs, offset, mass_squared }
    }

    /// Terms, `(surface, term, multiplicity)` ordered by surface, constants of the surfaces, and the energy scale.
    pub(crate) fn from_parts(
        terms: SmallVec<[Term<N>; 16]>,
        members: SmallVec<[(u32, u32, f64); 48]>,
        shifts: SmallVec<[f64; 16]>,
        scale: f64,
    ) -> Self {
        Self { terms, members, shifts, scale }
    }

    /// Largest surface value at `k`.
    pub(crate) fn depth(&self, k: &[[f64; 3]; N]) -> f64 {
        let (mut f, mut e): (Values, _) = (SmallVec::new(), SmallVec::new());
        self.evaluate(k, 0.0, &mut f, &mut e);
        f.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    }

    /// [`Self::minimise`] compared with the points where massless lines are at rest, which are known exactly.
    pub(crate) fn minimise_or_tip(&self, pull: f64, energy: f64) -> Option<[[f64; 3]; N]> {
        let (mut f, mut e): (Values, _) = (SmallVec::new(), SmallVec::new());
        let mut value = |k: &[[f64; 3]; N]| {
            self.evaluate(k, 0.0, &mut f, &mut e);
            let square: f64 = k.iter().flatten().map(|x| x * x).sum();
            f.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 0.5 * pull * square
        };
        let solved = self.minimise(pull).map(|k| (value(&k), k));
        let mut tip: Option<(f64, [[f64; 3]; N])> = None;
        let massless: SmallVec<[&Term<N>; 16]> = self.terms.iter().filter(|t| t.mass_squared == 0.0).collect();
        for (a, t) in massless.iter().enumerate() {
            if N == 1 && t.signs[0] != 0.0 {
                let k = std::array::from_fn(|_| std::array::from_fn(|c| -t.offset[c] / t.signs[0]));
                let v = value(&k);
                if tip.is_none_or(|tip| v < tip.0) {
                    tip = Some((v, k));
                }
            }
            for u in massless[a + 1..].iter().filter(|_| N == 2) {
                let det = t.signs[0] * u.signs[1] - t.signs[1] * u.signs[0];
                if det.abs() > 0.5 {
                    let k = std::array::from_fn(|l| {
                        std::array::from_fn(|c| {
                            if l == 0 {
                                (-t.offset[c] * u.signs[1] + u.offset[c] * t.signs[1]) / det
                            } else {
                                (-u.offset[c] * t.signs[0] + t.offset[c] * u.signs[0]) / det
                            }
                        })
                    });
                    let v = value(&k);
                    if tip.is_none_or(|tip| v < tip.0) {
                        tip = Some((v, k));
                    }
                }
            }
        }
        match (solved, tip) {
            (Some(b), Some(t)) if t.0 <= b.0 + 1e-12 * energy => Some(t.1),
            (Some(b), _) => Some(b.1),
            (None, None) => None,
            // The solver gave up: the tip is the minimum if no nearby point is lower (the function is convex).
            (None, Some(t)) => {
                let mut lowest = true;
                for step in [1e-3, 1.0, -1e-3, -1.0] {
                    for c in 0..3 {
                        for l in 0..N {
                            let mut k = t.1;
                            k[l][c] += step;
                            lowest &= value(&k) >= t.0;
                        }
                        for other in [step, -step] {
                            if N == 2 {
                                let mut k = t.1;
                                k[0][c] += step;
                                k[1][c] += other;
                                lowest &= value(&k) >= t.0;
                            }
                        }
                    }
                }
                lowest.then_some(t.1)
            }
        }
    }

    fn new(socp: &ThresholdSocp, surfaces: usize) -> Option<Self> {
        let cones = &socp.cones[2..];
        let k_offset = 1 + cones.len();
        let mut terms = SmallVec::new();
        let mut row = 1 + surfaces;
        for (index, cone) in cones.iter().enumerate() {
            let SecondOrderConeT(dimension @ 4..=5) = cone else {
                return None;
            };
            if socp.a[row][1 + index] != -1.0 {
                return None;
            }
            let mut term = Term { signs: [0.0; N], offset: [0.0; 3], mass_squared: 0.0 };
            for l in 0..N {
                term.signs[l] = -socp.a[row + 1][k_offset + 3 * l];
            }
            // The three spatial rows are the same combination of the loop momenta, component by component.
            for c in 0..3 {
                term.offset[c] = socp.b[row + 1 + c];
                for l in 0..N {
                    for other in 0..3 {
                        let expected = if other == c { -term.signs[l] } else { 0.0 };
                        if socp.a[row + 1 + c][k_offset + 3 * l + other] != expected {
                            return None;
                        }
                    }
                }
            }
            if *dimension == 5 {
                term.mass_squared = socp.b[row + 4] * socp.b[row + 4];
            }
            terms.push(term);
            row += dimension;
        }
        let mut members = SmallVec::new();
        for j in 0..surfaces {
            for i in 0..cones.len() {
                let c = socp.a[1 + j][1 + i];
                if c != 0.0 {
                    members.push((j as u32, i as u32, c));
                }
            }
        }
        let shifts = (0..surfaces).map(|j| -socp.b[1 + j]).collect();
        let scale = socp.b.iter().fold(0.0_f64, |scale, b| scale.max(b.abs()));
        (scale.is_finite() && scale > 0.0).then_some(Self { terms, members, shifts, scale })
    }

    /// `1/e_i`, the velocities `n_i = v_i/e_i`, and the surface values.
    #[inline]
    fn evaluate(&self, k: &[[f64; 3]; N], smoothing: f64, f: &mut Values, inverse: &mut SmallVec<[(f64, [f64; 3]); 16]>) {
        f.clear();
        f.extend_from_slice(&self.shifts);
        inverse.clear();
        let mut energies: Values = SmallVec::new();
        for term in &self.terms {
            let mut v = term.offset;
            for l in 0..N {
                for c in 0..3 {
                    v[c] += term.signs[l] * k[l][c];
                }
            }
            let energy =
                (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + term.mass_squared + smoothing * smoothing).sqrt();
            let i = 1.0 / energy;
            inverse.push((i, [v[0] * i, v[1] * i, v[2] * i]));
            energies.push(energy);
        }
        for &(j, i, c) in &self.members {
            f[j as usize] += c * energies[i as usize];
        }
    }

    /// Cholesky solve of `m x = v` for the first `3 N` entries.
    #[inline]
    fn solve(m: &mut [[f64; 9]; 9], v: &mut [f64; 9]) -> bool {
        let d = 3 * N;
        let lift = 1e-14 * (0..d).map(|a| m[a][a]).fold(0.0, f64::max);
        for a in 0..d {
            for b in 0..=a {
                let mut sum = m[a][b];
                for c in 0..b {
                    sum -= m[a][c] * m[b][c];
                }
                if a == b {
                    sum += lift;
                    if sum.is_nan() || sum <= 0.0 {
                        return false;
                    }
                    m[a][a] = 1.0 / sum.sqrt();
                } else {
                    m[a][b] = sum * m[b][b];
                }
            }
        }
        for a in 0..d {
            for c in 0..a {
                v[a] -= m[a][c] * v[c];
            }
            v[a] *= m[a][a];
        }
        for a in (0..d).rev() {
            for c in a + 1..d {
                v[a] -= m[c][a] * v[c];
            }
            v[a] *= m[a][a];
        }
        true
    }

    /// Least-squares point of all momenta, a cheap start inside or near every surface.
    fn start(&self) -> Option<[[f64; 3]; N]> {
        let (mut m, mut v) = ([[0.0; 9]; 9], [0.0; 9]);
        for term in &self.terms {
            for a in 0..N {
                for c in 0..3 {
                    v[3 * a + c] -= term.signs[a] * term.offset[c];
                    for b in 0..N {
                        m[3 * a + c][3 * b + c] += term.signs[a] * term.signs[b];
                    }
                }
            }
        }
        Self::solve(&mut m, &mut v).then(|| std::array::from_fn(|l| [v[3 * l], v[3 * l + 1], v[3 * l + 2]]))
    }

    /// Weighted sum of the energy Hessians, `sum_i W_i (1 - n n^T)/e_i` on the loop momenta of term `i`, plus the pull;
    /// lower triangle.
    #[inline]
    fn curvature(&self, weights: &[f64], e: &[(f64, [f64; 3])], pull: f64) -> [[f64; 9]; 9] {
        let mut h = [[0.0; 9]; 9];
        for ((term, w), (inverse, n)) in self.terms.iter().zip(weights).zip(e) {
            let w = w * inverse;
            let mut block = [[0.0; 3]; 3];
            for x in 0..3 {
                for y in 0..=x {
                    block[x][y] = -w * n[x] * n[y];
                }
                block[x][x] += w;
            }
            for a in 0..N {
                for b in 0..=a {
                    let s = term.signs[a] * term.signs[b];
                    if s != 0.0 {
                        for x in 0..3 {
                            for y in 0..3 {
                                h[3 * a + x][3 * b + y] += s * block[x.max(y)][x.min(y)];
                            }
                        }
                    }
                }
            }
        }
        for (a, row) in h.iter_mut().enumerate().take(3 * N) {
            row[a] += pull;
        }
        h
    }

    /// Surface gradients, and the weight of every energy for the given surface weights.
    #[inline]
    fn slopes(
        &self,
        surface_weights: &[f64],
        e: &[(f64, [f64; 3])],
        gradients: &mut SmallVec<[[f64; 9]; 16]>,
        weights: &mut Values,
    ) {
        gradients.clear();
        gradients.resize(surface_weights.len(), [0.0; 9]);
        weights.clear();
        weights.resize(self.terms.len(), 0.0);
        for &(j, i, c) in &self.members {
            weights[i as usize] += c * surface_weights[j as usize];
            let n = &e[i as usize].1;
            let signs = &self.terms[i as usize].signs;
            for l in 0..N {
                for x in 0..3 {
                    gradients[j as usize][3 * l + x] += c * signs[l] * n[x];
                }
            }
        }
    }

    /// `min_r r - mu sum_j log((r - f_j)/mu)` and its minimiser `r`, where `sum_j mu/(r - f_j) = 1`.
    #[inline]
    fn barrier(f: &[f64], mu: f64) -> (f64, f64) {
        let maximum = f.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        // The root lies in [max + mu, max + n mu]; the sum is convex and decreasing, so Newton from the left is monotone.
        let mut r = maximum + mu;
        if f.len() > 1 {
            for _ in 0..40 {
                let (mut sum, mut slope) = (-1.0, 0.0);
                for value in f {
                    let w = mu / (r - value);
                    sum += w;
                    slope += w * w;
                }
                let step = mu * sum / slope;
                r += step;
                if step.abs() <= 1e-10 * mu {
                    break;
                }
            }
        }
        (r - mu * f.iter().map(|value| ((r - value) / mu).ln()).sum::<f64>(), r)
    }

    /// Newton with line search for the log-barrier function at fixed `mu` and `smoothing`; returns `r`.
    fn descend(&self, k: &mut [[f64; 3]; N], mu: f64, smoothing: f64, pull: f64) -> Option<f64> {
        let d = 3 * N;
        let square = |k: &[[f64; 3]; N]| 0.5 * pull * k.iter().flatten().map(|x| x * x).sum::<f64>();
        let (mut f, mut trial_f): (Values, Values) = (SmallVec::new(), SmallVec::new());
        let (mut e, mut trial_e) = (SmallVec::new(), SmallVec::new());
        let (mut gradients, mut weights) = (SmallVec::new(), SmallVec::new());
        self.evaluate(k, smoothing, &mut f, &mut e);
        let (mut value, mut r) = Self::barrier(&f, mu);
        value += square(k);
        for _ in 0..40 {
            let w: Values = f.iter().map(|value| mu / (r - value)).collect();
            self.slopes(&w, &e, &mut gradients, &mut weights);
            let mut h = self.curvature(&weights, &e, pull);
            let mut g = [0.0; 9];
            let (mut u, mut total) = ([0.0; 9], 0.0);
            for (a, g) in g.iter_mut().enumerate().take(d) {
                *g = pull * k[a / 3][a % 3];
            }
            for (gradient, w) in gradients.iter().zip(&w) {
                let w2 = w * w / mu;
                total += w2;
                for a in 0..d {
                    g[a] += w * gradient[a];
                    u[a] += w2 * gradient[a];
                    for b in 0..=a {
                        h[a][b] += w2 * gradient[a] * gradient[b];
                    }
                }
            }
            for a in 0..d {
                for b in 0..=a {
                    h[a][b] -= u[a] * u[b] / total;
                }
            }
            let mut step = g;
            if !Self::solve(&mut h, &mut step) {
                return None;
            }
            let decrement: f64 = (0..d).map(|a| step[a] * g[a]).sum();
            if !decrement.is_finite() {
                return None;
            }
            if decrement <= 1e-4 * mu.min(smoothing) {
                break;
            }
            let mut length = 1.0;
            loop {
                let trial: [[f64; 3]; N] =
                    std::array::from_fn(|l| std::array::from_fn(|c| k[l][c] - length * step[3 * l + c]));
                self.evaluate(&trial, smoothing, &mut trial_f, &mut trial_e);
                let (trial_value, trial_r) = Self::barrier(&trial_f, mu);
                let trial_value = trial_value + square(&trial);
                if trial_value <= value - 0.1 * length * decrement {
                    *k = trial;
                    value = trial_value;
                    r = trial_r;
                    std::mem::swap(&mut f, &mut trial_f);
                    std::mem::swap(&mut e, &mut trial_e);
                    break;
                }
                length *= 0.5;
                if length < 1e-9 {
                    return Some(r);
                }
            }
        }
        Some(r)
    }

    /// Whether some surface with the massless term `i` coincides with one without it wherever that line is at rest, so
    /// that the two thresholds merge at the soft point of the line.
    fn merges_at_rest(&self, i: usize) -> bool {
        let term = &self.terms[i];
        let Some(l) = (0..N).find(|l| term.signs[*l] != 0.0) else {
            return false;
        };
        let with: SmallVec<[usize; 16]> =
            self.members.iter().filter(|(_, term, _)| *term as usize == i).map(|(j, ..)| *j as usize).collect();
        let (mut f, mut e): (Values, _) = (SmallVec::new(), SmallVec::new());
        // Two points with the line at rest and otherwise generic momenta.
        let mut pairs: SmallVec<[(usize, usize); 16]> =
            with.iter().flat_map(|a| (0..self.shifts.len()).filter(|b| !with.contains(b)).map(move |b| (*a, b))).collect();
        for generic in [[0.31, -0.17, 0.23], [-0.11, 0.29, 0.19]] {
            let mut k: [[f64; 3]; N] = std::array::from_fn(|m| {
                std::array::from_fn(|c| self.scale * generic[(c + m) % 3] * (1.0 + 0.3 * m as f64))
            });
            for c in 0..3 {
                let others: f64 = (0..N).filter(|m| *m != l).map(|m| term.signs[m] * k[m][c]).sum();
                k[l][c] = -(term.offset[c] + others) / term.signs[l];
            }
            self.evaluate(&k, 0.0, &mut f, &mut e);
            pairs.retain(|(a, b)| (f[*a] - f[*b]).abs() < 1e-9 * self.scale);
        }
        !pairs.is_empty()
    }

    /// The same surfaces with the massless term `i` kept at rest.
    fn held(&self, i: usize) -> Self {
        /// Larger than any slope of a surface in one momentum, so that the line stays exactly at rest.
        const HOLD: f64 = 6.0;
        let mut held = Self {
            terms: self
                .terms
                .iter()
                .map(|term| Term { signs: term.signs, offset: term.offset, mass_squared: term.mass_squared })
                .collect(),
            members: self.members.clone(),
            shifts: self.shifts.clone(),
            scale: self.scale,
        };
        held.members.extend((0..self.shifts.len()).map(|j| (j as u32, i as u32, HOLD)));
        held
    }

    fn massless_term(&self, signs: [f64; N], offset: [f64; 3]) -> Option<usize> {
        self.terms.iter().position(|t| t.mass_squared == 0.0 && t.signs == signs && t.offset == offset)
    }

    /// [`Self::merges_at_rest`] for the massless line with these signs and offset.
    pub(crate) fn merges_with_rest(&self, signs: [f64; N], offset: [f64; 3]) -> bool {
        self.massless_term(signs, offset).is_some_and(|i| self.merges_at_rest(i))
    }

    /// [`Self::minimise`] with the massless line with these signs and offset kept at rest.
    pub(crate) fn minimise_with_rest(&self, signs: [f64; N], offset: [f64; 3], pull: f64) -> Option<[[f64; 3]; N]> {
        self.held(self.massless_term(signs, offset)?).minimise(pull)
    }

    /// The deepest point with one line at rest that makes two thresholds merge, if there is such a line and the point
    /// lies inside every surface by at least `margin`.
    ///
    /// Along rays from such a center the line stays soft or hard together with the sampled point, so the counterterms
    /// of the merging thresholds cancel at its soft point. From any other center they land there at different points,
    /// and `|F|` of a two-loop space is not integrable.
    pub(crate) fn rest_point(&self, pull: f64, margin: f64) -> Option<[[f64; 3]; N]> {
        if N < 2 {
            return None;
        }
        let mut best: Option<(f64, [[f64; 3]; N])> = None;
        let (mut f, mut e): (Values, _) = (SmallVec::new(), SmallVec::new());
        for i in 0..self.terms.len() {
            if self.terms[i].mass_squared != 0.0 || !self.merges_at_rest(i) {
                continue;
            }
            let Some(k) = self.held(i).minimise(pull) else {
                continue;
            };
            self.evaluate(&k, 0.0, &mut f, &mut e);
            let value = f.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            if value < -margin && best.as_ref().is_none_or(|best| value < best.0) {
                best = Some((value, k));
            }
        }
        best.map(|(_, k)| k)
    }

    /// A point close to the minimiser, for problems where [`Self::minimise`] gives up: the end of the barrier path.
    /// `rest` is a massless line kept at rest.
    pub(crate) fn approximate(&self, rest: Option<([f64; N], [f64; 3])>, pull: f64) -> Option<[[f64; 3]; N]> {
        if let Some((signs, offset)) = rest {
            return self.held(self.massless_term(signs, offset)?).approximate(None, pull);
        }
        let mut k = self.start()?;
        let mut mu = 0.1;
        while mu > 0.5e-11 {
            let before = k;
            if self.descend(&mut k, mu * self.scale, mu * self.scale, pull).is_none() {
                k = before;
            }
            mu *= 0.1;
        }
        k.iter().flatten().all(|x| x.is_finite()).then_some(k)
    }

    /// The minimiser of `max_j f_j(k) + pull |k|^2/2`.
    ///
    /// The log-barrier path leads close to it. There the non-binding surfaces still push a direction that no binding
    /// surface fixes, against the weak pull alone. Primal-dual steps, which treat slacks and multipliers as separate
    /// variables, remove them: a multiplier far below its slack is set to zero.
    fn minimise(&self, pull: f64) -> Option<[[f64; 3]; N]> {
        const SMOOTHING: f64 = 1e-9;
        const MU: f64 = 1e-14;
        let d = 3 * N;
        let mut k = self.start()?;
        let (mut mu, mut r) = (0.1, 0.0);
        while mu > 0.5e-5 {
            r = self.descend(&mut k, mu * self.scale, mu * self.scale, pull)?;
            mu *= 0.1;
        }
        mu *= 10.0;
        let mut smoothing = mu;
        while smoothing > 1.5 * SMOOTHING {
            smoothing *= 0.1;
            r = self.descend(&mut k, mu * self.scale, smoothing * self.scale, pull)?;
        }
        let smoothing = smoothing * self.scale;
        let mut target = mu * self.scale;
        let (mut f, mut e): (Values, _) = (SmallVec::new(), SmallVec::new());
        self.evaluate(&k, smoothing, &mut f, &mut e);
        let mut slacks: Values = f.iter().map(|value| r - value).collect();
        let mut multipliers: Values = slacks.iter().map(|slack| target / slack).collect();
        let mut binding: SmallVec<[bool; 16]> = SmallVec::from_elem(true, f.len());
        let (mut gradients, mut weights) = (SmallVec::new(), SmallVec::new());
        let mut moved = f64::INFINITY;
        for _ in 0..60 {
            self.evaluate(&k, smoothing, &mut f, &mut e);
            self.slopes(&multipliers, &e, &mut gradients, &mut weights);
            let mut stationarity = [0.0; 9];
            for (a, value) in stationarity.iter_mut().enumerate().take(d) {
                *value =
                    pull * k[a / 3][a % 3] + gradients.iter().zip(&multipliers).map(|(g, l)| l * g[a]).sum::<f64>();
            }
            let excess = multipliers.iter().sum::<f64>() - 1.0;
            let slope_error = stationarity.iter().fold(excess.abs(), |error, value| error.max(value.abs()));
            let (mut surface_error, mut gap) = (0.0_f64, 0.0_f64);
            for j in (0..f.len()).filter(|j| binding[*j]) {
                surface_error = surface_error.max((f[j] + slacks[j] - r).abs());
                gap = gap.max((slacks[j] * multipliers[j] - target).abs());
            }
            // Follow the path: tighten only once the current target is reached to its own accuracy.
            if surface_error <= target.max(1e-12 * self.scale) && gap <= target && slope_error <= 1e-6 {
                if target <= 1e-9 * self.scale {
                    for j in 0..f.len() {
                        if binding[j] && multipliers[j] * self.scale < 1e-3 * slacks[j] {
                            binding[j] = false;
                            multipliers[j] = 0.0;
                        }
                    }
                }
                // At a rounded tip the slopes are only as accurate as rounding over smoothing, so the last step decides.
                if target <= MU * self.scale && moved <= 1e-10 * self.scale {
                    // A surface dropped as non-binding must still lie below the binding ones.
                    let below = f.iter().zip(&binding).all(|(f, binding)| *binding || *f <= r + 1e-9 * self.scale);
                    return below.then_some(k);
                }
                target = (0.1 * target).max(MU * self.scale);
            }
            let mut h = self.curvature(&weights, &e, pull);
            let (mut u, mut total, mut sum) = ([0.0; 9], 0.0, excess);
            let mut step: [f64; 9] = stationarity.map(|value| -value);
            for j in (0..f.len()).filter(|j| binding[*j]) {
                let (s, l, g) = (slacks[j], multipliers[j], &gradients[j]);
                let w = l / s;
                let c = target / s - l + w * (f[j] + s - r);
                total += w;
                sum += c;
                for a in 0..d {
                    step[a] -= c * g[a];
                    u[a] += w * g[a];
                    for b in 0..=a {
                        h[a][b] += w * g[a] * g[b];
                    }
                }
            }
            for a in 0..d {
                step[a] += u[a] * sum / total;
                for b in 0..=a {
                    h[a][b] -= u[a] * u[b] / total;
                }
            }
            if !Self::solve(&mut h, &mut step) || step.iter().any(|value| !value.is_finite()) {
                return None;
            }
            let dr = ((0..d).map(|a| u[a] * step[a]).sum::<f64>() + sum) / total;
            let (mut primal, mut dual) = (1.0_f64, 1.0_f64);
            let mut changes: SmallVec<[(f64, f64); 16]> = SmallVec::from_elem((0.0, 0.0), f.len());
            for j in (0..f.len()).filter(|j| binding[*j]) {
                let (s, l) = (slacks[j], multipliers[j]);
                let ds = dr - (f[j] + s - r) - (0..d).map(|a| gradients[j][a] * step[a]).sum::<f64>();
                let dl = (target - s * l - l * ds) / s;
                if ds < 0.0 {
                    primal = primal.min(-0.995 * s / ds);
                }
                if dl < 0.0 {
                    dual = dual.min(-0.995 * l / dl);
                }
                changes[j] = (ds, dl);
            }
            moved = 0.0;
            for a in 0..d {
                k[a / 3][a % 3] += primal * step[a];
                moved = moved.max(step[a].abs());
            }
            r += primal * dr;
            for (j, (ds, dl)) in changes.into_iter().enumerate() {
                slacks[j] += primal * ds;
                multipliers[j] += dual * dl;
            }
        }
        None
    }
}

/// Strength of the pull towards the origin of the active loop momenta, in units of `1/e_cm`. It makes the center unique
/// where the binding surfaces leave a direction free, and keeps such a line at rest.
const PULL: f64 = 1e-3;

/// Depth in units of `e_cm` which a center with a line at rest must have. Any depth will do: with another center the
/// counterterms of the merging thresholds do not cancel at the soft point, and the integrand is not absolutely integrable.
/// With 1e-3 this happened where the shallowest threshold is less than 0.6 GeV deep.
const REST_MARGIN: f64 = 1e-8;

/// Scratch experiment (GL66_REST=1): prefer centers which keep a line at rest that makes thresholds merge.
fn hold_merging_lines() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("GL66_REST").is_ok_and(|value| value == "1"))
}

/// The proposed center in the variable layout of `socp`, whose loop momenta are its last entries.
pub(super) fn propose(socp: &ThresholdSocp, e_cm: f64) -> Option<Vec<f64>> {
    let [NonnegativeConeT(1), NonnegativeConeT(surfaces), cones @ ..] = socp.cones.as_slice() else {
        return None;
    };
    let loop_variables = socp.q.len().checked_sub(1 + cones.len())?;
    let mut x = vec![0.0; socp.q.len()];
    macro_rules! solve {
        ($n:literal) => {{
            let problem = Problem::<$n>::new(socp, *surfaces)?;
            let at_rest = hold_merging_lines()
                .then(|| problem.rest_point(PULL / e_cm, REST_MARGIN * e_cm))
                .flatten();
            let k = match at_rest {
                Some(k) => k,
                None => problem.minimise(PULL / e_cm)?,
            };
            let offset = x.len() - loop_variables;
            for (target, value) in x[offset..].iter_mut().zip(k.iter().flatten()) {
                *target = *value;
            }
        }};
    }
    match loop_variables {
        3 => solve!(1),
        6 => solve!(2),
        9 => solve!(3),
        _ => return None,
    }
    x.iter().all(|value| value.is_finite()).then_some(x)
}
