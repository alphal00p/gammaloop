//! Histograms in any observable of the outgoing particles, filled with the events of all cuts of a point.
//!
//! Near a soft or collinear configuration two cuts have large weights of opposite sign. Their events differ a little, so an
//! edge of a bin can separate them, and the error of a sharp histogram is dominated by these few points. In a cut with a
//! repeated propagator the residue also differentiates the observable, which a sharp bin cannot express at all.
//!
//! Only smooth functions of the observable have a finite integrand. Events of a point that are close to each other therefore form
//! a group, and their weights `w_c` are divided:
//!
//! - `v_c = W |w_c| / sum |w|`, with the sum `W` of the weights of the group, is never larger than `W` and fills sharp cells;
//! - the rest `w_c - v_c` adds up to zero in every group. It fills cubic B-splines, together with the derivatives of the splines
//!   for repeated cuts.
//!
//! The rest goes into bins with smooth edges: steps that are sums of splines. What they look like is decided after the run, see
//! `local_steps` and `fitted_steps` in `observables.py` of the ttH production. The sharp cells can get the same smooth edges.
use crate::observables::{AdditionalWeightKey, EventGroupList};
use crate::utils::rec::EventRecord;
use color_eyre::Result;
use eyre::eyre;
use std::sync::Arc;

/// Taylor coefficients in `tau - 1` of a function of the momenta of an event which are all scaled by `tau`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Taylor(pub(crate) [f64; 3]);

impl Taylor {
    fn add(self, other: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] + other.0[i]))
    }
    fn sub(self, other: Self) -> Self {
        Self(std::array::from_fn(|i| self.0[i] - other.0[i]))
    }
    fn mul(self, other: Self) -> Self {
        let (a, b) = (self.0, other.0);
        Self([
            a[0] * b[0],
            a[0] * b[1] + a[1] * b[0],
            a[0] * b[2] + a[1] * b[1] + a[2] * b[0],
        ])
    }
    /// `f(self)` for a function with the value and the first two derivatives `f`.
    fn map(self, f: [f64; 3]) -> Self {
        let [_, b, c] = self.0;
        Self([f[0], f[1] * b, f[1] * c + 0.5 * f[2] * b * b])
    }
    fn sqrt(self) -> Self {
        let root = self.0[0].max(0.0).sqrt();
        if root == 0.0 {
            return Self([0.0; 3]);
        }
        self.map([root, 0.5 / root, -0.25 / (root * self.0[0])])
    }
    fn inverse(self) -> Self {
        let x = 1.0 / self.0[0];
        self.map([x, -x * x, 2.0 * x * x * x])
    }
}

/// Function of the sum of some momenta; the beams are along the z axis.
#[derive(serde::Deserialize, Clone, Copy, Debug, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Variable {
    Energy,
    /// size of the three-momentum
    Momentum,
    Transverse,
    Mass,
    /// cosine of the angle to the beam
    Cosine,
    Rapidity,
}

/// Equal intervals between two numbers.
#[derive(serde::Deserialize, Clone, Copy, Debug)]
pub struct Grid {
    pub low: f64,
    pub high: f64,
    pub intervals: usize,
}

impl Grid {
    /// `x` in units of the intervals
    fn position(&self, x: f64) -> f64 {
        (x - self.low) / (self.high - self.low) * self.intervals as f64
    }
}

/// A histogram in a variable of the sum of the momenta of some outgoing particles.
#[derive(serde::Deserialize, Clone, Debug)]
pub struct Observable {
    /// PDG numbers of the particles whose momenta are added. The histogram is the average over several such sets. An observable
    /// of the top needs the average with the antitop, because GammaLoop evaluates only one of two charge conjugate graphs.
    pub particles: Vec<Vec<isize>>,
    pub variable: Variable,
    /// sharp cells
    pub cells: Grid,
    /// The splines should cover all values that the variable can have. Events outside fill only the sharp cells. The intervals
    /// must be small compared to the distance between an edge of a bin and a point where the distribution is singular.
    pub splines: Grid,
    /// Events belong to the same group if no gap between them is larger. About the width of a bin is a good choice: then only
    /// moderate weights are left outside of the groups.
    pub distance: f64,
    /// Bins as linear functions of the sums of the observable, see [`Observable::len`]. The sums of their squares measure the
    /// errors, which the single cells and splines cannot do.
    #[serde(default)]
    pub bins: Vec<Vec<f64>>,
}

/// Where one event is in the numbers of [`Events`].
#[derive(Clone, Debug, PartialEq, Eq, Hash, serde::Serialize)]
pub(crate) struct EventLayout {
    pub(crate) cut: usize,
    pub(crate) pdgs: Vec<isize>,
    /// energy and momentum of the first particle, those of the others follow
    momenta: usize,
    /// weight; the weights of the Taylor coefficients follow
    weight: usize,
    orders: usize,
}

/// Events of all cuts of a point, without the common factor of the sampling.
#[derive(Clone, Debug, Default)]
pub struct Events {
    pub(crate) layout: Arc<Vec<EventLayout>>,
    pub(crate) numbers: Vec<f64>,
}

/// The nodes of a recording which the histograms need, and where they are in the results.
pub(crate) fn recorded_events(events: &[EventRecord]) -> Result<(Vec<u32>, Vec<EventLayout>)> {
    let (mut nodes, mut layout) = (Vec::new(), Vec::new());
    for event in events {
        if event.weights.len() > 3 {
            return Err(eyre!(
                "cut {} needs more than two derivatives of the observable",
                event.cut
            ));
        }
        let momenta = nodes.len();
        nodes.extend(event.momenta.iter().flatten());
        let weight = nodes.len();
        nodes.extend(&event.weights);
        layout.push(EventLayout {
            cut: event.cut,
            pdgs: event.pdgs.clone(),
            momenta,
            weight,
            orders: event.weights.len() - 1,
        });
    }
    Ok((nodes, layout))
}

impl Events {
    /// Events of the ordinary evaluation.
    pub fn of_groups(groups: &EventGroupList) -> Self {
        let (mut numbers, mut layout) = (Vec::new(), Vec::new());
        for event in groups.iter().flat_map(|group| group.iter()) {
            let momenta = numbers.len();
            for p in &event.kinematic_configuration.1 {
                numbers.extend([
                    p.temporal.value.0,
                    p.spatial.px.0,
                    p.spatial.py.0,
                    p.spatial.pz.0,
                ]);
            }
            let weight = numbers.len();
            numbers.push(event.weight.re.0);
            numbers.extend(
                event
                    .additional_weights
                    .weights
                    .iter()
                    .filter_map(|(key, weight)| {
                        matches!(key, AdditionalWeightKey::ObservableDerivative { .. })
                            .then_some(weight.re.0)
                    }),
            );
            let pdgs = event.cut_info.particle_pdgs.1.to_vec();
            layout.push(EventLayout {
                cut: event.cut_info.cut_id,
                pdgs,
                momenta,
                weight,
                orders: numbers.len() - weight - 1,
            });
        }
        Self {
            layout: Arc::new(layout),
            numbers,
        }
    }

    pub fn to_json(&self) -> serde_json::Value {
        serde_json::json!({ "layout": *self.layout, "numbers": self.numbers })
    }
}

impl Observable {
    /// Number of sums of one task: cells with underflow and overflow, then the splines.
    fn len(&self) -> usize {
        self.cells.intervals + 2 + self.splines.intervals + 3
    }

    /// Numbers of one task: these sums, then the sum and the sum of squares of every bin.
    pub(crate) fn size(&self) -> usize {
        self.len() + 2 * self.bins.len()
    }

    pub(crate) fn validate(&self) -> Result<()> {
        if self.bins.iter().any(|bin| bin.len() != self.len()) {
            return Err(eyre!(
                "the bins of an observable need {} coefficients",
                self.len()
            ));
        }
        Ok(())
    }

    /// Value for a set of particles with its derivatives, `None` for an event without them.
    fn value(&self, particles: &[isize], event: &EventLayout, parts: &[f64]) -> Option<Taylor> {
        let mut sum = [Taylor([0.0; 3]); 4];
        let mut found = false;
        for (i, pdg) in event.pdgs.iter().enumerate() {
            if !particles.contains(pdg) {
                continue;
            }
            found = true;
            let p = &parts[event.momenta + 4 * i..event.momenta + 4 * i + 4];
            let square: f64 = p[1..].iter().map(|x| x * x).sum();
            // E^2 = m^2 + tau^2 p^2
            let energy = Taylor([
                p[0],
                square / p[0],
                0.5 * square * (1.0 - square / (p[0] * p[0])) / p[0],
            ]);
            sum[0] = sum[0].add(energy);
            for (total, x) in sum[1..].iter_mut().zip(&p[1..]) {
                *total = total.add(Taylor([*x, *x, 0.0]));
            }
        }
        if !found {
            return None;
        }
        let [energy, x, y, z] = sum;
        let transverse = || x.mul(x).add(y.mul(y));
        let square = || transverse().add(z.mul(z));
        Some(match self.variable {
            Variable::Energy => energy,
            Variable::Momentum => square().sqrt(),
            Variable::Transverse => transverse().sqrt(),
            Variable::Mass => energy.mul(energy).sub(square()).sqrt(),
            Variable::Cosine => z.mul(square().sqrt().inverse()),
            Variable::Rapidity => {
                let ratio = z.mul(energy.inverse());
                let r = ratio.0[0];
                let d = 1.0 / (1.0 - r * r);
                ratio.map([r.atanh(), d, 2.0 * r * d * d])
            }
        })
    }

    /// First spline of the interval with `x`, and the four splines there with derivatives in `tau`.
    fn splines(&self, x: Taylor) -> (usize, [Taylor; 4]) {
        let width = (self.splines.high - self.splines.low) / self.splines.intervals as f64;
        let u = self.splines.position(x.0[0]);
        let first = u.floor().clamp(0.0, self.splines.intervals as f64 - 1.0);
        let s = Taylor([u - first, x.0[1] / width, x.0[2] / width]);
        let t = s.0[0];
        let r = 1.0 - t;
        let values = [
            [r * r * r / 6.0, -0.5 * r * r, r],
            [
                (4.0 + t * t * (3.0 * t - 6.0)) / 6.0,
                t * (1.5 * t - 2.0),
                3.0 * t - 2.0,
            ],
            [
                (1.0 + 3.0 * t * (1.0 + t * r)) / 6.0,
                0.5 + t * (1.0 - 1.5 * t),
                1.0 - 3.0 * t,
            ],
            [t * t * t / 6.0, 0.5 * t * t, t],
        ];
        (first as usize, values.map(|f| s.map(f)))
    }

    /// Number of the cell with `x`; the first and the last one hold the values outside the range.
    fn cell(&self, x: f64) -> usize {
        (self.cells.position(x).floor() + 1.0).clamp(0.0, self.cells.intervals as f64 + 1.0)
            as usize
    }
}

/// Space for the contribution of one point.
#[derive(Default)]
pub(crate) struct Scratch {
    /// number and value of every event that contributes, in ascending order
    events: Vec<(usize, Taylor)>,
    values: Vec<f64>,
    touched: Vec<usize>,
}

/// Add the contribution of a point, `sign` times, to the numbers of one task, see [`Observable::size`]. `factor` is the common
/// factor of all weights.
pub(crate) fn fill(
    observables: &[Observable],
    events: &Events,
    factor: f64,
    sign: f64,
    sums: &mut [f64],
    scratch: &mut Scratch,
) {
    let parts = events.numbers.as_slice();
    let mut start = 0;
    for observable in observables {
        scratch.values.resize(observable.len(), 0.0);
        let mut add = |i: usize, w: f64| {
            if !scratch.touched.contains(&i) {
                scratch.touched.push(i);
            }
            scratch.values[i] += w;
        };
        let part = factor / observable.particles.len() as f64;
        for particles in &observable.particles {
            scratch.events.clear();
            scratch.events.extend(
                events
                    .layout
                    .iter()
                    .enumerate()
                    .filter_map(|(i, event)| Some((i, observable.value(particles, event, parts)?))),
            );
            scratch
                .events
                .sort_unstable_by(|a, b| a.1.0[0].total_cmp(&b.1.0[0]));
            for group in scratch
                .events
                .chunk_by(|a, b| b.1.0[0] - a.1.0[0] < observable.distance)
            {
                let weights = || group.iter().map(|(i, _)| parts[events.layout[*i].weight]);
                let size: f64 = weights().map(f64::abs).sum();
                let share = if size > 0.0 {
                    weights().sum::<f64>() / size
                } else {
                    0.0
                };
                for (i, x) in group {
                    let event = &events.layout[*i];
                    let w = part * parts[event.weight];
                    // Rounding can move an event slightly beyond the end.
                    let Grid { low, high, .. } = observable.splines;
                    let margin = 1e-9 * (high - low);
                    if !(low - margin..=high + margin).contains(&x.0[0]) {
                        add(observable.cell(x.0[0]), w);
                        continue;
                    }
                    // A single event keeps its weight exactly.
                    let sharp = if group.len() > 1 { share * w.abs() } else { w };
                    add(observable.cell(x.0[0]), sharp);
                    let (first, splines) = observable.splines(*x);
                    for (i, spline) in splines.iter().enumerate() {
                        let mut sum = (w - sharp) * spline.0[0];
                        for order in 1..=event.orders {
                            sum += part * parts[event.weight + order] * spline.0[order];
                        }
                        add(observable.cells.intervals + 2 + first + i, sum);
                    }
                }
            }
        }
        let (cells, bins) = sums[start..start + observable.size()].split_at_mut(observable.len());
        for (bin, numbers) in observable.bins.iter().zip(bins.chunks_exact_mut(2)) {
            let x: f64 = scratch
                .touched
                .iter()
                .map(|i| bin[*i] * scratch.values[*i])
                .sum();
            numbers[0] += sign * x;
            numbers[1] += sign * x * x;
        }
        for i in scratch.touched.drain(..) {
            cells[i] += sign * std::mem::take(&mut scratch.values[i]);
        }
        start += observable.size();
    }
}

/// First moments of the large parts of the weights in units of the range of every observable: what two evaluations of a point
/// must have in common apart from the sum of the weights.
pub(crate) fn first_moments<'a>(
    observables: &'a [Observable],
    events: &'a Events,
    factor: f64,
) -> impl Iterator<Item = f64> + 'a {
    let (parts, events) = (events.numbers.as_slice(), events.layout.as_slice());
    let sets = observables.iter().flat_map(|observable| {
        observable
            .particles
            .iter()
            .map(move |set| (observable, set))
    });
    sets.map(move |(observable, particles)| {
        let Grid { low, high, .. } = observable.splines;
        let scale = factor / (high - low);
        let moment = |event: &EventLayout| {
            let x = observable.value(particles, event, parts)?;
            let derivative = if event.orders > 0 {
                parts[event.weight + 1] * x.0[1]
            } else {
                0.0
            };
            Some(scale * (parts[event.weight] * (x.0[0] - low) + derivative))
        };
        events.iter().filter_map(moment).sum()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SET: [isize; 2] = [1, 2];

    fn observable(variable: Variable) -> Observable {
        let cells = Grid {
            low: 0.0,
            high: 300.0,
            intervals: 10,
        };
        let splines = Grid {
            low: -3.0,
            high: 400.0,
            intervals: 9,
        };
        Observable {
            particles: vec![SET.to_vec()],
            variable,
            cells,
            splines,
            distance: 30.0,
            bins: vec![vec![1.0; 12 + 12]],
        }
    }

    /// Two particles and one more, scaled by `tau`.
    fn event(tau: f64) -> (EventLayout, Vec<f64>) {
        let momenta: [(f64, [f64; 3]); 3] = [
            (170.0, [40.0, -25.0, 60.0]),
            (0.0, [-30.0, 70.0, 10.0]),
            (125.0, [-10.0, -45.0, -70.0]),
        ];
        let mut parts = Vec::new();
        for (mass, p) in momenta {
            let p = p.map(|x| x * tau);
            parts.push((mass * mass + p.iter().map(|x| x * x).sum::<f64>()).sqrt());
            parts.extend(p);
        }
        let layout = EventLayout {
            cut: 0,
            pdgs: vec![1, 2, 25],
            momenta: 0,
            weight: 12,
            orders: 0,
        };
        (layout, parts)
    }

    fn assert_taylor(exact: Taylor, f: impl Fn(f64) -> f64, name: &str) {
        let h = 1e-3;
        let first = (f(1.0 - 2.0 * h) - 8.0 * f(1.0 - h) + 8.0 * f(1.0 + h) - f(1.0 + 2.0 * h))
            / (12.0 * h);
        let second = (f(1.0 + h) - 2.0 * f(1.0) + f(1.0 - h)) / (2.0 * h * h);
        let scale = exact.0.iter().fold(1e-3, |m: f64, x| m.max(x.abs()));
        for (x, y) in exact.0.iter().zip([f(1.0), first, second]) {
            assert!(
                (x - y).abs() < 1e-5 * scale,
                "{name}: {exact:?}, differences {first} {second}"
            );
        }
    }

    #[test]
    fn observables_have_the_derivatives_of_a_common_scaling() {
        use Variable::*;
        for variable in [Energy, Momentum, Transverse, Mass, Cosine, Rapidity] {
            let observable = observable(variable);
            let value = |tau: f64| {
                let (layout, parts) = event(tau);
                observable.value(&SET, &layout, &parts).unwrap()
            };
            assert_taylor(value(1.0), |tau| value(tau).0[0], &format!("{variable:?}"));
        }
    }

    #[test]
    fn splines_add_up_to_one_and_have_their_derivatives() {
        let observable = observable(Variable::Momentum);
        for x in [-3.0, 11.3, 199.0, 399.9] {
            let value = |tau: f64| Taylor([x * tau, 0.0, 0.0]);
            let (first, splines) = observable.splines(Taylor([x, x, 0.0]));
            assert!((splines.iter().map(|s| s.0[0]).sum::<f64>() - 1.0).abs() < 1e-14);
            for (i, spline) in splines.iter().enumerate() {
                let shifted = |tau: f64| {
                    let (other, values) = observable.splines(value(tau));
                    (first + i)
                        .checked_sub(other)
                        .and_then(|i| values.get(i))
                        .map_or(0.0, |s| s.0[0])
                };
                assert_taylor(*spline, shifted, &format!("spline {i} at {x}"));
            }
        }
    }

    /// Two near events with large weights and a distant one: the cells get the sums of both groups, the splines nothing in total
    /// but the first moment of the pair.
    #[test]
    fn groups_keep_their_weights() {
        let (layout, mut parts) = event(1.0);
        let mut layouts = vec![layout.clone()];
        let weights = [1e5, 1.0 - 1e5, 0.25];
        parts.push(weights[0]);
        for (tau, weight) in [(0.97, weights[1]), (0.1, weights[2])] {
            let momenta = parts.len();
            parts.extend(event(tau).1);
            parts.push(weight);
            layouts.push(EventLayout {
                momenta,
                weight: momenta + 12,
                ..layout.clone()
            });
        }
        let observables = [observable(Variable::Momentum), observable(Variable::Mass)];
        let values = observables
            .each_ref()
            .map(|o| [0, 1, 2].map(|i| o.value(&SET, &layouts[i], &parts).unwrap().0[0]));
        let events = Events {
            layout: Arc::new(layouts),
            numbers: parts,
        };
        let mut sums = vec![0.0; observables.iter().map(Observable::size).sum()];
        fill(
            &observables,
            &events,
            2.0,
            1.0,
            &mut sums,
            &mut Scratch::default(),
        );
        let mut start = 0;
        for (observable, x) in observables.iter().zip(values) {
            observable.validate().unwrap();
            let (cells, rest) =
                sums[start..start + observable.size()].split_at(observable.cells.intervals + 2);
            let (splines, bins) = rest.split_at(observable.splines.intervals + 3);
            assert!((cells.iter().sum::<f64>() - 2.5).abs() < 1e-9);
            assert!(cells.iter().all(|x| x.abs() <= 2.0 + 1e-9));
            assert!((cells[observable.cell(x[2])] - 0.5).abs() < 1e-12);
            assert!(splines.iter().sum::<f64>().abs() < 1e-9);
            // the only bin contains everything
            assert!((bins[0] - 2.5).abs() < 1e-9 && (bins[1] - 6.25).abs() < 1e-8);
            // A cubic spline reproduces `x` with the coefficients `low + (i - 1) width`.
            let width = (observable.splines.high - observable.splines.low)
                / observable.splines.intervals as f64;
            let moment: f64 = splines
                .iter()
                .zip(-1..)
                .map(|(s, i)| s * (observable.splines.low + i as f64 * width))
                .sum();
            let share = 1.0 / (weights[0] - weights[1]);
            let expected = 2.0
                * (0..2)
                    .map(|i| (weights[i] - share * weights[i].abs()) * x[i])
                    .sum::<f64>();
            assert!(
                (moment - expected).abs() < 1e-9 * expected.abs(),
                "{moment} {expected}"
            );
            start += observable.size();
        }
    }
}
