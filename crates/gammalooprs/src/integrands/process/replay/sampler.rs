//! Compiled multichannel sampler: draws points from channels aligned with the cuts and the counterterm rays, and gives
//! the density of the whole mixture at any point together with the start points of the rays.
//!
//! The channels are defined in a JSON file per graph (`export.py`). Lines are numbered as in that file. All densities
//! are homogeneous of degree -12 in the loop momenta, as the scale-integrated integrand. With a fixed line
//! (`momentum::flow`) they scale along the path in the same way as the integrand.
use super::center::{MOST, Memory, Space, Starts, Surface};
use serde::Deserialize;
use std::f64::consts::PI;

pub type V3 = [f64; 3];
const LOOPS: usize = 4;

#[inline(always)]
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline(always)]
fn axpy(s: f64, x: V3, y: V3) -> V3 {
    [s * x[0] + y[0], s * x[1] + y[1], s * x[2] + y[2]]
}
#[inline(always)]
fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline(always)]
fn mul(s: f64, a: V3) -> V3 {
    [s * a[0], s * a[1], s * a[2]]
}
#[inline(always)]
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline(always)]
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
/// `sum_i row_i v_i`
#[inline(always)]
fn combine(row: &[f64], v: &[V3]) -> V3 {
    let mut out = [0.0; 3];
    for (c, v) in row.iter().zip(v) {
        if *c != 0.0 {
            out = axpy(*c, *v, out);
        }
    }
    out
}

#[derive(Deserialize, Clone)]
struct CutData {
    lines: Vec<usize>,
    edges: Vec<usize>,
    m: Vec<f64>,
    vol: f64,
    sign: Vec<f64>,
}
#[derive(Deserialize, Clone)]
#[allow(non_snake_case)]
struct ForeignCut {
    R: Vec<Vec<f64>>,
    m: Vec<f64>,
}
#[derive(Deserialize, Clone)]
#[allow(non_snake_case)]
struct GroupData {
    cut: usize,
    k: usize,
    active: Vec<usize>,
    fixed: Vec<usize>,
    own: usize,
    lines: Vec<(usize, i64)>,
    Ra: Vec<Vec<f64>>,
    Rb: Vec<Vec<f64>>,
    m: Vec<f64>,
    M: Vec<Vec<f64>>,
    rel: Vec<(Vec<usize>, Vec<f64>)>,
    cuts2: Vec<ForeignCut>,
    thresholds: Vec<(Vec<usize>, Vec<usize>)>,
    BI: Vec<Vec<f64>>,
    A: Vec<Vec<f64>>,
    F: Vec<Vec<f64>>,
}
#[derive(Deserialize, Clone, Default)]
#[allow(non_snake_case)]
#[serde(default)]
struct ChannelData {
    #[serde(rename = "type")]
    kind: String,
    weight: f64,
    lines: Vec<usize>,
    BI: Vec<Vec<f64>>,
    cut: usize,
    basis: Vec<usize>,
    s0: f64,
    group: usize,
    T: usize,
    spectator: Option<usize>,
    S0: f64,
    set: Vec<usize>,
    smin: Option<f64>,
    ry: Vec<f64>,
    mT: Vec<f64>,
    Tlines: Vec<usize>,
    s: usize,
    y: usize,
    /// Second group and threshold of a product of two counterterms. This loop is drawn first. The start points of a
    /// group can depend on the other loop through thresholds of other cuts, so the first loop uses the start points of
    /// its own thresholds only.
    group2: usize,
    T2: usize,
    /// fitted density over the first two coordinates of the cut momenta, `CUT_BINS` cells
    grid: Option<Vec<f64>>,
    /// Part `[a1, b1, a2, b2]` of the unit square of these two coordinates to which the channel is restricted, for
    /// thresholds that exist in a small corner of phase space only. The cells of the grid divide this window.
    window: Option<[f64; 4]>,
    /// Fitted densities over up to three radial coordinates in the unit interval, `RADIAL_BINS` cells each: `r/(s0 + r)`
    /// or `lam/(1 + lam)`, or the cumulative distribution of the plain density.
    radial: Option<Vec<Vec<f64>>>,
    /// fitted densities over the directions of the loops relative to the cut momenta, `ANGLE_BINS` cells each
    angular: Option<[Vec<f64>; 2]>,
    /// Distances from the start points log-uniform below the threshold. Where a gluon is soft next to the start point, the
    /// counterterms of the real and the virtual cut cancel except very close to their slightly different start points.
    near: bool,
}
/// Cells of the fitted densities: first and second coordinate of the cut momenta, radial coordinates, and directions
/// (polar angle to the Higgs, azimuth to the plane of the next cut line).
pub(crate) const CUT_BINS: [usize; 2] = [12, 8];
pub(crate) const RADIAL_BINS: usize = 16;
pub(crate) const ANGLE_BINS: [usize; 2] = [8, 6];

/// Axes in which the cut momenta are drawn: the Higgs along z, the next line in the x-z plane.
#[derive(Clone, Copy, Default)]
struct Axes([V3; 3]);
impl Axes {
    /// Cell of a direction (of any length).
    fn cell(&self, d: V3) -> usize {
        let (x, y, z) = (dot(d, self.0[0]), dot(d, self.0[1]), dot(d, self.0[2]));
        let polar = 0.5 * (z / norm(d) + 1.0);
        let azimuth = y.atan2(x).abs() / PI;
        cell(polar, ANGLE_BINS[0]) * ANGLE_BINS[1] + cell(azimuth, ANGLE_BINS[1])
    }
}
fn angular_density(c: &ChannelData, which: usize, axes: &Axes, d: V3) -> f64 {
    match &c.angular {
        Some(grids) if !grids[which].is_empty() => grids[which][axes.cell(d)],
        _ => 1.0,
    }
}
/// Direction in the frame of the cut momenta for two coordinates.
fn angular_draw(c: &ChannelData, which: usize, u: f64, v: f64) -> V3 {
    let Some(grids) = c.angular.as_ref().filter(|g| !g[which].is_empty()) else { return direction(u, v) };
    let grid = &grids[which];
    let [n1, n2] = ANGLE_BINS;
    let polar = invert(|i| grid[i * n2..(i + 1) * n2].iter().sum(), n1, u);
    let i = cell(polar, n1);
    // The azimuth is folded: both sides of the plane have the same density.
    let azimuth = invert(|j| grid[i * n2 + j], n2, 2.0 * v.min(1.0 - v));
    direction(polar, if v < 0.5 { 0.5 * azimuth } else { 1.0 - 0.5 * azimuth })
}

fn cell(x: f64, n: usize) -> usize {
    ((x * n as f64) as usize).min(n - 1)
}
/// Cell of the first two coordinates of the cut momenta in the window of a channel and the area of the window; `None`
/// outside.
fn window_cell(c: &ChannelData, first: [f64; 2]) -> Option<(usize, f64)> {
    let [a1, b1, a2, b2] = c.window.unwrap_or([0.0, 1.0, 0.0, 1.0]);
    if c.window.is_some() && !(a1 <= first[0] && first[0] < b1 && a2 <= first[1] && first[1] < b2) {
        return None;
    }
    let (x, y) = ((first[0] - a1) / (b1 - a1), (first[1] - a2) / (b2 - a2));
    Some((cell(x, CUT_BINS[0]) * CUT_BINS[1] + cell(y, CUT_BINS[1]), (b1 - a1) * (b2 - a2)))
}
/// Inverse of the cumulative distribution of a piecewise constant density (mean one) on the unit interval.
fn invert(density: impl Fn(usize) -> f64, n: usize, y: f64) -> f64 {
    let total: f64 = (0..n).map(&density).sum();
    let mut rest = y * total;
    for i in 0..n {
        let d = density(i);
        if rest < d || i + 1 == n {
            return ((i as f64 + (rest / d).clamp(0.0, 1.0)) / n as f64).clamp(1e-15, 1.0 - 1e-15);
        }
        rest -= d;
    }
    y
}
/// Density of a radial coordinate, one without a grid.
fn radial_density(c: &ChannelData, which: usize, x: f64) -> f64 {
    match c.radial.as_ref().and_then(|g| g.get(which)) {
        Some(grid) if !grid.is_empty() => grid[cell(x, RADIAL_BINS)],
        _ => 1.0,
    }
}
fn radial_draw(c: &ChannelData, which: usize, y: f64) -> f64 {
    match c.radial.as_ref().and_then(|g| g.get(which)) {
        Some(grid) if !grid.is_empty() => invert(|i| grid[i], RADIAL_BINS, y),
        _ => y,
    }
}
/// Path of the LU rescaling on which one line keeps its momentum `p`, see `momentum::flow`.
#[derive(Deserialize, Clone)]
struct FlowData {
    /// the fixed line
    line: usize,
    /// loop momenta at the start of the path in units of the momentum of the fixed line there
    center: Vec<f64>,
    /// largest momentum that stays the same
    limit: f64,
}
/// A path with a fixed line: momenta of all lines at its start in units of the momentum of the fixed line there.
struct Flow {
    line: usize,
    shares: Vec<f64>,
    limit: f64,
}
impl Flow {
    /// Momentum of the fixed line at the start of the path, and whether it is the same everywhere.
    fn first(&self, p: V3) -> (V3, bool) {
        let size = norm(p);
        if size > self.limit { (mul(self.limit / size, p), false) } else { (p, true) }
    }
}
/// The path for the fixed lines of one group, all at the scale of its cut.
struct GroupFlow {
    /// `p` as a combination of the fixed lines
    row: [f64; LOOPS],
    /// for the lines of every foreign cut the momentum at the start of the path, and whether it is the fixed line
    foreign: Vec<Vec<(f64, bool)>>,
    /// the same for the fixed parts of the threshold lines
    parts: Vec<f64>,
}
#[derive(Deserialize)]
#[allow(non_snake_case)]
struct GraphData {
    #[serde(default)]
    flow: Option<FlowData>,
    damper: String,
    rest: usize,
    eps: f64,
    edges: Vec<usize>,
    S: Vec<Vec<f64>>,
    m: Vec<f64>,
    names: Vec<String>,
    weights: Vec<f64>,
    routing: Option<Vec<Vec<f64>>>,
    mean_abs: f64,
    eff: f64,
    cuts: Vec<CutData>,
    groups: Vec<GroupData>,
    channels: Vec<ChannelData>,
}

struct Cut {
    data: CutData,
    m2: Vec<f64>,
    /// order of the two-body decays, innermost first: tops, gluons, Higgs
    order: Vec<usize>,
}
struct Group {
    data: GroupData,
    space: Space,
    /// the first group with the same thresholds and coordinates, whose start points this group uses
    leader: usize,
    /// threshold `j` of this group is threshold `order[j]` of the leader
    order: Vec<usize>,
    /// coordinate `a` of this group is coordinate `axes[a]` of the leader
    axes: Vec<usize>,
    /// lines of the own thresholds
    own_lines: Vec<Vec<usize>>,
    flow: Option<GroupFlow>,
}
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    /// cut momenta flat, loop lines spherical
    Flat,
    /// spherical loop-momentum basis
    Basis,
    /// rays around the start point
    Ray,
    /// near the common point of thresholds which just touch
    Touch,
    /// a soft line at the landing point
    Landing,
    /// rays aimed at a soft line that lies on the threshold
    SoftOn,
    /// soft spectator next to a threshold
    Spectator,
    /// rays around the start points of two independent loops, for products of two counterterms
    Double,
    /// Rays aimed at the place where threshold `T` almost touches another threshold which its start point does not
    /// contain: the counterterm goes like the inverse of the other threshold at the landing point.
    Cone,
}
struct Channel {
    kind: Kind,
    data: ChannelData,
    /// momenta of all lines from the channel's basis
    lines: Vec<[f64; LOOPS]>,
    /// squared masses of the lines of threshold `T`
    m2: Vec<f64>,
}

/// Sampler of one graph.
pub struct Sampler {
    flow: Option<Flow>,
    cuts: Vec<Cut>,
    groups: Vec<Group>,
    channels: Vec<Channel>,
    s: Vec<[f64; LOOPS]>,
    m2: Vec<f64>,
    pub names: Vec<String>,
    pub weights: Vec<f64>,
    routing: Option<Vec<Vec<f64>>>,
    energy: f64,
    pub damper: String,
    /// fraction of the draws that give a point, and the mean |weight| of an earlier run
    pub efficiency: f64,
    pub mean_abs: f64,
    pub edges: Vec<usize>,
}

/// Quantities of one point at the scale of one cut.
#[derive(Default, Clone)]
struct AtCut {
    p: Vec<V3>,
    /// `J / (t dE/dt volume)` with the Jacobian `J` of the scaling, `t^12` about zero: density of flat cut momenta
    prefactor: f64,
    /// first two coordinates of the cut momenta
    first: [f64; 2],
    axes: Axes,
}
/// Threshold `T` of a group seen from one start point through the sampled point.
#[derive(Default, Clone, Copy)]
struct Ray {
    /// distance of the point from the start point
    r: f64,
    /// distance of the threshold / distance of the point; negative if the start point is not inside
    ratio: f64,
}
/// Scratch space and results for one point.
#[derive(Default)]
pub struct Work {
    k: Vec<V3>,
    cuts: Vec<AtCut>,
    pub(crate) starts: Vec<Starts>,
    x: Vec<[[V3; 2]; MOST]>,
    rays: Vec<Vec<[Ray; MOST]>>,
    pub density: Vec<f64>,
    /// structures of the start points by group
    pub(crate) memory: Vec<Memory>,
}

// Constants of the channels, as in the Python version (land2.py, touch.py, softon.py, spect.py).
const LAND_HIGH: f64 = 300.0;
const LAND_LOW: f64 = 1e-6;
const LAND_LOG: f64 = 0.5;
const LAND_SCALE: f64 = 100.0;
const SLICE_MASS: f64 = 50.0;
const TOUCH_DEPTH: f64 = 10.0;
const TOUCH_LOW: f64 = 1e-3;
const TOUCH_HIGH: f64 = 400.0;
const SOFT_ANGLE: f64 = 1e-5;
/// Smallest `r/r*` of the log-uniform density next to the start points.
const NEAR_LOW: f64 = 1e-6;
/// The other threshold grows like `depth + (distance from the closest point)^2 / CONE_CURVE` on the first one.
const CONE_CURVE: f64 = 30.0;
const CONE_LOW: f64 = 1e-4;
const BASIS_SCALE: f64 = 180.0;

fn soft_angle_log() -> f64 {
    ((2.0 + SOFT_ANGLE) / SOFT_ANGLE).ln()
}
/// Area of the unit sphere in `d` = 3 or 6 dimensions.
fn sphere(d: usize) -> f64 {
    if d == 3 { 4.0 * PI } else { PI * PI * PI }
}
/// Density of a soft momentum: half log-uniform, half `s/(s + m)^2`.
fn soft_density(m: f64) -> f64 {
    let log = if m > LAND_LOW && m < LAND_HIGH { 1.0 / (m * (LAND_HIGH / LAND_LOW).ln()) } else { 0.0 };
    (1.0 - LAND_LOG) * LAND_SCALE / (LAND_SCALE + m).powi(2) + LAND_LOG * log
}
/// Cumulative distribution of [`soft_density`].
fn soft_coordinate(m: f64) -> f64 {
    let log = (m / LAND_LOW).ln() / (LAND_HIGH / LAND_LOW).ln();
    (1.0 - LAND_LOG) * m / (LAND_SCALE + m) + LAND_LOG * log.clamp(0.0, 1.0)
}
fn soft_draw(y: f64) -> f64 {
    let linear = |v: f64| {
        let v = v / (1.0 - LAND_LOG);
        LAND_SCALE * v / (1.0 - v)
    };
    if y <= soft_coordinate(LAND_LOW) {
        linear(y)
    } else if y >= soft_coordinate(LAND_HIGH) {
        linear(y - LAND_LOG)
    } else {
        let t = quantile(LAND_LOW.ln(), LAND_HIGH.ln(), y, |t| {
            let m = t.exp();
            (soft_coordinate(m), m * soft_density(m))
        });
        t.exp()
    }
}
/// `x` between `a` and `b` where an increasing function, given with its derivative, has the value `y`.
fn quantile(mut a: f64, mut b: f64, y: f64, f: impl Fn(f64) -> (f64, f64)) -> f64 {
    let mut x = 0.5 * (a + b);
    for _ in 0..100 {
        let (value, slope) = f(x);
        if value < y {
            a = x;
        } else {
            b = x;
        }
        let newton = x - (value - y) / slope;
        let next = if newton > a && newton < b { newton } else { 0.5 * (a + b) };
        if (next - x).abs() <= 1e-13 * (1.0 + x.abs()) {
            return next;
        }
        x = next;
    }
    x
}
/// Density of `lam = r/r*` for channels next to the start points.
fn near_density(lam: f64) -> f64 {
    if lam < 1.0 { 1.0 / ((lam + NEAR_LOW) * (1.0 / NEAR_LOW).ln_1p()) } else { 0.0 }
}
fn near_draw(y: f64) -> f64 {
    NEAR_LOW * (y * (1.0 / NEAR_LOW).ln_1p()).exp_m1()
}
fn width(m: f64, v: f64) -> f64 {
    (m / v.max(1e-12)).clamp(1e-9, 0.5)
}
/// Density of `lam = r/r*`: thirds of `1/(1+lam)^2`, log-uniform in `|lam - 1|` above `w`, and Cauchy of width `w2`.
fn ray_density(lam: f64, w: f64, w2: f64) -> f64 {
    let x = (lam - 1.0).abs();
    let log = if x < 1.0 { 0.5 / ((x + w) * (1.0 / w).ln_1p()) } else { 0.0 };
    let cauchy = 1.0 / (PI * w2 * (1.0 + (x / w2).powi(2))) / (0.5 + (1.0 / w2).atan() / PI);
    (1.0 / (1.0 + lam).powi(2) + log + cauchy) / 3.0
}
/// Cumulative distribution of [`ray_density`].
fn ray_coordinate(lam: f64, w: f64, w2: f64) -> f64 {
    let d = lam - 1.0;
    let log = 0.5 * ((d.abs() / w).ln_1p() / (1.0 / w).ln_1p()).min(1.0);
    let low = (-1.0 / w2).atan() / PI + 0.5;
    let cauchy = ((d / w2).atan() / PI + 0.5 - low) / (1.0 - low);
    (lam / (1.0 + lam) + if d < 0.0 { 0.5 - log } else { 0.5 + log } + cauchy) / 3.0
}
fn cauchy_draw(v: f64, w: f64) -> f64 {
    let low = (-1.0 / w).atan() / PI + 0.5;
    1.0 + w * (PI * (low + v * (1.0 - low) - 0.5)).tan()
}
fn ray_draw(y: f64, w: f64, w2: f64) -> f64 {
    let scale = w.min(w2);
    let side = if y < ray_coordinate(1.0, w, w2) { -1.0 } else { 1.0 };
    let far = if side < 0.0 { (1.0 / scale).ln_1p() } else { (1e16 / scale).ln_1p() };
    let at = |t: f64| 1.0 + side * scale * t.exp_m1();
    at(quantile(0.0, far, side * y, |t| {
        let lam = at(t);
        (side * ray_coordinate(lam, w, w2), ray_density(lam, w, w2) * scale * t.exp())
    }))
}
/// Density of `lam` for the soft spectator: half `1/(1+lam)^2`, half Cauchy.
fn spectator_density(lam: f64, w: f64) -> f64 {
    0.5 / (1.0 + lam).powi(2)
        + 0.5 / (PI * w * (1.0 + ((lam - 1.0) / w).powi(2))) / (0.5 + (1.0 / w).atan() / PI)
}
fn spherical(s: f64, r: f64) -> f64 {
    s / (s + r).powi(2) / (4.0 * PI * r * r)
}
/// Direction at the angle `1 - cos = z` from the unit vector `axis`, with the azimuth `2 pi v`.
fn around(axis: V3, z: f64, v: f64) -> V3 {
    let z = z.clamp(0.0, 2.0);
    let sin = (z * (2.0 - z)).sqrt();
    let (sp, cp) = (2.0 * PI * v).sin_cos();
    let helper = if axis[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let e1 = cross(axis, helper);
    let e1 = mul(1.0 / norm(e1), e1);
    let e2 = cross(axis, e1);
    add(mul(1.0 - z, axis), mul(sin, add(mul(cp, e1), mul(sp, e2))))
}
/// Angle `1 - cos` up to which the gap between two thresholds stays as small as at the closest point.
fn cone_width(depth: f64, distance: f64) -> f64 {
    ((depth + CONE_LOW) * CONE_CURVE / (distance * distance)).clamp(1e-12, 1.0)
}
/// Coordinate of the distance from the meeting point in the channels for touching thresholds.
fn touch_coordinate(r: f64, h: f64) -> f64 {
    (r / h).ln_1p() / (TOUCH_HIGH / h).ln_1p()
}
fn direction(u: f64, v: f64) -> V3 {
    let c = 2.0 * u - 1.0;
    let s = (1.0 - c * c).max(0.0).sqrt();
    let (sin, cos) = (2.0 * PI * v).sin_cos();
    [s * cos, s * sin, c]
}
/// `x` with density `~ x^(a-1) (1 - x^a)^(b-1)`, close to a beta distribution; returns `x` and the density.
fn beta_like(u: f64, a: f64, b: f64) -> (f64, f64) {
    let y = 1.0 - (1.0 - u).powf(1.0 / b);
    let x = y.powf(1.0 / a);
    (x, a * b * x.powf(a - 1.0) * (1.0 - y).powf(b - 1.0))
}
/// Largest root of `sum_e sqrt(c0 + 2 x ab + x^2 aa) = energy`, by Newton steps from the right on a convex function.
fn largest_root(terms: &[(f64, f64, f64)], energy: f64, mut x: f64) -> f64 {
    for _ in 0..60 {
        let (mut f, mut slope) = (-energy, 0.0);
        for &(c0, ab, aa) in terms {
            let e = (c0 + x * (2.0 * ab + x * aa)).sqrt();
            f += e;
            slope += (ab + x * aa) / e;
        }
        let d = f / slope;
        x -= d;
        if (d / x).abs() < 1e-14 {
            break;
        }
    }
    x
}
/// Scale `t` with `sum_i sqrt(m2_i + t^2 p2_i) = energy`.
fn cut_scale(p2: &[f64], m2: &[f64], energy: f64) -> f64 {
    let mut t = energy / p2.iter().map(|x| x.sqrt()).sum::<f64>().max(1e-300);
    for _ in 0..60 {
        let (mut f, mut slope) = (-energy, 0.0);
        for (p2, m2) in p2.iter().zip(m2) {
            let e = (m2 + t * t * p2).sqrt();
            f += e;
            slope += t * p2 / e;
        }
        let d = f / slope.max(1e-300);
        t -= d;
        if (d / t).abs() < 1e-14 {
            break;
        }
    }
    t
}

/// Scale `t` with `sum_i sqrt(m2_i + |c_i + t (p_i - c_i)|^2) = energy` and `t` times the derivative of the sum there. A line
/// is given by `(p, c, m2)`, one that does not move by `c = p`. `None` if the start of the path is not inside the surface.
fn path_scale(lines: &[(V3, V3, f64)], energy: f64) -> Option<(f64, f64)> {
    let mut terms = [(0.0, 0.0, 0.0); 6];
    let (mut n, mut rest, mut far, mut speed, mut lowest) = (0, energy, 0.0, 0.0, 0.0);
    for &(p, c, m2) in lines {
        let c0 = m2 + dot(c, c);
        if p == c {
            rest -= c0.sqrt();
            continue;
        }
        let d = sub(p, c);
        terms[n] = (c0, dot(c, d), dot(d, d));
        n += 1;
        lowest += c0.sqrt();
        far += norm(c);
        speed += norm(d);
    }
    if !(lowest < rest) {
        return None;
    }
    // `E_i >= t |p_i - c_i| - |c_i|`: the start value lies outside
    let t = largest_root(&terms[..n], rest, (rest + far) / speed);
    let slope: f64 = terms[..n].iter().map(|(c0, cd, dd)| t * (cd + t * dd) / (c0 + t * (2.0 * cd + t * dd)).sqrt()).sum();
    Some((t, slope))
}

/// Coordinates in the unit cube, consumed in order.
struct Coordinates<'a>(&'a [f64], usize);
impl Coordinates<'_> {
    fn next(&mut self) -> f64 {
        self.1 += 1;
        self.0[self.1 - 1]
    }
    fn direction(&mut self) -> V3 {
        let (u, v) = (self.next(), self.next());
        direction(u, v)
    }
    /// Direction with the fitted density number `which` of a channel.
    fn aimed(&mut self, c: &ChannelData, which: usize) -> V3 {
        let (u, v) = (self.next(), self.next());
        angular_draw(c, which, u, v)
    }
    /// Direction in one or two loop momenta: unit vector and weight (density of the channel / density of the map).
    fn ray(&mut self, k: usize, c: &ChannelData) -> ([V3; 2], f64) {
        if k == 1 {
            return ([self.aimed(c, 0), [0.0; 3]], 1.0);
        }
        // r1^2 has the beta distribution with parameters 3/2, 3/2: density 8/pi sqrt(x (1-x))
        let (x, density) = beta_like(self.next(), 1.5, 1.5);
        let (a, b) = (self.aimed(c, 0), self.aimed(c, 1));
        let weight = 8.0 / PI * (x * (1.0 - x)).max(0.0).sqrt() / density;
        ([mul(x.sqrt(), a), mul((1.0 - x).max(0.0).sqrt(), b)], weight)
    }
}

fn row4(m: &[Vec<f64>], row: usize) -> [f64; LOOPS] {
    std::array::from_fn(|l| m[row][l])
}
/// `a b` for rows `a` and a 4 x 4 matrix `b`
fn product(a: &[f64; LOOPS], b: &[Vec<f64>]) -> [f64; LOOPS] {
    std::array::from_fn(|j| (0..LOOPS).map(|l| a[l] * b[l][j]).sum())
}

impl GroupFlow {
    fn new(flow: &Flow, g: &GroupData, s: &[[f64; LOOPS]]) -> eyre::Result<Self> {
        // The fixed lines of a group are independent: `p` is the combination with the row of the fixed line.
        let n = g.fixed.len();
        let mut a = vec![vec![0.0; n + 1]; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = dot4(&s[g.fixed[i]], &s[g.fixed[j]]);
            }
            a[i][n] = dot4(&s[g.fixed[i]], &s[flow.line]);
        }
        for i in 0..n {
            let pivot = (i..n).max_by(|x, y| a[*x][i].abs().total_cmp(&a[*y][i].abs())).unwrap();
            a.swap(i, pivot);
            for j in (0..n).filter(|j| *j != i) {
                let f = a[j][i] / a[i][i];
                for c in i..=n {
                    a[j][c] -= f * a[i][c];
                }
            }
        }
        let mut row = [0.0; LOOPS];
        for i in 0..n {
            row[i] = a[i][n] / a[i][i];
        }
        let sum: [f64; LOOPS] = std::array::from_fn(|l| (0..n).map(|i| row[i] * s[g.fixed[i]][l]).sum());
        if (0..LOOPS).any(|l| (sum[l] - s[flow.line][l]).abs() > 1e-9) {
            return Err(eyre::eyre!("the fixed line moves with a counterterm loop"));
        }
        let share = |r: &[f64]| r.iter().zip(&g.fixed).map(|(r, e)| r * flow.shares[*e]).sum::<f64>();
        let same = |r: &[f64], sign: f64| (0..n).all(|i| (r[i] - sign * row[i]).abs() < 1e-9);
        let foreign = g.cuts2.iter().map(|cut| {
            cut.R.iter().map(|r| (share(r), same(r, 1.0) || same(r, -1.0))).collect()
        });
        Ok(Self { row, foreign: foreign.collect(), parts: g.Rb.iter().map(|r| share(r)).collect() })
    }
}
fn dot4(a: &[f64; LOOPS], b: &[f64; LOOPS]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

impl Sampler {
    pub fn new(json: &str, energy: f64) -> eyre::Result<Self> {
        let g: GraphData = serde_json::from_str(json)?;
        let s: Vec<[f64; LOOPS]> = (0..g.S.len()).map(|e| row4(&g.S, e)).collect();
        let flow = g.flow.map(|flow| Flow {
            line: flow.line,
            limit: flow.limit,
            shares: s.iter().map(|row| row.iter().zip(&flow.center).map(|(s, a)| s * a).sum()).collect(),
        });
        let cuts = g
            .cuts
            .into_iter()
            .map(|data| {
                let mut order: Vec<usize> = (1..data.m.len()).collect();
                order.sort_by(|a, b| data.m[*b].total_cmp(&data.m[*a]));
                order.push(0);
                Cut { m2: data.m.iter().map(|m| m * m).collect(), data, order }
            })
            .collect::<Vec<_>>();
        let mut groups: Vec<Group> = Vec::new();
        for data in g.groups {
            let mut space = Space {
                loops: data.k,
                signs: data.Ra.iter().map(|r| [r[0], r.get(1).copied().unwrap_or(0.0)]).collect(),
                mass: data.m.clone(),
                surfaces: Vec::new(),
                energy,
                pull: g.eps,
                rest: g.rest != 0 && data.k == 2,
            };
            space.surfaces = data
                .M
                .iter()
                .zip(&data.rel)
                .map(|(row, (moving, relation))| {
                    let lines = row.iter().enumerate().filter(|x| *x.1 != 0.0).map(|x| x.0);
                    let fixed = lines.filter(|i| !moving.contains(i)).collect();
                    let moving = moving.iter().copied().collect();
                    Surface::new(moving, relation.iter().copied().collect(), fixed, &space)
                })
                .collect();
            let own_lines = data.thresholds[..data.own]
                .iter()
                .map(|(_, t)| t.iter().map(|e| g.edges.iter().position(|x| x == e).unwrap()).collect())
                .collect();
            let key = |x: &(Vec<usize>, Vec<usize>)| {
                let mut c = x.0.clone();
                c.sort();
                (c, x.1.clone())
            };
            let mine: Vec<_> = data.thresholds.iter().map(key).collect();
            let mut found = None;
            for (i, other) in groups.iter().enumerate().filter(|(i, other)| other.leader == *i) {
                let theirs: Vec<_> = other.data.thresholds.iter().map(key).collect();
                let order: Option<Vec<usize>> =
                    mine.iter().map(|x| theirs.iter().position(|y| x == y)).collect();
                let axes: Option<Vec<usize>> =
                    data.active.iter().map(|x| other.data.active.iter().position(|y| x == y)).collect();
                if let (Some(order), Some(axes)) = (order, axes)
                    && mine.len() == theirs.len()
                    && data.k == other.data.k
                    // the same lines move along the rays
                    && data.A.iter().zip(&other.data.A).all(|(a, b)| {
                        axes.iter().enumerate().all(|(i, axis)| (a[i] - b[*axis]).abs() < 1e-9)
                    })
                {
                    found = Some((i, order, axes));
                    break;
                }
            }
            let (leader, order, axes) =
                found.unwrap_or((groups.len(), (0..mine.len()).collect(), (0..data.k).collect()));
            let flow = flow.as_ref().map(|flow| GroupFlow::new(flow, &data, &s)).transpose()?;
            groups.push(Group { data, space, leader, order, axes, own_lines, flow });
        }
        let m2: Vec<f64> = g.m.iter().map(|m| m * m).collect();
        let channels = g
            .channels
            .into_iter()
            .map(|data| {
                let kind = match data.kind.as_str() {
                    "PSChannel" => Kind::Flat,
                    "LMBChannel" => Kind::Basis,
                    "RayT" => Kind::Ray,
                    "TouchT" => Kind::Touch,
                    "LandT" | "MovedLandT" => Kind::Landing,
                    "SoftOn" => Kind::SoftOn,
                    "SpecT" => Kind::Spectator,
                    "Double" => Kind::Double,
                    "ConeT" => Kind::Cone,
                    other => return Err(eyre::eyre!("unknown channel type {other}")),
                };
                let lines = s.iter().map(|row| product(row, &data.BI)).collect();
                let m2 = data.mT.iter().map(|m| m * m).collect();
                Ok(Channel { kind, data, lines, m2 })
            })
            .collect::<eyre::Result<Vec<_>>>()?;
        if flow.is_some() && channels.iter().zip(&g.weights).any(|(c, w)| c.kind == Kind::Basis && *w != 0.0) {
            return Err(eyre::eyre!("channels of type LMBChannel scale about zero and need the weight zero with a fixed line"));
        }
        Ok(Self {
            flow,
            cuts,
            groups,
            channels,
            s,
            m2,
            names: g.names,
            weights: g.weights,
            routing: g.routing,
            energy,
            damper: g.damper,
            efficiency: g.eff,
            mean_abs: g.mean_abs,
            edges: g.edges,
        })
    }

    pub fn len(&self) -> usize {
        self.channels.len()
    }
    pub fn is_empty(&self) -> bool {
        self.channels.is_empty()
    }

    pub(crate) fn has_fixed_line(&self) -> bool {
        self.flow.is_some()
    }

    /// Momentum of the fixed line, and the limit if its size changes between the cuts.
    pub(crate) fn fixed_momentum(&self, k: &[V3; LOOPS]) -> Option<(V3, Option<f64>)> {
        self.flow.as_ref().map(|flow| {
            let p = combine(&self.s[flow.line], k);
            (p, (norm(p) > flow.limit).then_some(flow.limit))
        })
    }

    /// Whether the fixed line changes its momentum between the cuts of the last point of [`Self::density`].
    pub(crate) fn is_above_limit(&self, work: &Work) -> bool {
        self.flow.as_ref().is_some_and(|flow| norm(work.k[flow.line]) > flow.limit)
    }

    /// Scale of a cut for the momenta `k` of all lines, and `t dE/dt` there. `None` outside the phase space of the fixed line.
    fn scale_of(&self, cut: &Cut, k: &[V3]) -> Option<(f64, f64)> {
        let lines = &cut.data.lines;
        let Some(flow) = &self.flow else {
            let mut p2 = [0.0; 6];
            for (p2, e) in p2.iter_mut().zip(lines) {
                *p2 = dot(k[*e], k[*e]);
            }
            let t = cut_scale(&p2[..lines.len()], &cut.m2, self.energy);
            return Some((t, p2.iter().zip(&cut.m2).map(|(p2, m2)| t * t * p2 / (m2 + t * t * p2).sqrt()).sum()));
        };
        let mut terms = [([0.0; 3], [0.0; 3], 0.0); 6];
        let (first, constant) = flow.first(k[flow.line]);
        for ((term, e), m2) in terms.iter_mut().zip(lines).zip(&cut.m2) {
            let p = k[*e];
            *term = (p, if constant && *e == flow.line { p } else { mul(flow.shares[*e], first) }, *m2);
        }
        path_scale(&terms[..lines.len()], self.energy)
    }

    /// Jacobian of the scaling by `t` at the momenta `k` of all lines.
    fn jacobian(&self, k: &[V3], t: f64) -> f64 {
        match &self.flow {
            None => t.powi(12),
            Some(flow) => {
                let size = norm(k[flow.line]);
                if size > flow.limit {
                    t.powi(10) * ((flow.limit + t * (size - flow.limit)) / size).powi(2)
                } else {
                    t.powi(9)
                }
            }
        }
    }

    /// Momentum of line `e` at the scale `t`.
    fn at_scale(&self, k: &[V3], e: usize, t: f64) -> V3 {
        match &self.flow {
            Some(flow) => {
                let (first, constant) = flow.first(k[flow.line]);
                if constant && e == flow.line {
                    return k[e];
                }
                let start = mul(flow.shares[e], first);
                axpy(t, sub(k[e], start), start)
            }
            None => mul(t, k[e]),
        }
    }

    /// Largest and smallest momentum of a line at `k`, at the scales of the cuts.
    pub(crate) fn momentum_range(&self, k: &[V3; LOOPS]) -> (f64, f64) {
        if self.flow.is_some() {
            let k: Vec<V3> = self.s.iter().map(|row| combine(row, k)).collect();
            let scales = self.cuts.iter().filter_map(|cut| self.scale_of(cut, &k));
            let sizes = scales.flat_map(|(t, _)| (0..k.len()).map(move |e| (t, e))).map(|(t, e)| norm(self.at_scale(&k, e, t)));
            return sizes.fold((0.0, f64::INFINITY), |(h, s), p| (h.max(p), s.min(p)));
        }
        let p: Vec<f64> = self.s.iter().map(|row| norm(combine(row, k))).collect();
        let (mut hardest, mut softest) = (0.0_f64, f64::INFINITY);
        for cut in &self.cuts {
            let p2: Vec<f64> = cut.data.lines.iter().map(|e| p[*e] * p[*e]).collect();
            let t = cut_scale(&p2, &cut.m2, self.energy);
            hardest = p.iter().fold(hardest, |h, p| h.max(t * p));
            softest = p.iter().fold(softest, |s, p| s.min(t * p));
        }
        (hardest, softest)
    }

    /// Whether no line is very hard or very soft, where cancellations are stronger than the denominators show.
    pub(crate) fn is_moderate(&self, k: &[V3; LOOPS]) -> bool {
        let (hardest, softest) = self.momentum_range(k);
        hardest < 3e3 && softest > 1e-2
    }

    /// Largest momentum of a line at the last point of [`Self::density`], at the scale of any cut.
    pub fn largest_momentum(&self, work: &Work) -> f64 {
        let largest = work.cuts.iter().flat_map(|c| &c.p).map(|p| dot(*p, *p)).fold(0.0, f64::max);
        largest.sqrt()
    }

    /// Loop momenta in the basis of the generated state.
    pub fn routed(&self, k: &[V3; LOOPS]) -> [V3; LOOPS] {
        match &self.routing {
            Some(m) => std::array::from_fn(|i| combine(&m[i], k)),
            None => *k,
        }
    }

    /// Number of coordinates of a channel without the three of the overall rotation.
    pub fn dimensions(&self, channel: usize) -> usize {
        let c = &self.channels[channel];
        let cut = |c: &ChannelData| 3 * self.cuts[c.cut].data.m.len() - 7;
        let ray = |c: &ChannelData| if self.groups[c.group].data.k == 1 { 2 } else { 5 };
        let spectator = |c: &ChannelData| if c.spectator.is_some() { 3 } else { 0 };
        match c.kind {
            Kind::Basis => 12,
            Kind::Flat => cut(&c.data) + 3 * (LOOPS + 1 - self.cuts[c.data.cut].data.m.len()),
            Kind::Ray => cut(&c.data) + spectator(&c.data) + 1 + ray(&c.data) + 1,
            Kind::Touch => cut(&c.data) + spectator(&c.data) + 1 + ray(&c.data) + 1,
            Kind::Landing => cut(&c.data) + 7,
            Kind::SoftOn => cut(&c.data) + 3 + 4,
            Kind::Spectator => cut(&c.data) + 3 + ray(&c.data) + 2,
            Kind::Double => cut(&c.data) + 8,
            Kind::Cone => cut(&c.data) + spectator(&c.data) + 5,
        }
    }

    /// Flat phase space of a cut in a fixed orientation: momenta of the active lines and weight (flat density / density
    /// of the map).
    fn flat(&self, cut: &Cut, c: &ChannelData, u: &mut Coordinates) -> ([V3; LOOPS], f64) {
        let n = cut.data.m.len();
        let mut m = [0.0; 6];
        for (m, line) in m.iter_mut().zip(&cut.order) {
            *m = cut.data.m[*line];
        }
        // The fitted density acts on the first two coordinates.
        let mut first = [u.next(), u.next()];
        if let Some(grid) = &c.grid {
            let [n1, n2] = CUT_BINS;
            first[0] = invert(|i| grid[i * n2..(i + 1) * n2].iter().sum(), n1, first[0]);
            let i = cell(first[0], n1);
            first[1] = invert(|j| grid[i * n2 + j], n2, first[1]);
        }
        if let Some([a1, b1, a2, b2]) = c.window {
            first = [a1 + (b1 - a1) * first[0], a2 + (b2 - a2) * first[1]];
        }
        let mut used = 0;
        let mut next = |u: &mut Coordinates| {
            used += 1;
            if used <= 2 { first[used - 1] } else { u.next() }
        };
        let mut sum = [0.0; 6];
        for i in 0..n {
            sum[i + 1] = sum[i] + m[i];
        }
        let mut mass = [0.0; 6];
        mass[n] = self.energy;
        let mut w = 1.0;
        for k in (3..=n).rev() {
            // mass of the first k-1 particles
            let (a, b) = (1.5 * (k - 2) as f64, 1.5);
            let (x, density) = beta_like(next(u), a, b);
            let range = mass[k] - sum[k];
            mass[k - 1] = sum[k - 1] + x * range;
            w *= 2.0 * mass[k - 1] * range / density;
        }
        mass[1] = m[0];
        let mut q = [[0.0; 3]; 6];
        let mut frame = [0.0; 3];
        let boost = |p: V3, m: f64, frame: V3, mass: f64| {
            let e = (m * m + dot(p, p)).sqrt();
            let e0 = (mass * mass + dot(frame, frame)).sqrt();
            axpy(dot(frame, p) / (mass * (e0 + mass)) + e / mass, frame, p)
        };
        for k in (2..=n).rev() {
            let (a, b, c) = (mass[k] * mass[k], mass[k - 1] * mass[k - 1], m[k - 1] * m[k - 1]);
            let ps = (a * a + b * b + c * c - 2.0 * (a * b + a * c + b * c)).max(0.0).sqrt() / (2.0 * mass[k]);
            w *= ps / (4.0 * mass[k]) * 4.0 * PI;
            let d = if k == n {
                [0.0, 0.0, 1.0]
            } else {
                let c = next(u);
                direction(c, if k == n - 1 { 0.0 } else { next(u) })
            };
            q[k - 1] = boost(mul(ps, d), m[k - 1], frame, mass[k]);
            frame = boost(mul(-ps, d), mass[k - 1], frame, mass[k]);
        }
        q[0] = frame;
        for i in 0..n {
            w *= 2.0 * (m[i] * m[i] + dot(q[i], q[i])).sqrt();
        }
        // The first line is a combination of the active ones, and the outgoing momenta add to zero.
        let mut out = [[0.0; 3]; LOOPS];
        for (q, line) in q.iter().zip(&cut.order).filter(|x| *x.1 > 0) {
            out[line - 1] = mul(cut.data.sign[line - 1], *q);
        }
        (out, w / cut.data.vol)
    }

    /// The first two coordinates of [`Self::flat`] from the momenta of the cut lines.
    fn cut_coordinates(&self, cut: &Cut, p: &[V3]) -> [f64; 2] {
        let n = cut.data.m.len();
        let line = |i: usize| p[cut.data.lines[cut.order[i]]];
        let m = |i: usize| cut.data.m[cut.order[i]];
        let energy = |i: usize| (m(i) * m(i) + dot(line(i), line(i))).sqrt();
        let sum = |k: usize| (0..k).map(m).sum::<f64>();
        let inverse = |x: f64, a: f64, b: f64| 1.0 - (1.0 - x.clamp(0.0, 1.0).powf(a)).max(0.0).powf(b);
        // The Higgs is the last particle: its energy gives the mass of the others.
        let higgs = energy(n - 1);
        let mass = (self.energy * self.energy + m(n - 1) * m(n - 1) - 2.0 * self.energy * higgs).max(0.0).sqrt();
        let x = (mass - sum(n - 1)) / (self.energy - sum(n));
        let first = inverse(x, 1.5 * (n - 2) as f64, 1.5);
        let second = if n == 3 {
            // direction of the second top in the rest frame of the pair, from its energy
            let (m1, m2) = (m(0) * m(0), m(1) * m(1));
            let s = mass * mass;
            let star = (s + m2 - m1) / (2.0 * mass);
            let momentum = (star * star - m2).max(0.0).sqrt();
            let recoil = dot(line(n - 1), line(n - 1)).sqrt();
            let c = (star * (self.energy - higgs) - energy(1) * mass) / (recoil * momentum).max(1e-300);
            0.5 * (c + 1.0)
        } else {
            // mass of the system without the last gluon
            let sign = |i: usize| cut.data.sign[cut.order[i] - 1];
            let others = (0..n - 2).fold([0.0; 3], |q, i| axpy(sign(i), line(i), q));
            let e = self.energy - higgs - energy(n - 2);
            let inner = (e * e - dot(others, others)).max(0.0).sqrt();
            let x = (inner - sum(n - 2)) / (mass - sum(n - 1)).max(1e-300);
            inverse(x, 1.5 * (n - 3) as f64, 1.5)
        };
        [first.clamp(0.0, 1.0), second.clamp(0.0, 1.0)]
    }

    /// Fixed parts of the lines of a group's thresholds, and the thresholds that exist. `None` near the boundary of a
    /// threshold.
    fn offsets(&self, group: &Group, fixed: &[V3], b: &mut [V3; 32]) -> Option<u32> {
        let g = &group.data;
        let mut scale = [1.0; 8];
        // The path starts from the same point for all cuts, also for a point at the scale of this cut.
        let (first, constant) = match (&self.flow, &group.flow) {
            (Some(flow), Some(own)) => flow.first(combine(&own.row, fixed)),
            _ => Default::default(),
        };
        for (x, cut) in g.cuts2.iter().enumerate() {
            if let Some(flow) = &group.flow {
                let mut terms = [([0.0; 3], [0.0; 3], 0.0); 6];
                for (i, (m, (share, same))) in cut.m.iter().zip(&flow.foreign[x]).enumerate() {
                    let p = combine(&cut.R[i], fixed);
                    terms[i] = (p, if constant && *same { p } else { mul(*share, first) }, m * m);
                }
                scale[x] = path_scale(&terms[..cut.m.len()], self.energy)?.0;
                continue;
            }
            let mut p2 = [0.0; 6];
            let mut m2 = [0.0; 6];
            let n = cut.m.len();
            for i in 0..n {
                let p = combine(&cut.R[i], fixed);
                (p2[i], m2[i]) = (dot(p, p), cut.m[i] * cut.m[i]);
            }
            scale[x] = cut_scale(&p2[..n], &m2[..n], self.energy);
        }
        for (i, row) in g.Rb.iter().enumerate() {
            let p = combine(row, fixed);
            b[i] = match (g.lines[i].1 >= 0, &group.flow) {
                (false, _) => p,
                (true, None) => mul(scale[g.lines[i].1 as usize], p),
                (true, Some(flow)) => {
                    let start = mul(flow.parts[i], first);
                    axpy(scale[g.lines[i].1 as usize], sub(p, start), start)
                }
            };
        }
        let mut existing = 0;
        for j in 0..group.space.surfaces.len() {
            let lowest = group.space.minimum(j, b);
            if lowest.abs() < 1e-9 {
                return None;
            }
            if lowest < 0.0 {
                existing |= 1 << j;
            }
        }
        Some(existing)
    }

    /// Start points, thresholds, landing points and channel densities at a point (diagnostics).
    pub fn report(&self, k: &[V3; LOOPS], work: &mut Work) -> String {
        let total = self.density(k, work);
        let mut out = format!("density {total:?}\n");
        for (i, group) in self.groups.iter().enumerate() {
            let g = &group.data;
            let s = &work.starts[i];
            let p = &work.cuts[g.cut].p;
            let edges = |l: &[usize]| l.iter().map(|l| self.edges[*l]).collect::<Vec<_>>();
            out += &format!("group {i} of cut {:?}, active {:?}, start points {}\n", self.cuts[g.cut].data.edges, edges(&g.active), s.count);
            let fixed: Vec<V3> = g.fixed.iter().map(|e| p[*e]).collect();
            let mut b = [[0.0; 3]; 32];
            let _ = self.offsets(group, &fixed, &mut b);
            for a in 0..g.thresholds.len() {
                for c in a + 1..g.thresholds.len() {
                    if s.existing >> a & 1 == 1
                        && s.existing >> c & 1 == 1
                        && let Some((center, depth)) = group.space.deepest(&b, 1 << a | 1 << c, &mut Memory::default())
                        && depth.abs() < 8.0
                    {
                        let x: f64 = (0..g.k).map(|l| sub(p[g.active[l]], center[l])).map(|x| dot(x, x)).sum();
                        out += &format!(
                            "   PAIR group {i}: T{:?} of {:?} and T{:?} of {:?}: common depth {depth:.4}, point at distance {:.2}\n",
                            g.thresholds[a].1, g.thresholds[a].0, g.thresholds[c].1, g.thresholds[c].0, x.sqrt()
                        );
                    }
                }
            }
            for m in 0..s.count {
                let at = |e: usize| {
                    let mut q = combine(&g.A[e], &s.center[m]);
                    for (f, e) in g.F[e].iter().zip(&fixed) {
                        q = axpy(*f, *e, q);
                    }
                    norm(q)
                };
                out += &format!("   start {m}: lines there {:?}\n", (0..self.edges.len()).map(|e| (self.edges[e], (1e4 * at(e)).round() / 1e4)).collect::<Vec<_>>());
                for (j, t) in g.thresholds.iter().enumerate().filter(|(j, _)| s.mask[m] >> j & 1 == 1) {
                    let depth = group.space.value_at(j, &s.center[m], &b);
                    out += &format!("      T{:?} of cut {:?}: depth {:.4}, lowest {:.3}", t.1, t.0, depth, group.space.minimum(j, &b));
                    if j < g.own {
                        let ray = work.rays[i][j][m];
                        let x = &work.x[i][m];
                        let land: Vec<_> = (0..self.edges.len()).map(|e| (self.edges[e], norm(axpy(ray.ratio - 1.0, combine(&g.A[e], x), p[e])))).filter(|x| x.1 < 5.0).map(|x| (x.0, format!("{:.2e}", x.1))).collect();
                        out += &format!(", r*/r - 1 = {:.3e}, soft at the landing point {land:?}", ray.ratio - 1.0);
                        let mut there = [[0.0; 3]; 2];
                        for a in 0..g.k {
                            there[a] = axpy(ray.ratio, x[a], s.center[m][a]);
                        }
                        for i in (0..g.own).filter(|i| *i != j && s.existing >> i & 1 == 1) {
                            let value = group.space.value_at(i, &there, &b);
                            if value.abs() < 5.0 {
                                out += &format!("\n         LAND group {i} T{:?} of {:?} from start {m}: T{:?} = {value:.4} there, landing distance {:.2}", t.1, t.0, g.thresholds[i].1, ray.r * ray.ratio);
                            }
                        }
                    }
                    out += "\n";
                }
            }
        }
        for (name, d) in self.names.iter().zip(&work.density).filter(|x| *x.1 > 0.0) {
            out += &format!("   {name}: {d:.3e}\n");
        }
        out
    }

    /// Smallest `r/r*` of the last point of [`Self::density`] for the group and threshold of a channel.
    pub fn nearest(&self, channel: usize, work: &Work) -> f64 {
        let c = &self.channels[channel].data;
        let s = &work.starts[c.group];
        (0..s.count)
            .filter(|m| s.mask[*m] >> c.T & 1 == 1)
            .map(|m| 1.0 / work.rays[c.group][c.T][m].ratio)
            .fold(f64::INFINITY, |a, b| if b > 0.0 { a.min(b) } else { a })
    }

    /// Images of the last point of [`Self::density`] on the other side of the thresholds of its counterterms, along the
    /// rays from their start points: group, threshold, start point, `r*/r`, depth of the start point, scale of the cut and
    /// the displacements of all lines at that scale.
    pub fn images(&self, work: &Work) -> Vec<Vec<f64>> {
        let mut out = Vec::new();
        for (i, group) in self.groups.iter().enumerate() {
            let g = &group.data;
            let s = &work.starts[i];
            let p = &work.cuts[g.cut].p;
            let largest = (0..p.len()).max_by(|a, b| norm(work.k[*a]).total_cmp(&norm(work.k[*b]))).unwrap();
            let scale = norm(p[largest]) / norm(work.k[largest]);
            let fixed: Vec<V3> = g.fixed.iter().map(|e| p[*e]).collect();
            let mut b = [[0.0; 3]; 32];
            let _ = self.offsets(group, &fixed, &mut b);
            for m in 0..s.count {
                for j in (0..g.own).filter(|j| s.mask[m] >> j & 1 == 1) {
                    let ratio = work.rays[i][j][m].ratio;
                    let depth = group.space.value_at(j, &s.center[m], &b);
                    let mut row = vec![i as f64, g.cut as f64, j as f64, m as f64, ratio, depth, scale];
                    for e in 0..p.len() {
                        row.extend(mul(2.0 * ratio - 2.0, combine(&g.A[e], &work.x[i][m])));
                    }
                    out.push(row);
                }
            }
        }
        out
    }

    /// Forget the fitted densities of all channels.
    pub fn without_grids(mut self) -> Self {
        for c in &mut self.channels {
            (c.data.grid, c.data.radial, c.data.angular) = (None, None, None);
        }
        self
    }

    /// For every channel at the last point of [`Self::density`]: cell of the cut momenta, the three radial cells and the
    /// cells of the two directions, 255 where a channel has none.
    pub fn cells(&self, work: &mut Work, out: &mut Vec<[u8; 6]>) {
        out.clear();
        let mut memory = std::mem::take(&mut work.memory);
        for channel in &self.channels {
            let c = &channel.data;
            if channel.kind == Kind::Basis {
                out.push([255; 6]);
                continue;
            }
            let at = &work.cuts[c.cut];
            let p = &at.p;
            let bin = |x: f64| if x.is_finite() { cell(x, RADIAL_BINS) as u8 } else { 255 };
            let ray = |group: usize, t: usize| -> u8 {
                let starts = &work.starts[group];
                let m = (0..starts.count).find(|m| starts.mask[*m] >> t & 1 == 1);
                m.map_or(255, |m| {
                    let ratio = work.rays[group][t][m].ratio;
                    if ratio > 0.0 { bin(1.0 / (1.0 + ratio)) } else { 255 }
                })
            };
            let spectator = c.spectator.map_or(255, |e| {
                let r = norm(p[e]);
                bin(r / (c.S0 + r))
            });
            let radial = match channel.kind {
                Kind::Flat => {
                    let loops = &c.basis[self.cuts[c.cut].data.m.len() - 1..];
                    let x = |i: usize| {
                        loops.get(i).map_or(255, |e| {
                            let r = norm(p[*e]);
                            bin(r / (c.s0 + r))
                        })
                    };
                    [x(0), x(1), 255]
                }
                Kind::Ray if c.near => [255, spectator, 255],
                Kind::Ray => [ray(c.group, c.T), spectator, 255],
                Kind::Touch | Kind::Cone => {
                    let g = &self.groups[c.group].data;
                    let starts = &work.starts[c.group];
                    let fixed: Vec<V3> = g.fixed.iter().map(|e| p[*e]).collect();
                    let meeting = c.set.iter().all(|j| starts.existing >> j & 1 == 1).then(|| {
                        self.meeting_point(&self.groups[c.group], &fixed, &c.set, &mut memory[c.group])
                    });
                    let own = meeting.flatten().and_then(|(center, depth)| {
                        if channel.kind == Kind::Touch {
                            let r = (0..g.k).map(|a| sub(p[g.active[a]], center[a])).map(|x| dot(x, x)).sum::<f64>().sqrt();
                            return (r < TOUCH_HIGH).then(|| [touch_coordinate(r, depth.abs() + TOUCH_LOW), f64::NAN]);
                        }
                        let m = (0..starts.count).find(|m| starts.mask[*m] >> c.T & 1 == 1)?;
                        let ratio = work.rays[c.group][c.T][m].ratio;
                        let at = &starts.center[m];
                        self.cone(c, &work.x[c.group][m], ratio, sub(center[0], at[0]), depth, p).map(|x| x.1)
                    });
                    let [x, y] = own.map_or([255; 2], |x| x.map(bin));
                    [x, spectator, y]
                }
                Kind::Landing => {
                    let m = (0..work.starts[c.group].count).find(|m| work.starts[c.group].mask[*m] >> c.T & 1 == 1);
                    let own = m.and_then(|m| {
                        let ratio = work.rays[c.group][c.T][m].ratio;
                        self.landing(channel, &self.groups[c.group], &work.x[c.group][m], ratio, p).map(|x| x.1)
                    });
                    let [x, y] = own.map_or([255; 2], |x| x.map(bin));
                    [x, y, 255]
                }
                Kind::SoftOn => {
                    let m = (0..work.starts[c.group].count).find(|m| work.starts[c.group].mask[*m] >> c.T & 1 == 1);
                    let own = m.and_then(|m| self.soft_on(channel, &self.groups[c.group], &work.x[c.group][m], p));
                    own.map_or([255; 3], |x| x.1.map(bin))
                }
                Kind::Double if c.near => [255; 3],
                Kind::Double => {
                    let second = &self.groups[c.group2];
                    let fixed: Vec<V3> = second.data.fixed.iter().map(|e| p[*e]).collect();
                    let starts = self.own_starts(second, &fixed, &mut memory[c.group2]);
                    let m = (0..starts.count).find(|m| starts.mask[*m] >> c.T2 & 1 == 1);
                    let other = m.map_or(255, |m| {
                        let x = [sub(p[second.data.active[0]], starts.center[m][0]), [0.0; 3]];
                        let ratio = self.ratio(second, &second.own_lines[c.T2], &x, |e| p[e]);
                        if ratio > 0.0 { bin(1.0 / (1.0 + ratio)) } else { 255 }
                    });
                    [ray(c.group, c.T), other, 255]
                }
                _ => [255; 3],
            };
            // directions of the same loops, as in the density
            let toward = |d: Option<V3>| d.map_or(255, |d| at.axes.cell(d) as u8);
            let displaced = |group: usize, t: usize, a: usize| -> Option<V3> {
                let starts = &work.starts[group];
                let m = (0..starts.count).find(|m| starts.mask[*m] >> t & 1 == 1)?;
                Some(work.x[group][m][a])
            };
            let spectator = c.spectator.map(|e| p[e]);
            let angular = match channel.kind {
                Kind::Flat => {
                    let loops = &c.basis[self.cuts[c.cut].data.m.len() - 1..];
                    [loops.first().map(|e| p[*e]), loops.get(1).map(|e| p[*e])]
                }
                Kind::Ray if self.groups[c.group].data.k == 1 => [displaced(c.group, c.T, 0), spectator],
                Kind::Ray => [displaced(c.group, c.T, 0), displaced(c.group, c.T, 1)],
                Kind::Landing => {
                    let starts = &work.starts[c.group];
                    let m = (0..starts.count).find(|m| starts.mask[*m] >> c.T & 1 == 1);
                    match m {
                        Some(m) if work.rays[c.group][c.T][m].ratio > 0.0 => {
                            let (x, ratio) = (&work.x[c.group][m], work.rays[c.group][c.T][m].ratio);
                            let land = |e: usize| axpy(ratio - 1.0, combine(&self.groups[c.group].data.A[e], x), p[e]);
                            let mut b = [[0.0; 3]; 6];
                            for (i, e) in c.Tlines.iter().enumerate() {
                                b[i] = axpy(-c.ry[i], land(c.y), land(*e));
                            }
                            [Some(land(c.s)), Some(sub(land(c.y), self.slice(channel, &b).0))]
                        }
                        _ => [None, None],
                    }
                }
                Kind::SoftOn if self.groups[c.group].data.k == 1 => [None, Some(p[c.y])],
                Kind::SoftOn => {
                    let starts = &work.starts[c.group];
                    let m = (0..starts.count).find(|m| starts.mask[*m] >> c.T & 1 == 1);
                    [None, m.map(|m| combine(&self.groups[c.group].data.A[c.y], &work.x[c.group][m]))]
                }
                Kind::Double => {
                    let second = &self.groups[c.group2];
                    let fixed: Vec<V3> = second.data.fixed.iter().map(|e| p[*e]).collect();
                    let starts = self.own_starts(second, &fixed, &mut memory[c.group2]);
                    let m = (0..starts.count).find(|m| starts.mask[*m] >> c.T2 & 1 == 1);
                    [displaced(c.group, c.T, 0), m.map(|m| sub(p[second.data.active[0]], starts.center[m][0]))]
                }
                Kind::Cone => [None, spectator],
                _ => [None, None],
            };
            let first = window_cell(c, at.first).map_or(255, |x| x.0 as u8);
            out.push([first, radial[0], radial[1], radial[2], toward(angular[0]), toward(angular[1])]);
        }
        work.memory = memory;
    }

    /// Named geometric quantities of a point (diagnostics): line momenta at the scale of every cut, depth of the start
    /// points, distance to the thresholds along the rays, energies of the thresholds and soft lines at the landing points.
    pub fn features(&self, k: &[V3; LOOPS], work: &mut Work, names: &mut Vec<String>, out: &mut Vec<f64>) {
        names.clear();
        out.clear();
        if self.density(k, work).is_none() {
            return;
        }
        let edge = |e: usize| self.edges[e];
        let name = |l: &[usize]| l.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
        for (cut, at) in self.cuts.iter().zip(&work.cuts) {
            for (e, p) in at.p.iter().enumerate() {
                names.push(format!("cut {} |p{}|", name(&cut.data.edges), edge(e)));
                out.push(norm(*p));
            }
        }
        for (i, group) in self.groups.iter().enumerate() {
            let g = &group.data;
            let s = &work.starts[i];
            let p = &work.cuts[g.cut].p;
            let label = format!("cut {} loop {}", name(&self.cuts[g.cut].data.edges), g.active.iter().map(|e| edge(*e).to_string()).collect::<Vec<_>>().join(","));
            let fixed: Vec<V3> = g.fixed.iter().map(|e| p[*e]).collect();
            let mut b = [[0.0; 3]; 32];
            let _ = self.offsets(group, &fixed, &mut b);
            let depth = (0..g.thresholds.len())
                .filter(|j| s.mask[0] >> j & 1 == 1)
                .map(|j| group.space.value_at(j, &s.center[0], &b))
                .fold(-600.0, f64::max);
            names.push(format!("{label} depth"));
            out.push(if s.count > 0 { -depth } else { f64::NAN });
            names.push(format!("{label} starts"));
            out.push(s.count as f64);
            for j in 0..g.own {
                let t = name(&g.thresholds[j].1);
                let energy: f64 = group.own_lines[j].iter().map(|e| (self.m2[*e] + dot(p[*e], p[*e])).sqrt()).sum();
                names.push(format!("{label} E(T{t})-Q"));
                out.push(energy - self.energy);
                let ray = work.rays[i][j][0];
                let valid = s.count > 0 && ray.ratio > 0.0;
                names.push(format!("{label} T{t} r/r*"));
                out.push(if valid { 1.0 / ray.ratio } else { f64::NAN });
                let x = &work.x[i][0];
                for e in (0..self.edges.len()).filter(|e| self.m2[*e] == 0.0 && g.A[*e].iter().any(|a| *a != 0.0)) {
                    names.push(format!("{label} T{t} landing |p{}|", edge(e)));
                    out.push(if valid { norm(axpy(ray.ratio - 1.0, combine(&g.A[e], x), p[e])) } else { f64::NAN });
                }
            }
        }
    }

    /// Why the density is undecided at a point (diagnostics).
    pub fn explain(&self, work: &mut Work) -> String {
        for (i, group) in self.groups.iter().enumerate().filter(|(i, g)| g.leader == *i) {
            let fixed: Vec<V3> = group.data.fixed.iter().map(|e| work.cuts[group.data.cut].p[*e]).collect();
            let mut b = [[0.0; 3]; 32];
            let Some(existing) = self.offsets(group, &fixed, &mut b) else {
                let values: Vec<f64> = (0..group.space.surfaces.len()).map(|j| group.space.minimum(j, &b)).collect();
                return format!("group {i}: threshold at its boundary, {values:?}");
            };
            if existing == 0 {
                continue;
            }
            match group.space.deepest(&b, existing, &mut work.memory[i]) {
                None => return format!("group {i} ({} loops): solver failed, {} thresholds, {}", group.data.k, existing.count_ones(), group.space.describe(&b, existing)),
                Some((_, depth)) if (depth + 1e-6).abs() < 1e-9 => return format!("group {i}: depth {depth:e}"),
                Some((_, depth)) if depth > -1e-6 => {
                    if self.starts(group, &fixed, &mut work.memory[i]).uncertain {
                        return format!("group {i} ({} loops): no common point (depth {depth:e}) and an undecided subset", group.data.k);
                    }
                }
                _ => {}
            }
        }
        "channel".into()
    }

    /// Start points for the thresholds of the group's own cut alone.
    fn own_starts(&self, group: &Group, fixed: &[V3], memory: &mut Memory) -> Starts {
        let g = &group.data;
        let mut b = [[0.0; 3]; 32];
        for (i, row) in g.Rb.iter().enumerate().filter(|(i, _)| g.lines[*i].1 < 0) {
            b[i] = combine(row, fixed);
        }
        let mut existing = 0;
        for j in 0..g.own {
            let lowest = group.space.minimum(j, &b);
            if lowest.abs() < 1e-9 {
                return Starts { uncertain: true, ..Default::default() };
            }
            existing |= ((lowest < 0.0) as u32) << j;
        }
        group.space.starts(&b, existing, memory)
    }

    fn starts(&self, group: &Group, fixed: &[V3], memory: &mut Memory) -> Starts {
        let mut b = [[0.0; 3]; 32];
        match self.offsets(group, fixed, &mut b) {
            Some(existing) => group.space.starts(&b, existing, memory),
            None => Starts { uncertain: true, ..Default::default() },
        }
    }

    /// Deepest point of the own thresholds `set` of a group and its depth, if all of them exist.
    fn meeting_point(&self, group: &Group, fixed: &[V3], set: &[usize], memory: &mut Memory) -> Option<([V3; 2], f64)> {
        let set: u32 = set.iter().map(|j| 1 << j).sum();
        // Several channels ask for the same point.
        if let Some(x) = memory.meeting.iter().find(|x| x.0 == set && x.1[..] == *fixed) {
            return x.2;
        }
        let mut b = [[0.0; 3]; 32];
        let existing = self.offsets(group, fixed, &mut b)?;
        if existing & set != set {
            return None;
        }
        let found = group.space.deepest(&b, set, memory);
        memory.meeting.retain(|x| x.0 != set);
        memory.meeting.push((set, fixed.into(), found));
        found
    }

    /// Distance of a threshold along `x` from the start point `center`, in units of `x`; negative if the start is not
    /// inside. `lines` are its lines, `p` gives their momenta at `center + x`.
    fn ratio(&self, group: &Group, lines: &[usize], x: &[V3; 2], p: impl Fn(usize) -> V3) -> f64 {
        let mut terms = [(0.0, 0.0, 0.0); 6];
        let (mut inside, mut largest, mut far) = (0.0, 0.0, 0.0);
        for (term, &e) in terms.iter_mut().zip(lines) {
            let a = combine(&group.data.A[e], x);
            let b = sub(p(e), a);
            let (aa, bb) = (dot(a, a), dot(b, b));
            *term = (self.m2[e] + bb, dot(a, b), aa);
            inside += term.0.sqrt();
            if aa > largest {
                (largest, far) = (aa, bb.sqrt());
            }
        }
        if inside >= self.energy || largest == 0.0 {
            return -1.0;
        }
        largest_root(&terms[..lines.len()], self.energy, (self.energy + far) / largest.sqrt())
    }

    /// Density of every channel at `k` in `work.density`; returns the density of the mixture. `None` if the start
    /// points are uncertain there.
    pub fn density(&self, k: &[V3; LOOPS], work: &mut Work) -> Option<f64> {
        let n = self.s.len();
        work.k.clear();
        work.k.extend(self.s.iter().map(|row| combine(row, k)));
        work.cuts.resize_with(self.cuts.len(), Default::default);
        for (cut, at) in self.cuts.iter().zip(&mut work.cuts) {
            let (t, slope) = self.scale_of(cut, &work.k)?;
            at.p.clear();
            at.p.extend((0..n).map(|e| self.at_scale(&work.k, e, t)));
            at.prefactor = self.jacobian(&work.k, t) / (slope * cut.data.vol);
            at.first = self.cut_coordinates(cut, &at.p);
            let n = cut.data.m.len();
            let outgoing = |i: usize| mul(cut.data.sign[cut.order[i] - 1], at.p[cut.data.lines[cut.order[i]]]);
            let others = (0..n - 1).fold([0.0; 3], |q, i| sub(q, outgoing(i)));
            let z = mul(1.0 / norm(others), others);
            let next = outgoing(n - 2);
            let x = axpy(-dot(next, z), z, next);
            let x = mul(1.0 / norm(x), x);
            at.axes = Axes([x, cross(z, x), z]);
        }
        debug_assert_eq!(n, work.k.len());
        work.starts.resize_with(self.groups.len(), Default::default);
        work.x.resize_with(self.groups.len(), Default::default);
        work.rays.resize_with(self.groups.len(), Default::default);
        work.memory.resize_with(self.groups.len(), Default::default);
        for (i, group) in self.groups.iter().enumerate() {
            let p = &work.cuts[group.data.cut].p;
            if group.leader == i {
                let mut fixed = [[0.0; 3]; LOOPS];
                for (f, e) in fixed.iter_mut().zip(&group.data.fixed) {
                    *f = p[*e];
                }
                work.starts[i] = self.starts(group, &fixed[..group.data.fixed.len()], &mut work.memory[i]);
            } else {
                let theirs = work.starts[group.leader];
                let swap = |c: [V3; 2]| {
                    let mut out = [[0.0; 3]; 2];
                    for (a, axis) in group.axes.iter().enumerate() {
                        out[a] = c[*axis];
                    }
                    out
                };
                let bits = |mask: u32| {
                    group.order.iter().enumerate().map(|(j, o)| (mask >> o & 1) << j).sum::<u32>()
                };
                let mut mine = theirs;
                mine.existing = bits(theirs.existing);
                mine.deepest = swap(theirs.deepest);
                for m in 0..theirs.count {
                    mine.mask[m] = bits(theirs.mask[m]);
                    mine.center[m] = swap(theirs.center[m]);
                }
                work.starts[i] = mine;
            }
            let starts = &work.starts[i];
            if starts.uncertain {
                return None;
            }
            // Rays through the point, once per own threshold and start point.
            let rays = &mut work.rays[i];
            rays.clear();
            rays.resize(group.data.own, [Ray::default(); MOST]);
            for m in 0..starts.count {
                let mut x = [[0.0; 3]; 2];
                for a in 0..group.data.k {
                    x[a] = sub(p[group.data.active[a]], starts.center[m][a]);
                }
                work.x[i][m] = x;
                let r = (dot(x[0], x[0]) + dot(x[1], x[1])).sqrt();
                for j in (0..group.data.own).filter(|j| starts.mask[m] >> j & 1 == 1) {
                    let ratio = self.ratio(group, &group.own_lines[j], &x, |e| p[e]);
                    rays[j][m] = Ray { r, ratio };
                }
            }
        }
        let mut density = std::mem::take(&mut work.density);
        let mut memory = std::mem::take(&mut work.memory);
        density.clear();
        let mut total = 0.0;
        for (channel, weight) in self.channels.iter().zip(&self.weights) {
            let d = if *weight == 0.0 { Some(0.0) } else { self.channel_density(channel, work, &mut memory) };
            let Some(d) = d else {
                work.memory = memory;
                return None;
            };
            let d = if d.is_finite() { d } else { 0.0 };
            total += weight * d;
            density.push(d);
        }
        work.density = density;
        work.memory = memory;
        Some(total)
    }

    fn channel_density(&self, channel: &Channel, work: &Work, memory: &mut [Memory]) -> Option<f64> {
        let c = &channel.data;
        if channel.kind == Kind::Basis {
            let r: [f64; LOOPS] = std::array::from_fn(|l| norm(work.k[c.lines[l]]));
            return Some(shape_density(&r));
        }
        let at = &work.cuts[c.cut];
        let p = &at.p;
        let Some((cell_of_cut, area)) = window_cell(c, at.first) else { return Some(0.0) };
        let prefactor = at.prefactor * c.grid.as_ref().map_or(1.0, |g| g[cell_of_cut]) / area;
        if channel.kind == Kind::Flat {
            let loops = &c.basis[self.cuts[c.cut].data.m.len() - 1..];
            return Some(loops.iter().enumerate().fold(prefactor, |g, (i, e)| {
                let r = norm(p[*e]);
                g * spherical(c.s0, r) * radial_density(c, i, r / (c.s0 + r)) * angular_density(c, i, &at.axes, p[*e])
            }));
        }
        // `1/(1 + lam)^2` along the rays, or log-uniform next to the start point
        let along = |which: usize, lam: f64| {
            if c.near { near_density(lam) } else { radial_density(c, which, lam / (1.0 + lam)) / (1.0 + lam).powi(2) }
        };
        // rays of threshold `t` from its start points
        let rays = |group: usize, t: usize| -> f64 {
            let starts = &work.starts[group];
            let d = 3 * self.groups[group].data.k;
            let (mut sum, mut count) = (0.0, 0);
            for m in (0..starts.count).filter(|m| starts.mask[*m] >> t & 1 == 1) {
                count += 1;
                let Ray { r, ratio } = work.rays[group][t][m];
                if ratio > 0.0 {
                    let lam = 1.0 / ratio;
                    let mut x = along(0, lam) / (r.powi(d as i32 - 1) * ratio * r * sphere(d));
                    if c.angular.is_some() {
                        let displacement = &work.x[group][m];
                        x *= angular_density(c, 0, &at.axes, displacement[0]);
                        if d == 6 {
                            x *= angular_density(c, 1, &at.axes, displacement[1]);
                        }
                    }
                    if x.is_finite() {
                        sum += x;
                    }
                }
            }
            sum / count.max(1) as f64
        };
        let group = &self.groups[c.group];
        let g = &group.data;
        let starts = &work.starts[c.group];
        let d = 3 * g.k;
        let spectator = c.spectator.map_or(1.0, |e| {
            let r = norm(p[e]);
            let angular = if channel.kind == Kind::Spectator { 1.0 } else { angular_density(c, 1, &at.axes, p[e]) };
            spherical(c.S0, r) * radial_density(c, 1, r / (c.S0 + r)) * angular
        });
        let mine = |m: &usize| starts.mask[*m] >> c.T & 1 == 1;
        let count = (0..starts.count).filter(mine).count() as f64;
        Some(match channel.kind {
            Kind::Ray => rays(c.group, c.T) * prefactor * spectator,
            Kind::Double => {
                let second = &self.groups[c.group2];
                let mut fixed = [[0.0; 3]; LOOPS];
                for (f, e) in fixed.iter_mut().zip(&second.data.fixed) {
                    *f = p[*e];
                }
                let starts = self.own_starts(second, &fixed[..second.data.fixed.len()], &mut memory[c.group2]);
                if starts.uncertain {
                    return None;
                }
                let (mut sum, mut count) = (0.0, 0);
                for m in (0..starts.count).filter(|m| starts.mask[*m] >> c.T2 & 1 == 1) {
                    count += 1;
                    let x = [sub(p[second.data.active[0]], starts.center[m][0]), [0.0; 3]];
                    let ratio = self.ratio(second, &second.own_lines[c.T2], &x, |e| p[e]);
                    if ratio > 0.0 {
                        let (r, lam) = (norm(x[0]), 1.0 / ratio);
                        sum += along(1, lam) * angular_density(c, 1, &at.axes, x[0]) / (4.0 * PI * r.powi(3) * ratio);
                    }
                }
                if count == 0 { 0.0 } else { rays(c.group, c.T) * sum / count as f64 * prefactor }
            }
            Kind::Landing => {
                if let Some(smin) = c.smin
                    && (starts.count != 1 || starts.mask[0] != starts.existing || !self.moved(group, c, &starts.center[0], p, smin))
                {
                    return Some(0.0);
                }
                let mut sum = 0.0;
                for m in (0..starts.count).filter(mine) {
                    let x = &work.x[c.group][m];
                    let ratio = work.rays[c.group][c.T][m].ratio;
                    if let Some((v, radial, [s, from])) = self.landing(channel, group, x, ratio, p) {
                        let v = v
                            * radial_density(c, 0, radial[0])
                            * radial_density(c, 1, radial[1])
                            * angular_density(c, 0, &at.axes, s)
                            * angular_density(c, 1, &at.axes, from);
                        if v.is_finite() && v > 0.0 {
                            sum += v / count;
                        }
                    }
                }
                sum * prefactor
            }
            Kind::SoftOn => {
                let mut sum = 0.0;
                for m in (0..starts.count).filter(mine) {
                    if let Some((v, radial, other)) = self.soft_on(channel, group, &work.x[c.group][m], p) {
                        let v = v
                            * (0..3).map(|i| radial_density(c, i, radial[i])).product::<f64>()
                            * angular_density(c, 1, &at.axes, other);
                        if v.is_finite() {
                            sum += v / count;
                        }
                    }
                }
                sum * prefactor
            }
            Kind::Touch => {
                let mut fixed = [[0.0; 3]; LOOPS];
                for (f, e) in fixed.iter_mut().zip(&g.fixed) {
                    *f = p[*e];
                }
                let all = c.set.iter().all(|j| starts.existing >> j & 1 == 1);
                if !all {
                    return Some(0.0);
                }
                let (center, depth) = self.meeting_point(group, &fixed[..g.fixed.len()], &c.set, &mut memory[c.group])?;
                let r = (0..g.k).map(|a| sub(p[g.active[a]], center[a])).map(|x| dot(x, x)).sum::<f64>().sqrt();
                let angular: f64 =
                    (0..g.k).map(|a| angular_density(c, a, &at.axes, sub(p[g.active[a]], center[a]))).product();
                let h = depth.abs() + TOUCH_LOW;
                if r >= TOUCH_HIGH {
                    return Some(0.0);
                }
                prefactor * radial_density(c, 0, touch_coordinate(r, h)) / (1.0 + depth.abs() / TOUCH_DEPTH)
                    / ((r + h) * (TOUCH_HIGH / h).ln_1p())
                    / (r.powi(d as i32 - 1) * sphere(d))
                    * spectator
                    * angular
            }
            Kind::Cone => {
                let mut fixed = [[0.0; 3]; LOOPS];
                for (f, e) in fixed.iter_mut().zip(&g.fixed) {
                    *f = p[*e];
                }
                if !c.set.iter().all(|j| starts.existing >> j & 1 == 1) {
                    return Some(0.0);
                }
                let (meeting, depth) = self.meeting_point(group, &fixed[..g.fixed.len()], &c.set, &mut memory[c.group])?;
                if depth <= 0.0 {
                    return Some(0.0);
                }
                let mut sum = 0.0;
                for m in (0..starts.count).filter(mine) {
                    let axis = sub(meeting[0], starts.center[m][0]);
                    let ratio = work.rays[c.group][c.T][m].ratio;
                    if let Some((v, radial)) = self.cone(c, &work.x[c.group][m], ratio, axis, depth, p) {
                        let v = v * radial_density(c, 0, radial[0]) * radial_density(c, 2, radial[1]);
                        if v.is_finite() {
                            sum += v / count;
                        }
                    }
                }
                sum * prefactor * spectator / (1.0 + depth / TOUCH_DEPTH)
            }
            Kind::Spectator => {
                let mut fixed = [[0.0; 3]; LOOPS];
                for (f, e) in fixed.iter_mut().zip(&g.fixed) {
                    *f = p[*e];
                }
                if starts.existing >> c.T & 1 == 0 {
                    return Some(0.0);
                }
                let (center, depth) = self.meeting_point(group, &fixed[..g.fixed.len()], &[c.T], &mut memory[c.group])?;
                if depth >= -1e-6 {
                    return Some(0.0);
                }
                let mut x = [[0.0; 3]; 2];
                for a in 0..g.k {
                    x[a] = sub(p[g.active[a]], center[a]);
                }
                let r = (dot(x[0], x[0]) + dot(x[1], x[1])).sqrt();
                let ratio = self.ratio(group, &group.own_lines[c.T], &x, |e| p[e]);
                if ratio <= 0.0 {
                    return Some(0.0);
                }
                let s = norm(p[c.spectator.unwrap()]);
                let w = width(s, self.slope(group, &group.own_lines[c.T], &x, ratio, |e| p[e]));
                prefactor * spectator_density(1.0 / ratio, w)
                    / (r.powi(d as i32 - 1) * ratio * r * sphere(d))
                    * soft_density(s)
                    / (4.0 * PI * s * s)
                    * angular_density(c, 0, &at.axes, x[0])
                    * angular_density(c, 1, &at.axes, p[c.spectator.unwrap()])
            }
            Kind::Flat | Kind::Basis => unreachable!(),
        })
    }

    /// Change of the threshold energy with `lam` at the landing point.
    fn slope(&self, group: &Group, lines: &[usize], x: &[V3; 2], ratio: f64, p: impl Fn(usize) -> V3) -> f64 {
        lines
            .iter()
            .map(|&e| {
                let a = combine(&group.data.A[e], x);
                let star = axpy(ratio - 1.0, a, p(e));
                dot(star, a) * ratio / (self.m2[e] + dot(star, star)).sqrt()
            })
            .sum()
    }

    /// Whether the start point gives line `s` a momentum above `smin`.
    fn moved(&self, group: &Group, c: &ChannelData, center: &[V3; 2], p: &[V3], smin: f64) -> bool {
        let g = &group.data;
        let mut q = combine(&g.A[c.s], center);
        for (f, e) in g.F[c.s].iter().zip(&g.fixed) {
            q = axpy(*f, p[*e], q);
        }
        norm(q) > smin
    }

    /// Interior point `y0` of the slice with the soft line at `s`, for the momenta `b` of the threshold's lines at
    /// `y = 0`; false if it is outside.
    fn slice(&self, channel: &Channel, b: &[V3; 6]) -> (V3, bool) {
        let c = &channel.data;
        let n = c.ry.len();
        let energy = |y: V3| -> f64 {
            (0..n)
                .map(|i| {
                    let q = axpy(c.ry[i], y, b[i]);
                    (channel.m2[i] + dot(q, q)).sqrt()
                })
                .sum()
        };
        if energy([0.0; 3]) < self.energy - 5.0 {
            return ([0.0; 3], true);
        }
        let (mut y0, mut sum) = ([0.0; 3], 0.0);
        for i in (0..n).filter(|i| c.ry[*i].abs() > 0.5) {
            let w = 1.0 / (c.mT[i] + SLICE_MASS);
            y0 = axpy(-w / c.ry[i], b[i], y0);
            sum += w;
        }
        y0 = mul(1.0 / sum, y0);
        (y0, energy(y0) < self.energy)
    }

    /// Plain density of a landing channel without the factor of the cut momenta, its radial coordinates and the
    /// directions of the soft line and of the other loop at the landing point.
    fn landing(
        &self, channel: &Channel, group: &Group, x: &[V3; 2], ratio: f64, p: &[V3],
    ) -> Option<(f64, [f64; 2], [V3; 2])> {
        if ratio <= 0.0 {
            return None;
        }
        let c = &channel.data;
        let g = &group.data;
        let at = |e: usize| axpy(ratio - 1.0, combine(&g.A[e], x), p[e]);
        let (s, y) = (at(c.s), at(c.y));
        let m = norm(s);
        let mut star = [[0.0; 3]; 6];
        let mut b = [[0.0; 3]; 6];
        let mut dl = 0.0;
        for (i, &e) in c.Tlines.iter().enumerate() {
            let a = combine(&g.A[e], x);
            star[i] = axpy(ratio - 1.0, a, p[e]);
            b[i] = axpy(-c.ry[i], y, star[i]);
            star[i] = mul(1.0 / (channel.m2[i] + dot(star[i], star[i])).sqrt(), star[i]);
            dl += dot(star[i], a) * ratio;
        }
        let (y0, inside) = self.slice(channel, &b);
        if !inside {
            return None;
        }
        let from = sub(y, y0);
        let r = norm(from);
        let dr: f64 = (0..c.ry.len()).map(|i| c.ry[i] * dot(star[i], from)).sum::<f64>() / r;
        if dr <= 0.0 || dl <= 0.0 {
            return None;
        }
        let (w, w2) = (width(m, ratio * norm(combine(&g.A[c.s], x))), width(m, dl));
        let lam = 1.0 / ratio;
        let v = soft_density(m) / (4.0 * PI * m * m) / (4.0 * PI) * ray_density(lam, w, w2) * dr
            / (lam.powi(3 * g.k as i32 - 1) * r * r * dl);
        Some((v, [soft_coordinate(m), ray_coordinate(lam, w, w2)], [s, from]))
    }

    /// Plain density of rays aimed at the place where threshold `T` almost touches the other threshold of `set`, without
    /// the factors of the cut momenta and of the spectator, and the coordinates of the angle and of the distance. `x` is
    /// the displacement of the point from the start point, `axis` the one of the meeting point.
    fn cone(&self, c: &ChannelData, x: &[V3; 2], ratio: f64, axis: V3, depth: f64, p: &[V3]) -> Option<(f64, [f64; 2])> {
        if ratio <= 0.0 || depth <= 0.0 {
            return None;
        }
        let (r, distance) = (norm(x[0]), norm(axis));
        let z = sub(mul(1.0 / r, x[0]), mul(1.0 / distance, axis));
        let angle = dot(z, z) / 2.0;
        let h = cone_width(depth, distance);
        let w = self.gap(c, x, ratio, p) / (ratio * r);
        let w = w.clamp(1e-9, 0.5);
        let lam = 1.0 / ratio;
        let log = (2.0 / h).ln_1p();
        let v = 1.0 / (2.0 * PI * log * (angle + h)) * ray_density(lam, w, w) / (r.powi(3) * ratio);
        Some((v, [(angle / h).ln_1p() / log, ray_coordinate(lam, w, w)]))
    }

    /// Distance in energy of the other threshold of `set` at the landing point of `x` on `T`.
    fn gap(&self, c: &ChannelData, x: &[V3; 2], ratio: f64, p: &[V3]) -> f64 {
        let group = &self.groups[c.group];
        let other = c.set.iter().find(|j| **j != c.T).unwrap();
        let energy: f64 = group.own_lines[*other]
            .iter()
            .map(|&e| {
                let q = axpy(ratio - 1.0, combine(&group.data.A[e], x), p[e]);
                (self.m2[e] + dot(q, q)).sqrt()
            })
            .sum();
        (energy - self.energy).abs()
    }

    /// Plain density of rays aimed at a soft line on the threshold, without the factor of the cut momenta, the coordinates
    /// of the angle, the distance and the size of the other loop, and its momentum. `x` is the displacement of the point
    /// from the start point.
    fn soft_on(&self, channel: &Channel, group: &Group, x: &[V3; 2], p: &[V3]) -> Option<(f64, [f64; 3], V3)> {
        let c = &channel.data;
        let g = &group.data;
        let xs = combine(&g.A[c.s], x);
        let start = sub(p[c.s], xs);
        let d = norm(start);
        if d <= 1e-6 {
            return None;
        }
        let r = norm(xs);
        let e = mul(1.0 / r, xs);
        let (rs, slope) = self.soft_star(channel, p, start, e)?;
        let m = norm(axpy(rs, e, start));
        let lam = r / rs;
        let z = add(e, mul(1.0 / d, start));
        let angle = dot(z, z) / 2.0;
        let (other, s) = if g.k == 1 { (p[c.y], c.S0) } else { (combine(&g.A[c.y], x), lam * c.S0) };
        let (w, w2) = (width(m, rs), width(m, slope * rs));
        let v = 1.0 / (2.0 * PI * soft_angle_log() * (angle + SOFT_ANGLE)) * ray_density(lam, w, w2) / (rs * r * r)
            * spherical(s, norm(other));
        let radial = [
            ((angle + SOFT_ANGLE) / SOFT_ANGLE).ln() / soft_angle_log(),
            ray_coordinate(lam, w, w2),
            norm(other) / (s + norm(other)),
        ];
        Some((v, radial, other))
    }

    /// Distance of the threshold from the start momentum `start` of the soft line along `e`, and the slope there.
    fn soft_star(&self, channel: &Channel, p: &[V3], start: V3, e: V3) -> Option<(f64, f64)> {
        let c = &channel.data;
        let mut terms = [(0.0, 0.0, 0.0); 6];
        let (mut inside, mut far) = (0.0, 0.0_f64);
        let n = c.Tlines.len();
        for (i, &line) in c.Tlines.iter().enumerate() {
            let a = mul(c.ry[i], e);
            // momentum of the line where the soft line is at its start value; the other loop line does not enter
            let b = axpy(c.ry[i], sub(start, p[c.s]), p[line]);
            let bb = dot(b, b);
            terms[i] = (channel.m2[i] + bb, dot(a, b), dot(a, a));
            inside += terms[i].0.sqrt();
            far = far.max(bb.sqrt());
        }
        if inside >= self.energy - 1e-6 {
            return None;
        }
        let x = largest_root(&terms[..n], self.energy, 2.0 * self.energy + far);
        let slope = terms[..n].iter().map(|(c0, ab, aa)| (ab + x * aa) / (c0 + x * (2.0 * ab + x * aa)).sqrt()).sum();
        Some((x, slope))
    }

    /// Point of a channel for coordinates in the unit cube (`dimensions + 3` of them) and the weight of the map
    /// (channel density / density of the map). `None` where the channel gives no point.
    pub fn draw(&self, channel: usize, u: &[f64], work: &mut Work) -> Option<([V3; LOOPS], f64)> {
        work.memory.resize_with(self.groups.len(), Default::default);
        let memory = &mut work.memory;
        let channel = &self.channels[channel];
        let c = &channel.data;
        let mut u = Coordinates(u, 0);
        let mut z = [[0.0; 3]; LOOPS];
        let mut weight = 1.0;
        // displacement of the parent momenta by a ray
        let mut shift: smallvec::SmallVec<[(usize, [V3; 2]); 2]> = smallvec::SmallVec::new();
        if channel.kind == Kind::Basis {
            for z in &mut z {
                let x = u.next();
                *z = mul(BASIS_SCALE * x / (1.0 - x), u.direction());
            }
        } else {
            let cut = &self.cuts[c.cut];
            let na = cut.data.m.len() - 1;
            (z, weight) = self.flat(cut, c, &mut u);
            let line = |z: &[V3; LOOPS], e: usize| combine(&channel.lines[e], z);
            let fixed = |z: &[V3; LOOPS], g: &GroupData| {
                let mut f = [[0.0; 3]; LOOPS];
                for (f, e) in f.iter_mut().zip(&g.fixed) {
                    *f = line(z, *e);
                }
                f
            };
            // one of the start points which contain the threshold, with equal shares
            let choose = |starts: &Starts, x: f64| -> Option<usize> {
                let mine: smallvec::SmallVec<[usize; MOST]> =
                    (0..starts.count).filter(|m| starts.mask[*m] >> c.T & 1 == 1).collect();
                (!starts.uncertain && !mine.is_empty()).then(|| mine[((x * mine.len() as f64) as usize).min(mine.len() - 1)])
            };
            match channel.kind {
                Kind::Basis => unreachable!(),
                Kind::Flat => {
                    for (i, z) in z[na..].iter_mut().enumerate() {
                        let x = radial_draw(c, i, u.next());
                        *z = mul(c.s0 * x / (1.0 - x), u.aimed(c, i));
                    }
                }
                Kind::Cone => {
                    let group = &self.groups[c.group];
                    let g = &group.data;
                    if c.spectator.is_some() {
                        let x = radial_draw(c, 1, u.next());
                        z[LOOPS - 1] = mul(c.S0 * x / (1.0 - x), u.aimed(c, 1));
                    }
                    let f = fixed(&z, g);
                    let f = &f[..g.fixed.len()];
                    let (meeting, depth) = self.meeting_point(group, f, &c.set, &mut memory[c.group])?;
                    if depth <= 0.0 || u.next() >= 1.0 / (1.0 + depth / TOUCH_DEPTH) {
                        return None;
                    }
                    let starts = self.starts(group, f, &mut memory[c.group]);
                    let start = starts.center[choose(&starts, u.next())?][0];
                    let axis = sub(meeting[0], start);
                    let distance = norm(axis);
                    let axis = mul(1.0 / distance, axis);
                    let h = cone_width(depth, distance);
                    let angle = h * (radial_draw(c, 0, u.next()) * (2.0 / h).ln_1p()).exp_m1();
                    let e = around(axis, angle, u.next());
                    let end = |line: usize| {
                        let mut p = combine(&g.A[line], &[add(start, e), [0.0; 3]]);
                        for (s, f) in g.F[line].iter().zip(f) {
                            p = axpy(*s, *f, p);
                        }
                        p
                    };
                    let e2 = [e, [0.0; 3]];
                    let star = self.ratio(group, &group.own_lines[c.T], &e2, end);
                    if star <= 0.0 {
                        return None;
                    }
                    let lines: smallvec::SmallVec<[V3; 32]> = (0..self.s.len()).map(end).collect();
                    let w = (self.gap(c, &e2, star, &lines) / star).clamp(1e-9, 0.5);
                    let lam = ray_draw(radial_draw(c, 2, u.next()), w, w);
                    if lam <= 0.0 {
                        return None;
                    }
                    shift.push((c.group, [sub(axpy(lam * star, e, start), line(&z, g.active[0])), [0.0; 3]]));
                }
                Kind::Ray | Kind::Touch | Kind::Spectator => {
                    let group = &self.groups[c.group];
                    let g = &group.data;
                    let mut m = 0.0;
                    if channel.kind == Kind::Spectator {
                        m = soft_draw(u.next());
                        z[LOOPS - 1] = mul(m, u.aimed(c, 1));
                    } else if c.spectator.is_some() {
                        let x = radial_draw(c, 1, u.next());
                        z[LOOPS - 1] = mul(c.S0 * x / (1.0 - x), u.aimed(c, 1));
                    }
                    let f = fixed(&z, g);
                    let f = &f[..g.fixed.len()];
                    let (center, distance) = match channel.kind {
                        Kind::Ray => {
                            let starts = self.starts(group, f, &mut memory[c.group]);
                            let chosen = choose(&starts, u.next())?;
                            (starts.center[chosen], None)
                        }
                        Kind::Touch => {
                            let (center, depth) = self.meeting_point(group, f, &c.set, &mut memory[c.group])?;
                            if u.next() >= 1.0 / (1.0 + depth.abs() / TOUCH_DEPTH) {
                                return None;
                            }
                            (center, Some(depth.abs() + TOUCH_LOW))
                        }
                        _ => {
                            let (center, depth) = self.meeting_point(group, f, &[c.T], &mut memory[c.group])?;
                            if depth >= -1e-6 {
                                return None;
                            }
                            (center, None)
                        }
                    };
                    let (e, w) = u.ray(g.k, c);
                    weight *= w;
                    let r = if let Some(h) = distance {
                        h * (radial_draw(c, 0, u.next()) * (TOUCH_HIGH / h).ln_1p()).exp_m1()
                    } else {
                        // momenta of the threshold's lines at the end of the unit vector
                        let end = |line: usize| {
                            let mut p = combine(&g.A[line], &[add(center[0], e[0]), add(center[1], e[1])]);
                            for (s, f) in g.F[line].iter().zip(f) {
                                p = axpy(*s, *f, p);
                            }
                            p
                        };
                        let lines = &group.own_lines[c.T];
                        let star = self.ratio(group, lines, &e, end);
                        if star <= 0.0 {
                            return None;
                        }
                        let x = u.next();
                        let lam = if c.near {
                            near_draw(x)
                        } else if channel.kind == Kind::Ray {
                            let x = radial_draw(c, 0, x);
                            x / (1.0 - x)
                        } else {
                            let w = width(m, self.slope(group, lines, &e, star, end));
                            if u.next() < 0.5 { x / (1.0 - x) } else { cauchy_draw(x, w) }
                        };
                        if lam <= 0.0 {
                            return None;
                        }
                        lam * star
                    };
                    // the sub-loop lines are zero in `z`; replace the momenta of the active lines
                    let mut target = [[0.0; 3]; 2];
                    for a in 0..g.k {
                        target[a] = sub(axpy(r, e[a], center[a]), line(&z, g.active[a]));
                    }
                    shift.push((c.group, target));
                }
                Kind::Double => {
                    for (which, (index, t)) in [(1, (c.group2, c.T2)), (0, (c.group, c.T))] {
                        let group = &self.groups[index];
                        let g = &group.data;
                        let f = fixed(&z, g);
                        let f = &f[..g.fixed.len()];
                        let starts = if shift.is_empty() {
                            self.own_starts(group, f, &mut memory[index])
                        } else {
                            self.starts(group, f, &mut memory[index])
                        };
                        let mine: smallvec::SmallVec<[usize; MOST]> =
                            (0..starts.count).filter(|m| starts.mask[*m] >> t & 1 == 1).collect();
                        let x = u.next();
                        if starts.uncertain || mine.is_empty() {
                            return None;
                        }
                        let center = starts.center[mine[((x * mine.len() as f64) as usize).min(mine.len() - 1)]];
                        let e = [u.aimed(c, which), [0.0; 3]];
                        let end = |line: usize| {
                            let mut p = combine(&g.A[line], &[add(center[0], e[0]), add(center[1], e[1])]);
                            for (s, f) in g.F[line].iter().zip(f) {
                                p = axpy(*s, *f, p);
                            }
                            p
                        };
                        let star = self.ratio(group, &group.own_lines[t], &e, end);
                        if star <= 0.0 {
                            return None;
                        }
                        let x = u.next();
                        let lam = if c.near {
                            near_draw(x)
                        } else {
                            let x = radial_draw(c, which, x);
                            x / (1.0 - x)
                        };
                        // The basis consists of the cut lines and the coordinates of the two loops.
                        let target = axpy(star * lam, e[0], center[0]);
                        let slot = c.basis.iter().position(|l| *l == g.active[0])?;
                        z[slot] = target;
                        shift.push((index, [target, [0.0; 3]]));
                    }
                }
                Kind::Landing => {
                    let group = &self.groups[c.group];
                    let g = &group.data;
                    let m = soft_draw(radial_draw(c, 0, u.next()));
                    z[LOOPS - 1] = mul(m, u.aimed(c, 0));
                    let e = u.aimed(c, 1);
                    let mut b = [[0.0; 3]; 6];
                    for (b, line_index) in b.iter_mut().zip(&c.Tlines) {
                        *b = line(&z, *line_index);
                    }
                    let (y0, inside) = self.slice(channel, &b);
                    if !inside {
                        return None;
                    }
                    let mut terms = [(0.0, 0.0, 0.0); 6];
                    let mut far = 0.0_f64;
                    let n = c.ry.len();
                    for i in 0..n {
                        let q = axpy(c.ry[i], y0, b[i]);
                        let qq = dot(q, q);
                        far = far.max(qq.sqrt());
                        terms[i] = (channel.m2[i] + qq, c.ry[i] * dot(q, e), c.ry[i] * c.ry[i]);
                    }
                    let r = largest_root(&terms[..n], self.energy, self.energy + far);
                    z[LOOPS - 2] = axpy(r, e, y0);
                    let f = fixed(&z, g);
                    let starts = self.starts(group, &f[..g.fixed.len()], &mut memory[c.group]);
                    let chosen = choose(&starts, u.next())?;
                    let center = starts.center[chosen];
                    if let Some(smin) = c.smin {
                        let p: Vec<V3> = (0..self.s.len()).map(|e| line(&z, e)).collect();
                        if starts.count != 1 || starts.mask[0] != starts.existing || !self.moved(group, c, &center, &p, smin) {
                            return None;
                        }
                    }
                    let mut v = [[0.0; 3]; 2];
                    for a in 0..g.k {
                        v[a] = sub(line(&z, g.active[a]), center[a]);
                    }
                    let w = width(m, norm(combine(&g.A[c.s], &v)));
                    let w2 = width(m, self.slope(group, &c.Tlines, &v, 1.0, |e| line(&z, e)));
                    let lam = ray_draw(radial_draw(c, 1, u.next()), w, w2);
                    if lam <= 0.0 {
                        return None;
                    }
                    shift.push((c.group, [mul(lam - 1.0, v[0]), mul(lam - 1.0, v[1])]));
                }
                Kind::SoftOn => {
                    let group = &self.groups[c.group];
                    let g = &group.data;
                    if g.k == 1 {
                        let x = radial_draw(c, 2, u.next());
                        z[LOOPS - 1] = mul(c.S0 * x / (1.0 - x), u.aimed(c, 1));
                    }
                    let f = fixed(&z, g);
                    let f = &f[..g.fixed.len()];
                    let starts = self.starts(group, f, &mut memory[c.group]);
                    let chosen = choose(&starts, u.next())?;
                    let center = starts.center[chosen];
                    let at_start = |line: usize| {
                        let mut p = combine(&g.A[line], &center);
                        for (s, f) in g.F[line].iter().zip(f) {
                            p = axpy(*s, *f, p);
                        }
                        p
                    };
                    let (s0, y0) = (at_start(c.s), at_start(c.y));
                    let d = norm(s0);
                    if d <= 1e-6 {
                        return None;
                    }
                    let axis = mul(-1.0 / d, s0);
                    let angle = SOFT_ANGLE * (soft_angle_log() * radial_draw(c, 0, u.next())).exp_m1();
                    let e = around(axis, angle, u.next());
                    let p: Vec<V3> = (0..self.s.len()).map(|e| line(&z, e)).collect();
                    let (rs, slope) = self.soft_star(channel, &p, s0, e)?;
                    let m = norm(axpy(rs, e, s0));
                    let lam = ray_draw(radial_draw(c, 1, u.next()), width(m, rs), width(m, slope * rs));
                    if lam <= 0.0 {
                        return None;
                    }
                    z[LOOPS - 2] = axpy(lam * rs, e, s0);
                    if g.k == 2 {
                        let x = radial_draw(c, 2, u.next());
                        z[LOOPS - 1] = axpy(lam * c.S0 * x / (1.0 - x), u.aimed(c, 1), y0);
                    }
                }
            }
        }
        let mut k: [V3; LOOPS] = std::array::from_fn(|i| combine(&c.BI[i], &z));
        if channel.kind == Kind::Double {
            // already part of `z`
            shift.clear();
        }
        for (group, x) in shift {
            // columns of the parent basis which belong to the active lines
            let g = &self.groups[group];
            for (a, x) in x.iter().enumerate().take(g.data.k) {
                let column = self.active_column(group, a);
                for (k, row) in k.iter_mut().zip(&g.data.BI) {
                    *k = axpy(row[column], *x, *k);
                }
            }
        }
        let rotation = rotation(&u.0[u.0.len() - 3..]);
        let k = k.map(|k| std::array::from_fn(|x| dot(rotation[x], k)));
        k.iter().flatten().all(|x| x.is_finite()).then_some((k, weight))
    }

    /// Column of the group's parent basis that belongs to active coordinate `a`: `A[e][a] = (S BI)[e][column]`.
    fn active_column(&self, group: usize, a: usize) -> usize {
        let g = &self.groups[group].data;
        let line = g.active[a];
        (0..LOOPS)
            .find(|&column| (0..LOOPS).map(|l| self.s[line][l] * g.BI[l][column]).sum::<f64>().abs() > 0.5)
            .expect("active lines belong to the parent basis")
    }

    /// The first line with the same mass and momentum up to a sign: a repeated propagator can appear under either name in
    /// a threshold.
    pub(crate) fn representative(&self, edge: usize) -> usize {
        let Some(e) = self.edges.iter().position(|x| *x == edge) else { return edge };
        let equal = |i: usize, sign: f64| (0..LOOPS).all(|l| (self.s[i][l] - sign * self.s[e][l]).abs() < 1e-9);
        let same = |i: &usize| self.m2[*i] == self.m2[e] && (equal(*i, 1.0) || equal(*i, -1.0));
        self.edges[(0..self.edges.len()).find(same).unwrap_or(e)]
    }

    /// Cut and threshold lines of the solve groups and their coordinates: `(leader, active edges, thresholds)`.
    pub(crate) fn solve_groups(&self) -> impl Iterator<Item = (usize, Vec<usize>, &[(Vec<usize>, Vec<usize>)])> {
        self.groups.iter().enumerate().filter(|(i, g)| g.leader == *i).map(|(i, g)| {
            (i, g.data.active.iter().map(|l| self.edges[*l]).collect(), g.data.thresholds.as_slice())
        })
    }
    pub(crate) fn cut_edges(&self) -> impl Iterator<Item = &[usize]> {
        self.cuts.iter().map(|c| c.data.edges.as_slice())
    }
}

/// Scale-integrated density of four spherical radii with `r ~ s/(s + r)^2`, trapezoid in `log s`.
fn shape_density(r: &[f64; LOOPS]) -> f64 {
    let g = r.iter().map(|x| x.ln()).sum::<f64>() / LOOPS as f64;
    let g = g.exp();
    let x = r.map(|r| r / g);
    let (low, high) = x.iter().fold((f64::INFINITY, 0.0_f64), |(l, h), x| (l.min(*x), h.max(*x)));
    let first = ((-high.ln() - 40.0 / LOOPS as f64) / 0.5).floor() as i32;
    let last = ((-low.ln() + 40.0 / LOOPS as f64) / 0.5).ceil() as i32;
    let step = 0.5_f64.exp();
    let mut s = (first as f64 * 0.5).exp();
    let mut total = 0.0;
    for _ in first..=last {
        let mut term = 1.0;
        for x in &x {
            let y = 1.0 + s * x;
            term *= s / (y * y);
        }
        total += term;
        s *= step;
    }
    0.5 * total / g.powi(LOOPS as i32) / r.iter().map(|r| 4.0 * PI * r * r).product::<f64>()
}

/// Rows of the rotation matrix for three coordinates in the unit cube.
fn rotation(u: &[f64]) -> [V3; 3] {
    let (sa, ca) = (2.0 * PI * u[0]).sin_cos();
    let c = 2.0 * u[1] - 1.0;
    let s = (1.0 - c * c).max(0.0).sqrt();
    let (sb, cb) = (2.0 * PI * u[2]).sin_cos();
    [
        [ca * c * cb - sa * sb, -ca * c * sb - sa * cb, ca * s],
        [sa * c * cb + ca * sb, -sa * c * sb + ca * cb, sa * s],
        [-s * cb, s * sb, c],
    ]
}
