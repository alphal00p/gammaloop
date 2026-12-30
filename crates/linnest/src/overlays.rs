//! Shared visual-alphabet, strip-to-annulus embedding, and declarative cut/seam
//! overlay geometry kernels.
//!
//! Compiled into both native Rust (`linnest::svg`, Python viewers) and
//! `linnest.wasm` (Typst `overlays.typ`) so Typst, SVG, and Python renderers
//! share one exact source of truth for coordinate transforms, cut ordering,
//! pennant/puncture/saltire geometry, and collision obstacle boxes.

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::slice;

/// Shared physics visual-alphabet constants.
pub const DEFAULT_MOMENTUM_OFFSET: f64 = 0.48;
pub const DEFAULT_CUT_GAP: f64 = 0.40;
pub const DEFAULT_DASHED_CUT_GAP: f64 = 0.78;
/// Smallest inspected-pole split gap on dashed or dotted strokes: past their
/// dash pitch, yet visibly narrower than a dashed cut.
pub const DEFAULT_DASHED_POLE_GAP: f64 = 0.34;
pub const DEFAULT_EXTERNAL_STRETCH: f64 = 2.0;
/// Least horizontal distance, in unstretched layout units, between the annulus
/// seam and every vertex and internal edge.
pub const SEAM_CLEARANCE: f64 = 0.5;
/// Extra label-gap search tiers `(extra_gap, bias)` matching `physics-edge-style.typ`.
pub const DEFAULT_GAP_TIERS: &[(f64, f64)] = &[(0.30, 0.10), (0.62, 0.35)];

pub const COLOR_CUT: &str = "#dc2626";
pub const COLOR_SEAM: &str = "#2563eb";
pub const COLOR_INK: &str = "#3d2645";
pub const COLOR_ACCENT: &str = "#6f4d85";
pub const COLOR_COUNTERTERM: &str = "#e4504f";

/// Resolve the effective cut `split_gap` for an edge, automatically widening
/// dashed/dotted strokes so the cut break reads clearly wider than the dash pitch.
#[must_use]
pub fn effective_cut_gap(gap: f64, is_dashed: bool, dashed_gap: Option<f64>) -> f64 {
    if gap <= 0.0 || !is_dashed {
        return gap.max(0.0);
    }
    match dashed_gap {
        Some(explicit) if explicit >= 0.0 => explicit,
        _ => gap.max(DEFAULT_DASHED_CUT_GAP),
    }
}

/// Resolve the effective split gap of an inspected (uncut) pole: dashed and
/// dotted strokes widen it past their dash pitch, but only to
/// [`DEFAULT_DASHED_POLE_GAP`], so it stays narrower than a dashed cut.
///
/// ```
/// use linnest::overlays::{effective_cut_gap, effective_pole_gap};
/// assert_eq!(effective_pole_gap(0.24, false), 0.24);
/// assert_eq!(effective_pole_gap(0.24, true), 0.34);
/// assert!(effective_pole_gap(0.24, true) < effective_cut_gap(0.58, true, None));
/// ```
#[must_use]
pub fn effective_pole_gap(gap: f64, is_dashed: bool) -> f64 {
    if gap <= 0.0 || !is_dashed {
        return gap.max(0.0);
    }
    gap.max(DEFAULT_DASHED_POLE_GAP)
}

/// Axis-aligned obstacle box in drawing coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ObstacleBox {
    pub left: f64,
    pub right: f64,
    pub bottom: f64,
    pub top: f64,
}

impl ObstacleBox {
    #[must_use]
    pub fn around(center: [f64; 2], half_extent: f64) -> Self {
        let r = half_extent.abs();
        Self {
            left: center[0] - r,
            right: center[0] + r,
            bottom: center[1] - r,
            top: center[1] + r,
        }
    }
}

/// Strip bounding box in layout coordinates.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct StripBounds {
    pub left: f64,
    pub right: f64,
    pub bottom: f64,
    pub top: f64,
}

/// Radial scaling law for strip-to-annulus embeddings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum RadialScale {
    #[default]
    Linear,
    Area,
    Conformal,
}

/// Strip-to-annulus embedding parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case", default)]
pub struct AnnulusOptions {
    pub r_in: f64,
    pub r_out: f64,
    /// Seam ray angle in degrees (`None` => `-90` when `canonical`, else `90`).
    pub seam_angle_deg: Option<f64>,
    /// `"bottom"`, `"top"`, or `"auto"` (`None` => `"auto"` when `canonical`, else `"bottom"`).
    pub root: Option<String>,
    pub canonical: bool,
    /// Angular sweep direction (`-1` CW matching `⊗`, `+1` CCW matching `⊙`).
    pub direction: Option<i8>,
    pub conformal: bool,
    pub radial_scale: Option<RadialScale>,
    pub radial_warp: f64,
    pub external_stretch: f64,
    /// `"horizontal"` (C1 gluing across the seam) or `"straight"`.
    pub dangling_tangent: String,
    pub samples: usize,
    pub puncture_radius_pt: f64,
}

impl Default for AnnulusOptions {
    fn default() -> Self {
        Self {
            r_in: 1.0,
            r_out: 2.6,
            seam_angle_deg: None,
            root: None,
            canonical: false,
            direction: None,
            conformal: false,
            radial_scale: None,
            radial_warp: 1.0,
            external_stretch: DEFAULT_EXTERNAL_STRETCH,
            dangling_tangent: "horizontal".to_owned(),
            samples: 18,
            puncture_radius_pt: 3.6,
        }
    }
}

impl AnnulusOptions {
    /// Canonical conformal annulus preset for cross-section diagrams:
    /// bottom blue initial-state cut (`-90deg`), inward `⊗` puncture (CW),
    /// automatic vertical orientation, and `external_stretch: 2.0`.
    #[must_use]
    pub fn canonical_conformal(r_in: f64, r_out: f64) -> Self {
        Self {
            r_in,
            r_out,
            canonical: true,
            radial_scale: Some(RadialScale::Conformal),
            external_stretch: DEFAULT_EXTERNAL_STRETCH,
            ..Self::default()
        }
    }
}

/// Resolved strip-to-annulus coordinate transform.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub struct AnnulusTransform {
    pub bounds: StripBounds,
    pub x_left: f64,
    pub x_core_left: f64,
    pub x_core_right: f64,
    pub external_stretch: f64,
    pub r_in: f64,
    pub r_out: f64,
    pub seam_angle_deg: f64,
    pub root: String,
    pub direction: i8,
    pub radial_scale: RadialScale,
    pub radial_warp: f64,
}

impl AnnulusTransform {
    /// Resolve strip bounds, orientation, and radial law from node/edge/boundary positions.
    ///
    /// This is [`Self::resolve_with_internal_edges`] without any samples of
    /// the routes between internal nodes.
    #[must_use]
    pub fn resolve(
        all_points: &[[f64; 2]],
        internal_nodes: &[[f64; 2]],
        left_seam_xs: &[f64],
        right_seam_xs: &[f64],
        seam_ys: &[f64],
        options: &AnnulusOptions,
    ) -> Self {
        Self::resolve_with_internal_edges(
            all_points,
            internal_nodes,
            &[],
            left_seam_xs,
            right_seam_xs,
            seam_ys,
            options,
        )
    }

    /// Resolve strip bounds, orientation, and radial law from node/edge/boundary
    /// positions and samples of the routes between internal nodes.
    ///
    /// `internal_edge_points` sample the routes of the edges between internal
    /// nodes. The unstretched core covers them as well as the nodes, so that
    /// `external_stretch` widens only what lies outside every internal edge.
    ///
    /// A seam stays where its tips put it as long as it lies at least
    /// [`SEAM_CLEARANCE`] beyond every vertex and internal edge on its side,
    /// and otherwise moves out to that clearance, continuously in where the
    /// tips, vertices and edges lie. Seams at or inside the outermost vertex,
    /// as layered layouts place them, thus move out too, and no vertex or
    /// internal edge lies on or wraps across the seam ray. The seam tips may
    /// then end inside the seam, and embeddings carry them onto
    /// [`Self::seam_xs`].
    ///
    /// ```
    /// use linnest::overlays::{AnnulusOptions, AnnulusTransform, SEAM_CLEARANCE};
    ///
    /// let options = AnnulusOptions::canonical_conformal(2.0, 6.0);
    /// let strip = [[-3.0, 2.0], [-1.0, 0.0], [1.0, 0.0], [3.0, 2.0]];
    /// let core = [[-1.0, 0.0], [1.0, 0.0]];
    /// // An internal edge bulging out past the left seam pushes it out.
    /// let tr = AnnulusTransform::resolve_with_internal_edges(
    ///     &strip,
    ///     &core,
    ///     &[[-3.4, 0.5]],
    ///     &[-3.0],
    ///     &[3.0],
    ///     &[2.0, 2.0],
    ///     &options,
    /// );
    /// assert_eq!(tr.x_core_left, -3.4);
    /// assert_eq!(tr.seam_xs(), [-3.4 - SEAM_CLEARANCE, 3.0]);
    /// ```
    #[must_use]
    pub fn resolve_with_internal_edges(
        all_points: &[[f64; 2]],
        internal_nodes: &[[f64; 2]],
        internal_edge_points: &[[f64; 2]],
        left_seam_xs: &[f64],
        right_seam_xs: &[f64],
        seam_ys: &[f64],
        options: &AnnulusOptions,
    ) -> Self {
        let mut x_left = left_seam_xs
            .iter()
            .copied()
            .reduce(f64::min)
            .or_else(|| all_points.iter().map(|p| p[0]).reduce(f64::min))
            .unwrap_or(-1.0);
        let mut x_right = right_seam_xs
            .iter()
            .copied()
            .reduce(f64::max)
            .or_else(|| all_points.iter().map(|p| p[0]).reduce(f64::max))
            .unwrap_or(1.0);
        let ys = || all_points.iter().chain(internal_edge_points).map(|p| p[1]);
        let mut y_bot = ys().reduce(f64::min).unwrap_or(-1.0);
        let mut y_top = ys().reduce(f64::max).unwrap_or(1.0);
        if (y_top - y_bot).abs() < 1e-6 {
            y_bot -= 1.0;
            y_top += 1.0;
        }

        let effective_root =
            options
                .root
                .as_deref()
                .unwrap_or(if options.canonical { "auto" } else { "bottom" });
        let root = if effective_root == "auto" {
            if !seam_ys.is_empty() && !internal_nodes.is_empty() {
                let seam_mean_y = seam_ys.iter().sum::<f64>() / seam_ys.len() as f64;
                let core_mean_y =
                    internal_nodes.iter().map(|p| p[1]).sum::<f64>() / internal_nodes.len() as f64;
                if seam_mean_y > core_mean_y {
                    "top".to_owned()
                } else {
                    "bottom".to_owned()
                }
            } else {
                "bottom".to_owned()
            }
        } else {
            effective_root.to_owned()
        };

        let seam_angle_deg =
            options
                .seam_angle_deg
                .unwrap_or(if options.canonical { -90.0 } else { 90.0 });
        let direction = match options.direction {
            Some(d) if d >= 0 => 1,
            Some(_) => -1,
            None => {
                if options.canonical {
                    -1
                } else if root == "top" {
                    1
                } else {
                    -1
                }
            }
        };
        let radial_scale = options.radial_scale.unwrap_or(if options.conformal {
            RadialScale::Conformal
        } else {
            RadialScale::Linear
        });

        let node_xs = || internal_nodes.iter().map(|p| p[0]);
        let edge_xs = || internal_edge_points.iter().map(|p| p[0]);
        let (node_left, node_right) = (node_xs().reduce(f64::min), node_xs().reduce(f64::max));
        let (edge_left, edge_right) = (edge_xs().reduce(f64::min), edge_xs().reduce(f64::max));
        // Outward coordinates grow away from the core, to the left on the left.
        x_left = -clear_seam(-x_left, node_left.map(|x| -x), edge_left.map(|x| -x));
        x_right = clear_seam(x_right, node_right, edge_right);
        // Clearing the core already separates the ends of any strip with a
        // vertex or internal edge; only an empty core can leave them together.
        if (x_right - x_left).abs() < 1e-6 {
            x_left -= 1.0;
            x_right += 1.0;
        }
        let x_core_left = (node_left.into_iter().chain(edge_left))
            .reduce(f64::min)
            .unwrap_or(x_left);
        let x_core_right = (node_right.into_iter().chain(edge_right))
            .reduce(f64::max)
            .unwrap_or(x_right);
        let external_stretch = options.external_stretch;

        let stretch = |x: f64| -> f64 {
            if (external_stretch - 1.0).abs() <= 1e-12 {
                x
            } else if x < x_core_left {
                x_core_left - external_stretch * (x_core_left - x)
            } else if x > x_core_right {
                x_core_right + external_stretch * (x - x_core_right)
            } else {
                x
            }
        };

        let bounds = StripBounds {
            left: stretch(x_left),
            right: stretch(x_right),
            bottom: y_bot,
            top: y_top,
        };

        Self {
            bounds,
            x_left,
            x_core_left,
            x_core_right,
            external_stretch,
            r_in: options.r_in,
            r_out: options.r_out,
            seam_angle_deg,
            root,
            direction,
            radial_scale,
            radial_warp: options.radial_warp,
        }
    }

    #[must_use]
    pub fn stretch_x(&self, x: f64) -> f64 {
        if (self.external_stretch - 1.0).abs() <= 1e-12 {
            x
        } else if x < self.x_core_left {
            self.x_core_left - self.external_stretch * (self.x_core_left - x)
        } else if x > self.x_core_right {
            self.x_core_right + self.external_stretch * (x - self.x_core_right)
        } else {
            x
        }
    }

    /// Invert [`Self::stretch_x`].
    #[must_use]
    pub fn unstretch_x(&self, x: f64) -> f64 {
        if (self.external_stretch - 1.0).abs() <= 1e-12 {
            x
        } else if x < self.x_core_left {
            self.x_core_left - (self.x_core_left - x) / self.external_stretch
        } else if x > self.x_core_right {
            self.x_core_right + (x - self.x_core_right) / self.external_stretch
        } else {
            x
        }
    }

    /// The unstretched left and right strip ends that meet on the seam ray.
    ///
    /// Stretching these ends again restores the bounds.
    ///
    /// ```
    /// use linnest::overlays::{AnnulusOptions, AnnulusTransform};
    ///
    /// let options = AnnulusOptions::canonical_conformal(2.0, 6.0);
    /// let tr = AnnulusTransform::resolve(
    ///     &[[-3.0, 2.0], [-1.0, 0.0], [1.0, 0.0], [3.0, 2.0]],
    ///     &[[-1.0, 0.0], [1.0, 0.0]],
    ///     &[-3.0],
    ///     &[3.0],
    ///     &[2.0, 2.0],
    ///     &options,
    /// );
    /// let [left, right] = tr.seam_xs();
    /// assert_eq!([left, right], [-3.0, 3.0]);
    /// assert_eq!([tr.stretch_x(left), tr.stretch_x(right)], [tr.bounds.left, tr.bounds.right]);
    /// ```
    #[must_use]
    pub fn seam_xs(&self) -> [f64; 2] {
        [self.x_left, self.unstretch_x(self.bounds.right)]
    }

    #[must_use]
    pub fn radius(&self, v_raw: f64) -> f64 {
        let v = if v_raw <= 0.0 {
            v_raw
        } else if v_raw >= 1.0 {
            1.0 + self.radial_warp * (v_raw - 1.0)
        } else {
            v_raw.powf(self.radial_warp)
        };
        match self.radial_scale {
            RadialScale::Conformal if self.r_in > 0.0 && self.r_out > 0.0 => {
                self.r_in * (self.r_out / self.r_in).powf(v)
            }
            RadialScale::Area => {
                let r2 =
                    self.r_in * self.r_in + v * (self.r_out * self.r_out - self.r_in * self.r_in);
                if r2 <= 0.0 {
                    0.0
                } else {
                    r2.sqrt()
                }
            }
            _ => self.r_in + v * (self.r_out - self.r_in),
        }
    }

    #[must_use]
    pub fn map_point(&self, point: [f64; 2]) -> [f64; 2] {
        let sx = self.stretch_x(point[0]);
        let x_span = (self.bounds.right - self.bounds.left).max(1e-6);
        let y_span = (self.bounds.top - self.bounds.bottom).max(1e-6);
        let u = (sx - self.bounds.left) / x_span;
        let v_raw = if self.root == "top" {
            (self.bounds.top - point[1]) / y_span
        } else {
            (point[1] - self.bounds.bottom) / y_span
        };
        let th = (self.seam_angle_deg + f64::from(self.direction) * u * 360.0) * PI / 180.0;
        let r = self.radius(v_raw);
        [r * th.cos(), r * th.sin()]
    }

    /// Right-hand-rule puncture orientation matching `direction` (`-1` => `"in"` / `⊗`).
    #[must_use]
    pub fn puncture_orientation(&self) -> &'static str {
        if self.direction < 0 {
            "in"
        } else {
            "out"
        }
    }

    /// Flag normal side matching `direction` (`-1` => `1`, `+1` => `-1`).
    #[must_use]
    pub fn flag_side(&self) -> i8 {
        if self.direction < 0 {
            1
        } else {
            -1
        }
    }
}

/// Where a seam at `seam` lies once it keeps clear of the core, in outward
/// coordinates, which grow away from the core on the seam's side.
///
/// `node` is the outermost vertex and `edge` the outermost sample of an
/// internal edge on that side. The seam keeps at least [`SEAM_CLEARANCE`]
/// beyond both, and moves continuously with all three, also as it crosses
/// the vertex: a single clearance holds on either side of it.
fn clear_seam(seam: f64, node: Option<f64>, edge: Option<f64>) -> f64 {
    (node.into_iter().chain(edge))
        .reduce(f64::max)
        .map_or(seam, |core| seam.max(core + SEAM_CLEARANCE))
}

/// Sample `n` interior points along a dangling strip leg (either horizontal-tangent
/// cubic Bézier for C1 seam gluing, or straight chord).
#[must_use]
pub fn sample_dangling_strip_interior(
    start: [f64; 2],
    end: [f64; 2],
    dangling_at_start: bool,
    horizontal_tangent: bool,
    n: usize,
) -> Vec<[f64; 2]> {
    if n == 0 {
        return Vec::new();
    }
    let dx = end[0] - start[0];
    let dy = end[1] - start[1];
    let dist = dx.hypot(dy);
    if !horizontal_tangent || dist < 1e-6 {
        return (1..=n)
            .map(|k| {
                let t = k as f64 / (n + 1) as f64;
                [start[0] + t * dx, start[1] + t * dy]
            })
            .collect();
    }
    let h = dist / 3.0;
    let sign = if dx < 0.0 { -1.0 } else { 1.0 };
    let c1 = if dangling_at_start {
        [start[0] + sign * h, start[1]]
    } else {
        [start[0] + dx / 3.0, start[1] + dy / 3.0]
    };
    let c2 = if dangling_at_start {
        [end[0] - dx / 3.0, end[1] - dy / 3.0]
    } else {
        [end[0] - sign * h, end[1]]
    };
    (1..=n)
        .map(|k| {
            let t = k as f64 / (n + 1) as f64;
            let u = 1.0 - t;
            let b0 = u * u * u;
            let b1 = 3.0 * u * u * t;
            let b2 = 3.0 * u * t * t;
            let b3 = t * t * t;
            [
                b0 * start[0] + b1 * c1[0] + b2 * c2[0] + b3 * end[0],
                b0 * start[1] + b1 * c1[1] + b2 * c2[1] + b3 * end[1],
            ]
        })
        .collect()
}

/// Order crossed edges monotonically starting from `root` (`"bottom"` => min y, `"top"` => max y)
/// via nearest-neighbor chaining.
#[must_use]
pub fn order_cut_edges(points: &[(usize, [f64; 2])], root: &str) -> Vec<(usize, [f64; 2])> {
    if points.len() <= 1 {
        return points.to_vec();
    }
    let mut remaining = points.to_vec();
    let mut best_idx = 0;
    for (i, &(_, p)) in remaining.iter().enumerate().skip(1) {
        let cur = remaining[best_idx].1[1];
        if (root == "top" && p[1] > cur) || (root != "top" && p[1] < cur) {
            best_idx = i;
        }
    }
    let mut ordered = vec![remaining.remove(best_idx)];
    while !remaining.is_empty() {
        let prev = ordered.last().unwrap().1;
        let mut nearest = 0;
        let mut best_d2 = f64::INFINITY;
        for (i, &(_, p)) in remaining.iter().enumerate() {
            let d2 = (p[0] - prev[0]).powi(2) + (p[1] - prev[1]).powi(2);
            if d2 < best_d2 {
                best_d2 = d2;
                nearest = i;
            }
        }
        ordered.push(remaining.remove(nearest));
    }
    ordered
}

/// Resolved cut curve geometry (shared between flat-strip `cut_through` and `annulus_cut`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub struct CutCurveGeometry {
    /// Control points to thread a Hobby spline through.
    pub curve_points: Vec<[f64; 2]>,
    pub puncture_pos: Option<[f64; 2]>,
    pub flag_tip: [f64; 2],
    pub flag_dir: [f64; 2],
    pub flag_side: i8,
    pub orientation: String,
    pub obstacle_boxes: Vec<ObstacleBox>,
}

fn unit_dir(dx: f64, dy: f64, fallback: [f64; 2]) -> [f64; 2] {
    let n = dx.hypot(dy);
    if n > 1e-9 {
        [dx / n, dy / n]
    } else {
        fallback
    }
}

fn extend_point(a: [f64; 2], b: [f64; 2], dist: f64) -> [f64; 2] {
    let d = unit_dir(a[0] - b[0], a[1] - b[1], [0.0, 1.0]);
    [a[0] + dist * d[0], a[1] + dist * d[1]]
}

/// Compute flat-strip declarative `cut_through` geometry & obstacle boxes.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn cut_through_geometry(
    edge_points: &[(usize, [f64; 2])],
    single_edge_tangent: Option<[f64; 2]>,
    root: &str,
    order_auto: bool,
    reverse: bool,
    overhang: f64,
    side: Option<i8>,
    show_puncture: bool,
    puncture_radius_units: f64,
    flag: bool,
    flag_scale: f64,
) -> Option<CutCurveGeometry> {
    if edge_points.is_empty() {
        return None;
    }
    let mut resolved = if order_auto {
        order_cut_edges(edge_points, root)
    } else {
        edge_points.to_vec()
    };
    if reverse {
        resolved.reverse();
    }
    let resolved_side = side.unwrap_or(if root == "top" { -1 } else { 1 });
    let orientation = if resolved_side >= 0 { "in" } else { "out" }.to_owned();
    let pts: Vec<[f64; 2]> = resolved.iter().map(|&(_, p)| p).collect();

    let curve_points = if pts.len() == 1 {
        let p = pts[0];
        let mut dir = match single_edge_tangent {
            Some([vx, vy]) if vx.hypot(vy) > 1e-6 => {
                let n = vx.hypot(vy);
                [-vy / n, vx / n]
            }
            _ => [0.0, 1.0],
        };
        if (root == "top" && dir[1] > 0.0) || (root != "top" && dir[1] < 0.0) {
            dir = [-dir[0], -dir[1]];
        }
        vec![
            [p[0] - overhang * dir[0], p[1] - overhang * dir[1]],
            p,
            [p[0] + overhang * dir[0], p[1] + overhang * dir[1]],
        ]
    } else {
        let p_start = extend_point(pts[0], pts[1], overhang);
        let p_end = extend_point(*pts.last().unwrap(), pts[pts.len() - 2], overhang);
        let mut full = Vec::with_capacity(pts.len() + 2);
        full.push(p_start);
        full.extend_from_slice(&pts);
        full.push(p_end);
        full
    };

    let p_start = curve_points[0];
    let p_end = *curve_points.last().unwrap();
    let p_prev = curve_points[curve_points.len() - 2];
    let flag_dir = unit_dir(p_end[0] - p_prev[0], p_end[1] - p_prev[1], [0.0, 1.0]);

    let mut obstacle_boxes = Vec::new();
    if show_puncture {
        obstacle_boxes.push(ObstacleBox::around(
            p_start,
            (puncture_radius_units + 0.35).max(0.65),
        ));
    }
    if flag {
        obstacle_boxes.push(ObstacleBox::around(p_end, 0.45 * flag_scale));
    }

    Some(CutCurveGeometry {
        curve_points,
        puncture_pos: show_puncture.then_some(p_start),
        flag_tip: p_end,
        flag_dir,
        flag_side: resolved_side,
        orientation,
        obstacle_boxes,
    })
}

/// Compute annulus final-state cut geometry radiating from `(0, 0)` through `ring_points`
/// and exiting outside `r_out`.
#[must_use]
pub fn annulus_cut_geometry(
    ring_points: &[[f64; 2]],
    r_out: f64,
    overhang: f64,
    direction: i8,
    side: Option<i8>,
    flag: bool,
    flag_scale: f64,
) -> Option<CutCurveGeometry> {
    if ring_points.is_empty() {
        return None;
    }
    let last = *ring_points.last().unwrap();
    let last_r = last[0].hypot(last[1]);
    let rad_dir = if last_r > 1e-6 {
        [last[0] / last_r, last[1] / last_r]
    } else {
        [0.0, 1.0]
    };
    let exit_dir = if ring_points.len() >= 2 {
        let prev = ring_points[ring_points.len() - 2];
        let cx = last[0] - prev[0];
        let cy = last[1] - prev[1];
        let cn = cx.hypot(cy);
        if cn > 1e-6 && (cx * rad_dir[0] + cy * rad_dir[1]) > 0.25 * cn {
            [cx / cn, cy / cn]
        } else {
            rad_dir
        }
    } else {
        rad_dir
    };
    let target_r = (last_r + overhang).max(r_out + overhang);
    let ext_dist = overhang.max(target_r - last_r);
    let p_tip = [
        last[0] + ext_dist * exit_dir[0],
        last[1] + ext_dist * exit_dir[1],
    ];
    let mut curve_points = Vec::with_capacity(ring_points.len() + 2);
    curve_points.push([0.0, 0.0]);
    curve_points.extend_from_slice(ring_points);
    curve_points.push(p_tip);

    let resolved_side = side.unwrap_or(if direction < 0 { 1 } else { -1 });
    let orientation = if resolved_side >= 0 { "in" } else { "out" }.to_owned();
    let mut obstacle_boxes = Vec::new();
    if flag {
        obstacle_boxes.push(ObstacleBox::around(p_tip, 0.45 * flag_scale));
    }

    Some(CutCurveGeometry {
        curve_points,
        puncture_pos: None,
        flag_tip: p_tip,
        flag_dir: exit_dir,
        flag_side: resolved_side,
        orientation,
        obstacle_boxes,
    })
}

/// One vertical initial-state seam ray in a flat-strip cross-section diagram.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub struct SeamRayGeometry {
    pub start: [f64; 2],
    pub end: [f64; 2],
    pub flag_tip: [f64; 2],
    pub flag_dir: [f64; 2],
    pub flag_side: i8,
}

/// Compute flat-strip vertical initial-state seam lines from left/right endpoint x positions.
#[must_use]
pub fn seam_cut_rays(
    seam_xs: &[f64],
    bounds: StripBounds,
    pad_y: f64,
    root: &str,
    flag_side: Option<i8>,
) -> Vec<SeamRayGeometry> {
    let mut unique_xs: Vec<f64> = Vec::new();
    for &x in seam_xs {
        if !unique_xs.iter().any(|&ux| (ux - x).abs() < 1e-3) {
            unique_xs.push(x);
        }
    }
    let y_bot = bounds.bottom - pad_y;
    let y_top = bounds.top + pad_y;
    let resolved_side = flag_side.unwrap_or(if root == "top" { -1 } else { 1 });
    unique_xs
        .into_iter()
        .map(|x| {
            let (flag_tip, flag_dir) = if root == "top" {
                ([x, y_bot], [0.0, -1.0])
            } else {
                ([x, y_top], [0.0, 1.0])
            };
            SeamRayGeometry {
                start: [x, y_bot],
                end: [x, y_top],
                flag_tip,
                flag_dir,
                flag_side: resolved_side,
            }
        })
        .collect()
}

/// The side of [`cut_flag_polygon`] (`1` right-hand, `-1` left-hand) that a
/// flag at `tip`, travelling along `dir`, flies toward to point at `target`.
///
/// ```
/// use linnest::overlays::flag_side_toward;
/// // An upward cut flies right toward a point on its right, else left.
/// assert_eq!(flag_side_toward([0.0, 1.0], [0.0, 1.0], [2.0, 0.0]), 1);
/// assert_eq!(flag_side_toward([0.0, 1.0], [0.0, 1.0], [-2.0, 0.0]), -1);
/// ```
#[must_use]
pub fn flag_side_toward(tip: [f64; 2], dir: [f64; 2], target: [f64; 2]) -> i8 {
    let [ux, uy] = unit_dir(dir[0], dir[1], [0.0, 1.0]);
    let right = (target[0] - tip[0]) * uy - (target[1] - tip[1]) * ux;
    if right >= 0.0 {
        1
    } else {
        -1
    }
}

/// Three vertices of a right-triangle crossing pennant flag in drawing units.
#[must_use]
pub fn cut_flag_polygon(
    tip: [f64; 2],
    dir: [f64; 2],
    side: i8,
    hoist_units: f64,
    fly_units: f64,
    scale: f64,
) -> [[f64; 2]; 3] {
    let [ux, uy] = unit_dir(dir[0], dir[1], [0.0, 1.0]);
    let s = if side >= 0 { 1.0 } else { -1.0 };
    // Right-hand normal (uy, -ux) for side >= 0.
    let nx = s * uy;
    let ny = -s * ux;
    let h = hoist_units * scale;
    let f = fly_units * scale;
    let base = [tip[0] - h * ux, tip[1] - h * uy];
    let fly = [
        tip[0] - 0.5 * h * ux + f * nx,
        tip[1] - 0.5 * h * uy + f * ny,
    ];
    [tip, base, fly]
}

/// 12-vertex Bold Saltire polygon for UV counterterm insertions, centered at `center`.
#[must_use]
pub fn counterterm_saltire_polygon(center: [f64; 2], radius_units: f64) -> Vec<[f64; 2]> {
    let r = radius_units;
    let arm = r * 0.28;
    let c = std::f64::consts::FRAC_1_SQRT_2;
    let pts = [
        (r - arm, r),
        (r, r - arm),
        (arm, 0.0),
        (r, -(r - arm)),
        (r - arm, -r),
        (0.0, -arm),
        (-(r - arm), -r),
        (-r, -(r - arm)),
        (-arm, 0.0),
        (-r, r - arm),
        (-(r - arm), r),
        (0.0, arm),
    ];
    let _ = c;
    pts.into_iter()
        .map(|(dx, dy)| [center[0] + dx, center[1] + dy])
        .collect()
}

// --- Vector hulls and region contours ---

/// Coordinate difference below which two hull points coincide.
const HULL_DEDUP: f64 = 1e-9;
/// Turns with a cross product at most this large are dropped as collinear.
const HULL_COLLINEAR: f64 = 1e-12;
/// Angular subdivisions per rounded-hull corner used by [`region_contour`].
pub const REGION_CONTOUR_STEPS: usize = 12;
/// Minimum clearance between an excluded point and a region contour, as a
/// fraction of the region radius.
pub const REGION_CLEARANCE: f64 = 0.15;
/// Where a [`region_contour`] cut leaves the bisector between the members and
/// an excluded point, towards the members, as a fraction of their distance.
pub const REGION_CUT_MARGIN: f64 = 0.1;
/// Marching-squares grid resolution bounds, in cells along the longer axis.
const REGION_GRID_CELLS: (usize, usize) = (24, 120);
/// Hard cap on grid cells per axis when thin capsules need a finer grid.
const REGION_GRID_MAX: usize = 400;

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn segment_distance(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let length2 = dx * dx + dy * dy;
    if length2 <= f64::EPSILON {
        return distance(p, a);
    }
    let t = (((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / length2).clamp(0.0, 1.0);
    distance(p, [a[0] + t * dx, a[1] + t * dy])
}

/// Convex hull of `points` by Andrew's monotone chain.
///
/// Returns the hull counter-clockwise, starting at the lowest-leftmost point.
/// Points within `1e-9` of each other coincide, interior and collinear points
/// are dropped, and non-finite points are ignored. Fewer than three distinct
/// points (or collinear ones) yield their one or two extreme points.
///
/// ```
/// use linnest::overlays::convex_hull;
/// let square = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [1.0, 1.0], [1.0, 0.0]];
/// assert_eq!(convex_hull(&square), vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]);
/// ```
#[must_use]
pub fn convex_hull(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let mut sorted: Vec<[f64; 2]> = points
        .iter()
        .copied()
        .filter(|p| p[0].is_finite() && p[1].is_finite())
        .collect();
    sorted.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let mut unique: Vec<[f64; 2]> = Vec::with_capacity(sorted.len());
    for p in sorted {
        let distinct = unique
            .last()
            .is_none_or(|q| (p[0] - q[0]).abs() > HULL_DEDUP || (p[1] - q[1]).abs() > HULL_DEDUP);
        if distinct {
            unique.push(p);
        }
    }
    if unique.len() <= 2 {
        return unique;
    }
    let chain = |points: &mut dyn Iterator<Item = [f64; 2]>| {
        let mut chain: Vec<[f64; 2]> = Vec::new();
        for p in points {
            while chain.len() >= 2
                && cross(chain[chain.len() - 2], chain[chain.len() - 1], p) <= HULL_COLLINEAR
            {
                chain.pop();
            }
            chain.push(p);
        }
        chain.pop();
        chain
    };
    let mut hull = chain(&mut unique.iter().copied());
    hull.extend(chain(&mut unique.iter().rev().copied()));
    hull
}

/// Minkowski sum of the convex hull of `points` with a disc of `radius`.
///
/// Matches Typst's `overlays.rounded-hull`: one distinct point gives a circle
/// of `max(12, 4 * steps)` vertices; otherwise each hull vertex contributes
/// `steps + 1` points on its rounded corner (two points form a stadium). The
/// boundary is counter-clockwise and its first point is not repeated.
///
/// ```
/// use linnest::overlays::rounded_hull;
/// let triangle = rounded_hull(&[[0.0, 0.0], [4.0, 0.0], [2.0, 3.0]], 0.5, 4);
/// assert_eq!(triangle.len(), 3 * 5);
/// assert_eq!(rounded_hull(&[[1.0, 2.0], [1.0, 2.0]], 0.5, 4).len(), 16);
/// assert!(rounded_hull(&[], 0.5, 4).is_empty());
/// ```
#[must_use]
pub fn rounded_hull(points: &[[f64; 2]], radius: f64, steps: usize) -> Vec<[f64; 2]> {
    let hull = convex_hull(points);
    let steps = steps.max(1);
    let polar = |center: [f64; 2], angle: f64| {
        [
            center[0] + radius * angle.cos(),
            center[1] + radius * angle.sin(),
        ]
    };
    match hull.as_slice() {
        [] => Vec::new(),
        &[center] => {
            let count = (4 * steps).max(12);
            (0..count)
                .map(|i| polar(center, i as f64 * 2.0 * PI / count as f64))
                .collect()
        }
        _ => {
            let n = hull.len();
            // Outward normal angle of the hull side `a -> b`.
            let normal = |a: [f64; 2], b: [f64; 2]| (-(b[0] - a[0])).atan2(b[1] - a[1]);
            let mut out = Vec::with_capacity(n * (steps + 1));
            for i in 0..n {
                let (previous, p, next) = (hull[(i + n - 1) % n], hull[i], hull[(i + 1) % n]);
                let start = normal(previous, p);
                let mut sweep = normal(p, next) - start;
                if sweep < 0.0 {
                    sweep += 2.0 * PI;
                }
                if n == 2 {
                    sweep = PI;
                }
                out.extend((0..=steps).map(|s| polar(p, start + sweep * s as f64 / steps as f64)));
            }
            out
        }
    }
}

/// Distance from `p` to a convex polygon (zero inside), as [`convex_hull`] returns it.
fn hull_distance(hull: &[[f64; 2]], p: [f64; 2]) -> f64 {
    match hull {
        [] => f64::INFINITY,
        &[a] => distance(p, a),
        &[a, b] => segment_distance(p, a, b),
        _ => {
            let n = hull.len();
            let sides = (0..n).map(|i| (hull[i], hull[(i + 1) % n]));
            if sides.clone().all(|(a, b)| cross(a, b, p) >= 0.0) {
                return 0.0;
            }
            sides
                .map(|(a, b)| segment_distance(p, a, b))
                .fold(f64::INFINITY, f64::min)
        }
    }
}

/// Member geometry of a region: vertices and internal polyline segments, each
/// with the half-size painted around it (zero for carriers).
struct RegionGeometry {
    segments: Vec<([[f64; 2]; 2], f64)>,
}

impl RegionGeometry {
    fn new(points: &[[f64; 2]], extents: &[f64], polylines: &[Vec<[f64; 2]>]) -> Self {
        let mut segments: Vec<([[f64; 2]; 2], f64)> = points
            .iter()
            .enumerate()
            .map(|(index, &p)| {
                let extent = extents.get(index).copied().unwrap_or(0.0);
                (
                    [p, p],
                    if extent.is_finite() {
                        extent.max(0.0)
                    } else {
                        0.0
                    },
                )
            })
            .collect();
        for polyline in polylines {
            match polyline.as_slice() {
                [] => {}
                &[p] => segments.push(([p, p], 0.0)),
                _ => segments.extend(polyline.windows(2).map(|pair| ([pair[0], pair[1]], 0.0))),
            }
        }
        segments.retain(|([a, b], _)| a.iter().chain(b).all(|v| v.is_finite()));
        Self { segments }
    }

    /// Distances from `p` to the vertex centers and carriers, and to the
    /// painted vertices and carriers (zero inside).
    fn distances(&self, p: [f64; 2]) -> (f64, f64) {
        self.segments.iter().fold(
            (f64::INFINITY, f64::INFINITY),
            |(center, painted), &([a, b], extent)| {
                let d = segment_distance(p, a, b);
                (center.min(d), painted.min((d - extent).max(0.0)))
            },
        )
    }

    /// Distance from `p` to the painted vertices and carriers; zero inside.
    fn clear_distance(&self, p: [f64; 2]) -> f64 {
        self.distances(p).1
    }

    fn samples(&self) -> Vec<[f64; 2]> {
        self.segments
            .iter()
            .flat_map(|(segment, _)| segment)
            .copied()
            .collect()
    }

    /// The convex hull of the members when its rounded offset is exactly their
    /// capsule union: a single point (a circle), or a straight segment that
    /// collinear members cover end to end (a stadium).
    fn exact_hull(&self) -> Option<Vec<[f64; 2]>> {
        let hull = convex_hull(&self.samples());
        let &[a, b] = hull.as_slice() else {
            return (hull.len() == 1).then_some(hull);
        };
        let length = distance(a, b);
        let along =
            |p: [f64; 2]| ((p[0] - a[0]) * (b[0] - a[0]) + (p[1] - a[1]) * (b[1] - a[1])) / length;
        let mut spans: Vec<(f64, f64)> = self
            .segments
            .iter()
            .map(|&([p, q], _)| {
                let (s, t) = (along(p), along(q));
                (s.min(t), s.max(t))
            })
            .collect();
        spans.sort_by(|x, y| x.0.total_cmp(&y.0));
        let tolerance = HULL_DEDUP * length.max(1.0);
        let mut reach = 0.0_f64;
        for (start, end) in spans {
            if start > reach + tolerance {
                return None;
            }
            reach = reach.max(end);
        }
        (reach >= length - tolerance).then_some(hull)
    }

    /// `[min_x, min_y, max_x, max_y]` of every vertex.
    fn bounds(&self) -> [f64; 4] {
        self.samples().iter().fold(
            [
                f64::INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, p| {
                [
                    b[0].min(p[0]),
                    b[1].min(p[1]),
                    b[2].max(p[0]),
                    b[3].max(p[1]),
                ]
            },
        )
    }
}

/// Smooth closed contour loops enclosing a subgraph at offset `radius`.
///
/// The region covers the `member_points` (vertex centers, painted with the
/// matching `member_extents` half-sizes, zero when missing) and every
/// `internal_polylines` carrier (sampled routed edge curves, so curved edges
/// such as bubbles stay inside) at distance `radius` from the centers and
/// carriers, while every `excluded_points` entry stays outside with clearance.
///
/// Where the region would come too close to an excluded point `e`, it is cut
/// along the bisector between `e` and the painted members (vertex discs and
/// carriers), [`REGION_CUT_MARGIN`] of their gap towards the members: the
/// zero contour of `max(d_in - radius, d_paint / 2 + max_e(margin_e - |p - e| / 2))`,
/// with `d_in` the distance to the centers and carriers and `d_paint` the
/// distance to the painted members. Margins depend on neither `radius` nor
/// other excluded points, so a region with more members, fewer excluded
/// points or a larger radius contains the smaller one: nested outlines may
/// meet along a shared cut, but never cross. Every point of the region
/// connects to the member geometry, so the cut never pinches a member off.
///
/// The region is the capsule union of the members with those cuts, traced by
/// marching squares on an adaptive grid and two passes of Chaikin smoothing.
/// Holes enclosing no excluded point are filled, so a cycle of members covers
/// its face: a filled hole at one radius lies in a filled hole or inside the
/// region at any larger one, which keeps nesting monotone. When the capsule
/// union is exactly a rounded hull (one vertex: a circle; a straight segment
/// covered by member carriers: a stadium), clears every excluded point by
/// [`REGION_CLEARANCE`]` * radius` and no cut reaches it, that hull is
/// returned exactly, without grid noise. A wider convex hull is never used:
/// it is not the capsule union, and switching between the two as the radius
/// grows would let a smaller region poke out of a larger one.
///
/// Loops are closed (first point not repeated) and uniformly resampled; outer
/// boundaries run counter-clockwise and holes clockwise, so they fill with
/// either rule. Excluded points lying on the painted members cannot be
/// separated and are ignored. No members or a non-positive radius give none.
///
/// ```
/// use linnest::overlays::region_contour;
/// // An L-shaped subset whose convex hull would swallow the corner vertex.
/// let members = [[0.0, 0.0], [0.0, 2.0], [2.0, 2.0]];
/// let edges = vec![vec![[0.0, 0.0], [0.0, 2.0]], vec![[0.0, 2.0], [2.0, 2.0]]];
/// let loops = region_contour(&members, &[0.2; 3], &edges, &[[1.2, 0.8]], 0.5);
/// assert_eq!(loops.len(), 1);
/// assert!(loops[0].len() > 8);
/// ```
#[must_use]
pub fn region_contour(
    member_points: &[[f64; 2]],
    member_extents: &[f64],
    internal_polylines: &[Vec<[f64; 2]>],
    excluded_points: &[[f64; 2]],
    radius: f64,
) -> Vec<Vec<[f64; 2]>> {
    if member_points.is_empty() || !radius.is_finite() || radius <= 0.0 {
        return Vec::new();
    }
    let geometry = RegionGeometry::new(member_points, member_extents, internal_polylines);
    if geometry.segments.is_empty() {
        return Vec::new();
    }
    // Excluded points on the painted members cannot be separated. Margins
    // depend only on the gap to the members, so the field is monotone in the
    // members, the excluded points and the radius.
    let cuts: Vec<([f64; 2], f64)> = excluded_points
        .iter()
        .filter(|p| p[0].is_finite() && p[1].is_finite())
        .map(|&p| (p, geometry.clear_distance(p)))
        .filter(|&(_, gap)| gap > HULL_DEDUP)
        .map(|(p, gap)| (p, REGION_CUT_MARGIN * gap))
        .collect();
    // `painted` is the distance from `p` to the painted members.
    let cut = |p: [f64; 2], painted: f64| {
        0.5 * painted
            + cuts
                .iter()
                .map(|&(e, margin)| margin - 0.5 * distance(p, e))
                .fold(f64::NEG_INFINITY, f64::max)
    };
    let clearance = REGION_CLEARANCE * radius;
    let spacing = radius / 8.0;
    if let Some(hull) = geometry.exact_hull() {
        if cuts
            .iter()
            .all(|&(p, _)| hull_distance(&hull, p) - radius >= clearance)
        {
            let contour =
                resample_closed(&rounded_hull(&hull, radius, REGION_CONTOUR_STEPS), spacing);
            if contour
                .iter()
                .all(|&p| cut(p, geometry.clear_distance(p)) < 0.0)
            {
                return vec![contour];
            }
        }
    }
    let field = |p: [f64; 2]| {
        let (center, painted) = geometry.distances(p);
        (center - radius).max(cut(p, painted))
    };
    let bounds = geometry.bounds();
    let span = (bounds[2] - bounds[0]).max(bounds[3] - bounds[1]) + 2.0 * radius;
    let (min_cells, max_cells) = REGION_GRID_CELLS;
    let cells = ((span / (radius / 4.0).min(span / 48.0)).ceil() as usize)
        .clamp(min_cells, max_cells)
        // Keep capsules at least two cells wide.
        .max((span / (0.5 * radius)).ceil() as usize)
        .min(REGION_GRID_MAX);
    let cell = span / cells as f64;
    let pad = radius + 2.0 * cell;
    let grid = Grid::sample(
        [bounds[0] - pad, bounds[1] - pad],
        [bounds[2] + pad, bounds[3] + pad],
        cell,
        field,
    );
    let excluded: Vec<[f64; 2]> = cuts.iter().map(|&(p, _)| p).collect();
    fill_holes(grid.contours(), &excluded)
        .into_iter()
        .map(|contour| resample_closed(&chaikin_closed(&chaikin_closed(&contour)), spacing))
        .filter(|contour| contour.len() >= 3)
        .collect()
}

/// Twice the signed area of a closed polygon: positive when counter-clockwise.
fn signed_area(contour: &[[f64; 2]]) -> f64 {
    let n = contour.len();
    (0..n)
        .map(|i| cross([0.0, 0.0], contour[i], contour[(i + 1) % n]))
        .sum()
}

/// Drops every hole (a clockwise loop) enclosing none of the `excluded`
/// points, with the loops nested inside it, so its area fills.
fn fill_holes(loops: Vec<Vec<[f64; 2]>>, excluded: &[[f64; 2]]) -> Vec<Vec<[f64; 2]>> {
    let filled: Vec<usize> = (0..loops.len())
        .filter(|&index| {
            let hole = slice::from_ref(&loops[index]);
            signed_area(&loops[index]) < 0.0 && !excluded.iter().any(|&p| loops_contain(hole, p))
        })
        .collect();
    loops
        .iter()
        .enumerate()
        .filter(|&(index, contour)| {
            !filled.iter().any(|&hole| {
                hole == index || loops_contain(slice::from_ref(&loops[hole]), contour[0])
            })
        })
        .map(|(_, contour)| contour.clone())
        .collect()
}

/// A scalar field sampled on a regular grid, inside where negative.
struct Grid {
    origin: [f64; 2],
    cell: f64,
    columns: usize,
    rows: usize,
    values: Vec<f64>,
}

impl Grid {
    fn sample(low: [f64; 2], high: [f64; 2], cell: f64, field: impl Fn([f64; 2]) -> f64) -> Self {
        let columns = ((high[0] - low[0]) / cell).ceil() as usize + 1;
        let rows = ((high[1] - low[1]) / cell).ceil() as usize + 1;
        let mut values = Vec::with_capacity(columns * rows);
        for j in 0..rows {
            for i in 0..columns {
                values.push(field([low[0] + i as f64 * cell, low[1] + j as f64 * cell]));
            }
        }
        Self {
            origin: low,
            cell,
            columns,
            rows,
            values,
        }
    }

    fn value(&self, i: usize, j: usize) -> f64 {
        self.values[j * self.columns + i]
    }

    /// Key of the grid edge leaving node `(i, j)` rightwards (`vertical == false`) or upwards.
    fn edge_key(&self, vertical: bool, i: usize, j: usize) -> usize {
        (usize::from(vertical) * self.rows + j) * self.columns + i
    }

    /// The zero crossing on the grid edge `key`.
    fn crossing(&self, key: usize) -> [f64; 2] {
        let vertical = key >= self.rows * self.columns;
        let index = key % (self.rows * self.columns);
        let (i, j) = (index % self.columns, index / self.columns);
        let (a, b) = if vertical {
            (self.value(i, j), self.value(i, j + 1))
        } else {
            (self.value(i, j), self.value(i + 1, j))
        };
        let t = if (a - b).abs() > f64::EPSILON {
            (a / (a - b)).clamp(0.0, 1.0)
        } else {
            0.5
        };
        let (x, y) = if vertical {
            (i as f64, j as f64 + t)
        } else {
            (i as f64 + t, j as f64)
        };
        [
            self.origin[0] + x * self.cell,
            self.origin[1] + y * self.cell,
        ]
    }

    /// Marching squares: closed loops with the inside on their left.
    ///
    /// Walking each cell counter-clockwise, a contour segment runs from an
    /// inside-to-outside crossing to the outside-to-inside crossing that
    /// encloses an outside corner (the next one) or an inside corner (the
    /// previous one). Saddles keep their inside corners joined when the cell
    /// center is inside. Adjacent cells see each shared edge with the opposite
    /// crossing direction, so every crossing starts and ends one segment.
    fn contours(&self) -> Vec<Vec<[f64; 2]>> {
        const NONE: usize = usize::MAX;
        let mut next = vec![NONE; 2 * self.rows * self.columns];
        for j in 0..self.rows.saturating_sub(1) {
            for i in 0..self.columns.saturating_sub(1) {
                let corners = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                    .map(|(ci, cj)| self.value(ci, cj));
                let edges = [
                    self.edge_key(false, i, j),
                    self.edge_key(true, i + 1, j),
                    self.edge_key(false, i, j + 1),
                    self.edge_key(true, i, j),
                ];
                // (edge key, leaves the inside) in counter-clockwise order.
                let crossings: Vec<(usize, bool)> = (0..4)
                    .filter_map(|k| {
                        let (a, b) = (corners[k] < 0.0, corners[(k + 1) % 4] < 0.0);
                        (a != b).then_some((edges[k], a))
                    })
                    .collect();
                let center_inside = corners.iter().sum::<f64>() < 0.0;
                let count = crossings.len();
                for (index, &(key, leaving)) in crossings.iter().enumerate() {
                    if !leaving {
                        continue;
                    }
                    let partner = if count == 2 || center_inside {
                        (index + 1) % count
                    } else {
                        (index + count - 1) % count
                    };
                    next[key] = crossings[partner].0;
                }
            }
        }
        let mut visited = vec![false; next.len()];
        let mut loops = Vec::new();
        for start in 0..next.len() {
            if next[start] == NONE || visited[start] {
                continue;
            }
            let mut contour = Vec::new();
            let mut key = start;
            while key != NONE && !visited[key] {
                visited[key] = true;
                contour.push(self.crossing(key));
                key = next[key];
            }
            if contour.len() >= 3 {
                loops.push(contour);
            }
        }
        loops
    }
}

/// One pass of Chaikin corner cutting on a closed polygon.
fn chaikin_closed(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let n = points.len();
    if n < 3 {
        return points.to_vec();
    }
    let lerp =
        |a: [f64; 2], b: [f64; 2], t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    (0..n)
        .flat_map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            [lerp(a, b, 0.25), lerp(a, b, 0.75)]
        })
        .collect()
}

/// Resample a closed polygon at uniform arc-length spacing near `spacing`.
fn resample_closed(points: &[[f64; 2]], spacing: f64) -> Vec<[f64; 2]> {
    let n = points.len();
    if n < 3 {
        return points.to_vec();
    }
    let lengths: Vec<f64> = (0..n)
        .map(|i| distance(points[i], points[(i + 1) % n]))
        .collect();
    let perimeter: f64 = lengths.iter().sum();
    if perimeter <= f64::EPSILON {
        return points.to_vec();
    }
    let count = ((perimeter / spacing.max(perimeter / 1024.0)).round() as usize).max(12);
    let step = perimeter / count as f64;
    let mut out = Vec::with_capacity(count);
    let (mut side, mut walked) = (0, 0.0);
    for k in 0..count {
        let target = k as f64 * step;
        while side + 1 < n && walked + lengths[side] < target {
            walked += lengths[side];
            side += 1;
        }
        let (a, b) = (points[side], points[(side + 1) % n]);
        let t = if lengths[side] > f64::EPSILON {
            ((target - walked) / lengths[side]).clamp(0.0, 1.0)
        } else {
            0.0
        };
        out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
    }
    out
}

/// Even-odd containment of `p` in a set of closed loops.
///
/// ```
/// use linnest::overlays::{loops_contain, region_contour};
/// let loops = region_contour(&[[0.0, 0.0]], &[], &[], &[], 1.0);
/// assert!(loops_contain(&loops, [0.5, 0.0]));
/// assert!(!loops_contain(&loops, [1.5, 0.0]));
/// ```
#[must_use]
pub fn loops_contain(loops: &[Vec<[f64; 2]>], p: [f64; 2]) -> bool {
    let mut inside = false;
    for contour in loops {
        let n = contour.len();
        for i in 0..n {
            let (a, b) = (contour[i], contour[(i + 1) % n]);
            if (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (p[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            {
                inside = !inside;
            }
        }
    }
    inside
}

// --- WASM JSON wire helpers for Typst `impl/overlays.typ` ---

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct AnnulusTransformRequest {
    all_points: Vec<[f64; 2]>,
    internal_nodes: Vec<[f64; 2]>,
    /// Samples of the routes between internal nodes; older callers send none.
    #[serde(default)]
    internal_edge_points: Vec<[f64; 2]>,
    left_seam_xs: Vec<f64>,
    right_seam_xs: Vec<f64>,
    seam_ys: Vec<f64>,
    options: AnnulusOptions,
    #[serde(default)]
    query_points: Vec<[f64; 2]>,
}

#[derive(Serialize)]
#[serde(rename_all = "kebab-case")]
struct AnnulusTransformResponse {
    transform: AnnulusTransform,
    mapped_points: Vec<[f64; 2]>,
    /// The unstretched strip ends that meet on the seam ray.
    seam_xs: [f64; 2],
}

/// Resolve an annulus transform and optionally map a batch of points (WASM/native JSON entry).
pub fn overlays_annulus_transform_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let req: AnnulusTransformRequest =
        serde_json::from_slice(arg).map_err(|e| format!("overlays_annulus_transform: {e}"))?;
    let transform = AnnulusTransform::resolve_with_internal_edges(
        &req.all_points,
        &req.internal_nodes,
        &req.internal_edge_points,
        &req.left_seam_xs,
        &req.right_seam_xs,
        &req.seam_ys,
        &req.options,
    );
    let mapped_points = req
        .query_points
        .iter()
        .map(|&p| transform.map_point(p))
        .collect();
    serde_json::to_vec(&AnnulusTransformResponse {
        seam_xs: transform.seam_xs(),
        transform,
        mapped_points,
    })
    .map_err(|e| format!("overlays_annulus_transform encode: {e}"))
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case", tag = "kind")]
enum CutGeometryRequest {
    #[serde(rename_all = "kebab-case")]
    Strip {
        edge_points: Vec<(usize, [f64; 2])>,
        #[serde(default)]
        single_edge_tangent: Option<[f64; 2]>,
        #[serde(default = "default_root")]
        root: String,
        #[serde(default = "default_true")]
        order_auto: bool,
        #[serde(default)]
        reverse: bool,
        #[serde(default = "default_overhang")]
        overhang: f64,
        #[serde(default)]
        side: Option<i8>,
        #[serde(default = "default_true")]
        show_puncture: bool,
        #[serde(default = "default_puncture_units")]
        puncture_radius_units: f64,
        #[serde(default = "default_true")]
        flag: bool,
        #[serde(default = "default_flag_scale")]
        flag_scale: f64,
    },
    #[serde(rename_all = "kebab-case")]
    Annulus {
        ring_points: Vec<[f64; 2]>,
        r_out: f64,
        #[serde(default = "default_overhang")]
        overhang: f64,
        #[serde(default = "default_neg_one")]
        direction: i8,
        #[serde(default)]
        side: Option<i8>,
        #[serde(default = "default_true")]
        flag: bool,
        #[serde(default = "default_flag_scale")]
        flag_scale: f64,
    },
}

fn default_root() -> String {
    "bottom".to_owned()
}
fn default_true() -> bool {
    true
}
fn default_overhang() -> f64 {
    0.72
}
fn default_puncture_units() -> f64 {
    0.36
}
fn default_flag_scale() -> f64 {
    0.88
}
fn default_neg_one() -> i8 {
    -1
}

/// Compute flat-strip or annulus cut geometry & obstacle boxes (WASM/native JSON entry).
pub fn overlays_cut_geometry_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let req: CutGeometryRequest =
        serde_json::from_slice(arg).map_err(|e| format!("overlays_cut_geometry: {e}"))?;
    let result = match req {
        CutGeometryRequest::Strip {
            edge_points,
            single_edge_tangent,
            root,
            order_auto,
            reverse,
            overhang,
            side,
            show_puncture,
            puncture_radius_units,
            flag,
            flag_scale,
        } => cut_through_geometry(
            &edge_points,
            single_edge_tangent,
            &root,
            order_auto,
            reverse,
            overhang,
            side,
            show_puncture,
            puncture_radius_units,
            flag,
            flag_scale,
        ),
        CutGeometryRequest::Annulus {
            ring_points,
            r_out,
            overhang,
            direction,
            side,
            flag,
            flag_scale,
        } => annulus_cut_geometry(
            &ring_points,
            r_out,
            overhang,
            direction,
            side,
            flag,
            flag_scale,
        ),
    };
    serde_json::to_vec(&result).map_err(|e| format!("overlays_cut_geometry encode: {e}"))
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct RoundedHullRequest {
    points: Vec<[f64; 2]>,
    radius: f64,
    #[serde(default = "default_hull_steps")]
    steps: usize,
}

fn default_hull_steps() -> usize {
    10
}

/// Rounded convex hull boundary as a JSON point array (WASM/native JSON entry).
///
/// Takes `{"points": [[x, y], ...], "radius": r, "steps": n}`; see [`rounded_hull`].
///
/// # Errors
/// Returns a message when the request is not valid JSON of that shape.
///
/// ```
/// let request = br#"{"points": [[0, 0], [4, 0], [2, 3]], "radius": 0.5, "steps": 4}"#;
/// let reply = linnest::overlays::overlays_rounded_hull_bytes(request)?;
/// let contour: Vec<[f64; 2]> = serde_json::from_slice(&reply).unwrap();
/// assert_eq!(contour.len(), 15);
/// # Ok::<(), String>(())
/// ```
pub fn overlays_rounded_hull_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let req: RoundedHullRequest =
        serde_json::from_slice(arg).map_err(|e| format!("overlays_rounded_hull: {e}"))?;
    serde_json::to_vec(&rounded_hull(&req.points, req.radius, req.steps))
        .map_err(|e| format!("overlays_rounded_hull encode: {e}"))
}

#[cfg(test)]
mod tests {
    use serde_json::{json, Value};

    use super::*;

    #[test]
    fn effective_cut_gap_widens_dashed_only() {
        assert_eq!(effective_cut_gap(0.40, false, None), 0.40);
        assert_eq!(effective_cut_gap(0.40, true, None), DEFAULT_DASHED_CUT_GAP);
        assert_eq!(effective_cut_gap(0.95, true, None), 0.95);
        assert_eq!(effective_cut_gap(0.40, true, Some(0.50)), 0.50);
        assert_eq!(effective_cut_gap(0.0, true, None), 0.0);
    }

    #[test]
    fn canonical_annulus_auto_flips_and_stretches_externals() {
        let all = [[-3.0, 2.0], [-1.0, 0.0], [1.0, 0.0], [3.0, 2.0]];
        let internal = [[-1.0, 0.0], [1.0, 0.0]];
        let opts = AnnulusOptions::canonical_conformal(2.0, 6.0);
        let tr = AnnulusTransform::resolve(&all, &internal, &[-3.0], &[3.0], &[2.0, 2.0], &opts);
        assert_eq!(tr.root, "top");
        assert_eq!(tr.seam_angle_deg, -90.0);
        assert_eq!(tr.direction, -1);
        assert_eq!(tr.puncture_orientation(), "in");
        // x_left = -3 is 2 units outside core (-1); stretch 2x -> -5.
        assert!((tr.bounds.left - (-5.0)).abs() < 1e-9);
        assert!((tr.bounds.right - 5.0).abs() < 1e-9);
        // Seam maps to bottom (-90 deg) at r_in.
        let seam_pt = tr.map_point([-3.0, 2.0]);
        assert!(seam_pt[0].abs() < 1e-6);
        assert!((seam_pt[1] - (-2.0)).abs() < 1e-6);
    }

    const STRIP: [[f64; 2]; 4] = [[-3.0, 2.0], [-1.0, 0.0], [1.0, 0.0], [3.0, 2.0]];
    const CORE: [[f64; 2]; 2] = [[-1.0, 0.0], [1.0, 0.0]];

    fn fit(internal_edge_points: &[[f64; 2]]) -> AnnulusTransform {
        let opts = AnnulusOptions::canonical_conformal(2.0, 6.0);
        AnnulusTransform::resolve_with_internal_edges(
            &STRIP,
            &CORE,
            internal_edge_points,
            &[-3.0],
            &[3.0],
            &[2.0, 2.0],
            &opts,
        )
    }

    #[test]
    fn internal_edges_between_the_vertices_leave_the_annulus_alone() {
        let routed = fit(&[[-0.5, 0.5], [0.0, 1.8], [0.9, 0.1]]);
        assert_eq!(routed, fit(&[]));
        assert_eq!(routed.seam_xs(), [-3.0, 3.0]);
    }

    #[test]
    fn bulging_internal_edges_widen_the_core_and_push_the_seam_out() {
        // Beyond the left vertex, the left seam tip and the bottom of the strip.
        let edges = [[-1.6, 0.5], [-3.4, -0.5], [-0.2, 0.2]];
        let tr = fit(&edges);
        assert_eq!(tr.x_core_left, -3.4);
        assert_eq!(tr.x_core_right, 1.0);
        assert_eq!(tr.seam_xs(), [-3.4 - SEAM_CLEARANCE, 3.0]);
        assert_eq!(tr.bounds.bottom, -0.5);
        for [x, y] in edges {
            assert_eq!(tr.stretch_x(x), x, "the core is not stretched");
            let u = (x - tr.bounds.left) / (tr.bounds.right - tr.bounds.left);
            assert!(u > 0.0 && u < 1.0, "{x}, {y} wraps across the seam: {u}");
        }
        // An edge that only comes near the seam keeps its clearance from it.
        let near = fit(&[[-2.8, 0.5]]);
        assert_eq!(near.seam_xs()[0], -2.8 - SEAM_CLEARANCE);
        let clear = fit(&[[-2.4, 0.5]]);
        assert_eq!(clear.seam_xs()[0], -3.0);
        assert_eq!(clear.x_core_left, -2.4);
    }

    /// Layered layouts end their legs at or inside the outermost vertices.
    #[test]
    fn seams_at_or_inside_the_vertices_clear_the_whole_core() {
        let opts = AnnulusOptions::canonical_conformal(2.0, 6.0);
        let points = [[-1.0, 2.0], [-1.0, 0.0], [1.0, 0.0], [1.0, 2.0]];
        for bulge in [0.0, 1e-6, 0.1, 0.4, 2.0] {
            // A vertical internal edge on the left vertex, one bulging right.
            let edges = [[-1.0, 0.5], [-1.0, 1.5], [1.0 + bulge, 0.5]];
            for [left, right] in [[-1.0, 1.0], [-0.5, 0.5]] {
                let tr = AnnulusTransform::resolve_with_internal_edges(
                    &points,
                    &CORE,
                    &edges,
                    &[left],
                    &[right],
                    &[2.0, 2.0],
                    &opts,
                );
                let [seam_left, seam_right] = tr.seam_xs();
                assert_eq!(seam_left, -1.0 - SEAM_CLEARANCE, "{bulge}, {left}");
                assert!((seam_right - (1.0 + bulge + SEAM_CLEARANCE)).abs() < 1e-12);
                for [x, _] in edges.into_iter().chain(CORE) {
                    let u = (x - tr.bounds.left) / (tr.bounds.right - tr.bounds.left);
                    assert!(u > 0.0 && u < 1.0, "{x} lies on or across the seam: {u}");
                }
            }
        }
    }

    /// A seam keeps [`SEAM_CLEARANCE`] from the core wherever it starts, and
    /// moves continuously as its tips cross the outermost vertex or an edge
    /// bulges toward it.
    #[test]
    fn seams_move_continuously_across_the_vertices() {
        let opts = AnnulusOptions::canonical_conformal(2.0, 6.0);
        for tip in [0.9, 1.0 - 1e-6, 1.0, 1.0 + 1e-6, 1.1, 1.4, 1.6, 3.0] {
            for bulge in [0.0, 1e-6, 0.05, 0.4, 2.0] {
                let points = [[-tip, 2.0], [-1.0, 0.0], [1.0, 0.0], [tip, 2.0]];
                let tr = AnnulusTransform::resolve_with_internal_edges(
                    &points,
                    &CORE,
                    &[[-1.0, 0.5], [1.0 + bulge, 0.5]],
                    &[-tip],
                    &[tip],
                    &[2.0, 2.0],
                    &opts,
                );
                let [left, right] = tr.seam_xs();
                assert_eq!(left, -tip.max(1.0 + SEAM_CLEARANCE), "{tip}, {bulge}");
                let expected = tip.max(1.0 + bulge + SEAM_CLEARANCE);
                assert!((right - expected).abs() < 1e-12, "{tip}, {bulge}");
            }
        }
    }

    #[test]
    fn order_cut_edges_sweeps_from_root() {
        let pts = [(0, [0.0, 2.0]), (1, [0.0, -1.0]), (2, [0.0, 0.5])];
        let bot: Vec<_> = order_cut_edges(&pts, "bottom")
            .into_iter()
            .map(|(i, _)| i)
            .collect();
        let top: Vec<_> = order_cut_edges(&pts, "top")
            .into_iter()
            .map(|(i, _)| i)
            .collect();
        assert_eq!(bot, vec![1, 2, 0]);
        assert_eq!(top, vec![0, 2, 1]);
    }

    fn hull_gap(hull: &[[f64; 2]], p: [f64; 2]) -> f64 {
        super::hull_distance(hull, p)
    }

    /// Every member strictly inside and every excluded point strictly outside.
    fn assert_separates(loops: &[Vec<[f64; 2]>], inside: &[[f64; 2]], outside: &[[f64; 2]]) {
        for &p in inside {
            assert!(loops_contain(loops, p), "{p:?} should be inside");
        }
        for &p in outside {
            assert!(!loops_contain(loops, p), "{p:?} should be outside");
        }
    }

    /// Distance from `p` to the nearest contour side.
    fn boundary_distance(loops: &[Vec<[f64; 2]>], p: [f64; 2]) -> f64 {
        loops
            .iter()
            .flat_map(|contour| {
                let n = contour.len();
                (0..n).map(move |i| segment_distance(p, contour[i], contour[(i + 1) % n]))
            })
            .fold(f64::INFINITY, f64::min)
    }

    #[test]
    fn convex_hull_drops_interior_collinear_duplicate_and_invalid_points() {
        assert!(convex_hull(&[]).is_empty());
        assert_eq!(
            convex_hull(&[[1.0, 2.0], [1.0, 2.0 + 1e-12]]),
            vec![[1.0, 2.0]]
        );
        assert_eq!(
            convex_hull(&[[3.0, 3.0], [0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]),
            vec![[0.0, 0.0], [3.0, 3.0]]
        );
        let square = [
            [2.0, 2.0],
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [0.0, 2.0],
            [1.0, 1.0],
            [0.0, 0.0],
            [f64::NAN, 5.0],
        ];
        assert_eq!(
            convex_hull(&square),
            vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]
        );
    }

    #[test]
    fn rounded_hull_matches_the_typst_point_counts_and_offsets_by_radius() {
        assert!(rounded_hull(&[], 0.5, 4).is_empty());
        let circle = rounded_hull(&[[1.0, 2.0], [1.0, 2.0]], 0.5, 4);
        assert_eq!(circle.len(), 16);
        assert_eq!(rounded_hull(&[[0.0, 0.0]], 0.5, 1).len(), 12);
        for p in &circle {
            assert!((distance(*p, [1.0, 2.0]) - 0.5).abs() < 1e-12);
        }
        assert!((circle[0][0] - 1.5).abs() < 1e-12 && (circle[0][1] - 2.0).abs() < 1e-12);

        let stadium = rounded_hull(&[[0.0, 0.0], [2.0, 0.0]], 0.5, 6);
        assert_eq!(stadium.len(), 2 * 7);
        for p in &stadium {
            assert!((segment_distance(*p, [0.0, 0.0], [2.0, 0.0]) - 0.5).abs() < 1e-12);
        }

        let triangle = [[0.0, 0.0], [4.0, 0.0], [2.0, 3.0]];
        let only = rounded_hull(&triangle, 0.5, 4);
        let noisy = rounded_hull(
            &[
                [0.0, 0.0],
                [4.0, 0.0],
                [2.0, 3.0],
                [2.0, 1.0],
                [2.0, 0.0],
                [0.0, 0.0],
            ],
            0.5,
            4,
        );
        assert_eq!(only.len(), 3 * 5);
        assert_eq!(only, noisy);
        // Typst's first corner starts on the outward normal of the closing side.
        let normal = [-3.0 / 13.0_f64.sqrt(), 2.0 / 13.0_f64.sqrt()];
        assert!((only[0][0] - 0.5 * normal[0]).abs() < 1e-12);
        assert!((only[0][1] - 0.5 * normal[1]).abs() < 1e-12);
        let hull = convex_hull(&triangle);
        for p in &only {
            assert!((hull_gap(&hull, *p) - 0.5).abs() < 1e-12);
        }
        // Steps below one still draw each corner.
        assert_eq!(rounded_hull(&triangle, 0.5, 0).len(), 3 * 2);
    }

    #[test]
    fn region_contour_of_one_vertex_is_its_circle() {
        let loops = region_contour(&[[1.0, -1.0]], &[], &[], &[[4.0, 4.0]], 0.6);
        assert_eq!(loops.len(), 1);
        for p in &loops[0] {
            let r = distance(*p, [1.0, -1.0]);
            assert!(r <= 0.6 + 1e-12 && r > 0.6 * 0.99, "{r}");
        }
        assert_separates(
            &loops,
            &[[1.0, -1.0], [1.5, -1.0]],
            &[[1.7, -1.0], [4.0, 4.0]],
        );
        assert!(region_contour(&[], &[], &[], &[], 0.6).is_empty());
        assert!(region_contour(&[[0.0, 0.0]], &[], &[], &[], 0.0).is_empty());
        assert!(region_contour(&[[0.0, 0.0]], &[], &[], &[], f64::NAN).is_empty());
    }

    #[test]
    fn region_contour_of_a_straight_edge_is_a_stadium() {
        let members = [[0.0, 0.0], [3.0, 0.0]];
        let edge = vec![vec![[0.0, 0.0], [1.5, 0.0], [3.0, 0.0]]];
        let loops = region_contour(&members, &[], &edge, &[[1.5, 2.0]], 0.5);
        assert_eq!(loops.len(), 1);
        assert_separates(
            &loops,
            &[
                [0.0, 0.0],
                [1.5, 0.0],
                [3.0, 0.0],
                [1.5, 0.45],
                [-0.45, 0.0],
            ],
            &[[1.5, 0.55], [3.55, 0.0], [1.5, 2.0]],
        );
        // The exact stadium, without grid noise.
        for p in &loops[0] {
            let r = segment_distance(*p, [0.0, 0.0], [3.0, 0.0]);
            assert!(r <= 0.5 + 1e-12 && r > 0.5 * 0.99, "{r}");
        }
        // Two vertices without their edge are two discs, not a stadium.
        let loops = region_contour(&members, &[], &[], &[[1.5, 2.0]], 0.5);
        assert_eq!(loops.len(), 2);
    }

    #[test]
    fn region_contour_encloses_curved_bubble_carriers() {
        let members = [[0.0, 0.0], [2.0, 0.0]];
        // Two arcs of a bubble, bulging 1.2 above and below the chord.
        let arc = |sign: f64| {
            (0..=16)
                .map(|k| {
                    let t = f64::from(k) / 16.0;
                    [2.0 * t, sign * 4.8 * t * (1.0 - t)]
                })
                .collect::<Vec<_>>()
        };
        let loops = region_contour(&members, &[], &[arc(1.0), arc(-1.0)], &[[5.0, 0.0]], 0.4);
        assert_eq!(loops.len(), 1);
        assert_separates(
            &loops,
            &[[0.0, 0.0], [2.0, 0.0], [1.0, 1.2], [1.0, -1.2], [1.0, 1.55]],
            &[[1.0, 1.65], [1.0, -1.65], [5.0, 0.0]],
        );
    }

    #[test]
    fn cycles_fill_their_face_and_bare_vertices_stay_apart() {
        let members = [[0.0, 0.0], [2.0, 0.0], [1.0, 1.5]];
        let excluded = [[5.0, 5.0], [-3.0, 0.0]];
        let sides: Vec<Vec<[f64; 2]>> = (0..3)
            .map(|i| vec![members[i], members[(i + 1) % 3]])
            .collect();
        for radius in [0.3, 0.6] {
            // The capsule union of a closed triangle fills its face: the
            // concentric rounded hull, up to the grid.
            let loops = region_contour(&members, &[], &sides, &excluded, radius);
            assert_eq!(loops.len(), 1, "no hole at {radius}");
            let hull = convex_hull(&members);
            for p in &loops[0] {
                let gap = hull_gap(&hull, *p);
                assert!((gap - radius).abs() < 0.05 * radius, "{gap} at {radius}");
            }
            assert_separates(&loops, &[[1.0, 0.5], [0.0, 0.0], [1.0, 1.5]], &excluded);
        }
        // Without carriers, distant vertices are separate discs.
        let loops = region_contour(&members, &[], &[], &excluded, 0.3);
        assert_eq!(loops.len(), 3);
        assert!(!loops_contain(&loops, [1.0, 0.5]));
    }

    #[test]
    fn capsule_regions_nest_monotonically_as_the_radius_grows() {
        // An L-shaped carrier whose convex hull would clear the excluded point
        // at the smaller radius only: the hull must not stand in for the
        // capsule union, or the smaller outline pokes out of the larger one.
        let members = [[0.0, 0.0], [0.0, 4.0], [4.0, 4.0]];
        let carrier = vec![vec![[0.0, 0.0], [0.0, 4.0], [4.0, 4.0]]];
        let excluded = [[-1.0, 4.0]];
        let region = |radius| region_contour(&members, &[0.0; 3], &carrier, &excluded, radius);
        let (small, large) = (region(0.3), region(0.5));
        let probe = [1.5, 2.5];
        assert!(
            !loops_contain(&small, probe) || loops_contain(&large, probe),
            "{probe:?} flips outside as the radius grows"
        );
        assert!(!loops_contain(&small, probe));
        for &p in small.iter().flatten() {
            assert!(loops_contain(&large, p), "{p:?} leaves the larger region");
        }
        assert_separates(&small, &members, &excluded);
        assert_separates(&large, &members, &excluded);
    }

    #[test]
    fn concave_ladder_regions_keep_excluded_vertices_outside() {
        // An L-shaped surface of a 2x2 ladder grid: the corner vertex (1, 1),
        // and the far ones, sit inside its convex hull but are not members.
        let members = [[0.0, 0.0], [0.0, 1.0], [0.0, 2.0], [1.0, 2.0], [2.0, 2.0]];
        let edges: Vec<Vec<[f64; 2]>> = members.windows(2).map(|w| w.to_vec()).collect();
        let excluded = [[1.0, 1.0], [2.0, 1.0], [1.0, 0.0], [2.0, 0.0]];
        let radius = 0.45;
        let loops = region_contour(&members, &[], &edges, &excluded, radius);
        assert_eq!(loops.len(), 1, "one connected L, no pinching");
        let midpoints = [[0.0, 0.5], [0.0, 1.5], [0.5, 2.0], [1.5, 2.0]];
        assert_separates(&loops, &members, &excluded);
        assert_separates(&loops, &midpoints, &[]);
        for p in excluded {
            assert!(boundary_distance(&loops, p) > 0.2, "{p:?}");
        }
        for p in members.iter().chain(&midpoints) {
            assert!(boundary_distance(&loops, *p) > 0.25, "{p:?}");
        }
    }

    #[test]
    fn concave_c_shaped_and_ring_regions_separate_their_interior() {
        // A C around an excluded vertex, then the closed ring: a hole.
        let ring = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]];
        let open: Vec<Vec<[f64; 2]>> = ring.windows(2).map(|w| w.to_vec()).collect();
        let loops = region_contour(&ring, &[], &open, &[[1.0, 1.0]], 0.5);
        assert_eq!(loops.len(), 1);
        assert_separates(&loops, &ring, &[[1.0, 1.0]]);

        let mut closed = open.clone();
        closed.push(vec![[0.0, 2.0], [0.0, 0.0]]);
        let loops = region_contour(&ring, &[], &closed, &[[1.0, 1.0]], 0.5);
        assert_eq!(loops.len(), 2, "outer boundary and hole");
        assert_separates(&loops, &ring, &[[1.0, 1.0], [3.0, 1.0]]);
        let orientation = |contour: &[[f64; 2]]| {
            let n = contour.len();
            (0..n)
                .map(|i| cross([0.0, 0.0], contour[i], contour[(i + 1) % n]))
                .sum::<f64>()
                .signum()
        };
        let mut signs: Vec<f64> = loops.iter().map(|c| orientation(c)).collect();
        signs.sort_by(f64::total_cmp);
        assert_eq!(
            signs,
            vec![-1.0, 1.0],
            "a counter-clockwise outer and a clockwise hole"
        );
    }

    #[test]
    fn nested_ladder_regions_never_cross() {
        // A 2x4 ladder and a chain of nested vertex sets, drawn one level
        // further out each, as cross-free families outline their surfaces.
        let vertices = [
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [3.0, 0.0],
            [0.0, 1.0],
            [1.0, 1.0],
            [2.0, 1.0],
            [3.0, 1.0],
        ];
        let edges = [
            (0, 4),
            (0, 1),
            (4, 5),
            (1, 5),
            (1, 2),
            (5, 6),
            (2, 6),
            (2, 3),
            (6, 7),
            (3, 7),
        ];
        let (rim, step) = (0.36, 0.066);
        let chain: [&[usize]; 7] = [
            &[4],
            &[0, 4],
            &[0, 1, 4],
            &[0, 1, 2, 4],
            &[0, 1, 2, 4, 5],
            &[0, 1, 2, 3, 4, 5],
            &[0, 1, 2, 3, 4, 5, 6],
        ];
        let regions: Vec<_> = chain
            .iter()
            .enumerate()
            .map(|(level, members)| {
                let points: Vec<_> = members.iter().map(|&v| vertices[v]).collect();
                let carriers: Vec<_> = edges
                    .iter()
                    .filter(|(a, b)| members.contains(a) && members.contains(b))
                    .map(|&(a, b)| vec![vertices[a], vertices[b]])
                    .collect();
                let excluded: Vec<_> = (0..vertices.len())
                    .filter(|v| !members.contains(v))
                    .flat_map(|v| {
                        let [x, y] = vertices[v];
                        (0..16).map(move |k| {
                            let angle = 2.0 * PI * f64::from(k) / 16.0;
                            [x + rim * angle.cos(), y + rim * angle.sin()]
                        })
                    })
                    .collect();
                let radius = rim + step * (1.0 + level as f64);
                region_contour(
                    &points,
                    &vec![rim; points.len()],
                    &carriers,
                    &excluded,
                    radius,
                )
            })
            .collect();
        for pair in regions.windows(2) {
            let (inner, outer) = (&pair[0], &pair[1]);
            for &p in inner.iter().flatten() {
                assert!(
                    loops_contain(outer, p) || boundary_distance(outer, p) < 0.01,
                    "{p:?} leaves its enclosing region"
                );
            }
        }
    }

    #[test]
    fn disconnected_members_split_around_an_excluded_vertex() {
        let members = [[0.0, 0.0], [2.0, 0.0]];
        let loops = region_contour(&members, &[], &[], &[[1.0, 0.0]], 0.8);
        assert_eq!(loops.len(), 2);
        assert_separates(&loops, &members, &[[1.0, 0.0]]);
        // An excluded point on a member carrier cannot be separated: ignored.
        let edge = vec![vec![[0.0, 0.0], [2.0, 0.0]]];
        let loops = region_contour(&members, &[], &edge, &[[1.0, 0.0]], 0.5);
        assert_eq!(loops.len(), 1);
    }

    #[test]
    fn wasm_json_bridges_accept_kebab_case_payloads() {
        let hull_req = json!({
            "points": [[0, 0], [4, 0], [2, 3], [2, 1]],
            "radius": 0.5,
            "steps": 4
        });
        let hull_out = overlays_rounded_hull_bytes(&serde_json::to_vec(&hull_req).unwrap())
            .expect("rounded hull JSON should decode");
        let contour: Vec<[f64; 2]> = serde_json::from_slice(&hull_out).unwrap();
        assert_eq!(
            contour,
            rounded_hull(&[[0.0, 0.0], [4.0, 0.0], [2.0, 3.0]], 0.5, 4)
        );
        let default_steps =
            overlays_rounded_hull_bytes(br#"{"points": [[1, 1]], "radius": 1}"#).unwrap();
        let circle: Vec<[f64; 2]> = serde_json::from_slice(&default_steps).unwrap();
        assert_eq!(circle.len(), 40);
        assert!(overlays_rounded_hull_bytes(b"{}").is_err());

        let strip_req = json!({
            "kind": "strip",
            "edge-points": [[0, [0.0, -1.0]], [1, [0.0, 1.0]]],
            "single-edge-tangent": null,
            "root": "bottom",
            "order-auto": true,
            "reverse": false,
            "overhang": 1.15,
            "side": null,
            "show-puncture": true,
            "puncture-radius-units": 0.34,
            "flag": true,
            "flag-scale": 1.0
        });
        let strip_out = overlays_cut_geometry_bytes(&serde_json::to_vec(&strip_req).unwrap())
            .expect("strip cut geometry JSON should decode");
        let strip_val: Value = serde_json::from_slice(&strip_out).unwrap();
        assert_eq!(strip_val["curve-points"].as_array().unwrap().len(), 4);

        let ann_req = json!({
            "kind": "annulus",
            "ring-points": [[0.0, 2.0], [0.5, 4.0]],
            "r-out": 5.0,
            "overhang": 1.15,
            "direction": -1,
            "side": null,
            "flag": true,
            "flag-scale": 1.0
        });
        let ann_out = overlays_cut_geometry_bytes(&serde_json::to_vec(&ann_req).unwrap())
            .expect("annulus cut geometry JSON should decode");
        let ann_val: Value = serde_json::from_slice(&ann_out).unwrap();
        assert_eq!(ann_val["curve-points"].as_array().unwrap().len(), 4);

        let tr_req = json!({
            "all-points": [[-3.0, 0.0], [0.0, 1.0], [3.0, 0.0]],
            "internal-nodes": [[0.0, 1.0]],
            "left-seam-xs": [-3.0],
            "right-seam-xs": [3.0],
            "seam-ys": [0.0, 0.0],
            "options": {
                "r-in": 2.0,
                "r-out": 5.0,
                "canonical": true,
                "radial-scale": "conformal",
                "external-stretch": 2.0
            },
            "query-points": [[-3.0, 0.0], [0.0, 1.0]]
        });
        let tr_out = overlays_annulus_transform_bytes(&serde_json::to_vec(&tr_req).unwrap())
            .expect("annulus transform JSON should decode");
        let tr_val: Value = serde_json::from_slice(&tr_out).unwrap();
        assert_eq!(tr_val["mapped-points"].as_array().unwrap().len(), 2);
        assert_eq!(tr_val["seam-xs"], json!([-3.0, 3.0]));

        // Routes between internal nodes are optional; one past the seam moves it.
        let mut routed_req = tr_req;
        routed_req["internal-edge-points"] = json!([[-3.5, 0.5]]);
        let routed_out =
            overlays_annulus_transform_bytes(&serde_json::to_vec(&routed_req).unwrap()).unwrap();
        let routed: Value = serde_json::from_slice(&routed_out).unwrap();
        assert_eq!(routed["seam-xs"][0], -3.5 - SEAM_CLEARANCE);
        assert_eq!(routed["transform"]["x-core-left"], -3.5);
    }
}
