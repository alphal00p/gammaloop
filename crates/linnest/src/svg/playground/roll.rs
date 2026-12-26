//! The continuous roll of a flat cross-section strip into its annulus.
//!
//! Progress 0 is the strip in its own coordinates and progress 1 is exactly
//! [`AnnulusTransform::map_point`]. In between, the strip bends as one ribbon:
//! its curvature grows linearly while its rails ease from straight lines to the
//! annulus' inner and outer circles. The bottom rail always becomes the inner one.
use std::f64::consts::PI;

use crate::overlays::AnnulusTransform;
use crate::svg::Laid;

/// Below this progress the ribbon is drawn flat instead of on a huge circle.
const FLAT: f64 = 5e-4;
/// Fraction of the strip height reachable beyond either rail when unrolling.
const RAIL_SLACK: f64 = 0.35;

/// The unstretched left and right ends that `transform` glues at the seam.
///
/// This inverts [`AnnulusTransform::stretch_x`] on either side of the core, so
/// that stretching the ends again restores the bounds. A right end inside the
/// core, as layered layouts place it, is not stretched at all.
pub(super) fn strip_ends(transform: &AnnulusTransform) -> [f64; 2] {
    let closed = Roll::new(transform, 1.0);
    [
        transform.x_left,
        closed.unstretch(transform.bounds.right, transform.external_stretch),
    ]
}

/// Move the strip's `ends` onto the `seated` ones by stretching only the legs
/// outside its outermost vertices. The solver moves the seam while a vertex is
/// dragged; this keeps the seam ray closed and every vertex where it is.
pub(super) fn seat_ends(strip: &Laid, ends: [f64; 2], seated: [f64; 2]) -> Laid {
    let xs = (0..strip.nodes.len()).map(|node| strip.node(node)[0]);
    let (first, last) = xs.fold((f64::INFINITY, f64::NEG_INFINITY), |(first, last), x| {
        (first.min(x), last.max(x))
    });
    let seat = |x: f64| {
        let (pivot, end, seated) = if x < first {
            (first, ends[0], seated[0])
        } else if x > last {
            (last, ends[1], seated[1])
        } else {
            return x;
        };
        // A leg without length, or one the drag turned inside out, stays put.
        let factor = (pivot - seated) / (pivot - end);
        if factor.is_finite() && factor > 0.0 {
            pivot + factor * (x - pivot)
        } else {
            x
        }
    };
    let mut laid = strip.clone();
    let positions = (laid.nodes.iter_mut().filter_map(|node| node.pos.as_mut()))
        .chain(laid.edges.iter_mut().filter_map(|edge| edge.pos.as_mut()));
    for position in positions {
        position.x = seat(position.x);
    }
    for point in laid.carriers.iter_mut().flatten() {
        point[0] = seat(point[0]);
    }
    laid
}

pub(super) struct Roll<'a> {
    transform: &'a AnnulusTransform,
    progress: f64,
    /// Smoothstep of the progress, used by everything except the curvature.
    eased: f64,
}

/// The bent ribbon's resolved horizontal and radial scales.
struct Ribbon {
    stretch: f64,
    left: f64,
    span: f64,
    arc: f64,
    middle: f64,
    /// Direction from the bend center to the middle of the strip.
    axis: f64,
    center: [f64; 2],
}

impl<'a> Roll<'a> {
    pub(super) fn new(transform: &'a AnnulusTransform, progress: f64) -> Self {
        let progress = progress.clamp(0.0, 1.0);
        Self {
            transform,
            progress,
            eased: progress * progress * (3.0 - 2.0 * progress),
        }
    }

    pub(super) fn eased(&self) -> f64 {
        self.eased
    }

    /// The same strip, fully rolled up.
    pub(super) fn closed(&self) -> Self {
        Self::new(self.transform, 1.0)
    }

    /// Where a strip point is drawn at this progress.
    pub(super) fn point(&self, point: [f64; 2]) -> [f64; 2] {
        self.bend(point, self.annulus_radius(point[1]))
    }

    /// Like [`Self::point`], but ending at an explicit annulus radius. Overlay
    /// rays use this to collapse the strip's lower rail into the puncture.
    pub(super) fn bend(&self, point: [f64; 2], radius: f64) -> [f64; 2] {
        let ribbon = self.ribbon();
        let along = (self.stretch(point[0], ribbon.stretch) - ribbon.left) / ribbon.span - 0.5;
        let depth = self.blend(point[1], radius);
        let sweep = f64::from(self.transform.direction) * along;
        let (sin, cos) = ribbon.axis.sin_cos();
        // Position relative to the middle of the strip's center line.
        let bent = if self.progress <= FLAT {
            let across = sweep * ribbon.arc;
            [depth * cos - across * sin, depth * sin + across * cos]
        } else {
            let bend = ribbon.arc / (2.0 * PI * self.progress);
            let angle = ribbon.axis + sweep * 2.0 * PI * self.progress;
            [
                (bend + depth) * angle.cos() - bend * cos,
                (bend + depth) * angle.sin() - bend * sin,
            ]
        };
        [
            bent[0] + ribbon.middle * self.eased * cos + (1.0 - self.eased) * ribbon.center[0],
            bent[1] + ribbon.middle * self.eased * sin + (1.0 - self.eased) * ribbon.center[1],
        ]
    }

    /// The strip point drawn at `shown`, clamped to the reachable ribbon.
    pub(super) fn unroll(&self, shown: [f64; 2]) -> [f64; 2] {
        let ribbon = self.ribbon();
        let (sin, cos) = ribbon.axis.sin_cos();
        let x = shown[0] - ribbon.middle * self.eased * cos - (1.0 - self.eased) * ribbon.center[0];
        let y = shown[1] - ribbon.middle * self.eased * sin - (1.0 - self.eased) * ribbon.center[1];
        let direction = f64::from(self.transform.direction);
        let (along, depth) = if self.progress <= FLAT {
            (
                (y * cos - x * sin) * direction / ribbon.arc,
                x * cos + y * sin,
            )
        } else {
            let bend = ribbon.arc / (2.0 * PI * self.progress);
            let (dx, dy) = (x + bend * cos, y + bend * sin);
            let angle = (dy.atan2(dx) - ribbon.axis + PI).rem_euclid(2.0 * PI) - PI;
            (
                angle * direction / (2.0 * PI * self.progress),
                dx.hypot(dy) - bend,
            )
        };
        let stretched = ribbon.left + (along + 0.5).clamp(0.02, 0.98) * ribbon.span;
        [
            self.unstretch(stretched, ribbon.stretch),
            self.height_at(depth),
        ]
    }

    fn ribbon(&self) -> Ribbon {
        let transform = self.transform;
        let left = self.unstretch(transform.bounds.left, transform.external_stretch);
        let right = self.unstretch(transform.bounds.right, transform.external_stretch);
        let stretch = 1.0 + (transform.external_stretch - 1.0) * self.eased;
        let middle = 0.5 * (transform.r_in + transform.r_out);
        let stretched_left = self.stretch(left, stretch);
        Ribbon {
            stretch,
            left: stretched_left,
            span: (self.stretch(right, stretch) - stretched_left).max(1e-6),
            arc: (right - left).max(1e-6) * (1.0 - self.eased) + 2.0 * PI * middle * self.eased,
            middle,
            axis: transform.seam_angle_deg.to_radians() + f64::from(transform.direction) * PI,
            center: [0.5 * (left + right), self.center_height()],
        }
    }

    fn center_height(&self) -> f64 {
        0.5 * (self.transform.bounds.bottom + self.transform.bounds.top)
    }

    fn height(&self) -> f64 {
        (self.transform.bounds.top - self.transform.bounds.bottom).max(1e-6)
    }

    fn annulus_radius(&self, y: f64) -> f64 {
        self.transform
            .radius((y - self.transform.bounds.bottom) / self.height())
    }

    /// Signed distance from the ribbon's center line.
    fn blend(&self, y: f64, radius: f64) -> f64 {
        let middle = 0.5 * (self.transform.r_in + self.transform.r_out);
        (y - self.center_height()) * (1.0 - self.eased) + (radius - middle) * self.eased
    }

    /// Invert [`Self::blend`] on the annulus radius; it increases with `y`.
    fn height_at(&self, depth: f64) -> f64 {
        let bounds = &self.transform.bounds;
        let slack = RAIL_SLACK * self.height();
        let (mut low, mut high) = (bounds.bottom - slack, bounds.top + slack);
        for _ in 0..40 {
            let middle = 0.5 * (low + high);
            if self.blend(middle, self.annulus_radius(middle)) < depth {
                low = middle;
            } else {
                high = middle;
            }
        }
        0.5 * (low + high)
    }

    fn stretch(&self, x: f64, factor: f64) -> f64 {
        let (left, right) = (self.transform.x_core_left, self.transform.x_core_right);
        if x < left {
            left - factor * (left - x)
        } else if x > right {
            right + factor * (x - right)
        } else {
            x
        }
    }

    fn unstretch(&self, x: f64, factor: f64) -> f64 {
        self.stretch(x, 1.0 / factor)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::overlays::AnnulusOptions;

    fn transform() -> AnnulusTransform {
        let options = AnnulusOptions {
            root: Some("bottom".to_owned()),
            ..AnnulusOptions::canonical_conformal(2.4, 8.2)
        };
        AnnulusTransform::resolve(
            &[[-5.0, 1.0], [6.0, 1.0], [-2.0, -2.0], [2.5, 3.0]],
            &[[-2.0, -2.0], [2.5, 3.0]],
            &[-5.0],
            &[6.0],
            &[1.0, 1.0],
            &options,
        )
    }

    fn assert_close(actual: [f64; 2], expected: [f64; 2], tolerance: f64, context: &str) {
        let distance = (actual[0] - expected[0]).hypot(actual[1] - expected[1]);
        assert!(
            distance < tolerance,
            "{context}: {actual:?} != {expected:?}"
        );
    }

    const POINTS: [[f64; 2]; 5] = [
        [-4.0, 1.0],
        [-1.0, -1.5],
        [0.5, 0.0],
        [2.0, 2.5],
        [5.5, 1.0],
    ];

    #[test]
    fn the_roll_starts_flat_and_ends_on_the_annulus() {
        let transform = transform();
        for point in POINTS {
            assert_close(Roll::new(&transform, 0.0).point(point), point, 1e-9, "flat");
            assert_close(
                Roll::new(&transform, 1.0).point(point),
                transform.map_point(point),
                1e-9,
                "annulus",
            );
        }
    }

    #[test]
    fn the_roll_moves_continuously_and_unrolls_exactly() {
        let transform = transform();
        for point in POINTS {
            let mut previous = point;
            for step in 0..=400 {
                let roll = Roll::new(&transform, f64::from(step) / 400.0);
                let shown = roll.point(point);
                assert_close(shown, previous, 0.12, "one step");
                assert_close(roll.unroll(shown), point, 1e-6, "unroll");
                previous = shown;
            }
        }
    }

    #[test]
    fn both_strip_ends_meet_on_the_seam_ray() {
        let transform = transform();
        let roll = Roll::new(&transform, 1.0);
        let (left, right) = (roll.point([-5.0, 1.0]), roll.point([6.0, 1.0]));
        assert_close(left, right, 1e-9, "seam");
        assert!(left[0].abs() < 1e-9 && left[1] < 0.0, "{left:?}");
    }
}
