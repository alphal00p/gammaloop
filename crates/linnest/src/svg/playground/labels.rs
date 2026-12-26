//! Where the live view puts edge labels.
//!
//! The exported SVG searches many placements for all labels together. A live
//! frame has a few milliseconds, so it tries a few spots on either side of each
//! edge, in order of preference, and keeps the first that nothing else touches.
use kurbo::{flatten, BezPath, PathEl, Point, Rect, Vec2};

/// Deviation allowed when curves become the lines that labels avoid.
const FLATNESS: f64 = 0.03;

/// One label, with the centers its box may take, best first.
pub(super) struct Candidates {
    /// Index of the labelled edge in its frame.
    pub path: usize,
    /// Half the width and height of the label box.
    pub half: Vec2,
    pub centers: Vec<Point>,
}

impl Candidates {
    fn bounds(&self, center: Point) -> Rect {
        Rect::from_points(center - self.half, center + self.half)
    }
}

/// What labels should not cover: drawn edges, vertices and placed labels.
#[derive(Default)]
pub(super) struct Obstacles {
    curves: Vec<(Rect, Vec<Point>)>,
    boxes: Vec<Rect>,
}

impl Obstacles {
    pub(super) fn add_curve(&mut self, path: &BezPath) {
        let mut points = Vec::new();
        let mut bounds: Option<Rect> = None;
        flatten(path, FLATNESS, |element| {
            if let PathEl::MoveTo(point) | PathEl::LineTo(point) = element {
                let here = Rect::from_points(point, point);
                bounds = Some(bounds.map_or(here, |bounds| bounds.union(here)));
                points.push(point);
            }
        });
        if let Some(bounds) = bounds {
            self.curves.push((bounds, points));
        }
    }

    pub(super) fn add_box(&mut self, bounds: Rect) {
        self.boxes.push(bounds);
    }

    /// Number of obstacles that `bounds` touches.
    fn hits(&self, bounds: Rect) -> usize {
        let curves = self.curves.iter().filter(|(extent, points)| {
            bounds.overlaps(*extent)
                && points
                    .windows(2)
                    .any(|line| crosses(bounds, line[0], line[1]))
        });
        let boxes = self.boxes.iter().filter(|other| bounds.overlaps(**other));
        curves.count() + boxes.count()
    }

    /// Choose a center for every label. Labels with the fewest candidates go
    /// first, so that the others can avoid them.
    pub(super) fn place(mut self, mut labels: Vec<Candidates>) -> Vec<(Candidates, Point)> {
        labels.sort_by_key(|label| label.centers.len());
        labels
            .into_iter()
            .filter_map(|label| {
                let mut best: Option<(usize, Point)> = None;
                for &center in &label.centers {
                    if best.is_some_and(|(hits, _)| hits == 0) {
                        break;
                    }
                    let hits = self.hits(label.bounds(center));
                    if best.is_none_or(|(fewest, _)| hits < fewest) {
                        best = Some((hits, center));
                    }
                }
                let (_, center) = best?;
                self.boxes.push(label.bounds(center));
                Some((label, center))
            })
            .collect()
    }
}

/// Whether the line from `start` to `end` enters `bounds`.
fn crosses(bounds: Rect, start: Point, end: Point) -> bool {
    let along = end - start;
    let (mut enter, mut leave) = (0.0_f64, 1.0_f64);
    for (from, step, low, high) in [
        (start.x, along.x, bounds.x0, bounds.x1),
        (start.y, along.y, bounds.y0, bounds.y1),
    ] {
        if step.abs() < 1e-12 {
            if from < low || from > high {
                return false;
            }
            continue;
        }
        let (near, far) = ((low - from) / step, (high - from) / step);
        enter = enter.max(near.min(far));
        leave = leave.min(near.max(far));
    }
    enter <= leave
}

#[cfg(test)]
mod tests {
    use super::*;

    fn line(start: (f64, f64), end: (f64, f64)) -> BezPath {
        let mut path = BezPath::new();
        path.move_to(start);
        path.line_to(end);
        path
    }

    fn label(path: usize, centers: &[(f64, f64)]) -> Candidates {
        Candidates {
            path,
            half: Vec2::new(0.4, 0.2),
            centers: centers.iter().map(|&center| center.into()).collect(),
        }
    }

    #[test]
    fn lines_cross_boxes_only_where_they_pass() {
        let bounds = Rect::new(-1.0, -1.0, 1.0, 1.0);
        for (start, end, expected) in [
            ((-2.0, 0.0), (2.0, 0.0), true),
            ((0.0, 0.0), (0.1, 0.1), true),
            ((-2.0, 1.5), (2.0, 1.5), false),
            ((-3.0, 0.0), (-2.0, 0.0), false),
            ((-2.0, 0.0), (0.0, 2.5), false),
            ((-2.0, -0.5), (0.5, 2.0), true),
        ] {
            let actual = crosses(bounds, start.into(), end.into());
            assert_eq!(actual, expected, "{start:?} to {end:?}");
        }
    }

    #[test]
    fn labels_move_to_the_first_free_spot_and_avoid_each_other() {
        let mut obstacles = Obstacles::default();
        obstacles.add_curve(&line((-2.0, 1.0), (2.0, 1.0)));
        let placed = obstacles.place(vec![
            label(0, &[(0.0, 1.0), (0.0, 0.0), (0.0, -1.0)]),
            label(1, &[(0.2, 0.1)]),
        ]);
        let centers: Vec<_> = placed
            .iter()
            .map(|(label, center)| (label.path, *center))
            .collect();
        assert_eq!(
            centers,
            [(1, Point::new(0.2, 0.1)), (0, Point::new(0.0, -1.0))]
        );
    }

    #[test]
    fn crowded_labels_take_the_least_bad_spot() {
        let mut obstacles = Obstacles::default();
        obstacles.add_curve(&line((-2.0, 0.0), (2.0, 0.0)));
        obstacles.add_box(Rect::new(-1.0, -1.0, 1.0, 1.0));
        obstacles.add_box(Rect::new(-1.0, 1.5, 1.0, 3.0));
        let placed = obstacles.place(vec![label(0, &[(0.0, 0.0), (0.0, 2.0)])]);
        assert_eq!(placed[0].1, Point::new(0.0, 2.0));
    }
}
