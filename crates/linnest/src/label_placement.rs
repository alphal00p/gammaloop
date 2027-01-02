//! Numeric geometry for the Typst label-placement search.
//!
//! Keep the operation order in sync with CeTZ's matrix/vector arithmetic. Text
//! measurement and candidate enumeration remain in Typst; this batches the
//! per-candidate transforms, collision costs and search without changing positions,
//! costs, or tie-breaking. Typst certifies every acceptance decision by the search.
use serde::{de::Error, Deserialize, Deserializer, Serialize};
use std::array;
use std::cell::Cell;
use std::collections::{BTreeMap, VecDeque};

#[derive(Deserialize)]
struct Frame {
    point: [f64; 2],
    tangent: [f64; 2],
}
impl Frame {
    fn deserialize_batch<'de, D: Deserializer<'de>>(de: D) -> Result<Vec<Self>, D::Error> {
        match ciborium::Value::deserialize(de)? {
            ciborium::Value::Bytes(bytes) => {
                ciborium::de::from_reader(bytes.as_slice()).map_err(D::Error::custom)
            }
            value => value.deserialized().map_err(D::Error::custom),
        }
    }
}

#[derive(Deserialize)]
#[serde(transparent)]
struct Transform([[f64; 4]; 4]);

impl Transform {
    fn point(&self, [x, y]: [f64; 2]) -> [f64; 3] {
        if self.0
            == [
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]
        {
            return [x, y, 0.0];
        }
        std::array::from_fn(|i| {
            let [a, b, c, d] = self.0[i];
            a * x + b * y + c * 0.0 + d * 1.0
        })
    }
}

#[derive(Clone, Copy, Deserialize)]
struct Point(
    #[serde(deserialize_with = "crate::deserialize_f64")] f64,
    #[serde(deserialize_with = "crate::deserialize_f64")] f64,
);

impl Point {
    fn lerp(self, other: Self, at: f64) -> Self {
        Self(
            self.0 + (other.0 - self.0) * at,
            self.1 + (other.1 - self.1) * at,
        )
    }

    fn distance(self, other: Self) -> f64 {
        let x = self.0 - other.0;
        let y = self.1 - other.1;
        (x * x + y * y).sqrt()
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct CubicSegment {
    start: Point,
    control_start: Point,
    control_end: Point,
    end: Point,
}

impl CubicSegment {
    fn point(&self, at: f64) -> [f64; 2] {
        // Match Kurvst's Typst cubic-point de Casteljau evaluation exactly.
        let ab = self.start.lerp(self.control_start, at);
        let bc = self.control_start.lerp(self.control_end, at);
        let cd = self.control_end.lerp(self.end, at);
        let abc = ab.lerp(bc, at);
        let bcd = bc.lerp(cd, at);
        let Point(x, y) = abc.lerp(bcd, at);
        [x, y]
    }

    fn lines(&self, transform: &Transform, accuracy: f64) -> Vec<[[f64; 2]; 2]> {
        // Transform before testing flatness, retaining the Typst de Casteljau
        // operation order and depth cap. Push right first to emit left to right.
        let points =
            [self.start, self.control_start, self.control_end, self.end].map(|Point(x, y)| {
                let [x, y, _] = transform.point([x, y]);
                Point(x, y)
            });
        let mut pending = vec![(points, 0)];
        let mut lines = Vec::new();
        while let Some(([a, b, c, d], depth)) = pending.pop() {
            let chord = Point(d.0 - a.0, d.1 - a.1);
            let squared = chord.0 * chord.0 + chord.1 * chord.1;
            let distance = |point: Point| {
                let relative = Point(point.0 - a.0, point.1 - a.1);
                let at = if squared <= 1e-18 {
                    0.0
                } else {
                    ((relative.0 * chord.0 + relative.1 * chord.1) / squared).clamp(0.0, 1.0)
                };
                point.distance(a.lerp(d, at))
            };
            if distance(b).max(distance(c)) <= accuracy || depth >= 10 {
                lines.push([[a.0, a.1], [d.0, d.1]]);
            } else {
                let ab = a.lerp(b, 0.5);
                let bc = b.lerp(c, 0.5);
                let cd = c.lerp(d, 0.5);
                let abc = ab.lerp(bc, 0.5);
                let bcd = bc.lerp(cd, 0.5);
                let mid = abc.lerp(bcd, 0.5);
                pending.push(([mid, bcd, cd, d], depth + 1));
                pending.push(([a, ab, abc, mid], depth + 1));
            }
        }
        lines
    }
}

#[derive(Deserialize)]
struct PathLinesSpec {
    segments: Vec<CubicSegment>,
    transform: Transform,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    accuracy: f64,
}

impl PathLinesSpec {
    fn lines(&self) -> Vec<Vec<[[f64; 2]; 2]>> {
        self.segments
            .iter()
            .map(|segment| segment.lines(&self.transform, self.accuracy))
            .collect()
    }

    fn flattened(
        segments: &[CubicSegment],
        transform: &Transform,
        accuracy: f64,
    ) -> Vec<[Point; 2]> {
        segments
            .iter()
            .flat_map(|segment| segment.lines(transform, accuracy))
            .map(|line| line.map(|[x, y]| Point(x, y)))
            .collect()
    }
}

impl Point {
    // Keep returned records in their original dimensions; only collision math
    // projects canvas corners into the 2D plane.
    fn deserialize_quad<'de, D: Deserializer<'de>>(de: D) -> Result<Option<[Self; 4]>, D::Error> {
        use serde::de::{IgnoredAny, MapAccess, SeqAccess, Visitor};

        #[derive(Deserialize)]
        struct Coordinate(#[serde(deserialize_with = "crate::deserialize_f64")] f64);
        #[derive(Deserialize)]
        #[serde(field_identifier, rename_all = "lowercase")]
        enum Field {
            X,
            Y,
            #[serde(other)]
            Other,
        }
        struct Corner(Point);
        struct CornerVisitor;
        impl<'de> Visitor<'de> for CornerVisitor {
            type Value = Corner;

            fn expecting(&self, formatter: &mut std::fmt::Formatter) -> std::fmt::Result {
                formatter.write_str("a corner array with at least two coordinates or an x/y map")
            }

            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Corner, A::Error> {
                let x = seq.next_element::<Coordinate>()?.ok_or_else(|| {
                    A::Error::custom("label corners require at least two coordinates")
                })?;
                let y = seq.next_element::<Coordinate>()?.ok_or_else(|| {
                    A::Error::custom("label corners require at least two coordinates")
                })?;
                while seq.next_element::<IgnoredAny>()?.is_some() {}
                Ok(Corner(Point(x.0, y.0)))
            }

            fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Corner, A::Error> {
                let (mut x, mut y) = (None, None);
                while let Some(field) = map.next_key::<Field>()? {
                    match field {
                        Field::X => x = Some(map.next_value::<Coordinate>()?.0),
                        Field::Y => y = Some(map.next_value::<Coordinate>()?.0),
                        Field::Other => {
                            map.next_value::<IgnoredAny>()?;
                        }
                    }
                }
                Ok(Corner(Point(
                    x.ok_or_else(|| A::Error::missing_field("x"))?,
                    y.ok_or_else(|| A::Error::missing_field("y"))?,
                )))
            }
        }
        impl<'de> Deserialize<'de> for Corner {
            fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
                de.deserialize_any(CornerVisitor)
            }
        }
        Ok(Option::<[Corner; 4]>::deserialize(de)?.map(|corners| corners.map(|corner| corner.0)))
    }

    fn sub(self, other: Self) -> Self {
        Self(self.0 - other.0, self.1 - other.1)
    }

    fn dot(self, other: Self) -> f64 {
        self.0 * other.0 + self.1 * other.1
    }

    fn cross(self, other: Self) -> f64 {
        self.0 * other.1 - self.1 * other.0
    }

    fn scaled(self, factor: f64) -> Self {
        Self(self.0 * factor, self.1 * factor)
    }

    fn length(self) -> f64 {
        (self.0 * self.0 + self.1 * self.1).sqrt()
    }
}

#[derive(Deserialize)]
struct AttachmentSpec {
    initial: ciborium::Value,
    lines: Vec<[Point; 2]>,
    corners: [Point; 4],
    frame: Point,
    outward: Point,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    gap: f64,
}

impl AttachmentSpec {
    // Intersect the normal ray with the same finite capsule as the Typst
    // clearance calculation: its endpoint discs and straight rectangle.
    fn capsule(a: Point, b: Point, radius: f64) -> Option<(f64, f64)> {
        if a.0.min(b.0) > radius || a.0.max(b.0) < -radius {
            return None;
        }
        let mut low = f64::INFINITY;
        let mut high = f64::NEG_INFINITY;
        for point in [a, b] {
            if point.0.abs() <= radius {
                let reach = (radius * radius - point.0 * point.0).max(0.0).sqrt();
                low = low.min(point.1 - reach);
                high = high.max(point.1 + reach);
            }
        }
        let delta = b.sub(a);
        let length = delta.length();
        if length > 1e-12 {
            let along = delta.scaled(1.0 / length);
            let across = Point(-along.1, along.0);
            let mut bottom = f64::NEG_INFINITY;
            let mut top = f64::INFINITY;
            for (axis, minimum, maximum) in [(along, 0.0, length), (across, -radius, radius)] {
                let intercept = a.dot(axis);
                let slope = axis.1;
                if slope.abs() <= 1e-12 {
                    if -intercept < minimum || -intercept > maximum {
                        bottom = f64::INFINITY;
                        top = f64::NEG_INFINITY;
                        break;
                    }
                } else {
                    let first = (minimum + intercept) / slope;
                    let last = (maximum + intercept) / slope;
                    bottom = bottom.max(first.min(last));
                    top = top.min(first.max(last));
                }
            }
            if bottom <= top {
                low = low.min(bottom);
                high = high.max(top);
            }
        }
        (low <= high).then_some((low, high))
    }

    fn offset(&self) -> Option<f64> {
        Self::offset_over(
            &self.lines,
            &[],
            self.corners,
            self.frame,
            self.outward,
            self.gap,
        )
    }

    fn offset_over(
        primary: &[[Point; 2]],
        secondary: &[[Point; 2]],
        corners: [Point; 4],
        frame: Point,
        outward: Point,
        gap: f64,
    ) -> Option<f64> {
        let total_lines = primary.len() + secondary.len();
        if total_lines == 0 {
            return None;
        }
        let scale = outward.length();
        if scale <= 1e-9 {
            return None;
        }
        let normal = outward.scaled(1.0 / scale);
        let tangent = Point(-normal.1, normal.0);
        let project = |point: Point| Point(point.dot(tangent), point.dot(normal));
        let quad = [corners[0], corners[1], corners[3], corners[2]].map(project);
        let orientation = quad[1].sub(quad[0]).cross(quad[2].sub(quad[1]));
        let left = quad
            .iter()
            .map(|point| point.0)
            .fold(f64::INFINITY, f64::min);
        let right = quad
            .iter()
            .map(|point| point.0)
            .fold(f64::NEG_INFINITY, f64::max);
        let radius = gap * scale;
        let mut intervals = Vec::with_capacity(total_lines);
        for &[start, end] in primary.iter().chain(secondary.iter()) {
            let start = project(start.sub(frame));
            let end = project(end.sub(frame));
            if start.0.min(end.0) > right + radius || start.0.max(end.0) < left - radius {
                continue;
            }
            // Sweep the measured quad along this finite segment, preserving
            // boundary enumeration and the degenerate-quad cases.
            let first = quad.map(|corner| start.sub(corner));
            let last = quad.map(|corner| end.sub(corner));
            let delta = end.sub(start);
            let at_end: [bool; 4] = std::array::from_fn(|i| {
                first[(i + 1) % 4].sub(first[i]).cross(delta) * orientation < 0.0
            });
            let mut low = f64::INFINITY;
            let mut high = f64::NEG_INFINITY;
            for i in 0..4 {
                let next = (i + 1) % 4;
                let points = if at_end[i] { last } else { first };
                for boundary in [
                    Some((points[i], points[next])),
                    (orientation.abs() <= 1e-18).then_some((last[i], last[next])),
                    (at_end[i] != at_end[(i + 3) % 4] || orientation.abs() <= 1e-18)
                        .then_some((first[i], last[i])),
                ]
                .into_iter()
                .flatten()
                {
                    if let Some((bottom, top)) = Self::capsule(boundary.0, boundary.1, radius) {
                        low = low.min(bottom);
                        high = high.max(top);
                    }
                }
            }
            if low <= high {
                intervals.push((low, high));
            }
        }
        // Keep the connected collision interval touching the attachment frame.
        // A remote bend must not pull the label across an already clear gap.
        intervals.sort_by(|first, second| first.0.partial_cmp(&second.0).unwrap());
        let mut reach: f64 = 0.0;
        let mut attached = false;
        for (low, high) in intervals {
            if high < 0.0 {
                continue;
            }
            if low > reach + 1e-10 {
                break;
            }
            attached = true;
            reach = reach.max(high);
        }
        // Independent manual arrow/label shifts may put the finite arrow wholly
        // away from this ray; preserve the deliberate tangential placement.
        if attached {
            Some(reach / scale)
        } else {
            None
        }
    }
}

pub fn attachment_offset_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let spec: AttachmentSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid finite label attachment geometry: {error}"))?;
    let mut bytes = Vec::new();
    let offset = spec
        .offset()
        .map_or_else(|| spec.initial.clone(), ciborium::Value::Float);
    ciborium::ser::into_writer(&offset, &mut bytes).map_err(|error| error.to_string())?;
    Ok(bytes)
}

#[cfg(test)]
mod attachment_tests {
    use super::*;

    #[test]
    fn finite_attachment_clears_only_the_connected_carrier() {
        let mut spec = AttachmentSpec {
            initial: ciborium::Value::Integer(4.into()),
            lines: vec![[Point(-10.0, 0.0), Point(10.0, 0.0)]],
            corners: [
                Point(-1.0, 0.5),
                Point(1.0, 0.5),
                Point(-1.0, -0.5),
                Point(1.0, -0.5),
            ],
            frame: Point(0.0, 0.0),
            outward: Point(0.0, 1.0),
            gap: 0.2,
        };
        assert_eq!(spec.offset(), Some(0.7));
        spec.lines.push([Point(-10.0, 3.0), Point(10.0, 3.0)]);
        assert_eq!(spec.offset(), Some(0.7));
        spec.lines.remove(0);
        assert_eq!(spec.offset(), None);
        spec.lines = vec![[Point(4.0, 0.0), Point(5.0, 0.0)]];
        assert_eq!(spec.offset(), None);
    }

    #[test]
    fn finite_attachment_preserves_degenerate_and_scaled_clearance() {
        let mut spec = AttachmentSpec {
            initial: ciborium::Value::Integer(4.into()),
            lines: vec![[Point(0.0, 0.0), Point(0.0, 0.0)]],
            corners: [Point(0.0, 0.0); 4],
            frame: Point(0.0, 0.0),
            outward: Point(0.0, 2.0),
            gap: 0.2,
        };
        assert_eq!(spec.offset(), Some(0.2));
        spec.outward = Point(0.0, 0.0);
        assert_eq!(spec.offset(), None);
        spec.lines.clear();
        assert_eq!(spec.offset(), None);
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct ObstacleSpec {
    segments: Vec<CubicSegment>,
    transform: Transform,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    pad_x: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    pad_y: f64,
}

impl ObstacleSpec {
    fn boxes(&self) -> Vec<Bounds> {
        let mut boxes = Vec::with_capacity(self.segments.len() * 12);
        for segment in &self.segments {
            let mut start = self.transform.point(segment.point(0.0));
            for step in 1..=12 {
                let end = self.transform.point(segment.point(f64::from(step) / 12.0));
                boxes.push(Bounds {
                    left: start[0].min(end[0]) - self.pad_x,
                    right: start[0].max(end[0]) + self.pad_x,
                    bottom: start[1].min(end[1]) - self.pad_y,
                    top: start[1].max(end[1]) + self.pad_y,
                });
                start = end;
            }
        }
        boxes
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct CandidateSpec {
    #[serde(default)]
    attachment: Option<CandidateAttachment>,
    #[serde(default)]
    endpoint_direction: Option<Point>,
    #[serde(deserialize_with = "Frame::deserialize_batch")]
    frames: Vec<Frame>,
    positions: Vec<f64>,
    transform: Transform,
    origin: [f64; 3],
    corners: [[f64; 3]; 4],
    total: f64,
    preferred: f64,
    accuracy: f64,
    side: f64,
    preferred_side: f64,
    path_index: usize,
    path_shift: f64,
    gap: f64,
    #[serde(default)]
    bias: f64,
    #[serde(default)]
    avoid_arrow_edges: bool,
    #[serde(default)]
    tiers: Vec<GapTier>,
    /// Moves each box along its frame's tangent, forward for a positive value
    /// and backward for a negative one, until at `±1` its near side reaches
    /// the frame point: a half-edge label may then trail away from a crowded
    /// vertex instead of straddling its own point on the half.
    #[serde(default)]
    along: f64,
    clear_box: bool,
    fixed: bool,
}

#[derive(Clone, Copy, Deserialize)]
struct GapTier {
    #[serde(deserialize_with = "crate::deserialize_f64")]
    extra: f64,
    #[serde(default, deserialize_with = "crate::deserialize_f64")]
    bias: f64,
}

#[derive(Deserialize)]
struct CandidateAttachment {
    carrier: Vec<CubicSegment>,
    #[serde(deserialize_with = "CandidateAttachment::deserialize_paths")]
    paths: Vec<Vec<CubicSegment>>,
}
impl CandidateAttachment {
    fn deserialize_paths<'de, D: Deserializer<'de>>(
        de: D,
    ) -> Result<Vec<Vec<CubicSegment>>, D::Error> {
        match ciborium::Value::deserialize(de)? {
            ciborium::Value::Bytes(bytes) => {
                #[derive(Deserialize)]
                struct Layer {
                    segments: Vec<CubicSegment>,
                }
                let layers: Vec<Layer> =
                    ciborium::de::from_reader(bytes.as_slice()).map_err(D::Error::custom)?;
                Ok(layers.into_iter().map(|layer| layer.segments).collect())
            }
            value => value.deserialized().map_err(D::Error::custom),
        }
    }
}

#[derive(Clone, Copy, Debug, Deserialize, PartialEq, Serialize)]
struct Bounds {
    #[serde(deserialize_with = "crate::deserialize_f64")]
    left: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    right: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    bottom: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    top: f64,
}

impl Bounds {
    fn expanded(self, padding: f64) -> Self {
        Self {
            left: self.left - padding,
            right: self.right + padding,
            bottom: self.bottom - padding,
            top: self.top + padding,
        }
    }

    fn overlap(self, other: Self, padding: f64) -> f64 {
        let width = (self.right.min(other.right) - self.left.max(other.left) + padding).max(0.0);
        if width == 0.0 {
            return 0.0;
        }
        width * (self.top.min(other.top) - self.bottom.max(other.bottom) + padding).max(0.0)
    }

    /// Whether these bounds, padded by `padding`, meet `other`, touching
    /// included: unlike a zero [`Bounds::overlap`], a leader along a shared
    /// edge still counts as a hit (see [`Leader::length_inside`]).
    fn meets(self, other: Self, padding: f64) -> bool {
        self.right.min(other.right) - self.left.max(other.left) + padding >= 0.0
            && self.top.min(other.top) - self.bottom.max(other.bottom) + padding >= 0.0
    }

    fn union(self, other: Self) -> Self {
        Self {
            left: self.left.min(other.left),
            right: self.right.max(other.right),
            bottom: self.bottom.min(other.bottom),
            top: self.top.max(other.top),
        }
    }

    /// Where a half-edge label's leader from `anchor` toward the center of
    /// these (unpadded) label bounds meets them padded by [`LEADER_BOX_PAD`],
    /// as native SVG and draw.typ paint it. `None` when `anchor` lies inside
    /// that padded box or too close to it to leave a visible line (see
    /// [`LEADER_MAX_EXIT`]).
    fn leader_end(self, anchor: Point) -> Option<Point> {
        let center = Point(
            (self.left + self.right) / 2.0,
            (self.bottom + self.top) / 2.0,
        );
        let half = Point(
            (self.right - self.left) / 2.0 + LEADER_BOX_PAD,
            (self.top - self.bottom) / 2.0 + LEADER_BOX_PAD,
        );
        let delta = anchor.sub(center);
        // A zero component never reaches its sides: its ratio is infinite.
        let exit = (half.0 / delta.0.abs()).min(half.1 / delta.1.abs());
        (exit < LEADER_MAX_EXIT)
            .then_some(Point(center.0 + exit * delta.0, center.1 + exit * delta.1))
    }
}

#[derive(Deserialize)]
struct CollisionCandidate {
    bounds: Bounds,
    cost: ciborium::Value,
    #[serde(default, deserialize_with = "Point::deserialize_quad")]
    corners: Option<[Point; 4]>,
    #[serde(default, rename = "arrow-bounds")]
    arrow_bounds: Vec<Bounds>,
    #[serde(default, rename = "arrow-lines")]
    arrow_lines: Vec<[Point; 2]>,
    /// The candidate's point on its carrier, in canvas coordinates. Where its
    /// leader starts when its label has one; see [`LeaderSpec`].
    #[serde(default)]
    anchor: Option<Point>,
}

#[derive(Deserialize)]
struct StrokeLine {
    start: Point,
    end: Point,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    radius: f64,
}

impl StrokeLine {
    /// The stroke envelope tested by `edge_intersection`, with its exact roundings.
    fn extent(&self) -> Bounds {
        Bounds {
            left: self.start.0.min(self.end.0) - self.radius,
            right: self.start.0.max(self.end.0) + self.radius,
            bottom: self.start.1.min(self.end.1) - self.radius,
            top: self.start.1.max(self.end.1) + self.radius,
        }
    }
}

impl Bounds {
    fn is_finite(self) -> bool {
        [self.left, self.right, self.bottom, self.top]
            .iter()
            .all(|value| value.is_finite())
    }
}

/// Uniform grid over stroke extents. A line that passes the bounding test in
/// `edge_intersection` shares a cell with the query, because the cell index is
/// monotone in each coordinate. Ascending indices keep every sum unchanged.
struct LineGrid {
    origin: Point,
    cell: Point,
    side: usize,
    cells: Vec<Vec<usize>>,
    /// Lines with non-finite extents are visited by every query.
    always: Vec<usize>,
    count: usize,
}

impl LineGrid {
    fn new(lines: &[StrokeLine]) -> Self {
        let side = (lines.len() as f64).sqrt().ceil().max(1.0) as usize;
        let total = lines
            .iter()
            .map(StrokeLine::extent)
            .filter(|extent| extent.is_finite())
            .reduce(Bounds::union);
        let (origin, cell) = total.map_or((Point(0.0, 0.0), Point(1.0, 1.0)), |total| {
            let size = |span: f64| (span / side as f64).max(f64::MIN_POSITIVE);
            (
                Point(total.left, total.bottom),
                Point(
                    size(total.right - total.left),
                    size(total.top - total.bottom),
                ),
            )
        });
        let mut grid = Self {
            origin,
            cell,
            side,
            cells: vec![Vec::new(); side * side],
            always: Vec::new(),
            count: lines.len(),
        };
        for (index, line) in lines.iter().enumerate() {
            let extent = line.extent();
            if !extent.is_finite() {
                grid.always.push(index);
                continue;
            }
            let ([left, right], [bottom, top]) = grid.span(extent);
            for row in bottom..=top {
                for column in left..=right {
                    grid.cells[row * side + column].push(index);
                }
            }
        }
        grid
    }

    fn span(&self, bounds: Bounds) -> ([usize; 2], [usize; 2]) {
        let index = |value: f64, origin: f64, size: f64| {
            (((value - origin) / size).floor().max(0.0) as usize).min(self.side - 1)
        };
        (
            [bounds.left, bounds.right].map(|x| index(x, self.origin.0, self.cell.0)),
            [bounds.bottom, bounds.top].map(|y| index(y, self.origin.1, self.cell.1)),
        )
    }

    /// Ascending indices of every line whose extent may meet `bounds`.
    fn near_into(&self, bounds: Bounds, scratch: &mut Vec<usize>) {
        scratch.clear();
        if !bounds.is_finite() {
            scratch.extend(0..self.count);
            return;
        }
        let ([left, right], [bottom, top]) = self.span(bounds);
        scratch.extend_from_slice(&self.always);
        for row in bottom..=top {
            for column in left..=right {
                scratch.extend_from_slice(&self.cells[row * self.side + column]);
            }
        }
        scratch.sort_unstable();
        scratch.dedup();
    }
}

fn point_to_segment_distance(point: Point, start: Point, end: Point) -> f64 {
    let delta = end.sub(start);
    let len2 = delta.dot(delta);
    let t = if len2 <= 1e-18 {
        0.0
    } else {
        (point.sub(start).dot(delta) / len2).clamp(0.0, 1.0)
    };
    point.distance(start.lerp(end, t))
}

fn segment_distance(a1: Point, a2: Point, b1: Point, b2: Point) -> f64 {
    let d1 = a2.sub(a1);
    let d2 = b2.sub(b1);
    let o1 = d1.cross(b1.sub(a1));
    let o2 = d1.cross(b2.sub(a1));
    let o3 = d2.cross(a1.sub(b1));
    let o4 = d2.cross(a2.sub(b1));
    if ((o1 > 0.0 && o2 < 0.0) || (o1 < 0.0 && o2 > 0.0))
        && ((o3 > 0.0 && o4 < 0.0) || (o3 < 0.0 && o4 > 0.0))
    {
        return 0.0;
    }
    point_to_segment_distance(a1, b1, b2)
        .min(point_to_segment_distance(a2, b1, b2))
        .min(point_to_segment_distance(b1, a1, a2))
        .min(point_to_segment_distance(b2, a1, a2))
}

/// Clearance, in drawing units (1.08pt), between a half-edge label leader's
/// end and its label box: past the 0.275pt round cap of the 0.55pt hairline,
/// it leaves about 0.8pt of white space before the label. draw.typ's
/// `_half-edge-leader.pad` matches it.
pub(crate) const LEADER_BOX_PAD: f64 = 0.08;
/// The largest fraction of the way from a label's center to its anchor at
/// which a leader may end: a shorter remainder leaves no visible line.
/// draw.typ's `_half-edge-leader.max-exit` matches it.
const LEADER_MAX_EXIT: f64 = 0.96;
/// The cost of a leader entering another label's padded box: a fixed hit, as
/// much as two labels covering each other entirely, so that the search
/// avoids any cut, plus [`LEADER_LABEL_DEPTH`] per box size of leader inside
/// the box.
const LEADER_LABEL_HIT: f64 = 4.0;
/// The cost per box size, its smaller side, of a leader inside another label.
const LEADER_LABEL_DEPTH: f64 = 4.0;
/// The cost of two leaders crossing: below [`LEADER_LABEL_HIT`], so leaders
/// rather cross than cut a label, and untangle where the labels have room.
const LEADER_CROSSING: f64 = 0.5;
/// The cost of a label with a leader whose padded box meets another label's.
/// The pairwise overlap cost alone grows with the overlap from the near
/// misses that its clearance padding penalizes, so it would trade a cut for a
/// half-covered label. Above a cut, this keeps the labels apart first; the
/// leader then steps its label out where neither fits.
///
/// A label with a leader pays it as well for each obstacle that covers any of
/// its text, since nodes are painted over labels: the label then steps out to
/// open space rather than keep a cheaper place partly behind a node.
const LEADER_LABEL_OVERLAP: f64 = 16.0;
/// The most labels that settle to make way for one move of a crowded label,
/// which bounds that search on large graphs.
const MAKE_WAY_RIPPLE: usize = 8;

/// A half-edge label's leader in the collision search: the segment its label
/// paints from the `start` anchor on the labelled half to the `end` where it
/// meets the label's padded box ([`Bounds::leader_end`]). Too short to paint
/// a line, it is only the anchor's dot, with `end` at `start`. It stops
/// outside its own label, which it therefore never cuts.
#[derive(Clone, Copy)]
struct Leader {
    start: Point,
    end: Point,
}

impl Leader {
    fn new(anchor: Point, label: Bounds) -> Self {
        Self {
            start: anchor,
            end: label.leader_end(anchor).unwrap_or(anchor),
        }
    }

    fn extent(self) -> Bounds {
        Bounds {
            left: self.start.0.min(self.end.0),
            right: self.start.0.max(self.end.0),
            bottom: self.start.1.min(self.end.1),
            top: self.start.1.max(self.end.1),
        }
    }

    /// The length of this leader inside `bounds`, or `None` when it misses
    /// them. A dot is inside, with length zero, when its anchor is.
    fn length_inside(self, bounds: Bounds) -> Option<f64> {
        let delta = self.end.sub(self.start);
        let mut low: f64 = 0.0;
        let mut high: f64 = 1.0;
        for (start, delta, min, max) in [
            (self.start.0, delta.0, bounds.left, bounds.right),
            (self.start.1, delta.1, bounds.bottom, bounds.top),
        ] {
            if delta == 0.0 {
                if start < min || start > max {
                    return None;
                }
            } else {
                let [from, to] = [min, max].map(|side| (side - start) / delta);
                low = low.max(from.min(to));
                high = high.min(from.max(to));
            }
        }
        (low <= high).then(|| (high - low) * delta.length())
    }

    /// The cost of this leader entering the padded `label` box: see
    /// [`LEADER_LABEL_HIT`] and [`LEADER_LABEL_DEPTH`].
    fn label_cost(self, label: Bounds) -> f64 {
        self.length_inside(label).map_or(0.0, |inside| {
            let size = (label.right - label.left).min(label.top - label.bottom);
            LEADER_LABEL_HIT + LEADER_LABEL_DEPTH * inside / size.max(1e-9)
        })
    }

    /// Whether this leader and `other` properly cross: the ends of each lie
    /// strictly on opposite sides of the other. Dots and touching or
    /// collinear leaders never cross.
    fn crosses(self, other: Self) -> bool {
        let side = |from: Point, to: Point, point: Point| to.sub(from).cross(point.sub(from));
        let opposite = |a: f64, b: f64| (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0);
        opposite(
            side(self.start, self.end, other.start),
            side(self.start, self.end, other.end),
        ) && opposite(
            side(other.start, other.end, self.start),
            side(other.start, other.end, self.end),
        )
    }
}

impl CollisionCandidate {
    fn text_edge_intersection(
        &self,
        lines: &[StrokeLine],
        grid: &LineGrid,
        scratch: &mut Vec<usize>,
    ) -> Cost {
        if lines.is_empty() {
            return Cost::Integer(0);
        }
        let Some(corners) = self.corners else {
            return Cost::Integer(0);
        };
        let origin = corners[0];
        let x = corners[1].sub(origin);
        let y = corners[2].sub(origin);
        let determinant = x.cross(y);
        if determinant.abs() < 1e-12 {
            return Cost::Integer(0);
        }
        let width = x.length();
        let height = y.length();
        let local = |point: Point| {
            let delta = point.sub(origin);
            [delta.cross(y) / determinant, x.cross(delta) / determinant]
        };
        grid.near_into(self.bounds, scratch);
        let mut length = 0.0;
        let bounds = self.bounds;
        for &index in scratch.iter() {
            let line = &lines[index];
            if line.start.0.max(line.end.0) + line.radius < bounds.left
                || line.start.0.min(line.end.0) - line.radius > bounds.right
                || line.start.1.max(line.end.1) + line.radius < bounds.bottom
                || line.start.1.min(line.end.1) - line.radius > bounds.top
            {
                continue;
            }
            let a = local(line.start);
            let b = local(line.end);
            let mut low: f64 = 0.0;
            let mut high: f64 = 1.0;
            for axis in 0..2 {
                // The inverse transform's row norm also handles sheared canvases.
                let padding =
                    line.radius * (if axis == 0 { height } else { width }) / determinant.abs();
                let delta = b[axis] - a[axis];
                if delta.abs() < 1e-12 {
                    if a[axis] < -padding || a[axis] > 1.0 + padding {
                        high = -1.0;
                        break;
                    }
                } else {
                    let from = (-padding - a[axis]) / delta;
                    let to = (1.0 + padding - a[axis]) / delta;
                    low = low.max(from.min(to));
                    high = high.min(from.max(to));
                }
            }
            length += (high - low).max(0.0) * line.start.distance(line.end);
        }
        Cost::Float(6.0 * length / width.min(height).max(1e-9))
    }

    fn arrow_edge_intersection(
        arrow_lines: &[[Point; 2]],
        lines: &[StrokeLine],
        grid: &LineGrid,
        scratch: &mut Vec<usize>,
    ) -> f64 {
        if lines.is_empty() || arrow_lines.is_empty() {
            return 0.0;
        }
        const ARROW_PAD: f64 = 0.04;
        let mut arrow_bounds = Bounds {
            left: f64::INFINITY,
            right: f64::NEG_INFINITY,
            bottom: f64::INFINITY,
            top: f64::NEG_INFINITY,
        };
        for &[a1, a2] in arrow_lines {
            arrow_bounds.left = arrow_bounds.left.min(a1.0.min(a2.0));
            arrow_bounds.right = arrow_bounds.right.max(a1.0.max(a2.0));
            arrow_bounds.bottom = arrow_bounds.bottom.min(a1.1.min(a2.1));
            arrow_bounds.top = arrow_bounds.top.max(a1.1.max(a2.1));
        }
        grid.near_into(arrow_bounds.expanded(ARROW_PAD), scratch);
        if scratch.is_empty() {
            return 0.0;
        }
        let mut total_arrow_len = 0.0;
        let mut overlap_len = 0.0;
        let mut max_severity: f64 = 0.0;
        for &[a1, a2] in arrow_lines {
            let seg_len = a1.distance(a2);
            total_arrow_len += seg_len;
            let seg_left = a1.0.min(a2.0) - ARROW_PAD;
            let seg_right = a1.0.max(a2.0) + ARROW_PAD;
            let seg_bottom = a1.1.min(a2.1) - ARROW_PAD;
            let seg_top = a1.1.max(a2.1) + ARROW_PAD;
            let mut seg_severity: f64 = 0.0;
            for &index in scratch.iter() {
                let line = &lines[index];
                if line.start.0.max(line.end.0) + line.radius < seg_left
                    || line.start.0.min(line.end.0) - line.radius > seg_right
                    || line.start.1.max(line.end.1) + line.radius < seg_bottom
                    || line.start.1.min(line.end.1) - line.radius > seg_top
                {
                    continue;
                }
                let threshold = (line.radius + ARROW_PAD).max(1e-9);
                let dist = segment_distance(a1, a2, line.start, line.end);
                if dist < threshold {
                    seg_severity = seg_severity.max(1.0 - dist / threshold);
                }
            }
            if seg_severity > 0.0 {
                max_severity = max_severity.max(seg_severity);
                overlap_len += seg_severity * seg_len;
            }
        }
        if max_severity > 0.0 {
            1.5 * max_severity + 2.5 * (overlap_len / total_arrow_len.max(1e-9))
        } else {
            0.0
        }
    }

    fn edge_intersection(
        &self,
        lines: &[StrokeLine],
        grid: &LineGrid,
        scratch: &mut Vec<usize>,
    ) -> Cost {
        let text_cost = self.text_edge_intersection(lines, grid, scratch);
        let arrow_cost = Self::arrow_edge_intersection(&self.arrow_lines, lines, grid, scratch);
        if arrow_cost > 0.0 {
            Cost::Float(text_cost.float() + arrow_cost)
        } else {
            text_cost
        }
    }
}

/// Native batches retain typed geometry until selection. Expanded custom
/// records remain opaque so their extra fields and corner representations survive.
enum CandidateRecords {
    Expanded(Vec<ciborium::Value>),
    Packed(Vec<PackedCandidate>),
}

struct PackedCandidate {
    geometry: Candidate,
    at: ciborium::Value,
    side: ciborium::Value,
    path_index: usize,
    footprint: ciborium::Value,
    arrow_bounds: Vec<Bounds>,
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct CandidateBatch {
    candidates: ciborium::Value,
    positions: Vec<ciborium::Value>,
    side: ciborium::Value,
    path_index: usize,
}
#[derive(Deserialize)]
struct PackedCandidates {
    batches: Vec<CandidateBatch>,
    #[serde(default)]
    footprints: Option<ciborium::Value>,
    #[serde(default)]
    interleave: bool,
}
impl CandidateRecords {
    fn from_value(value: ciborium::Value) -> Result<Self, String> {
        use ciborium::Value;
        if let Value::Array(records) = value {
            if records
                .iter()
                .any(|record| !matches!(record, Value::Map(_)))
            {
                return Err("label candidates must be dictionaries".to_owned());
            }
            return Ok(Self::Expanded(records));
        }
        let packed: PackedCandidates = value.deserialized().map_err(|e| e.to_string())?;
        let footprints = match packed.footprints {
            Some(Value::Bytes(bytes)) => Some(
                ciborium::de::from_reader::<Value, _>(bytes.as_slice())
                    .map_err(|e| format!("Invalid packed label footprints: {e}"))?,
            ),
            value => value,
        };
        let footprints = footprints
            .map(|value| match value {
                Value::Array(values) => Ok(values),
                _ => Err("label footprints must be an array".to_owned()),
            })
            .transpose()?;
        let expected: usize = packed
            .batches
            .iter()
            .map(|batch| batch.positions.len())
            .sum();
        if footprints
            .as_ref()
            .is_some_and(|values| values.len() != expected)
        {
            return Err("label footprints and candidates must have equal lengths".to_owned());
        }
        let mut footprints = footprints.unwrap_or_default().into_iter();
        let mut batches = Vec::with_capacity(packed.batches.len());
        for batch in packed.batches {
            let candidates: Vec<Candidate> = match batch.candidates {
                Value::Bytes(bytes) => ciborium::de::from_reader(bytes.as_slice())
                    .map_err(|e| format!("Invalid packed label candidates: {e}"))?,
                value => value.deserialized().map_err(|e| e.to_string())?,
            };
            if candidates.len() != batch.positions.len() {
                return Err(
                    "label candidate batch and positions must have equal lengths".to_owned(),
                );
            }
            Cost::from_value(&batch.side)?;
            let records = candidates
                .into_iter()
                .zip(batch.positions)
                .map(|(candidate, at)| {
                    Cost::from_value(&at)?;
                    let footprint = footprints
                        .next()
                        .unwrap_or_else(|| Value::Array(Vec::new()));
                    // Validate while retaining the original footprint numeric types.
                    let arrow_bounds = footprint
                        .deserialized::<Vec<Bounds>>()
                        .map_err(|e| e.to_string())?;
                    Ok(PackedCandidate {
                        geometry: candidate,
                        at,
                        side: batch.side.clone(),
                        path_index: batch.path_index,
                        footprint,
                        arrow_bounds,
                    })
                })
                .collect::<Result<Vec<_>, String>>()?;
            batches.push(records);
        }
        let records = if packed.interleave {
            // Consecutive `(left, right)` batches alternate sides, as native
            // SVG does for the base candidates and then for each gap tier.
            let (pairs, unpaired) = batches.as_chunks::<2>();
            if !unpaired.is_empty() || pairs.iter().any(|[left, right]| left.len() != right.len()) {
                return Err(
                    "interleaving requires pairs of equally sized candidate batches".to_owned(),
                );
            }
            let mut batches = batches.into_iter();
            let mut records = Vec::with_capacity(expected);
            while let (Some(left), Some(right)) = (batches.next(), batches.next()) {
                records.extend(left.into_iter().zip(right).flat_map(|(a, b)| [a, b]));
            }
            records
        } else {
            batches.into_iter().flatten().collect()
        };
        Ok(Self::Packed(records))
    }

    fn len(&self) -> usize {
        match self {
            Self::Expanded(records) => records.len(),
            Self::Packed(records) => records.len(),
        }
    }

    /// The numeric search view of these candidates. Each keeps its `anchor`
    /// only for a label with a `leader`, which may also fix one anchor for all.
    fn collision_candidates(
        &self,
        leader: Option<&LeaderSpec>,
    ) -> Result<Vec<CollisionCandidate>, String> {
        let mut candidates: Vec<CollisionCandidate> = match self {
            Self::Expanded(records) => records
                .iter()
                .map(|record| {
                    record
                        .deserialized()
                        .map_err(|error| format!("Invalid label collision candidate: {error}"))
                })
                .collect::<Result<_, _>>()?,
            Self::Packed(records) => records
                .iter()
                .map(|record| CollisionCandidate {
                    bounds: record.geometry.bounds,
                    cost: ciborium::Value::Float(record.geometry.cost),
                    corners: Some(record.geometry.corners.map(|[x, y, _]| Point(x, y))),
                    arrow_bounds: record.arrow_bounds.clone(),
                    arrow_lines: record
                        .geometry
                        .arrow_lines
                        .iter()
                        .map(|&[[x0, y0], [x1, y1]]| [Point(x0, y0), Point(x1, y1)])
                        .collect(),
                    anchor: record.geometry.anchor.map(|[x, y]| Point(x, y)),
                })
                .collect(),
        };
        for candidate in &mut candidates {
            candidate.anchor = match leader {
                None => None,
                Some(LeaderSpec {
                    anchor: Some(anchor),
                }) => Some(*anchor),
                Some(LeaderSpec { anchor: None }) => {
                    Some(candidate.anchor.ok_or(MISSING_LEADER_ANCHOR)?)
                }
            };
        }
        Ok(candidates)
    }

    /// Checks that every candidate carries the `anchor` a sliding `leader`,
    /// one without a fixed anchor, starts at. Records without a leader, or
    /// with a fixed leader anchor, need none. Unlike
    /// [`Self::collision_candidates`], this reads no other collision field, so
    /// fixed selection still accepts records that only paint.
    fn require_leader_anchors(&self, leader: Option<&LeaderSpec>) -> Result<(), String> {
        #[derive(Deserialize)]
        struct Anchored {
            #[serde(default)]
            anchor: Option<Point>,
        }
        if !matches!(leader, Some(LeaderSpec { anchor: None })) {
            return Ok(());
        }
        let anchored = match self {
            Self::Expanded(records) => records.iter().try_fold(true, |all, record| {
                record
                    .deserialized::<Anchored>()
                    .map(|record| all && record.anchor.is_some())
                    .map_err(|error| format!("Invalid label collision candidate: {error}"))
            })?,
            Self::Packed(records) => records
                .iter()
                .all(|record| record.geometry.anchor.is_some()),
        };
        anchored
            .then_some(())
            .ok_or_else(|| MISSING_LEADER_ANCHOR.to_owned())
    }

    fn selected(
        &self,
        index: usize,
        cost: Option<&ciborium::Value>,
    ) -> Result<ciborium::Value, String> {
        let mut record = match self {
            Self::Expanded(records) => records[index].clone(),
            Self::Packed(records) => {
                let record = &records[index];
                record.geometry.record(
                    record.at.clone(),
                    record.side.clone(),
                    record.path_index,
                    record.footprint.clone(),
                )?
            }
        };
        if let Some(cost) = cost {
            // A real search has already required the numeric cost field.
            record
                .as_map_mut()
                .unwrap()
                .iter_mut()
                .find(|(key, _)| key.as_text() == Some("cost"))
                .unwrap()
                .1 = cost.clone();
        }
        Ok(record)
    }
}
impl<'de> Deserialize<'de> for CandidateRecords {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        Self::from_value(ciborium::Value::deserialize(de)?).map_err(D::Error::custom)
    }
}

/// The error for a sliding leader's candidate without its own `anchor`.
const MISSING_LEADER_ANCHOR: &str = "label leader candidates must have an anchor";

/// A half-edge label's leader, the optional `leader` of a search placement:
/// every candidate then paints a leader from its anchor toward its box (see
/// [`Leader`]), which no other label should cover and no other leader cross.
/// Without a fixed `anchor`, each candidate's own `anchor`, its point on the
/// carrier, starts the leader.
#[derive(Deserialize)]
struct LeaderSpec {
    /// One anchor for every candidate, in canvas coordinates, such as that of
    /// a label pinned off its half.
    #[serde(default)]
    anchor: Option<Point>,
}

struct CollisionLabel {
    candidates: Vec<CollisionCandidate>,
    records: CandidateRecords,
    edge: Option<ciborium::Value>,
    /// This label's own extra box padding; `None` uses the search's
    /// `label-padding`. Small annotations, such as half-edge labels, pad less.
    label_padding: Option<f64>,
    leader: Option<LeaderSpec>,
}
impl<'de> Deserialize<'de> for CollisionLabel {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(rename_all = "kebab-case")]
        struct Input {
            candidates: CandidateRecords,
            edge: Option<ciborium::Value>,
            #[serde(default)]
            label_padding: Option<f64>,
            #[serde(default)]
            leader: Option<LeaderSpec>,
        }
        let Input {
            candidates: records,
            edge,
            label_padding,
            leader,
        } = Input::deserialize(de)?;
        // The all-singleton helper returns records unchanged, even when no
        // collision fields exist. Build the numeric view only for a real search.
        let candidates = Vec::new();
        Ok(Self {
            candidates,
            records,
            edge,
            label_padding,
            leader,
        })
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct Obstacle {
    #[serde(flatten)]
    bounds: Bounds,
    edge: Option<ciborium::Value>,
    #[serde(default)]
    self_loop: bool,
}

impl Obstacle {
    fn belongs_to(&self, label: &CollisionLabel) -> bool {
        use ciborium::Value::{Float, Integer};
        match (&self.edge, &label.edge) {
            (_, None) => false,
            // Typst compares integer and float identifiers numerically.
            (Some(Integer(left)), Some(Float(right)))
            | (Some(Float(right)), Some(Integer(left))) => i128::from(*left) as f64 == *right,
            (left, right) => left == right,
        }
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct CollisionSpec {
    #[serde(default)]
    fixed: bool,
    #[serde(default)]
    edge_lines: Vec<StrokeLine>,
    placements: Vec<CollisionLabel>,
    obstacles: Vec<Obstacle>,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    label_padding: f64,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    obstacle_padding: f64,
    #[serde(default)]
    fixed_arrows: Vec<Bounds>,
    #[serde(default)]
    coordinated: bool,
}

struct CollisionGeometry {
    pair_padding: f64,
    pair_envelopes: Vec<Vec<Option<Bounds>>>,
    pair_offsets: Vec<usize>,
    pair_cost_cache: Vec<Cell<(usize, usize, usize, f64)>>,
    boxes: Vec<Vec<Bounds>>,
    areas: Vec<Vec<f64>>,
    /// Per label, the union of its candidates' footprints: boxes, leaders and
    /// arrows.
    extents: Vec<Bounds>,
    costs: Vec<Vec<ciborium::Value>>,
    arrows: Vec<Vec<Vec<Bounds>>>,
    /// Per label and candidate, the half-edge leader it paints, if any.
    leaders: Vec<Vec<Option<Leader>>>,
    coordinated: bool,
}

#[derive(Clone, Copy)]
enum Cost {
    Integer(i64),
    Float(f64),
}

impl Cost {
    fn from_value(value: &ciborium::Value) -> Result<Self, String> {
        match value {
            ciborium::Value::Integer(value) => i64::try_from(*value)
                .map(Self::Integer)
                .map_err(|_| "label costs exceed the Typst integer range".to_owned()),
            ciborium::Value::Float(value) => Ok(Self::Float(*value)),
            _ => Err("label candidate costs must be numbers".to_owned()),
        }
    }

    fn value(self) -> ciborium::Value {
        match self {
            Self::Integer(value) => ciborium::Value::Integer(value.into()),
            Self::Float(value) => ciborium::Value::Float(value),
        }
    }

    fn float(self) -> f64 {
        match self {
            Self::Integer(value) => value as f64,
            Self::Float(value) => value,
        }
    }

    fn add(self, other: Self) -> Result<Self, String> {
        match (self, other) {
            (Self::Integer(left), Self::Integer(right)) => left
                .checked_add(right)
                .map(Self::Integer)
                .ok_or_else(|| "label search integer overflow".to_owned()),
            _ => Ok(Self::Float(self.float() + other.float())),
        }
    }

    fn subtract(self, other: Self) -> Result<Self, String> {
        match (self, other) {
            (Self::Integer(left), Self::Integer(right)) => left
                .checked_sub(right)
                .map(Self::Integer)
                .ok_or_else(|| "label search integer overflow".to_owned()),
            _ => Ok(Self::Float(self.float() - other.float())),
        }
    }
}

#[derive(Deserialize)]
#[serde(rename_all = "kebab-case")]
struct SearchMath {
    temperatures: Vec<f64>,
    exponentials: Vec<(f64, f64)>,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    pair_padding: f64,
}

#[derive(Serialize)]
struct SearchResult {
    choices: Vec<usize>,
    costs: Vec<ciborium::Value>,
    missing: Vec<ExponentialCheck>,
    selected: Vec<ciborium::Value>,
}

#[derive(Serialize)]
struct ExponentialCheck {
    argument: f64,
    lower: Option<f64>,
    upper: Option<f64>,
    #[serde(skip)]
    probability: f64,
}

impl ExponentialCheck {
    fn new(argument: f64) -> Self {
        Self {
            argument,
            lower: None,
            upper: None,
            probability: argument.exp(),
        }
    }

    fn accept(&mut self, threshold: f64) -> bool {
        let accept = threshold < self.probability;
        if accept {
            self.lower = Some(self.lower.map_or(threshold, |lower| lower.max(threshold)));
        } else {
            self.upper = Some(self.upper.map_or(threshold, |upper| upper.min(threshold)));
        }
        accept
    }
}

impl CollisionGeometry {
    fn new(pair_padding: f64, coordinated: bool, labels: usize) -> Self {
        Self {
            pair_padding,
            pair_envelopes: Vec::new(),
            pair_offsets: Vec::new(),
            pair_cost_cache: Vec::new(),
            boxes: Vec::with_capacity(labels),
            areas: Vec::with_capacity(labels),
            extents: Vec::new(),
            costs: Vec::with_capacity(labels),
            arrows: Vec::with_capacity(labels),
            leaders: Vec::with_capacity(labels),
            coordinated,
        }
    }

    /// A candidate's padded box with its leader: all its pairwise geometry
    /// apart from its arrows.
    fn reach(&self, label: usize, choice: usize) -> Bounds {
        let bounds = self.boxes[label][choice];
        self.leaders[label][choice].map_or(bounds, |leader| bounds.union(leader.extent()))
    }

    /// A candidate's [`Self::reach`] with its arrows: everything its pair
    /// costs can touch. An arrow with a NaN side, which a union would drop,
    /// reaches everywhere.
    fn footprint(&self, label: usize, choice: usize) -> Bounds {
        const EVERYWHERE: Bounds = Bounds {
            left: f64::NEG_INFINITY,
            right: f64::INFINITY,
            bottom: f64::NEG_INFINITY,
            top: f64::INFINITY,
        };
        self.arrows[label][choice]
            .iter()
            .fold(self.reach(label, choice), |all, &arrow| {
                let sides = [arrow.left, arrow.right, arrow.bottom, arrow.top];
                if sides.iter().any(|side| side.is_nan()) {
                    EVERYWHERE
                } else {
                    all.union(arrow)
                }
            })
    }

    /// Index the pair search once every label's candidates are pushed: the
    /// label extents, the candidates' pair envelopes and the pair cost cache.
    fn index_pairs(&mut self) {
        self.extents = (0..self.boxes.len())
            .map(|label| {
                (0..self.boxes[label].len())
                    .map(|choice| self.footprint(label, choice))
                    .reduce(Bounds::union)
                    .expect("labels have at least one candidate")
            })
            .collect();
        // Build envelopes only where the original area/division arithmetic is
        // finite. Nonfinite geometry keeps the original per-piece evaluation.
        let finite = |b: &Bounds| {
            [b.left, b.right, b.bottom, b.top]
                .iter()
                .all(|v| v.is_finite())
                && ((b.right - b.left) * (b.top - b.bottom)).is_finite()
        };
        self.pair_envelopes = (0..self.boxes.len())
            .map(|i| {
                (0..self.boxes[i].len())
                    .map(|c| {
                        let reach = self.reach(i, c);
                        (finite(&reach)
                            && self.areas[i][c].is_finite()
                            && self.arrows[i][c].iter().all(finite))
                        .then(|| {
                            self.arrows[i][c]
                                .iter()
                                .fold(reach, |all, &arrow| all.union(arrow))
                        })
                    })
                    .collect()
            })
            .collect();
        let mut candidates = 0;
        self.pair_offsets = self
            .boxes
            .iter()
            .map(|boxes| {
                let offset = candidates;
                candidates += boxes.len();
                offset
            })
            .collect();
        // Bound cache memory independently of graph/candidate counts. The
        // wrapping slot calculation remains safe because hits compare full keys.
        let capacity = candidates
            .saturating_mul(self.boxes.len())
            .clamp(1, 65_536)
            .next_power_of_two();
        self.pair_cost_cache = (0..capacity)
            .map(|_| Cell::new((usize::MAX, usize::MAX, usize::MAX, 0.0)))
            .collect();
    }

    fn pair_cost(&self, i: usize, choice: usize, j: usize, other: usize, padding: f64) -> f64 {
        // Keep the most recent partner choice for each (candidate, label).
        // Costs are directional: reversing the operands changes addition order.
        // Colliding slots only evict work; all three indices certify a hit.
        if padding.to_bits() != self.pair_padding.to_bits() {
            return self.compute_pair_cost(i, choice, j, other, padding);
        }
        let candidate = self.pair_offsets[i] + choice;
        let index = candidate.wrapping_mul(self.boxes.len()).wrapping_add(j)
            & (self.pair_cost_cache.len() - 1);
        let entry = &self.pair_cost_cache[index];
        let cached = entry.get();
        if (cached.0, cached.1, cached.2) == (candidate, j, other) {
            return cached.3;
        }
        // Finite text/arrow envelopes can prove every overlap term is zero.
        // local_cost still adds that zero, preserving numeric types and -0.0.
        // A leader touching a box already costs a hit, so envelopes with a
        // leader must stay strictly apart.
        let separated = match (
            self.pair_envelopes[i][choice],
            self.pair_envelopes[j][other],
        ) {
            (Some(left), Some(right)) if self.led(i, choice, j, other) => {
                !left.meets(right, padding)
            }
            (Some(left), Some(right)) => left.overlap(right, padding) == 0.0,
            _ => false,
        };
        let cost = if separated {
            0.0
        } else {
            self.compute_pair_cost(i, choice, j, other, padding)
        };
        entry.set((candidate, j, other, cost));
        cost
    }

    fn compute_pair_cost(
        &self,
        i: usize,
        choice: usize,
        j: usize,
        other: usize,
        padding: f64,
    ) -> f64 {
        let bounds = self.boxes[i][choice];
        let other_bounds = self.boxes[j][other];
        let area = self.areas[i][choice];
        let other_area = self.areas[j][other];
        let mut cost = 4.0 * bounds.overlap(other_bounds, padding) / area.min(other_area).max(1e-9);
        for &arrow in &self.arrows[i][choice] {
            let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
            cost +=
                2.0 * arrow.overlap(other_bounds, padding) / arrow_area.min(other_area).max(1e-9);
            for &other_arrow in &self.arrows[j][other] {
                let other_arrow_area =
                    (other_arrow.right - other_arrow.left) * (other_arrow.top - other_arrow.bottom);
                cost += arrow.overlap(other_arrow, padding)
                    / arrow_area.min(other_arrow_area).max(1e-9);
            }
        }
        for &arrow in &self.arrows[j][other] {
            let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
            cost += 2.0 * bounds.overlap(arrow, padding) / area.min(arrow_area).max(1e-9);
        }
        cost + self.leader_pair_cost(i, choice, j, other)
    }

    /// Whether either of two candidates paints a leader.
    fn led(&self, i: usize, choice: usize, j: usize, other: usize) -> bool {
        self.leaders[i][choice].is_some() || self.leaders[j][other].is_some()
    }

    /// The leader terms between two candidates: each leader entering the
    /// other's padded box, their crossing, and, if either has a leader, their
    /// padded boxes meeting ([`LEADER_LABEL_OVERLAP`]). Evaluated in label
    /// order, the sum is the same for either operand order, so annealing
    /// deltas stay consistent with the total energy. Labels without leaders
    /// keep their original pair cost.
    fn leader_pair_cost(&self, i: usize, choice: usize, j: usize, other: usize) -> f64 {
        let ((i, choice), (j, other)) = if i <= j {
            ((i, choice), (j, other))
        } else {
            ((j, other), (i, choice))
        };
        let (first, second) = (self.leaders[i][choice], self.leaders[j][other]);
        let mut cost = 0.0;
        if let Some(leader) = first {
            cost += leader.label_cost(self.boxes[j][other]);
        }
        if let Some(leader) = second {
            cost += leader.label_cost(self.boxes[i][choice]);
        }
        if let (Some(first), Some(second)) = (first, second) {
            if first.crosses(second) {
                cost += LEADER_CROSSING;
            }
        }
        if (first.is_some() || second.is_some())
            && self.boxes[i][choice].overlap(self.boxes[j][other], 0.0) > 0.0
        {
            cost += LEADER_LABEL_OVERLAP;
        }
        cost
    }

    fn local_cost(
        &self,
        costs: &[Vec<Cost>],
        i: usize,
        choice: usize,
        choices: &[usize],
        excluding: Option<usize>,
        padding: f64,
    ) -> Cost {
        let mut cost = costs[i][choice];
        for (j, &other) in choices.iter().enumerate() {
            if j == i || Some(j) == excluding {
                continue;
            }
            // Preserve the original label-only search's zero-term elision.
            // Arrows may extend beyond the text's candidate envelope, so both
            // sides include them: an arrow covering a distant label is never
            // skipped. Leaders lie within both labels' extents and footprints,
            // and must stay strictly apart from the other label, as in
            // `pair_cost`.
            if !self.coordinated {
                let (extent, footprint) = (self.extents[i], self.footprint(j, other));
                let apart = if self.led(i, choice, j, other) {
                    !extent.meets(footprint, padding)
                } else {
                    extent.overlap(footprint, padding) == 0.0
                };
                if apart {
                    continue;
                }
            }
            cost = Cost::Float(cost.float() + self.pair_cost(i, choice, j, other, padding));
        }
        cost
    }

    /// The energy the search minimizes: every label's own cost and every
    /// pair's cost once.
    fn energy(&self, costs: &[Vec<Cost>], choices: &[usize], padding: f64) -> f64 {
        (0..choices.len())
            .map(|i| {
                let pairs: f64 = (i + 1..choices.len())
                    .map(|j| self.pair_cost(i, choices[i], j, choices[j], padding))
                    .sum();
                costs[i][choices[i]].float() + pairs
            })
            .sum()
    }

    /// The choices after `label` moves to its candidate that lowers the
    /// [`Self::energy`] most once the labels it then meets make way: every
    /// other movable label the box, leader or arrows of a moved label meet
    /// settles on its best candidate beside them, breadth-first from `label`
    /// and each once, up to [`MAKE_WAY_RIPPLE`] labels; `None` if no such
    /// move lowers the energy.
    fn make_way(
        &self,
        costs: &[Vec<Cost>],
        label: usize,
        choices: &[usize],
        padding: f64,
    ) -> Option<Vec<usize>> {
        let mut lowest = self.energy(costs, choices, padding) - 1e-12;
        let mut best = None;
        for candidate in 0..self.boxes[label].len() {
            if candidate == choices[label] {
                continue;
            }
            let mut proposed = choices.to_vec();
            proposed[label] = candidate;
            let mut moved = vec![false; choices.len()];
            moved[label] = true;
            let mut settled_count = 0;
            let mut queue = VecDeque::from([label]);
            while let Some(mover) = queue.pop_front() {
                for other in 0..choices.len() {
                    if settled_count == MAKE_WAY_RIPPLE
                        || moved[other]
                        || self.boxes[other].len() <= 1
                        || self.pair_cost(mover, proposed[mover], other, proposed[other], padding)
                            <= 1e-12
                    {
                        continue;
                    }
                    let settled = (0..self.boxes[other].len())
                        .map(|choice| {
                            let cost =
                                self.local_cost(costs, other, choice, &proposed, None, padding);
                            (choice, cost.float())
                        })
                        .min_by(|left, right| left.1.total_cmp(&right.1));
                    if let Some((choice, _)) = settled {
                        proposed[other] = choice;
                    }
                    moved[other] = true;
                    settled_count += 1;
                    queue.push_back(other);
                }
            }
            let energy = self.energy(costs, &proposed, padding);
            if energy < lowest {
                lowest = energy;
                best = Some(proposed);
            }
        }
        best
    }

    fn search(&self, math: &SearchMath) -> Result<SearchResult, String> {
        let count = self.boxes.len();
        if math.temperatures.len() != 84
            || self.areas.len() != count
            || self.extents.len() != count
            || self.costs.len() != count
            || self.arrows.len() != count
            || self.leaders.len() != count
            || (0..count).any(|i| {
                self.boxes[i].is_empty()
                    || self.areas[i].len() != self.boxes[i].len()
                    || self.costs[i].len() != self.boxes[i].len()
                    || self.arrows[i].len() != self.boxes[i].len()
                    || self.leaders[i].len() != self.boxes[i].len()
            })
        {
            return Err("invalid label search geometry or temperature schedule".to_owned());
        }
        let costs: Vec<Vec<_>> = self
            .costs
            .iter()
            .map(|costs| costs.iter().map(Cost::from_value).collect::<Result<_, _>>())
            .collect::<Result<_, _>>()?;
        let exponentials: BTreeMap<_, _> = math
            .exponentials
            .iter()
            .map(|&(argument, value)| (argument.to_bits(), value))
            .collect();
        let mut missing = Vec::new();
        let mut pending = BTreeMap::new();
        let mut accept = |delta: Cost, temperature: f64, anneal: bool, random: u32| {
            if delta.float() < -1e-12 {
                return true;
            }
            if !anneal {
                return false;
            }
            // Typst's max(0, delta) keeps the integer zero on ties.
            let argument = if delta.float() <= 0.0 {
                0.0
            } else {
                -delta.float() / temperature
            };
            let threshold = f64::from(random) / 4_294_967_296.0;
            match exponentials.get(&argument.to_bits()) {
                Some(&value) => threshold < value,
                None => {
                    let index = *pending.entry(argument.to_bits()).or_insert_with(|| {
                        missing.push(ExponentialCheck::new(argument));
                        missing.len() - 1
                    });
                    // Exp affects only acceptance comparisons. The host verifies
                    // their bounds or supplies exact values and replays.
                    missing[index].accept(threshold)
                }
            }
        };
        let score = |i, choice, choices: &[usize], excluding| {
            self.local_cost(&costs, i, choice, choices, excluding, math.pair_padding)
        };
        let mut choices = vec![0; count];
        let mut best_choices = choices.clone();
        let mut energy = Cost::Integer(0);
        let mut best_energy = energy;
        let mut random = 42_u32;
        for (sweep, &temperature) in math.temperatures.iter().enumerate() {
            if sweep == 80 {
                choices.clone_from(&best_choices);
                energy = best_energy;
            }
            for i in 0..count {
                let candidates = self.boxes[i].len();
                if candidates <= 1 {
                    continue;
                }
                random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let first = if sweep < 80 {
                    (random >> 16) as usize % candidates
                } else {
                    0
                };
                let last = if sweep < 80 { first + 1 } else { candidates };
                let mut current_score = score(i, choices[i], &choices, None);
                for proposal in first..last {
                    if proposal == choices[i] {
                        continue;
                    }
                    let proposal_score = score(i, proposal, &choices, None);
                    let delta = proposal_score.subtract(current_score)?;
                    random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    if accept(delta, temperature, sweep < 80, random) {
                        choices[i] = proposal;
                        current_score = proposal_score;
                        energy = energy.add(delta)?;
                        if energy.float() < best_energy.float() - 1e-12 {
                            best_energy = energy;
                            best_choices.clone_from(&choices);
                        }
                    }
                }
                if self.coordinated && sweep < 80 && sweep % 4 == 0 && count > 1 {
                    random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    let j = (i + 1 + (random >> 16) as usize % (count - 1)) % count;
                    if self.boxes[j].len() <= 1 {
                        continue;
                    }
                    let mut proposed = choices.clone();
                    for index in [i, j] {
                        random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                        proposed[index] = (random >> 16) as usize % self.boxes[index].len();
                    }
                    let before = score(i, choices[i], &choices, None).add(score(
                        j,
                        choices[j],
                        &choices,
                        Some(i),
                    ))?;
                    let after = score(i, proposed[i], &proposed, None).add(score(
                        j,
                        proposed[j],
                        &proposed,
                        Some(i),
                    ))?;
                    let delta = after.subtract(before)?;
                    random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    if accept(delta, temperature, true, random) {
                        choices = proposed;
                        energy = energy.add(delta)?;
                        if energy.float() < best_energy.float() - 1e-12 {
                            best_energy = energy;
                            best_choices.clone_from(&choices);
                        }
                    }
                }
            }
        }
        // Coordinated annotations and half-edge labels with leaders, whose
        // collisions cost more than any single move can pay back, escape in
        // pairs; ordinary labels keep their annealed choices.
        let led = self.leaders.iter().flatten().any(Option::is_some);
        if self.coordinated || led {
            choices.clone_from(&best_choices);
            for _ in 0..2 {
                for i in 0..count {
                    if self.boxes[i].len() <= 1 {
                        continue;
                    }
                    for j in i + 1..count {
                        if self.boxes[j].len() <= 1
                            || !(self.coordinated || self.led(i, choices[i], j, choices[j]))
                            || self.pair_cost(i, choices[i], j, choices[j], math.pair_padding)
                                <= 1e-12
                        {
                            continue;
                        }
                        // Rank without the partner so both annotations can
                        // leave a crowded basin together. Bound the joint search.
                        let ranked = [i, j].map(|index| {
                            let other = if index == i { j } else { i };
                            let mut ranked: Vec<_> = (0..self.boxes[index].len())
                                .map(|choice| {
                                    (choice, score(index, choice, &choices, Some(other)).float())
                                })
                                .collect();
                            ranked.sort_by(|left, right| {
                                left.1
                                    .partial_cmp(&right.1)
                                    .unwrap_or(std::cmp::Ordering::Equal)
                            });
                            ranked.truncate(6);
                            ranked.push((
                                choices[index],
                                score(index, choices[index], &choices, Some(other)).float(),
                            ));
                            ranked
                        });
                        let mut best = (choices[i], choices[j]);
                        let mut cost = score(i, best.0, &choices, None)
                            .add(score(j, best.1, &choices, Some(i)))?
                            .float();
                        for &(left, left_cost) in &ranked[0] {
                            for &(right, right_cost) in &ranked[1] {
                                let proposed = left_cost
                                    + right_cost
                                    + self.pair_cost(i, left, j, right, math.pair_padding);
                                if proposed < cost - 1e-12 {
                                    cost = proposed;
                                    best = (left, right);
                                }
                            }
                        }
                        choices[i] = best.0;
                        choices[j] = best.1;
                    }
                }
            }
            // A label still covering another, under or across another's
            // leader, or with a leader of its own on an obstacle may be boxed
            // in by third labels, so that neither a single nor a joint move
            // helps: let it move and every label it then meets make way.
            for _ in 0..2 {
                let mut moved = false;
                for label in 0..count {
                    let choice = choices[label];
                    let defect = (self.coordinated || self.leaders[label][choice].is_some())
                        && costs[label][choice].float() >= LEADER_LABEL_HIT;
                    let collides = |other: usize| {
                        let theirs = choices[other];
                        other != label
                            && (self.coordinated || self.led(label, choice, other, theirs))
                            && (self.boxes[label][choice].overlap(self.boxes[other][theirs], 0.0)
                                > 0.0
                                || self.leader_pair_cost(label, choice, other, theirs)
                                    >= LEADER_CROSSING)
                    };
                    if self.boxes[label].len() <= 1 || !(defect || (0..count).any(collides)) {
                        continue;
                    }
                    if let Some(better) = self.make_way(&costs, label, &choices, math.pair_padding)
                    {
                        choices = better;
                        moved = true;
                    }
                }
                if !moved {
                    break;
                }
            }
            best_choices = choices;
        }
        Ok(SearchResult {
            costs: best_choices
                .iter()
                .enumerate()
                .map(|(i, &choice)| self.costs[i][choice].clone())
                .collect(),
            choices: best_choices,
            missing,
            selected: Vec::new(),
        })
    }
}

impl CollisionSpec {
    fn geometry(&self, pair_padding: f64) -> Result<CollisionGeometry, String> {
        let mut geometry =
            CollisionGeometry::new(pair_padding, self.coordinated, self.placements.len());
        let grid = LineGrid::new(&self.edge_lines);
        let mut scratch = Vec::new();
        for label in &self.placements {
            let padding = label.label_padding.unwrap_or(self.label_padding);
            let boxes: Vec<_> = label
                .candidates
                .iter()
                .map(|candidate| candidate.bounds.expanded(padding))
                .collect();
            let extent = boxes
                .iter()
                .copied()
                .reduce(Bounds::union)
                .ok_or("labels must have at least one candidate")?;
            let relevant: Vec<_> = self
                .obstacles
                .iter()
                .filter(|obstacle| !obstacle.belongs_to(label) || obstacle.self_loop)
                // An obstacle outside the union cannot overlap any candidate.
                // Retain its zero term so the additions below stay unchanged.
                .map(|obstacle| {
                    (self.coordinated
                        || extent.overlap(obstacle.bounds, self.obstacle_padding) != 0.0)
                        .then_some(obstacle)
                })
                .collect();
            let mut areas = Vec::with_capacity(boxes.len());
            let mut costs = Vec::with_capacity(boxes.len());
            for (candidate, bounds) in label.candidates.iter().zip(&boxes) {
                let raw = candidate.bounds;
                let area = (raw.right - raw.left) * (raw.top - raw.bottom);
                areas.push(area);
                let initial = Cost::from_value(&candidate.cost)?
                    .add(candidate.edge_intersection(&self.edge_lines, &grid, &mut scratch))?;
                let mut cost = initial.float();
                // Keep zero terms too: adding them converts integer costs to
                // floats. Preserve both obstacle order and numeric types.
                for obstacle in &relevant {
                    let overlap = obstacle.map_or(0.0, |obstacle| {
                        bounds.overlap(obstacle.bounds, self.obstacle_padding)
                    });
                    cost += overlap / area.max(1e-9);
                    if candidate.anchor.is_some()
                        && obstacle.is_some_and(|obstacle| raw.overlap(obstacle.bounds, 0.0) > 0.0)
                    {
                        cost += LEADER_LABEL_OVERLAP;
                    }
                    for &arrow in &candidate.arrow_bounds {
                        let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
                        cost += obstacle.map_or(0.0, |obstacle| {
                            arrow.overlap(obstacle.bounds, self.obstacle_padding)
                        }) / arrow_area.max(1e-9);
                    }
                }
                for &fixed in &self.fixed_arrows {
                    let fixed_area = (fixed.right - fixed.left) * (fixed.top - fixed.bottom);
                    cost +=
                        2.0 * bounds.overlap(fixed, pair_padding) / area.min(fixed_area).max(1e-9);
                    for &arrow in &candidate.arrow_bounds {
                        let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
                        cost += arrow.overlap(fixed, pair_padding)
                            / arrow_area.min(fixed_area).max(1e-9);
                    }
                }
                costs.push(if relevant.is_empty() && self.fixed_arrows.is_empty() {
                    initial.value()
                } else {
                    ciborium::Value::Float(cost)
                });
            }
            geometry.arrows.push(
                label
                    .candidates
                    .iter()
                    .map(|candidate| candidate.arrow_bounds.clone())
                    .collect(),
            );
            geometry.leaders.push(
                label
                    .candidates
                    .iter()
                    .map(|candidate| {
                        candidate
                            .anchor
                            .map(|anchor| Leader::new(anchor, candidate.bounds))
                    })
                    .collect(),
            );
            geometry.boxes.push(boxes);
            geometry.areas.push(areas);
            geometry.costs.push(costs);
        }
        geometry.index_pairs();
        Ok(geometry)
    }
}

#[derive(Deserialize, Serialize)]
#[serde(rename_all = "kebab-case")]
struct Candidate {
    position: [f64; 2],
    normal: [f64; 2],
    outward: [f64; 3],
    nearest: f64,
    corners: [[f64; 3]; 4],
    at: f64,
    side: f64,
    path_index: usize,
    path_shift: f64,
    bounds: Bounds,
    cost: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    arrow_lines: Vec<[[f64; 2]; 2]>,
    /// The candidate's frame point on its carrier, in canvas coordinates:
    /// where a half-edge label's leader starts. Packets from before leaders
    /// lack it; only a leader without a fixed anchor needs it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    anchor: Option<[f64; 2]>,
}

impl Candidate {
    fn record(
        &self,
        at: ciborium::Value,
        side: ciborium::Value,
        path_index: usize,
        arrow_bounds: ciborium::Value,
    ) -> Result<ciborium::Value, String> {
        // This is the public annotation record, in the same field order as its
        // Typst constructor, followed by the `anchor` a half-edge leader starts
        // from. Candidate-only clearance intermediates stay native.
        #[derive(Serialize)]
        #[serde(rename_all = "kebab-case")]
        struct Selection {
            position: [f64; 2],
            at: ciborium::Value,
            side: ciborium::Value,
            path_index: usize,
            path_shift: f64,
            corners: [[f64; 3]; 4],
            bounds: Bounds,
            cost: f64,
            arrow_bounds: ciborium::Value,
            #[serde(skip_serializing_if = "Option::is_none")]
            anchor: Option<[f64; 2]>,
        }
        ciborium::Value::serialized(&Selection {
            position: self.position,
            at,
            side,
            path_index,
            path_shift: self.path_shift,
            corners: self.corners,
            bounds: self.bounds,
            cost: self.cost,
            arrow_bounds,
            anchor: self.anchor,
        })
        .map_err(|e| e.to_string())
    }
}

impl CandidateSpec {
    fn candidates(&self) -> Result<Vec<Candidate>, String> {
        let default_tiers = [GapTier {
            extra: 0.0,
            bias: 0.0,
        }];
        let tiers = if self.tiers.is_empty() {
            &default_tiers[..]
        } else {
            &self.tiers[..]
        };
        let mut batches = self.candidates_for_tiers(tiers)?;
        if batches.len() == 1 {
            Ok(batches.pop().unwrap())
        } else {
            Ok(batches.into_iter().flatten().collect())
        }
    }

    /// The box corners at a frame with `tangent`, moved by [`Self::along`]:
    /// `|along|` times the box's extent behind its placement point along the
    /// transformed tangent, forward or backward by its sign. Also returns that
    /// move in local coordinates, by which the drawn content follows its box.
    fn corners_along(&self, tangent: [f64; 2]) -> ([[f64; 3]; 4], [f64; 2]) {
        let transformed = self.transform.point(tangent);
        let direction: [f64; 3] = array::from_fn(|i| transformed[i] - self.origin[i]);
        let length = direction.iter().map(|x| x * x).sum::<f64>().sqrt();
        if self.along == 0.0 || length <= 1e-9 {
            return (self.corners, [0.0; 2]);
        }
        let unit = direction.map(|x| x * self.along.signum() / length);
        let behind = self
            .corners
            .iter()
            .map(|corner| -(0..3).map(|i| corner[i] * unit[i]).sum::<f64>())
            .fold(f64::NEG_INFINITY, f64::max);
        let shift = self.along.abs() * behind;
        // `direction` is the transform's linear part applied to `tangent`, so
        // this local move transforms to the corners' `unit * shift`.
        let local = tangent.map(|x| x * self.along.signum() * shift / length);
        let corners = self
            .corners
            .map(|corner| array::from_fn(|i| corner[i] + unit[i] * shift));
        (corners, local)
    }

    fn candidates_for_tiers(&self, tiers: &[GapTier]) -> Result<Vec<Vec<Candidate>>, String> {
        if !self.along.is_finite() {
            return Err(format!("label `along` must be finite, got {}", self.along));
        }
        if self.frames.len() != self.positions.len() {
            return Err("label frames and positions must have equal lengths".to_owned());
        }
        if self
            .attachment
            .as_ref()
            .is_some_and(|attachment| attachment.paths.len() != self.frames.len())
        {
            return Err("label attachment paths and frames must have equal lengths".to_owned());
        }
        let attachment = self
            .attachment
            .as_ref()
            .filter(|_| self.clear_box && !self.fixed);
        let carrier_lines = attachment.map_or_else(Vec::new, |attachment| {
            PathLinesSpec::flattened(&attachment.carrier, &self.transform, self.accuracy)
        });
        let path_lines: Vec<Vec<[Point; 2]>> = attachment.map_or_else(Vec::new, |attachment| {
            attachment
                .paths
                .iter()
                .map(|path| PathLinesSpec::flattened(path, &self.transform, self.accuracy))
                .collect()
        });
        let precomputed: Vec<_> = self
            .positions
            .iter()
            .zip(&self.frames)
            .enumerate()
            .map(|(index, (&at, frame))| {
                let normal = if let Some(direction) = self.endpoint_direction {
                    let Point(x, y) = direction.scaled(1.0 / direction.length());
                    [x, y]
                } else {
                    let [tx, ty] = frame.tangent;
                    let length = (tx * tx + ty * ty).sqrt();
                    if length <= 1e-9 {
                        [0.0, self.side]
                    } else {
                        let scale = self.side / length;
                        [-ty * scale, tx * scale]
                    }
                };
                let transformed = self.transform.point(normal);
                let outward: [f64; 3] = std::array::from_fn(|i| transformed[i] - self.origin[i]);
                let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                let (corners, trail) = self.corners_along(frame.tangent);
                let normal_squared = dot(outward, outward);
                let nearest = if (self.clear_box || self.endpoint_direction.is_some())
                    && normal_squared > 1e-18
                {
                    corners
                        .iter()
                        .map(|&corner| dot(corner, outward))
                        .fold(f64::INFINITY, f64::min)
                        / normal_squared
                } else {
                    0.0
                };
                let [fx, fy, _] = self.transform.point(frame.point);
                let arrow_lines: Vec<[[f64; 2]; 2]> =
                    if attachment.is_some() && self.avoid_arrow_edges {
                        path_lines[index]
                            .iter()
                            .map(|&[Point(x0, y0), Point(x1, y1)]| [[x0, y0], [x1, y1]])
                            .collect()
                    } else {
                        Vec::new()
                    };
                let relative = (at - self.preferred) / self.total;
                let base_cost = (if self.total <= self.accuracy {
                    0.0
                } else {
                    0.002 * relative.powi(2)
                }) + if self.side == self.preferred_side {
                    0.0
                } else {
                    0.00002
                };
                (
                    index,
                    at,
                    frame.point,
                    Point(fx, fy),
                    normal,
                    outward,
                    corners,
                    trail,
                    nearest,
                    arrow_lines,
                    base_cost,
                )
            })
            .collect();

        Ok(tiers
            .iter()
            .map(|tier| {
                let gap = self.gap + tier.extra;
                let bias = self.bias + tier.bias;
                precomputed
                    .iter()
                    .map(
                        |(
                            index,
                            at,
                            frame_point,
                            frame_xy,
                            normal,
                            outward,
                            corners,
                            trail,
                            nearest,
                            arrow_lines,
                            base_cost,
                        )| {
                            let initial = gap - *nearest;
                            let offset = if attachment.is_some() {
                                AttachmentSpec::offset_over(
                                    &path_lines[*index],
                                    &carrier_lines,
                                    corners.map(|[x, y, _]| Point(x, y)),
                                    *frame_xy,
                                    Point(outward[0], outward[1]),
                                    gap,
                                )
                                .unwrap_or(initial)
                            } else {
                                initial
                            };
                            let placed = if self.fixed && self.endpoint_direction.is_none() {
                                *frame_point
                            } else {
                                std::array::from_fn(|i| frame_point[i] + normal[i] * offset)
                            };
                            // The corners, relative to `placed`, already trail
                            // along the tangent; the drawn content follows them
                            // by the same move in local coordinates.
                            let center = self.transform.point(placed);
                            let bounds = corners
                                .map(|corner| std::array::from_fn(|i| center[i] + corner[i]));
                            Candidate {
                                position: array::from_fn(|i| placed[i] + trail[i]),
                                normal: *normal,
                                outward: *outward,
                                nearest: *nearest,
                                corners: bounds,
                                at: *at,
                                side: self.side,
                                path_index: self.path_index,
                                path_shift: *at - self.total / 2.0 + self.path_shift,
                                bounds: Bounds {
                                    left: bounds.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min),
                                    right: bounds
                                        .iter()
                                        .map(|p| p[0])
                                        .fold(f64::NEG_INFINITY, f64::max),
                                    bottom: bounds
                                        .iter()
                                        .map(|p| p[1])
                                        .fold(f64::INFINITY, f64::min),
                                    top: bounds
                                        .iter()
                                        .map(|p| p[1])
                                        .fold(f64::NEG_INFINITY, f64::max),
                                },
                                cost: *base_cost + bias,
                                arrow_lines: arrow_lines.clone(),
                                anchor: Some([frame_xy.0, frame_xy.1]),
                            }
                        },
                    )
                    .collect()
            })
            .collect())
    }
}

pub fn candidates_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let spec: CandidateSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid label candidate geometry: {error}"))?;
    crate::graph_api::encode_cbor(&spec.candidates()?)
}

pub fn first_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let records: CandidateRecords = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid label candidates: {error}"))?;
    if records.len() == 0 {
        return Err("labels must have at least one candidate".to_owned());
    }
    crate::graph_api::encode_cbor(&records.selected(0, None)?)
}

pub fn search_bytes(arg: &[u8], math: &[u8]) -> Result<Vec<u8>, String> {
    let mut spec: CollisionSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid label collision geometry: {error}"))?;
    let math: SearchMath = ciborium::de::from_reader(math)
        .map_err(|error| format!("Invalid label search math: {error}"))?;
    let result = if spec.fixed {
        if spec.placements.iter().any(|label| label.records.len() != 1) {
            return Err(
                "fixed label selection requires exactly one candidate per label".to_owned(),
            );
        }
        let selected: Vec<_> = spec
            .placements
            .iter()
            .map(|label| {
                // A sliding leader starts at its candidate's own anchor.
                label
                    .records
                    .require_leader_anchors(label.leader.as_ref())?;
                label.records.selected(0, None)
            })
            .collect::<Result<_, _>>()?;
        SearchResult {
            choices: vec![0; spec.placements.len()],
            costs: selected
                .iter()
                .map(|record| {
                    record
                        .as_map()
                        .unwrap()
                        .iter()
                        .find(|(key, _)| key.as_text() == Some("cost"))
                        .map(|(_, value)| value.clone())
                        .unwrap_or_else(|| ciborium::Value::Integer(0.into()))
                })
                .collect(),
            missing: Vec::new(),
            selected,
        }
    } else {
        for label in &mut spec.placements {
            label.candidates = label.records.collision_candidates(label.leader.as_ref())?;
        }
        let mut result = spec.geometry(math.pair_padding)?.search(&math)?;
        result.selected = spec
            .placements
            .iter()
            .zip(&result.choices)
            .zip(&result.costs)
            .map(|((label, &choice), cost)| label.records.selected(choice, Some(cost)))
            .collect::<Result<_, _>>()?;
        result
    };
    crate::graph_api::encode_cbor(&result)
}

pub fn obstacle_boxes_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let spec: ObstacleSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid label obstacle geometry: {error}"))?;
    crate::graph_api::encode_cbor(&spec.boxes())
}

pub fn path_lines_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let spec: PathLinesSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid label path geometry: {error}"))?;
    crate::graph_api::encode_cbor(&spec.lines())
}

/// Painted CeTZ strokes, flattened to the collision lines of `CollisionSpec`.
#[derive(Deserialize)]
struct StrokeLinesSpec {
    strokes: Vec<PaintedStroke>,
    #[serde(deserialize_with = "crate::deserialize_f64")]
    accuracy: f64,
}

#[derive(Clone, Copy, PartialEq)]
struct StrokeVertex([f64; 2]);

impl<'de> Deserialize<'de> for StrokeVertex {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        use serde::de::{IgnoredAny, SeqAccess, Visitor};
        #[derive(Deserialize)]
        struct Coord(#[serde(deserialize_with = "crate::deserialize_f64")] f64);
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = StrokeVertex;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a painted vertex with at least two numeric coordinates")
            }
            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
                let x = seq
                    .next_element::<Coord>()?
                    .ok_or_else(|| {
                        A::Error::custom("painted vertices need at least two coordinates")
                    })?
                    .0;
                let y = seq
                    .next_element::<Coord>()?
                    .ok_or_else(|| {
                        A::Error::custom("painted vertices need at least two coordinates")
                    })?
                    .0;
                while seq.next_element::<IgnoredAny>()?.is_some() {}
                Ok(StrokeVertex([x, y]))
            }
        }
        de.deserialize_seq(V)
    }
}

enum StrokeCommand {
    Line(Vec<StrokeVertex>),
    Cubic {
        c1: StrokeVertex,
        c2: StrokeVertex,
        end: StrokeVertex,
        last: StrokeVertex,
    },
    Other,
}

impl<'de> Deserialize<'de> for StrokeCommand {
    fn deserialize<D: Deserializer<'de>>(de: D) -> Result<Self, D::Error> {
        use serde::de::{IgnoredAny, SeqAccess, Visitor};
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = StrokeCommand;
            fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
                f.write_str("a CeTZ stroke command")
            }
            fn visit_seq<A: SeqAccess<'de>>(self, mut seq: A) -> Result<Self::Value, A::Error> {
                let Some(kind) = seq.next_element::<String>()? else {
                    return Ok(StrokeCommand::Other);
                };
                match kind.as_str() {
                    "l" => {
                        let mut ends = Vec::new();
                        while let Some(v) = seq.next_element::<StrokeVertex>()? {
                            ends.push(v);
                        }
                        Ok(StrokeCommand::Line(ends))
                    }
                    "c" => {
                        let c1 = seq.next_element::<StrokeVertex>()?.ok_or_else(|| {
                            A::Error::custom("painted cubics need two controls and an end")
                        })?;
                        let c2 = seq.next_element::<StrokeVertex>()?.ok_or_else(|| {
                            A::Error::custom("painted cubics need two controls and an end")
                        })?;
                        let end = seq.next_element::<StrokeVertex>()?.ok_or_else(|| {
                            A::Error::custom("painted cubics need two controls and an end")
                        })?;
                        let mut last = end;
                        while let Some(extra) = seq.next_element::<StrokeVertex>()? {
                            last = extra;
                        }
                        Ok(StrokeCommand::Cubic { c1, c2, end, last })
                    }
                    _ => {
                        while seq.next_element::<IgnoredAny>()?.is_some() {}
                        Ok(StrokeCommand::Other)
                    }
                }
            }
        }
        de.deserialize_seq(V)
    }
}

/// One drawable: CeTZ subpaths `(origin, closed, commands)`, whose commands
/// are `("l", ..ends)` or `("c", control-start, control-end, end)`.
#[derive(Deserialize)]
struct PaintedStroke {
    #[serde(deserialize_with = "crate::deserialize_f64")]
    radius: f64,
    segments: Vec<(StrokeVertex, bool, Vec<StrokeCommand>)>,
}

#[derive(Serialize)]
struct CollisionLine {
    start: [f64; 2],
    end: [f64; 2],
    radius: f64,
}

impl StrokeLinesSpec {
    /// Lines in drawable, subpath and command order, as the former Typst
    /// traversal emitted them; cubics use the same identity-transform flattening.
    fn lines(&self) -> Result<Vec<CollisionLine>, String> {
        let identity = Transform(std::array::from_fn(|row| {
            std::array::from_fn(|column| if row == column { 1.0 } else { 0.0 })
        }));
        let xy = |v: StrokeVertex| Point(v.0[0], v.0[1]);
        let mut lines = Vec::new();
        for stroke in &self.strokes {
            let mut push = |start: Point, end: Point| {
                lines.push(CollisionLine {
                    start: [start.0, start.1],
                    end: [end.0, end.1],
                    radius: stroke.radius,
                })
            };
            for (origin, closed, commands) in &stroke.segments {
                let mut start = *origin;
                for command in commands {
                    match command {
                        StrokeCommand::Line(ends) => {
                            for &end in ends {
                                push(xy(start), xy(end));
                                start = end;
                            }
                        }
                        StrokeCommand::Cubic { c1, c2, end, last } => {
                            let segment = CubicSegment {
                                start: xy(start),
                                control_start: xy(*c1),
                                control_end: xy(*c2),
                                end: xy(*end),
                            };
                            for [a, b] in segment.lines(&identity, self.accuracy) {
                                push(Point(a[0], a[1]), Point(b[0], b[1]));
                            }
                            start = *last;
                        }
                        StrokeCommand::Other => {}
                    }
                }
                if *closed && start != *origin {
                    push(xy(start), xy(*origin));
                }
            }
        }
        Ok(lines)
    }
}

pub fn stroke_lines_bytes(arg: &[u8]) -> Result<Vec<u8>, String> {
    let spec: StrokeLinesSpec = ciborium::de::from_reader(arg)
        .map_err(|error| format!("Invalid painted stroke geometry: {error}"))?;
    crate::graph_api::encode_cbor(&spec.lines()?)
}

// ---------------------------------------------------------------------------
// Direct typed in-process entry points for native SVG rendering (zero CBOR).
// Kept bit-for-bit identical in arithmetic, candidate order, and tie-breaking
// to the Typst WASM plugin byte-protocol entry points above.
// ---------------------------------------------------------------------------

#[cfg(feature = "svg")]
pub(crate) mod native {
    use super::*;
    #[cfg(test)]
    use ciborium::Value;

    const IDENTITY: Transform = Transform([
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]);

    #[derive(Clone, Copy)]
    pub(crate) struct NativeStrokeLine {
        pub start: [f64; 2],
        pub end: [f64; 2],
        pub radius: f64,
    }

    pub(crate) struct NativeCandidate {
        pub bounds: [f64; 4],
        pub cost: f64,
        pub corners: [[f64; 3]; 4],
        pub path_index: usize,
        pub path_shift: f64,
        pub arrow_lines: Vec<[[f64; 2]; 2]>,
        /// The candidate's frame point on its carrier.
        pub anchor: [f64; 2],
    }

    /// A candidate in the order in which the search sees it.
    #[cfg(test)]
    pub(crate) struct SearchedCandidate {
        pub bounds: [f64; 4],
        pub cost: f64,
        pub anchor: Option<[f64; 2]>,
    }

    /// The candidates of a label's `value`, packed or expanded as draw.typ
    /// sends them, in the search's order, each with its own anchor as a leader
    /// label reads it.
    #[cfg(test)]
    pub(crate) fn searched_candidates(value: Value) -> Result<Vec<SearchedCandidate>, String> {
        CandidateRecords::from_value(value)?
            .collision_candidates(Some(&LeaderSpec { anchor: None }))?
            .into_iter()
            .map(|candidate| {
                let Bounds {
                    left,
                    right,
                    bottom,
                    top,
                } = candidate.bounds;
                Ok(SearchedCandidate {
                    bounds: [left, right, bottom, top],
                    cost: candidate
                        .cost
                        .as_float()
                        .ok_or("packed candidate costs are floats")?,
                    anchor: candidate.anchor.map(|Point(x, y)| [x, y]),
                })
            })
            .collect()
    }

    pub(crate) type NativeCubic = ([f64; 2], [f64; 2], [f64; 2], [f64; 2]);

    #[derive(Clone, Copy)]
    pub(crate) struct NativeCandidateInput<'a> {
        pub frames: &'a [([f64; 2], [f64; 2])],
        pub positions: &'a [f64],
        pub corners: [[f64; 3]; 4],
        pub total: f64,
        pub preferred: f64,
        pub accuracy: f64,
        pub side: f64,
        pub preferred_side: f64,
        pub path_index: usize,
        pub path_shift: f64,
        pub gap: f64,
        pub avoid_arrow_edges: bool,
        pub clear_box: bool,
        pub fixed: bool,
        pub endpoint_direction: Option<[f64; 2]>,
        pub carrier: Option<&'a [NativeCubic]>,
        pub arrow_paths: Option<&'a [Vec<NativeCubic>]>,
        /// See `CandidateSpec::along`.
        pub along: f64,
    }

    fn to_cubic(c: NativeCubic) -> CubicSegment {
        CubicSegment {
            start: Point(c.0[0], c.0[1]),
            control_start: Point(c.1[0], c.1[1]),
            control_end: Point(c.2[0], c.2[1]),
            end: Point(c.3[0], c.3[1]),
        }
    }

    pub(crate) fn candidates_for_tiers(
        input: NativeCandidateInput<'_>,
        tiers: &[(f64, f64)],
    ) -> Result<Vec<Vec<NativeCandidate>>, String> {
        let attachment = match (input.carrier, input.arrow_paths) {
            (Some(carrier), Some(paths)) => Some(CandidateAttachment {
                carrier: carrier.iter().copied().map(to_cubic).collect(),
                paths: paths
                    .iter()
                    .map(|p| p.iter().copied().map(to_cubic).collect())
                    .collect(),
            }),
            _ => None,
        };
        let spec = CandidateSpec {
            attachment,
            endpoint_direction: input.endpoint_direction.map(|[x, y]| Point(x, y)),
            frames: input
                .frames
                .iter()
                .map(|&(point, tangent)| Frame { point, tangent })
                .collect(),
            positions: input.positions.to_vec(),
            transform: IDENTITY,
            origin: [0.0; 3],
            corners: input.corners,
            total: input.total,
            preferred: input.preferred,
            accuracy: input.accuracy,
            side: input.side,
            preferred_side: input.preferred_side,
            path_index: input.path_index,
            path_shift: input.path_shift,
            gap: input.gap,
            bias: 0.0,
            avoid_arrow_edges: input.avoid_arrow_edges,
            tiers: Vec::new(),
            along: input.along,
            clear_box: input.clear_box,
            fixed: input.fixed,
        };
        let gap_tiers: Vec<GapTier> = tiers
            .iter()
            .map(|&(extra, bias)| GapTier { extra, bias })
            .collect();
        let batches = spec.candidates_for_tiers(&gap_tiers)?;
        Ok(batches
            .into_iter()
            .map(|batch| {
                batch
                    .into_iter()
                    .map(|c| NativeCandidate {
                        bounds: [c.bounds.left, c.bounds.right, c.bounds.bottom, c.bounds.top],
                        cost: c.cost,
                        corners: c.corners,
                        path_index: c.path_index,
                        path_shift: c.path_shift,
                        arrow_lines: c.arrow_lines,
                        anchor: c
                            .anchor
                            .expect("generated label candidates carry their frame point"),
                    })
                    .collect()
            })
            .collect())
    }

    pub(crate) fn flatten_bezpath_strokes(
        strokes: &[(f64, &kurbo::BezPath)],
        accuracy: f64,
    ) -> Vec<NativeStrokeLine> {
        use kurbo::{PathEl, QuadBez};
        let mut lines = Vec::new();
        for &(radius, path) in strokes {
            let mut push = |start: Point, end: Point| {
                lines.push(NativeStrokeLine {
                    start: [start.0, start.1],
                    end: [end.0, end.1],
                    radius,
                });
            };
            let mut origin = Point(0.0, 0.0);
            let mut start = Point(0.0, 0.0);
            let mut has_origin = false;
            for &element in path.elements() {
                match element {
                    PathEl::MoveTo(p) => {
                        origin = Point(p.x, p.y);
                        start = origin;
                        has_origin = true;
                    }
                    PathEl::ClosePath => {
                        if has_origin && (start.0 != origin.0 || start.1 != origin.1) {
                            push(start, origin);
                        }
                        start = origin;
                    }
                    PathEl::LineTo(p) => {
                        let end = Point(p.x, p.y);
                        push(start, end);
                        start = end;
                    }
                    PathEl::QuadTo(c, p) => {
                        let raised =
                            QuadBez::new(kurbo::Point::new(start.0, start.1), c, p).raise();
                        let segment = CubicSegment {
                            start,
                            control_start: Point(raised.p1.x, raised.p1.y),
                            control_end: Point(raised.p2.x, raised.p2.y),
                            end: Point(p.x, p.y),
                        };
                        for [a, b] in segment.lines(&IDENTITY, accuracy) {
                            push(Point(a[0], a[1]), Point(b[0], b[1]));
                        }
                        start = Point(p.x, p.y);
                    }
                    PathEl::CurveTo(c1, c2, p) => {
                        let segment = CubicSegment {
                            start,
                            control_start: Point(c1.x, c1.y),
                            control_end: Point(c2.x, c2.y),
                            end: Point(p.x, p.y),
                        };
                        for [a, b] in segment.lines(&IDENTITY, accuracy) {
                            push(Point(a[0], a[1]), Point(b[0], b[1]));
                        }
                        start = Point(p.x, p.y);
                    }
                }
            }
        }
        lines
    }

    pub(crate) struct NativeSearchCandidate<'a> {
        pub bounds: [f64; 4],
        pub cost: f64,
        pub corners: [[f64; 2]; 4],
        pub arrow_bounds: &'a [[f64; 4]],
        pub arrow_lines: &'a [[[f64; 2]; 2]],
        /// The anchor of the half-edge leader this candidate paints, if any.
        pub anchor: Option<[f64; 2]>,
    }

    pub(crate) struct NativeSearchPlacement<'a> {
        pub candidates: Vec<NativeSearchCandidate<'a>>,
        /// This label's extra box padding; `None` uses
        /// [`NativeSearchParams::label_padding`].
        pub label_padding: Option<f64>,
    }

    fn to_bounds(b: [f64; 4]) -> Bounds {
        Bounds {
            left: b[0],
            right: b[1],
            bottom: b[2],
            top: b[3],
        }
    }

    /// Where a half-edge leader from `anchor` meets the padded label `bounds`
    /// (`[left, right, bottom, top]`); see [`Bounds::leader_end`].
    pub(crate) fn leader_end(bounds: [f64; 4], [x, y]: [f64; 2]) -> Option<[f64; 2]> {
        to_bounds(bounds)
            .leader_end(Point(x, y))
            .map(|Point(x, y)| [x, y])
    }

    pub(crate) struct NativeSearchParams<'a> {
        pub label_padding: f64,
        pub obstacle_padding: f64,
        pub pair_padding: f64,
        pub temperatures: &'a [f64],
    }

    pub(crate) fn search(
        placements: &[NativeSearchPlacement<'_>],
        obstacles: &[[f64; 4]],
        edge_lines: &[NativeStrokeLine],
        fixed_arrows: &[[f64; 4]],
        params: &NativeSearchParams<'_>,
    ) -> Result<Vec<usize>, String> {
        let NativeSearchParams {
            label_padding,
            obstacle_padding,
            pair_padding,
            temperatures,
        } = *params;
        if placements.iter().all(|p| p.candidates.len() == 1) {
            return Ok(vec![0; placements.len()]);
        }
        let stroke_lines: Vec<StrokeLine> = edge_lines
            .iter()
            .map(|l| StrokeLine {
                start: Point(l.start[0], l.start[1]),
                end: Point(l.end[0], l.end[1]),
                radius: l.radius,
            })
            .collect();
        let grid = LineGrid::new(&stroke_lines);
        let mut scratch = Vec::new();
        let obs_bounds: Vec<Bounds> = obstacles.iter().copied().map(to_bounds).collect();
        let fixed_bounds: Vec<Bounds> = fixed_arrows.iter().copied().map(to_bounds).collect();

        let mut geometry = CollisionGeometry::new(pair_padding, true, placements.len());

        let mut arrow_buf: Vec<[Point; 2]> = Vec::new();
        for label in placements {
            let padding = label.label_padding.unwrap_or(label_padding);
            let boxes: Vec<Bounds> = label
                .candidates
                .iter()
                .map(|c| to_bounds(c.bounds).expanded(padding))
                .collect();
            if boxes.is_empty() {
                return Err("labels must have at least one candidate".to_owned());
            }
            let mut areas = Vec::with_capacity(boxes.len());
            let mut costs = Vec::with_capacity(boxes.len());
            let mut arrows = Vec::with_capacity(boxes.len());

            // Memoize arrow_edge_intersection within a label: extra gap tiers
            // share the exact same arrow_lines slice bytes as tier 0.
            let mut arrow_cost_cache: Vec<(&[[[f64; 2]; 2]], f64)> = Vec::new();

            for (candidate, bounds) in label.candidates.iter().zip(&boxes) {
                let raw = to_bounds(candidate.bounds);
                let area = (raw.right - raw.left) * (raw.top - raw.bottom);
                areas.push(area);
                let cand_arrows: Vec<Bounds> = candidate
                    .arrow_bounds
                    .iter()
                    .copied()
                    .map(to_bounds)
                    .collect();

                let cc = CollisionCandidate {
                    bounds: raw,
                    cost: ciborium::Value::Float(candidate.cost),
                    corners: Some(candidate.corners.map(|[x, y]| Point(x, y))),
                    arrow_bounds: Vec::new(),
                    arrow_lines: Vec::new(),
                    anchor: None,
                };
                let text_cost = cc.text_edge_intersection(&stroke_lines, &grid, &mut scratch);
                let arrow_cost = if candidate.arrow_lines.is_empty() {
                    0.0
                } else if let Some(&(_, cached)) = arrow_cost_cache
                    .iter()
                    .find(|&&(prev, _)| prev == candidate.arrow_lines)
                {
                    cached
                } else {
                    arrow_buf.clear();
                    arrow_buf.extend(
                        candidate
                            .arrow_lines
                            .iter()
                            .map(|&[[x0, y0], [x1, y1]]| [Point(x0, y0), Point(x1, y1)]),
                    );
                    let computed = CollisionCandidate::arrow_edge_intersection(
                        &arrow_buf,
                        &stroke_lines,
                        &grid,
                        &mut scratch,
                    );
                    arrow_cost_cache.push((candidate.arrow_lines, computed));
                    computed
                };
                let edge_cost = if arrow_cost > 0.0 {
                    Cost::Float(text_cost.float() + arrow_cost)
                } else {
                    text_cost
                };
                let initial = Cost::Float(candidate.cost).add(edge_cost)?;
                let mut cost = initial.float();
                for &obs in &obs_bounds {
                    cost += bounds.overlap(obs, obstacle_padding) / area.max(1e-9);
                    if candidate.anchor.is_some() && raw.overlap(obs, 0.0) > 0.0 {
                        cost += LEADER_LABEL_OVERLAP;
                    }
                    for &arrow in &cand_arrows {
                        let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
                        cost += arrow.overlap(obs, obstacle_padding) / arrow_area.max(1e-9);
                    }
                }
                for &fixed in &fixed_bounds {
                    let fixed_area = (fixed.right - fixed.left) * (fixed.top - fixed.bottom);
                    cost +=
                        2.0 * bounds.overlap(fixed, pair_padding) / area.min(fixed_area).max(1e-9);
                    for &arrow in &cand_arrows {
                        let arrow_area = (arrow.right - arrow.left) * (arrow.top - arrow.bottom);
                        cost += arrow.overlap(fixed, pair_padding)
                            / arrow_area.min(fixed_area).max(1e-9);
                    }
                }
                costs.push(ciborium::Value::Float(cost));
                arrows.push(cand_arrows);
            }
            geometry.arrows.push(arrows);
            geometry.leaders.push(
                label
                    .candidates
                    .iter()
                    .map(|candidate| {
                        candidate
                            .anchor
                            .map(|[x, y]| Leader::new(Point(x, y), to_bounds(candidate.bounds)))
                    })
                    .collect(),
            );
            geometry.boxes.push(boxes);
            geometry.areas.push(areas);
            geometry.costs.push(costs);
        }
        geometry.index_pairs();

        let math = SearchMath {
            temperatures: temperatures.to_vec(),
            exponentials: Vec::new(),
            pair_padding,
        };
        // Native speculation certifies with f64::exp() directly; one call always
        // verifies when all missing checks use the exact same f64::exp().
        let result = geometry.search(&math)?;
        Ok(result.choices)
    }
}

#[cfg(test)]
mod tests {
    #[cfg(feature = "svg")]
    use super::native::{NativeCandidate, NativeCandidateInput, NativeSearchPlacement};
    use super::*;
    use crate::graph_api;
    use ciborium::{de, Value};
    use serde_json::{json, Value as JsonValue};

    fn wire_value(value: serde_json::Value) -> ciborium::Value {
        ciborium::Value::serialized(&value).unwrap()
    }
    fn wire_field<'a>(value: &'a mut ciborium::Value, name: &str) -> &'a mut ciborium::Value {
        &mut value
            .as_map_mut()
            .unwrap()
            .iter_mut()
            .find(|(key, _)| key.as_text() == Some(name))
            .unwrap()
            .1
    }
    fn candidate_wire() -> ciborium::Value {
        wire_value(serde_json::json!({
            "frames": [{"point":[0.0,0.0],"tangent":[1.0,0.0]}, {"point":[1.0,0.0],"tangent":[1.0,0.0]}],
            "positions": [0.0,1.0],
            "transform": [[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],
            "origin": [0.0,0.0,0.0],
            "corners": [[-0.2,0.1,0.7],[0.2,0.1,0.7],[-0.2,-0.1,0.7],[0.2,-0.1,0.7]],
            "total":2.0,"preferred":1.0,"accuracy":0.01,"side":1.0,"preferred-side":1.0,
            "path-index":0,"path-shift":0.0,"gap":0.2,"clear-box":true,"fixed":false,
            "attachment":{"carrier":[],"paths":[[],[]]}
        }))
    }
    fn packed_candidate_wire() -> ciborium::Value {
        use ciborium::Value;
        let bytes =
            candidates_bytes(&crate::graph_api::encode_cbor(&candidate_wire()).unwrap()).unwrap();
        Value::Map(vec![
            (
                "batches".into(),
                Value::Array(
                    (0..2)
                        .map(|index| {
                            Value::Map(vec![
                                ("candidates".into(), Value::Bytes(bytes.clone())),
                                (
                                    "positions".into(),
                                    Value::Array(vec![
                                        Value::Integer(0.into()),
                                        Value::Float(-0.0),
                                    ]),
                                ),
                                (
                                    "side".into(),
                                    if index == 0 {
                                        Value::Integer(1.into())
                                    } else {
                                        Value::Float(-1.0)
                                    },
                                ),
                                ("path-index".into(), Value::Integer((index + 7).into())),
                            ])
                        })
                        .collect(),
                ),
            ),
            ("footprints".into(), Value::Null),
            ("interleave".into(), Value::Bool(true)),
        ])
    }
    fn candidate_records(value: ciborium::Value) -> Vec<ciborium::Value> {
        let records = CandidateRecords::from_value(value).unwrap();
        (0..records.len())
            .map(|index| records.selected(index, None).unwrap())
            .collect()
    }
    fn collision_wire(candidates: ciborium::Value) -> ciborium::Value {
        let mut value = wire_value(serde_json::json!({
            "placements":[{"candidates":[],"edge":null}], "obstacles":[],
            "label-padding":0.0,"obstacle-padding":0.0,"fixed-arrows":[],
            "coordinated":true,"edge-lines":[],"fixed":false
        }));
        let placement = &mut wire_field(&mut value, "placements").as_array_mut().unwrap()[0];
        *wire_field(placement, "candidates") = candidates;
        value
    }
    /// Packed candidates from before half-edge leaders carry no `anchor`: they
    /// still select and search, and only a leader without a fixed anchor, which
    /// starts at each candidate's own, requires one.
    #[test]
    fn packed_candidates_without_anchors_select_and_search() {
        let encode = |value: &Value| graph_api::encode_cbor(value).unwrap();
        let has_anchor = |record: &Value| {
            record
                .as_map()
                .unwrap()
                .iter()
                .any(|(key, _)| key.as_text() == Some("anchor"))
        };
        let current = packed_candidate_wire();
        let first = |packed: &Value| -> Value {
            de::from_reader(first_bytes(&encode(packed)).unwrap().as_slice()).unwrap()
        };
        assert!(has_anchor(&first(&current)));
        let mut legacy = current.clone();
        edit_packed_records(&mut legacy, |records| strip_anchors(records));
        assert!(!has_anchor(&first(&legacy)));
        let search = |leader| search_with_leader(&legacy, false, leader);
        search(None).unwrap();
        search(Some(json!({"anchor": [0.0, 0.0]}))).unwrap();
        assert_eq!(search(Some(json!({}))).unwrap_err(), MISSING_LEADER_ANCHOR);
    }

    /// Fixed selection of singleton candidates skips the search, but a sliding
    /// leader still starts at its candidate's own `anchor`, which it requires.
    /// A fixed leader anchor, or no leader, keeps accepting legacy records.
    #[test]
    fn fixed_selection_requires_sliding_leader_anchors() {
        let mut singleton = packed_candidate_wire();
        *wire_field(&mut singleton, "interleave") = Value::Bool(false);
        let batches = wire_field(&mut singleton, "batches")
            .as_array_mut()
            .unwrap();
        batches.truncate(1);
        wire_field(&mut batches[0], "positions")
            .as_array_mut()
            .unwrap()
            .truncate(1);
        edit_packed_records(&mut singleton, |records| records.truncate(1));
        let mut legacy = singleton.clone();
        edit_packed_records(&mut legacy, |records| strip_anchors(records));

        let sliding = || Some(json!({}));
        let pinned = || Some(json!({"anchor": [0.0, 0.0]}));
        search_with_leader(&singleton, true, sliding()).unwrap();
        assert_eq!(
            search_with_leader(&legacy, true, sliding()).unwrap_err(),
            MISSING_LEADER_ANCHOR
        );
        for leader in [pinned(), None] {
            let result: Value = de::from_reader(
                search_with_leader(&legacy, true, leader)
                    .unwrap()
                    .as_slice(),
            )
            .unwrap();
            let selected = result
                .as_map()
                .unwrap()
                .iter()
                .find(|(key, _)| key.as_text() == Some("selected"))
                .unwrap();
            assert_eq!(selected.1.as_array().unwrap().len(), 1);
        }
    }

    /// Rewrites the decoded records of every batch of a packed candidate wire.
    fn edit_packed_records(packed: &mut Value, mut edit: impl FnMut(&mut Vec<Value>)) {
        for batch in wire_field(packed, "batches").as_array_mut().unwrap() {
            let candidates = wire_field(batch, "candidates");
            let mut records: Vec<Value> = de::from_reader(
                candidates
                    .as_bytes()
                    .expect("generated candidates are packed bytes")
                    .as_slice(),
            )
            .unwrap();
            edit(&mut records);
            *candidates = Value::Bytes(graph_api::encode_cbor(&Value::Array(records)).unwrap());
        }
    }

    /// Drops `anchor`, as packed candidates from before half-edge leaders do.
    fn strip_anchors(records: &mut [Value]) {
        for record in records {
            record
                .as_map_mut()
                .unwrap()
                .retain(|(key, _)| key.as_text() != Some("anchor"));
        }
    }

    /// Searches, or with `fixed` selects, one label of `candidates` with an
    /// optional `leader`.
    fn search_with_leader(
        candidates: &Value,
        fixed: bool,
        leader: Option<JsonValue>,
    ) -> Result<Vec<u8>, String> {
        let encode = |value: &Value| graph_api::encode_cbor(value).unwrap();
        let math = encode(&wire_value(json!({
            "temperatures": vec![0.1; 84], "exponentials": [], "pair-padding": 0.35,
        })));
        let mut geometry = collision_wire(candidates.clone());
        *wire_field(&mut geometry, "fixed") = Value::Bool(fixed);
        if let Some(leader) = leader {
            wire_field(&mut geometry, "placements")
                .as_array_mut()
                .unwrap()[0]
                .as_map_mut()
                .unwrap()
                .push(("leader".into(), wire_value(leader)));
        }
        search_bytes(&encode(&geometry), &math)
    }

    #[test]
    fn candidate_frames_and_attachment_layers_accept_opaque_packets() {
        use ciborium::Value;
        let mut structured = candidate_wire();
        let segment = wire_value(serde_json::json!({
            "start":[-1,0],"control-start":[0,0],"control-end":[1,0],"end":[2,0]
        }));
        let attachment = wire_field(&mut structured, "attachment");
        *wire_field(attachment, "paths") =
            Value::Array(vec![Value::Array(vec![segment]), Value::Array(Vec::new())]);
        let encode = |value: &Value| crate::graph_api::encode_cbor(value).unwrap();
        let expected = candidates_bytes(&encode(&structured)).unwrap();
        let mut packed = structured;
        let frames = wire_field(&mut packed, "frames");
        *frames = Value::Bytes(encode(frames));
        let paths = wire_field(wire_field(&mut packed, "attachment"), "paths");
        let layers = Value::Array(
            paths
                .as_array()
                .unwrap()
                .iter()
                .cloned()
                .map(|segments| {
                    Value::Map(vec![
                        ("path".into(), Value::Null),
                        ("segments".into(), segments),
                    ])
                })
                .collect(),
        );
        *paths = Value::Bytes(encode(&layers));
        assert_eq!(candidates_bytes(&encode(&packed)).unwrap(), expected);
    }
    #[test]
    fn packed_records_preserve_numeric_types_footprints_and_interleaving() {
        use ciborium::Value;
        let mut packed = packed_candidate_wire();
        let footprints = wire_value(serde_json::json!((0..4)
            .map(|i| vec![serde_json::json!({
                "left":i,"right":i+1,"bottom":0,"top":1
            })])
            .collect::<Vec<_>>()));
        *wire_field(&mut packed, "footprints") = footprints.clone();
        let mut records = candidate_records(packed.clone());
        let expected_sides = [
            Value::Integer(1.into()),
            Value::Float(-1.0),
            Value::Integer(1.into()),
            Value::Float(-1.0),
        ];
        for (i, record) in records.iter_mut().enumerate() {
            assert_eq!(wire_field(record, "side"), &expected_sides[i]);
            assert_eq!(
                wire_field(record, "path-index"),
                &Value::Integer((7 + i % 2).into())
            );
            assert_eq!(
                wire_field(record, "arrow-bounds"),
                &footprints.as_array().unwrap()[[0, 2, 1, 3][i]]
            );
            let at = wire_field(record, "at");
            if i < 2 {
                assert_eq!(at, &Value::Integer(0.into()));
            } else {
                assert_eq!(at.as_float().unwrap().to_bits(), (-0.0_f64).to_bits());
            }
            assert!(wire_field(record, "corners")
                .as_array()
                .unwrap()
                .iter()
                .all(|p| p.as_array().unwrap().len() == 3));
        }
        let expected = crate::graph_api::encode_cbor(&records[0]).unwrap();
        assert_eq!(
            first_bytes(&crate::graph_api::encode_cbor(&packed).unwrap()).unwrap(),
            expected
        );
        *wire_field(&mut packed, "footprints") =
            Value::Bytes(crate::graph_api::encode_cbor(&footprints).unwrap());
        assert_eq!(
            crate::graph_api::encode_cbor(&candidate_records(packed)).unwrap(),
            crate::graph_api::encode_cbor(&records).unwrap()
        );
    }
    #[test]
    fn packed_and_structured_search_keep_identical_selected_records() {
        use ciborium::Value;
        let packed = packed_candidate_wire();
        let records = candidate_records(packed.clone());
        let math = crate::graph_api::encode_cbor(&serde_json::json!({
            "temperatures":(0..84).map(|s|0.15*0.9_f64.powi(s)).collect::<Vec<_>>(),
            "exponentials":[],"pair-padding":0.35
        }))
        .unwrap();
        let request =
            |candidates| crate::graph_api::encode_cbor(&collision_wire(candidates)).unwrap();
        let expected = search_bytes(&request(Value::Array(records.clone())), &math).unwrap();
        assert_eq!(search_bytes(&request(packed), &math).unwrap(), expected);
        let mut custom = records;
        for record in &mut custom {
            record.as_map_mut().unwrap().push((
                "custom-key".into(),
                Value::Integer(9007199254740993_i64.into()),
            ));
        }
        let reply = search_bytes(&request(Value::Array(custom)), &math).unwrap();
        let mut reply: Value = ciborium::de::from_reader(reply.as_slice()).unwrap();
        let selected = &mut wire_field(&mut reply, "selected").as_array_mut().unwrap()[0];
        assert_eq!(
            wire_field(selected, "custom-key"),
            &Value::Integer(9007199254740993_i64.into())
        );
        assert!(wire_field(selected, "corners")
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p.as_array().unwrap()[2] == Value::Float(0.7)));
    }
    #[test]
    fn ordinary_search_projects_corner_maps_and_extra_coordinates_without_rewriting_them() {
        use ciborium::Value;
        let mut reference = candidate_records(packed_candidate_wire());
        for record in &mut reference {
            for corner in wire_field(record, "corners").as_array_mut().unwrap() {
                corner.as_array_mut().unwrap().truncate(2);
            }
        }
        let math = crate::graph_api::encode_cbor(&serde_json::json!({
            "temperatures":(0..84).map(|s|0.15*0.9_f64.powi(s)).collect::<Vec<_>>(),
            "exponentials":[],"pair-padding":0.35
        }))
        .unwrap();
        let request = |records| {
            let mut geometry = collision_wire(Value::Array(records));
            *wire_field(&mut geometry, "edge-lines") = wire_value(serde_json::json!([
                {"start":[-1,0.2],"end":[2,0.2],"radius":0.015}
            ]));
            crate::graph_api::encode_cbor(&geometry).unwrap()
        };
        let expected = search_bytes(&request(reference.clone()), &math).unwrap();
        let mut expected_value: Value = ciborium::de::from_reader(expected.as_slice()).unwrap();
        let expected_corners = wire_field(
            &mut wire_field(&mut expected_value, "selected")
                .as_array_mut()
                .unwrap()[0],
            "corners",
        )
        .clone();
        for map_corners in [false, true] {
            let mut records = reference.clone();
            for record in &mut records {
                for corner in wire_field(record, "corners").as_array_mut().unwrap() {
                    let coordinates = corner.as_array().unwrap();
                    // Typst's _point only reads x/y, even when other components
                    // are nonnumeric. Preserve those components in the result.
                    *corner = if map_corners {
                        Value::Map(vec![
                            ("x".into(), coordinates[0].clone()),
                            ("y".into(), coordinates[1].clone()),
                            ("ignored".into(), Value::Text("kept".into())),
                        ])
                    } else {
                        Value::Array(vec![
                            coordinates[0].clone(),
                            coordinates[1].clone(),
                            Value::Float(0.7),
                            Value::Text("kept".into()),
                        ])
                    };
                }
            }
            let actual = search_bytes(&request(records.clone()), &math).unwrap();
            let mut actual: Value = ciborium::de::from_reader(actual.as_slice()).unwrap();
            let chosen = usize::try_from(
                wire_field(&mut actual, "choices").as_array().unwrap()[0]
                    .as_integer()
                    .unwrap(),
            )
            .unwrap();
            let selected = &mut wire_field(&mut actual, "selected").as_array_mut().unwrap()[0];
            assert_eq!(
                wire_field(selected, "corners"),
                wire_field(&mut records[chosen], "corners")
            );
            *wire_field(selected, "corners") = expected_corners.clone();
            assert_eq!(crate::graph_api::encode_cbor(&actual).unwrap(), expected);
        }
    }
    #[test]
    fn singleton_selection_preserves_arbitrary_records_without_scoring() {
        use ciborium::Value;
        for record in [
            Value::Map(vec![("custom".into(), Value::Integer(7.into()))]),
            Value::Map(vec![
                ("cost".into(), Value::Float(-0.0)),
                ("custom".into(), Value::Text("kept".into())),
            ]),
            Value::Map(vec![("cost".into(), Value::Float(f64::INFINITY))]),
        ] {
            let mut geometry = collision_wire(Value::Array(vec![record.clone()]));
            *wire_field(&mut geometry, "fixed") = Value::Bool(true);
            let geometry = crate::graph_api::encode_cbor(&geometry).unwrap();
            let math = crate::graph_api::encode_cbor(
                &serde_json::json!({"temperatures":[],"exponentials":[],"pair-padding":0.35}),
            )
            .unwrap();
            let output = search_bytes(&geometry, &math).unwrap();
            let mut output: Value = ciborium::de::from_reader(output.as_slice()).unwrap();
            assert_eq!(
                crate::graph_api::encode_cbor(wire_field(&mut output, "selected")).unwrap(),
                crate::graph_api::encode_cbor(&Value::Array(vec![record])).unwrap()
            );
            assert_eq!(
                wire_field(&mut output, "missing"),
                &Value::Array(Vec::new())
            );
        }
    }
    #[test]
    fn malformed_packed_candidate_counts_are_rejected() {
        use ciborium::Value;
        let mut packed = packed_candidate_wire();
        *wire_field(&mut packed, "footprints") = Value::Array(Vec::new());
        assert!(CandidateRecords::from_value(packed).is_err());
        let mut packed = packed_candidate_wire();
        wire_field(&mut packed, "batches")
            .as_array_mut()
            .unwrap()
            .pop();
        assert!(CandidateRecords::from_value(packed).is_err());
        let mut packed = packed_candidate_wire();
        let batch = &mut wire_field(&mut packed, "batches").as_array_mut().unwrap()[0];
        wire_field(batch, "positions").as_array_mut().unwrap().pop();
        assert!(CandidateRecords::from_value(packed).is_err());
    }

    #[test]
    fn cached_pair_costs_preserve_ordered_bits_and_eviction() {
        let box_at = |x: f64, y: f64, width: f64, height: f64| Bounds {
            left: x,
            right: x + width,
            bottom: y,
            top: y + height,
        };
        for padding in [0.0, -0.0, 0.2, -0.1, f64::INFINITY, f64::NAN] {
            let spec = CollisionSpec {
                fixed: false,
                edge_lines: Vec::new(),
                obstacles: Vec::new(),
                fixed_arrows: Vec::new(),
                label_padding: 0.0,
                obstacle_padding: 0.0,
                coordinated: true,
                placements: (0..4)
                    .map(|label| CollisionLabel {
                        leader: None,
                        records: CandidateRecords::Expanded(Vec::new()),
                        label_padding: None,
                        edge: None,
                        candidates: (0..5)
                            .map(|choice| {
                                let x = label as f64 * 0.3 + choice as f64 * 0.15;
                                let y = label as f64 * 0.2 - choice as f64 * 0.25;
                                CollisionCandidate {
                                    anchor: None,
                                    bounds: if choice == 4 {
                                        box_at(x, y, f64::INFINITY, f64::INFINITY)
                                    } else {
                                        box_at(x, y, 0.7, 0.3)
                                    },
                                    cost: ciborium::Value::Integer(0.into()),
                                    corners: None,
                                    arrow_bounds: vec![
                                        box_at(x - 0.2, y, 0.8, 0.2),
                                        box_at(x + 0.1, y - 0.1, 0.3, 0.8),
                                    ],
                                    arrow_lines: Vec::new(),
                                }
                            })
                            .collect(),
                    })
                    .collect(),
            };
            let mut geometry = spec.geometry(padding).unwrap();
            for capacity in [geometry.pair_cost_cache.len(), 1] {
                geometry.pair_cost_cache.truncate(capacity);
                for i in 0..4 {
                    for choice in 0..5 {
                        for j in (0..4).rev() {
                            for other in (0..5).rev() {
                                let expected =
                                    geometry.compute_pair_cost(i, choice, j, other, padding);
                                for _ in 0..2 {
                                    assert_eq!(
                                        geometry.pair_cost(i, choice, j, other, padding).to_bits(),
                                        expected.to_bits()
                                    );
                                }
                            }
                        }
                    }
                }
            }
            // A different padding must not reuse an entry from the prepared geometry.
            assert_eq!(
                geometry.pair_cost(0, 0, 1, 0, 0.7).to_bits(),
                geometry.compute_pair_cost(0, 0, 1, 0, 0.7).to_bits()
            );
        }
    }

    /// Deterministic coordinates in [-span, span) for the grid invariant.
    fn sampler(seed: u64) -> impl FnMut(f64) -> f64 {
        let mut state = seed;
        move |span| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            span * ((state >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0)
        }
    }

    fn sample_box(next: &mut impl FnMut(f64) -> f64, span: f64) -> Bounds {
        let (x, y) = (next(span), next(span));
        let (width, height) = (next(1.0).abs(), next(1.0).abs());
        Bounds {
            left: x,
            right: x + width,
            bottom: y,
            top: y + height,
        }
    }

    #[test]
    fn line_grid_returns_every_line_passing_the_bounding_test() {
        let mut next = sampler(11);
        let lines: Vec<_> = (0..400)
            .map(|index| StrokeLine {
                start: Point(next(5.0), next(5.0)),
                end: if index % 7 == 0 {
                    Point(f64::NAN, 0.0)
                } else {
                    Point(next(5.0), next(5.0))
                },
                radius: next(0.2).abs(),
            })
            .collect();
        let grid = LineGrid::new(&lines);
        let mut near = Vec::new();
        for _ in 0..500 {
            let bounds = sample_box(&mut next, 5.0);
            grid.near_into(bounds, &mut near);
            assert!(near.windows(2).all(|pair| pair[0] < pair[1]));
            for (index, line) in lines.iter().enumerate() {
                let extent = line.extent();
                let rejected = extent.right < bounds.left
                    || extent.left > bounds.right
                    || extent.top < bounds.bottom
                    || extent.bottom > bounds.top;
                assert!(
                    rejected || near.binary_search(&index).is_ok(),
                    "line {index}"
                );
            }
        }
    }

    #[test]
    fn painted_strokes_flatten_in_drawable_order_with_closures() {
        let payload = serde_json::json!({
            "strokes": [{
                "radius": 0.25,
                "segments": [[
                    [0.0, 0.0, 0.0],
                    true,
                    [
                        ["l", [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
                        ["x", [9.0, 9.0, 0.0]],
                        ["c", [1.0, 2.0, 0.0], [0.0, 2.0, 0.0], [0.0, 1.0, 0.0]]
                    ]
                ]]
            }],
            "accuracy": 0.005
        });
        let cbor = crate::graph_api::encode_cbor(&payload).unwrap();
        let spec: StrokeLinesSpec = ciborium::de::from_reader(cbor.as_slice()).unwrap();
        let lines = spec.lines().unwrap();
        let cubic = CubicSegment {
            start: Point(1.0, 1.0),
            control_start: Point(1.0, 2.0),
            control_end: Point(0.0, 2.0),
            end: Point(0.0, 1.0),
        };
        let identity = Transform(std::array::from_fn(|row| {
            std::array::from_fn(|column| if row == column { 1.0 } else { 0.0 })
        }));
        let mut expected = vec![[[0.0, 0.0], [1.0, 0.0]], [[1.0, 0.0], [1.0, 1.0]]];
        expected.extend(cubic.lines(&identity, 0.005));
        expected.push([[0.0, 1.0], [0.0, 0.0]]);
        let actual: Vec<_> = lines.iter().map(|line| [line.start, line.end]).collect();
        assert_eq!(actual, expected);
        assert!(lines.iter().all(|line| line.radius == 0.25));
    }

    #[test]
    fn finite_edge_intersection_preserves_cost_types_and_search_addition() {
        let mut candidate = CollisionCandidate {
            anchor: None,
            bounds: Bounds {
                left: -1.0,
                right: 1.0,
                bottom: -0.5,
                top: 0.5,
            },
            corners: Some([
                Point(-1.0, 0.5),
                Point(1.0, 0.5),
                Point(-1.0, -0.5),
                Point(1.0, -0.5),
            ]),
            cost: ciborium::Value::Integer(2.into()),
            arrow_bounds: Vec::new(),
            arrow_lines: Vec::new(),
        };
        let mut scratch = Vec::new();
        assert!(matches!(
            candidate.edge_intersection(&[], &LineGrid::new(&[]), &mut scratch),
            Cost::Integer(0)
        ));
        let lines = vec![StrokeLine {
            start: Point(-2.0, 0.0),
            end: Point(2.0, 0.0),
            radius: 0.0,
        }];
        let grid = LineGrid::new(&lines);
        assert_eq!(
            candidate
                .edge_intersection(&lines, &grid, &mut scratch)
                .float(),
            12.0
        );
        candidate.corners = Some([Point(0.0, 0.0); 4]);
        assert!(matches!(
            candidate.edge_intersection(&lines, &grid, &mut scratch),
            Cost::Integer(0)
        ));
        candidate.corners = None;
        let mut spec = CollisionSpec {
            fixed: false,
            edge_lines: lines,
            placements: vec![CollisionLabel {
                leader: None,
                records: CandidateRecords::Expanded(Vec::new()),
                label_padding: None,
                candidates: vec![candidate],
                edge: None,
            }],
            obstacles: Vec::new(),
            label_padding: 0.0,
            obstacle_padding: 0.0,
            fixed_arrows: Vec::new(),
            coordinated: false,
        };
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Integer(2.into())
        );
        spec.placements[0].candidates[0].corners = Some([
            Point(-1.0, 0.5),
            Point(1.0, 0.5),
            Point(-1.0, -0.5),
            Point(1.0, -0.5),
        ]);
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Float(14.0)
        );
        spec.edge_lines[0].start.1 = 2.0;
        spec.edge_lines[0].end.1 = 2.0;
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Float(2.0)
        );
    }

    #[test]
    fn path_lines_keep_empty_segments_and_cap_subdivision_depth() {
        let mut spec = PathLinesSpec {
            segments: Vec::new(),
            transform: Transform([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            accuracy: 0.0,
        };
        assert!(spec.lines().is_empty());
        spec.segments.push(CubicSegment {
            start: Point(2.0, 3.0),
            control_start: Point(2.0, 3.0),
            control_end: Point(2.0, 3.0),
            end: Point(2.0, 3.0),
        });
        spec.segments.push(CubicSegment {
            start: Point(0.0, 0.0),
            control_start: Point(0.0, 1.0),
            control_end: Point(1.0, 1.0),
            end: Point(1.0, 0.0),
        });
        let lines = spec.lines();
        assert_eq!(lines[0], [[[2.0, 3.0], [2.0, 3.0]]]);
        assert_eq!(lines[1].len(), 1 << 10);
        assert_eq!(lines[1][0][0], [0.0, 0.0]);
        assert_eq!(lines[1].last().unwrap()[1], [1.0, 0.0]);
        for pair in lines[1].windows(2) {
            assert_eq!(pair[0][1], pair[1][0]);
        }
        spec.transform = Transform([
            [-2.0, 0.5, 0.0, 1.0],
            [0.0, 3.0, 0.0, -4.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ]);
        assert_eq!(spec.lines()[0], [[[-1.5, 5.0], [-1.5, 5.0]]]);
    }

    #[test]
    fn exponential_checks_keep_strict_acceptance_and_inclusive_rejection_bounds() {
        let mut check = ExponentialCheck::new(0.0);
        assert!(check.accept(0.75));
        assert!(!check.accept(1.0));
        assert!(check.accept(0.0));
        assert!(!check.accept(2.0));
        assert_eq!((check.lower, check.upper), (Some(0.75), Some(1.0)));
        for argument in [f64::NEG_INFINITY, f64::NAN] {
            let mut check = ExponentialCheck::new(argument);
            assert!(!check.accept(0.0));
            assert!(!check.accept(0.5));
            assert_eq!((check.lower, check.upper), (None, Some(0.0)));
        }
    }

    #[test]
    fn host_exponentials_override_speculation_and_finish_a_verified_search() {
        let candidate = |left, cost| CollisionCandidate {
            anchor: None,
            corners: None,
            bounds: Bounds {
                left,
                right: left + 1.0,
                bottom: 0.0,
                top: 1.0,
            },
            cost: ciborium::Value::Float(cost),
            arrow_bounds: Vec::new(),
            arrow_lines: Vec::new(),
        };
        // Either single move raises the energy, but taking both lowers it.
        let geometry = CollisionSpec {
            fixed: false,
            edge_lines: Vec::new(),
            placements: vec![
                CollisionLabel {
                    leader: None,
                    records: CandidateRecords::Expanded(Vec::new()),
                    label_padding: None,
                    candidates: vec![candidate(0.0, 0.001), candidate(10.9995, 0.0)],
                    edge: None,
                },
                CollisionLabel {
                    leader: None,
                    records: CandidateRecords::Expanded(Vec::new()),
                    label_padding: None,
                    candidates: vec![candidate(10.0, 0.001), candidate(0.9995, 0.0)],
                    edge: None,
                },
            ],
            obstacles: vec![],
            label_padding: 0.0,
            obstacle_padding: 0.0,
            fixed_arrows: Vec::new(),
            coordinated: false,
        }
        .geometry(0.0)
        .unwrap();
        let mut math = SearchMath {
            temperatures: (0..84).map(|sweep| 0.15 * 0.9_f64.powi(sweep)).collect(),
            exponentials: vec![],
            pair_padding: 0.0,
        };
        let predicted = geometry.search(&math).unwrap();
        assert_eq!(predicted.choices, [1, 1]);
        assert!(!predicted.missing.is_empty());
        let mut result = predicted;
        // Deliberately supply host answers that reject every uphill proposal.
        // This forces a different path, exercising correction after a prediction
        // differs, rather than only the usual two identical executions.
        for _ in 0..=160 {
            if result.missing.is_empty() {
                break;
            }
            math.exponentials
                .extend(result.missing.iter().map(|check| (check.argument, 0.0)));
            result = geometry.search(&math).unwrap();
        }
        assert!(result.missing.is_empty());
        assert_eq!(result.choices, [0, 0]);
        assert_eq!(
            result.costs,
            [ciborium::Value::Float(0.001), ciborium::Value::Float(0.001)]
        );
        math.temperatures.pop();
        assert!(geometry.search(&math).is_err());
        assert_eq!(
            Cost::Integer(9_007_199_254_740_993)
                .subtract(Cost::Integer(9_007_199_254_740_992))
                .unwrap()
                .float(),
            1.0
        );
    }

    #[test]
    fn paired_annotations_include_arrows_and_fixed_decorations_in_collisions() {
        let bounds = |left| Bounds {
            left,
            right: left + 1.0,
            bottom: 0.0,
            top: 1.0,
        };
        let spec = CollisionSpec {
            fixed: false,
            edge_lines: Vec::new(),
            placements: [(0.0, 4.0), (4.0, 0.0)]
                .into_iter()
                .map(|(text, arrow)| CollisionLabel {
                    leader: None,
                    records: CandidateRecords::Expanded(Vec::new()),
                    label_padding: None,
                    candidates: vec![CollisionCandidate {
                        anchor: None,
                        corners: None,
                        bounds: bounds(text),
                        cost: ciborium::Value::Integer(0.into()),
                        arrow_bounds: vec![bounds(arrow)],
                        arrow_lines: Vec::new(),
                    }],
                    edge: None,
                })
                .collect(),
            obstacles: vec![Obstacle {
                bounds: bounds(4.0),
                edge: None,
                self_loop: false,
            }],
            label_padding: 0.25,
            obstacle_padding: 0.0,
            fixed_arrows: vec![bounds(4.0)],
            coordinated: true,
        };
        let geometry = spec.geometry(0.0).unwrap();
        // The two texts are disjoint, but each arrow intersects the other text.
        assert_eq!(geometry.pair_cost(0, 0, 1, 0, 0.0), 4.0);
        assert_eq!(geometry.pair_cost(1, 0, 0, 0, 0.0), 4.0);
        // An arrow outside the text envelope still collides with fixed geometry.
        assert_eq!(geometry.costs[0][0], ciborium::Value::Float(2.0));
        assert_eq!(geometry.costs[1][0], ciborium::Value::Float(3.0));
        assert_eq!(geometry.arrows[0][0], [bounds(4.0)]);
        assert_eq!(geometry.boxes[0][0], bounds(0.0).expanded(0.25));
    }

    #[test]
    fn coordinated_proposals_cross_a_barrier_without_single_uphill_moves() {
        let candidate = |left, cost| CollisionCandidate {
            anchor: None,
            corners: None,
            bounds: Bounds {
                left,
                right: left + 1.0,
                bottom: 0.0,
                top: 1.0,
            },
            cost: ciborium::Value::Float(cost),
            arrow_bounds: Vec::new(),
            arrow_lines: Vec::new(),
        };
        let spec = CollisionSpec {
            fixed: false,
            edge_lines: Vec::new(),
            placements: vec![
                CollisionLabel {
                    leader: None,
                    records: CandidateRecords::Expanded(Vec::new()),
                    label_padding: None,
                    candidates: vec![candidate(0.0, 1.0), candidate(10.0, 0.0)],
                    edge: None,
                },
                CollisionLabel {
                    leader: None,
                    records: CandidateRecords::Expanded(Vec::new()),
                    label_padding: None,
                    candidates: vec![candidate(10.0, 1.0), candidate(0.0, 0.0)],
                    edge: None,
                },
            ],
            obstacles: Vec::new(),
            label_padding: 0.0,
            obstacle_padding: 0.0,
            fixed_arrows: Vec::new(),
            coordinated: true,
        };
        let geometry = spec.geometry(0.0).unwrap();
        let mut math = SearchMath {
            temperatures: (0..84).map(|sweep| 0.15 * 0.9_f64.powi(sweep)).collect(),
            exponentials: Vec::new(),
            pair_padding: 0.0,
        };
        let mut result = geometry.search(&math).unwrap();
        // Certify a host policy rejecting all uphill/tied moves. A simultaneous
        // exchange is the only descending route out of the initial arrangement.
        for _ in 0..1000 {
            if result.missing.is_empty() {
                break;
            }
            math.exponentials
                .extend(result.missing.iter().map(|check| (check.argument, 0.0)));
            result = geometry.search(&math).unwrap();
        }
        assert!(result.missing.is_empty());
        assert_eq!(result.choices, [1, 1]);
        assert_eq!(
            result.costs,
            [ciborium::Value::Float(0.0), ciborium::Value::Float(0.0)]
        );
    }

    #[test]
    fn obstacle_boxes_keep_degenerate_segments_and_handle_empty_paths() {
        let mut spec = ObstacleSpec {
            segments: vec![CubicSegment {
                start: Point(2.0, 3.0),
                control_start: Point(2.0, 3.0),
                control_end: Point(2.0, 3.0),
                end: Point(2.0, 3.0),
            }],
            transform: Transform([
                [2.0, 0.5, 0.0, 1.0],
                [-0.25, 3.0, 0.0, -4.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            pad_x: 0.25,
            pad_y: 0.5,
        };
        assert_eq!(
            spec.boxes(),
            vec![
                Bounds {
                    left: 6.25,
                    right: 6.75,
                    bottom: 4.0,
                    top: 5.0,
                };
                12
            ]
        );
        spec.segments.clear();
        assert!(spec.boxes().is_empty());
    }

    #[test]
    fn collision_geometry_preserves_edge_ownership_and_self_loops() {
        let bounds = Bounds {
            left: 0.0,
            right: 1.0,
            bottom: 0.0,
            top: 1.0,
        };
        let edge = Some(ciborium::Value::Integer(7.into()));
        let mut spec = CollisionSpec {
            fixed: false,
            edge_lines: Vec::new(),
            placements: vec![CollisionLabel {
                leader: None,
                records: CandidateRecords::Expanded(Vec::new()),
                label_padding: None,
                candidates: vec![CollisionCandidate {
                    anchor: None,
                    corners: None,
                    bounds,
                    cost: ciborium::Value::Integer(0.into()),
                    arrow_bounds: Vec::new(),
                    arrow_lines: Vec::new(),
                }],
                edge: edge.clone(),
            }],
            obstacles: vec![Obstacle {
                bounds,
                edge,
                self_loop: false,
            }],
            label_padding: 0.25,
            obstacle_padding: 0.08,
            fixed_arrows: Vec::new(),
            coordinated: false,
        };
        let own_edge = spec.geometry(0.0).unwrap();
        assert_eq!(own_edge.costs[0][0], ciborium::Value::Integer(0.into()));
        assert_eq!(own_edge.boxes[0][0], bounds.expanded(0.25));
        assert_eq!(own_edge.areas[0], [1.0]);
        spec.obstacles[0].edge = Some(ciborium::Value::Float(7.0));
        assert_eq!(spec.geometry(0.0).unwrap().costs, own_edge.costs);
        spec.obstacles[0].self_loop = true;
        let expected = ciborium::Value::Float(1.08 * 1.08);
        assert_eq!(spec.geometry(0.0).unwrap().costs[0][0], expected);
        spec.obstacles[0].self_loop = false;
        spec.obstacles[0].edge = None;
        assert_eq!(spec.geometry(0.0).unwrap().costs[0][0], expected);
        spec.obstacles[0].bounds.left = 10.0;
        spec.obstacles[0].bounds.right = 11.0;
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Float(0.0)
        );
        spec.placements[0].candidates[0].cost = ciborium::Value::Float(-0.0);
        let ciborium::Value::Float(cost) = spec.geometry(0.0).unwrap().costs[0][0] else {
            panic!("an unowned obstacle must convert the cost to a float");
        };
        assert_eq!(cost.to_bits(), 0.0_f64.to_bits());
        spec.placements[0].candidates[0].cost = ciborium::Value::Integer(0.into());
        spec.obstacles.clear();
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Integer(0.into())
        );
    }

    #[test]
    fn collision_cost_additions_retain_the_original_order() {
        let bounds = Bounds {
            left: 0.0,
            right: 1.0,
            bottom: 0.0,
            top: 1.0,
        };
        let cost = 9_007_199_254_740_992.0;
        let spec = CollisionSpec {
            fixed: false,
            edge_lines: Vec::new(),
            placements: vec![CollisionLabel {
                leader: None,
                records: CandidateRecords::Expanded(Vec::new()),
                label_padding: None,
                candidates: vec![CollisionCandidate {
                    anchor: None,
                    corners: None,
                    bounds,
                    cost: ciborium::Value::Float(cost),
                    arrow_bounds: Vec::new(),
                    arrow_lines: Vec::new(),
                }],
                edge: None,
            }],
            obstacles: (0..3)
                .map(|_| Obstacle {
                    bounds,
                    edge: None,
                    self_loop: false,
                })
                .collect(),
            label_padding: 0.0,
            obstacle_padding: 0.0,
            fixed_arrows: Vec::new(),
            coordinated: false,
        };
        // Each individual addition rounds back to the initial value. Summing
        // obstacle penalties before adding the initial cost would change it.
        assert_eq!(
            spec.geometry(0.0).unwrap().costs[0][0],
            ciborium::Value::Float(cost)
        );
        assert_ne!(cost + 3.0, cost);
    }

    #[test]
    fn batched_finite_candidates_match_separate_geometry_calls() {
        let input = serde_json::json!({
            "frames": [
                {"point": [0.0, 0.0], "tangent": [1.0, 1.0]},
                {"point": [1.0, 0.0], "tangent": [0.0, -0.0]},
                {"point": [2.0, 0.0], "tangent": [-2.0, 1.0]}
            ],
            "positions": [0.5, 1.0, 2.0],
            "transform": [[2.0, -0.25, 0.0, 10.0], [0.5, -1.5, 0.0, -4.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]],
            "origin": [10.0, -4.0, 0.0],
            "corners": [[-2.0, 0.3, 0.0], [2.0, 0.3, 0.0], [-2.0, -0.3, 0.0], [2.0, -0.3, 0.0]],
            "total": 3.0, "preferred": 1.5, "accuracy": 0.001, "side": 1.0,
            "preferred-side": -1.0, "path-index": 2, "path-shift": 0.25,
            "gap": 0.2, "clear-box": true, "fixed": false,
            "attachment": {
                "carrier": [{"start": [-2, -2], "control-start": [-1, -1], "control-end": [1, 1], "end": [2, 2]}],
                "paths": [
                    [{"start": [-0.2, -0.2], "control-start": [-0.1, -0.1], "control-end": [0.1, 0.1], "end": [0.2, 0.2]}],
                    [{"start": [0, 0], "control-start": [2, -1], "control-end": [1, 3], "end": [2, 1]}],
                    []
                ]
            }
        });
        let encode = |value: &serde_json::Value| crate::graph_api::encode_cbor(value).unwrap();
        let flatten = |segments: &serde_json::Value| {
            let bytes = path_lines_bytes(&encode(&serde_json::json!({
                "segments": segments, "transform": input["transform"], "accuracy": input["accuracy"],
            }))).unwrap();
            let parts: Vec<Vec<[Point; 2]>> = ciborium::de::from_reader(bytes.as_slice()).unwrap();
            parts.into_iter().flatten().collect::<Vec<_>>()
        };
        let carrier = flatten(&input["attachment"]["carrier"]);
        let spec: CandidateSpec = serde_json::from_value(input.clone()).unwrap();
        let mut base: CandidateSpec = serde_json::from_value(input.clone()).unwrap();
        base.attachment = None;
        let mut expected = base.candidates().unwrap();
        let mut moved = false;
        for (index, candidate) in expected.iter_mut().enumerate() {
            let mut lines = flatten(&input["attachment"]["paths"][index]);
            lines.extend_from_slice(&carrier);
            let [x, y, _] = spec.transform.point(spec.frames[index].point);
            let request = serde_json::json!({
                "initial": spec.gap - candidate.nearest,
                "lines": lines.iter().map(|line| line.map(|Point(x,y)| [x,y])).collect::<Vec<_>>(),
                "corners": spec.corners.map(|[x,y,_]| [x,y]), "frame": [x,y],
                "outward": [candidate.outward[0],candidate.outward[1]], "gap": spec.gap,
            });
            let bytes = attachment_offset_bytes(&encode(&request)).unwrap();
            let offset: f64 = ciborium::de::from_reader(bytes.as_slice()).unwrap();
            let position =
                std::array::from_fn(|i| spec.frames[index].point[i] + candidate.normal[i] * offset);
            moved |= position != candidate.position;
            candidate.position = position;
            let center = spec.transform.point(position);
            candidate.corners = spec
                .corners
                .map(|corner| std::array::from_fn(|i| center[i] + corner[i]));
            candidate.bounds = Bounds {
                left: candidate
                    .corners
                    .iter()
                    .map(|p| p[0])
                    .fold(f64::INFINITY, f64::min),
                right: candidate
                    .corners
                    .iter()
                    .map(|p| p[0])
                    .fold(f64::NEG_INFINITY, f64::max),
                bottom: candidate
                    .corners
                    .iter()
                    .map(|p| p[1])
                    .fold(f64::INFINITY, f64::min),
                top: candidate
                    .corners
                    .iter()
                    .map(|p| p[1])
                    .fold(f64::NEG_INFINITY, f64::max),
            };
        }
        assert!(moved, "the fixture must exercise a finite-path correction");
        assert_eq!(
            candidates_bytes(&encode(&input)).unwrap(),
            crate::graph_api::encode_cbor(&expected).unwrap()
        );
        for (clear_box, fixed) in [(false, false), (true, true)] {
            let mut with_attachment: CandidateSpec = serde_json::from_value(input.clone()).unwrap();
            with_attachment.clear_box = clear_box;
            with_attachment.fixed = fixed;
            let attached =
                crate::graph_api::encode_cbor(&with_attachment.candidates().unwrap()).unwrap();
            with_attachment.attachment = None;
            assert_eq!(
                attached,
                crate::graph_api::encode_cbor(&with_attachment.candidates().unwrap()).unwrap()
            );
        }
        let mut invalid: CandidateSpec = serde_json::from_value(input).unwrap();
        invalid.attachment.as_mut().unwrap().paths.pop();
        assert!(
            matches!(invalid.candidates(), Err(error) if error.contains("attachment paths and frames"))
        );
    }

    /// A movable `4 × 6` box above a horizontal frame at `(1, 2)`, under a
    /// transform scaling by `(2, 3)` and translating by `(10, -4)`.
    fn transformed_spec() -> CandidateSpec {
        CandidateSpec {
            attachment: None,
            endpoint_direction: None,
            frames: vec![Frame {
                point: [1.0, 2.0],
                tangent: [3.0, 0.0],
            }],
            positions: vec![5.0],
            transform: Transform([
                [2.0, 0.0, 0.0, 10.0],
                [0.0, 3.0, 0.0, -4.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            origin: [10.0, -4.0, 0.0],
            corners: [
                [-2.0, -3.0, 0.0],
                [2.0, -3.0, 0.0],
                [2.0, 3.0, 0.0],
                [-2.0, 3.0, 0.0],
            ],
            total: 10.0,
            preferred: 5.0,
            accuracy: 1e-6,
            side: 1.0,
            preferred_side: 1.0,
            path_index: 2,
            path_shift: 0.5,
            gap: 0.25,
            bias: 0.0,
            avoid_arrow_edges: false,
            tiers: Vec::new(),
            along: 0.0,
            clear_box: true,
            fixed: false,
        }
    }

    #[test]
    fn transformed_label_clears_its_box_and_preserves_fixed_position() {
        let mut spec = transformed_spec();
        let candidate = spec.candidates().unwrap().remove(0);
        assert_eq!(candidate.position, [1.0, 3.25]);
        assert_eq!(candidate.normal, [0.0, 1.0]);
        assert_eq!(candidate.outward, [0.0, 3.0, 0.0]);
        assert_eq!(candidate.nearest, -1.0);
        assert_eq!(
            candidate.corners,
            [
                [10.0, 2.75, 0.0],
                [14.0, 2.75, 0.0],
                [14.0, 8.75, 0.0],
                [10.0, 8.75, 0.0],
            ]
        );
        assert_eq!(
            (candidate.bounds.left, candidate.bounds.right),
            (10.0, 14.0)
        );
        assert_eq!(
            (candidate.bounds.bottom, candidate.bounds.top),
            (2.75, 8.75)
        );
        assert_eq!(candidate.path_shift, 0.5);
        assert_eq!(candidate.cost, 0.0);
        spec.fixed = true;
        assert_eq!(spec.candidates().unwrap()[0].position, [1.0, 2.0]);
        // A dangling endpoint is a frame for an outward label, even when pinned.
        spec.endpoint_direction = Some(Point(3.0, 0.0));
        spec.clear_box = false;
        let endpoint = spec.candidates().unwrap().remove(0);
        assert_eq!(endpoint.normal, [1.0, 0.0]);
        assert_eq!(endpoint.position, [2.25, 2.0]);
        assert_eq!(endpoint.nearest, -1.0);
        spec.positions.clear();
        assert!(matches!(spec.candidates(), Err(error) if error.contains("equal lengths")));
    }

    #[test]
    fn trailing_label_draws_at_its_box_center_from_its_carrier_point() {
        // Typst paints the content at `position` under the transform: a label
        // trailing forward or back must land at its moved box's center, while
        // its leader still starts at the untrailed frame point.
        for (along, position, (left, right)) in [
            (1.0, [2.0, 3.25], (12.0, 16.0)),
            (-1.0, [0.0, 3.25], (8.0, 12.0)),
        ] {
            let spec = CandidateSpec {
                along,
                ..transformed_spec()
            };
            let candidate = spec.candidates().unwrap().remove(0);
            assert_eq!(candidate.position, position, "along {along}");
            assert_eq!(
                (candidate.bounds.left, candidate.bounds.right),
                (left, right),
                "along {along}"
            );
            assert_eq!(
                (candidate.bounds.bottom, candidate.bounds.top),
                (2.75, 8.75),
                "along {along}"
            );
            let [x, y, _] = spec.transform.point(candidate.position);
            let Bounds {
                left,
                right,
                bottom,
                top,
            } = candidate.bounds;
            assert_eq!(
                [x, y],
                [(left + right) / 2.0, (bottom + top) / 2.0],
                "along {along}"
            );
            assert_eq!(candidate.anchor, Some([12.0, 2.0]), "along {along}");
        }
    }

    #[test]
    fn non_finite_along_is_rejected() {
        for along in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let spec = CandidateSpec {
                along,
                ..transformed_spec()
            };
            assert!(
                matches!(spec.candidates(), Err(error) if error.contains("`along` must be finite")),
                "along {along}"
            );
            // The plugin entry point decodes into the same spec.
            let mut wire = candidate_wire();
            wire.as_map_mut()
                .unwrap()
                .push((Value::from("along"), Value::Float(along)));
            let bytes = graph_api::encode_cbor(&wire).unwrap();
            assert!(
                matches!(candidates_bytes(&bytes), Err(error) if error.contains("`along` must be finite")),
                "along {along}"
            );
        }
    }

    #[test]
    fn candidate_bias_and_arrow_edge_scoring_behave() {
        let mut spec = CandidateSpec {
            attachment: None,
            endpoint_direction: None,
            frames: vec![Frame {
                point: [0.0, 0.0],
                tangent: [1.0, 0.0],
            }],
            positions: vec![1.0],
            transform: Transform([
                [1.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0, 0.0],
                [0.0, 0.0, 1.0, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ]),
            origin: [0.0, 0.0, 0.0],
            corners: [
                [-0.5, -0.2, 0.0],
                [0.5, -0.2, 0.0],
                [-0.5, 0.2, 0.0],
                [0.5, 0.2, 0.0],
            ],
            total: 2.0,
            preferred: 1.0,
            accuracy: 1e-4,
            side: 1.0,
            preferred_side: 1.0,
            path_index: 0,
            path_shift: 0.0,
            gap: 0.2,
            bias: 0.08,
            avoid_arrow_edges: false,
            tiers: Vec::new(),
            along: 0.0,
            clear_box: true,
            fixed: false,
        };
        assert_eq!(spec.candidates().unwrap()[0].cost, 0.08);
        spec.bias = 0.0;
        assert_eq!(spec.candidates().unwrap()[0].cost, 0.0);

        let lines = vec![StrokeLine {
            start: Point(-2.0, 0.0),
            end: Point(2.0, 0.0),
            radius: 0.02,
        }];
        let grid = LineGrid::new(&lines);
        // Parallel momentum arrow at 0.35 offset incurs zero penalty.
        let parallel = CollisionCandidate {
            anchor: None,
            bounds: Bounds {
                left: -0.5,
                right: 0.5,
                bottom: 0.5,
                top: 0.9,
            },
            corners: None,
            cost: ciborium::Value::Integer(0.into()),
            arrow_bounds: Vec::new(),
            arrow_lines: vec![[Point(-0.4, 0.35), Point(0.4, 0.35)]],
        };
        let mut scratch = Vec::new();
        assert!(matches!(
            parallel.edge_intersection(&lines, &grid, &mut scratch),
            Cost::Integer(0)
        ));
        // Arrow crossing the stroke line incurs a substantial positive penalty.
        let crossing = CollisionCandidate {
            arrow_lines: vec![[Point(0.0, -0.5), Point(0.0, 0.5)]],
            ..parallel
        };
        assert!(
            crossing
                .edge_intersection(&lines, &grid, &mut scratch)
                .float()
                >= 1.5
        );
    }

    /// Typst packs a two-sided carrier label as `[left, right, left tiers,
    /// right tiers]`; it must alternate sides exactly as native SVG's
    /// `carrier_label_candidates` does, for the base and for each tier.
    #[cfg(feature = "svg")]
    #[test]
    fn packed_carrier_tiers_interleave_like_native_svg() {
        let frames = [
            ([-1.0, 0.0], [1.0, 0.0]),
            ([0.0, 0.0], [1.0, 0.0]),
            ([1.0, 0.0], [1.0, 0.0]),
        ];
        let positions = [0.0, 1.0, 2.0];
        let corners = [
            [-0.4, 0.2, 0.0],
            [0.4, 0.2, 0.0],
            [-0.4, -0.2, 0.0],
            [0.4, -0.2, 0.0],
        ];
        let tiers = [(0.3, 0.1), (0.6, 0.2)];
        let carrier = [([-2.0, 0.0], [-1.0, 0.0], [1.0, 0.0], [2.0, 0.0])];
        let empty = vec![Vec::new(); positions.len()];
        let native_side = |side: f64, tiers: &[(f64, f64)]| {
            native::candidates_for_tiers(
                NativeCandidateInput {
                    frames: &frames,
                    positions: &positions,
                    corners,
                    total: 2.0,
                    preferred: 1.0,
                    accuracy: 0.001,
                    side,
                    preferred_side: 1.0,
                    path_index: usize::from(side < 0.0),
                    path_shift: 0.0,
                    gap: 0.15,
                    avoid_arrow_edges: false,
                    clear_box: true,
                    fixed: false,
                    endpoint_direction: None,
                    carrier: Some(&carrier),
                    arrow_paths: Some(&empty),
                    along: 0.0,
                },
                tiers,
            )
            .unwrap()
        };
        // Native order: base pairs, then each tier's pairs.
        let alternate = |left: Vec<NativeCandidate>, right| {
            left.into_iter()
                .zip(right)
                .flat_map(|(a, b)| [a, b])
                .collect::<Vec<_>>()
        };
        let mut native_order = alternate(
            native_side(1.0, &[(0.0, 0.0)]).remove(0),
            native_side(-1.0, &[(0.0, 0.0)]).remove(0),
        );
        for (left, right) in native_side(1.0, &tiers)
            .into_iter()
            .zip(native_side(-1.0, &tiers))
        {
            native_order.extend(alternate(left, right));
        }

        let batch = |side: f64, tiers: &[(f64, f64)]| {
            let spec = json!({
                "frames": frames.iter().map(|&(p, t)| json!({"point": p, "tangent": t})).collect::<Vec<_>>(),
                "positions": positions,
                "transform": [[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],
                "origin": [0.0, 0.0, 0.0],
                "corners": corners,
                "total": 2.0, "preferred": 1.0, "accuracy": 0.001,
                "side": side, "preferred-side": 1.0,
                "path-index": usize::from(side < 0.0), "path-shift": 0.0, "gap": 0.15,
                "tiers": tiers.iter().map(|&(extra, bias)| json!({"extra": extra, "bias": bias})).collect::<Vec<_>>(),
                "clear-box": true, "fixed": false,
                "attachment": {
                    "carrier": [{"start": [-2.0,0.0], "control-start": [-1.0,0.0], "control-end": [1.0,0.0], "end": [2.0,0.0]}],
                    "paths": [[], [], []]
                }
            });
            let bytes = candidates_bytes(&graph_api::encode_cbor(&spec).unwrap()).unwrap();
            // As draw.typ: a tier batch repeats its positions once per tier.
            let repeated: Vec<Value> = (0..tiers.len())
                .flat_map(|_| positions.map(Value::Float))
                .collect();
            Value::Map(vec![
                ("candidates".into(), Value::Bytes(bytes)),
                ("positions".into(), Value::Array(repeated)),
                ("side".into(), Value::Float(side)),
                (
                    "path-index".into(),
                    Value::Integer(usize::from(side < 0.0).into()),
                ),
            ])
        };
        let packed = Value::Map(vec![
            (
                "batches".into(),
                Value::Array(vec![
                    batch(1.0, &[(0.0, 0.0)]),
                    batch(-1.0, &[(0.0, 0.0)]),
                    batch(1.0, &tiers),
                    batch(-1.0, &tiers),
                ]),
            ),
            ("interleave".into(), Value::Bool(true)),
        ]);
        let packed_order = CandidateRecords::from_value(packed)
            .unwrap()
            .collision_candidates(None)
            .unwrap();
        assert_eq!(packed_order.len(), native_order.len());
        assert_eq!(packed_order.len(), 2 * positions.len() * (1 + tiers.len()));
        for (packed, native) in packed_order.iter().zip(&native_order) {
            let bounds = packed.bounds;
            assert_eq!(
                [bounds.left, bounds.right, bounds.bottom, bounds.top],
                native.bounds
            );
            assert_eq!(
                packed.cost.as_float().unwrap().to_bits(),
                native.cost.to_bits()
            );
        }

        // Unpaired or unequal batches cannot alternate.
        let odd = Value::Map(vec![
            (
                "batches".into(),
                Value::Array(vec![
                    batch(1.0, &[(0.0, 0.0)]),
                    batch(-1.0, &[(0.0, 0.0)]),
                    batch(1.0, &tiers),
                ]),
            ),
            ("interleave".into(), Value::Bool(true)),
        ]);
        assert!(CandidateRecords::from_value(odd).is_err());
    }

    #[cfg(feature = "svg")]
    #[test]
    fn native_search_matches_cbor_plugin_protocol() {
        let temps: Vec<f64> = (0..84).map(|sweep| 0.15 * 0.9f64.powi(sweep)).collect();
        let edge_lines = vec![
            native::NativeStrokeLine {
                start: [-2.0, 0.0],
                end: [2.0, 0.0],
                radius: 0.04,
            },
            native::NativeStrokeLine {
                start: [0.0, -1.5],
                end: [0.0, 1.5],
                radius: 0.04,
            },
        ];
        let frames = [
            ([-1.0, 0.0], [1.0, 0.0]),
            ([0.0, 0.0], [1.0, 0.0]),
            ([1.0, 0.0], [1.0, 0.0]),
        ];
        let positions = [0.0, 1.0, 2.0];
        let corners = [
            [-0.4, 0.2, 0.0],
            [0.4, 0.2, 0.0],
            [-0.4, -0.2, 0.0],
            [0.4, -0.2, 0.0],
        ];
        let tiers = [(0.0, 0.0), (0.3, 0.1)];
        let carrier = [([-2.0, 0.0], [-1.0, 0.0], [1.0, 0.0], [2.0, 0.0])];
        let empty = vec![Vec::new(); 3];
        let native_batches = native::candidates_for_tiers(
            native::NativeCandidateInput {
                frames: &frames,
                positions: &positions,
                corners,
                total: 2.0,
                preferred: 1.0,
                accuracy: 0.001,
                side: 1.0,
                preferred_side: 1.0,
                path_index: 0,
                path_shift: 0.0,
                gap: 0.15,
                avoid_arrow_edges: false,
                clear_box: true,
                fixed: false,
                endpoint_direction: None,
                carrier: Some(&carrier),
                arrow_paths: Some(&empty),
                along: 0.0,
            },
            &tiers,
        )
        .unwrap();
        let flat_native: Vec<_> = native_batches.into_iter().flatten().collect();

        // Compare against CBOR plugin path with identical inputs
        let wire_tiers: Vec<serde_json::Value> = tiers
            .iter()
            .map(|&(extra, bias)| serde_json::json!({"extra": extra, "bias": bias}))
            .collect();
        let cbor_spec = serde_json::json!({
            "frames": frames.iter().map(|&(p, t)| serde_json::json!({"point": p, "tangent": t})).collect::<Vec<_>>(),
            "positions": positions,
            "transform": [[1.0,0.0,0.0,0.0],[0.0,1.0,0.0,0.0],[0.0,0.0,1.0,0.0],[0.0,0.0,0.0,1.0]],
            "origin": [0.0, 0.0, 0.0],
            "corners": corners,
            "total": 2.0,
            "preferred": 1.0,
            "accuracy": 0.001,
            "side": 1.0,
            "preferred-side": 1.0,
            "path-index": 0,
            "path-shift": 0.0,
            "gap": 0.15,
            "tiers": wire_tiers,
            "clear-box": true,
            "fixed": false,
            "attachment": {
                "carrier": [{"start": [-2.0,0.0], "control-start": [-1.0,0.0], "control-end": [1.0,0.0], "end": [2.0,0.0]}],
                "paths": [[], [], []]
            }
        });
        let cbor_cands: Vec<Candidate> = ciborium::de::from_reader(
            candidates_bytes(&crate::graph_api::encode_cbor(&cbor_spec).unwrap())
                .unwrap()
                .as_slice(),
        )
        .unwrap();
        assert_eq!(flat_native.len(), cbor_cands.len());
        for (a, b) in flat_native.iter().zip(&cbor_cands) {
            assert_eq!(
                a.bounds,
                [b.bounds.left, b.bounds.right, b.bounds.bottom, b.bounds.top]
            );
            assert_eq!(a.cost.to_bits(), b.cost.to_bits());
        }

        // Compare search choices on two competing labels, the second with its
        // own smaller collision padding and a leader from each candidate's
        // anchor.
        let native_placements: Vec<native::NativeSearchPlacement<'_>> = (0..2)
            .map(|index| NativeSearchPlacement {
                label_padding: (index == 1).then_some(0.12),
                candidates: flat_native
                    .iter()
                    .map(|c| native::NativeSearchCandidate {
                        bounds: c.bounds,
                        cost: c.cost,
                        corners: c.corners.map(|[x, y, _]| [x, y]),
                        arrow_bounds: &[],
                        arrow_lines: &c.arrow_lines,
                        anchor: (index == 1).then_some(c.anchor),
                    })
                    .collect(),
            })
            .collect();
        let obs = [[-0.2, 0.2, -0.2, 0.2]];
        let native_choices = native::search(
            &native_placements,
            &obs,
            &edge_lines,
            &[],
            &native::NativeSearchParams {
                label_padding: 0.6,
                obstacle_padding: 0.08,
                pair_padding: 0.35,
                temperatures: &temps,
            },
        )
        .unwrap();

        let search_cands: Vec<serde_json::Value> = flat_native
            .iter()
            .map(|c| {
                serde_json::json!({
                    "bounds": {"left": c.bounds[0], "right": c.bounds[1], "bottom": c.bounds[2], "top": c.bounds[3]},
                    "cost": c.cost,
                    "corners": c.corners.iter().map(|p| [p[0], p[1]]).collect::<Vec<_>>(),
                    "arrow-bounds": [],
                    "arrow-lines": c.arrow_lines,
                    "anchor": c.anchor,
                })
            })
            .collect();
        let geom_cbor = crate::graph_api::encode_cbor(&serde_json::json!({
            "placements": [
                {"edge": 0, "candidates": search_cands},
                {"edge": 1, "candidates": search_cands, "label-padding": 0.12, "leader": {}},
            ],
            "obstacles": [{"left": -0.2, "right": 0.2, "bottom": -0.2, "top": 0.2}],
            "label-padding": 0.6,
            "obstacle-padding": 0.08,
            "fixed-arrows": [],
            "coordinated": true,
            "edge-lines": edge_lines.iter().map(|l| serde_json::json!({"start": l.start, "end": l.end, "radius": l.radius})).collect::<Vec<_>>(),
        }))
        .unwrap();
        let math_cbor = crate::graph_api::encode_cbor(&serde_json::json!({
            "temperatures": temps,
            "exponentials": [],
            "pair-padding": 0.35,
        }))
        .unwrap();
        #[derive(Deserialize)]
        struct Out {
            choices: Vec<usize>,
        }
        let cbor_out: Out =
            ciborium::de::from_reader(search_bytes(&geom_cbor, &math_cbor).unwrap().as_slice())
                .unwrap();
        assert_eq!(native_choices, cbor_out.choices);
    }

    /// Searches `placements` on the CBOR wire, without obstacles or edges.
    fn wire_choices(placements: JsonValue) -> Vec<usize> {
        let geometry = graph_api::encode_cbor(&json!({
            "placements": placements,
            "obstacles": [],
            "label-padding": 0.08,
            "obstacle-padding": 0.08,
            "coordinated": true,
        }))
        .unwrap();
        let math = graph_api::encode_cbor(&json!({
            "temperatures": (0..84).map(|sweep| 0.15 * 0.9_f64.powi(sweep)).collect::<Vec<_>>(),
            "exponentials": [],
            "pair-padding": 0.35,
        }))
        .unwrap();
        #[derive(Deserialize)]
        struct Out {
            choices: Vec<usize>,
        }
        let out: Out = de::from_reader(search_bytes(&geometry, &math).unwrap().as_slice()).unwrap();
        out.choices
    }

    fn wire_box(left: f64, bottom: f64, width: f64, height: f64) -> JsonValue {
        json!({
            "left": left, "right": left + width, "bottom": bottom, "top": bottom + height,
        })
    }

    #[test]
    fn leaders_reject_candidates_that_cut_another_label() {
        // A placed label sits on the straight way to the cheaper candidate.
        let placed =
            json!({"candidates": [{"bounds": wire_box(2.0, -0.5, 1.0, 1.0), "cost": 0.0}]});
        let candidates = json!([
            {"bounds": wire_box(4.0, -0.25, 1.0, 0.5), "cost": 0.0, "anchor": [4.0, 0.0]},
            {"bounds": wire_box(-0.5, 1.0, 1.0, 0.5), "cost": 0.3, "anchor": [0.0, 1.0]},
        ]);
        // Without a leader, nothing ties the label back to its half.
        let free = json!({"candidates": candidates});
        assert_eq!(wire_choices(json!([placed, free])), [0, 0]);
        // From the anchor at the origin, the first leader cuts the placed label.
        let pinned = json!({"candidates": candidates, "leader": {"anchor": [0.0, 0.0]}});
        assert_eq!(wire_choices(json!([placed, pinned])), [0, 1]);
        // Each candidate's own anchor starts its leader: the first now starts
        // past the placed label and the second still clears it.
        let sliding = json!({"candidates": candidates, "leader": {}});
        assert_eq!(wire_choices(json!([placed, sliding])), [0, 0]);
        // A leader is a line, so a label may not sit on another label's
        // leader either.
        let leading = json!({
            "candidates": [{"bounds": wire_box(4.0, -0.25, 1.0, 0.5), "cost": 0.0}],
            "leader": {"anchor": [0.0, 0.0]},
        });
        let movable = json!({"candidates": [
            {"bounds": wire_box(1.5, -0.25, 1.0, 0.5), "cost": 0.0},
            {"bounds": wire_box(1.5, 1.0, 1.0, 0.5), "cost": 0.3},
        ]});
        assert_eq!(wire_choices(json!([leading, movable])), [0, 1]);
        let unled =
            json!({"candidates": [{"bounds": wire_box(4.0, -0.25, 1.0, 0.5), "cost": 0.0}]});
        assert_eq!(wire_choices(json!([unled, movable])), [0, 0]);
        // A leader label without candidate anchors is malformed.
        let geometry = graph_api::encode_cbor(&json!({
            "placements": [{"candidates": [{"bounds": wire_box(0.0, 0.0, 1.0, 1.0), "cost": 0.0}], "leader": {}}],
            "obstacles": [],
            "label-padding": 0.08,
            "obstacle-padding": 0.08,
        }))
        .unwrap();
        let math = graph_api::encode_cbor(&json!({
            "temperatures": vec![0.1; 84], "exponentials": [], "pair-padding": 0.35,
        }))
        .unwrap();
        assert_eq!(
            search_bytes(&geometry, &math).unwrap_err(),
            "label leader candidates must have an anchor"
        );
    }

    #[test]
    fn leaders_stop_at_their_padded_box_and_cost_cuts_and_crossings() {
        let label = Bounds {
            left: 1.0,
            right: 2.0,
            bottom: -0.5,
            top: 0.5,
        };
        let leader = Leader::new(Point(0.0, 0.0), label);
        // It ends on its label's box padded by `LEADER_BOX_PAD`.
        assert!((leader.end.0 - (1.0 - LEADER_BOX_PAD)).abs() < 1e-12 && leader.end.1 == 0.0);
        assert_eq!(
            leader.label_cost(label.expanded(LEADER_BOX_PAD - 1e-9)),
            0.0
        );
        // A dot inside its padded box paints no line.
        let dot = Leader::new(Point(0.95, 0.0), label);
        assert_eq!([dot.end.0, dot.end.1], [0.95, 0.0]);
        assert!(dot.length_inside(label.expanded(LEADER_BOX_PAD)).is_some());
        // Crossing a unit box: the hit plus the depth per box size inside.
        let other = Bounds {
            left: 0.25,
            right: 0.75,
            bottom: -0.25,
            top: 0.75,
        };
        let cut = LEADER_LABEL_HIT + LEADER_LABEL_DEPTH * 0.5 / 0.5;
        assert!((leader.label_cost(other) - cut).abs() < 1e-12);
        let across = Leader {
            start: Point(0.5, -1.0),
            end: Point(0.5, 1.0),
        };
        assert!(leader.crosses(across) && across.crosses(leader));
        // Touching or collinear leaders and dots never cross.
        let touching = Leader {
            start: Point(0.5, 0.0),
            end: Point(0.5, 1.0),
        };
        assert!(!leader.crosses(touching));
        assert!(!leader.crosses(dot) && !dot.crosses(leader));
    }

    /// A label with a leader pays [`LEADER_LABEL_OVERLAP`] once its padded
    /// box meets another label's, whichever of the two has the leader; two
    /// labels without leaders keep their original overlap cost.
    #[test]
    fn leader_labels_pay_a_fixed_overlap_hit() {
        let geometry = |leader: bool| {
            let mut spec: CollisionSpec = wire_value(json!({
                "placements": [
                    {
                        "candidates": [
                            {"bounds": wire_box(0.0, 0.0, 1.0, 1.0), "cost": 0.0, "anchor": [0.5, -1.0]},
                            {"bounds": wire_box(3.0, 0.0, 1.0, 1.0), "cost": 0.0, "anchor": [3.5, -1.0]},
                        ],
                        "leader": if leader { json!({}) } else { JsonValue::Null },
                    },
                    {"candidates": [{"bounds": wire_box(0.5, 0.5, 1.0, 1.0), "cost": 0.0}]},
                ],
                "obstacles": [],
                "label-padding": 0.1,
                "obstacle-padding": 0.0,
                "coordinated": true,
            }))
            .deserialized()
            .unwrap();
            for label in &mut spec.placements {
                label.candidates = label
                    .records
                    .collision_candidates(label.leader.as_ref())
                    .unwrap();
            }
            spec.geometry(0.35).unwrap()
        };
        let (led, plain) = (geometry(true), geometry(false));
        // The leader from below stays clear of the other box.
        assert_eq!(led.leader_pair_cost(0, 0, 1, 0), LEADER_LABEL_OVERLAP);
        assert_eq!(led.leader_pair_cost(1, 0, 0, 0), LEADER_LABEL_OVERLAP);
        assert_eq!(
            led.compute_pair_cost(0, 0, 1, 0, 0.35),
            plain.compute_pair_cost(0, 0, 1, 0, 0.35) + LEADER_LABEL_OVERLAP
        );
        // Apart, only the padding's near-miss cost remains, as without leaders.
        assert_eq!(led.leader_pair_cost(0, 1, 1, 0), 0.0);
        assert_eq!(plain.leader_pair_cost(0, 0, 1, 0), 0.0);
    }

    /// A label with a leader pays [`LEADER_LABEL_OVERLAP`] for an obstacle that
    /// covers its text, but not for one that only its padding meets: it leaves a
    /// place partly behind a node for a much costlier one in open space. A label
    /// without a leader keeps its original obstacle cost.
    #[cfg(feature = "svg")]
    #[test]
    fn leader_labels_step_out_from_behind_obstacles() {
        let wire = |leader: bool| {
            let mut spec: CollisionSpec = wire_value(json!({
                "placements": [{
                    "candidates": [
                        {"bounds": wire_box(0.9, 0.0, 1.0, 1.0), "cost": 0.0, "anchor": [1.4, -1.0]},
                        {"bounds": wire_box(1.05, 0.0, 1.0, 1.0), "cost": 1.0, "anchor": [1.5, -1.0]},
                    ],
                    "leader": if leader { json!({}) } else { JsonValue::Null },
                }],
                "obstacles": [wire_box(0.0, 0.0, 1.0, 1.0)],
                "label-padding": 0.1,
                "obstacle-padding": 0.1,
                "coordinated": true,
            }))
            .deserialized()
            .unwrap();
            for label in &mut spec.placements {
                label.candidates = label
                    .records
                    .collision_candidates(label.leader.as_ref())
                    .unwrap();
            }
            let costs = &spec.geometry(0.35).unwrap().costs[0];
            costs
                .iter()
                .map(|cost| Cost::from_value(cost).unwrap().float())
                .collect::<Vec<_>>()
        };
        let (led, plain) = (wire(true), wire(false));
        assert_eq!(led[0], plain[0] + LEADER_LABEL_OVERLAP);
        assert_eq!(led[1], plain[1]);
        assert!(plain[0] < plain[1] && led[1] < led[0]);

        let candidate = |left: f64, cost: f64| native::NativeSearchCandidate {
            bounds: [left, left + 1.0, 0.0, 1.0],
            cost,
            corners: [
                [left, 0.0],
                [left + 1.0, 0.0],
                [left + 1.0, 1.0],
                [left, 1.0],
            ],
            arrow_bounds: &[],
            arrow_lines: &[],
            anchor: Some([left + 0.5, -1.0]),
        };
        let choices = native::search(
            &[native::NativeSearchPlacement {
                label_padding: None,
                candidates: vec![candidate(0.9, 0.0), candidate(1.05, 1.0)],
            }],
            &[[0.0, 1.0, 0.0, 1.0]],
            &[],
            &[],
            &native::NativeSearchParams {
                label_padding: 0.1,
                obstacle_padding: 0.1,
                pair_padding: 0.35,
                temperatures: &[0.15; 84],
            },
        )
        .unwrap();
        assert_eq!(choices, [1]);
    }

    /// Without any padding, a leader that starts on another label's edge still
    /// costs its hit: for leaders, the envelope shortcuts of `pair_cost` and
    /// `local_cost` count touching envelopes as meeting.
    #[test]
    fn leaders_touching_a_box_edge_pay_without_padding() {
        for coordinated in [true, false] {
            let wire = json!({
                "placements": [
                    {"candidates": [{"bounds": wire_box(-1.0, -0.5, 1.0, 1.0), "cost": 0.0}]},
                    {
                        "candidates": [
                            {"bounds": wire_box(1.0, -0.25, 1.0, 0.5), "cost": 0.0, "anchor": [0.0, 0.0]},
                            {"bounds": wire_box(1.0, 1.0, 1.0, 0.5), "cost": 0.3, "anchor": [0.0, 2.0]},
                        ],
                        "leader": {},
                    },
                ],
                "obstacles": [],
                "label-padding": 0.0,
                "obstacle-padding": 0.0,
                "coordinated": coordinated,
            });
            let mut spec: CollisionSpec = wire_value(wire.clone()).deserialized().unwrap();
            for label in &mut spec.placements {
                label.candidates = label
                    .records
                    .collision_candidates(label.leader.as_ref())
                    .unwrap();
            }
            let geometry = spec.geometry(0.0).unwrap();
            // The leader from the box's right edge at the origin runs right.
            for (i, choice, j, other) in [(1, 0, 0, 0), (0, 0, 1, 0)] {
                let cost = geometry.compute_pair_cost(i, choice, j, other, 0.0);
                assert!(cost >= LEADER_LABEL_HIT, "{coordinated}: {cost}");
                assert_eq!(geometry.pair_cost(i, choice, j, other, 0.0), cost);
            }
            assert_eq!(geometry.compute_pair_cost(1, 1, 0, 0, 0.0), 0.0);
            let costs: Vec<Vec<Cost>> = geometry
                .costs
                .iter()
                .map(|costs| {
                    costs
                        .iter()
                        .map(|cost| Cost::from_value(cost).unwrap())
                        .collect()
                })
                .collect();
            assert_eq!(
                geometry
                    .local_cost(&costs, 1, 0, &[0, 0], None, 0.0)
                    .float(),
                geometry.compute_pair_cost(1, 0, 0, 0, 0.0)
            );
            // The search takes the dearer candidate whose leader stays clear.
            let math = graph_api::encode_cbor(&json!({
                "temperatures": (0..84).map(|sweep| 0.15 * 0.9_f64.powi(sweep)).collect::<Vec<_>>(),
                "exponentials": [],
                "pair-padding": 0.0,
            }))
            .unwrap();
            #[derive(Deserialize)]
            struct Out {
                choices: Vec<usize>,
            }
            let out: Out = de::from_reader(
                search_bytes(&graph_api::encode_cbor(&wire).unwrap(), &math)
                    .unwrap()
                    .as_slice(),
            )
            .unwrap();
            assert_eq!(out.choices, [0, 1], "coordinated: {coordinated}");
        }
    }

    /// The uncoordinated `local_cost` shortcut skips labels beyond a label's
    /// extent. An arrow may reach past it: escaping two coincident labels by
    /// a candidate whose arrow covers a distant fixed label must still pay for
    /// that arrow, so the escape never raises the full energy. The escape is
    /// cheaper than a leader hit, so no later `make_way` would undo it.
    #[test]
    fn uncoordinated_escape_pays_for_arrows_over_distant_labels() {
        let math = graph_api::encode_cbor(&json!({
            "temperatures": (0..84).map(|sweep| 0.15 * 0.9_f64.powi(sweep)).collect::<Vec<_>>(),
            "exponentials": [],
            "pair-padding": 0.0,
        }))
        .unwrap();
        #[derive(Deserialize)]
        struct Out {
            choices: Vec<usize>,
        }
        // An arrow's footprint, sampled along its path, each piece over label 2.
        let footprint = vec![wire_box(19.0, -0.5, 3.0, 2.0); 12];
        let escape_cost = 3.0;
        assert!(escape_cost < LEADER_LABEL_HIT);
        for coordinated in [true, false] {
            let wire = json!({
                "placements": [
                    {
                        "candidates": [
                            {"bounds": wire_box(0.0, 0.0, 1.0, 1.0), "cost": 0.0, "anchor": [0.5, -3.0]},
                            {
                                "bounds": wire_box(5.0, 0.0, 1.0, 1.0),
                                "cost": escape_cost,
                                "anchor": [5.5, -3.0],
                                "arrow-bounds": footprint,
                            },
                        ],
                        "leader": {},
                    },
                    {
                        "candidates": [
                            {"bounds": wire_box(0.0, 0.0, 1.0, 1.0), "cost": 0.0},
                            {"bounds": wire_box(0.0, 10.0, 1.0, 1.0), "cost": 100.0},
                        ],
                    },
                    {"candidates": [{"bounds": wire_box(20.0, 0.0, 1.0, 1.0), "cost": 0.0}]},
                ],
                "obstacles": [],
                "label-padding": 0.0,
                "obstacle-padding": 0.0,
                "coordinated": coordinated,
            });
            let mut spec: CollisionSpec = wire_value(wire.clone()).deserialized().unwrap();
            for label in &mut spec.placements {
                label.candidates = label
                    .records
                    .collision_candidates(label.leader.as_ref())
                    .unwrap();
            }
            let geometry = spec.geometry(0.0).unwrap();
            let costs: Vec<Vec<Cost>> = geometry
                .costs
                .iter()
                .map(|costs| {
                    costs
                        .iter()
                        .map(|cost| Cost::from_value(cost).unwrap())
                        .collect()
                })
                .collect();
            // Coincident, the labels pay for their overlap under a leader;
            // escaping pays the dearer candidate and its arrow over label 2.
            let (stay, escape) = ([0, 0, 0], [1, 0, 0]);
            let arrow = geometry.compute_pair_cost(0, 1, 2, 0, 0.0);
            assert_eq!(arrow, 24.0, "coordinated: {coordinated}");
            let staying = geometry.energy(&costs, &stay, 0.0);
            let escaping = geometry.energy(&costs, &escape, 0.0);
            assert!(staying < escaping, "coordinated: {coordinated}");
            assert!(staying > escape_cost, "coordinated: {coordinated}");
            for excluding in [None, Some(1)] {
                assert_eq!(
                    geometry
                        .local_cost(&costs, 0, 1, &stay, excluding, 0.0)
                        .float(),
                    escape_cost + arrow,
                    "coordinated: {coordinated}, excluding: {excluding:?}"
                );
            }
            let out: Out = de::from_reader(
                search_bytes(&graph_api::encode_cbor(&wire).unwrap(), &math)
                    .unwrap()
                    .as_slice(),
            )
            .unwrap();
            assert_eq!(out.choices, stay, "coordinated: {coordinated}");
            assert!(
                geometry.energy(&costs, &out.choices, 0.0) <= staying,
                "coordinated: {coordinated}"
            );
        }
    }

    /// The annealing tracks its energy by adding each move's local delta. With
    /// leaders, as without, that delta must be the change in the full energy:
    /// every candidate's own cost plus each pair's cost once.
    #[test]
    fn annealing_deltas_match_full_energy_with_leaders() {
        let mut random = 7_u32;
        let mut next = |modulus: usize| {
            random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (random >> 8) as usize % modulus
        };
        for coordinated in [true, false] {
            let placements: Vec<_> = (0..6)
                .map(|label| {
                    let candidates: Vec<_> = (0..5)
                        .map(|_| {
                            let [x, y] = [next(80), next(80)].map(|v| v as f64 / 10.0);
                            let [ax, ay] = [next(80), next(80)].map(|v| v as f64 / 10.0);
                            json!({
                                "bounds": wire_box(x, y, 0.4 + next(10) as f64 / 10.0, 0.3),
                                "cost": next(10) as f64 / 10.0,
                                "anchor": [ax, ay],
                            })
                        })
                        .collect();
                    match label % 3 {
                        0 => json!({"candidates": candidates, "leader": {}}),
                        1 => json!({
                            "candidates": candidates,
                            "leader": {"anchor": [label as f64, 0.0]},
                            "label-padding": 0.15,
                        }),
                        _ => json!({"candidates": candidates}),
                    }
                })
                .collect();
            let mut spec: CollisionSpec = wire_value(json!({
                "placements": placements,
                "obstacles": [],
                "label-padding": 0.08,
                "obstacle-padding": 0.08,
                "coordinated": coordinated,
            }))
            .deserialized()
            .unwrap();
            for label in &mut spec.placements {
                label.candidates = label
                    .records
                    .collision_candidates(label.leader.as_ref())
                    .unwrap();
            }
            let padding = 0.35;
            let geometry = spec.geometry(padding).unwrap();
            assert!(geometry.leaders[0].iter().all(Option::is_some));
            assert!(geometry.leaders[2].iter().all(Option::is_none));
            let costs: Vec<Vec<Cost>> = geometry
                .costs
                .iter()
                .map(|costs| {
                    costs
                        .iter()
                        .map(|cost| Cost::from_value(cost).unwrap())
                        .collect()
                })
                .collect();
            let full = |choices: &[usize]| {
                (0..choices.len())
                    .map(|i| {
                        costs[i][choices[i]].float()
                            + (0..i)
                                .map(|j| {
                                    geometry
                                        .compute_pair_cost(j, choices[j], i, choices[i], padding)
                                })
                                .sum::<f64>()
                    })
                    .sum::<f64>()
            };
            let score = |i, choice, choices: &[usize], excluding| {
                geometry
                    .local_cost(&costs, i, choice, choices, excluding, padding)
                    .float()
            };
            let mut choices = vec![0; 6];
            let mut energy = full(&choices);
            let mut leader_moves = 0;
            for _ in 0..400 {
                let i = next(6);
                let mut proposed = choices.clone();
                proposed[i] = next(5);
                let delta = if next(2) == 0 {
                    score(i, proposed[i], &choices, None) - score(i, choices[i], &choices, None)
                } else {
                    // A coordinated joint move, scored as the search does.
                    let j = (i + 1 + next(5)) % 6;
                    proposed[j] = next(5);
                    score(i, proposed[i], &proposed, None)
                        + score(j, proposed[j], &proposed, Some(i))
                        - score(i, choices[i], &choices, None)
                        - score(j, choices[j], &choices, Some(i))
                };
                let expected = full(&proposed) - full(&choices);
                assert!(
                    (delta - expected).abs() < 1e-9,
                    "delta {delta} for {choices:?} -> {proposed:?}, full energy changes {expected}"
                );
                let leaders = (0..6)
                    .flat_map(|j| (0..j).map(move |i| (i, j)))
                    .map(|(i, j)| geometry.leader_pair_cost(i, proposed[i], j, proposed[j]))
                    .sum::<f64>();
                leader_moves += usize::from(leaders > 0.0);
                choices = proposed;
                energy += delta;
            }
            assert!((energy - full(&choices)).abs() < 1e-6);
            assert!(leader_moves > 100, "only {leader_moves} moves met a leader");
            // The leader terms are bitwise symmetric.
            for (i, j) in [(0, 1), (1, 3), (2, 4), (0, 5)] {
                for (choice, other) in [(0, 0), (1, 3), (4, 2)] {
                    assert_eq!(
                        geometry.leader_pair_cost(i, choice, j, other).to_bits(),
                        geometry.leader_pair_cost(j, other, i, choice).to_bits()
                    );
                }
            }
        }
    }
}
