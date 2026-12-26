//! Kurvst geometry with the arguments `draw.typ` passes.
use kurbo::simplify::{simplify_bezpath, SimplifyOptions};
use kurbo::{BezPath, CubicBez, ParamCurve, ParamCurveArclen, Point, Vec2};
use kurvst::{
    CubicBezierSpec, CurvePoint, FittedCoilInput, HobbySplineSpec, ParallelPathSpec,
    PathFramesSpec, PathTrimmer, PatternInput, PatternPathSpec, RegionPart, RegionSamplesSpec,
};

/// Kurvst's arc-length accuracy for drawing.
pub(super) const ACCURACY: f64 = 0.001;

/// A point and unnormalized tangent on a path.
#[derive(Clone, Copy)]
pub(super) struct Frame {
    pub point: [f64; 2],
    pub tangent: [f64; 2],
}

pub(super) fn length(path: &BezPath) -> f64 {
    path.segments()
        .map(|segment| segment.arclen(ACCURACY))
        .sum()
}

pub(super) fn cubics(path: &BezPath) -> Vec<CubicBez> {
    path.segments().map(|segment| segment.to_cubic()).collect()
}

/// `curve-api.path(..segments.map(from-cubic))`: contiguous cubics share a move.
pub(super) fn from_cubics(segments: &[CubicBez]) -> BezPath {
    let mut path = BezPath::new();
    let mut previous = None;
    for segment in segments {
        if previous != Some(segment.p0) {
            path.move_to(segment.p0);
        }
        path.curve_to(segment.p1, segment.p2, segment.p3);
        previous = Some(segment.p3);
    }
    path
}

/// The arc-length window `[start, length - end]`; empty when nothing remains.
pub(super) fn trim(path: &BezPath, start: f64, end: f64) -> Result<BezPath, String> {
    PathTrimmer::new(path.segments(), ACCURACY)
        .trim(start, end)
        .map(|segments| BezPath::from_path_segments(segments.into_iter()))
}

/// One measured path trimmed to every `(start, end)` outset window.
pub(super) fn windows(path: &BezPath, outsets: &[(f64, f64)]) -> Result<Vec<BezPath>, String> {
    let trimmer = PathTrimmer::new(path.segments(), ACCURACY);
    outsets
        .iter()
        .map(|&(start, end)| {
            trimmer
                .trim(start, end)
                .map(|segments| BezPath::from_path_segments(segments.into_iter()))
        })
        .collect()
}

/// `_trim-routed-path`: empty when the outsets consume the path.
pub(super) fn trim_routed(path: &BezPath, start: f64, end: f64) -> Result<BezPath, String> {
    if path.elements().is_empty() || (start == 0.0 && end == 0.0) {
        return Ok(path.clone());
    }
    if start + end >= length(path) {
        return Ok(BezPath::new());
    }
    trim(path, start, end)
}

/// `_routed-split-through(..).curve`: drop solver-collapsed knots, then Hobby.
pub(super) fn routed_curve(points: &[[f64; 2]]) -> Result<BezPath, String> {
    let mut knots: Vec<CurvePoint> = Vec::new();
    for &[x, y] in points {
        if knots
            .last()
            .is_none_or(|last| Point::new(last.x, last.y).distance(Point::new(x, y)) > f64::EPSILON)
        {
            knots.push(CurvePoint { x, y });
        }
    }
    if knots.len() < 2 {
        return Ok(BezPath::new());
    }
    HobbySplineSpec {
        points: knots,
        omega: 1.0,
        accuracy: ACCURACY,
    }
    .curve()
    .map(|output| output.path)
}

/// `kurvst.parallel`: positive distances lie left of the path direction.
pub(super) fn parallel(path: &BezPath, distance: f64) -> Result<BezPath, String> {
    ParallelPathSpec {
        path: path.clone(),
        distance,
        start_outset: 0.0,
        end_outset: 0.0,
        accuracy: ACCURACY,
        optimize: true,
    }
    .parallel()
    .map(|output| output.path)
}

/// Kurvst's Typst `layers`: offset, then shifted windows of `length`/`ratio`
/// resolved by "min", from one trim batch. `None` keeps the full path.
pub(super) fn layers(
    path: &BezPath,
    shifts: &[f64],
    offset: f64,
    window: Option<(f64, f64)>,
) -> Result<Vec<BezPath>, String> {
    let path = if offset != 0.0 {
        parallel(path, offset)?
    } else {
        path.clone()
    };
    if path.segments().next().is_none() {
        return Ok(shifts.iter().map(|_| path.clone()).collect());
    }
    let center_trim = window.map_or(0.0, |(fixed, ratio)| {
        let total = length(&path);
        ((total - fixed.min(total * ratio)) / 2.0).max(0.0)
    });
    let outsets: Vec<_> = shifts
        .iter()
        .map(|&shift| {
            let shift = (-center_trim).max(center_trim.min(shift));
            (center_trim + shift, center_trim - shift)
        })
        .collect();
    windows(&path, &outsets)
}

pub(super) fn layer(
    path: &BezPath,
    offset: f64,
    window: Option<(f64, f64)>,
    shift: f64,
) -> Result<BezPath, String> {
    Ok(layers(path, &[shift], offset, window)?.remove(0))
}

/// Points and tangents at arc distances, clamped onto the path.
pub(super) fn frames(path: &BezPath, distances: Vec<f64>) -> Result<Vec<Frame>, String> {
    let frames = PathFramesSpec {
        path: path.clone(),
        distances,
        accuracy: ACCURACY,
    }
    .frames()?;
    Ok(frames
        .into_iter()
        .map(|frame| {
            frame.map_or(
                Frame {
                    point: [0.0; 2],
                    tangent: [0.0; 2],
                },
                |frame| Frame {
                    point: [frame.point.x, frame.point.y],
                    tangent: [frame.tangent.x, frame.tangent.y],
                },
            )
        })
        .collect())
}

/// Point and unit direction at an arc distance.
pub(super) fn point_at(path: &BezPath, distance: f64) -> Option<(Point, Vec2)> {
    let mut remaining = distance.max(0.0);
    let segments: Vec<_> = path.segments().collect();
    for (index, segment) in segments.iter().enumerate() {
        let length = segment.arclen(ACCURACY);
        if remaining <= length || index + 1 == segments.len() {
            let t = segment.inv_arclen(remaining.min(length), ACCURACY);
            let cubic = segment.to_cubic();
            let tangent = cubic_tangent(&cubic, t);
            let tangent = Vec2::new(tangent[0], tangent[1]);
            let direction = if tangent.hypot() > 1e-12 {
                tangent.normalize()
            } else {
                (cubic.p3 - cubic.p0).normalize()
            };
            return Some((segment.eval(t), direction));
        }
        remaining -= length;
    }
    None
}

/// A physics line decoration over a whole edge.
pub(super) fn pattern(path: &BezPath, decoration: &super::Pattern) -> Result<BezPath, String> {
    use super::Pattern;
    let length = length(path);
    if length <= f64::EPSILON {
        return Ok(path.clone());
    }
    let spec = |pattern, amplitude, wavelength, longitudinal_scale| PatternPathSpec {
        path: path.clone(),
        pattern,
        amplitude,
        wavelength,
        phase: 0.0,
        samples_per_period: 16,
        coil_longitudinal_scale: longitudinal_scale,
        anchor_start: true,
        anchor_end: true,
        endpoint_slope: 0.0,
        split_at: Vec::new(),
        accuracy: ACCURACY,
    };
    // Coils fit their natural endpoints to the complete edge before painting.
    let spec = match *decoration {
        Pattern::Coil {
            amplitude,
            wavelength,
            longitudinal_scale,
        } => spec(
            PatternInput::FittedCoil(FittedCoilInput {
                kind: "fitted-coil".to_owned(),
                fit_length: length,
                amplitude,
                wavelength,
                longitudinal_scale,
                samples_per_period: 16,
            }),
            amplitude,
            length,
            longitudinal_scale,
        ),
        Pattern::Wave {
            amplitude,
            wavelength,
        } => spec(PatternInput::wave(16), amplitude, wavelength, 1.25),
        Pattern::Zigzag {
            amplitude,
            wavelength,
        } => spec(PatternInput::zigzag(), amplitude, wavelength, 1.25),
    };
    spec.patterned().map(|output| output.path)
}

/// Hover sample points per arc-length region (0..4) of the parts together.
pub(super) type RegionSamples = Vec<(usize, Vec<[f64; 2]>)>;

/// Hover sample points along each visible part, in four arc-length regions.
pub(super) fn region_samples(parts: &[&BezPath], unit: f64) -> Result<RegionSamples, String> {
    RegionSamplesSpec {
        parts: parts
            .iter()
            .map(|path| RegionPart {
                segments: cubics(path)
                    .into_iter()
                    .map(CubicBezierSpec::from)
                    .collect(),
                visible: true,
            })
            .collect(),
        regions: 4,
        unit,
        step: 4.0,
        accuracy: ACCURACY,
    }
    .samples()
    .map(|samples| {
        samples
            .into_iter()
            .map(|(region, points)| (region, points.into_iter().map(|p| [p.x, p.y]).collect()))
            .collect()
    })
}

/// Kurvst's Typst `cubic-tangent`, operation for operation.
pub(super) fn cubic_tangent(segment: &CubicBez, t: f64) -> [f64; 2] {
    let lerp = |a: Point, b: Point| a.lerp(b, t);
    let ab = lerp(segment.p0, segment.p1);
    let bc = lerp(segment.p1, segment.p2);
    let cd = lerp(segment.p2, segment.p3);
    let (abc, bcd) = (lerp(ab, bc), lerp(bc, cd));
    [bcd.x - abc.x, bcd.y - abc.y]
}

/// Points along `path` no farther than `spacing` apart, endpoints included.
pub(super) fn sample(path: &BezPath, spacing: f64) -> Vec<[f64; 2]> {
    let mut points: Vec<[f64; 2]> = Vec::new();
    for segment in path.segments() {
        let count = ((segment.arclen(ACCURACY) / spacing.max(ACCURACY)).ceil() as usize).max(1);
        let first = usize::from(
            points
                .last()
                .is_some_and(|last| *last == [segment.start().x, segment.start().y]),
        );
        for k in first..=count {
            let point = segment.eval(k as f64 / count as f64);
            points.push([point.x, point.y]);
        }
    }
    points
}

/// `path` joined by a straight cubic to `point` at its start or its end, as
/// viewers extend a trimmed half-edge back to its vertex center.
pub(super) fn extended(path: &BezPath, point: Point, at_start: bool) -> BezPath {
    let mut segments = cubics(path);
    let (Some(first), Some(last)) = (segments.first().copied(), segments.last().copied()) else {
        return BezPath::new();
    };
    let line = |a: Point, b: Point| CubicBez::new(a, a.lerp(b, 1.0 / 3.0), a.lerp(b, 2.0 / 3.0), b);
    if at_start && point != first.p0 {
        segments.insert(0, line(point, first.p0));
    } else if !at_start && point != last.p3 {
        segments.push(line(last.p3, point));
    }
    from_cubics(&segments)
}

/// Tolerance of the cubic fit through region contour loops, in drawing units.
const LOOP_FIT_ACCURACY: f64 = 0.003;

/// Largest relative change of a loop's length its refit may make. Between its
/// error samples a refit through a sharp turn can overshoot into a long spike,
/// which lengthens the loop; such a loop keeps its exact spline.
const LOOP_FIT_LENGTH_SLACK: f64 = 0.01;

/// The closed C1 Catmull-Rom spline through a loop.
fn catmull_rom(contour: &[[f64; 2]]) -> BezPath {
    let n = contour.len();
    let point = |i: usize| Point::new(contour[i % n][0], contour[i % n][1]);
    let mut spline = BezPath::new();
    spline.move_to(point(0));
    for i in 0..n {
        let (previous, a, b, next) = (point(i + n - 1), point(i), point(i + 1), point(i + 2));
        spline.curve_to(a + (b - previous) / 6.0, b - (next - a) / 6.0, b);
    }
    spline.close_path();
    spline
}

/// Closed C1 cubic subpaths through uniformly spaced loops: a Catmull-Rom
/// spline, refitted to few cubics within [`LOOP_FIT_ACCURACY`].
pub(super) fn smooth_loops(loops: &[Vec<[f64; 2]>]) -> BezPath {
    let length = |path: &BezPath| {
        path.segments()
            .map(|segment| segment.arclen(ACCURACY))
            .sum::<f64>()
    };
    let mut smooth = BezPath::new();
    for contour in loops.iter().filter(|contour| contour.len() >= 3) {
        let spline = catmull_rom(contour);
        let fitted = simplify_bezpath(
            spline.iter(),
            LOOP_FIT_ACCURACY,
            &SimplifyOptions::default(),
        );
        let exact = length(&spline);
        let faithful = (length(&fitted) - exact).abs() <= LOOP_FIT_LENGTH_SLACK * exact;
        smooth.extend(if faithful { fitted } else { spline }.iter());
    }
    smooth
}

/// Point and unnormalized tangent at the start or end of a path.
pub(super) fn end_frame(path: &BezPath, at_start: bool) -> Option<Frame> {
    let segments = cubics(path);
    let (segment, t) = if at_start {
        (segments.first()?, 0.0)
    } else {
        (segments.last()?, 1.0)
    };
    let mut tangent = cubic_tangent(segment, t);
    if tangent[0].hypot(tangent[1]) <= 1e-12 {
        tangent = [segment.p3.x - segment.p0.x, segment.p3.y - segment.p0.y];
    }
    let point = segment.eval(t);
    Some(Frame {
        point: [point.x, point.y],
        tangent,
    })
}

#[cfg(test)]
mod tests {
    use std::slice;

    use kurbo::Shape;

    use super::{catmull_rom, smooth_loops};

    #[test]
    fn smooth_loops_follow_their_spline_past_sharp_turns() {
        // Samples of a region contour turning a corner, where the cubic refit
        // once overshot into a spike several units long.
        let corner = vec![
            [-3.0153901970823846, 0.5546347810624729],
            [-2.8049260427976646, 0.5603026174232544],
            [-2.5943791061930352, 0.5613895828963511],
            [-2.3838480794486023, 0.560176059056633],
            [-2.1738919835509134, 0.5462231518886015],
            [-1.9699852927614177, 0.4952623750935641],
            [-1.824776381931069, 0.3572377302720259],
            [-1.8071991607604607, 0.1481501028703403],
            [-1.8059512809723806, -0.06239602877338771],
            [-1.8047034051265498, -0.2729421604404845],
            [-1.8034555316189946, -0.48348829212143574],
            [-1.8022076638444313, -0.6940344238363605],
            [-1.8009597983689831, -0.9045805555649153],
            [-1.7997119384097728, -1.1151266873261652],
            [-1.7984640830792542, -1.3256728191148455],
            [-1.7972162297639043, -1.5362189509154716],
            [-1.7949575321240638, -1.7467536823138783],
            [-1.786597018464679, -1.957100025381343],
            [-1.7568256745939317, -2.1654101418709346],
            [-1.7015553966772765, -2.368423700912665],
            [-1.6247208553854864, -2.5642421543055316],
        ];
        let (smooth, exact) = (
            smooth_loops(slice::from_ref(&corner)).bounding_box(),
            catmull_rom(&corner).bounding_box().inflate(0.01, 0.01),
        );
        assert!(exact.union(smooth) == exact, "{smooth:?} leaves {exact:?}");
    }
}
