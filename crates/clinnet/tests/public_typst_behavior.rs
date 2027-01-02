use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::OnceLock;

use clinnet::TypstRenderer;
use tempfile::TempDir;

const TEMPLATES: &str = ".clinnet/templates";
const MAP_STYLE: (&str, &str) = (
    "map-style.typ",
    include_str!("../../linnest/typst/examples/map-style.typ"),
);
const PHYSICS_STYLE: [(&str, &str); 3] = [
    (
        "gamma-physics-edge-style.typ",
        include_str!("../../../assets/embedded/drawing/templates/physics-edge-style.typ"),
    ),
    (
        "impl/physics-edge-style.typ",
        include_str!("../../../assets/embedded/drawing/templates/impl/physics-edge-style.typ"),
    ),
    (
        "gamma-layout-core.typ",
        include_str!("../../../assets/embedded/drawing/templates/layout-core.typ"),
    ),
];

/// Typst for these tests: `TYPST_TEST_EXECUTABLE`, else `typst` on PATH.
///
/// The SVG probes are pinned to Typst 0.15's serializer, so a missing or
/// different Typst fails instead of silently skipping. The Nix dev shell and the
/// clinnet CI check both provide Typst 0.15.
fn typst() -> PathBuf {
    static TYPST: OnceLock<PathBuf> = OnceLock::new();
    TYPST
        .get_or_init(|| {
            let typst = std::env::var_os("TYPST_TEST_EXECUTABLE")
                .map_or_else(|| PathBuf::from("typst"), PathBuf::from);
            let output = Command::new(&typst)
                .arg("--version")
                .output()
                .unwrap_or_else(|error| {
                    panic!(
                        "cannot run {}: {error}; these tests need Typst 0.15 \
                         (use the Nix dev shell or set TYPST_TEST_EXECUTABLE)",
                        typst.display()
                    )
                });
            let version = String::from_utf8_lossy(&output.stdout);
            assert!(
                output.status.success() && version.starts_with("typst 0.15."),
                "these tests need Typst 0.15.x, found {}: {version}",
                typst.display()
            );
            typst
        })
        .clone()
}

/// A renderer with the default assets plus `files` staged under the templates.
fn staged(files: &[(&str, &str)]) -> (TempDir, TypstRenderer) {
    let base = tempfile::tempdir().unwrap();
    let renderer = TypstRenderer::new(base.path()).typst_executable(typst());
    renderer.check_version().unwrap();
    renderer.stage_default_assets().unwrap();
    for (name, content) in files {
        let path = base.path().join(TEMPLATES).join(name);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(path, content).unwrap();
    }
    (base, renderer)
}

/// Write `source` as the fixture `name` and compile it to SVG.
fn render(base: &TempDir, renderer: &TypstRenderer, name: &str, source: &str) -> String {
    let fixture = base.path().join(TEMPLATES).join(name);
    fs::write(&fixture, source).unwrap();
    let output = fixture.with_extension("svg");
    renderer.compile_template(&fixture, &output, &[]).unwrap();
    fs::read_to_string(output).unwrap()
}

/// Render a fixture after selecting `mode` in place of its default case `marker`.
fn render_mode(
    base: &TempDir,
    renderer: &TypstRenderer,
    (name, source): (&str, &str),
    marker: &str,
    mode: &str,
) -> String {
    let source = source.replace(
        &format!("default: \"{marker}\""),
        &format!("default: \"{mode}\""),
    );
    render(base, renderer, name, &source)
}

fn svg_paths(svg: &str) -> Vec<(usize, &str)> {
    let mut paths = Vec::new();
    let mut cursor = 0;
    while let Some(relative) = svg[cursor..].find("<path ") {
        let start = cursor + relative;
        let end = start + svg[start..].find("/>").unwrap() + 2;
        paths.push((start, &svg[start..end]));
        cursor = end;
    }
    paths
}

fn svg_attr<'a>(tag: &'a str, name: &str) -> Option<&'a str> {
    let needle = format!(r#"{name}=""#);
    let start = tag.find(&needle)? + needle.len();
    let rest = &tag[start..];
    Some(&rest[..rest.find('"')?])
}

fn paths_with_attr<'a>(svg: &'a str, name: &str, value: &str) -> Vec<(usize, &'a str)> {
    svg_paths(svg)
        .into_iter()
        .filter(|(_, tag)| svg_attr(tag, name) == Some(value))
        .collect()
}

fn translation(value: &str) -> (f64, f64) {
    let mut coordinates = value
        .strip_prefix("translate(")
        .unwrap()
        .split([' ', ',', ')'])
        .filter(|part| !part.is_empty())
        .map(|part| part.parse().unwrap());
    (
        coordinates.next().unwrap(),
        coordinates.next().unwrap_or(0.0),
    )
}

fn own_translation(tag: &str) -> (f64, f64) {
    svg_attr(tag, "transform").map_or((0.0, 0.0), translation)
}

fn preceding_group_translation(svg: &str, before: usize) -> (f64, f64) {
    let key = r#"<g transform=""#;
    let start = svg[..before].rfind(key).unwrap() + key.len();
    let rest = &svg[start..];
    translation(&rest[..rest.find('"').unwrap()])
}

fn svg_numbers(value: &str) -> Vec<f64> {
    value
        .split(|character: char| {
            !(character.is_ascii_digit() || matches!(character, '.' | '-' | '+' | 'e' | 'E'))
        })
        .filter_map(|part| part.parse().ok())
        .collect()
}

// Shaft probes measure the X extent of straight segments. Accept both cubic
// commands and CeTZ's optimized line forms, including moves and closed paths.
fn horizontal_span(tag: &str) -> (f64, f64) {
    let path = svg_attr(tag, "d").unwrap();
    let commands = path
        .char_indices()
        .filter(|(_, command)| command.is_ascii_alphabetic() && !matches!(command, 'e' | 'E'))
        .collect::<Vec<_>>();
    let origin = own_translation(tag).0;
    let mut x = origin;
    let mut subpath_x = x;
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    for (index, &(offset, command)) in commands.iter().enumerate() {
        let next = commands
            .get(index + 1)
            .map_or(path.len(), |&(next, _)| next);
        let values = svg_numbers(&path[offset + 1..next]);
        if matches!(command, 'Z' | 'z') {
            low = low.min(x).min(subpath_x);
            high = high.max(x).max(subpath_x);
            x = subpath_x;
            continue;
        }
        let stride = match command {
            'H' | 'h' | 'V' | 'v' => 1,
            'M' | 'm' | 'L' | 'l' => 2,
            'C' | 'c' => 6,
            _ => panic!("unexpected shaft path command {command}: {path}"),
        };
        assert_eq!(values.len() % stride, 0);
        for (segment_index, segment) in values.chunks_exact(stride).enumerate() {
            let previous = x;
            if !matches!(command, 'V' | 'v') {
                let endpoint_x = segment[if stride == 1 { 0 } else { stride - 2 }];
                x = if command.is_ascii_lowercase() {
                    x
                } else {
                    origin
                } + endpoint_x;
            }
            if matches!(command, 'M' | 'm') && segment_index == 0 {
                subpath_x = x;
            } else {
                low = low.min(previous).min(x);
                high = high.max(previous).max(x);
            }
        }
    }
    if low.is_finite() { (low, high) } else { (x, x) }
}

fn merged_spans(mut spans: Vec<(f64, f64)>) -> Vec<(f64, f64)> {
    spans.sort_by(|left, right| left.0.total_cmp(&right.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for span in spans {
        if let Some(last) = merged.last_mut().filter(|last| span.0 <= last.1 + 1e-3) {
            last.1 = last.1.max(span.1);
        } else {
            merged.push(span);
        }
    }
    merged
}

fn stroke_spans(svg: &str, color: &str) -> Vec<(f64, f64)> {
    merged_spans(
        paths_with_attr(svg, "stroke", color)
            .into_iter()
            .map(|(_, tag)| horizontal_span(tag))
            .collect(),
    )
}

fn assert_close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "expected {expected} ± {tolerance}, got {actual}"
    );
}

/// SVG path data as commands with their numbers, dropping zero-length relative
/// moves so equivalent serializations compare equal.
fn path_geometry(data: &str) -> Vec<(char, Vec<f64>)> {
    fn flush(number: &mut String, commands: &mut [(char, Vec<f64>)]) {
        if !number.is_empty() {
            commands.last_mut().unwrap().1.push(number.parse().unwrap());
            number.clear();
        }
    }
    let mut commands: Vec<(char, Vec<f64>)> = Vec::new();
    let mut number = String::new();
    let mut previous = ' ';
    for character in data.chars() {
        let exponent_sign = matches!(character, '-' | '+') && matches!(previous, 'e' | 'E');
        let in_number = character.is_ascii_digit() || matches!(character, '.' | 'e' | 'E');
        if exponent_sign || in_number {
            number.push(character);
        } else {
            flush(&mut number, &mut commands);
            if matches!(character, '-' | '+') {
                number.push(character);
            } else if character.is_ascii_alphabetic() {
                commands.push((character, Vec::new()));
            }
        }
        previous = character;
    }
    flush(&mut number, &mut commands);
    commands
        .retain(|(command, values)| *command != 'm' || values.iter().any(|value| *value != 0.0));
    commands
}

fn assert_same_geometry(actual: &str, expected: &str, context: &str) {
    let (actual, expected) = (path_geometry(actual), path_geometry(expected));
    assert_eq!(
        actual.len(),
        expected.len(),
        "{context}: {actual:?} vs {expected:?}"
    );
    for ((command, values), (expected_command, expected_values)) in actual.iter().zip(&expected) {
        assert_eq!(command, expected_command, "{context}");
        assert_eq!(values.len(), expected_values.len(), "{context}");
        for (value, expected) in values.iter().zip(expected_values) {
            assert_close(*value, *expected, 1e-4);
        }
    }
}

#[test]
fn public_kurvst_pattern_endpoints_behave() {
    let fixture = (
        "pattern-endpoints-behavior.typ",
        include_str!("resources/pattern-endpoints-behavior.typ"),
    );
    let (base, renderer) = staged(&[fixture]);
    renderer
        .compile_template(
            base.path().join(TEMPLATES).join(fixture.0),
            base.path().join("pattern-endpoints.pdf"),
            &[],
        )
        .unwrap();
}

/// Import or include each behavior module as it was used in the combined
/// fixture. Contextual assertions run when Typst lays out the resulting content.
fn compile_linnest_behavior(name: &str, driver: &str, modules: &[(&str, &str)]) {
    let (base, renderer) = staged(modules);
    let source = format!("#set page(width: auto, height: auto, margin: 0pt)\n{driver}");
    let svg = render(&base, &renderer, name, &source);
    public_linnest_fixture_assertions_hold(&svg);
}

const ANNOTATION_PLACEMENT: (&str, &str) = (
    "annotation-placement-behavior.typ",
    include_str!("resources/annotation-placement-behavior.typ"),
);

fn check_curved_arrows(probe: &str) {
    let fixture = (
        "curved-arrow-behavior.typ",
        include_str!("resources/curved-arrow-behavior.typ"),
    );
    let (base, renderer) = staged(&[MAP_STYLE, ANNOTATION_PLACEMENT]);
    let svg = render_mode(&base, &renderer, fixture, "all", probe);
    public_linnest_fixture_assertions_hold(&svg);
}

#[test]
fn public_linnest_curved_arrow_paths() {
    check_curved_arrows("paths");
}

#[test]
fn public_linnest_curved_arrow_native_geometry() {
    check_curved_arrows("native-geometry");
}

#[test]
fn public_linnest_curved_arrow_shaft_contacts() {
    check_curved_arrows("shaft-contacts");
}

#[test]
fn public_linnest_curved_arrow_shaft_rendering() {
    check_curved_arrows("shaft-rendering");
}

#[test]
fn public_linnest_curved_arrow_labels() {
    check_curved_arrows("labels");
}

#[test]
fn public_linnest_curved_arrow_drawings() {
    check_curved_arrows("drawings");
}

#[test]
fn public_linnest_curved_arrow_painted_footprints() {
    check_curved_arrows("painted-footprints");
}

macro_rules! label_placement_probe {
    ($test:ident, $index:literal) => {
        #[test]
        fn $test() {
            check_curved_arrows(concat!("label-placement-", $index));
        }
    };
}

label_placement_probe!(public_linnest_labels_identity, 0);
label_placement_probe!(public_linnest_labels_rotated_translated, 1);
label_placement_probe!(public_linnest_labels_reflected_scaled, 2);
label_placement_probe!(public_linnest_labels_sheared, 3);
label_placement_probe!(public_linnest_labels_rotated_out_of_plane, 4);

#[test]
fn public_linnest_weighted_cut_behavior() {
    compile_linnest_behavior(
        "weighted-cut-probe.typ",
        r#"#import "weighted-cut-behavior.typ": weighted-cut-behavior
#weighted-cut-behavior"#,
        &[(
            "weighted-cut-behavior.typ",
            include_str!("resources/weighted-cut-behavior.typ"),
        )],
    );
}

#[test]
fn public_linnest_named_map_behavior() {
    compile_linnest_behavior(
        "named-map-probe.typ",
        r#"#import "named-map-behavior.typ""#,
        &[(
            "named-map-behavior.typ",
            include_str!("resources/named-map-behavior.typ"),
        )],
    );
}

#[test]
fn public_linnest_identity_target_behavior() {
    compile_linnest_behavior(
        "identity-target-probe.typ",
        r#"#include "identity-target-behavior.typ""#,
        &[(
            "identity-target-behavior.typ",
            include_str!("resources/identity-target-behavior.typ"),
        )],
    );
}

#[test]
fn public_linnest_half_edges_link_their_own_details() {
    let [style, implementation, layout] = PHYSICS_STYLE;
    compile_linnest_behavior(
        "half-edge-details-probe.typ",
        r#"#include "half-edge-details-behavior.typ""#,
        &[
            style,
            implementation,
            layout,
            (
                "half-edge-details-behavior.typ",
                include_str!("resources/half-edge-details-behavior.typ"),
            ),
        ],
    );
}

#[test]
fn public_linnest_cetz_bounds_behavior() {
    compile_linnest_behavior(
        "cetz-bounds-probe.typ",
        r#"#include "cetz-bounds-behavior.typ""#,
        &[(
            "cetz-bounds-behavior.typ",
            include_str!("resources/cetz-bounds-behavior.typ"),
        )],
    );
}

#[test]
fn public_linnest_marker_geometry_behavior() {
    compile_linnest_behavior(
        "marker-geometry-probe.typ",
        r#"#include "marker-geometry-behavior.typ""#,
        &[(
            "marker-geometry-behavior.typ",
            include_str!("resources/marker-geometry-behavior.typ"),
        )],
    );
}

#[test]
fn public_linnest_annotation_placement_behavior() {
    compile_linnest_behavior(
        "annotation-placement-probe.typ",
        r#"#import "annotation-placement-behavior.typ""#,
        &[ANNOTATION_PLACEMENT],
    );
}

fn public_linnest_fixture_assertions_hold(svg: &str) {
    assert!(svg.contains("<svg"));
}

fn public_linnest_endpoint_anchor_distances_stay_local(svg: &str) {
    // Local endpoint distances must not leak to the other end or parallel edges.
    // Auto is 0.18 * 10 = 1.8 here; the shorter endpoint-to-edge.pos span is 5.
    for (color, source_distance, sink_distance) in [
        ("#1234a1", 4.0_f64, 1.5_f64), // asymmetric
        ("#1234a2", 1.5, 4.0),         // reversed asymmetry
        ("#1234a3", 2.0, 2.0),         // shared edge-style inheritance
        ("#1234a4", 4.0, 2.0),         // source override, sink still inherits
        ("#1234a5", 4.0, 1.8),         // source override, sink still auto
        ("#1234a6", 1.8, 1.5),         // sink override, source still auto
        ("#1234a7", 2.0, 2.0),         // equal explicit endpoint distances
        ("#1234a8", 1.8, 1.8),         // both auto
    ] {
        let paths = paths_with_attr(svg, "stroke", color);
        assert_eq!(paths.len(), 2, "expected two anchored cubics for {color}");
        let middle_handle = 10.0 * source_distance.min(sink_distance).min(5.0 / 3.0);
        // Typst 0.15 emits each cubic separately, with relative controls/end.
        // At 10pt/unit, edge.pos is (40, -30) from the source in SVG coordinates.
        for ((_, path), expected) in paths.iter().zip([
            [
                10.0 * source_distance,
                0.0,
                40.0 - middle_handle,
                -30.0,
                40.0,
                -30.0,
            ],
            [
                middle_handle,
                0.0,
                60.0 - 10.0 * sink_distance,
                30.0,
                60.0,
                30.0,
            ],
        ]) {
            let data = svg_attr(path, "d").unwrap();
            let (_, cubic) = data.split_once('c').expect("expected a relative cubic");
            let controls = svg_numbers(cubic);
            assert_eq!(controls.len(), 6, "unexpected cubic for {color}: {data}");
            for (actual, expected) in controls.into_iter().zip(expected) {
                assert_close(actual, expected, 1e-3);
            }
        }
    }
}

fn public_linnest_arrow_shafts_and_crossing_gaps(svg: &str) {
    let shaft = stroke_spans(svg, "#16a34a");
    let shaft_reference = stroke_spans(svg, "#0ea5e9");
    let arrow_head = paths_with_attr(svg, "fill", "#d119e6");
    assert_eq!(shaft.len(), 1);
    assert_eq!(shaft_reference.len(), 1);
    assert_eq!(arrow_head.len(), 1);
    let shaft_span = shaft[0];
    let shaft_reference_span = shaft_reference[0];
    assert_close(shaft_span.0 - shaft_reference_span.0, 10.0, 1e-3);
    assert_close(shaft_span.1, own_translation(arrow_head[0].1).0, 1e-3);

    let crossing = stroke_spans(svg, "#dc2626");
    assert_eq!(crossing.len(), 2);
    let crossing_gap = crossing[1].0 - crossing[0].1;
    let crossing_span = crossing[1].1 - crossing[0].0;
    assert_close(crossing_gap / crossing_span, 1.0 / 6.0, 5e-4);
    let gap_center = (crossing[0].1 + crossing[1].0) / 2.0;
    assert_close(
        (gap_center - crossing[0].0) / crossing_span,
        2.0 / 6.0,
        5e-4,
    );
    assert!(!stroke_spans(svg, "#2563eb").is_empty());
    let crossing_mark = paths_with_attr(svg, "fill", "#7e22ce");
    let crossing_reference_mark = paths_with_attr(svg, "fill", "#9333ea");
    assert_eq!(crossing_mark.len(), 1);
    assert_eq!(crossing_reference_mark.len(), 1);
    assert_close(
        own_translation(crossing_mark[0].1).0,
        own_translation(crossing_reference_mark[0].1).0,
        1e-3,
    );
}

fn public_linnest_labels_follow_their_carriers(svg: &str) {
    let left_label = paths_with_attr(svg, "fill", "#ea580c");
    let right_label = paths_with_attr(svg, "fill", "#0891b2");
    assert_eq!(left_label.len(), 1);
    assert_eq!(right_label.len(), 1);
    let label_reference = stroke_spans(svg, "#475569");
    let left_carrier_paths = paths_with_attr(svg, "stroke", "#c2410c");
    let right_carrier_paths = paths_with_attr(svg, "stroke", "#0e7490");
    let left_carrier = stroke_spans(svg, "#c2410c");
    let right_carrier = stroke_spans(svg, "#0e7490");
    assert_eq!(label_reference.len(), 1);
    assert_eq!(left_carrier.len(), 1);
    assert_eq!(right_carrier.len(), 1);
    let label_span = label_reference[0].1 - label_reference[0].0;
    let left_center = (left_carrier[0].0 + left_carrier[0].1) / 2.0;
    let right_center = (right_carrier[0].0 + right_carrier[0].1) / 2.0;
    assert_close((right_center - left_center) / label_span, 2.0 / 6.0, 5e-4);

    let left_label_position = preceding_group_translation(svg, left_label[0].0);
    let right_label_position = preceding_group_translation(svg, right_label[0].0);
    assert_close(left_label_position.0 + 1.5, left_center, 0.02);
    assert_close(right_label_position.0 + 1.5, right_center, 0.02);
    assert_close(
        own_translation(left_carrier_paths[0].1).1 - (left_label_position.1 + 1.5),
        2.5,
        0.1,
    );
    assert_close(
        own_translation(right_carrier_paths[0].1).1 - (right_label_position.1 + 1.5),
        2.5,
        0.1,
    );
}

fn public_linnest_momentum_layers_place_shafts_and_labels(svg: &str) {
    let momentum_reference = paths_with_attr(svg, "stroke", "#78716c");
    let reference_y = own_translation(momentum_reference[0].1).1;
    let reference_spans = stroke_spans(svg, "#78716c");
    assert_eq!(reference_spans.len(), 1);
    let reference_center = (reference_spans[0].0 + reference_spans[0].1) / 2.0;
    for (shaft_color, label_color, side, label_shift) in [
        ("#86198f", "#a21caf", 1.0, 5.0),
        ("#075985", "#0369a1", -1.0, -10.0),
    ] {
        let shafts = paths_with_attr(svg, "stroke", shaft_color);
        let labels = paths_with_attr(svg, "fill", label_color);
        assert_eq!(stroke_spans(svg, shaft_color).len(), 1);
        assert_eq!(labels.len(), 1);
        let shaft_y = own_translation(shafts[0].1).1;
        let label_position = preceding_group_translation(svg, labels[0].0);
        assert_close(reference_y - shaft_y, side * 8.0, 0.02);
        assert_close(shaft_y - (label_position.1 + 1.5), side * 6.0, 0.02);
        assert_close(label_position.0 + 1.5, reference_center + label_shift, 0.02);
    }
}

fn public_linnest_edge_styles_skip_fallbacks(svg: &str) {
    for color in ["#f97316", "#65a30d", "#0f766e"] {
        let spans = stroke_spans(svg, color);
        assert_eq!(spans.len(), 1, "expected one visible {color} edge");
        assert_close(spans[0].1 - spans[0].0, 40.0, 0.02);
    }
    for color in ["#84cc16", "#ca8a04", "#4d7c0f", "#be123c"] {
        assert!(
            paths_with_attr(svg, "stroke", color).is_empty(),
            "unexpected {color} fallback or overridden style"
        );
    }
}

fn public_linnest_overlays_follow_the_unit(svg: &str) {
    for (fill_color, stroke_color, edge_color, node_color, unit) in [
        ("#f472b6", "#9f1239", "#b45309", "#1e3a8a", 10.0),
        ("#22d3ee", "#6d28d9", "#92400e", "#172554", 20.0),
    ] {
        let overlays = paths_with_attr(svg, "fill", fill_color);
        let strokes = paths_with_attr(svg, "stroke", stroke_color);
        let edges = paths_with_attr(svg, "stroke", edge_color);
        let nodes = paths_with_attr(svg, "fill", node_color);
        assert_eq!(overlays.len(), 1);
        assert_eq!(strokes.len(), 1);
        assert_eq!(nodes.len(), 2);
        assert!(!edges.is_empty());
        let (overlay_offset, overlay) = overlays[0];
        assert!(edges.iter().all(|(offset, _)| *offset < overlay_offset));
        assert!(nodes.iter().all(|(offset, _)| *offset < overlay_offset));
        assert!(overlay_offset < strokes[0].0);

        let edge_spans = merged_spans(edges.iter().map(|(_, tag)| horizontal_span(tag)).collect());
        assert_eq!(edge_spans.len(), 1);
        let span = horizontal_span(strokes[0].1);
        assert_close(span.1 - span.0, 4.0 * unit, 1e-3);
        assert_close(span.0, edge_spans[0].0, 1e-3);
        assert_close(span.1, edge_spans[0].1, 1e-3);
        let overlay_position = own_translation(overlay);
        let stroke_y = own_translation(strokes[0].1).1;
        assert_close(span.0 - overlay_position.0, unit, 1e-3);
        assert_close(stroke_y - overlay_position.1, unit, 1e-3);
        for (_, edge) in edges {
            assert_close(own_translation(edge).1, stroke_y, 1e-3);
        }
        for ((_, node), center_x) in nodes.iter().zip([span.0, span.1]) {
            let position = own_translation(node);
            assert_close(position.0 + 0.5 * unit, center_x, 1e-3);
            assert_close(position.1 + 0.5 * unit, stroke_y, 1e-3);
        }
    }
}

#[test]
fn public_linnest_svg_behavior_probes() {
    // The shared SVG also runs the fixture's inline Typst assertions.
    let (base, renderer) = staged(&[MAP_STYLE]);
    let svg = render(
        &base,
        &renderer,
        "linnest-public-behavior.typ",
        include_str!("resources/linnest-public-behavior.typ"),
    );
    public_linnest_fixture_assertions_hold(&svg);
    public_linnest_endpoint_anchor_distances_stay_local(&svg);
    public_linnest_arrow_shafts_and_crossing_gaps(&svg);
    public_linnest_labels_follow_their_carriers(&svg);
    public_linnest_momentum_layers_place_shafts_and_labels(&svg);
    public_linnest_edge_styles_skip_fallbacks(&svg);
    public_linnest_overlays_follow_the_unit(&svg);
}

#[test]
fn public_linnest_style_precedence_is_observable() {
    let fixture = (
        "style-defaults-behavior.typ",
        include_str!("resources/style-defaults-behavior.typ"),
    );
    let (base, renderer) = staged(&[]);
    let mut style_outputs = BTreeMap::new();

    for mode in [
        "defaults",
        "draw-edge",
        "record-edge",
        "draw-endpoint",
        "record-endpoint",
        "half-endpoint",
        "delegate",
        "hidden",
        "decoration",
        "carrier-clean",
        "carrier-hostile",
        "carrier-removed",
        "ordinary",
        "carrier-source",
        "carrier-sink",
        "carrier-auto",
        "carrier-left",
        "carrier-auto-right",
        "carrier-right",
    ] {
        style_outputs.insert(
            mode,
            render_mode(&base, &renderer, fixture, "defaults", mode),
        );
    }
    // Observe precedence in the final painted paths, through public graph.style/draw.
    for (mode, colors) in [
        ("defaults", vec!["#2563eb"]),
        ("draw-edge", vec!["#16a34a"]),
        ("record-edge", vec!["#ea580c"]),
        ("draw-endpoint", vec!["#0891b2", "#ea580c"]),
        ("record-endpoint", vec!["#9333ea", "#ea580c"]),
        ("half-endpoint", vec!["#dc2626", "#ea580c"]),
        ("hidden", vec![]),
        ("decoration", vec!["#16a34a", "#0891b2", "#9333ea"]),
    ] {
        let svg = &style_outputs[mode];
        for color in [
            "#2563eb", "#16a34a", "#ea580c", "#0891b2", "#9333ea", "#dc2626",
        ] {
            assert_eq!(
                !paths_with_attr(svg, "stroke", color).is_empty(),
                colors.contains(&color),
                "unexpected {color} in {mode}",
            );
        }
    }
    assert_eq!(style_outputs["defaults"], style_outputs["delegate"]);
    // Painting overrides and subgraph underlays cannot expose a label-only carrier.
    assert_eq!(
        style_outputs["carrier-clean"],
        style_outputs["carrier-hostile"]
    );
    // Unlaid-out curved graphs choose the same side for carrier and label.
    assert_eq!(style_outputs["carrier-auto"], style_outputs["carrier-left"]);
    assert_eq!(
        style_outputs["carrier-auto-right"],
        style_outputs["carrier-right"]
    );
    // Removing carriers restores the ordinary measured label for all three edge kinds.
    assert_eq!(style_outputs["carrier-removed"], style_outputs["ordinary"]);
    for mode in [
        "carrier-clean",
        "carrier-removed",
        "carrier-source",
        "carrier-sink",
    ] {
        let svg = &style_outputs[mode];
        assert_eq!(paths_with_attr(svg, "fill", "#ea580c").len(), 3, "{mode}");
        if mode == "carrier-source" || mode == "carrier-sink" {
            assert_eq!(paths_with_attr(svg, "stroke", "#2563eb").len(), 2, "{mode}");
        }
    }
}

// Pinned in the momentum fixture so these probes do not depend on the style's
// default arrow offset.
const MOMENTUM_ARROW_OFFSET: f64 = 0.62;
const MOMENTUM_FIXTURE_UNIT_PT: f64 = 10.0;

fn gamma_momentum_fixture() -> (&'static str, &'static str) {
    (
        "gamma-momentum-behavior.typ",
        include_str!("resources/gamma-momentum-behavior.typ"),
    )
}

#[test]
fn public_gammaloop_momentum_arrows_are_placed_along_the_edge() {
    let (base, renderer) = staged(&PHYSICS_STYLE);
    let mut momentum_outputs = BTreeMap::new();
    let mut label_positions = BTreeMap::new();

    for mode in [
        "short",
        "long",
        "arrow-shift",
        "label-shift",
        "label-default",
        "anchor-center",
        "right",
        "no-mark",
        "reverse",
        "undirected",
        "incoming",
        "outgoing",
        "fallback",
        "ordinary",
        "curved-short",
        "curved-long",
        "default-mark",
    ] {
        let svg = render_mode(&base, &renderer, gamma_momentum_fixture(), "short", mode);
        let labels = paths_with_attr(&svg, "fill", "#ea580c");
        // The native label replaces generated particle/q content and appears once.
        assert_eq!(labels.len(), 1, "{mode}");
        label_positions.insert(mode, preceding_group_translation(&svg, labels[0].0));
        assert_eq!(
            paths_with_attr(&svg, "fill", "#16a34a").len(),
            usize::from(mode != "undirected"),
            "{mode}"
        );
        assert_eq!(
            paths_with_attr(&svg, "fill", "#dc2626").len(),
            usize::from(!["no-mark", "fallback", "ordinary", "default-mark"].contains(&mode)),
            "{mode}"
        );
        momentum_outputs.insert(mode, svg);
    }
    // Test the GammaLoop callbacks themselves, independently of the Xbox example.
    for mode in [
        "long",
        "arrow-shift",
        "label-default",
        "no-mark",
        "reverse",
        "undirected",
    ] {
        assert_eq!(label_positions["short"], label_positions[mode], "{mode}");
    }
    // Trimming finite curved attachments changes their adaptive subdivision;
    // use the same physical tolerance as the arrow geometry checks below.
    assert_close(
        label_positions["curved-short"].0,
        label_positions["curved-long"].0,
        0.02,
    );
    assert_close(
        label_positions["curved-short"].1,
        label_positions["curved-long"].1,
        0.02,
    );
    assert_eq!(momentum_outputs["short"], momentum_outputs["label-default"]);
    assert_eq!(momentum_outputs["fallback"], momentum_outputs["ordinary"]);
    assert_close(
        label_positions["label-shift"].0 - label_positions["short"].0,
        -15.0,
        0.02,
    );
    for (mode, length, shift, side, gap) in [
        ("short", 6.0, 5.0, -1.0, 6.0),
        ("long", 24.0, 5.0, -1.0, 6.0),
        ("arrow-shift", 6.0, 10.0, -1.0, 6.0),
        ("label-shift", 6.0, 5.0, -1.0, 6.0),
        ("anchor-center", 6.0, 5.0, -1.0, 4.5),
        ("right", 6.0, 5.0, 1.0, 6.0),
        ("incoming", 6.0, 5.0, -1.0, 6.0),
        ("outgoing", 6.0, 5.0, -1.0, 6.0),
    ] {
        let svg = &momentum_outputs[mode];
        let reference = stroke_spans(svg, "#2563eb");
        let shafts = stroke_spans(svg, "#dc2626");
        assert_eq!(reference.len(), 1, "{mode}");
        assert_eq!(shafts.len(), 1, "{mode}");
        assert_close(shafts[0].1 - shafts[0].0, length, 0.02);
        assert_close(
            (shafts[0].0 + shafts[0].1 - reference[0].0 - reference[0].1) / 2.0,
            shift,
            0.02,
        );
        let shaft_y = own_translation(paths_with_attr(svg, "stroke", "#dc2626")[0].1).1;
        let reference_y = own_translation(paths_with_attr(svg, "stroke", "#2563eb")[0].1).1;
        assert_close(
            shaft_y - reference_y,
            side * MOMENTUM_ARROW_OFFSET * MOMENTUM_FIXTURE_UNIT_PT,
            0.02,
        );
        assert_close(label_positions[mode].1 + 1.5 - shaft_y, side * gap, 0.02);
    }
    let forward = &momentum_outputs["short"];
    let reversed = &momentum_outputs["reverse"];
    let forward_fermion = paths_with_attr(forward, "fill", "#16a34a")[0].1;
    let reversed_fermion = paths_with_attr(reversed, "fill", "#16a34a")[0].1;
    // The triangle's first relative move locates its tip: right for forward,
    // left for reversed. Momentum remains source-to-sink in every orientation.
    assert!(svg_numbers(svg_attr(forward_fermion, "d").unwrap())[2] > 2.0);
    assert_close(
        svg_numbers(svg_attr(reversed_fermion, "d").unwrap())[2],
        0.0,
        1e-6,
    );
    for mode in ["reverse", "undirected", "incoming", "outgoing"] {
        assert_eq!(
            svg_attr(
                paths_with_attr(&momentum_outputs[mode], "fill", "#dc2626")[0].1,
                "d"
            ),
            svg_attr(paths_with_attr(forward, "fill", "#dc2626")[0].1, "d")
        );
    }
    let default_marks = paths_with_attr(&momentum_outputs["default-mark"], "stroke", "#dc2626");
    assert_eq!(default_marks.len(), 2);
    assert!(
        default_marks
            .iter()
            .all(|(_, tag)| svg_attr(tag, "stroke-width") == Some("0.4"))
    );
}

#[test]
fn public_gammaloop_outside_momentum_labels_keep_their_position() {
    let (base, renderer) = staged(&PHYSICS_STYLE);

    let mut outside_positions = BTreeMap::new();
    for mode in [
        "outside-incoming",
        "outside-incoming-ordinary",
        "outside-outgoing",
        "outside-outgoing-ordinary",
        "outside-unmatched",
        "outside-unmatched-ordinary",
        "outside-incoming-shift",
        "outside-outgoing-label-shift",
        "outside-outgoing-anchor",
    ] {
        let svg = render_mode(&base, &renderer, gamma_momentum_fixture(), "short", mode);
        let labels = paths_with_attr(&svg, "fill", "#ea580c");
        assert_eq!(labels.len(), 1, "{mode}");
        let label_position = preceding_group_translation(&svg, labels[0].0);
        let reference = stroke_spans(&svg, "#2563eb")[0];
        let reference_y = own_translation(paths_with_attr(&svg, "stroke", "#2563eb")[0].1).1;
        let position = (
            label_position.0 - reference.0,
            label_position.1 - reference_y,
        );
        outside_positions.insert(mode, position);
        assert_eq!(
            paths_with_attr(&svg, "fill", "#dc2626").len(),
            usize::from(!mode.ends_with("-ordinary")),
            "{mode}"
        );
        if mode == "outside-incoming" {
            // The fixture's label is a rectangular box around actual particle/q content.
            let width = svg_numbers(svg_attr(labels[0].1, "d").unwrap())[3];
            assert_close(position.0 + width, -10.0, 0.02);
        } else if mode == "outside-outgoing" || mode == "outside-unmatched" {
            assert_close(label_position.0 - reference.1, 10.0, 0.02);
        }
    }
    // Ordered external labels retain the ordinary outside position when arrows
    // are enabled, including cut tags with no matching counterpart.
    for (mode, ordinary) in [
        ("outside-incoming", "outside-incoming-ordinary"),
        ("outside-outgoing", "outside-outgoing-ordinary"),
        ("outside-unmatched", "outside-unmatched-ordinary"),
    ] {
        assert_close(
            outside_positions[mode].0,
            outside_positions[ordinary].0,
            1e-6,
        );
        assert_close(
            outside_positions[mode].1,
            outside_positions[ordinary].1,
            1e-6,
        );
    }
    // Explicit momentum placement retains the path carrier. An arrow shift
    // still supplies the omitted label shift, even for prepared external legs.
    for mode in [
        "outside-incoming-shift",
        "outside-outgoing-label-shift",
        "outside-outgoing-anchor",
    ] {
        assert!(outside_positions[mode].1 < outside_positions["outside-outgoing"].1 - 5.0);
    }
}

#[test]
fn public_gammaloop_cross_section_renders() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "epemttbar.dot",
            include_str!("../../../tests/resources/graphs/epemttbar.dot"),
        ),
        (
            "gamma-cross-section-behavior.typ",
            include_str!("resources/gamma-cross-section-behavior.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path()
                .join(TEMPLATES)
                .join("gamma-cross-section-behavior.typ"),
            base.path().join("gamma-cross-section.pdf"),
            &[],
        )
        .unwrap();
}

#[test]
fn public_gammaloop_debug_view_renders() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "gamma-debug.dot",
            r#"digraph {
            a [pos="0,0!"]; b [pos="4,0!"]; incoming [style=invis];
            incoming -> a [particle=fermion, pos="-2,0!"];
            a -> b [particle=fermion];
        }"#,
        ),
        (
            "gamma-debug-behavior.typ",
            include_str!("resources/gamma-debug-behavior.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path().join(TEMPLATES).join("gamma-debug-behavior.typ"),
            base.path().join("gamma-debug.pdf"),
            &[],
        )
        .unwrap();
}

#[test]
fn public_gammaloop_half_edge_labels_render() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "gamma-half-edge.dot",
            r#"digraph {
            a [pos="0,0!"]; b [pos="4,0!"]; c [pos="8,0!"];
            incoming [style=invis]; outgoing [style=invis];
            incoming -> a [particle=q, pos="-2,0!"];
            a -> b [particle=g];
            b -> c [particle=a];
            c -> outgoing [particle=scalar, pos="10,0!"];
        }"#,
        ),
        (
            "gamma-half-edge-vertical.dot",
            r#"digraph {
            a [pos="0,0!"]; b [pos="0,4!"];
            a -> b [particle=g];
        }"#,
        ),
        HALF_EDGE_INDEX_SOURCES,
        (
            "gamma-half-edge-behavior.typ",
            include_str!("resources/gamma-half-edge-behavior.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path()
                .join(TEMPLATES)
                .join("gamma-half-edge-behavior.typ"),
            base.path().join("gamma-half-edge.pdf"),
            &[],
        )
        .unwrap();
}

/// The Typst sources of half-edge tensor indices that FeynKit prints natively,
/// which the template derives without native data as well.
const HALF_EDGE_INDEX_SOURCES: (&str, &str) = (
    "half-edge-index-sources.json",
    include_str!("resources/half-edge-index-sources.json"),
);

/// Unknown index styles are refused by the style, the index helpers and the
/// tensor indices of a half-edge instead of falling back to a default.
#[test]
fn public_gammaloop_half_edge_index_styles_are_validated() {
    let (base, renderer) = staged(&PHYSICS_STYLE);
    let fixture = base.path().join(TEMPLATES).join("index-style.typ");
    for call in [
        r#"physics.style(index-style: "greek")"#,
        r#"physics.half-edge-index-source("lorentz", 1, index-style: "greek")"#,
        r#"physics.half-edge-tensor-indices((hedge: 1, side: "source"), (particle: "a"), index-style: "greek")"#,
    ] {
        fs::write(
            &fixture,
            format!("#import \"gamma-physics-edge-style.typ\" as physics\n#let _ = {call}\n"),
        )
        .unwrap();
        let error = renderer
            .compile_template(&fixture, fixture.with_extension("pdf"), &[])
            .expect_err(&format!("{call} unexpectedly compiled"));
        assert!(
            error
                .to_string()
                .contains(r#"index-style must be "alphabet", "graph", or "raw", got "greek""#),
            "{call}: {error}"
        );
    }
}

/// Imported half-edge IDs, ordinals and endpoint `tensor-indices` strings never
/// reach Typst's `eval`: invalid JSON index entries and endpoint label strings
/// leave the derived indices, while FeynKit's trusted `tensor-index-labels`
/// render option still reaches the stored callbacks.
#[test]
fn public_gammaloop_half_edge_labels_never_evaluate_imported_data() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "gamma-half-edge-untrusted.typ",
            include_str!("resources/gamma-half-edge-untrusted.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path()
                .join(TEMPLATES)
                .join("gamma-half-edge-untrusted.typ"),
            base.path().join("gamma-half-edge-untrusted.pdf"),
            &[],
        )
        .unwrap();
}

/// The index helpers refuse a half-edge ID or ordinal that is not an integer
/// in range before any of it enters a math source. Half-edge `indices` with
/// such entries, native or imported, instead keep the derived indices; see
/// `gamma-half-edge-untrusted.typ`.
#[test]
fn public_gammaloop_half_edge_index_ids_are_validated() {
    let (base, renderer) = staged(&PHYSICS_STYLE);
    let fixture = base.path().join(TEMPLATES).join("index-id.typ");
    let owner = "a half-edge index owner must be a non-negative integer";
    let ordinal = "a half-edge index ordinal must be a positive integer";
    for (call, message) in [
        (
            r#"physics.half-edge-index-source("lorentz", "1) #panic(sys.version) (")"#,
            owner,
        ),
        (
            r#"physics.half-edge-index-source("lorentz", 1, index-style: "graph", ordinal: "2) #panic(sys.version) (")"#,
            ordinal,
        ),
        (r#"physics.half-edge-index("lorentz", -1)"#, owner),
        (
            r#"physics.half-edge-index("adjoint", 1, ordinal: 0)"#,
            ordinal,
        ),
    ] {
        fs::write(
            &fixture,
            format!("#import \"gamma-physics-edge-style.typ\" as physics\n#let _ = {call}\n"),
        )
        .unwrap();
        let error = renderer
            .compile_template(&fixture, fixture.with_extension("pdf"), &[])
            .expect_err(&format!("{call} unexpectedly compiled"))
            .to_string();
        assert!(error.contains(message), "{call}: {error}");
        assert!(
            !error.contains("panicked"),
            "{call} evaluated its payload: {error}"
        );
    }
}

/// Combined half-edge labels on a quark-gluon bubble with momentum arrows and
/// lengthened external legs, with and without edge and node indices, clear
/// each other, the vertices, and the painted edges.
#[test]
fn public_gammaloop_half_edge_labels_clear_a_bubble() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "gamma-half-edge-bubble.typ",
            include_str!("resources/gamma-half-edge-bubble.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path()
                .join(TEMPLATES)
                .join("gamma-half-edge-bubble.typ"),
            base.path().join("gamma-half-edge-bubble.pdf"),
            &[],
        )
        .unwrap();
}

/// Opened cross-sections with half-edge labels through the seam-cut and
/// annulus overlays, including the annulus dictionary form.
#[test]
fn public_gammaloop_half_edge_labels_render_through_overlays() {
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        (
            "gamma-half-edge-overlays.typ",
            include_str!("resources/gamma-half-edge-overlays.typ"),
        ),
    ]);
    renderer
        .compile_template(
            base.path()
                .join(TEMPLATES)
                .join("gamma-half-edge-overlays.typ"),
            base.path().join("gamma-half-edge-overlays.pdf"),
            &[],
        )
        .unwrap();
}

/// Half-edge labels of a quark, a gluon, a photon and a scalar, by `mode`:
/// physics labels with leaders, in a custom label fill, with green momentum
/// arrows, without leaders, and Linnest's own labels beside a hidden edge.
const HALF_EDGE_LEADERS: (&str, &str) = (
    "gamma-half-edge-leaders.typ",
    r##"#import "crates/linnest/typst/src/lib.typ": draw, graph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto, margin: 0pt)
#let render = bind-render(
  graph: graph,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)
#let chain = ```dot
digraph {
  a [pos="0,0!"]; b [pos="4,0!"]; c [pos="8,0!"];
  incoming [style=invis]; outgoing [style=invis];
  incoming -> a [particle=q, pos="-2,0!"];
  a -> b [particle=g];
  b -> c [particle=a];
  c -> outgoing [particle=scalar, pos="10,0!"];
}
```.text
#let mode = sys.inputs.at("mode", default: "leaders")
#let labelled(options: (:), draw: (:)) = render(
  (
    options: (show-half-edge-ids: true) + options,
    layouts: ((steps: 0, label-steps: 0),),
    draw: (title: none) + draw,
  ),
  input: chain,
)
#if mode == "leaders" {
  context labelled()
} else if mode == "custom" {
  context labelled(options: (half-edge-label-fill: rgb("#ff4136")))
} else if mode == "arrows" {
  context labelled(options: (
    momentum-arrows: true,
    momentum-arrow-stroke: (paint: rgb("#2ecc40"), thickness: 1pt, cap: "round"),
  ))
} else if mode == "plain" {
  context labelled(draw: (half-edge-label-style: (leader: false)))
} else if mode == "hidden" {
  draw(
    graph.build({
      graph.node(<a>, pos: graph.pos(x: 0, y: 0))
      graph.node(<b>, pos: graph.pos(x: 4, y: 0))
      graph.node(<c>, pos: graph.pos(x: 0, y: 3))
      graph.node(<d>, pos: graph.pos(x: 4, y: 3))
      graph.edge(graph.source(<a>), graph.sink(<b>), label: "shown")
      graph.edge(graph.source(<c>), graph.sink(<d>), label: "hidden", style: none)
    }),
    show-half-edge-ids: true,
    title: none,
  )
}
"##,
);

/// Each Typst half-edge label is tied to its half by a leader: a 65% opaque
/// hairline in the label's ink, which Typst writes with an alpha channel, and
/// a dot with a paper halo, both of which `feynkit_graph::themed_svg` themes.
/// On these straight halves every hairline shows well past its dot and halo,
/// and momentum arrows, the legs' fixed ones included, paint over leaders.
/// `leader: false` removes leaders, and a hidden edge has neither half-edge
/// labels nor leaders.
#[test]
fn public_gammaloop_half_edge_leaders_render() {
    // The reach of a leader's dot and its halo, in points, at any drawing unit.
    const DOT_REACH: f64 = LEADER_DOT_RADIUS + 0.45 / 2.0;
    /// The half-edge leader hairlines of `svg` in the `ink` of their labels.
    fn hairlines<'a>(svg: &'a str, ink: &str) -> Vec<(usize, &'a str)> {
        paths_with_attr(svg, "stroke", &format!("{ink}a6"))
    }
    let (base, renderer) = staged(&PHYSICS_STYLE);
    let render = |mode: &str| render_mode(&base, &renderer, HALF_EDGE_LEADERS, "leaders", mode);
    let leaders = |mode: &str, ink: &str| {
        let svg = render(mode);
        let hairline = format!(r#"stroke="{ink}a6" stroke-width="0.55" stroke-linecap="round""#);
        let dot =
            format!(r##"fill="{ink}" fill-rule="nonzero" stroke="#ffffff" stroke-width="0.45""##);
        // Label glyphs in the same ink.
        let glyph = format!(r#"fill="{ink}" fill-rule="nonzero"/>"#);
        // Each physics hairline is one relative line from its dot's center;
        // Linnest's own `hidden` drawing has a smaller drawing unit.
        let physics = if mode == "hidden" {
            Vec::new()
        } else {
            hairlines(&svg, ink)
        };
        for (_, tag) in physics {
            let path = svg_attr(tag, "d").unwrap();
            let (at, command) = (path.char_indices())
                .rfind(|(_, command)| matches!(command, 'l' | 'h' | 'v'))
                .unwrap();
            let length = match (command, &svg_numbers(&path[at + 1..])[..]) {
                ('l', &[x, y]) => x.hypot(y),
                ('h' | 'v', &[along]) => along.abs(),
                _ => panic!("{mode}: a hairline of more than one line: {tag}"),
            };
            assert!(
                length - DOT_REACH > 1.4,
                "{mode}: a {length:.3}pt hairline hides under its dot: {tag}"
            );
        }
        (
            svg.matches(&hairline).count(),
            svg.matches(&dot).count(),
            svg.contains(&glyph),
        )
    };
    // Two halves on each of the two inner edges and one on each dangling leg.
    assert_eq!(leaders("leaders", "#6d597a"), (6, 6, true));
    assert_eq!(leaders("custom", "#ff4136"), (6, 6, true));
    assert_eq!(leaders("arrows", "#6d597a"), (6, 6, true));
    assert_eq!(leaders("plain", "#6d597a"), (0, 0, true));
    // Linnest's own labels keep the default ink; only the shown edge has them.
    assert_eq!(leaders("hidden", "#6d597a"), (2, 2, false));

    // The legs' fixed arrows and the inner edges' movable ones all paint
    // after the last leader.
    let svg = render("arrows");
    let arrows = paths_with_attr(&svg, "stroke", "#2ecc40");
    // Each of the four arrows paints a shaft and a stroked head.
    assert_eq!(arrows.len(), 8);
    let last_hairline = hairlines(&svg, "#6d597a").last().unwrap().0;
    assert!(
        arrows.iter().all(|&(at, _)| at > last_hairline),
        "a momentum arrow under a leader"
    );
}

/// The physical radius of Linnest's native SVG half-edge leader dots, in points.
const LEADER_DOT_RADIUS: f64 = 1.15;

/// An opened cross-section on the annulus of `layout-graph`, at the physics
/// drawings' 9pt text, by `mode`: `annulus: true`, the dictionary form, single
/// and zero radius overrides, grid, scale and `draw-after` overrides, drawing
/// units and radii from `draw` or the annulus, indexed vertices, and invalid
/// or non-finite radii. Each `radii` dictionary's `draw-after` checks the
/// radii, radial scale and seam angle the annulus resolved, and paints a
/// magenta marker to show it ran.
const ANNULUS_SIZES: (&str, &str) = (
    "gamma-annulus-sizes.typ",
    r##"#import "@preview/cetz:0.5.1" as cetz
#import "crates/linnest/typst/src/lib.typ": graph, overlays, subgraph
#import "crates/linnest/typst/src/render/layout.typ" as renderer
#import "gamma-physics-edge-style.typ" as physics
#import "gamma-layout-core.typ": bind-render
#set page(width: auto, height: auto, margin: 0pt)
#set text(size: 9pt)
#let render = bind-render(
  graph: graph,
  subgraph: subgraph,
  overlays: overlays,
  renderer: renderer,
  physics: physics,
  edge-style: (default-edge: physics.default-edge, map: physics.default-map),
)
#let forward = ```dot
digraph {
  a; b;
  b -> a [id=0, particle="e-", is_cut=5];
  a -> b [id=1, particle="e-"];
  a -> b [id=2, particle="photon"];
}
```.text
// The native annulus is canonical and conformal, with its seam at the bottom.
#let radii(r-in, r-out, scale: "conformal", ..options) = options.named() + (
  draw-after: info => {
    assert(calc.abs(info.r-in - r-in) < 1e-9, message: repr(info.r-in))
    assert(calc.abs(info.r-out - r-out) < 1e-9, message: repr(info.r-out))
    assert.eq(info.radial-scale, scale)
    assert(calc.abs(info.seam-angle / 1deg + 90) < 1e-9, message: repr(info.seam-angle))
    cetz.draw.circle((0, 0), radius: 0.1, fill: none, stroke: 0.5pt + rgb("#ff00ff"))
  },
)
#let modes = (
  native: (annulus: true),
  dictionary: (annulus: radii(2.4, 8.2)),
  grid: (annulus: (show-grid: true)),
  plain: (annulus: radii(2.4, 8.2, show-grid: false)),
  outer: (annulus: radii(2.0 * 2.4 / 8.2, 2.0, r-out: 2.0)),
  inner: (annulus: radii(2.0, 2.0 * 8.2 / 2.4, r-in: 2.0)),
  zero: (annulus: radii(0, 8.2, r-in: 0)),
  linear: (annulus: radii(2.4, 8.2, scale: "linear", conformal: false)),
  linear-scale: (annulus: radii(2.4, 8.2, scale: "linear", radial-scale: "linear")),
  kept: (annulus: radii(2.4, 8.2), draw: (draw-after: none)),
  large: (annulus: true, draw: (unit: 3.0)),
  draw-unit: (annulus: true, draw: (unit: 27pt)),
  annulus-unit: (annulus: (unit: 27pt)),
  auto-unit: (annulus: true, draw: (unit: auto)),
  indexed: (annulus: true, options: (show-node-index: true)),
  negative: (annulus: (r-in: -1.0)),
  automatic: (annulus: (r-out: auto)),
  inverted: (annulus: (r-in: 5.0, r-out: 3.0)),
  draw-outer: (annulus: true, draw: (r-out: 2.0)),
  draw-radii: (annulus: radii(2.0 * 2.4 / 8.2, 2.0), draw: (r-out: 2.0)),
  split-radii: (annulus: radii(1.0, 2.0, r-in: 1.0), draw: (r-out: 2.0)),
  draw-zero: (annulus: true, draw: (r-in: 0, r-out: 0)),
  infinite: (annulus: (r-out: float.inf)),
  overflow: (annulus: (r-in: 1e308)),
)
#let config = modes.at(sys.inputs.at("mode", default: "native"))
#context render(
  (
    options: (
      mode: "cross-section",
      annulus: config.annulus,
      show-half-edge-ids: true,
    ) + config.at("options", default: (:)),
    layouts: ((solver: (seed: 42)),),
    draw: (title: none) + config.at("draw", default: (:)),
  ),
  input: forward,
)
"##,
);

/// `layout-graph`'s annulus, in both forms, matches Linnest's native SVG
/// `AnnulusOverlay::default()`: a canonical conformal `r_in = 2.4`, `r_out =
/// 8.2` ring seamed at the bottom, with the native `PAD = 0.4` canvas padding at
/// the drawing unit, here 13.5pt (`unit: 1.5` at 9pt text), and a polar grid of
/// three rings and six spokes in the theme's `grid` ink. Explicit annulus keys
/// override those defaults: a single positive radius keeps the native ratio for
/// the other, a zero `r-in` keeps the native `r_out`, `draw` radii patch the
/// annulus before that inference, `conformal: false` or a `radial-scale` makes
/// the ring linear, and invalid or non-finite radii fail. An annulus `unit`
/// measures the layout as a `draw` unit does, `draw: (unit: auto)` keeps the
/// inherited one, and `draw: (draw-after: none)` keeps the annulus callback.
/// Leader dots keep their physical radius when the drawing unit doubles, and
/// unlabelled vertices the native radius, which indexed vertices outgrow to fit
/// their labels.
#[test]
fn public_gammaloop_annulus_matches_native_dimensions() {
    /// The path data of the polar grid.
    fn grid_paths(svg: &str) -> Vec<&str> {
        paths_with_attr(svg, "stroke", "#e4e4e7")
            .into_iter()
            .filter(|(_, tag)| svg_attr(tag, "stroke-width") == Some("0.35"))
            .map(|(_, tag)| svg_attr(tag, "d").unwrap())
            .collect()
    }
    const UNIT: f64 = 13.5;
    // The ring and grid set the width: twice `r_out` plus the padding.
    const NATIVE_WIDTH: f64 = 2.0 * (8.2 + 0.4) * UNIT;
    let (base, renderer) = staged(&PHYSICS_STYLE);
    let render = |mode: &str| render_mode(&base, &renderer, ANNULUS_SIZES, "native", mode);
    let width = |svg: &str| {
        let tag = &svg[..svg.find('>').unwrap()];
        svg_numbers(svg_attr(tag, "viewBox").unwrap())[2]
    };
    let grid = |svg: &str| grid_paths(svg).len();
    // The radii of the grid's rings, the circles among its paths, in points.
    let rings = |svg: &str| {
        let mut radii: Vec<f64> = (grid_paths(svg).into_iter())
            .filter(|path| path.contains('c'))
            .map(|path| svg_numbers(path)[2])
            .collect();
        radii.sort_by(f64::total_cmp);
        radii
    };
    let assert_rings = |svg: &str, expected: [f64; 3], mode: &str| {
        let radii = rings(svg);
        assert_eq!(radii.len(), 3, "{mode}: {radii:?}");
        for (radius, expected) in radii.into_iter().zip(expected) {
            assert_close(radius, expected * UNIT, 1e-6);
        }
    };
    // The native middle ring is the geometric mean of the radii.
    let conformal = [2.4, (2.4_f64 * 8.2).sqrt(), 8.2];
    // The magenta marker of a `radii` dictionary's `draw-after`.
    let marked = |svg: &str| paths_with_attr(svg, "stroke", "#ff00ff").len() == 1;
    // One dot on each of the six half-edges, with the native radius.
    let assert_dots = |svg: &str, mode: &str| {
        let dots: Vec<_> = paths_with_attr(svg, "stroke", "#ffffff")
            .into_iter()
            .filter(|(_, tag)| svg_attr(tag, "fill") == Some("#6d597a"))
            .collect();
        assert_eq!(dots.len(), 6, "{mode}");
        for (_, tag) in dots {
            let numbers = svg_numbers(svg_attr(tag, "d").unwrap());
            let radius = numbers
                .iter()
                .fold(0.0, |reach: f64, value| reach.max(value.abs()));
            assert_close(radius, LEADER_DOT_RADIUS, 1e-6);
        }
    };
    // The radii of the two vertex circles, in points.
    let vertices = |svg: &str| -> Vec<f64> {
        (paths_with_attr(svg, "stroke", "#3d2645").into_iter())
            .filter(|(_, tag)| svg_attr(tag, "stroke-width") == Some("1.45"))
            .filter(|(_, tag)| svg_attr(tag, "fill") == Some("none"))
            .map(|(_, tag)| svg_numbers(svg_attr(tag, "d").unwrap())[2])
            .collect()
    };

    let native = render("native");
    assert_close(width(&native), NATIVE_WIDTH, 1e-6);
    assert_eq!(grid(&native), 3 + 6);
    assert_rings(&native, conformal, "native");
    // The seam pennant is opaque, as in native SVG, so `themed_svg` repaints
    // its fill in the theme's seam ink.
    assert_eq!(paths_with_attr(&native, "fill", "#2563eb").len(), 1);
    assert_dots(&native, "native");
    let unlabelled = vertices(&native);
    assert_eq!(unlabelled.len(), 2);
    for radius in unlabelled {
        assert_close(radius, 0.16 * UNIT, 1e-6);
    }
    // Without `canonical` or `conformal`, a dictionary keeps the native seam
    // and scale, which each `radii` callback checks too.
    assert_eq!(render("grid"), native);
    for mode in ["dictionary", "kept"] {
        let svg = render(mode);
        assert!(marked(&svg), "{mode}: the annulus draw-after did not run");
        assert_close(width(&svg), NATIVE_WIDTH, 1e-6);
        assert_eq!(grid(&svg), 3 + 6, "{mode}");
        assert_rings(&svg, conformal, mode);
        assert_dots(&svg, mode);
    }
    let plain = render("plain");
    assert!(marked(&plain));
    assert_eq!(grid(&plain), 0);
    for mode in ["linear", "linear-scale"] {
        let svg = render(mode);
        assert!(marked(&svg), "{mode}");
        assert_rings(&svg, [2.4, (2.4 + 8.2) / 2.0, 8.2], mode);
    }
    // A zero `r-in` keeps the native outer ring, with a linear grid.
    let zero = render("zero");
    assert!(marked(&zero));
    assert_close(width(&zero), NATIVE_WIDTH, 1e-6);
    assert_rings(&zero, [0.0, 8.2 / 2.0, 8.2], "zero");
    let outer = render("outer");
    assert!(marked(&outer));
    assert!(width(&outer) < NATIVE_WIDTH / 2.0, "{}", width(&outer));
    assert_eq!(grid(&outer), 3 + 6);
    let inner = render("inner");
    assert!(marked(&inner));
    assert_eq!(grid(&inner), 3 + 6);
    // A `draw` radius patches the annulus before the other is inferred, so
    // `draw: (r-out: 2.0)` keeps the native ratio rather than leaving the
    // default `r-in` outside it.
    let draw_in = 2.0 * 2.4 / 8.2;
    for mode in ["draw-outer", "draw-radii"] {
        let svg = render(mode);
        assert_eq!(marked(&svg), mode == "draw-radii", "{mode}");
        assert_rings(&svg, [draw_in, (draw_in * 2.0).sqrt(), 2.0], mode);
    }
    // An annulus `r-in` and a `draw` `r-out` combine without inference.
    let split = render("split-radii");
    assert!(marked(&split));
    assert_rings(&split, [1.0, 2.0_f64.sqrt(), 2.0], "split-radii");

    let large = render("large");
    assert_close(width(&large), 2.0 * NATIVE_WIDTH, 1e-6);
    assert_eq!(grid(&large), 3 + 6);
    assert_dots(&large, "large");
    // An annulus unit measures labels at that unit, as a draw unit does.
    let draw_unit = render("draw-unit");
    assert_close(width(&draw_unit), 2.0 * NATIVE_WIDTH, 1e-6);
    assert_eq!(render("annulus-unit"), draw_unit);
    assert_eq!(render("auto-unit"), native);

    let indexed = vertices(&render("indexed"));
    assert_eq!(indexed.len(), 2);
    for radius in indexed {
        assert!(
            radius > 2.0 * 0.16 * UNIT,
            "an indexed vertex of {radius}pt"
        );
    }

    for (mode, radii) in [
        ("negative", "r-in: -1.0 and r-out: 8.2"),
        ("automatic", "r-in: 2.4 and r-out: auto"),
        ("inverted", "r-in: 5.0 and r-out: 3.0"),
        ("draw-zero", "r-in: 0 and r-out: 0"),
        ("infinite", "r-in: 2.4 and r-out: float.inf"),
        ("overflow", "r-in: 1e308 and r-out: float.inf"),
    ] {
        let source = ANNULUS_SIZES
            .1
            .replace("default: \"native\"", &format!("default: \"{mode}\""));
        let fixture = base.path().join(TEMPLATES).join(ANNULUS_SIZES.0);
        fs::write(&fixture, source).unwrap();
        let error = renderer
            .compile_template(&fixture, fixture.with_extension("svg"), &[])
            .unwrap_err();
        let message = format!(
            "layout-graph annulus radii need finite numbers with 0 <= r-in < r-out, got {radii}"
        );
        assert!(error.to_string().contains(&message), "{mode}: {error}");
    }
}

#[test]
fn public_configurable_map_style_behavior_is_observable() {
    let (base, renderer) = staged(&[
        MAP_STYLE,
        (
            "map-style-behavior.typ",
            include_str!("resources/map-style-behavior.typ"),
        ),
    ]);
    let fixture = base.path().join(".clinnet/templates/map-style-case.typ");
    let output = base.path().join("map-style-case.svg");
    let mut default_svg = None;
    for (case, unit, radius, node_width, widths) in [
        ("defaults", 13.5, 0.08, "0.5", ["0.2", "0.4", "0.5", "1"]),
        ("reference", 13.5, 0.08, "0.5", ["0.2", "0.4", "0.5", "1"]),
        ("scaled", 20.0, 0.3, "0.5", ["0.2", "0.4", "0.5", "1"]),
        ("derived", 10.0, 0.3, "1.25", ["0.5", "1", "1.25", "2.5"]),
        (
            "overrides",
            10.0,
            0.3,
            "1.75",
            ["0.625", "0.875", "1.25", "3"],
        ),
    ] {
        fs::write(
            &fixture,
            format!(
                "#set page(width: auto, height: auto, margin: 0pt, fill: none)\n\
                 #set text(size: 10pt)\n\
                 #import \"map-style-behavior.typ\": cases\n\
                 #cases.at(\"{case}\")\n"
            ),
        )
        .unwrap();
        renderer
            .compile_template(&fixture, &output, &[])
            .unwrap_or_else(|error| panic!("map-style case {case}: {error:?}"));
        let svg = fs::read_to_string(&output).unwrap();
        if case == "defaults" {
            default_svg = Some(svg.clone());
        } else if case == "reference" {
            assert_eq!(
                Some(&svg),
                default_svg.as_ref(),
                "default rendering changed"
            );
        }
        let nodes = paths_with_attr(&svg, "fill", "#000000")
            .into_iter()
            .filter(|(_, tag)| svg_attr(tag, "stroke-width") == Some(node_width))
            .collect::<Vec<_>>();
        assert_eq!(nodes.len(), 2, "{case}: hidden nodes must not be painted");
        assert_close(
            own_translation(nodes[1].1).0 - own_translation(nodes[0].1).0,
            6.0 * unit,
            1e-3,
        );
        for (_, node) in nodes {
            assert_eq!(svg_attr(node, "stroke-width"), Some(node_width), "{case}");
            let coordinates = svg_numbers(svg_attr(node, "d").unwrap());
            let xs: Vec<_> = coordinates.iter().step_by(2).copied().collect();
            let min = xs.iter().copied().fold(f64::INFINITY, f64::min);
            let max = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            assert_close(max - min, 2.0 * radius * unit, 1e-3);
        }
        let strokes = paths_with_attr(&svg, "stroke", "#000000");
        for width in widths {
            assert!(
                strokes
                    .iter()
                    .any(|(_, path)| svg_attr(path, "stroke-width") == Some(width)),
                "{case}: missing {width}pt stroke"
            );
        }
        assert!(
            strokes.iter().all(|(_, path)| {
                svg_attr(path, "stroke-width")
                    .is_some_and(|width| width == node_width || widths.contains(&width))
            }),
            "{case}: unexpected inherited stroke width"
        );
    }
}

#[test]
fn public_weighted_cut_rejects_invalid_selections_and_stale_topology() {
    let (base, renderer) = staged(&[MAP_STYLE]);
    let fixture = base.path().join(TEMPLATES).join("invalid-cut.typ");
    let output = base.path().join("invalid-cut.svg");
    let prelude = r#"
#set page(width: auto, height: auto)
#import "crates/linnest/typst/src/lib.typ": graph, subgraph, layout, draw
#import graph: node, edge, source, sink
#import "map-style.typ": momentum
#let g = graph.build({
  node(<a>); node(<b>); node(<c>)
  edge(<e>, source(<a>), sink(<b>))
  edge(<f>, source(<b>), sink(<c>))
  edge(<out>, source(<c>))
})
#let left = subgraph.select(g, source: (<e>,))
#let right = subgraph.select(g, sink: (<e>,))
"#;
    // Prove the shared setup and installed Wasm work before accepting any failure.
    fs::write(
        &fixture,
        format!(
            "{prelude}\n#let opened = graph.cut(g, left: subgraph.with-data(g, left, hedge: (winding: 2)), right: right)\n#assert(graph.boundaries(opened).len() == 4)"
        ),
    )
    .unwrap();
    renderer.compile_template(&fixture, &output, &[]).unwrap();

    let mut cases = vec![
        (
            "overlap".to_owned(),
            "#let _ = graph.cut(g, left: left, right: left)".to_owned(),
            "disjoint, paired half-edges",
        ),
        (
            "not-inverse".to_owned(),
            "#let _ = graph.cut(g, left: left, right: subgraph.select(g, sink: (<f>,)))".to_owned(),
            "right must be the involution of left",
        ),
        (
            "dangling".to_owned(),
            "#let _ = graph.cut(g, left: subgraph.select(g, source: (<out>,)), right: right)".to_owned(),
            "select exactly one half of each paired edge on each side",
        ),
        (
            "mismatched-winding".to_owned(),
            "#let _ = graph.cut(g, left: subgraph.with-data(g, left, hedge: (winding: 2)), right: subgraph.with-data(g, right, hedge: (winding: 3)))".to_owned(),
            "winding must be a positive integer agreeing on both sides",
        ),
        (
            "unknown-name".to_owned(),
            "#let _ = subgraph.select(g, edges: (<missing>,))".to_owned(),
            "subgraph.select: unknown edge",
        ),
        (
            "unknown-hedge".to_owned(),
            "#let _ = subgraph.select(g, hedges: (99,))".to_owned(),
            "subgraph.select: unknown half-edge ID",
        ),
        (
            "unselected-annotation".to_owned(),
            "#let _ = subgraph.hedge-data(left, subgraph.hedges(right).first())".to_owned(),
            "subgraph.hedge-data: half-edge ID is not selected",
        ),
        (
            "raw-bytes".to_owned(),
            "#let _ = graph.edges(g, subgraph: left.bytes)".to_owned(),
            "subgraph: expected a Linnest subgraph object",
        ),
    ];
    for (options, expected) in [
        ("1", "momentum: expected named options"),
        ("gap: 0.2", "momentum: unknown arrow option gap"),
        ("label: none", "momentum: label must be a dictionary"),
        ("label: 1", "momentum: label must be a dictionary"),
        ("label: ()", "momentum: label must be a dictionary"),
        (
            "label: (length: 1)",
            "momentum: unknown label option length",
        ),
    ] {
        cases.push((
            format!("momentum-{options}"),
            format!("#let _ = momentum({options})"),
            expected,
        ));
    }
    // Name maps validate every supplied key, including explicit no-op entries.
    for (kind, key, missing) in [("node", "a", "A"), ("edge", "e", "E")] {
        for name in [missing, "0", "*", "default"] {
            cases.push((
                format!("map-{kind}-unknown-{name}"),
                format!("#let _ = graph.map(g, {kind}: (\"{name}\": none))"),
                "no record named",
            ));
        }
        for invalid in ["0", "false", "auto", "\"patch\"", "[patch]", "()"] {
            cases.push((
                format!("map-{kind}-invalid-mapper-{invalid}"),
                format!("#let _ = graph.map(graph.build(), {kind}: {invalid})"),
                "expected none, a callback, or a name-keyed dictionary",
            ));
            cases.push((
                format!("map-{kind}-invalid-entry-{invalid}"),
                format!("#let _ = graph.map(g, {kind}: ({key}: {invalid}))"),
                "must be none, a dictionary, or a callback",
            ));
            for mapper in [
                format!("_ => {invalid}"),
                format!("({key}: _ => {invalid})"),
            ] {
                cases.push((
                    format!("map-{kind}-invalid-return-{mapper}"),
                    format!("#let _ = graph.map(g, {kind}: {mapper})"),
                    "callback must return none or a dictionary",
                ));
            }
        }
        cases.push((
            format!("map-{kind}-unknown-on-empty-graph"),
            format!("#let _ = graph.map(graph.build(), {kind}: ({key}: none))"),
            "no record named",
        ));
    }
    for kind in ["graph", "source", "sink"] {
        cases.push((
            format!("map-{kind}-rejects-dictionary"),
            format!("#let _ = graph.map(g, {kind}: (:))"),
            "expected none or a callback",
        ));
    }
    for name in ["D1", "D1.00", "D1.3", "d1.0"] {
        cases.push((
            format!("map-unknown-cut-fragment-{name}"),
            format!(
                r#"#let master = graph.build({{
  node(<a>); node(<b>)
  edge(<D1>, source(<a>), sink(<b>))
}})
#let opened = graph.cut(master,
  left: subgraph.with-data(master, subgraph.select(master, source: (<D1>,)), hedge: (winding: 2)),
  right: subgraph.select(master, sink: (<D1>,)),
)
#let _ = graph.map(opened, edge: ("{name}": none))"#
            ),
            "graph.map edge: no record named",
        ));
    }
    for winding in ["0", "-1", "1.5", "\"2\""] {
        cases.push((
            format!("invalid-winding-{winding}"),
            format!(
                "#let _ = graph.cut(g, left: subgraph.with-data(g, left, hedge: (winding: {winding})), right: right)"
            ),
            "winding must be a positive integer agreeing on both sides",
        ));
    }
    for (left_winding, right_winding) in [("2", "2.0"), ("2.0", "2")] {
        cases.push((
            format!("mixed-winding-types-{left_winding}-{right_winding}"),
            format!(
                "#let _ = graph.cut(g, left: subgraph.with-data(g, left, hedge: (winding: {left_winding})), right: subgraph.with-data(g, right, hedge: (winding: {right_winding})))"
            ),
            "winding must be a positive integer agreeing on both sides",
        ));
    }
    // All-false masks have no out-of-range selected IDs to expose a size mismatch.
    for size in [4, 6] {
        cases.push((
            format!("wrong-mask-size-{size}-for-5-hedges"),
            format!(
                r#"#let other = graph.build({{
  node(<other>)
  for _ in range({size}) {{ edge(source(<other>)) }}
}})
#let malformed = left + (bytes: subgraph.select(other).bytes)
#assert(malformed.topology == left.topology and subgraph.hedges(malformed) == ())
#let _ = graph.edges(g, subgraph: malformed)"#
            ),
            "subgraph: mask size does not match graph",
        ));
    }
    // Identical sizes, names, and hedge IDs are insufficient: e's source moved.
    let changed_source = r#"
#let g = graph.build({
  node(<a>); node(<b>); node(<c>)
  edge(<e>, source(<c>), sink(<b>))
  edge(<f>, source(<b>), sink(<c>))
  edge(<out>, source(<c>))
})
"#;
    for consumer in [
        "#let _ = graph.nodes(g, subgraph: left)",
        "#let _ = graph.edges(g, subgraph: left)",
        "#let _ = layout(g, subgraph: left)",
        "#draw(g, subgraph: left)",
        "#let _ = subgraph.with-data(g, left)",
        "#let _ = subgraph.complement(g, left)",
        "#let _ = graph.cut(g, left: left, right: right)",
    ] {
        cases.push((
            format!("stale-source: {consumer}"),
            format!("{changed_source}\n{consumer}"),
            "subgraph: topology does not match graph",
        ));
    }
    for (name, body, expected) in cases {
        fs::write(&fixture, format!("{prelude}\n{body}")).unwrap();
        let error = renderer
            .compile_template(&fixture, &output, &[])
            .expect_err(&format!("{name} unexpectedly compiled"));
        assert!(
            error.to_string().contains(expected),
            "{name}: expected diagnostic {expected:?}, got {error}"
        );
    }
}

#[test]
fn public_gammaloop_momentum_geometry_ignores_label_visibility() {
    let (base, renderer) = staged(&PHYSICS_STYLE[..2]);
    let fixture = (
        "gamma-momentum-side-behavior.typ",
        include_str!("resources/gamma-momentum-side-behavior.typ"),
    );
    let mut baseline: Option<Vec<(String, (f64, f64))>> = None;

    for mode in [
        "full-above",
        "full-below",
        "particle-above",
        "particle-below",
        "none-above",
        "none-below",
    ] {
        let svg = render_mode(&base, &renderer, fixture, "full-above", mode);
        let particle = paths_with_attr(&svg, "stroke", "#2563eb");
        assert!(!particle.is_empty(), "{mode}");
        assert_eq!(paths_with_attr(&svg, "fill", "#dc2626").len(), 9, "{mode}");
        let origin = own_translation(particle[0].1);
        // Text changes the canvas bounds. Compare pinned arrowheads and particle
        // paths relative to the first particle path. Attached arrows are painted
        // after all edges, and their shafts may span both halves in one path;
        // curve-level fixtures check those continuous carriers separately.
        let mut geometry = svg_paths(&svg)
            .into_iter()
            .filter(|(_, tag)| {
                svg_attr(tag, "stroke") == Some("#2563eb")
                    || svg_attr(tag, "fill") == Some("#dc2626")
            })
            .map(|(_, tag)| {
                let position = own_translation(tag);
                (
                    // Typst may elide a redundant relative move in identical paths.
                    svg_attr(tag, "d").unwrap().replace("m 0 0", ""),
                    (position.0 - origin.0, position.1 - origin.1),
                )
            })
            .collect::<Vec<_>>();
        geometry.sort_by(|left, right| {
            left.0
                .cmp(&right.0)
                .then_with(|| left.1.1.total_cmp(&right.1.1))
                .then_with(|| left.1.0.total_cmp(&right.1.0))
        });
        if let Some(expected) = &baseline {
            assert_eq!(geometry.len(), expected.len(), "{mode}");
            for (actual, expected) in geometry.iter().zip(expected) {
                assert_same_geometry(&actual.0, &expected.0, mode);
                assert_close(actual.1.0, expected.1.0, 1e-4);
                assert_close(actual.1.1, expected.1.1, 1e-4);
            }
        } else {
            baseline = Some(geometry);
        }
    }
}

#[test]
fn public_gammaloop_external_order_tracks_physical_indices() {
    let fixture = (
        "gamma-external-order-behavior.typ",
        include_str!("resources/gamma-external-order-behavior.typ"),
    );
    let (base, renderer) = staged(&[
        PHYSICS_STYLE[0],
        PHYSICS_STYLE[1],
        PHYSICS_STYLE[2],
        fixture,
    ]);
    renderer
        .compile_template(
            base.path().join(TEMPLATES).join(fixture.0),
            base.path().join("gamma-external-order.pdf"),
            &[],
        )
        .unwrap();
}

#[test]
fn public_native_curve_splits_layers_and_route_points_behave() {
    let (base, renderer) = staged(&[
        (
            "crates/kurvst/typst/tests/pattern-split.typ",
            include_str!("../../kurvst/typst/tests/pattern-split.typ"),
        ),
        (
            "crates/kurvst/typst/tests/layer-offset.typ",
            include_str!("../../kurvst/typst/tests/layer-offset.typ"),
        ),
        (
            "route-points-behavior.typ",
            include_str!("resources/route-points-behavior.typ"),
        ),
    ]);
    let source = r#"#include "crates/kurvst/typst/tests/pattern-split.typ"
#include "crates/kurvst/typst/tests/layer-offset.typ"
#include "route-points-behavior.typ"
"#;
    render(&base, &renderer, "native-geometry.typ", source);
}

#[test]
fn public_overlays_legend_and_visual_alphabet_behave() {
    let (base, renderer) = staged(&[
        (
            "physics-edge-style.typ",
            include_str!("../../../assets/embedded/drawing/templates/physics-edge-style.typ"),
        ),
        PHYSICS_STYLE[1],
        (
            "visual-alphabet.typ",
            include_str!("../../../assets/embedded/drawing/templates/visual-alphabet.typ"),
        ),
    ]);
    let source = r##"#set page(width: 17.6cm, height: auto, margin: 6mm, fill: white)
#import "@preview/cetz:0.5.1" as cetz
#import "crates/linnest/typst/src/lib.typ" as linnest
#import "visual-alphabet.typ" as alphabet
#import linnest: curve, draw, graph, layout, legend, overlays

// 1. Convex hull drops interior, collinear, and duplicate points.
#let tri-only = overlays.rounded-hull(((0, 0), (4, 0), (2, 3)), 0.5, steps: 4)
#let tri-with-interior = overlays.rounded-hull(((0, 0), (4, 0), (2, 3), (2, 1), (2, 0), (0, 0)), 0.5, steps: 4)
#assert.eq(tri-only.len(), tri-with-interior.len())
#let disc-dup = overlays.rounded-hull(((1, 2), (1, 2)), 0.5, steps: 4)
#assert(disc-dup.len() >= 12)

// 2. vertex-hull accepts both Typst labels and string names, and cut-through threads edges.
#let g = graph.build({
  graph.node(<a>, pos: graph.pos(x: -1, y: 0.7))
  graph.node(<b>, pos: graph.pos(x: -1, y: -0.7))
  graph.node(<c>, pos: graph.pos(x: 1, y: 0.7))
  graph.node(<d>, pos: graph.pos(x: 1, y: -0.7))
  graph.edge(<top>, graph.source(<a>), graph.sink(<c>), particle: "d")
  graph.edge(<bot>, graph.source(<b>), graph.sink(<d>), particle: "d")
  graph.edge(<l>, graph.source(<a>), graph.sink(<b>), particle: "a")
  graph.edge(<r>, graph.source(<c>), graph.sink(<d>), particle: "g")
  graph.edge(<p1>, graph.source(<c>), graph.sink(<a>), particle: "plain")
  graph.edge(<p2>, graph.source(<d>), graph.sink(<b>), particle: "plain")
})
#let cut-g = graph.cut-edges(
  g,
  (p1: (group: "p1", y: 0.7), p2: (group: "p2", y: -0.7)),
  x: (left: -2.2, right: 2.2),
)
#assert.eq(graph.boundaries(cut-g).len(), 4)
#let solved = layout(graph.style(cut-g, unit: 7mm), steps: 0, epochs: 0)
#draw(solved, padding: 0.7, draw-after: (sg, bounds) => {
  overlays.vertex-hull(sg, (<a>, <b>, <c>), radius: 0.45)
  overlays.vertex-hull(sg, ("a", "b", "d"), radius: 0.35, color: rgb("#2563eb"))
  overlays.endpoint-clusters(sg, fills: (p1: blue.transparentize(82%), p2: orange.transparentize(82%)))
  overlays.seam-cuts(sg, bounds, pad-y: 0.4)
  overlays.cut-through(sg, (<bot>, <top>))
  overlays.counterterm((0, 0), scheme: "ms-bar")
  overlays.counterterm((0.5, 0), scheme: "on-shell")
  overlays.counterterm((1.0, 0), scheme: "unspecified")
  overlays.puncture((-0.5, 0), orientation: "out")
  overlays.rooted-cut-ray((0, -1.2), angle: 30deg, length: 1.0, show-puncture: true)
  overlays.rooted-cut-ray((0, -1.2), angle: -30deg, length: 1.0, show-puncture: false)
})

// 3. Multi-over under-path and zero-gap short-circuit.
#cetz.canvas(length: 7mm, {
  let u = curve.line((-1.5, 0), (1.5, 0))
  let o1 = curve.line((-0.6, -0.7), (-0.6, 0.7))
  let o2 = curve.line((0.6, -0.7), (0.6, 0.7))
  overlays.under-path(u, (o1, o2), gap: 0.35, stroke: black + 1pt)
  overlays.under-path(u, o1, gap: 0.0, stroke: black + 0.5pt)
})

// 4. Strip-to-annulus embedding + half-edge cut styling (`overlays.cut-edge-style` & `overlays.half-edge-style`).
#let cut-styled = overlays.cut-edge-style(
  (source-style: (stroke: black + 0.9pt), sink-style: (stroke: black + 0.9pt)),
  (<top>, <bot>),
  initial-state: true,
)
#let cut-hairline = overlays.cut-edge-style(
  (source-style: (stroke: black + 0.9pt), sink-style: (stroke: black + 0.9pt)),
  (<top>, <bot>),
  initial-state: true,
  endpoint: "hairline",
  show-bridge: true,
)
#let general-he = overlays.half-edge-style(
  (source-style: (stroke: black + 0.9pt), sink-style: (stroke: black + 0.9pt)),
  gap: 0.4,
  show-bridge: true,
)
#let ann-check = overlays.to-annulus(solved)
#assert(
  graph.edges(ann-check.graph).any(e => (
    (e.source == none) != (e.sink == none)
      and type(e.at("data", default: none)) == dictionary
      and e.data.at("annulus-seam", default: false) == true
  )),
  message: "to-annulus should tag mapped dangling seam edges with annulus-seam: true",
)
// Flat-strip label positions and anchors, from the record, its statements or
// its data, do not survive the map: annulus labels follow their carriers.
#let stale = graph.map(solved, edge: e => (
  label-pos: (3, 2), statements: ("label-anchor": "east"), label-anchor: "east",
))
#assert(graph.edges(stale).all(e => (
  e.at("label-pos", default: none) != none
    and e.statements.at("label-anchor", default: none) == "east"
)))
#for e in graph.edges(overlays.to-annulus(stale).graph) {
  assert(e.at("label-pos", default: none) == none, message: "to-annulus clears strip label-pos")
  assert(
    "label-pos" not in e.statements and "label-anchor" not in e.statements,
    message: "to-annulus clears strip label statements: " + repr(e.statements),
  )
  assert(e.data.at("label-anchor", default: none) == none, message: "to-annulus clears strip label-anchor data")
}
#let top-edge = graph.edges(solved).find(e => e.at("name", default: none) == <top>)
#let top-styled = (cut-styled.source-style)((eid: top-edge.edge, edge: top-edge, source-half-edge: top-edge.source, sink-half-edge: top-edge.sink))
#assert(
  top-styled.first().at("split-gap", default: 0) == 0.40,
  message: "cut-edge-style should match graph.build label names like <top> via edge.edge.name",
)
#let dashed-cut = overlays.cut-edge-style(
  (source-style: (stroke: (paint: black, thickness: 1.4pt, dash: (0.1em, 0.45em), cap: "round")), sink-style: (stroke: (paint: black, thickness: 1.4pt, dash: (0.1em, 0.45em), cap: "round"))),
  (<top>,),
)
#let dashed-styled = (dashed-cut.source-style)((eid: top-edge.edge, edge: top-edge, source-half-edge: top-edge.source, sink-half-edge: top-edge.sink))
#assert(
  dashed-styled.first().at("split-gap", default: 0) >= 0.75
    and dashed-styled.first().stroke.cap == "round",
  message: "dashed cut edges should preserve cap: round and auto-widen split-gap",
)
#draw(solved, unit: 7mm, source-style: cut-styled.source-style, sink-style: cut-styled.sink-style)
#draw(solved, unit: 7mm, source-style: general-he.source-style, sink-style: general-he.sink-style)
#overlays.draw-annulus(
  solved,
  unit: 7mm,
  source-style: cut-styled.source-style,
  sink-style: cut-styled.sink-style,
  cluster-fills: (p1: blue.transparentize(82%), p2: orange.transparentize(82%)),
  show-grid: true,
)
#overlays.draw-annulus(
  solved,
  unit: 7mm,
  source-style: cut-hairline.source-style,
  sink-style: cut-hairline.sink-style,
)

// 5. Visual alphabet (all groups + FeynKit preset + single-group bar) and legend.key with width: auto.
#alphabet.vocabulary(linnest, groups: ("propagators", "vertices", "cuts", "uv"))
#alphabet.vocabulary(linnest, colors: alphabet.palettes.feynkit, groups: ("propagators", "uv"))
#alphabet.vocabulary(linnest, groups: ("propagators",), particles: (("d", [quark]), ("a", [photon])))
#legend.key(
  title: [Auto width check],
  (
    (title: [Left], items: ((legend.under-crossing-swatch(), [crossing]),)),
    (title: [Right], width: auto, items: ((legend.under-crossing-swatch(color: red), [auto]),)),
  ),
)
"##;
    render(&base, &renderer, "overlays-legend-behavior.typ", source);
}

#[test]
fn public_unified_layout_hyperparameters_behave() {
    let (base, renderer) = staged(&[]);
    let source = r##"
#import "crates/linnest/typst/src/lib.typ": graph, layout, layouts

#let g = graph.build({
  graph.node(<a>)
  graph.node(<b>)
  graph.edge(<in0>, graph.sink(<a>))
  graph.edge(<in1>, graph.sink(<a>))
  graph.edge(<mid>, graph.source(<a>), graph.sink(<b>))
  graph.edge(<out0>, graph.source(<b>))
  graph.edge(<out1>, graph.source(<b>))
})

#let ext-len(solved) = {
  let nodes = graph.nodes(solved)
  let edges = graph.edges(solved)
  let lens = ()
  for e in edges {
    if e.source == none and e.sink != none {
      let n = nodes.at(e.sink.node)
      lens.push(calc.sqrt(calc.pow(e.pos.x - n.pos.x, 2) + calc.pow(e.pos.y - n.pos.y, 2)))
    } else if e.sink == none and e.source != none {
      let n = nodes.at(e.source.node)
      lens.push(calc.sqrt(calc.pow(e.pos.x - n.pos.x, 2) + calc.pow(e.pos.y - n.pos.y, 2)))
    }
  }
  lens.sum() / lens.len()
}

// 1. Unified `algorithm` + `external-length` lengthens external half-edges across impred and force.
#let imp-base = layout(g, algorithm: "impred", iterations: 200)
#let imp-long = layout(g, algorithm: "impred", iterations: 200, external-length: 2.0)
#assert(ext-len(imp-long) > ext-len(imp-base) * 1.35)

#let force-base = layout(g, algorithm: "force", iterations: 40, pull: 1.0)
#let force-long = layout(g, algorithm: "force", iterations: 40, pull: 1.0, external-length: 2.0)
#assert(ext-len(force-long) > ext-len(force-base) * 1.35)

// 2. Semantic `layouts.options` groups (including `routing`) forward cleanly into ImPrEd.
#let opts = layouts.options(
  solver: (algorithm: "impred", steps: 120),
  spring: (length: 2.8, strength: 2.2),
  repulsion: (strength: 2.4, edge-node: 3.5),
  constraints: (external-pull: 0.6, external-length: 1.5),
  routing: (parallel-balance: 1.0, level: true),
  labels: (room: false),
)
#let grouped = layout(g, ..opts)
#assert(graph.nodes(grouped).len() == 2)
"##;
    render(&base, &renderer, "unified-layout-behavior.typ", source);
}

/// Huge tree spacings lay a branching tree out to finite positions, and a
/// negative setting, which Typst's `str` writes with the minus sign U+2212,
/// keeps every other setting instead of resetting them to the default Force
/// layout.
#[test]
fn public_layout_reads_huge_and_negative_settings() {
    let (base, renderer) = staged(&[]);
    let source = r##"
#import "crates/linnest/typst/src/lib.typ": graph, layout

#let finite(solved) = {
  let points = graph.nodes(solved).map(n => n.pos)
  points += graph.edges(solved).map(e => e.pos).filter(p => p != none)
  points.all(p => (p.x, p.y).all(v => not float(v).is-nan() and not float(v).is-infinite()))
}

#let branching = graph.parse("digraph { a -> b -> c; a -> d; }").first()
#for algorithm in ("force", "basin-hopping", "stochastic-fire") {
  for spacing in ((tree-dy: 1e200), (tree-dx: 1e200), (tree-dx: 1e200, tree-dy: 1e200)) {
    let solved = layout(branching, algorithm: algorithm, length-scale: 0.35, steps: 4, epochs: 2, ..spacing)
    assert(finite(solved), message: algorithm + " " + repr(spacing) + " lays out non-finite positions")
  }
}

#let tree = graph.parse("digraph { a -> b -> c -> d -> e; a -> f; a -> g; a -> h; }").first()
#let positions(solved) = graph.nodes(solved).map(n => (n.pos.x, n.pos.y))
#let rank-step(dy) = {
  let nodes = graph.nodes(layout(tree, algorithm: "stochastic-fire", tree-dy: dy, steps: 0, epochs: 0))
  nodes.at(1).pos.y - nodes.at(0).pos.y
}
#assert(rank-step(-1.5) * rank-step(1.5) < 0, message: "a negative tree-dy must flip the ranks")
#let short(algorithm) = positions(layout(
  tree,
  algorithm: algorithm,
  length-scale: 0.35,
  tree-dy: -1.5,
  steps: 4,
  epochs: 2,
))
#assert(short("stochastic-fire") != short("force"), message: "a negative tree-dy must keep the algorithm")
"##;
    render(
        &base,
        &renderer,
        "huge-negative-settings-behavior.typ",
        source,
    );

    let fixture = base
        .path()
        .join(TEMPLATES)
        .join("negative-overflow-behavior.typ");
    fs::write(
        &fixture,
        r##"
#import "crates/linnest/typst/src/lib.typ": graph, layout
#let g = graph.parse("digraph { a -> b -> c -> d -> e; a -> f; a -> g; a -> h; }").first()
#let result = layout(g, algorithm: "stochastic-fire", length-scale: 0.35, tree-dy: -6e307, steps: 4, epochs: 2)
"##,
    )
    .unwrap();
    let error = renderer
        .compile_template(&fixture, fixture.with_extension("svg"), &[])
        .expect_err("a negative tree spread beyond f64 must be refused");
    assert!(
        error.to_string().contains("spread the start"),
        "expected the overflowing-spread diagnostic, got {error}"
    );
}
