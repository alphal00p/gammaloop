//! Cross-path statistical assertions, not a replacement for exact transport tests.
//!
//! Schemas, layouts, entry/sample counts, raw sums and recorded raw second moments
//! remain exact. Scalar centered populations are first padded with their implicit
//! zero draws; cross rows retain their exact jointly occupied subset counts.
//! Centered values are compared at 64 machine epsilons relative to numerical scale.
//! Centered means use the centered population spread as an additional absolute
//! scale near zero; there is no fixed absolute tolerance that could hide small
//! contributions. Rebin comparisons may additionally allow this relative bound
//! on reconstructed raw squares. Exact serialization and failure-atomicity tests
//! must continue using `assert_eq!` instead.

use feynkit_observables::CenteredMoment;
use serde::Serialize;
use serde_json::Value;

#[derive(Clone, Copy)]
pub enum RawSecondMoments {
    Exact,
    Reconstructed,
}

pub fn assert_statistics_close<Payload: Serialize>(
    left: &Payload,
    right: &Payload,
    samples: Option<usize>,
    raw_seconds: RawSecondMoments,
) {
    compare_values(
        &serde_json::to_value(left).unwrap(),
        &serde_json::to_value(right).unwrap(),
        samples,
        raw_seconds,
        "snapshot",
    );
}

fn compare_values(
    left: &Value,
    right: &Value,
    samples: Option<usize>,
    raw_seconds: RawSecondMoments,
    path: &str,
) {
    match (left, right) {
        (Value::Object(left), Value::Object(right)) => {
            assert_eq!(
                left.keys().collect::<Vec<_>>(),
                right.keys().collect::<Vec<_>>(),
                "{path}: schema differs"
            );
            let samples = match left.get("sample_count") {
                Some(count) => {
                    assert_eq!(
                        count, &right["sample_count"],
                        "{path}: sample counts differ"
                    );
                    Some(usize::try_from(count.as_u64().unwrap()).unwrap())
                }
                None => samples,
            };
            for (key, value) in left {
                let child_path = format!("{path}.{key}");
                if key == "centered"
                    && let Some(samples) = samples
                {
                    compare_centered(value, &right[key], samples, &child_path);
                } else if key == "sum_weights_squared"
                    && matches!(raw_seconds, RawSecondMoments::Reconstructed)
                {
                    assert_close(
                        value.as_f64().unwrap(),
                        right[key].as_f64().unwrap(),
                        0.0,
                        &child_path,
                    );
                } else {
                    compare_values(value, &right[key], samples, raw_seconds, &child_path);
                }
            }
        }
        (Value::Array(left), Value::Array(right)) => {
            assert_eq!(left.len(), right.len(), "{path}: lengths differ");
            for (index, (left, right)) in left.iter().zip(right).enumerate() {
                compare_values(
                    left,
                    right,
                    samples,
                    raw_seconds,
                    &format!("{path}[{index}]"),
                );
            }
        }
        _ => assert_eq!(left, right, "{path}: exact data differs"),
    }
}

fn compare_centered(left: &Value, right: &Value, samples: usize, path: &str) {
    let left: CenteredMoment = serde_json::from_value(left.clone()).unwrap();
    let right: CenteredMoment = serde_json::from_value(right.clone()).unwrap();
    let (left, right, samples) = if path.contains(".correlations.rows[") {
        assert_eq!(
            left.count(),
            right.count(),
            "{path}: joint subset counts differ"
        );
        left.validate().unwrap();
        right.validate().unwrap();
        (left, right, left.count())
    } else {
        let left = left.padded(samples).unwrap();
        let right = right.padded(samples).unwrap();
        assert_eq!(left.count(), samples, "{path}: left sample count differs");
        assert_eq!(right.count(), samples, "{path}: right sample count differs");
        (left, right, samples)
    };
    let spread =
        left.co_moment().abs().max(right.co_moment().abs()).sqrt() / (samples.max(1) as f64).sqrt();
    assert_close(
        left.mean_left(),
        right.mean_left(),
        spread,
        &format!("{path}.mean_left"),
    );
    assert_close(
        left.mean_right(),
        right.mean_right(),
        spread,
        &format!("{path}.mean_right"),
    );
    assert_close(
        left.co_moment(),
        right.co_moment(),
        0.0,
        &format!("{path}.co_moment"),
    );
    if samples > 1 {
        assert_close(
            left.covariance(samples).unwrap(),
            right.covariance(samples).unwrap(),
            0.0,
            &format!("{path}.estimate_covariance"),
        );
    }
}

fn assert_close(left: f64, right: f64, absolute_scale: f64, path: &str) {
    assert!(
        left.is_finite() && right.is_finite(),
        "{path}: nonfinite comparison"
    );
    let scale = left.abs().max(right.abs()).max(absolute_scale);
    let tolerance = 64.0 * f64::EPSILON * scale;
    assert!(
        (left - right).abs() <= tolerance,
        "{path}: {left} != {right}; tolerance {tolerance}"
    );
}
