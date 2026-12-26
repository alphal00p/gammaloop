//! Check (c) of the join: the two campaigns write a class in the same basis, by content.
//!
//! A line of `class_bases.jsonl` also names its model file (three digests) and counts the graphs of its run. Both are
//! different by construction and say nothing about the basis; they are left out by name. Every other key is compared,
//! so a key a later format adds is compared too.

use serde_json::Value;

use crate::networks::formats::{Basis, CLASS_LINE_PRIMES_KEY, ClassBasisLine};

/// The refusal of a class whose bases differ or cannot be compared.
pub const JOIN_CLASS_BASIS_DIFFERS: &str = "JoinClassBasisDiffers";

/// The keys of a line that belong to its model file or its run: digests, counts, and the primes the basis was sampled
/// at (a different sample of primes gives the same exact basis).
const OF_THE_RUN: [&str; 5] =
    ["model_fingerprint", "model_file_sha256", "index_model_sha256", "counts", CLASS_LINE_PRIMES_KEY];

/// Check (c) of one class: the content digest of the common basis.
///
/// # Errors
///
/// [`JOIN_CLASS_BASIS_DIFFERS`], naming the key that differs; a line the strict reader refuses; a class without a basis
/// (nothing could be added in it).
pub fn compare_class_basis(class: &str, a: &Value, b: &Value) -> Result<String, String> {
    let refuse = |t: String| format!("{JOIN_CLASS_BASIS_DIFFERS}: the class {class}: {t} (refused)");
    let read = |v: &Value, side: &str| {
        let line = ClassBasisLine::read(v).map_err(|e| refuse(format!("the line of {side}: {e}")))?;
        if line.class != class {
            return Err(refuse(format!("the line of {side} is of the class {}", line.class)));
        }
        line.basis.as_ref().map(Basis::content_sha256).ok_or_else(|| refuse(format!("{side} has no basis")))
    };
    let (x, y) = (read(a, "campaign A")?, read(b, "the final model")?);
    // both are objects: the strict reader took them
    let keys = |v: &Value| v.as_object().map(|o| o.keys().cloned().collect::<Vec<_>>()).unwrap_or_default();
    for k in keys(a).into_iter().chain(keys(b)).filter(|k| !OF_THE_RUN.contains(&k.as_str())) {
        if a.get(&k) != b.get(&k) {
            return Err(refuse(format!("{k} differs")));
        }
    }
    if x != y {
        return Err(refuse(format!("the basis contents {x} and {y} differ")));
    }
    Ok(x)
}
