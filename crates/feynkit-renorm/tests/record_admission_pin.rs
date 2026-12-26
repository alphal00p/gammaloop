//! The bytes of `feynkit_renorm::record_admission`, the one admission function, are pinned: a runner freezes their
//! digest into its run, and only a gate with the same bytes takes the run.

use sha2::{Digest, Sha256};

#[test]
fn record_admission_is_the_pinned_file() {
    let text = include_str!("../src/record_admission.rs");
    let sha: String = Sha256::digest(text.as_bytes()).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(sha, "a666514591d4c10de83ac4d09cf7c50aa579e5d807c00bb1314bbd71a2ebd1a4");
}
