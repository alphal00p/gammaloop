//! The BMHV settings for graphs with an index of a line or of an external leg
//! in dimension 4 (`mink(4, hedge(n))`), for the integration tests (shared with
//! `#[path = "helpers/barred_lines.rs"] mod barred_lines;`).

use gammalooprs::uv::UVgenerationSettings;

/// `settings` (a BMHV scheme, tagged or direct) with barred lines admitted.
pub fn with_barred_lines(mut settings: UVgenerationSettings) -> UVgenerationSettings {
    settings
        .lorentz_scheme
        .bmhv_settings_mut()
        .expect("a BMHV scheme")
        .barred_line_indices = true;
    settings
}
