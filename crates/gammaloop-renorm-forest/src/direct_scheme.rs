//! THE one declaration rule of a direct run.
//!
//! A run is DIRECT exactly when [`direct_scheme_of`] says so: the settings file the run hands to the engine (the
//! configured `settings` input, which the runner passes to `set global file`) has the extension `toml`, compared as
//! the engine compares it (case-insensitive); its bytes have the SEALED sha256; and the ENGINE'S OWN settings type
//! ([`UvLorentzScheme`], with its `deny_unknown_fields`) reads the table `global.generation.uv.lorentz_scheme` of
//! those bytes as the direct method. Every other case is not direct and keeps the base behaviour: no settings input,
//! an unreadable file, another extension (a `settings.json` included: the launch path writes `inputs/settings.toml`
//! only), a digest mismatch, bytes that are not TOML, no declared scheme, `conventional`, `bmhv`, or a table the
//! engine's type refuses. No second decoder of the declaration exists: a build whose engine type does not know
//! `bmhv_direct` selects nothing direct.
//!
//! Callers: the end gate (`groups_gate::gate_run`, with the `--frozen` seal), the component route's guard
//! ([`crate::groups::refuse_direct_on_component_route`], with the run's frozen identity) and, from the direct runner
//! path on, the multiplet route.

use std::path::Path;

use feynkit_renorm::direct_admission::DirectOptionLabel;
use gammaloop_renorm::fsutil::sha256_hex;
use gammalooprs::uv::lorentz::{BmhvDirectSettings, UvLorentzScheme};

/// The one settings extension a direct run is read from (`inputs/settings.toml` of the launch path).
pub const DIRECT_SETTINGS_EXTENSION: &str = "toml";

/// A verified direct declaration: the option the engine's type read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DirectDeclared {
    pub option: DirectOptionLabel,
}

/// The one rule (module documentation) on the bytes `bytes` of the settings file `settings`, against the sealed
/// sha256 `sealed_sha256`. `None`: not direct (the base path).
pub fn direct_scheme_of(settings: &Path, bytes: &[u8], sealed_sha256: &str) -> Option<DirectDeclared> {
    let direct = direct_settings_of(settings, bytes, sealed_sha256)?;
    Some(DirectDeclared { option: DirectOptionLabel::from_label(direct.direct_option.label())? })
}

/// The engine's own direct settings of the bytes `bytes` of `settings`, by THE one rule (module documentation):
/// `None` exactly when [`direct_scheme_of`] says not direct.
fn direct_settings_of(settings: &Path, bytes: &[u8], sealed_sha256: &str) -> Option<BmhvDirectSettings> {
    let extension = settings.extension().and_then(|s| s.to_str()).unwrap_or("").to_ascii_lowercase();
    if extension != DIRECT_SETTINGS_EXTENSION || sealed_sha256.is_empty() || sha256_hex(bytes) != sealed_sha256 {
        return None;
    }
    let document: toml::Value = toml::from_str(std::str::from_utf8(bytes).ok()?).ok()?;
    let table = document.get("global")?.get("generation")?.get("uv")?.get("lorentz_scheme")?.clone();
    let scheme: UvLorentzScheme = table.try_into().ok()?;
    match scheme {
        UvLorentzScheme::BmhvDirect(direct) => Some(direct),
        _ => None,
    }
}

/// The verified direct settings' `publication_manifest_sha256` (the gate's evidence fill, the step 4c: read, never
/// assumed): `Some(None)` when the verified direct settings state none, `None` when the file is not direct by
/// [`direct_scheme_of`] (or cannot be read).
pub fn direct_publication_manifest_of_file(settings: &Path, sealed_sha256: &str) -> Option<Option<String>> {
    let bytes = std::fs::read(settings).ok()?;
    let direct = direct_settings_of(settings, &bytes, sealed_sha256)?;
    Some(direct.publication_manifest_sha256.map(|s| s.as_str().to_owned()))
}

/// The verified direct declaration of the run directory `run`: its configured `settings` input against the
/// `settings_sha256` of the SEALED identity file `sealed` (the gate's own `--frozen`). `None`: not direct, or the
/// run, its settings or the seal cannot be read.
pub fn direct_scheme_of_run(run: &Path, sealed: &Path) -> Option<DirectDeclared> {
    let cfg = gammaloop_renorm::config::RunConfig::load(run).ok()?;
    let settings = cfg.resolved_inputs(run).get("settings")?.clone();
    let seal: serde_json::Value = serde_json::from_slice(&std::fs::read(sealed).ok()?).ok()?;
    direct_scheme_of_file(&settings, seal["settings_sha256"].as_str()?)
}

/// [`direct_scheme_of`] on the file at `settings`; an unreadable file is not direct.
pub fn direct_scheme_of_file(settings: &Path, sealed_sha256: &str) -> Option<DirectDeclared> {
    let bytes = std::fs::read(settings).ok()?;
    direct_scheme_of(settings, &bytes, sealed_sha256)
}

#[cfg(test)]
mod tests {
    use super::*;

    const DIRECT_A: &str = "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\ndirect_option = \"A\"\n";

    fn of(name: &str, text: &str, sealed: Option<&str>) -> Option<DirectDeclared> {
        let sha = sealed.map(str::to_owned).unwrap_or_else(|| sha256_hex(text.as_bytes()));
        direct_scheme_of(Path::new(name), text.as_bytes(), &sha)
    }

    /// The one rule: verified TOML bytes that the engine's type reads as direct are direct, with their option; the
    /// extension is compared without case (as the engine compares it); every other case is not direct.
    #[test]
    fn only_verified_toml_settings_that_the_engine_reads_as_direct_are_direct() {
        let a = Some(DirectDeclared { option: DirectOptionLabel::A });
        let c = Some(DirectDeclared { option: DirectOptionLabel::C });
        assert_eq!(of("inputs/settings.toml", DIRECT_A, None), a);
        assert_eq!(of("settings.TOML", DIRECT_A, None), a);
        assert_eq!(of("settings.toml", &DIRECT_A.replace("\"A\"", "\"C\""), None), c);
        // an inline table, and the bmhv sub-table the engine's type admits
        let inline = "[global.generation.uv]\nlorentz_scheme = { scheme = \"bmhv_direct\", direct_option = \"A\" }\n";
        assert_eq!(of("settings.toml", inline, None), a);
        assert_eq!(of("settings.toml", &format!("{DIRECT_A}[global.generation.uv.lorentz_scheme.bmhv]\nmax_split_gammas = 1000\n"), None), a);
        let json = serde_json::to_string(&toml::from_str::<toml::Value>(DIRECT_A).unwrap()).unwrap();
        let not_direct: [(&str, String, Option<&str>, &str); 12] = [
            ("settings.toml", DIRECT_A.into(), Some(&"0".repeat(64)), "a digest mismatch"),
            ("settings.toml", DIRECT_A.into(), Some(""), "no sealed digest"),
            ("settings.json", json, None, "the JSON form (format choice (b): only the launch path's toml)"),
            ("settings", DIRECT_A.into(), None, "no extension"),
            ("settings.toml", "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv\"\n".into(), None, "tagged"),
            ("settings.toml", "[global.generation.uv.lorentz_scheme]\nscheme = \"conventional\"\n".into(), None, "conventional"),
            ("settings.toml", "[global.generation.uv]\ngenerate_integrated = true\n".into(), None, "no scheme"),
            ("settings.toml", format!("{DIRECT_A}bmhv = 7\n"), None, "a malformed table (bmhv not a table)"),
            ("settings.toml", format!("{DIRECT_A}extra = 1\n"), None, "an unknown field (deny_unknown_fields)"),
            ("settings.toml", "[global.generation.uv.lorentz_scheme]\nscheme = \"bmhv_direct\"\n".into(), None, "no option"),
            ("settings.toml", DIRECT_A.replace("\"A\"", "\"B\""), None, "an option that is not A or C"),
            ("settings.toml", "this is = not = toml\n".into(), None, "not TOML"),
        ];
        for (name, text, sealed, why) in not_direct {
            assert_eq!(of(name, &text, sealed), None, "{why}");
        }
        // bytes that are not UTF-8, and a file that is not there
        let bad = [0xff_u8, 0xfe];
        assert_eq!(direct_scheme_of(Path::new("s.toml"), &bad, &sha256_hex(&bad)), None);
        assert_eq!(direct_scheme_of_file(Path::new("/nonexistent/settings.toml"), &sha256_hex(DIRECT_A.as_bytes())), None);
    }
}
