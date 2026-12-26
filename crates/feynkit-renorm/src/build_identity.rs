//! THE BUILD IDENTITY of a tool of the multiplet line.
//!
//! A header that states the commit of the tool that wrote it states the BUILD's commit: the build-time
//! environment variable `GAMMALOOP_ID` (the full commit id, set by the build script that names the binary, never in
//! a tracked file; the engine's `gammaloop_id()` reads the same variable), else `unidentified`. A commit handed in
//! by the caller (`--tool-commit`) is only CHECKED against it ([`checked_tool_commit`]): a header never states a
//! commit the caller merely claims.

/// The build-time environment variable that names the build.
pub const BUILD_ID_VARIABLE: &str = "GAMMALOOP_ID";

/// What a build without [`BUILD_ID_VARIABLE`] states.
pub const UNIDENTIFIED: &str = "unidentified";

/// The refusal name of a caller's commit that is not the build's.
pub const TOOL_COMMIT_NOT_THE_BUILD: &str = "ToolCommitNotTheBuild";

/// The commit this binary was built from (`GAMMALOOP_ID` at build time), else [`UNIDENTIFIED`].
///
/// ```
/// let id = feynkit_renorm::build_identity::build_commit();
/// assert!(!id.is_empty());
/// ```
pub fn build_commit() -> &'static str {
    option_env!("GAMMALOOP_ID").unwrap_or(UNIDENTIFIED)
}

/// The commit a header states, given the caller's `--tool-commit`: always the build's ([`build_commit`]); the
/// caller's must be the build's identity itself, or a prefix of at least 7 characters of an identified build's
/// commit. A build without the variable states [`UNIDENTIFIED`] and accepts only that word: no caller can give it
/// an identity.
///
/// # Errors
///
/// [`TOOL_COMMIT_NOT_THE_BUILD`], naming both, when the caller's commit is not the build's.
///
/// ```
/// use feynkit_renorm::build_identity::{build_commit, checked_tool_commit_of};
///
/// let full = "0123456789abcdef0123456789abcdef01234567";
/// assert_eq!(checked_tool_commit_of(full, full).unwrap(), full);
/// assert_eq!(checked_tool_commit_of("0123456789", full).unwrap(), full);
/// assert!(checked_tool_commit_of("012345", full).is_err());
/// assert!(checked_tool_commit_of("fedcba9876", full).unwrap_err().contains("ToolCommitNotTheBuild"));
/// assert_eq!(checked_tool_commit_of("unidentified", "unidentified").unwrap(), "unidentified");
/// assert!(checked_tool_commit_of(full, "unidentified").is_err());
/// assert!(checked_tool_commit_of("unid", "unidentified").is_err());
/// assert_eq!(checked_tool_commit_of(build_commit(), build_commit()).unwrap(), build_commit());
/// ```
pub fn checked_tool_commit_of<'b>(given: &str, build: &'b str) -> Result<&'b str, String> {
    let is_commit = build != UNIDENTIFIED && build.len() >= 7 && build.chars().all(|c| c.is_ascii_hexdigit());
    if given == build || (is_commit && given.len() >= 7 && build.starts_with(given)) {
        Ok(build)
    } else {
        Err(format!(
            "REFUSED [{TOOL_COMMIT_NOT_THE_BUILD}] the caller's commit {given:?} is not this binary's build \
             identity {build:?} ({BUILD_ID_VARIABLE} at build time): a header states the build's commit"
        ))
    }
}

/// [`checked_tool_commit_of`] against this binary's [`build_commit`].
///
/// # Errors
///
/// [`TOOL_COMMIT_NOT_THE_BUILD`] (see [`checked_tool_commit_of`]).
pub fn checked_tool_commit(given: &str) -> Result<&'static str, String> {
    checked_tool_commit_of(given, build_commit())
}

/// The sha256 of the program that runs.
///
/// # Errors
///
/// Its file cannot be found or read.
pub fn program_sha256() -> Result<String, String> {
    let program = std::env::current_exe().and_then(std::fs::read);
    program.map(|bytes| crate::group_graphs::sha256_hex(&bytes)).map_err(|e| format!("the program's own file: {e}"))
}

/// Whether `id` is an identified build's FULL commit id (40 lower-case hexadecimal characters), what
/// [`build_commit`] states for a build made with the variable set to the full id.
///
/// ```
/// use feynkit_renorm::build_identity::is_full_commit;
///
/// assert!(is_full_commit("0123456789abcdef0123456789abcdef01234567"));
/// assert!(!is_full_commit("0123456789"));
/// assert!(!is_full_commit("unidentified"));
/// ```
pub fn is_full_commit(id: &str) -> bool {
    id.len() == 40 && id.chars().all(|c| matches!(c, '0'..='9' | 'a'..='f'))
}
