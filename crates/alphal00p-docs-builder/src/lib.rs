//! Build and validate the six independently rendered product manuals.

#[cfg(feature = "watch")]
mod server;
mod svg_ids;
mod typst_render;
#[cfg(feature = "watch")]
mod watch;

#[cfg(test)]
mod provenance_tests;

#[cfg(feature = "watch")]
pub use watch::WatchRequest;

use std::fs::File;
use std::io::{Error as IoError, ErrorKind};
use std::process::ExitStatus;
use std::thread;
use std::time::Duration;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    env, fs,
    io::Write,
    ops::Range,
    path::{Component, Path, PathBuf},
    process::{Command, Stdio},
    sync::{Arc, OnceLock},
};

use alphal00p_docs_schema::{
    ApiLanguage, DocCatalog, DocFormat, DocItem, DocMember, DocMemberKind, DocScope,
    SCHEMA_VERSION,
    generated::{
        CliAliasKind, CliArgument, CliArgumentAction, CliCommand, GENERATED_REFERENCE_SCHEMA,
        GammaLoopReference, SettingReference, VakintReference,
    },
};
use chrono::{NaiveDate, Utc};
use clap::ValueEnum;
use eyre::{Context, ContextCompat, Result, bail, ensure};
use percent_encoding::{NON_ALPHANUMERIC, utf8_percent_encode};
use regex::Regex;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use tempfile::{Builder as TempDirBuilder, TempDir, TempPath};
use typst_render::{CliTypstRenderer, TypstRenderJob, TypstRenderer};
use walkdir::WalkDir;

const PRODUCT_IDS: [&str; 6] = [
    "gammaloop",
    "linnet",
    "spenso",
    "idenso",
    "vakint",
    "feynkit",
];
const PORTAL_SCHEMA_VERSION: u32 = 3;
const TALKS_SCHEMA_VERSION: u32 = 1;
const DEVELOPER_SCHEMA_VERSION: u32 = 3;
const LEGACY_PROSE_SCHEMA_VERSION: u32 = 1;
const PUBLICATION_SCHEMA_VERSION: u32 = 1;
const PUBLISHED_DOCS_ROOT: &str = "https://alphal00p.github.io/gammaloop";
const STRICT_RUSTDOC_FLAGS: &str = "-D rustdoc::broken_intra_doc_links \
    -D rustdoc::invalid_html_tags -D rustdoc::bare_urls";
/// HTML elements that have no content or end tag.
const VOID_HTML_ELEMENTS: [&str; 14] = [
    "area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "param", "source",
    "track", "wbr",
];
/// HTML elements whose content is never searched for outline headings.
const OPAQUE_HTML_ELEMENTS: [&str; 5] = ["code", "pre", "script", "style", "textarea"];

fn portal_graph_assets(graphs: &[String]) -> impl Iterator<Item = String> + '_ {
    graphs.iter().flat_map(|graph| {
        ["light", "dark"]
            .into_iter()
            .map(move |theme| format!("portal-graph-{graph}-{theme}.svg"))
    })
}

/// Cutkosky cuts of the double triangle rendered by Linnest for the portal.
const DOUBLE_TRIANGLE_CUTS: [&str; 4] = ["0", "1", "2", "3"];

fn about_assets() -> impl Iterator<Item = String> {
    let cut_frames = DOUBLE_TRIANGLE_CUTS.map(|cut| format!("double-triangle-cut-{cut}"));
    ["double-triangle", "local-unitarity-equation"]
        .map(str::to_owned)
        .into_iter()
        .chain(cut_frames)
        .flat_map(|asset| {
            ["light", "dark"]
                .into_iter()
                .map(move |theme| format!("about-{asset}-{theme}.svg"))
        })
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum BuildChannel {
    Latest,
    Snapshot,
}

#[derive(Clone, Debug)]
pub struct BuildRequest {
    pub product: String,
    pub channel: BuildChannel,
    pub output: PathBuf,
    pub snapshot_tag: Option<String>,
    pub include_rustdoc: bool,
    pub include_typst: bool,
    /// Persistent Cargo target used only by a long-running watch session.
    pub rustdoc_target_root: Option<PathBuf>,
    /// Watch-only policy for per-product Rustdoc sidecars.
    pub rustdoc_cache: RustdocCacheMode,
    /// Directory receiving one NUL-delimited Typst dependency file per entrypoint.
    pub dependency_output: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum RustdocCacheMode {
    /// Build directly into the requested site without maintaining a sidecar.
    Disabled,
    /// Regenerate Rustdoc and atomically refresh the per-product sidecar.
    Refresh,
    /// Reuse a complete sidecar, regenerating it when none is available.
    Reuse,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum ComponentCatalogCache<'a> {
    /// Generate catalogs into a build-scoped temporary directory.
    Temporary,
    /// Regenerate every catalog and atomically replace the watch-session cache.
    #[cfg_attr(not(feature = "watch"), allow(dead_code))]
    Refresh(&'a Path),
    /// Validate and publish catalogs from the existing watch-session cache.
    #[cfg_attr(not(feature = "watch"), allow(dead_code))]
    Reuse(&'a Path),
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum ReferencePageCache<'a> {
    /// Generate reference pages only for this build.
    Temporary,
    /// Regenerate and atomically replace the watch-session reference pages.
    #[cfg_attr(not(feature = "watch"), allow(dead_code))]
    Refresh(&'a Path),
    /// Reuse fully decorated reference pages from the watch session.
    #[cfg_attr(not(feature = "watch"), allow(dead_code))]
    Reuse(&'a Path),
}

enum CatalogExporter<'a> {
    Prebuilt(&'a Path),
    Private(TempPath),
}

impl AsRef<Path> for CatalogExporter<'_> {
    fn as_ref(&self) -> &Path {
        match self {
            Self::Prebuilt(path) => path,
            Self::Private(path) => path.as_ref(),
        }
    }
}

#[derive(Clone, Copy)]
enum ComponentCatalogSource<'a> {
    Generate { root: &'a Path, exporter: &'a Path },
    Reuse(&'a Path),
}

struct ProductBuildOptions<'a> {
    channel: BuildChannel,
    tag: Option<&'a str>,
    output: &'a Path,
    scope: BuildScope,
    include_typst: bool,
    include_rustdoc: bool,
    rustdoc_target_root: Option<&'a Path>,
    rustdoc_cache: RustdocCacheMode,
    dependency_output: Option<&'a Path>,
    component_catalogs: &'a Path,
    reference_pages: ReferencePageCache<'a>,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum BuildScope {
    FullSite,
    ProductPreview,
}

type LinkedPageIndex = HashMap<PathBuf, (HashSet<String>, Option<String>)>;
type LocalPathIndex = HashMap<PathBuf, Option<fs::FileType>>;
type LinkRewriteIndex = HashMap<PathBuf, Vec<LinkRewrite>>;
type LinkValidationState<'a> = (
    &'a mut LinkedPageIndex,
    &'a mut LinkRewriteIndex,
    &'a mut LocalPathIndex,
    Option<&'a str>,
);

#[derive(Clone, Debug)]
struct LinkAttribute {
    attribute_range: Range<usize>,
    target_range: Range<usize>,
    attribute: String,
}

#[derive(Clone, Debug)]
struct LinkRewrite {
    range: Range<usize>,
    expected: String,
    replacement: String,
    target_before: String,
    target_after: Option<String>,
}

#[derive(Clone, Debug)]
struct LinkReference<'a> {
    source: &'a Path,
    href: &'a str,
    attribute: Option<LinkAttribute>,
    rustdoc: bool,
}

struct LinkValidationPatterns {
    script_body: Regex,
    html_comment: Regex,
    tag: Regex,
    href: Regex,
    id: Regex,
    name: Regex,
    named_anchor: Regex,
    redirect: Regex,
}

impl LinkValidationPatterns {
    fn new() -> Result<Self> {
        Ok(Self {
            script_body: Regex::new(r"(?is)(<script\b[^>]*>).*?(</script\s*>)")?,
            html_comment: Regex::new(r"(?is)<!--.*?-->")?,
            tag: Regex::new(r"(?is)<[a-z][a-z0-9-]*\b[^>]*>")?,
            href: Regex::new(
                r#"(?i)(?:^|\s)(?:href|src)\s*=\s*(?:"([^"]+)"|'([^']+)'|([^\s"'=<>`]+))"#,
            )?,
            id: Regex::new(r#"(?i)(?:^|\s)id\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+))"#)?,
            name: Regex::new(r#"(?i)(?:^|\s)name\s*=\s*(?:"([^"]*)"|'([^']*)'|([^\s"'=<>`]+))"#)?,
            named_anchor: Regex::new(r"(?i)^<a\b")?,
            redirect: Regex::new(
                r#"(?i)<meta\b[^>]*\bcontent\s*=\s*["'][^"']*\burl=([^"']+)["'][^>]*>"#,
            )?,
        })
    }

    fn rendered_html(&self, html: &str) -> String {
        let mut rendered = html.as_bytes().to_vec();
        for comment in self.html_comment.find_iter(html) {
            rendered[comment.range()].fill(b' ');
        }
        for script in self.script_body.captures_iter(html) {
            let opening = script.get(1).expect("script opening capture");
            let closing = script.get(2).expect("script closing capture");
            rendered[opening.end()..closing.start()].fill(b' ');
        }
        String::from_utf8(rendered).expect("masking HTML with spaces preserves UTF-8")
    }

    fn page_metadata(&self, html: &str) -> (HashSet<String>, Option<String>) {
        let mut anchors = HashSet::new();
        for element in self.tag.find_iter(html) {
            for capture in self.id.captures_iter(element.as_str()) {
                if let Some(value) = (1..=3).find_map(|index| capture.get(index)) {
                    anchors.insert(value.as_str().to_owned());
                }
            }
            if self.named_anchor.is_match(element.as_str()) {
                for capture in self.name.captures_iter(element.as_str()) {
                    if let Some(value) = (1..=3).find_map(|index| capture.get(index)) {
                        anchors.insert(value.as_str().to_owned());
                    }
                }
            }
        }
        let redirect = self
            .redirect
            .captures(html)
            .and_then(|capture| capture.get(1))
            .map(|value| decode_html_text(value.as_str()));
        (anchors, redirect)
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct ProductRegistry {
    schema: u32,
    product: Vec<ProductConfig>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct ProductConfig {
    id: String,
    title: String,
    tagline: String,
    source: PathBuf,
    citation: CitationConfig,
    #[serde(default)]
    pages: Vec<PageConfig>,
    changelog: Option<PathBuf>,
    #[serde(default)]
    related: Vec<String>,
    #[serde(default)]
    rust_components: Vec<ComponentConfig>,
    #[serde(default)]
    python_components: Vec<ComponentConfig>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct CitationConfig {
    title: String,
    creators: Vec<String>,
    year: u16,
    repository: String,
    doi: Option<String>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalConfig {
    schema: u32,
    title: String,
    summary: String,
    funding: String,
    funding_url: String,
    #[serde(default)]
    graphs: Vec<String>,
    #[serde(default)]
    topic: Vec<PortalTopic>,
    #[serde(default)]
    example: Vec<PortalExample>,
    #[serde(default)]
    pillar: Vec<PortalPillar>,
    #[serde(default)]
    people: Vec<PortalPerson>,
    #[serde(default)]
    affiliation: Vec<PortalAffiliation>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalDestination {
    product: String,
    page: String,
    #[serde(default)]
    label: Option<String>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalTopic {
    id: String,
    title: String,
    summary: String,
    products: Vec<String>,
    guide: PortalDestination,
    examples: PortalDestination,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalExample {
    title: String,
    summary: String,
    target: PortalDestination,
    runtime: NotebookRuntime,
}

#[derive(Clone, Copy, Debug, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum NotebookRuntime {
    Browser,
    Native,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalPillar {
    title: String,
    summary: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalPerson {
    id: String,
    name: String,
    initials: String,
    role: String,
    #[serde(default)]
    url: Option<String>,
    github: String,
    portrait: Option<String>,
    portrait_source: Option<String>,
    inspire_recid: Option<u64>,
    inspire_bai: Option<String>,
    orcid: Option<String>,
    #[serde(default)]
    publications: bool,
    #[serde(default)]
    featured: bool,
    #[serde(default)]
    past: bool,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PortalAffiliation {
    name: String,
    location: String,
    summary: String,
    url: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct TalksConfig {
    schema: u32,
    #[serde(default)]
    talk: Vec<TalkConfig>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct TalkConfig {
    id: String,
    date: String,
    speaker: String,
    title: String,
    event: String,
    location: String,
    event_url: String,
    slides_url: Option<String>,
    recording_url: Option<String>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct DeveloperConfig {
    schema: u32,
    title: String,
    summary: String,
    #[serde(default)]
    owner: Vec<DeveloperOwner>,
    #[serde(default)]
    section: Vec<DeveloperSection>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct DeveloperOwner {
    id: String,
    name: String,
    contact: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct DeveloperSection {
    id: String,
    title: String,
    summary: String,
    #[serde(default)]
    note: Vec<DeveloperNote>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct DeveloperNote {
    id: String,
    title: String,
    summary: String,
    source: PathBuf,
    kind: String,
    status: String,
    lifecycle: String,
    owner: String,
    #[serde(default)]
    reviewed_at: Option<String>,
    #[serde(default)]
    review_ref: Option<String>,
    #[serde(default)]
    products: Vec<String>,
    #[serde(default)]
    topics: Vec<String>,
    #[serde(default)]
    review_triggers: Vec<String>,
    #[serde(default)]
    scope: Vec<DeveloperScope>,
    #[serde(default)]
    implemented_by: Option<String>,
    #[serde(default)]
    superseded_by: Option<String>,
    #[serde(default)]
    evidence_revision: Option<String>,
    #[serde(default)]
    captured_at: Option<String>,
    #[serde(default)]
    evidence_command: Option<String>,
}

impl DeveloperNote {
    /// Whether the kind already names the status, as "Design proposal" names
    /// "Proposal", so that one label states both.
    fn kind_names_status(&self) -> bool {
        self.kind
            .to_lowercase()
            .contains(&self.status.to_lowercase())
    }
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct DeveloperScope {
    path: PathBuf,
    symbol: String,
    anchor: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    end_anchor: Option<String>,
    digest: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct LegacyProseConfig {
    schema: u32,
    source: Vec<PathBuf>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PublicationCache {
    schema: u32,
    source: String,
    updated: String,
    api_url: String,
    authors: Vec<PublicationAuthor>,
    publications: Vec<Publication>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct PublicationAuthor {
    id: String,
    name: String,
    inspire_bai: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct Publication {
    id: u64,
    title: String,
    date: String,
    year: u16,
    authors: Vec<String>,
    people: Vec<String>,
    venue: Option<String>,
    doi: Option<String>,
    arxiv: Option<String>,
    citations: u64,
    types: Vec<String>,
    url: String,
    bibtex_url: String,
}

/// One authored chapter in a product's ordered, durable book tree.
///
/// The Typst file owns prose while the registry owns navigation and URLs. This
/// mirrors the separation used by book-oriented Typst sites without coupling
/// the renderer to a particular theme package.
#[derive(Clone, Debug, Deserialize, Serialize)]
struct PageConfig {
    id: String,
    title: String,
    summary: String,
    source: PathBuf,
    symbol: String,
    route: String,
    #[serde(default)]
    aliases: Vec<String>,
    group: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct ComponentConfig {
    id: String,
    package: String,
    kind: String,
    version_source: PathBuf,
    module: Option<String>,
    #[serde(default)]
    features: Vec<String>,
}

#[derive(Clone, Debug, Serialize)]
struct ComponentVersion<'a> {
    product: &'a str,
    id: &'a str,
    package: &'a str,
    kind: &'a str,
    module: Option<&'a str>,
    version: String,
    features: &'a [String],
}

#[derive(Clone, Debug, Serialize)]
struct SnapshotMetadata<'a> {
    schema: u32,
    product: &'a str,
    title: &'a str,
    channel: BuildChannel,
    snapshot_tag: Option<&'a str>,
    git_commit: String,
    git_timestamp: u64,
    route: String,
    components: Vec<ComponentVersion<'a>>,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct SearchEntry {
    title: String,
    summary: String,
    href: String,
    kind: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    text: String,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
struct SitePage {
    route: String,
    title: String,
    group: String,
}

impl SitePage {
    fn new(route: impl Into<String>, title: impl Into<String>, group: impl Into<String>) -> Self {
        Self {
            route: route.into(),
            title: title.into(),
            group: group.into(),
        }
    }
}

/// A product-specific generated reference beyond its language APIs.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct SupplementalReference {
    route: &'static str,
    title: &'static str,
    summary: &'static str,
}

fn supplemental_reference(product: &str) -> Option<SupplementalReference> {
    match product {
        "gammaloop" => Some(SupplementalReference {
            route: "reference/cli/",
            title: "CLI commands and settings",
            summary: "Command syntax, options, and settings.",
        }),
        "vakint" => Some(SupplementalReference {
            route: "reference/topologies/",
            title: "Topologies and dependencies",
            summary: "Built-in vacuum topologies and the external tools they require.",
        }),
        _ => None,
    }
}

/// Search entries for the generated reference landing pages of `product`
/// that exist under `site` and that no configured page already covers. Each
/// title is the page's own title, so an exact query finds it first.
fn generated_reference_landing_search(
    product: &ProductConfig,
    site: &Path,
    include_rustdoc: bool,
) -> Vec<SearchEntry> {
    let mut landings = vec![
        (
            "reference/",
            "Reference".to_owned(),
            format!(
                "Language APIs and generated references for {}.",
                product.title
            ),
        ),
        (
            "reference/python/",
            "Python API".to_owned(),
            "Python modules with classes, functions, signatures, and type-checker stubs."
                .to_owned(),
        ),
    ];
    if include_rustdoc {
        landings.push((
            "reference/rust/",
            "Rust API".to_owned(),
            "Rustdoc crates for the compiled public Rust surface.".to_owned(),
        ));
    }
    if let Some(supplemental) = supplemental_reference(&product.id) {
        landings.push((
            supplemental.route,
            supplemental.title.to_owned(),
            supplemental.summary.to_owned(),
        ));
    }
    if product.id == "gammaloop" {
        landings.push((
            "reference/cli/settings/",
            "Settings namespaces".to_owned(),
            "GammaLoop settings grouped by namespace.".to_owned(),
        ));
    }
    landings
        .into_iter()
        .filter(|(route, _, _)| {
            !product.pages.iter().any(|page| page.route == *route)
                && site.join(route).join("index.html").is_file()
        })
        .map(|(route, title, summary)| SearchEntry {
            title,
            summary,
            href: route.to_owned(),
            kind: "reference".to_owned(),
            text: String::new(),
        })
        .collect()
}

/// Formats a count with its noun, adding a plural "s" unless the count is one.
fn counted(count: usize, noun: &str) -> String {
    format!("{count} {noun}{}", if count == 1 { "" } else { "s" })
}

fn python_display_module(component: &ComponentConfig) -> &str {
    component
        .module
        .as_deref()
        .filter(|module| !module.contains("._"))
        .unwrap_or(&component.package)
}

fn product_site_pages(product: &ProductConfig) -> Vec<SitePage> {
    let mut groups = BTreeMap::<String, Vec<SitePage>>::new();
    let mut group_order = Vec::new();
    for page in &product.pages {
        if !groups.contains_key(&page.group) {
            group_order.push(page.group.clone());
        }
        groups
            .entry(page.group.clone())
            .or_default()
            .push(SitePage {
                route: page.route.clone(),
                title: page.title.clone(),
                group: page.group.clone(),
            });
    }
    if !groups.contains_key("Reference") {
        group_order.push("Reference".to_owned());
    }
    let reference = groups.entry("Reference".to_owned()).or_default();
    reference.push(SitePage::new("reference/", "Reference", "Reference"));
    reference.push(SitePage::new(
        "reference/python/",
        "Python API",
        "Reference",
    ));
    reference.extend(product.python_components.iter().map(|component| {
        let module = python_display_module(component);
        SitePage::new(
            format!("reference/python/{}/", component.id),
            format!("{module} Python API"),
            "Reference",
        )
    }));
    reference.push(SitePage::new("reference/rust/", "Rust API", "Reference"));
    if let Some(supplemental) = supplemental_reference(&product.id) {
        reference.push(SitePage::new(
            supplemental.route,
            supplemental.title,
            "Reference",
        ));
    }
    group_order
        .into_iter()
        .flat_map(|group| groups.remove(&group).unwrap_or_default())
        .collect()
}

#[derive(Clone, Debug)]
struct HeadingLink {
    level: u8,
    title: String,
    id: String,
}

struct LeadingDeveloperTitle {
    title: String,
    range: std::ops::Range<usize>,
}

#[derive(Clone)]
pub struct SiteBuilder {
    root: PathBuf,
    rendered_svgs: OnceLock<Arc<TempDir>>,
    prebuilt_catalog_exporter: Option<PathBuf>,
    documented_commit: Option<String>,
    documented_timestamp: Option<u64>,
    watching: bool,
    api_root: PathBuf,
    registry: ProductRegistry,
    portal: PortalConfig,
    talks: TalksConfig,
    developers: DeveloperConfig,
    legacy_prose: LegacyProseConfig,
    publications: PublicationCache,
}

fn interface_guide_title(product_title: &str, surface: &str) -> String {
    match surface {
        "cli" => format!("Using {product_title} from the command line"),
        "python" => format!("Using {product_title} from Python"),
        "rust" => format!("Using {product_title} from Rust"),
        "typst" => format!("Using {product_title} from Typst"),
        _ => format!("Using {product_title}"),
    }
}

impl SiteBuilder {
    /// Load documentation from `NEXTEST_WORKSPACE_ROOT`, then
    /// `GAMMALOOP_WORKSPACE_ROOT`, falling back to this crate's build-time workspace.
    /// Set an absolute workspace root when running a relocated binary from any directory.
    ///
    /// # Errors
    /// Returns an error if the selected workspace's documentation configuration cannot be read
    /// or parsed.
    ///
    /// # Examples
    /// ```no_run
    /// use alphal00p_docs_builder::SiteBuilder;
    /// # use eyre::Report;
    ///
    /// let builder = SiteBuilder::discover()?;
    /// # Ok::<(), Report>(())
    /// ```
    pub fn discover() -> Result<Self> {
        let root = match env::var_os("NEXTEST_WORKSPACE_ROOT")
            .or_else(|| env::var_os("GAMMALOOP_WORKSPACE_ROOT"))
        {
            Some(root) => PathBuf::from(root),
            None => Path::new(env!("CARGO_MANIFEST_DIR"))
                .ancestors()
                .nth(2)
                .context("documentation builder is not inside a workspace")?
                .to_path_buf(),
        };
        Self::load(root)
    }

    fn load(root: PathBuf) -> Result<Self> {
        let registry_path = root.join("docs/products/registry.toml");
        let source = fs::read_to_string(&registry_path)
            .wrap_err_with(|| format!("failed to read {}", registry_path.display()))?;
        let registry = toml::from_str(&source)
            .wrap_err_with(|| format!("failed to parse {}", registry_path.display()))?;
        let portal_path = root.join("docs/portal.toml");
        let source = fs::read_to_string(&portal_path)
            .wrap_err_with(|| format!("failed to read {}", portal_path.display()))?;
        let portal = toml::from_str(&source)
            .wrap_err_with(|| format!("failed to parse {}", portal_path.display()))?;
        let talks_path = root.join("docs/talks.toml");
        let source = fs::read_to_string(&talks_path)
            .wrap_err_with(|| format!("failed to read {}", talks_path.display()))?;
        let talks = toml::from_str(&source)
            .wrap_err_with(|| format!("failed to parse {}", talks_path.display()))?;
        let developers_path = root.join("docs/developers.toml");
        let source = fs::read_to_string(&developers_path)
            .wrap_err_with(|| format!("failed to read {}", developers_path.display()))?;
        let developers = toml::from_str(&source)
            .wrap_err_with(|| format!("failed to parse {}", developers_path.display()))?;
        let legacy_prose_path = root.join("docs/legacy-prose.toml");
        let source = fs::read_to_string(&legacy_prose_path)
            .wrap_err_with(|| format!("failed to read {}", legacy_prose_path.display()))?;
        let legacy_prose = toml::from_str(&source)
            .wrap_err_with(|| format!("failed to parse {}", legacy_prose_path.display()))?;
        let publications_path = root.join("docs/data/publications.json");
        let publications = serde_json::from_slice(
            &fs::read(&publications_path)
                .wrap_err_with(|| format!("failed to read {}", publications_path.display()))?,
        )
        .wrap_err_with(|| format!("failed to parse {}", publications_path.display()))?;
        let api_root = env::var_os("ALPHAL00P_DOCS_API_ROOT")
            .map(PathBuf::from)
            .unwrap_or_else(|| root.join("docs/api"));
        Ok(Self {
            root,
            rendered_svgs: OnceLock::new(),
            prebuilt_catalog_exporter: env::var_os("ALPHAL00P_DOCS_CATALOG_EXPORTER")
                .filter(|v| !v.is_empty())
                .map(PathBuf::from),
            documented_commit: None,
            documented_timestamp: None,
            watching: false,
            api_root,
            registry,
            portal,
            talks,
            developers,
            legacy_prose,
            publications,
        })
    }

    pub fn check(&self) -> Result<()> {
        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let catalogs = TempDirBuilder::new()
            .prefix("alphal00p-catalog-check-")
            .tempdir_in(target)?;
        for warning in self.check_with_catalogs(ComponentCatalogSource::Generate {
            root: catalogs.path(),
            exporter: self.catalog_exporter()?.as_ref(),
        })? {
            eprintln!("warning: {warning}");
        }
        Ok(())
    }

    fn check_with_catalogs(&self, catalogs: ComponentCatalogSource<'_>) -> Result<Vec<String>> {
        // Builds enforce validity; watch reports scope drift as a warning.
        // The explicit check command also reports maintenance debt.
        let mut warnings = Vec::new();
        ensure!(
            self.registry.schema == SCHEMA_VERSION,
            "registry schema {} does not match catalog schema {}",
            self.registry.schema,
            SCHEMA_VERSION
        );

        let ids = self
            .registry
            .product
            .iter()
            .map(|product| product.id.as_str())
            .collect::<BTreeSet<_>>();
        ensure!(
            ids == PRODUCT_IDS.into_iter().collect::<BTreeSet<_>>(),
            "registry must contain exactly: {}",
            PRODUCT_IDS.join(", ")
        );
        ensure!(
            self.portal.schema == PORTAL_SCHEMA_VERSION,
            "portal schema {} does not match renderer schema {}",
            self.portal.schema,
            PORTAL_SCHEMA_VERSION
        );
        ensure!(
            self.talks.schema == TALKS_SCHEMA_VERSION,
            "talks schema {} does not match renderer schema {}",
            self.talks.schema,
            TALKS_SCHEMA_VERSION
        );
        ensure!(
            self.developers.schema == DEVELOPER_SCHEMA_VERSION,
            "developer schema {} does not match renderer schema {}",
            self.developers.schema,
            DEVELOPER_SCHEMA_VERSION
        );
        self.check_prose_sources()?;
        ensure!(
            !self.developers.title.trim().is_empty()
                && !self.developers.summary.trim().is_empty()
                && !self.developers.owner.is_empty()
                && !self.developers.section.is_empty(),
            "developer documentation metadata must not be empty"
        );
        let mut developer_owner_ids = BTreeSet::new();
        for owner in &self.developers.owner {
            validate_route_segment(&owner.id)?;
            ensure!(
                developer_owner_ids.insert(&owner.id),
                "duplicate developer owner {}",
                owner.id
            );
            ensure!(
                !owner.name.trim().is_empty() && !owner.contact.trim().is_empty(),
                "developer owner {} is incomplete",
                owner.id
            );
        }
        let mut developer_section_ids = BTreeSet::new();
        let mut developer_note_ids = BTreeSet::new();
        let mut developer_sources = BTreeSet::new();
        let mut developer_supersession = BTreeMap::new();
        let today = Utc::now().date_naive();
        for section in &self.developers.section {
            validate_route_segment(&section.id)?;
            ensure!(
                developer_section_ids.insert(&section.id),
                "duplicate developer section {}",
                section.id
            );
            ensure!(
                !section.title.trim().is_empty()
                    && !section.summary.trim().is_empty()
                    && !section.note.is_empty(),
                "developer section {} is incomplete",
                section.id
            );
            for note in &section.note {
                validate_route_segment(&note.id)?;
                ensure!(
                    developer_note_ids.insert(&note.id),
                    "duplicate developer note {}",
                    note.id
                );
                ensure!(
                    developer_sources.insert(note.source.clone()),
                    "developer source {} is registered more than once",
                    note.source.display()
                );
                ensure!(
                    !note.title.trim().is_empty()
                        && !note.summary.trim().is_empty()
                        && !note.kind.trim().is_empty()
                        && !note.status.trim().is_empty()
                        && !note.lifecycle.trim().is_empty()
                        && !note.owner.trim().is_empty(),
                    "developer note {} is incomplete",
                    note.id
                );
                ensure!(
                    matches!(
                        note.lifecycle.as_str(),
                        "current" | "proposal" | "investigation" | "archived" | "superseded"
                    ),
                    "developer note {} has unsupported lifecycle {}",
                    note.id,
                    note.lifecycle
                );
                ensure!(
                    developer_owner_ids.contains(&note.owner),
                    "developer note {} references unknown owner {}",
                    note.id,
                    note.owner
                );
                if note.owner == "unassigned" {
                    warnings.push(format!(
                        "developer note {} still requires a named owner",
                        note.id
                    ));
                }
                ensure!(
                    !note.products.is_empty()
                        && note
                            .products
                            .iter()
                            .all(|product| ids.contains(product.as_str())),
                    "developer note {} has no valid applicable products",
                    note.id
                );
                ensure!(
                    !note.topics.is_empty()
                        && note.topics.iter().all(|topic| !topic.trim().is_empty()),
                    "developer note {} must declare topics",
                    note.id
                );
                let reviewed_at = note
                    .reviewed_at
                    .as_deref()
                    .map(|date| {
                        NaiveDate::parse_from_str(date, "%Y-%m-%d").wrap_err_with(|| {
                            format!("developer note {} has invalid reviewed_at {date}", note.id)
                        })
                    })
                    .transpose()?;
                ensure!(
                    note.reviewed_at.is_some() == note.review_ref.is_some(),
                    "developer note {} must pair reviewed_at with review_ref",
                    note.id
                );
                if matches!(note.lifecycle.as_str(), "current" | "proposal") {
                    if let Some(reviewed_at) = reviewed_at {
                        let age = today.signed_duration_since(reviewed_at).num_days();
                        if note.lifecycle == "current" && age > 60 {
                            warnings.push(format!(
                                "current developer note {} was reviewed {age} days ago (publication blocks after owner-ratified enforcement at 90 days)",
                                note.id
                            ));
                        } else if note.lifecycle == "proposal" && age > 180 {
                            warnings.push(format!(
                                "proposal {} has had no disposition for {age} days",
                                note.id
                            ));
                        }
                    } else {
                        warnings.push(format!(
                            "{} developer note {} has no review record",
                            note.lifecycle, note.id
                        ));
                    }
                    if note.review_triggers.is_empty() {
                        warnings.push(format!(
                            "{} developer note {} has no review triggers",
                            note.lifecycle, note.id
                        ));
                    }
                }
                for trigger in &note.review_triggers {
                    ensure!(
                        !trigger.trim().is_empty()
                            && !Path::new(trigger)
                                .components()
                                .any(|component| component == Component::ParentDir),
                        "developer note {} has unsafe review trigger {trigger}",
                        note.id
                    );
                }
                for scope in &note.scope {
                    ensure_relative_path(&scope.path)?;
                    ensure!(
                        !scope.symbol.trim().is_empty()
                            && !scope.anchor.trim().is_empty()
                            && !scope.digest.trim().is_empty(),
                        "developer note {} has an incomplete verified scope",
                        note.id
                    );
                    let source =
                        fs::read_to_string(self.root.join(&scope.path)).wrap_err_with(|| {
                            format!(
                                "developer note {} cannot read verified scope {}",
                                note.id,
                                scope.path.display()
                            )
                        })?;
                    ensure!(
                        source.matches(&scope.anchor).count() == 1,
                        "developer note {} symbol {} anchor is missing or ambiguous in {}",
                        note.id,
                        scope.symbol,
                        scope.path.display()
                    );
                    let reviewed = if let Some(end_anchor) = &scope.end_anchor {
                        ensure!(
                            !end_anchor.trim().is_empty()
                                && source.matches(end_anchor).count() == 1,
                            "developer note {} scope end anchor is missing or ambiguous in {}",
                            note.id,
                            scope.path.display()
                        );
                        let start = source.find(&scope.anchor).expect("anchor was checked");
                        let end = source.find(end_anchor).expect("end anchor was checked");
                        ensure!(
                            end >= start + scope.anchor.len(),
                            "developer note {} scope end anchor must follow its start in {}",
                            note.id,
                            scope.path.display()
                        );
                        &source[start..end]
                    } else {
                        source.as_str()
                    };
                    let mut hash = Command::new("git")
                        .current_dir(&self.root)
                        .args(["hash-object", "--stdin"])
                        .stdin(Stdio::piped())
                        .stdout(Stdio::piped())
                        .spawn()
                        .wrap_err_with(|| {
                            format!("failed to hash verified scope {}", scope.path.display())
                        })?;
                    let written = hash
                        .stdin
                        .take()
                        .expect("hash input was piped")
                        .write_all(reviewed.as_bytes());
                    let digest = hash.wait_with_output()?;
                    written?;
                    ensure!(
                        digest.status.success(),
                        "git hash-object failed for verified scope {}",
                        scope.path.display()
                    );
                    let digest = String::from_utf8(digest.stdout)?;
                    if digest.trim() != scope.digest {
                        let message = format!(
                            "developer note {} verified scope {} changed (expected {}, found {}); owner review or an explicit no-impact attestation is required",
                            note.id,
                            scope.path.display(),
                            scope.digest,
                            digest.trim()
                        );
                        if self.watching {
                            eprintln!("warning: {message}");
                        } else {
                            bail!(message);
                        }
                    }
                }
                ensure!(
                    note.lifecycle != "current" || !note.scope.is_empty(),
                    "current note must declare a verified code scope"
                );
                if note.lifecycle == "superseded" {
                    let replacement = note.superseded_by.as_deref().filter(|id| !id.is_empty());
                    ensure!(
                        replacement.is_some(),
                        "superseded developer note {} must name superseded_by",
                        note.id
                    );
                    developer_supersession.insert(
                        note.id.clone(),
                        replacement.expect("replacement was checked").to_owned(),
                    );
                }
                if matches!(note.lifecycle.as_str(), "investigation" | "archived")
                    && note.evidence_revision.is_none()
                {
                    warnings.push(format!(
                        "{} developer note {} has no immutable evidence revision",
                        note.lifecycle, note.id
                    ));
                }
                ensure!(
                    note.source
                        .extension()
                        .and_then(|extension| extension.to_str())
                        == Some("typ"),
                    "developer note {} must use Typst",
                    note.source.display()
                );
                self.require_file(&note.source)?;
            }
        }
        for (note, replacement) in &developer_supersession {
            ensure!(
                developer_note_ids.contains(replacement),
                "developer note {note} is superseded by missing note {replacement}"
            );
            let mut seen = BTreeSet::new();
            let mut next = note.as_str();
            while let Some(replacement) = developer_supersession.get(next) {
                ensure!(
                    seen.insert(next),
                    "developer supersession cycle contains {next}"
                );
                next = replacement;
            }
        }
        let architecture_root = self.root.join("docs/architecture");
        let mut architecture_sources = BTreeSet::new();
        for entry in fs::read_dir(&architecture_root)? {
            let path = entry?.path();
            if !path.is_file() {
                continue;
            }
            match path.extension().and_then(|extension| extension.to_str()) {
                Some("typ") => {
                    architecture_sources.insert(path.strip_prefix(&self.root)?.to_path_buf());
                }
                Some("md" | "html") => {
                    bail!(
                        "developer source {} must be migrated to Typst",
                        path.display()
                    );
                }
                _ => {}
            }
        }
        ensure!(
            architecture_sources == developer_sources,
            "docs/architecture notes and docs/developers.toml differ; unclassified: {:?}; missing: {:?}",
            architecture_sources
                .difference(&developer_sources)
                .collect::<Vec<_>>(),
            developer_sources
                .difference(&architecture_sources)
                .collect::<Vec<_>>()
        );
        ensure!(
            !self.portal.title.trim().is_empty() && !self.portal.summary.trim().is_empty(),
            "portal identity metadata must not be empty"
        );
        ensure!(
            !self.portal.pillar.is_empty()
                && !self.portal.people.is_empty()
                && !self.portal.affiliation.is_empty()
                && !self.portal.graphs.is_empty(),
            "portal must define research pillars, people, affiliations, and graph assets"
        );
        let topic_products = self
            .portal
            .topic
            .iter()
            .flat_map(|topic| topic.products.iter().map(String::as_str))
            .collect::<BTreeSet<_>>();
        ensure!(
            topic_products == ids,
            "portal topics must cover every registered library"
        );
        let mut topic_ids = BTreeSet::new();
        for topic in &self.portal.topic {
            validate_route_segment(&topic.id)?;
            ensure!(
                topic_ids.insert(&topic.id),
                "duplicate portal topic {}",
                topic.id
            );
            ensure!(
                !topic.title.trim().is_empty()
                    && !topic.summary.trim().is_empty()
                    && !topic.products.is_empty()
                    && topic.products.iter().collect::<BTreeSet<_>>().len() == topic.products.len()
                    && topic
                        .guide
                        .label
                        .as_deref()
                        .is_some_and(|label| !label.trim().is_empty())
                    && topic
                        .examples
                        .label
                        .as_deref()
                        .is_some_and(|label| !label.trim().is_empty()),
                "portal topic {} is incomplete or repeats a library",
                topic.id
            );
        }
        ensure!(
            !self.portal.example.is_empty(),
            "portal must define worked examples"
        );
        for example in &self.portal.example {
            ensure!(
                !example.title.trim().is_empty() && !example.summary.trim().is_empty(),
                "portal example metadata must not be empty"
            );
        }
        for destination in self
            .portal
            .topic
            .iter()
            .flat_map(|topic| [&topic.guide, &topic.examples])
            .chain(self.portal.example.iter().map(|example| &example.target))
        {
            ensure!(
                self.registry.product.iter().any(|product| {
                    product.id == destination.product
                        && product.pages.iter().any(|page| page.id == destination.page)
                }),
                "portal destination {}/{} is not a registered page",
                destination.product,
                destination.page
            );
        }
        ensure!(
            self.portal.graphs.iter().collect::<BTreeSet<_>>().len() == self.portal.graphs.len(),
            "portal graph asset ids must be unique"
        );
        ensure!(
            self.publications.schema == PUBLICATION_SCHEMA_VERSION,
            "publication schema {} does not match renderer schema {}",
            self.publications.schema,
            PUBLICATION_SCHEMA_VERSION
        );
        ensure!(
            self.publications
                .source
                .starts_with("https://inspirehep.net")
                && self
                    .publications
                    .api_url
                    .starts_with("https://inspirehep.net/api/literature"),
            "publication metadata must come from INSPIRE HEP"
        );
        let mut person_ids = BTreeSet::new();
        let mut scholarly_people = BTreeSet::new();
        for person in &self.portal.people {
            validate_route_segment(&person.id)?;
            ensure!(
                person_ids.insert(&person.id),
                "duplicate person {}",
                person.id
            );
            ensure!(
                !person.name.trim().is_empty()
                    && !person.initials.trim().is_empty()
                    && !person.role.trim().is_empty(),
                "person {} is incomplete",
                person.id
            );
            ensure!(
                person
                    .url
                    .as_deref()
                    .is_none_or(|url| url.starts_with("https://"))
                    && person.github.starts_with("https://github.com/"),
                "person {} must have HTTPS profile and GitHub URLs",
                person.id
            );
            ensure!(
                person.portrait.is_some() == person.portrait_source.is_some(),
                "person {} must pair portrait and portrait_source",
                person.id
            );
            if let Some(portrait) = &person.portrait {
                validate_route_segment(portrait.trim_end_matches(".webp"))?;
                ensure!(
                    portrait.ends_with(".webp"),
                    "person portrait must be WebP: {portrait}"
                );
                self.require_file(&PathBuf::from("docs/assets/people").join(portrait))?;
            }
            if person.publications {
                ensure!(
                    person.inspire_recid.is_some() && person.inspire_bai.is_some(),
                    "scholarly person {} needs stable INSPIRE identifiers",
                    person.id
                );
                scholarly_people.insert(person.id.as_str());
            }
        }
        ensure!(
            !self.talks.talk.is_empty(),
            "talk catalogue must not be empty"
        );
        let mut talk_ids = BTreeSet::new();
        for talk in &self.talks.talk {
            validate_route_segment(&talk.id)?;
            ensure!(talk_ids.insert(&talk.id), "duplicate talk {}", talk.id);
            NaiveDate::parse_from_str(&talk.date, "%Y-%m-%d")
                .wrap_err_with(|| format!("talk {} has invalid date {}", talk.id, talk.date))?;
            ensure!(
                person_ids.contains(&talk.speaker),
                "talk {} references unknown speaker {}",
                talk.id,
                talk.speaker
            );
            ensure!(
                !talk.title.trim().is_empty()
                    && !talk.event.trim().is_empty()
                    && !talk.location.trim().is_empty(),
                "talk {} is incomplete",
                talk.id
            );
            for url in std::iter::once(&talk.event_url)
                .chain(talk.slides_url.iter())
                .chain(talk.recording_url.iter())
            {
                ensure!(
                    url.starts_with("https://"),
                    "talk {} URL must use HTTPS: {url}",
                    talk.id
                );
            }
        }
        let cached_authors = self
            .publications
            .authors
            .iter()
            .map(|author| author.id.as_str())
            .collect::<BTreeSet<_>>();
        ensure!(
            cached_authors == scholarly_people,
            "publication cache authors differ from portal scholarly people"
        );
        let mut publication_ids = BTreeSet::new();
        for publication in &self.publications.publications {
            ensure!(
                publication_ids.insert(publication.id),
                "duplicate INSPIRE publication {}",
                publication.id
            );
            ensure!(
                !publication.title.trim().is_empty()
                    && !publication.authors.is_empty()
                    && !publication.people.is_empty()
                    && publication
                        .people
                        .iter()
                        .all(|person| scholarly_people.contains(person.as_str()))
                    && publication
                        .url
                        .starts_with("https://inspirehep.net/literature/")
                    && publication
                        .bibtex_url
                        .starts_with("https://inspirehep.net/api/literature/"),
                "publication {} is incomplete",
                publication.id
            );
        }
        for url in self
            .portal
            .people
            .iter()
            .filter_map(|person| person.url.as_deref())
            .chain(
                self.portal
                    .affiliation
                    .iter()
                    .map(|affiliation| affiliation.url.as_str()),
            )
            .chain(std::iter::once(self.portal.funding_url.as_str()))
        {
            ensure!(
                url.starts_with("https://"),
                "portal URL must use HTTPS: {url}"
            );
        }
        self.require_file(Path::new("docs/assets/site.css"))?;
        self.require_file(Path::new("docs/assets/fonts.css"))?;
        self.require_file(Path::new("docs/assets/code.css"))?;
        self.require_file(Path::new("docs/assets/documentation-full.css"))?;
        self.require_file(Path::new("docs/assets/code-blocks.js"))?;
        self.require_file(Path::new("docs/assets/alphalooplogo-light.svg"))?;
        self.require_file(Path::new("docs/assets/alphalooplogo-dark.svg"))?;
        ensure!(
            self.root.join("docs/assets/fonts").is_dir(),
            "documentation fonts directory is missing"
        );
        self.require_file(Path::new("docs/assets/site.js"))?;
        self.require_file(Path::new("docs/assets/showcase.css"))?;
        self.require_file(Path::new("docs/assets/showcase.js"))?;
        self.require_file(Path::new("docs/assets/lu-showcase.css"))?;
        self.require_file(Path::new("docs/assets/lu-showcase.js"))?;
        self.require_file(Path::new("docs/assets/showcase-hard-boiled.mp3"))?;
        self.require_file(Path::new("docs/assets/linnet-playground.css"))?;
        self.require_file(Path::new("docs/assets/linnet-playground.js"))?;
        self.require_file(Path::new("docs/assets/linnet-playground.wasm.gz"))?;
        self.require_file(Path::new("docs/assets/hero-graphs.json"))?;
        self.require_file(Path::new("docs/assets/lu-workbench-graph.json"))?;
        self.require_file(Path::new("docs/assets/rustdoc.css"))?;
        self.require_file(Path::new(
            "crates/linnet-render-py/fonts/STIXTwoMath-Regular.woff2",
        ))?;
        self.require_file(Path::new("crates/linnet-render-py/fonts/STIX-Two-OFL.txt"))?;
        self.require_file(Path::new("scripts/render-docs-svg-assets.sh"))?;
        for source in [
            "docs/portal/main.typ",
            "docs/portal/shared.typ",
            "docs/portal/components.typ",
            "docs/portal/index.typ",
            "docs/portal/libraries.typ",
            "docs/portal/about.typ",
            "docs/portal/people.typ",
            "docs/portal/talks.typ",
            "docs/portal/publications.typ",
            "docs/assets/typst/theme.typ",
            "docs/assets/typst/marks/local-unitarity.typ",
            "docs/assets/typst/marks/gammaloop.typ",
            "docs/assets/typst/marks/spenso.typ",
            "assets/embedded/drawing/templates/impl/physics-edge-style.typ",
            "assets/embedded/drawing/templates/layout-core.typ",
            "assets/embedded/drawing/templates/physics-edge-style.typ",
            "docs/assets/typst/portal-graphs/figure.typ",
            "docs/assets/typst/portal-graphs/layout.typ",
            "docs/assets/typst/portal-graphs/edge-style.typ",
            "docs/assets/typst/about/double-triangle.typ",
            "docs/assets/typst/about/double-triangle-cut.typ",
            "docs/assets/typst/about/double-triangle-geometry.typ",
            "docs/assets/typst/about/local-unitarity-equation.typ",
        ] {
            self.require_file(Path::new(source))?;
        }
        self.require_file(Path::new("docs/assets/local-unitarity-light.svg"))?;
        self.require_file(Path::new("docs/assets/local-unitarity-dark.svg"))?;
        for graph in &self.portal.graphs {
            self.require_file(
                &Path::new("docs/assets/typst/portal-graphs/graphs")
                    .join(format!("portal-graph-{graph}.typ")),
            )?;
        }
        self.require_file(Path::new("docs/assets/spensologo.svg"))?;
        self.require_file(Path::new("assets/gammalooplogo-light.svg"))?;
        self.require_file(Path::new("assets/gammalooplogo-dark.svg"))?;
        self.require_file(Path::new("docs/assets/gammaloop-construction-light.svg"))?;
        self.require_file(Path::new("docs/assets/gammaloop-construction-dark.svg"))?;

        let mut component_ids = BTreeSet::new();
        for product in &self.registry.product {
            validate_route_segment(&product.id)?;
            ensure!(
                !product.title.trim().is_empty() && !product.tagline.trim().is_empty(),
                "{} has empty product identity metadata",
                product.id
            );
            ensure!(
                !product.citation.title.trim().is_empty()
                    && !product.citation.creators.is_empty()
                    && product.citation.repository.starts_with("https://"),
                "{} has incomplete citation metadata",
                product.id
            );
            if let Some(doi) = &product.citation.doi {
                ensure!(
                    doi.starts_with("10."),
                    "{} has invalid DOI {doi}",
                    product.id
                );
            }
            self.require_file(&product.source)?;
            ensure!(
                product
                    .source
                    .extension()
                    .and_then(|extension| extension.to_str())
                    == Some("typ"),
                "{} product source {} must be canonical Typst",
                product.id,
                product.source.display()
            );
            ensure!(
                !product.pages.is_empty(),
                "{} has no authored documentation pages",
                product.id
            );
            let manual_source = fs::read_to_string(self.root.join(&product.source))?;
            ensure!(
                manual_source.contains("#let manual = product-document(")
                    && manual_source.trim_end().ends_with("#manual"),
                "{} product source must define and emit the complete PDF manual",
                product.id
            );
            let product_source_root = product
                .source
                .parent()
                .context("product source must have a parent directory")?;
            let content_import_count = manual_source
                .lines()
                .filter(|line| line.trim_start().starts_with("#import \"content/"))
                .count();
            ensure!(
                content_import_count == product.pages.len(),
                "{} PDF manual imports {content_import_count} content chapters but the registry has {}",
                product.id,
                product.pages.len()
            );
            let mut previous_manual_page = 0;
            for page in &product.pages {
                let relative_source = page
                    .source
                    .strip_prefix(product_source_root)
                    .wrap_err_with(|| {
                        format!(
                            "{}:{} source {} is outside the product source directory",
                            product.id,
                            page.id,
                            page.source.display()
                        )
                    })?
                    .to_string_lossy()
                    .replace('\\', "/");
                let import = format!("#import \"{relative_source}\": {}", page.symbol);
                ensure!(
                    manual_source.contains(&import),
                    "{} PDF manual does not import registered page {} as {}",
                    product.id,
                    page.id,
                    page.symbol
                );
                let body_entry = Regex::new(&format!(
                    r"#{}(?:-content)?(?:\(|\r?\n)",
                    regex::escape(&page.symbol)
                ))?;
                let body_entries = body_entry.find_iter(&manual_source).collect::<Vec<_>>();
                ensure!(
                    body_entries.len() == 1,
                    "{} PDF manual must include registered page {} exactly once",
                    product.id,
                    page.id
                );
                let body_entry = body_entries[0];
                ensure!(
                    body_entry.start() >= previous_manual_page,
                    "{} PDF manual chapter order differs from the page registry at {}",
                    product.id,
                    page.id
                );
                previous_manual_page = body_entry.end();
            }
            let mut page_ids = BTreeSet::new();
            let mut page_routes = BTreeSet::new();
            let mut page_sources = BTreeSet::new();
            let mut root_pages = 0;
            let mut tutorial_pages = 0;
            let mut guide_pages = 0;
            for page in &product.pages {
                validate_route_segment(&page.id)?;
                ensure!(
                    page_ids.insert(&page.id),
                    "{} has duplicate page id {}",
                    product.id,
                    page.id
                );
                ensure!(
                    page_routes.insert(&page.route),
                    "{} has duplicate page route {}",
                    product.id,
                    page.route
                );
                ensure!(
                    page_sources.insert(page.source.clone()),
                    "{} registers page source {} more than once",
                    product.id,
                    page.source.display()
                );
                ensure!(
                    !page.title.trim().is_empty()
                        && !page.summary.trim().is_empty()
                        && !page.group.trim().is_empty(),
                    "{}:{} has incomplete page metadata",
                    product.id,
                    page.id
                );
                validate_typst_symbol(&page.symbol)?;
                validate_page_route(&page.route)?;
                for alias in &page.aliases {
                    validate_page_route(alias)?;
                    ensure!(
                        !alias.is_empty() && page_routes.insert(alias),
                        "{}:{} alias {} conflicts with another authored route or alias",
                        product.id,
                        page.id,
                        alias
                    );
                }
                self.require_file(&page.source)?;
                ensure!(
                    page.source
                        .extension()
                        .and_then(|extension| extension.to_str())
                        == Some("typ"),
                    "{}:{} source {} must be canonical Typst",
                    product.id,
                    page.id,
                    page.source.display()
                );
                root_pages += usize::from(page.route.is_empty());
                tutorial_pages += usize::from(page.group == "Tutorial");
                guide_pages += usize::from(page.group == "Guides");
            }
            let content_root = self
                .root
                .join("docs/products")
                .join(&product.id)
                .join("content");
            let mut authored_sources = BTreeSet::new();
            for entry in WalkDir::new(&content_root) {
                let entry = entry?;
                if entry.file_type().is_file()
                    && entry.path().extension().and_then(|value| value.to_str()) == Some("typ")
                {
                    authored_sources.insert(entry.path().strip_prefix(&self.root)?.to_path_buf());
                }
            }
            ensure!(
                authored_sources == page_sources,
                "{} content and page registry differ; unregistered: {:?}; missing: {:?}",
                product.id,
                authored_sources
                    .difference(&page_sources)
                    .collect::<Vec<_>>(),
                page_sources
                    .difference(&authored_sources)
                    .collect::<Vec<_>>()
            );
            ensure!(
                root_pages == 1,
                "{} must have exactly one root page",
                product.id
            );
            ensure!(
                tutorial_pages >= 1,
                "{} must have at least one tutorial page",
                product.id
            );
            let quickstart = product
                .pages
                .iter()
                .find(|page| page.id == "quickstart")
                .wrap_err_with(|| format!("{} has no quickstart page", product.id))?;
            ensure!(
                quickstart.title != "Quickstart"
                    && quickstart.route == "quickstart/"
                    && quickstart.group == "Start here"
                    && quickstart.symbol == "quickstart",
                "{} quickstart chooser must use an outcome-specific title and the shared route, navigation group, and Typst symbol",
                product.id
            );
            let mut quickstart_surfaces = Vec::new();
            if product.id == "gammaloop" {
                quickstart_surfaces.push(("cli", "CLI"));
            }
            if !product.python_components.is_empty() {
                quickstart_surfaces.push(("python", "Python"));
            }
            if !product.rust_components.is_empty() {
                quickstart_surfaces.push(("rust", "Rust"));
            }
            if product
                .pages
                .iter()
                .any(|page| page.route == "reference/typst/")
            {
                quickstart_surfaces.push(("typst", "Typst"));
            }
            for (surface, label) in quickstart_surfaces {
                let id = format!("quickstart-{surface}");
                let title = interface_guide_title(&product.title, surface);
                let page = product
                    .pages
                    .iter()
                    .find(|page| page.id == id)
                    .wrap_err_with(|| format!("{} has no {label} quickstart", product.id))?;
                ensure!(
                    page.title == title
                        && page.route == format!("quickstart/{surface}/")
                        && page.group == "Getting started"
                        && page.symbol == id,
                    "{} {label} getting-started guide must use the shared title, route, navigation group, and Typst symbol",
                    product.id
                );
            }
            ensure!(
                guide_pages >= 1,
                "{} must have at least one task-oriented guide",
                product.id
            );
            let version_history = product
                .pages
                .iter()
                .find(|page| page.id == "releases")
                .wrap_err_with(|| format!("{} has no version-history page", product.id))?;
            ensure!(
                version_history.title == "Version history"
                    && version_history.route == "version-history/"
                    && version_history.group == "Version history",
                "{} version history must use the shared title, route, and navigation group",
                product.id
            );
            if let Some(path) = &product.changelog {
                ensure!(
                    path.extension().and_then(|extension| extension.to_str()) == Some("typ"),
                    "{} changelog {} must be canonical Typst",
                    product.id,
                    path.display()
                );
                self.require_file(path)?;
            }
            for related in &product.related {
                ensure!(
                    ids.contains(related.as_str()),
                    "{} links unknown product {related}",
                    product.id
                );
                ensure!(
                    related != &product.id,
                    "{} cannot relate to itself",
                    product.id
                );
            }

            ensure!(
                !product.rust_components.is_empty(),
                "{} has no Rust reference component",
                product.id
            );
            ensure!(
                !product.python_components.is_empty(),
                "{} has no Python reference component",
                product.id
            );

            for component in product
                .rust_components
                .iter()
                .chain(&product.python_components)
            {
                validate_route_segment(&component.id)?;
                ensure!(
                    component_ids.insert(format!("{}:{}", product.id, component.id)),
                    "duplicate component {} in {}",
                    component.id,
                    product.id
                );
                let version = self.component_version(component)?;
                ensure!(
                    !version.trim().is_empty(),
                    "{}:{} has an empty version",
                    product.id,
                    component.id
                );
            }
            for component in &product.rust_components {
                for feature in self.component_default_features(component)? {
                    ensure!(
                        component.features.contains(&feature),
                        "{} exact Rust reference matrix must list default feature {feature}",
                        component.package
                    );
                }
                self.component_catalog_from(product, ApiLanguage::Rust, component, catalogs)?;
            }
            for component in &product.python_components {
                self.component_catalog_from(product, ApiLanguage::Python, component, catalogs)?;
            }
        }
        self.generated_references()?;
        Ok(warnings)
    }

    fn check_prose_sources(&self) -> Result<()> {
        ensure!(
            self.legacy_prose.schema == LEGACY_PROSE_SCHEMA_VERSION,
            "legacy prose schema {} does not match checker schema {}",
            self.legacy_prose.schema,
            LEGACY_PROSE_SCHEMA_VERSION
        );
        ensure!(
            self.legacy_prose.source.is_empty(),
            "docs/legacy-prose.toml is retired and cannot accept new sources"
        );
        let declared = self
            .legacy_prose
            .source
            .iter()
            .map(|source| {
                ensure!(
                    !source.is_absolute()
                        && normalize_repository_path(source).as_ref() == Some(source),
                    "legacy prose path {} must be a normalized repository-relative path",
                    source.display()
                );
                let extension = source
                    .extension()
                    .and_then(|extension| extension.to_str())
                    .map(str::to_ascii_lowercase);
                ensure!(
                    matches!(
                        extension.as_deref(),
                        Some(
                            "md" | "markdown" | "mdown" | "mkd" | "mdx" | "html" | "htm" | "xhtml"
                        )
                    ),
                    "legacy prose path {} must be Markdown or HTML",
                    source.display()
                );
                ensure!(
                    !matches!(
                        source.file_name().and_then(|name| name.to_str()),
                        Some("AGENTS.md" | "README.md")
                    ),
                    "{} is a compatibility exception and must not be legacy-listed",
                    source.display()
                );
                self.require_file(source)?;
                Ok(source.clone())
            })
            .collect::<Result<BTreeSet<_>>>()?;
        ensure!(
            declared.len() == self.legacy_prose.source.len(),
            "docs/legacy-prose.toml contains duplicate paths"
        );

        let mut actual = BTreeSet::new();
        for entry in WalkDir::new(&self.root).into_iter().filter_entry(|entry| {
            let top_level = entry
                .path()
                .strip_prefix(&self.root)
                .is_ok_and(|path| path.components().count() == 1);
            !entry.file_type().is_dir()
                || !top_level
                || !matches!(
                    entry.file_name().to_str(),
                    Some(".git" | ".jj" | ".direnv" | ".venv" | "node_modules" | "target" | "dist")
                )
        }) {
            let entry = entry?;
            if !entry.file_type().is_file() && !entry.file_type().is_symlink() {
                continue;
            }
            let file_name = entry.file_name().to_string_lossy();
            ensure!(
                !file_name.eq_ignore_ascii_case("README.typ"),
                "{} is forbidden; README.md is the compatibility source and must not have a parallel README.typ",
                entry.path().strip_prefix(&self.root)?.display()
            );
            let original_extension = entry
                .path()
                .extension()
                .and_then(|extension| extension.to_str());
            let extension = entry
                .path()
                .extension()
                .and_then(|extension| extension.to_str())
                .map(str::to_ascii_lowercase);
            ensure!(
                extension.as_deref() != Some("typ") || original_extension == Some("typ"),
                "{} uses a non-canonical Typst extension; use lowercase .typ",
                entry.path().strip_prefix(&self.root)?.display()
            );
            if !matches!(
                extension.as_deref(),
                Some(
                    "md" | "markdown"
                        | "mdown"
                        | "mkd"
                        | "mdx"
                        | "html"
                        | "htm"
                        | "xhtml"
                        | "shtml"
                        | "rst"
                        | "rest"
                        | "adoc"
                        | "asciidoc"
                        | "org"
                )
            ) {
                continue;
            }
            let source = entry.path().strip_prefix(&self.root)?.to_path_buf();
            let mut typst = source.clone();
            typst.set_extension("typ");
            ensure!(
                !self.root.join(&typst).is_file(),
                "{} and {} are parallel editable documentation sources",
                source.display(),
                typst.display()
            );
            // Preserve upstream package metadata and executable HTML interfaces.
            // These exact assets are not authored repository prose; neighboring
            // documentation still follows the Typst-only policy.
            if matches!(
                source.to_str(),
                Some(
                    "crates/feynkit-py/src/cff/display.html"
                        | "examples/layout/impred/playground.html"
                )
            ) {
                continue;
            }
            if !matches!(
                source.file_name().and_then(|name| name.to_str()),
                Some("AGENTS.md" | "README.md")
            ) {
                actual.insert(source);
            }
        }
        ensure!(
            actual == declared,
            "Markdown/HTML sources differ from the shrinking legacy inventory; new: {:?}; migrated or removed: {:?}",
            actual.difference(&declared).collect::<Vec<_>>(),
            declared.difference(&actual).collect::<Vec<_>>()
        );
        Ok(())
    }

    pub fn build(&self, request: BuildRequest) -> Result<()> {
        let mut renderer = CliTypstRenderer::new(&self.root);
        self.build_with_renderer(
            request,
            ComponentCatalogCache::Temporary,
            ReferencePageCache::Temporary,
            &mut renderer,
        )
    }

    pub(crate) fn build_with_renderer(
        &self,
        request: BuildRequest,
        catalog_cache: ComponentCatalogCache<'_>,
        reference_cache: ReferencePageCache<'_>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        // Keep one provenance pair throughout a generation, even if JJ or Git advances.
        let mut generation = self.clone();
        generation.documented_commit = Some(self.git_commit()?);
        generation.documented_timestamp = Some(generation.git_timestamp()?);
        let result = generation.build_inner(request, catalog_cache, reference_cache, renderer);
        renderer.finish_generation();
        result
    }

    fn build_inner(
        &self,
        request: BuildRequest,
        catalog_cache: ComponentCatalogCache<'_>,
        reference_cache: ReferencePageCache<'_>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let generated_catalogs = TempDirBuilder::new()
            .prefix("alphal00p-catalog-build-")
            .tempdir_in(target)?;
        let component_catalogs = match catalog_cache {
            ComponentCatalogCache::Temporary => {
                self.check_with_catalogs(ComponentCatalogSource::Generate {
                    root: generated_catalogs.path(),
                    exporter: self.catalog_exporter()?.as_ref(),
                })?;
                generated_catalogs.path()
            }
            ComponentCatalogCache::Refresh(cache) => {
                self.check_with_catalogs(ComponentCatalogSource::Generate {
                    root: generated_catalogs.path(),
                    exporter: self.catalog_exporter()?.as_ref(),
                })?;
                replace_cached_tree(generated_catalogs.path(), cache)?;
                cache
            }
            ComponentCatalogCache::Reuse(cache) => {
                self.check_with_catalogs(ComponentCatalogSource::Reuse(cache))?;
                cache
            }
        };
        let tag = match request.channel {
            BuildChannel::Latest => {
                ensure!(
                    request.snapshot_tag.is_none(),
                    "--snapshot-tag is only valid with --channel snapshot"
                );
                None
            }
            BuildChannel::Snapshot => {
                let tag = request
                    .snapshot_tag
                    .as_deref()
                    .context("--snapshot-tag or GITHUB_REF_NAME is required for snapshots")?;
                self.validate_snapshot_tag(tag)?;
                Some(tag)
            }
        };

        let (scope, selected) = if request.product == "all" {
            (
                BuildScope::FullSite,
                self.registry.product.iter().collect::<Vec<_>>(),
            )
        } else {
            (
                BuildScope::ProductPreview,
                vec![
                    self.registry
                        .product
                        .iter()
                        .find(|product| product.id == request.product)
                        .wrap_err_with(|| format!("unknown product {}", request.product))?,
                ],
            )
        };
        ensure!(
            scope != BuildScope::FullSite || request.include_typst,
            "--skip-typst is only supported for single-product metadata previews"
        );

        let requested_output = absolute_from(&self.root, &request.output);
        let resolved_output = ensure_safe_output(&self.root, &requested_output)?;
        let snapshot_build = scope == BuildScope::FullSite && tag.is_some();
        let isolated_work = if scope == BuildScope::ProductPreview || snapshot_build {
            let target = self.root.join("target");
            fs::create_dir_all(&target)?;
            let work = TempDirBuilder::new()
                .prefix(if scope == BuildScope::ProductPreview {
                    "alphal00p-product-preview-"
                } else {
                    "alphal00p-snapshot-build-"
                })
                .tempdir_in(target)?;
            let resolved_work = fs::canonicalize(work.path())?;
            ensure!(
                !resolved_work.starts_with(&resolved_output)
                    && !resolved_output.starts_with(&resolved_work),
                "documentation output overlaps isolated build workspace {}",
                work.path().display()
            );
            Some(work)
        } else {
            None
        };
        let output = isolated_work
            .as_ref()
            .map_or_else(|| requested_output.clone(), |work| work.path().join("site"));
        fs::create_dir_all(&output)
            .wrap_err_with(|| format!("failed to create {}", output.display()))?;
        clear_stale_staging(&output)?;

        let options = ProductBuildOptions {
            channel: request.channel,
            tag,
            output: &output,
            scope,
            include_typst: request.include_typst,
            include_rustdoc: request.include_rustdoc,
            rustdoc_target_root: request.rustdoc_target_root.as_deref(),
            rustdoc_cache: request.rustdoc_cache,
            dependency_output: request.dependency_output.as_deref(),
            component_catalogs,
            reference_pages: reference_cache,
        };
        for product in &selected {
            self.build_product(product, &options, renderer)?;
        }

        match scope {
            BuildScope::FullSite => {
                self.write_developer_docs(
                    &output,
                    request.channel,
                    tag,
                    request.include_typst,
                    request.dependency_output.as_deref(),
                    renderer,
                )?;
                self.write_portal(
                    &output,
                    request.channel,
                    tag,
                    request.dependency_output.as_deref(),
                    renderer,
                )?;
                self.write_federated_search_index(&output, request.channel, tag)?;
            }
            BuildScope::ProductPreview => {
                self.write_product_preview(&output, selected[0], request.channel, tag)?;
            }
        }
        clear_stale_staging(&output)?;
        self.validate_generated_links(&output, request.include_rustdoc, tag)?;
        if scope == BuildScope::ProductPreview {
            replace_generated_tree(&output, &requested_output)?;
        } else if snapshot_build {
            let tag = tag.expect("snapshot builds have a validated tag");
            for product in &selected {
                let relative = Path::new("products")
                    .join(&product.id)
                    .join("snapshots")
                    .join(tag);
                let generated = output.join(&relative);
                let existing = requested_output.join(&relative);
                if existing.exists() {
                    ensure!(
                        directories_equal(&generated, &existing)?,
                        "immutable snapshot differs from {}",
                        existing.display()
                    );
                }
            }
            // Validation normalizes generated Rustdoc links. Compare every existing
            // snapshot before carrying the other published product routes into the
            // validated candidate; replacing the tree then prunes stale global files.
            if requested_output.exists() {
                let metadata = fs::symlink_metadata(&requested_output)?;
                ensure!(
                    metadata.is_dir() && !metadata.file_type().is_symlink(),
                    "documentation destination is not a directory: {}",
                    requested_output.display()
                );
                for entry in WalkDir::new(&requested_output) {
                    let entry = entry?;
                    ensure!(
                        entry.file_type().is_dir() || entry.file_type().is_file(),
                        "unsupported documentation artifact {}",
                        entry.path().display()
                    );
                }

                for product in &selected {
                    let existing_product = requested_output.join("products").join(&product.id);
                    let generated_product = output.join("products").join(&product.id);
                    let existing_index = existing_product.join("index.html");
                    let generated_index = generated_product.join("index.html");
                    if existing_index.exists() && !generated_index.exists() {
                        let metadata = fs::symlink_metadata(&existing_index)?;
                        ensure!(
                            metadata.is_file() && !metadata.file_type().is_symlink(),
                            "unsupported documentation artifact {}",
                            existing_index.display()
                        );
                        fs::copy(&existing_index, &generated_index)?;
                    }

                    let existing_latest = existing_product.join("latest");
                    let generated_latest = generated_product.join("latest");
                    if existing_latest.exists() && !generated_latest.exists() {
                        copy_tree(&existing_latest, &generated_latest)?;
                    }

                    let existing_snapshots = existing_product.join("snapshots");
                    if existing_snapshots.exists() {
                        let metadata = fs::symlink_metadata(&existing_snapshots)?;
                        ensure!(
                            metadata.is_dir() && !metadata.file_type().is_symlink(),
                            "unsupported documentation artifact {}",
                            existing_snapshots.display()
                        );
                        for entry in fs::read_dir(existing_snapshots)? {
                            let entry = entry?;
                            if entry.file_name() == Path::new(tag).as_os_str() {
                                continue;
                            }
                            ensure!(
                                entry.file_type()?.is_dir(),
                                "unsupported documentation artifact {}",
                                entry.path().display()
                            );
                            copy_tree(
                                &entry.path(),
                                &generated_product.join("snapshots").join(entry.file_name()),
                            )?;
                        }
                    }
                }
            }
            replace_generated_tree(&output, &requested_output)?;
        }
        Ok(())
    }

    fn build_product(
        &self,
        product: &ProductConfig,
        options: &ProductBuildOptions<'_>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        let channel_path = match options.channel {
            BuildChannel::Latest => PathBuf::from("latest"),
            BuildChannel::Snapshot => {
                PathBuf::from("snapshots").join(options.tag.expect("validated tag"))
            }
        };
        let destination = options
            .output
            .join("products")
            .join(&product.id)
            .join(&channel_path);
        let staging_root = options.output.join(".staging");
        fs::create_dir_all(&staging_root)?;
        let staging = TempDirBuilder::new()
            .prefix(&format!("{}-", product.id))
            .tempdir_in(&staging_root)?;
        let site = staging.path().join("site");
        fs::create_dir_all(&site)?;
        self.write_site_assets(&site, options.include_typst)?;
        let notebooks = self.root.join(format!(
            "docs/generated/notebooks/products/{}/latest/assets/notebooks",
            product.id
        ));
        if notebooks.is_dir() {
            copy_tree(&notebooks, &site.join("assets/notebooks"))?;
        }

        let metadata = self.metadata(product, options.channel, options.tag, &channel_path)?;
        fs::write(
            site.join("snapshot.json"),
            serde_json::to_vec_pretty(&metadata)?,
        )?;
        let channel_label = match metadata.channel {
            BuildChannel::Latest => "latest",
            BuildChannel::Snapshot => "snapshot",
        };
        fs::write(
            site.join(".note"),
            format!(
                "alphal00p documentation\nproduct={}\nchannel={}\ntag={}\ncommit={}\nroute={}\n",
                product.id,
                channel_label,
                metadata.snapshot_tag.unwrap_or(""),
                metadata.git_commit,
                metadata.route,
            ),
        )?;
        let reference_cache_key = serde_json::to_vec(&(
            &metadata,
            options.include_rustdoc,
            options.scope == BuildScope::FullSite,
        ))?;
        self.write_component_catalogs(product, &site, options.component_catalogs)?;
        let (mut generated_pages, reused_reference_pages, refresh_reference_pages) =
            match options.reference_pages {
                ReferencePageCache::Temporary => (Vec::new(), false, None),
                ReferencePageCache::Refresh(cache) => (Vec::new(), false, Some(cache)),
                ReferencePageCache::Reuse(cache) => {
                    if let Some(pages) =
                        self.restore_reference_pages(product, &site, cache, &reference_cache_key)?
                    {
                        (pages, true, None)
                    } else {
                        eprintln!(
                            "cached reference pages for {} are unavailable; regenerating them",
                            product.id
                        );
                        (Vec::new(), false, Some(cache))
                    }
                }
            };
        if !reused_reference_pages {
            generated_pages = self.write_generated_reference(product, &site)?;
        }

        if options.include_typst {
            self.render_typst(
                product,
                &metadata,
                &site,
                options.dependency_output,
                renderer,
            )?;
        } else {
            self.write_fallback_page(product, &metadata, &site)?;
        }
        if !reused_reference_pages {
            generated_pages.extend(self.write_python_reference(product, &metadata, &site)?);
            if options.include_rustdoc {
                self.build_rustdoc(
                    product,
                    &site,
                    options.rustdoc_target_root,
                    options.rustdoc_cache,
                )?;
            } else {
                self.write_rustdoc_placeholder(product, &site)?;
            }
            self.write_rust_reference_with_availability(product, &site, options.include_rustdoc)?;
            self.write_reference_hub(product, &site)?;
        }
        if options.include_rustdoc {
            // Refresh presentation even when the Rustdoc or reference tree is reused.
            let theme = site.join("reference/rust/theme.css");
            fs::remove_file(&theme)?;
            fs::copy(self.root.join("docs/assets/rustdoc.css"), theme)?;
            let script = r#"<script type="module" data-source-frames>import(new URL("../../assets/code-blocks.js", new URL(document.querySelector('meta[name="rustdoc-vars"]').dataset.rootPath, location.href))).then(module => module.initializeRustdoc());</script>"#;
            for entry in WalkDir::new(site.join("reference/rust")) {
                let entry = entry?;
                let path = entry.path();
                if !entry.file_type().is_file()
                    || path.extension().is_none_or(|value| value != "html")
                {
                    continue;
                }
                let html = fs::read_to_string(path)?;
                let relative = path.strip_prefix(site.join("reference/rust"))?;
                let mut rust_root = "../".repeat(relative.components().count().saturating_sub(1));
                if rust_root.is_empty() {
                    rust_root.push_str("./");
                }
                let product_root = format!("{rust_root}../../");
                let portal_root = if options.scope == BuildScope::ProductPreview {
                    format!("{PUBLISHED_DOCS_ROOT}/")
                } else if metadata.channel == BuildChannel::Snapshot {
                    format!("{product_root}../../../../")
                } else {
                    format!("{product_root}../../../")
                };
                let header = SiteHeader {
                    portal_root: &portal_root,
                    assets_root: &format!("{product_root}assets/"),
                }
                .render();
                let bar = format!("<div class=\"alphal00p-rustdoc-bar\">{header}</div>");
                let mut updated = html.clone();
                if let Some(start) = updated.find("<nav class=\"alphal00p-rustdoc-bar\"") {
                    if let Some(end) = updated[start..].find("</nav>") {
                        updated.replace_range(start..start + end + "</nav>".len(), &bar);
                    }
                } else if let Some(start) = updated.find("<div class=\"alphal00p-rustdoc-bar\"")
                    && let Some(end) = updated[start..].find("</header></div>")
                {
                    updated.replace_range(start..start + end + "</header></div>".len(), &bar);
                }
                // Font requests use CORS; preload with the same credentials mode.
                updated = updated.replace(
                    "rel=\"preload\" as=\"font\"",
                    "rel=\"preload\" crossorigin as=\"font\"",
                );
                if updated.contains("class=\"rustdoc") && !updated.contains("data-source-frames") {
                    updated = updated.replacen("</body>", &format!("{script}</body>"), 1);
                }
                if updated != html {
                    fs::remove_file(path)?;
                    fs::write(path, updated)?;
                }
            }
        }
        self.decorate_site_pages_with_generated(
            product,
            &metadata,
            &site,
            options.scope,
            &generated_pages,
            reused_reference_pages,
        )?;
        if let Some(cache) = refresh_reference_pages {
            self.store_reference_pages(
                product,
                &site,
                &generated_pages,
                cache,
                &reference_cache_key,
            )?;
        }
        self.write_search_index(product, &site, options.include_rustdoc)?;

        if options.channel == BuildChannel::Snapshot && destination.exists() {
            ensure!(
                directories_equal(&site, &destination)?,
                "immutable snapshot differs from {}",
                destination.display()
            );
        } else {
            if destination.exists() {
                fs::remove_dir_all(&destination)
                    .wrap_err_with(|| format!("failed to replace {}", destination.display()))?;
            }
            fs::create_dir_all(
                destination
                    .parent()
                    .context("product destination has no parent")?,
            )?;
            copy_tree(&site, &destination)?;
        }

        if options.channel == BuildChannel::Latest {
            self.write_product_redirect(product, options.output)?;
        }
        Ok(())
    }

    fn metadata<'a>(
        &'a self,
        product: &'a ProductConfig,
        channel: BuildChannel,
        tag: Option<&'a str>,
        channel_path: &Path,
    ) -> Result<SnapshotMetadata<'a>> {
        let mut components = Vec::new();
        for owner in &self.registry.product {
            for component in owner.rust_components.iter().chain(&owner.python_components) {
                components.push(ComponentVersion {
                    product: &owner.id,
                    id: &component.id,
                    package: &component.package,
                    kind: &component.kind,
                    module: component.module.as_deref(),
                    version: self.component_version(component)?,
                    features: &component.features,
                });
            }
        }
        let route = format!(
            "/products/{}/{}/",
            product.id,
            channel_path.to_string_lossy()
        );
        let git_commit = self.git_commit()?;
        ensure!(
            git_commit != "unknown",
            "cannot determine the documented Git commit; set ALPHAL00P_DOCS_GIT_COMMIT"
        );
        let git_timestamp = self.git_timestamp()?;
        ensure!(
            git_timestamp > 0,
            "cannot determine the documented commit timestamp; set SOURCE_DATE_EPOCH"
        );
        Ok(SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel,
            snapshot_tag: tag,
            git_commit,
            git_timestamp,
            route,
            components,
        })
    }

    fn svg_asset_root(&self) -> Result<PathBuf> {
        if let Some(root) = env::var_os("ALPHAL00P_DOCS_SVG_ROOT") {
            return Ok(PathBuf::from(root).join("docs/assets"));
        }
        // Share one private render among the products in this build or watch generation.
        let rendered = if let Some(rendered) = self.rendered_svgs.get() {
            rendered
        } else {
            let rendered = tempfile::tempdir()?;
            let status = Command::new("bash")
                .arg(self.root.join("scripts/render-docs-svg-assets.sh"))
                .arg(rendered.path())
                .status()
                .wrap_err("failed to run the documentation SVG renderer")?;
            ensure!(
                status.success(),
                "documentation SVG renderer failed: {status}"
            );
            self.rendered_svgs.get_or_init(|| Arc::new(rendered))
        };
        Ok(rendered.path().join("docs/assets"))
    }

    fn write_site_assets(&self, destination: &Path, include_typst: bool) -> Result<()> {
        let assets = destination.join("assets");
        fs::create_dir_all(&assets)?;
        for (source, name) in [
            ("docs/assets/site.css", "site.css"),
            ("docs/assets/fonts.css", "fonts.css"),
            ("docs/assets/code.css", "code.css"),
            (
                "docs/assets/documentation-full.css",
                "documentation-full.css",
            ),
            ("docs/assets/code-blocks.js", "code-blocks.js"),
            (
                "docs/assets/alphalooplogo-light.svg",
                "alphalooplogo-light.svg",
            ),
            (
                "docs/assets/alphalooplogo-dark.svg",
                "alphalooplogo-dark.svg",
            ),
            ("docs/assets/site.js", "site.js"),
            ("docs/assets/site-header.css", "site-header.css"),
            ("docs/assets/navigation.js", "navigation.js"),
            ("docs/assets/showcase.css", "showcase.css"),
            ("docs/assets/showcase.js", "showcase.js"),
            ("docs/assets/lu-showcase.css", "lu-showcase.css"),
            ("docs/assets/lu-showcase.js", "lu-showcase.js"),
            (
                "docs/assets/showcase-hard-boiled.mp3",
                "showcase-hard-boiled.mp3",
            ),
            ("docs/assets/linnet-playground.css", "linnet-playground.css"),
            ("docs/assets/linnet-playground.js", "linnet-playground.js"),
            (
                "docs/assets/linnet-playground.wasm.gz",
                "linnet-playground.wasm.gz",
            ),
            ("docs/assets/hero-graphs.json", "hero-graphs.json"),
            (
                "docs/assets/lu-workbench-graph.json",
                "lu-workbench-graph.json",
            ),
            (
                "crates/linnet-render-py/fonts/STIXTwoMath-Regular.woff2",
                "STIXTwoMath-Regular.woff2",
            ),
            (
                "crates/linnet-render-py/fonts/STIX-Two-OFL.txt",
                "STIX-Two-OFL.txt",
            ),
            (
                "docs/assets/local-unitarity-light.svg",
                "local-unitarity-light.svg",
            ),
            (
                "docs/assets/local-unitarity-dark.svg",
                "local-unitarity-dark.svg",
            ),
            ("docs/assets/spensologo.svg", "spensologo.svg"),
            ("assets/gammalooplogo-light.svg", "gammalooplogo-light.svg"),
            ("assets/gammalooplogo-dark.svg", "gammalooplogo-dark.svg"),
            (
                "docs/assets/gammaloop-construction-light.svg",
                "gammaloop-construction-light.svg",
            ),
            (
                "docs/assets/gammaloop-construction-dark.svg",
                "gammaloop-construction-dark.svg",
            ),
        ] {
            let target = assets.join(name);
            match fs::remove_file(&target) {
                Ok(()) => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
            }
            fs::copy(self.root.join(source), target)
                .wrap_err_with(|| format!("failed to copy documentation asset {source}"))?;
        }
        replace_cached_tree(&self.root.join("docs/assets/fonts"), &assets.join("fonts"))?;
        // A metadata-only product preview has no illustrated About pages.
        if !include_typst && env::var_os("ALPHAL00P_DOCS_SVG_ROOT").is_none() {
            return Ok(());
        }
        let svg_root = self.svg_asset_root()?;
        for asset in about_assets() {
            let target = assets.join(&asset);
            match fs::remove_file(&target) {
                Ok(()) => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
                Err(error) => return Err(error.into()),
            }
            fs::copy(svg_root.join(&asset), target)
                .wrap_err_with(|| format!("failed to copy About asset {asset}"))?;
        }
        Ok(())
    }

    fn write_portal_assets(&self, destination: &Path) -> Result<()> {
        let graphs = destination.join("assets/graphs");
        fs::create_dir_all(&graphs)?;
        let svg_graphs = self.svg_asset_root()?.join("graphs");
        for graph in portal_graph_assets(&self.portal.graphs) {
            fs::copy(svg_graphs.join(&graph), graphs.join(&graph))
                .wrap_err_with(|| format!("failed to copy portal graph {graph}"))?;
        }
        let people = destination.join("assets/people");
        fs::create_dir_all(&people)?;
        for person in &self.portal.people {
            if let Some(portrait) = &person.portrait {
                fs::copy(
                    self.root.join("docs/assets/people").join(portrait),
                    people.join(portrait),
                )
                .wrap_err_with(|| format!("failed to copy portrait for {}", person.name))?;
            }
        }
        fs::copy(
            self.root.join("docs/data/publications.json"),
            destination.join("assets/publications.json"),
        )?;
        Ok(())
    }

    fn write_component_catalogs(
        &self,
        product: &ProductConfig,
        site: &Path,
        catalogs: &Path,
    ) -> Result<()> {
        let destination = site.join("catalogs");
        fs::create_dir_all(&destination)?;
        for component in product
            .rust_components
            .iter()
            .chain(&product.python_components)
        {
            let source = catalogs
                .join(&product.id)
                .join(format!("{}.json", component.id));
            fs::copy(&source, destination.join(format!("{}.json", component.id)))
                .wrap_err_with(|| format!("failed to reuse catalog {}", source.display()))?;
        }
        Ok(())
    }

    fn restore_reference_pages(
        &self,
        product: &ProductConfig,
        site: &Path,
        cache_root: &Path,
        cache_key: &[u8],
    ) -> Result<Option<Vec<SitePage>>> {
        let cache = cache_root.join(&product.id);
        if !fs::read(cache.join("cache-key.json")).is_ok_and(|cached| cached == cache_key) {
            return Ok(None);
        }
        let pages = match fs::read(cache.join("generated-pages.json"))
            .ok()
            .and_then(|source| serde_json::from_slice::<Vec<SitePage>>(&source).ok())
        {
            Some(pages) => pages,
            None => return Ok(None),
        };
        if !reference_page_tree_complete(product, &cache, &pages) {
            return Ok(None);
        }
        copy_tree(&cache.join("reference"), &site.join("reference"))?;
        Ok(Some(pages))
    }

    fn store_reference_pages(
        &self,
        product: &ProductConfig,
        site: &Path,
        pages: &[SitePage],
        cache_root: &Path,
        cache_key: &[u8],
    ) -> Result<()> {
        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let staged = TempDirBuilder::new()
            .prefix("alphal00p-reference-pages-")
            .tempdir_in(target)?;
        copy_tree(&site.join("reference"), &staged.path().join("reference"))?;
        fs::write(
            staged.path().join("generated-pages.json"),
            serde_json::to_vec(pages)?,
        )?;
        fs::write(staged.path().join("cache-key.json"), cache_key)?;
        ensure!(
            reference_page_tree_complete(product, staged.path(), pages),
            "generated an incomplete reference-page cache for {}",
            product.id
        );
        replace_cached_tree(staged.path(), &cache_root.join(&product.id))
    }

    fn generated_references(&self) -> Result<(GammaLoopReference, VakintReference)> {
        let gamma_path = self.api_root.join("generated/gammaloop-reference.json");
        let gamma = serde_json::from_slice::<GammaLoopReference>(&fs::read(&gamma_path)?)
            .wrap_err_with(|| format!("failed to parse {}", gamma_path.display()))?;
        ensure!(
            gamma.schema_version == GENERATED_REFERENCE_SCHEMA,
            "GammaLoop generated reference schema drifted"
        );
        ensure!(
            !gamma.commands.is_empty() && !gamma.settings.is_empty(),
            "GammaLoop generated reference is empty"
        );
        validate_generated_anchors(
            gamma
                .commands
                .iter()
                .map(|command| generated_anchor("command", &command.path)),
        )?;
        validate_generated_anchors(
            gamma
                .settings
                .iter()
                .map(|setting| generated_anchor("setting", &setting.path)),
        )?;
        for source in &gamma.sources {
            self.require_file(Path::new(&source.path))?;
        }

        let vakint_path = self.api_root.join("generated/vakint-reference.json");
        let vakint = serde_json::from_slice::<VakintReference>(&fs::read(&vakint_path)?)
            .wrap_err_with(|| format!("failed to parse {}", vakint_path.display()))?;
        ensure!(
            vakint.schema_version == GENERATED_REFERENCE_SCHEMA,
            "Vakint generated reference schema drifted"
        );
        ensure!(
            !vakint.dependencies.is_empty() && !vakint.topologies.is_empty(),
            "Vakint generated reference is empty"
        );
        validate_generated_anchors(
            vakint
                .topologies
                .iter()
                .map(|topology| generated_anchor("topology", &topology.name)),
        )?;
        for source in &vakint.sources {
            self.require_file(Path::new(&source.path))?;
        }
        Ok((gamma, vakint))
    }

    fn write_generated_reference(
        &self,
        product: &ProductConfig,
        site: &Path,
    ) -> Result<Vec<SitePage>> {
        let destination = site.join("reference/generated");
        let mut pages = Vec::new();
        match product.id.as_str() {
            "gammaloop" => {
                let (reference, _) = self.generated_references()?;
                fs::create_dir_all(&destination)?;
                fs::copy(
                    self.api_root.join("generated/gammaloop-reference.json"),
                    destination.join("gammaloop-reference.json"),
                )?;
                fs::write(
                    destination.join("index.html"),
                    generated_reference_redirect(&product.title, "../cli/", "CLI reference"),
                )?;
                let first_class = site.join("reference/cli");
                fs::create_dir_all(&first_class)?;
                fs::write(
                    first_class.join("index.html"),
                    render_gammaloop_reference_index(&product.title, &reference),
                )?;
                pages.extend(write_gammaloop_reference_pages(
                    &product.title,
                    &reference,
                    site,
                )?);
            }
            "vakint" => {
                let (_, reference) = self.generated_references()?;
                fs::create_dir_all(&destination)?;
                fs::copy(
                    self.api_root.join("generated/vakint-reference.json"),
                    destination.join("vakint-reference.json"),
                )?;
                fs::write(
                    destination.join("index.html"),
                    generated_reference_redirect(
                        &product.title,
                        "../topologies/",
                        "topology reference",
                    ),
                )?;
                let first_class = site.join("reference/topologies");
                fs::create_dir_all(&first_class)?;
                fs::write(
                    first_class.join("index.html"),
                    render_vakint_generated_reference(&product.title, &reference),
                )?;
            }
            _ => {}
        }
        Ok(pages)
    }

    #[cfg(test)]
    fn component_catalog(
        &self,
        product: &ProductConfig,
        language: ApiLanguage,
        component: &ComponentConfig,
    ) -> Result<DocCatalog> {
        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let temporary = TempDirBuilder::new()
            .prefix("alphal00p-catalog-check-")
            .tempdir_in(target)?;
        self.component_catalog_from(
            product,
            language,
            component,
            ComponentCatalogSource::Generate {
                root: temporary.path(),
                exporter: self.catalog_exporter()?.as_ref(),
            },
        )
    }

    fn component_catalog_from(
        &self,
        product: &ProductConfig,
        language: ApiLanguage,
        component: &ComponentConfig,
        catalogs: ComponentCatalogSource<'_>,
    ) -> Result<DocCatalog> {
        let root = match catalogs {
            ComponentCatalogSource::Generate { root, .. } | ComponentCatalogSource::Reuse(root) => {
                root
            }
        };
        let output = root
            .join(&product.id)
            .join(format!("{}.json", component.id));
        if let ComponentCatalogSource::Generate { exporter, .. } = catalogs {
            fs::create_dir_all(output.parent().context("catalog has no parent")?)?;
            self.export_component_catalog(exporter, product, language, component, &output)?;
        }
        serde_json::from_slice(&fs::read(&output)?)
            .wrap_err_with(|| format!("failed to merge isolated catalog {}", component.id))
    }

    fn export_component_catalog(
        &self,
        exporter: &Path,
        product: &ProductConfig,
        language: ApiLanguage,
        component: &ComponentConfig,
        output: &Path,
    ) -> Result<()> {
        let language = match language {
            ApiLanguage::Rust => "rust",
            ApiLanguage::Python => "python",
            _ => {
                bail!("unsupported component catalog language {language:?}");
            }
        };
        let mut command = Command::new(exporter);
        command.current_dir(&self.root).args([
            "--product",
            &product.id,
            "--product-title",
            &product.title,
            "--component",
            &component.id,
            "--package",
            &component.package,
            "--component-title",
            &format!("{} {}", product.title, component.id),
            "--version",
            &self.component_version(component)?,
            "--language",
            language,
            "--workspace-root",
        ]);
        command.arg(&self.root);
        if let Some(module) = &component.module {
            command.arg("--module").arg(module);
        }
        for feature in &component.features {
            command.arg("--feature").arg(feature);
        }
        if language == "python" {
            let stub = self.python_stub_source(component).wrap_err_with(|| {
                format!(
                    "missing checked-in Python stub docs/api/python/{}.pyi",
                    component.id
                )
            })?;
            command
                .arg("--stub")
                .arg(stub)
                .arg("--source-file")
                .arg(format!("docs/api/python/{}.pyi", component.id));
        }
        command.arg("--output").arg(output);
        let status = Self::status_of_private_executable(&mut command)
            .wrap_err_with(|| format!("failed to launch catalog exporter {}", component.id))?;
        ensure!(
            status.success(),
            "isolated catalog exporter failed for {}",
            component.id
        );
        Ok(())
    }

    /// Borrows the prebuilt exporter or builds a private copy for this catalog pass.
    ///
    /// Cargo refreshes the exporter in the shared target directory on every
    /// build, even when it is up to date, so concurrent runs (parallel tests or
    /// builders) must not execute that binary directly. Building and copying
    /// happen under an exclusive lock on the target directory; the caller
    /// executes the copy after the lock is released. The copy is removed when
    /// the returned path drops.
    fn catalog_exporter(&self) -> Result<CatalogExporter<'_>> {
        if let Some(path) = self.prebuilt_catalog_exporter.as_deref() {
            return Ok(CatalogExporter::Prebuilt(path));
        }

        let target = env::var_os("CARGO_TARGET_DIR").map_or_else(
            || self.root.join("target"),
            |directory| self.root.join(directory),
        );
        fs::create_dir_all(&target)?;
        let lock_path = target.join("alphal00p-docs-catalogs.lock");
        let lock = File::options()
            .create(true)
            .truncate(false)
            .write(true)
            .open(&lock_path)
            .wrap_err_with(|| format!("failed to open exporter lock {}", lock_path.display()))?;
        lock.lock()
            .wrap_err_with(|| format!("failed to lock exporter {}", lock_path.display()))?;
        let mut command = Command::new(env::var_os("CARGO").unwrap_or_else(|| "cargo".into()));
        command.current_dir(&self.root).args([
            "build",
            "--locked",
            "--quiet",
            "--message-format=json-render-diagnostics",
        ]);
        if let Some(profile) = env::var_os("ALPHAL00P_DOCS_CARGO_PROFILE") {
            command.arg("--profile").arg(profile);
        }
        let build = command
            .args([
                "-p",
                "alphal00p-docs-catalogs",
                "--bin",
                "alphal00p-docs-catalogs",
            ])
            .stderr(Stdio::inherit())
            .output()
            .wrap_err("failed to launch the catalog exporter build")?;
        ensure!(build.status.success(), "the catalog exporter build failed");
        let executable = String::from_utf8(build.stdout)?
            .lines()
            .filter_map(|line| serde_json::from_str::<Value>(line).ok())
            .filter(|message| {
                message["reason"] == "compiler-artifact"
                    && message["target"]["name"] == "alphal00p-docs-catalogs"
            })
            .find_map(|message| message["executable"].as_str().map(PathBuf::from))
            .context("Cargo reported no catalog exporter executable")?;
        let private = executable
            .parent()
            .context("catalog exporter has no parent directory")?
            .join("alphal00p-docs-catalogs-exec");
        fs::create_dir_all(&private)?;
        // Close the temporary file before copying so that no writable handle remains.
        let copy = TempDirBuilder::new()
            .prefix("alphal00p-docs-catalogs-")
            .tempfile_in(&private)?
            .into_temp_path();
        fs::copy(&executable, &copy).wrap_err_with(|| {
            format!("failed to copy catalog exporter {}", executable.display())
        })?;
        drop(lock);
        Ok(CatalogExporter::Private(copy))
    }

    /// Runs a freshly written private executable.
    ///
    /// A concurrent fork in this process can briefly inherit the descriptor that
    /// wrote the copy, so the kernel may report the file as busy for a moment.
    fn status_of_private_executable(command: &mut Command) -> Result<ExitStatus, IoError> {
        let mut attempts = 0;
        loop {
            match command.status() {
                Err(error) if error.kind() == ErrorKind::ExecutableFileBusy && attempts < 50 => {
                    attempts += 1;
                    thread::sleep(Duration::from_millis(10));
                }
                result => return result,
            }
        }
    }

    fn catalog_reference_typst(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
    ) -> Result<String> {
        let mut rendered = String::from(
            "= Python API reference <supported-api-catalog>\n\
             The supported Python packages available in this version are listed below. The HTML manual provides a separate page for every public class, function, and constant; this printable edition keeps a compact inventory. Rust APIs use canonical Rustdoc in the HTML manual.\n",
        );
        for component in &product.python_components {
            // Everything beyond this boundary consumes the neutral catalog
            // artifact. In particular, no PyO3 inventory is ever linked into
            // the renderer process: each isolated exporter has already emitted
            // its checked stub, and the per-component adapter has serialized it.
            let path = site.join("catalogs").join(format!("{}.json", component.id));
            let catalog = serde_json::from_slice::<DocCatalog>(&fs::read(&path)?)
                .wrap_err_with(|| format!("failed to merge {}", path.display()))?;
            rendered.push_str(&format!("\n== #raw(\"{}\")\n", typst_string(&component.id)));
            append_scope_typst(
                &catalog,
                &catalog.root,
                &mut Vec::new(),
                &metadata.git_commit,
                &mut rendered,
            );
        }
        Ok(rendered)
    }

    fn render_typst(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
        dependency_output: Option<&Path>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let work = TempDirBuilder::new()
            .prefix("alphal00p-typst-")
            .tempdir_in(target)?;
        let source = product.source.to_string_lossy().replace('\\', "/");
        let title = typst_string(&product.title);
        let provenance = provenance_typst(metadata);
        let catalog_reference = self.catalog_reference_typst(product, metadata, site)?;
        let (gamma_reference, vakint_reference) = self.generated_references()?;
        let generated_reference =
            generated_reference_typst(&product.id, &gamma_reference, &vakint_reference);
        let mut page_imports = String::new();
        let mut page_documents = String::new();
        for (index, page) in product.pages.iter().enumerate() {
            let page_source = page.source.to_string_lossy().replace('\\', "/");
            let page_title = typst_string(&format!("{} · {}", product.title, page.title));
            page_imports.push_str(&format!("#import \"/{page_source}\" as chapter{index}\n"));
            page_documents.push_str(&format!(
                "#document(\"{}index.html\", format: \"html\", title: [{page_title}])[#chapter{index}.{}]\n",
                page.route, page.symbol
            ));
        }
        let mut document_sections = vec!["#manual", "#catalog-reference"];
        if !generated_reference.is_empty() {
            document_sections.push("#generated-reference");
        }
        document_sections.push("#provenance");
        let document_body = document_sections.join(" #pagebreak() ");
        let wrapper = format!(
            "#import \"/{source}\": manual\n\
             {page_imports}\
             #let catalog-reference = [{catalog_reference}]\n\
             #let generated-reference = [{generated_reference}]\n\
             #let provenance = [{provenance}]\n\
             {page_documents}\
             #document(\"manual.pdf\", title: [{title}])[{document_body}]\n"
        );
        let bundle = work.path().join("bundle");
        let metadata_json = serde_json::to_string(metadata)?;
        renderer.render(TypstRenderJob {
            key: product.id.clone(),
            label: product.id.clone(),
            wrapper,
            inputs: vec![
                ("metadata".to_owned(), metadata_json),
                ("git-commit".to_owned(), metadata.git_commit.clone()),
                (
                    "channel".to_owned(),
                    match metadata.channel {
                        BuildChannel::Latest => "latest",
                        BuildChannel::Snapshot => "snapshot",
                    }
                    .to_owned(),
                ),
                (
                    "snapshot-tag".to_owned(),
                    metadata.snapshot_tag.unwrap_or_default().to_owned(),
                ),
            ],
            timestamp: i64::try_from(metadata.git_timestamp)
                .context("documented commit timestamp exceeds Typst's supported range")?,
            output: bundle.clone(),
            dependency_file: dependency_output
                .map(|directory| directory.join(format!("{}.deps", product.id))),
        })?;
        ensure!(
            bundle.join("index.html").is_file(),
            "Typst emitted no index.html"
        );
        ensure!(
            bundle.join("manual.pdf").is_file(),
            "Typst emitted no manual.pdf"
        );
        for page in &product.pages {
            ensure!(
                bundle.join(&page.route).join("index.html").is_file(),
                "Typst emitted no page {} for {}",
                page.route,
                product.id
            );
        }
        copy_tree(&bundle, site)
    }

    fn build_rustdoc(
        &self,
        product: &ProductConfig,
        site: &Path,
        persistent_target_root: Option<&Path>,
        cache_mode: RustdocCacheMode,
    ) -> Result<()> {
        ensure!(
            cache_mode == RustdocCacheMode::Disabled || persistent_target_root.is_some(),
            "Rustdoc caching requires a persistent target"
        );
        let prebuilt = env::var_os("ALPHAL00P_DOCS_PREBUILT_RUSTDOC")
            .filter(|v| !v.is_empty())
            .is_some();
        let target_root = self.root.join("target");
        fs::create_dir_all(&target_root)?;
        let temporary_target;
        let target = if prebuilt {
            ensure!(
                cache_mode == RustdocCacheMode::Disabled,
                "prebuilt Rustdoc requires a read-only target"
            );
            persistent_target_root
                .context("prebuilt Rustdoc requires a target root")?
                .join(&product.id)
        } else if let Some(root) = persistent_target_root {
            // Share Cargo's compiled artifacts across products and watch
            // generations. The Rustdoc output itself is cleared per product so
            // each published sidecar contains only that product's root crates.
            prepare_persistent_rustdoc_target(&self.root, root)?
        } else {
            temporary_target = TempDirBuilder::new()
                .prefix(&format!("alphal00p-rustdoc-{}-", product.id))
                .tempdir_in(target_root)?;
            temporary_target.path().to_path_buf()
        };
        let rustdoc = if prebuilt {
            target.clone()
        } else {
            target.join("doc")
        };
        let cache = prepare_persistent_rustdoc_cache(cache_mode, &target)?
            .map(|cache| cache.join(&product.id));
        let cached = cache.as_ref().filter(|cache| {
            cache_mode == RustdocCacheMode::Reuse && rustdoc_tree_complete(product, cache)
        });
        let rustdoc_source = if prebuilt {
            ensure!(
                rustdoc_tree_complete(product, &rustdoc),
                "prebuilt Rustdoc sidecar is incomplete for {}",
                product.id
            );
            rustdoc
        } else if let Some(cache) = cached {
            eprintln!("reusing cached Rustdoc for {}", product.id);
            cache.clone()
        } else {
            if cache_mode == RustdocCacheMode::Reuse {
                eprintln!(
                    "cached Rustdoc for {} is unavailable; regenerating it",
                    product.id
                );
            }
            if persistent_target_root.is_some() {
                clear_persistent_rustdoc_output(&target)?;
            }
            let rustdoc_css = self.root.join("docs/assets/rustdoc.css");
            let rustdoc_before_content = target.join("alphal00p-rustdoc-before-content.html");
            fs::write(
                &rustdoc_before_content,
                format!(
                    "<nav class=\"alphal00p-rustdoc-bar\" aria-label=\"αLoop documentation\"><span>{} · Rust API</span></nav>",
                    escape_html(&product.title),
                ),
            )?;
            let mut rustdoc_flags = env::var("CARGO_ENCODED_RUSTDOCFLAGS")
                .ok()
                .filter(|flags| !flags.is_empty())
                .map(|flags| flags.split('\x1f').map(str::to_owned).collect::<Vec<_>>())
                .or_else(|| {
                    env::var("RUSTDOCFLAGS").ok().map(|flags| {
                        flags
                            .split_whitespace()
                            .map(str::to_owned)
                            .collect::<Vec<_>>()
                    })
                })
                .unwrap_or_default();
            ensure!(
                !rustdoc_flags.iter().any(|flag| {
                    flag == "--extend-css"
                        || flag.starts_with("--extend-css=")
                        || flag.starts_with("-e") && !flag.starts_with("--")
                }),
                "the documentation builder supplies --extend-css; remove it from inherited Rustdoc flags"
            );
            rustdoc_flags.extend(STRICT_RUSTDOC_FLAGS.split_whitespace().map(str::to_owned));
            rustdoc_flags.extend([
                "--extend-css".to_owned(),
                rustdoc_css.to_string_lossy().into_owned(),
                "--html-before-content".to_owned(),
                rustdoc_before_content.to_string_lossy().into_owned(),
            ]);
            let rustdoc_flags = rustdoc_flags.join("\x1f");
            for component in &product.rust_components {
                let mut command = Command::new("cargo");
                command
                    .current_dir(&self.root)
                    .env("CARGO_TARGET_DIR", &target)
                    .env_remove("RUSTDOCFLAGS")
                    .env("CARGO_ENCODED_RUSTDOCFLAGS", &rustdoc_flags)
                    .args(["doc", "--locked", "--no-deps", "--no-default-features"]);
                if let Some(profile) = env::var_os("ALPHAL00P_DOCS_CARGO_PROFILE") {
                    command.arg("--profile").arg(profile);
                }
                command.args(["-p", &component.package]);
                if !component.features.is_empty() {
                    command.args(["--features", &component.features.join(",")]);
                }
                let status = command.status().wrap_err_with(|| {
                    format!("failed to launch rustdoc for {}", component.package)
                })?;
                ensure!(status.success(), "rustdoc failed for {}", component.package);
            }
            ensure!(
                rustdoc_tree_complete(product, &rustdoc),
                "Rustdoc emitted an incomplete sidecar for {}",
                product.id
            );
            if let Some(cache) = &cache {
                replace_cached_tree(&rustdoc, cache)?;
                cache.clone()
            } else {
                rustdoc.clone()
            }
        };

        let mut packages = String::new();
        for component in &product.rust_components {
            let crate_name = component.package.replace('-', "_");
            ensure!(
                rustdoc_source
                    .join(&crate_name)
                    .join("index.html")
                    .is_file(),
                "rustdoc emitted no crate index for {}",
                component.package
            );
            packages.push_str(&format!(
                "<li><a href=\"reference/rust/{crate_name}/index.html\"><code>{}</code></a></li>",
                escape_html(&component.package)
            ));
        }

        let destination = site.join("reference/rust");
        copy_tree(&rustdoc_source, &destination)?;
        // Rustdoc's settings and help redirects target this sidecar root. The
        // authored Rust API landing page replaces this marker below.
        fs::write(destination.join("index.html"), b"")?;
        // Whole-site validation repairs unresolved inherited Rustdoc paths. Do
        // the same repair before immutable snapshots are compared, otherwise
        // the first published tree is normalized only after it is copied while
        // a repeat build is compared in its fresh, unnormalized form.
        self.validate_generated_links_in_roots(site, true, &[destination.as_path()], None)?;
        fs::write(
            destination.join("index.html"),
            reference_page(
                &product.title,
                "Rust API",
                &format!(
                    "<p>Choose a crate to browse its complete Rust API.</p><ul>{packages}</ul>"
                ),
            ),
        )?;
        Ok(())
    }

    fn write_python_reference(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
    ) -> Result<Vec<SitePage>> {
        let destination = site.join("reference/python");
        fs::create_dir_all(&destination)?;
        let mut cards = String::new();
        let mut pages = Vec::new();
        for component in &product.python_components {
            let stub = self.python_stub_source(component);
            let stub_name = format!("{}.pyi", component.id);
            if let Some(path) = stub {
                let text = fs::read_to_string(&path)
                    .wrap_err_with(|| format!("failed to read {}", path.display()))?;
                fs::write(destination.join(&stub_name), &text)?;
            } else {
                let module = component.module.as_deref().unwrap_or(&component.package);
                let text = format!("# Python interface for {module}\n");
                fs::write(destination.join(&stub_name), &text)?;
            }
            let catalog_path = site.join("catalogs").join(format!("{}.json", component.id));
            let catalog = serde_json::from_slice::<DocCatalog>(&fs::read(&catalog_path)?)
                .wrap_err_with(|| format!("failed to parse {}", catalog_path.display()))?;
            catalog.validate()?;
            let module = python_display_module(component);
            let routes = python_item_routes(&catalog);
            ensure!(
                routes.values().collect::<BTreeSet<_>>().len() == routes.len(),
                "duplicate Python reference route for {}",
                component.id
            );
            let export_count = routes.len();
            cards.push_str(&format!(
                "<article class=\"api-component-card\"><h2><a href=\"reference/python/{}/\"><code>{}</code></a></h2><p>{} · version {}</p>{}</article>",
                escape_html(&component.id),
                escape_html(module),
                counted(export_count, "documented export"),
                escape_html(&self.component_version(component)?),
                catalog
                    .root
                    .summary
                    .as_deref()
                    .map(|summary| format!("<p>{}</p>", escape_html(summary)))
                    .unwrap_or_default(),
            ));
            let component_page = destination.join(&component.id);
            fs::create_dir_all(&component_page)?;
            fs::write(
                component_page.join("index.html"),
                reference_page(
                    &product.title,
                    &format!("{} Python API", module),
                    &render_python_catalog_for_module(
                        &catalog,
                        module,
                        &stub_name,
                        &metadata.git_commit,
                    ),
                ),
            )?;
            let supported_items = catalog_surface_items(&catalog.root, true);
            for (index, (path, item)) in supported_items.iter().enumerate() {
                let anchor = api_item_anchor(path, item);
                let route = routes
                    .get(&anchor)
                    .with_context(|| format!("missing Python route for {anchor}"))?;
                let item_page = site.join(route);
                fs::create_dir_all(&item_page)?;
                fs::write(
                    item_page.join("index.html"),
                    reference_page(
                        &product.title,
                        &item.name,
                        &render_python_item_page(
                            &catalog,
                            module,
                            (path, item),
                            &stub_name,
                            &metadata.git_commit,
                            &routes,
                            (
                                index.checked_sub(1).and_then(|previous| {
                                    supported_items.get(previous).map(|(path, item)| {
                                        (
                                            item.name.as_str(),
                                            routes[&api_item_anchor(path, item)].as_str(),
                                        )
                                    })
                                }),
                                supported_items.get(index + 1).map(|(path, item)| {
                                    (
                                        item.name.as_str(),
                                        routes[&api_item_anchor(path, item)].as_str(),
                                    )
                                }),
                            ),
                        ),
                    ),
                )?;
                pages.push(SitePage::new(
                    route.clone(),
                    format!("{}.{}", module, item.name),
                    "Python API",
                ));
            }
        }
        fs::write(
            destination.join("index.html"),
            reference_page(
                &product.title,
                "Python API",
                &format!(
                    "<p>Choose a Python module to browse classes, functions, signatures, parameters, examples, and feature requirements. Type-checker <code>.pyi</code> files are also available for download.</p><nav class=\"reference-guide-links\" aria-label=\"Related Python documentation\"><a href=\"reference/interfaces/\">Python interface guide</a></nav><div class=\"api-component-grid\">{cards}</div>"
                ),
            ),
        )?;
        Ok(pages)
    }

    fn write_rust_reference_with_availability(
        &self,
        product: &ProductConfig,
        site: &Path,
        rustdoc_available: bool,
    ) -> Result<()> {
        let destination = site.join("reference/rust");
        let supported = destination.join("supported");
        fs::create_dir_all(&supported)?;
        let mut cards = String::new();
        for component in &product.rust_components {
            let catalog_path = site.join("catalogs").join(format!("{}.json", component.id));
            let catalog = serde_json::from_slice::<DocCatalog>(&fs::read(&catalog_path)?)
                .wrap_err_with(|| format!("failed to parse {}", catalog_path.display()))?;
            catalog.validate()?;
            let crate_name = component.package.replace('-', "_");
            let features = if component.features.is_empty() {
                "no optional features".to_owned()
            } else {
                component
                    .features
                    .iter()
                    .map(|feature| format!("<code>{}</code>", escape_html(feature)))
                    .collect::<Vec<_>>()
                    .join(", ")
            };
            let rustdoc_link = if rustdoc_available {
                format!(
                    "<a class=\"portal-text-link\" href=\"reference/rust/{crate_name}/\">Open canonical Rustdoc <span aria-hidden=\"true\">→</span></a>"
                )
            } else {
                "<p class=\"reference-missing\">Rustdoc was skipped for this preview build.</p>"
                    .to_owned()
            };
            cards.push_str(&format!(
                "<article class=\"api-component-card rustdoc-card\"><h2><code>{}</code></h2><p>Version {} · {}</p><p>{}</p><p><strong>Documented features:</strong> {features}</p>{rustdoc_link}</article>",
                escape_html(&component.package),
                escape_html(&self.component_version(component)?),
                escape_html(&component.kind),
                escape_html(&catalog.root.summary.clone().unwrap_or_else(|| {
                    format!("Rust API documentation for {}.", component.id)
                })),
            ));
            let component_page = supported.join(&component.id);
            fs::create_dir_all(&component_page)?;
            fs::write(
                component_page.join("index.html"),
                generated_reference_redirect(
                    &product.title,
                    &if rustdoc_available {
                        format!("../../{crate_name}/")
                    } else {
                        "../../".to_owned()
                    },
                    &format!("{} Rustdoc", component.package),
                ),
            )?;
        }
        fs::write(
            destination.join("index.html"),
            reference_page(
                &product.title,
                "Rust API",
                &format!(
                    "<p>Rustdoc is the canonical Rust API reference.</p><p>Use the authored interface guide for product-level boundaries and choose a crate below when you need item-level detail. Presence in Rustdoc describes the compiled public surface; it is not by itself a compatibility promise.</p><nav class=\"reference-guide-links\" aria-label=\"Related Rust documentation\"><a href=\"reference/interfaces/\">Understand the Rust interfaces</a><a href=\"quickstart/rust/\">{}</a></nav><div class=\"api-component-grid\">{cards}</div>",
                    escape_html(&interface_guide_title(&product.title, "rust")),
                ),
            ),
        )?;
        Ok(())
    }

    fn write_reference_hub(&self, product: &ProductConfig, site: &Path) -> Result<()> {
        let mut cards = product
            .pages
            .iter()
            .find(|page| page.route == "reference/interfaces/")
            .map(|page| {
                format!(
                    "<article class=\"reference-hub-card\"><h2><a href=\"{}\">{}</a></h2><p>{}</p></article>",
                    escape_html(&page.route),
                    escape_html(&page.title),
                    escape_html(&page.summary),
                )
            })
            .unwrap_or_default();
        cards.push_str(&format!(
            "<article class=\"reference-hub-card\"><h2><a href=\"reference/rust/\">Rust API</a></h2><p>{}: types, traits, and functions in Rustdoc.</p></article><article class=\"reference-hub-card\"><h2><a href=\"reference/python/\">Python API</a></h2><p>{}: classes, functions, and constants, with type-checker stubs.</p></article>",
            counted(product.rust_components.len(), "crate"),
            counted(product.python_components.len(), "module"),
        ));
        let has_typst = product
            .pages
            .iter()
            .any(|page| page.route == "reference/typst/");
        if has_typst {
            cards.push_str("<article class=\"reference-hub-card\"><h2><a href=\"reference/typst/\">Typst API</a></h2><p>Package exports grouped by graph construction, layout, drawing, domain templates, and subgraph operations.</p></article>");
        }
        if let Some(supplemental) = supplemental_reference(&product.id) {
            cards.push_str(&format!(
                "<article class=\"reference-hub-card\"><h2><a href=\"{}\">{}</a></h2><p>{}</p></article>",
                supplemental.route,
                escape_html(supplemental.title),
                escape_html(supplemental.summary),
            ));
        }
        let destination = site.join("reference");
        fs::create_dir_all(&destination)?;
        let mut interface_shapes = vec!["native Rustdoc for crates"];
        if !product.python_components.is_empty() {
            interface_shapes.push("class, function, and constant pages for Python");
        }
        if has_typst {
            interface_shapes.push("focused function and module pages for Typst");
        }
        if product.id == "gammaloop" {
            interface_shapes.push("manpage-style command pages for the CLI");
        }
        fs::write(
            destination.join("index.html"),
            reference_page(
                &product.title,
                "Reference",
                &format!(
                    "<p>Choose the reference shaped for the interface you use: {}. Authored guides connect those exact interfaces to complete workflows.</p><div class=\"reference-hub-grid\">{cards}</div>",
                    interface_shapes.join("; "),
                ),
            ),
        )?;
        Ok(())
    }

    fn python_stub_source(&self, component: &ComponentConfig) -> Option<PathBuf> {
        let checked_in = self
            .api_root
            .join("python")
            .join(format!("{}.pyi", component.id));
        if checked_in.is_file() {
            return Some(checked_in);
        }
        if component.package == "linnet" {
            let path = self
                .root
                .join("crates/linnet-py/python/symbolica/community/graph/__init__.pyi");
            if path.is_file() {
                return Some(path);
            }
        }
        None
    }

    fn write_rustdoc_placeholder(&self, product: &ProductConfig, site: &Path) -> Result<()> {
        let destination = site.join("reference/rust");
        fs::create_dir_all(&destination)?;
        let packages = product
            .rust_components
            .iter()
            .map(|component| format!("<li><code>{}</code></li>", escape_html(&component.package)))
            .collect::<String>();
        fs::write(
            destination.join("index.html"),
            reference_page(
                &product.title,
                "Rust API",
                &format!(
                    "<p>Rustdoc generation was skipped for this build.</p><ul>{packages}</ul>"
                ),
            ),
        )?;
        Ok(())
    }

    fn write_fallback_page(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
    ) -> Result<()> {
        for page in &product.pages {
            let destination = site.join(&page.route).join("index.html");
            if page.route.is_empty() || destination.is_file() {
                continue;
            }
            let published = format!("{PUBLISHED_DOCS_ROOT}{}{}", metadata.route, page.route);
            let body = format!(
                "<p>{}</p><p><a href=\"{}\">Read the published page</a></p>",
                escape_html(&page.summary),
                escape_html(&published),
            );
            fs::create_dir_all(site.join(&page.route))?;
            fs::write(
                destination,
                reference_page(&product.title, &page.title, &body),
            )?;
        }
        let versions = metadata
            .components
            .iter()
            .map(|component| {
                format!(
                    "<li><code>{}</code> {}</li>",
                    escape_html(component.package),
                    escape_html(&component.version)
                )
            })
            .collect::<String>();
        fs::write(
            site.join("index.html"),
            format!(
                "<!doctype html><html><head><meta charset=\"utf-8\"><title>{}</title></head><body><main><h1>{}</h1><p>{}</p><ul>{versions}</ul></main></body></html>",
                escape_html(&product.title),
                escape_html(&product.title),
                escape_html(&product.tagline),
            ),
        )?;
        Ok(())
    }

    fn decorate_site_pages_with_generated(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
        scope: BuildScope,
        generated_pages: &[SitePage],
        reused_reference_pages: bool,
    ) -> Result<()> {
        let mut pages = product_site_pages(product);
        pages.retain(|page| site.join(&page.route).join("index.html").is_file());

        for (index, page) in pages.iter().enumerate() {
            let authored = product
                .pages
                .iter()
                .any(|authored| authored.route == page.route);
            if reused_reference_pages && page.route.starts_with("reference/") && !authored {
                continue;
            }
            self.decorate_html_page(
                product,
                metadata,
                site,
                page,
                (
                    index
                        .checked_sub(1)
                        .and_then(|previous| pages.get(previous)),
                    pages.get(index + 1),
                ),
                (scope, generated_pages),
            )?;
            if let Some(authored) = product
                .pages
                .iter()
                .find(|authored| authored.route == page.route)
            {
                for alias in &authored.aliases {
                    let directory = site.join(alias);
                    fs::create_dir_all(&directory)?;
                    let target = format!("{}{}", page_root_prefix(alias), authored.route);
                    fs::write(
                        directory.join("index.html"),
                        generated_reference_redirect(&product.title, &target, &authored.title),
                    )?;
                }
            }
        }
        if !reused_reference_pages {
            for page in generated_pages {
                if !site.join(&page.route).join("index.html").is_file() {
                    continue;
                }
                self.decorate_html_page(
                    product,
                    metadata,
                    site,
                    page,
                    (None, None),
                    (scope, generated_pages),
                )?;
            }
        }
        Ok(())
    }

    fn decorate_html_page(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        site: &Path,
        page: &SitePage,
        siblings: (Option<&SitePage>, Option<&SitePage>),
        context: (BuildScope, &[SitePage]),
    ) -> Result<()> {
        let (previous, next) = siblings;
        let (scope, generated_pages) = context;
        let path = site.join(&page.route).join("index.html");
        let source = fs::read_to_string(&path)?;
        let mut body = extract_html_body(&source)?.to_owned();
        // Typst's inline frames carry Linnest's inspection protocol as SVG
        // links. The drawing owner turns these into accessible controls before
        // document navigation and link validation see the page. Each frame's
        // content-hashed glyph and clip IDs are then scoped to the frame, so
        // frames sharing glyphs neither duplicate IDs nor resolve `<use>`
        // references into another, possibly hidden, figure. Markup inside
        // scripts and comments is not a frame.
        let ranges = svg_ids::inline_svg_frames(&body);
        let frames = ranges
            .iter()
            .map(|range| {
                linnest::svg::Scene::interactive_svg(&body[range.clone()])
                    .map(|frame| (range.clone(), frame))
                    .map_err(|error| eyre::eyre!("{}: {error}", path.display()))
            })
            .collect::<Result<Vec<_>>>()?;
        let frames = svg_ids::scope_inline_svg_ids(&body, frames);
        for (range, frame) in ranges.into_iter().zip(frames).rev() {
            body.replace_range(range, &frame);
        }
        body = body.replace("<nav><a href=\"../../\">Documentation home</a></nav>", "");
        promote_heading_hierarchy(&mut body);
        if page.route.starts_with("version-history/") {
            body = omit_empty_release_headings(&body)?;
        }
        if page.route.is_empty() {
            body = format!("{}{body}", product_hero(product));
        }
        let docs_root = page_root_prefix(&page.route);
        body = rewrite_page_links(&body, &docs_root)?;
        if scope == BuildScope::ProductPreview {
            body = self.rewrite_product_preview_links(&body, metadata, page)?;
        }
        body = typst_syntax_classes(&body);
        let invalid_parameter =
            Regex::new(r#"(?s)<p>(?P<heading><h5\b[^>]*>.*?</h5>)(?P<details>.*?)</p>"#)?;
        body = invalid_parameter
            .replace_all(&body, |captures: &regex::Captures<'_>| {
                let heading = captures
                    .name("heading")
                    .expect("Tidy parameter heading")
                    .as_str();
                let details = captures
                    .name("details")
                    .expect("Tidy parameter details")
                    .as_str();
                if details.trim().is_empty() {
                    heading.to_owned()
                } else {
                    format!("{heading}<p>{details}</p>")
                }
            })
            .into_owned();
        body = inject_heading_ids(&body)?.0;
        if let Some((reference_heading, reference_scope)) = match page.route.as_str() {
            "reference/typst/graph/" => Some(("graph", Some("graph"))),
            "reference/typst/layout/" | "reference/typst/drawing/" => Some(("reference", None)),
            "reference/typst/subgraph/" => Some(("subgraph", Some("subgraph"))),
            _ => None,
        } {
            let marker = format!("<h2 id=\"{reference_heading}\">");
            if let Some(reference_start) = body.find(&marker) {
                if let Some(reference_scope) = reference_scope {
                    let symbol_heading = Regex::new(r#"<h3 id=\"[^\"]+\">(?P<title>[^<]+)</h3>"#)?;
                    let qualified = symbol_heading
                        .replace_all(
                            &body[reference_start..],
                            |captures: &regex::Captures<'_>| {
                                let title = captures
                                    .name("title")
                                    .expect("Tidy symbol heading")
                                    .as_str();
                                let symbol = decode_html_text(title);
                                format!(
                                    "<h3 id=\"{reference_scope}.{}\">{title}</h3>",
                                    escape_html(&symbol),
                                )
                            },
                        )
                        .into_owned();
                    body.replace_range(reference_start.., &qualified);
                }
                let wrapper = format!("<div>{marker}");
                body = body.replacen(
                    &wrapper,
                    &format!("<div class=\"typst-api-module\">{marker}"),
                    1,
                );
            }
        }
        if page.route == "reference/typst/layout/" {
            body = body
                .replace("<h3 id=\"layouts-layout\">", "<h3 id=\"layouts.layout\">")
                .replace(
                    "<h3 id=\"layouts-sequence\">",
                    "<h3 id=\"layouts.sequence\">",
                );
        }
        let (body, headings) = inject_heading_ids(&body)?;
        let dense_reference = matches!(page.group.as_str(), "Python API" | "CLI reference");
        let toc_headings = headings
            .iter()
            .filter(|heading| heading.level == 2 || heading.level == 3 && !dense_reference)
            .collect::<Vec<_>>();
        let first_toc_heading = toc_headings
            .first()
            .copied()
            .filter(|_| toc_headings.len() >= 3 || dense_reference);
        let toc = if first_toc_heading.is_some() {
            toc_headings
                .iter()
                .map(|heading| {
                    format!(
                        "<a class=\"toc-link\" data-level=\"{}\" href=\"#{}\">{}</a>",
                        heading.level,
                        escape_html(&heading.id),
                        escape_html(&heading.title)
                    )
                })
                .collect::<String>()
        } else {
            String::new()
        };
        let body = match first_toc_heading {
            Some(first) => insert_inline_outline(
                body,
                first,
                &format!(
                    "<details class=\"docs-inline-toc\"><summary>On this page</summary><nav aria-label=\"On this page\">{toc}</nav></details>"
                ),
            ),
            None => body,
        };
        let sidebar =
            self.site_sidebar(product, metadata, page, &docs_root, scope, generated_pages);
        let page_navigation = render_page_navigation(previous, next, &docs_root);
        let product_root = if docs_root.is_empty() {
            "./"
        } else {
            &docs_root
        };
        let portal = if scope == BuildScope::ProductPreview {
            format!("{PUBLISHED_DOCS_ROOT}/")
        } else {
            match metadata.channel {
                BuildChannel::Latest => format!("{docs_root}../../../"),
                BuildChannel::Snapshot => format!("{docs_root}../../../../"),
            }
        };
        let version = match metadata.channel {
            BuildChannel::Latest => "latest".to_owned(),
            BuildChannel::Snapshot => {
                format!("snapshot {}", metadata.snapshot_tag.unwrap_or("unknown"))
            }
        };
        let search_root = if scope == BuildScope::FullSite {
            portal.as_str()
        } else {
            product_root
        };
        let source_path = product
            .pages
            .iter()
            .find(|candidate| candidate.route == page.route)
            .map(|candidate| candidate.source.clone())
            .or_else(|| {
                product
                    .python_components
                    .iter()
                    .find(|component| {
                        page.route
                            .starts_with(&format!("reference/python/{}/", component.id))
                    })
                    .map(|component| PathBuf::from(format!("docs/api/python/{}.pyi", component.id)))
            })
            .unwrap_or_else(|| match (product.id.as_str(), page.route.as_str()) {
                ("gammaloop", route) if route.starts_with("reference/cli/settings/runtime/") => {
                    PathBuf::from("crates/gammalooprs/src/settings/mod.rs")
                }
                ("gammaloop", route) if route.starts_with("reference/cli/settings/") => {
                    PathBuf::from("crates/gammaloop-api/src/lib.rs")
                }
                ("gammaloop", route) if route.starts_with("reference/cli/") => {
                    PathBuf::from("crates/gammaloop-api/src/commands/mod.rs")
                }
                ("vakint", "reference/topologies/") => {
                    PathBuf::from("crates/vakint/src/topologies.rs")
                }
                _ => PathBuf::from("docs/products/registry.toml"),
            });
        let source_url = format!(
            "https://github.com/alphal00p/gammaloop/blob/{}/{}",
            metadata.git_commit,
            source_path.to_string_lossy().replace('\\', "/")
        );
        let documented_route = format!("{}{}", metadata.route, page.route);
        let issue_url = documentation_issue_url(
            &format!("{}: {}", product.title, page.title),
            &documented_route,
            &metadata.git_commit,
        );
        let source_label = if product.python_components.iter().any(|component| {
            page.route
                .starts_with(&format!("reference/python/{}/", component.id))
        }) {
            "View generated type stub at this revision"
        } else if product.id == "gammaloop" && page.route.starts_with("reference/cli/") {
            "View parser or schema source at this revision"
        } else {
            "View page source at this revision"
        };
        let footer = render_page_footer(
            (&source_url, source_label),
            &issue_url,
            Some(&format!("{docs_root}manual.pdf")),
            &format!(
                "{} · documented revision <code>{}</code>",
                escape_html(&version),
                escape_html(&metadata.git_commit.chars().take(12).collect::<String>()),
            ),
        );
        let toc_markup = if toc.is_empty() {
            String::new()
        } else {
            format!(
                "<aside class=\"docs-toc\" aria-label=\"On this page\"><p class=\"toc-title\">On this page</p>{toc}</aside>"
            )
        };
        let reference_language = if page.route.starts_with("reference/python/") {
            "python"
        } else if page.route.starts_with("reference/typst/") {
            "typst"
        } else if page.route.starts_with("reference/rust/") {
            "rust"
        } else if page.route.starts_with("reference/cli/") {
            "cli"
        } else {
            ""
        };
        // The product root already names the product in its hero and local bar.
        let breadcrumbs =
            render_product_breadcrumbs(product, page, product_root, &docs_root, generated_pages);
        let header = SiteHeader {
            portal_root: &portal,
            assets_root: &format!("{docs_root}assets/"),
        }
        .render();
        let local_navigation =
            SiteHeader::local_navigation(&format!("{} · {version}", product.title));
        let favicon = favicon_links(&format!("{docs_root}assets/"));
        let html = format!(
            "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><meta name=\"description\" content=\"{}\">{favicon}<title>{} · {}</title><script>document.documentElement.classList.add(\"js\")</script><link rel=\"stylesheet\" href=\"{}assets/site.css\"><script defer src=\"{}assets/site.js\"></script></head><body data-reference-language=\"{}\" data-has-toc=\"{}\" data-docs-root=\"{}\" data-search-index=\"{}search-index.json\" data-search-root=\"{}\"><a class=\"skip-link\" href=\"#main-content\">Skip to content</a>{header}{local_navigation}<div class=\"docs-shell\">{sidebar}<main class=\"docs-main\" id=\"main-content\">{breadcrumbs}<article class=\"docs-article\">{body}</article>{page_navigation}{footer}</main>{toc_markup}</div><button class=\"sidebar-backdrop\" type=\"button\" data-sidebar-backdrop aria-label=\"Close navigation\"></button><dialog class=\"search-dialog\" data-search-dialog aria-label=\"Search documentation\"><form class=\"search-form\" method=\"dialog\"><input class=\"search-input\" type=\"search\" data-search-input placeholder=\"Search manuals and notes\" aria-label=\"Search all documentation\"><button class=\"header-button\" type=\"button\" data-search-close>Close</button></form><ul class=\"search-results\" data-search-results></ul></dialog></body></html>",
            escape_html(&format!("{} — {}", product.tagline, page.title)),
            escape_html(&product.title),
            escape_html(&page.title),
            escape_html(&docs_root),
            escape_html(&docs_root),
            escape_html(reference_language),
            if toc.is_empty() { "false" } else { "true" },
            escape_html(&docs_root),
            escape_html(search_root),
            escape_html(search_root),
        );
        let html = if scope == BuildScope::ProductPreview && !site.join("manual.pdf").is_file() {
            let published = format!("{PUBLISHED_DOCS_ROOT}{}", metadata.route);
            let mut html = html.replace(
                &format!("href=\"{docs_root}manual.pdf\""),
                &format!("href=\"{published}manual.pdf\""),
            );
            // Authored section anchors exist only in the typeset chapters.
            for route in product.pages.iter().map(|page| &page.route) {
                if !route.is_empty() {
                    let chapter = format!("href=\"{docs_root}{route}#");
                    if html.contains(&chapter) {
                        html = html.replace(&chapter, &format!("href=\"{published}{route}#"));
                    }
                }
            }
            html
        } else {
            html
        };
        fs::write(path, html)?;
        Ok(())
    }

    fn site_sidebar(
        &self,
        product: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        current: &SitePage,
        docs_root: &str,
        scope: BuildScope,
        generated_pages: &[SitePage],
    ) -> String {
        let mut groups = BTreeMap::<String, Vec<(String, String)>>::new();
        let mut group_order = Vec::new();
        for page in &product.pages {
            let group = if page.group == "Getting started" {
                "Start here"
            } else {
                &page.group
            };
            if !groups.contains_key(group) {
                group_order.push(group.to_owned());
            }
            groups
                .entry(group.to_owned())
                .or_default()
                .push((page.route.clone(), page.title.clone()));
        }
        if !groups.contains_key("Reference") {
            group_order.push("Reference".to_owned());
        }
        let reference = groups.entry("Reference".to_owned()).or_default();
        reference.push(("reference/".to_owned(), "Reference overview".to_owned()));
        reference.push(("reference/python/".to_owned(), "Python API".to_owned()));
        reference.push(("reference/rust/".to_owned(), "Rust API".to_owned()));
        if let Some(supplemental) = supplemental_reference(&product.id) {
            reference.push((supplemental.route.to_owned(), supplemental.title.to_owned()));
        }

        let python_navigation = product
            .python_components
            .iter()
            .find_map(|component| {
                let module_route = format!("reference/python/{}/", component.id);
                current
                    .route
                    .starts_with(&module_route)
                    .then_some((component, module_route))
            })
            .map_or_else(String::new, |(component, module_route)| {
                let module_symbols = generated_pages
                    .iter()
                    .filter(|page| {
                        page.group == "Python API" && page.route.starts_with(&module_route)
                    })
                    .map(|page| {
                        let label = page.route[module_route.len()..]
                            .trim_end_matches('/')
                            .split('/')
                            .map(|segment| segment.strip_suffix("-function").map_or_else(|| segment.to_owned(), |name| format!("{name}()")))
                            .collect::<Vec<_>>()
                            .join(".");
                        format!(
                            "<a class=\"sidebar-link sidebar-python-symbol\" href=\"{}{}\"{}><code>{}</code></a>",
                            escape_html(docs_root),
                            escape_html(&page.route),
                            if page.route == current.route {
                                " aria-current=\"page\""
                            } else {
                                ""
                            },
                            escape_html(&label),
                        )
                    })
                    .collect::<String>();
                let module = python_display_module(component);
                format!(
                    "<nav class=\"sidebar-group sidebar-python-group\" aria-label=\"{} Python symbols\"><p class=\"sidebar-group-title\">{} symbols</p><a class=\"sidebar-link\" href=\"{}{}\"{}>Module overview</a>{module_symbols}</nav>",
                    escape_html(module),
                    escape_html(module),
                    escape_html(docs_root),
                    escape_html(&module_route),
                    if current.route == module_route {
                        " aria-current=\"page\""
                    } else {
                        ""
                    },
                )
            });
        let cli_navigation = if !current.route.starts_with("reference/cli/") {
            String::new()
        } else if current.route.starts_with("reference/cli/settings/") {
            let current_namespace = current
                .title
                .strip_suffix(" settings")
                .filter(|namespace| *namespace != "Settings namespaces");
            let namespace_links = generated_pages
                .iter()
                .filter(|page| {
                    if !page.route.starts_with("reference/cli/settings/")
                        || page.route == "reference/cli/settings/"
                    {
                        return false;
                    }
                    let Some(namespace) = page.title.strip_suffix(" settings") else {
                        return false;
                    };
                    let depth = namespace.matches('.').count();
                    depth == 0
                        || current_namespace.is_some_and(|current| {
                            namespace == current
                                || current.starts_with(&format!("{namespace}."))
                                || namespace.rsplit_once('.').is_some_and(|(parent, _)| {
                                    current == parent || current.starts_with(&format!("{parent}."))
                                })
                        })
                })
                .map(|page| {
                    let namespace = page.title.strip_suffix(" settings").unwrap_or(&page.title);
                    let depth = namespace.matches('.').count().min(4);
                    let ancestor = current_namespace
                        .is_some_and(|current| current.starts_with(&format!("{namespace}.")));
                    format!(
                        "<a class=\"sidebar-link sidebar-context-link{}\" data-depth=\"{depth}\" href=\"{}{}\" aria-label=\"{} settings namespace\"{}><code>{}</code></a>",
                        if ancestor { " is-ancestor" } else { "" },
                        escape_html(docs_root),
                        escape_html(&page.route),
                        escape_html(namespace),
                        if page.route == current.route {
                            " aria-current=\"page\""
                        } else {
                            ""
                        },
                        escape_html(namespace.rsplit('.').next().unwrap_or(namespace)),
                    )
                })
                .collect::<String>();
            format!(
                "<nav class=\"sidebar-group sidebar-context-group\" aria-label=\"GammaLoop settings namespaces\"><p class=\"sidebar-group-title\">Settings namespaces</p><a class=\"sidebar-link\" href=\"{}reference/cli/\">All commands</a><a class=\"sidebar-link\" href=\"{}reference/cli/settings/\"{}>All namespaces</a>{namespace_links}</nav>",
                escape_html(docs_root),
                escape_html(docs_root),
                if current.route == "reference/cli/settings/" {
                    " aria-current=\"page\""
                } else {
                    ""
                },
            )
        } else {
            let current_command = current
                .route
                .starts_with("reference/cli/commands/")
                .then_some(current.title.as_str());
            let command_links = generated_pages
                .iter()
                .filter(|page| page.route.starts_with("reference/cli/commands/"))
                .filter(|page| {
                    let depth = page.title.split_whitespace().count().saturating_sub(1);
                    depth <= 1
                        || current_command.is_some_and(|current| {
                            page.title == current
                                || current.starts_with(&format!("{} ", page.title))
                                || page.title.rsplit_once(' ').is_some_and(|(parent, _)| {
                                    current == parent || current.starts_with(&format!("{parent} "))
                                })
                        })
                })
                .map(|page| {
                    let depth = page.title.split_whitespace().count().saturating_sub(1).min(4);
                    let ancestor = current_command
                        .is_some_and(|current| current.starts_with(&format!("{} ", page.title)));
                    format!(
                        "<a class=\"sidebar-link sidebar-context-link{}\" data-depth=\"{depth}\" href=\"{}{}\" aria-label=\"{} command\"{}><code>{}</code></a>",
                        if ancestor { " is-ancestor" } else { "" },
                        escape_html(docs_root),
                        escape_html(&page.route),
                        escape_html(&page.title),
                        if page.route == current.route {
                            " aria-current=\"page\""
                        } else {
                            ""
                        },
                        escape_html(page.title.rsplit(' ').next().unwrap_or(&page.title)),
                    )
                })
                .collect::<String>();
            format!(
                "<nav class=\"sidebar-group sidebar-context-group\" aria-label=\"GammaLoop command tree\"><p class=\"sidebar-group-title\">Command tree</p><a class=\"sidebar-link\" href=\"{}reference/cli/\">All commands</a><a class=\"sidebar-link\" href=\"{}reference/cli/settings/\">Settings namespaces</a>{command_links}</nav>",
                escape_html(docs_root),
                escape_html(docs_root),
            )
        };
        let mut navigation = String::new();
        for group in group_order {
            let links = groups
                .get(&group)
                .into_iter()
                .flatten()
                .map(|(route, title)| {
                    let href = if route.is_empty() {
                        if docs_root.is_empty() {
                            "./".to_owned()
                        } else {
                            docs_root.to_owned()
                        }
                    } else {
                        format!("{docs_root}{route}")
                    };
                    format!(
                        "<a class=\"sidebar-link\" href=\"{}\"{}>{}</a>",
                        escape_html(&href),
                        if route == &current.route {
                            " aria-current=\"page\""
                        } else if matches!(
                            route.as_str(),
                            "reference/python/" | "reference/rust/" | "reference/cli/"
                        ) && current.route.starts_with(route)
                        {
                            " aria-current=\"location\""
                        } else {
                            ""
                        },
                        escape_html(title)
                    )
                })
                .collect::<String>();
            navigation.push_str(&format!(
                "<section class=\"sidebar-group\">{}{links}</section>",
                if groups
                    .get(&group)
                    .is_some_and(|pages| pages.len() == 1 && pages[0].1 == group)
                {
                    String::new()
                } else {
                    format!(
                        "<p class=\"sidebar-group-title\">{}</p>",
                        escape_html(&group)
                    )
                }
            ));
            if group == "Reference" {
                navigation.push_str(&python_navigation);
                navigation.push_str(&cli_navigation);
            }
        }
        if scope == BuildScope::FullSite && metadata.channel == BuildChannel::Latest {
            let portal = format!("{docs_root}../../../");
            navigation.push_str(&format!(
                "<section class=\"sidebar-group sidebar-developer-group\"><p class=\"sidebar-group-title\">For developers</p><a class=\"sidebar-link\" href=\"{}developers/\">Architecture &amp; engineering notes</a></section>",
                escape_html(&portal),
            ));
        }
        let version = match metadata.channel {
            BuildChannel::Latest => "latest".to_owned(),
            BuildChannel::Snapshot => metadata.snapshot_tag.unwrap_or("unknown").to_owned(),
        };
        let product_options = self.product_options(product, metadata, docs_root, scope);
        format!(
            "<aside class=\"docs-sidebar\" id=\"docs-sidebar\" aria-label=\"{} manual\"><div class=\"sidebar-project\"><select id=\"project-select\" class=\"product-select\" data-product-select aria-label=\"Select project\">{product_options}</select><a class=\"sidebar-version\" href=\"{}version-history/\" title=\"Version history\">{}</a></div>{navigation}<p class=\"sidebar-meta\"><a href=\"{}manual.pdf\">Download PDF</a></p></aside>",
            escape_html(&product.title),
            escape_html(docs_root),
            escape_html(&version),
            escape_html(docs_root),
        )
    }

    fn product_options(
        &self,
        current: &ProductConfig,
        metadata: &SnapshotMetadata<'_>,
        docs_root: &str,
        scope: BuildScope,
    ) -> String {
        self.registry
            .product
            .iter()
            .filter(|product| scope == BuildScope::FullSite || product.id == current.id)
            .map(|product| {
                let route = match metadata.channel {
                    BuildChannel::Latest => {
                        format!("{docs_root}../../{}/latest/", product.id)
                    }
                    BuildChannel::Snapshot => format!(
                        "{docs_root}../../../{}/snapshots/{}/",
                        product.id,
                        metadata.snapshot_tag.unwrap_or_default()
                    ),
                };
                format!(
                    "<option value=\"{}\"{}>{}</option>",
                    escape_html(&route),
                    if product.id == current.id {
                        " selected"
                    } else {
                        ""
                    },
                    escape_html(&product.title)
                )
            })
            .collect()
    }

    fn rewrite_product_preview_links(
        &self,
        body: &str,
        metadata: &SnapshotMetadata<'_>,
        page: &SitePage,
    ) -> Result<String> {
        let attribute = Regex::new(r#"(?P<name>href|src)=\"(?P<target>[^\"]+)\""#)?;
        let page_root = PathBuf::from(metadata.route.trim_start_matches('/')).join(&page.route);
        Ok(attribute
            .replace_all(body, |captures: &regex::Captures<'_>| {
                let name = captures.name("name").expect("attribute name").as_str();
                let target = captures.name("target").expect("attribute target").as_str();
                let local = !target.is_empty()
                    && !target.starts_with('#')
                    && !target.starts_with('/')
                    && !target.starts_with("//")
                    && !target.split(':').next().is_some_and(|scheme| {
                        matches!(scheme, "http" | "https" | "mailto" | "data")
                    });
                if !local {
                    return captures[0].to_owned();
                }

                let suffix_start = target.find(['?', '#']).unwrap_or(target.len());
                let (path, suffix) = target.split_at(suffix_start);
                let Some(resolved) = normalize_repository_path(&page_root.join(path)) else {
                    return captures[0].to_owned();
                };
                let segments = resolved
                    .iter()
                    .filter_map(|segment| segment.to_str())
                    .collect::<Vec<_>>();
                if segments.len() == 3
                    && segments.first() == Some(&"developers")
                    && segments.get(1) == Some(&"architecture")
                {
                    let developer_id = segments[2];
                    if let Some(note) = self
                        .developers
                        .section
                        .iter()
                        .flat_map(|section| &section.note)
                        .find(|note| note.id == developer_id)
                    {
                        let target = format!(
                            "https://github.com/alphal00p/gammaloop/blob/{}/{}{}",
                            metadata.git_commit,
                            note.source.to_string_lossy().replace('\\', "/"),
                            suffix,
                        );
                        return format!("{name}=\"{}\"", escape_html(&target));
                    }
                    return captures[0].to_owned();
                }
                let Some(product_id) = segments
                    .first()
                    .filter(|segment| **segment == "products")
                    .and_then(|_| segments.get(1))
                else {
                    return captures[0].to_owned();
                };
                if *product_id == metadata.product
                    || !self
                        .registry
                        .product
                        .iter()
                        .any(|product| product.id == *product_id)
                {
                    return captures[0].to_owned();
                }

                let resolved = resolved.to_string_lossy().replace('\\', "/");
                let trailing_slash = if path.ends_with('/') && !resolved.ends_with('/') {
                    "/"
                } else {
                    ""
                };
                format!("{name}=\"{PUBLISHED_DOCS_ROOT}/{resolved}{trailing_slash}{suffix}\"")
            })
            .into_owned())
    }

    fn write_search_index(
        &self,
        product: &ProductConfig,
        site: &Path,
        include_rustdoc: bool,
    ) -> Result<()> {
        let mut entries = vec![SearchEntry {
            title: product.title.clone(),
            summary: product.tagline.clone(),
            href: "index.html".to_owned(),
            kind: "product".to_owned(),
            text: String::new(),
        }];
        for page in &product.pages {
            let page_href = if page.route.is_empty() {
                "index.html".to_owned()
            } else {
                page.route.clone()
            };
            let rendered = site.join(&page.route).join("index.html");
            let html = rendered
                .is_file()
                .then(|| {
                    fs::read_to_string(&rendered)
                        .wrap_err_with(|| format!("failed to read {}", rendered.display()))
                })
                .transpose()?;
            entries.push(SearchEntry {
                title: page.title.clone(),
                summary: page.summary.clone(),
                href: page_href.clone(),
                kind: page.group.to_lowercase(),
                text: html
                    .as_deref()
                    .map(rendered_article_search_text)
                    .transpose()?
                    .unwrap_or_default(),
            });
            if let Some(html) = html {
                append_rendered_page_search(product, page, &page_href, &html, &mut entries)?;
            }
        }
        entries.extend(generated_reference_landing_search(
            product,
            site,
            include_rustdoc,
        ));
        for (language, component) in product
            .rust_components
            .iter()
            .map(|component| (ApiLanguage::Rust, component))
            .chain(
                product
                    .python_components
                    .iter()
                    .map(|component| (ApiLanguage::Python, component)),
            )
        {
            if language == ApiLanguage::Rust && !include_rustdoc {
                continue;
            }
            let display_name = python_display_module(component);
            match language {
                ApiLanguage::Rust => entries.push(SearchEntry {
                    title: format!("{} Rustdoc", component.package),
                    summary: format!(
                        "{} crate · version {}",
                        component.kind,
                        self.component_version(component)?
                    ),
                    href: format!("reference/rust/{}/", component.package.replace('-', "_")),
                    kind: "rust-api".to_owned(),
                    text: component.features.join(" "),
                }),
                ApiLanguage::Python => entries.push(SearchEntry {
                    title: format!("{display_name} Python API"),
                    summary: format!(
                        "Supported Python module · version {}",
                        self.component_version(component)?
                    ),
                    href: format!("reference/python/{}/", component.id),
                    kind: "python-api".to_owned(),
                    text: String::new(),
                }),
                _ => {}
            }
            let path = site.join("catalogs").join(format!("{}.json", component.id));
            let catalog = serde_json::from_slice::<DocCatalog>(&fs::read(&path)?)
                .wrap_err_with(|| format!("failed to parse {}", path.display()))?;
            let catalog_display_name = if language == ApiLanguage::Python {
                display_name
            } else {
                &catalog.component.id
            };
            append_catalog_search_with_component_name(
                &catalog,
                &catalog.root,
                catalog_display_name,
                &mut entries,
            );
        }
        match product.id.as_str() {
            "gammaloop" => {
                let (reference, _) = self.generated_references()?;
                let namespaces = cli_setting_namespaces(&reference);
                entries.extend(
                    reference
                        .commands
                        .into_iter()
                        .filter(|command| !command.hidden && !command.generated_help)
                        .map(|command| {
                            let text = command
                                .arguments
                                .iter()
                                .filter(|argument| !argument.hidden)
                                .map(|argument| {
                                    format!(
                                        "{} {} {} {}",
                                        argument.id,
                                        argument
                                            .long
                                            .as_ref()
                                            .map(|name| format!("--{name}"))
                                            .unwrap_or_default(),
                                        argument
                                            .short
                                            .map(|name| format!("-{name}"))
                                            .unwrap_or_default(),
                                        argument.help,
                                    )
                                })
                                .chain(command.aliases.iter().map(|alias| alias.name.clone()))
                                .chain(std::iter::once(command.usage.clone()))
                                .collect::<Vec<_>>()
                                .join(" ");
                            SearchEntry {
                                title: command.path.clone(),
                                summary: compact_help_summary(&command.about),
                                href: cli_command_route(&command.path),
                                kind: "command".to_owned(),
                                text: format!("{} {text}", command.about),
                            }
                        }),
                );
                entries.extend(reference.settings.into_iter().map(|setting| SearchEntry {
                    title: setting.path.clone(),
                    summary: compact_help_summary(&setting.description),
                    href: format!(
                        "{}#{}",
                        cli_setting_namespace_route(cli_setting_namespace(&setting.path)),
                        generated_anchor("setting", &setting.path)
                    ),
                    kind: "setting".to_owned(),
                    text: format!(
                        "{} {} {} {}",
                        setting.description,
                        setting.value_type,
                        setting.possible_values.join(" "),
                        setting
                            .default
                            .as_ref()
                            .map(Value::to_string)
                            .unwrap_or_default(),
                    ),
                }));
                entries.extend(namespaces.into_iter().map(|namespace| SearchEntry {
                    title: format!("{namespace} settings"),
                    summary: "GammaLoop settings namespace".to_owned(),
                    href: cli_setting_namespace_route(&namespace),
                    kind: "settings namespace".to_owned(),
                    text: namespace,
                }));
            }
            "vakint" => {
                let (_, reference) = self.generated_references()?;
                entries.extend(
                    reference
                        .topologies
                        .into_iter()
                        .map(|topology| SearchEntry {
                            title: topology.name.clone(),
                            summary: format!(
                                "{}-loop Vakint topology with {} propagator slots",
                                topology.loops, topology.propagator_slots
                            ),
                            href: format!(
                                "reference/topologies/#{}",
                                generated_anchor("topology", &topology.name)
                            ),
                            kind: "topology".to_owned(),
                            text: String::new(),
                        }),
                );
                entries.extend(
                    reference
                        .dependencies
                        .into_iter()
                        .map(|dependency| SearchEntry {
                            title: dependency.name,
                            summary: format!(
                                "Minimum supported version {}",
                                dependency.minimum_version
                            ),
                            href: "reference/topologies/#external-dependencies".to_owned(),
                            kind: "dependency".to_owned(),
                            text: String::new(),
                        }),
                );
            }
            _ => {}
        }
        fs::write(
            site.join("search-index.json"),
            serde_json::to_vec_pretty(&entries)?,
        )?;
        Ok(())
    }

    fn write_federated_search_index(
        &self,
        output: &Path,
        channel: BuildChannel,
        tag: Option<&str>,
    ) -> Result<()> {
        let channel_route = match channel {
            BuildChannel::Latest => "latest".to_owned(),
            BuildChannel::Snapshot => format!(
                "snapshots/{}",
                tag.expect("snapshot tag was validated before federating search")
            ),
        };
        let mut entries = Vec::new();
        for product in &self.registry.product {
            let product_root = output
                .join("products")
                .join(&product.id)
                .join(&channel_route);
            let path = product_root.join("search-index.json");
            let product_entries = serde_json::from_slice::<Vec<SearchEntry>>(&fs::read(&path)?)
                .wrap_err_with(|| format!("failed to parse {}", path.display()))?;
            entries.extend(product_entries.into_iter().map(|mut entry| {
                let href = entry.href.strip_suffix("index.html").unwrap_or(&entry.href);
                entry.href = format!("products/{}/{channel_route}/{href}", product.id);
                entry.kind = format!("{} · {}", product.title, entry.kind);
                entry
            }));
        }

        let developer_index = output.join("developers/search-index.json");
        let developer_entries =
            serde_json::from_slice::<Vec<SearchEntry>>(&fs::read(&developer_index)?)
                .wrap_err_with(|| format!("failed to parse {}", developer_index.display()))?;
        entries.extend(developer_entries.into_iter().map(|mut entry| {
            entry.href = format!("developers/{}", entry.href);
            entry.kind = format!("Developers · {}", entry.kind);
            entry
        }));
        entries.push(SearchEntry {
            title: "About the αLoop collaboration".to_owned(),
            summary: self.portal.summary.clone(),
            href: "about/".to_owned(),
            kind: "collaboration".to_owned(),
            text: self
                .portal
                .pillar
                .iter()
                .map(|pillar| format!("{} {}", pillar.title, pillar.summary))
                .collect::<Vec<_>>()
                .join(" "),
        });
        entries.push(SearchEntry {
            title: "Talks".to_owned(),
            summary: "Seminars and conference presentations by αLoop collaborators.".to_owned(),
            href: "talks/".to_owned(),
            kind: "collaboration".to_owned(),
            text: "Local Unitarity GammaLoop numerical perturbation theory".to_owned(),
        });
        entries.extend(self.talks.talk.iter().map(|talk| {
            let speaker = self
                .portal
                .people
                .iter()
                .find(|person| person.id == talk.speaker)
                .expect("talk speaker was validated");
            SearchEntry {
                title: talk.title.clone(),
                summary: format!("{} · {} · {}", speaker.name, talk.event, talk.date),
                href: format!("talks/#{}", talk.id),
                kind: "talk".to_owned(),
                text: format!("{} {} {}", talk.location, speaker.name, talk.event),
            }
        }));

        let mut seen = BTreeSet::new();
        entries.retain(|entry| seen.insert((entry.href.clone(), entry.title.clone())));
        fs::write(
            output.join("search-index.json"),
            serde_json::to_vec_pretty(&entries)?,
        )?;
        Ok(())
    }

    fn render_developer_typst(
        &self,
        notes: &[&DeveloperNote],
        dependency_output: Option<&Path>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<Option<TempDir>> {
        if notes.is_empty() {
            return Ok(None);
        }

        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let work = TempDirBuilder::new()
            .prefix("alphal00p-developer-typst-")
            .tempdir_in(target)?;
        let mut documents = String::new();
        for (index, note) in notes.iter().enumerate() {
            documents.push_str(&format!(
                "#document(\"note-{index}.html\", format: \"html\", title: [#raw(\"{}\")])[#include \"/{}\"]\n",
                typst_string(&note.title),
                typst_string(&note.source.to_string_lossy().replace('\\', "/")),
            ));
        }

        let bundle = work.path().join("bundle");
        let timestamp = self.git_timestamp()?;
        ensure!(
            timestamp > 0,
            "cannot determine the documented commit timestamp; set SOURCE_DATE_EPOCH"
        );
        let commit = self.git_commit()?;
        renderer.render(TypstRenderJob {
            key: "developers".to_owned(),
            label: "developer notes".to_owned(),
            wrapper: documents,
            inputs: vec![("git-commit".to_owned(), commit)],
            timestamp: i64::try_from(timestamp)
                .context("documented commit timestamp exceeds Typst's supported range")?,
            output: bundle.clone(),
            dependency_file: dependency_output.map(|directory| directory.join("developers.deps")),
        })?;
        for (index, _) in notes.iter().enumerate() {
            ensure!(
                bundle.join(format!("note-{index}.html")).is_file(),
                "Typst emitted no developer note {index}"
            );
        }
        Ok(Some(work))
    }

    /// Turns one compiled developer note into its article body and the safe
    /// compiler head styles that accompany it.
    fn developer_note_body(
        &self,
        rendered: &str,
        note: &DeveloperNote,
        commit: &str,
        note_routes: &BTreeMap<PathBuf, String>,
        channel: BuildChannel,
        snapshot_tag: Option<&str>,
    ) -> Result<(String, String)> {
        let mut body = extract_html_body(rendered)?.to_owned();
        validate_developer_typst_body(&body)?;
        let source_title = leading_developer_title(&body)?;
        ensure!(
            source_title.title == note.title,
            "developer Typst title {:?} does not match registry title {:?}",
            source_title.title,
            note.title
        );
        body.replace_range(source_title.range, "");
        promote_heading_hierarchy(&mut body);
        let body = rewrite_developer_source_links(
            &typst_syntax_classes(&body),
            &note.source,
            commit,
            note_routes,
            &self.root,
            channel,
            snapshot_tag,
        )?;
        Ok((body, extract_typst_head_styles(rendered)?))
    }

    fn write_developer_docs(
        &self,
        output: &Path,
        channel: BuildChannel,
        snapshot_tag: Option<&str>,
        include_typst: bool,
        dependency_output: Option<&Path>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        let staging_root = output.join(".staging");
        fs::create_dir_all(&staging_root)?;
        let staging = TempDirBuilder::new()
            .prefix("developers-")
            .tempdir_in(&staging_root)?;
        let developer_root = staging.path().join("developers");
        fs::create_dir_all(&developer_root)?;
        self.write_site_assets(&developer_root, include_typst)?;

        let commit = self.git_commit()?;
        ensure!(
            commit != "unknown",
            "cannot determine the documented Git commit; set ALPHAL00P_DOCS_GIT_COMMIT"
        );
        let notes = self
            .developers
            .section
            .iter()
            .flat_map(|section| section.note.iter())
            .collect::<Vec<_>>();
        let note_routes = notes
            .iter()
            .map(|note| (note.source.clone(), note.id.clone()))
            .collect::<BTreeMap<_, _>>();
        let pages = self
            .developers
            .section
            .iter()
            .flat_map(|section| {
                section.note.iter().map(|note| {
                    SitePage::new(
                        format!("architecture/{}/", note.id),
                        &note.title,
                        &section.title,
                    )
                })
            })
            .collect::<Vec<_>>();
        let mut search = Vec::new();
        let typst_work = if include_typst {
            self.render_developer_typst(&notes, dependency_output, renderer)?
        } else {
            None
        };
        let typst_bundle = typst_work.as_ref().map(|work| work.path().join("bundle"));

        for (index, note) in notes.iter().enumerate() {
            let page = &pages[index];
            let docs_root = page_root_prefix(&page.route);
            let destination = developer_root.join(&page.route);
            fs::create_dir_all(&destination)?;
            let source_url = format!(
                "https://github.com/alphal00p/gammaloop/blob/{}/{}",
                commit,
                note.source.to_string_lossy()
            );
            let (body, extra_head) = if let Some(bundle) = &typst_bundle {
                let rendered = fs::read_to_string(bundle.join(format!("note-{index}.html")))?;
                self.developer_note_body(
                    &rendered,
                    note,
                    &commit,
                    &note_routes,
                    channel,
                    snapshot_tag,
                )?
            } else {
                (
                    "<p>Typst rendering was disabled for this metadata-only build.</p>".to_owned(),
                    String::new(),
                )
            };
            let owner = self
                .developers
                .owner
                .iter()
                .find(|owner| owner.id == note.owner)
                .expect("developer owners were validated before rendering");
            let freshness = DeveloperFreshness::of(note, Utc::now().date_naive());
            let article = format!(
                "<header class=\"developer-note-hero\"><h1>{}</h1>{}<p>{}</p></header>{}{body}",
                escape_html(&note.title),
                developer_status_line(note, freshness),
                escape_html(&note.summary),
                developer_record_details(note, owner, freshness),
            );
            let (article, headings) = outline_developer_note(&article)?;
            let toc = developer_toc(&headings);
            let sidebar = self.developer_sidebar(Some(&note.id), &docs_root);
            let page_navigation = render_page_navigation(
                index
                    .checked_sub(1)
                    .and_then(|previous| pages.get(previous)),
                pages.get(index + 1),
                &docs_root,
            )
            .replace("Documentation pagination", "Developer note pagination");
            let portal_root = format!("{docs_root}../");
            let issue_url = documentation_issue_url(
                &format!("Developer note: {}", note.title),
                &format!("developers/{}", page.route),
                &commit,
            );
            let footer = render_page_footer(
                (&source_url, "View the source note"),
                &issue_url,
                None,
                &format!(
                    "Developer architecture · documented revision <code>{}</code>",
                    escape_html(&commit.chars().take(12).collect::<String>()),
                ),
            );
            let main = format!(
                "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\"><a href=\"{}\">αLoop</a> / <a href=\"{}\">Developers</a> / {}</nav><article class=\"docs-article developer-article\">{article}</article>{page_navigation}{footer}",
                escape_html(&portal_root),
                escape_html(&docs_root),
                escape_html(&note.title),
            );
            fs::write(
                destination.join("index.html"),
                developer_document(
                    (
                        &format!("{} · Developer architecture", note.title),
                        &note.summary,
                    ),
                    &docs_root,
                    &portal_root,
                    &extra_head,
                    &sidebar,
                    &main,
                    &toc,
                ),
            )?;

            if note.lifecycle != "superseded" {
                let classification = developer_search_classification(note);
                search.push(SearchEntry {
                    title: note.title.clone(),
                    summary: note.summary.clone(),
                    href: page.route.clone(),
                    kind: format!("developer {classification}"),
                    text: String::new(),
                });
                search.extend(
                    headings
                        .into_iter()
                        .filter(|heading| matches!(heading.level, 2 | 3))
                        .map(|heading| developer_heading_search_entry(note, &page.route, heading)),
                );
            }
        }

        fs::write(
            developer_root.join("search-index.json"),
            serde_json::to_vec_pretty(&search)?,
        )?;
        self.write_developer_hub(&developer_root, &commit)?;
        fs::write(
            developer_root.join(".note"),
            format!(
                "alphal00p developer architecture\ncommit={commit}\nnotes={}\nroute=developers/\n",
                notes.len()
            ),
        )?;
        replace_generated_tree(&developer_root, &output.join("developers"))?;
        Ok(())
    }

    fn write_developer_hub(&self, developer_root: &Path, commit: &str) -> Result<()> {
        let sections = self
            .developers
            .section
            .iter()
            .map(|section| {
                let render_card = |note: &DeveloperNote| {
                    let is_default_implemented = section.id == "implemented"
                        && note.lifecycle == "current"
                        && note.status.starts_with("Implemented");
                    let meta = if is_default_implemented {
                        String::new()
                    } else {
                        format!(
                            "<div class=\"developer-card-meta\"><span class=\"developer-status developer-status-{}\">{}</span><span class=\"developer-lifecycle\">{}</span><span>{}</span></div>",
                            escape_html(&slug(&note.status)),
                            escape_html(&note.status),
                            escape_html(&note.lifecycle),
                            escape_html(&note.kind),
                        )
                    };
                    format!(
                        "<article class=\"developer-card\">{meta}<h3><a href=\"architecture/{}/\">{}</a></h3><p>{}</p></article>",
                        escape_html(&note.id),
                        escape_html(&note.title),
                        escape_html(&note.summary),
                    )
                };
                let notes = section
                    .note
                    .iter()
                    .filter(|note| note.lifecycle != "superseded")
                    .map(&render_card)
                    .collect::<String>();
                let superseded = section
                    .note
                    .iter()
                    .filter(|note| note.lifecycle == "superseded")
                    .map(render_card)
                    .collect::<String>();
                let superseded = if superseded.is_empty() {
                    String::new()
                } else {
                    format!(
                        "<details class=\"developer-archive\"><summary>Superseded records</summary><div class=\"developer-card-grid\">{superseded}</div></details>"
                    )
                };
                format!(
                    "<section class=\"developer-section\" id=\"{}\"><div class=\"developer-section-heading\"><h2>{}</h2><p>{}</p></div><div class=\"developer-card-grid\">{notes}{superseded}</div></section>",
                    escape_html(&section.id),
                    escape_html(&section.title),
                    escape_html(&section.summary),
                )
            })
            .collect::<String>();
        let sidebar = self.developer_sidebar(None, "");
        let source_url =
            format!("https://github.com/alphal00p/gammaloop/blob/{commit}/docs/developers.toml");
        let issue_url = documentation_issue_url("Developer architecture", "developers/", commit);
        let footer = render_page_footer(
            (&source_url, "View page source at this revision"),
            &issue_url,
            None,
            &format!(
                "{} classified notes · documented revision <code>{}</code>",
                self.developers
                    .section
                    .iter()
                    .map(|section| section.note.len())
                    .sum::<usize>(),
                escape_html(&commit.chars().take(12).collect::<String>()),
            ),
        );
        let main = format!(
            "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\"><a href=\"../\">αLoop</a> / Developers</nav><article class=\"docs-article developer-article\"><header class=\"developer-hero\"><h1>{}</h1><p>{}</p><p class=\"developer-hero-link\"><a href=\"../libraries/\">Browse product documentation</a></p></header>{sections}</article>{footer}",
            escape_html(&self.developers.title),
            escape_html(&self.developers.summary),
        );
        fs::write(
            developer_root.join("index.html"),
            developer_document(
                (&self.developers.title, &self.developers.summary),
                "",
                "../",
                "",
                &sidebar,
                &main,
                "",
            ),
        )?;
        Ok(())
    }

    fn developer_sidebar(&self, current: Option<&str>, docs_root: &str) -> String {
        let overview_current = if current.is_none() {
            " aria-current=\"page\""
        } else {
            ""
        };
        let mut navigation = format!(
            "<section class=\"sidebar-group\"><p class=\"sidebar-group-title\">Developer area</p><a class=\"sidebar-link\" href=\"{}\"{}>Overview</a></section>",
            if docs_root.is_empty() {
                "./"
            } else {
                docs_root
            },
            overview_current,
        );
        for section in &self.developers.section {
            let links = section
                .note
                .iter()
                .filter(|note| note.lifecycle != "superseded")
                .map(|note| {
                    format!(
                        "<a class=\"sidebar-link\" href=\"{}architecture/{}/\"{}>{}</a>",
                        escape_html(docs_root),
                        escape_html(&note.id),
                        if current == Some(note.id.as_str()) {
                            " aria-current=\"page\""
                        } else {
                            ""
                        },
                        escape_html(&note.title),
                    )
                })
                .collect::<String>();
            navigation.push_str(&format!(
                "<section class=\"sidebar-group\"><p class=\"sidebar-group-title\">{}</p>{links}</section>",
                escape_html(&section.title),
            ));
        }
        format!(
            "<aside class=\"docs-sidebar developer-sidebar\" id=\"docs-sidebar\" aria-label=\"Developer architecture\">{navigation}<p class=\"sidebar-meta\"><a href=\"{}../libraries/\">Product documentation</a></p></aside>",
            escape_html(docs_root),
        )
    }

    fn write_portal(
        &self,
        output: &Path,
        channel: BuildChannel,
        tag: Option<&str>,
        dependency_output: Option<&Path>,
        renderer: &mut dyn TypstRenderer,
    ) -> Result<()> {
        self.write_site_assets(output, true)?;
        self.write_portal_assets(output)?;

        let target = self.root.join("target");
        fs::create_dir_all(&target)?;
        let work = TempDirBuilder::new()
            .prefix("alphal00p-portal-typst-")
            .tempdir_in(target)?;
        let bundle = work.path().join("bundle");
        let timestamp = self.git_timestamp()?;
        ensure!(
            timestamp > 0,
            "cannot determine the documented commit timestamp; set SOURCE_DATE_EPOCH"
        );
        renderer.render(TypstRenderJob {
            key: "portal".to_owned(),
            label: "collaboration portal".to_owned(),
            wrapper: "#include \"/docs/portal/main.typ\"\n".to_owned(),
            inputs: vec![
                (
                    "channel".to_owned(),
                    match channel {
                        BuildChannel::Latest => "latest",
                        BuildChannel::Snapshot => "snapshot",
                    }
                    .to_owned(),
                ),
                (
                    "snapshot-tag".to_owned(),
                    tag.unwrap_or_default().to_owned(),
                ),
            ],
            timestamp: i64::try_from(timestamp)
                .context("documented commit timestamp exceeds Typst's supported range")?,
            output: bundle.clone(),
            dependency_file: dependency_output.map(|directory| directory.join("portal.deps")),
        })?;

        for page in [
            "index.html",
            "about/index.html",
            "people/index.html",
            "talks/index.html",
            "publications/index.html",
            "libraries/index.html",
        ] {
            ensure!(
                bundle.join(page).is_file(),
                "Typst emitted no portal page {page}"
            );
        }
        copy_tree(&bundle, output)?;
        remove_generated_path(&output.join("citations"))?;
        fs::write(output.join(".nojekyll"), b"")?;
        Ok(())
    }
    fn write_product_redirect(&self, product: &ProductConfig, output: &Path) -> Result<()> {
        let directory = output.join("products").join(&product.id);
        fs::create_dir_all(&directory)?;
        fs::write(
            directory.join("index.html"),
            format!(
                "<!doctype html><meta charset=\"utf-8\"><meta http-equiv=\"refresh\" content=\"0; url=latest/\"><link rel=\"canonical\" href=\"latest/\"><title>{}</title><a href=\"latest/\">Open the latest {} documentation</a>",
                escape_html(&product.title),
                escape_html(&product.title)
            ),
        )?;
        Ok(())
    }

    fn write_product_preview(
        &self,
        output: &Path,
        product: &ProductConfig,
        channel: BuildChannel,
        tag: Option<&str>,
    ) -> Result<()> {
        let route = match channel {
            BuildChannel::Latest => format!("products/{}/latest/", product.id),
            BuildChannel::Snapshot => format!(
                "products/{}/snapshots/{}/",
                product.id,
                tag.expect("snapshot tag was validated before rendering the preview")
            ),
        };
        ensure!(
            output.join(&route).join("index.html").is_file(),
            "product preview has no entry page at {route}"
        );
        fs::write(
            output.join("index.html"),
            generated_reference_redirect(&product.title, &route, "product preview"),
        )?;
        fs::write(
            output.join(".note"),
            format!(
                "alphal00p product preview\nproduct={}\nchannel={}\nroute={route}\n",
                product.id,
                match channel {
                    BuildChannel::Latest => "latest",
                    BuildChannel::Snapshot => "snapshot",
                },
            ),
        )?;
        fs::write(output.join(".nojekyll"), b"")?;
        Ok(())
    }

    fn validate_generated_links(
        &self,
        output: &Path,
        include_rustdoc: bool,
        snapshot_tag: Option<&str>,
    ) -> Result<()> {
        self.validate_generated_links_in_roots(output, include_rustdoc, &[output], snapshot_tag)
    }

    fn validate_generated_links_in_roots(
        &self,
        output: &Path,
        include_rustdoc: bool,
        roots: &[&Path],
        snapshot_tag: Option<&str>,
    ) -> Result<()> {
        let patterns = LinkValidationPatterns::new()?;
        let documented_revision = self.git_commit()?;
        let mut failures = vec![];
        let mut linked_pages = HashMap::new();
        let mut link_rewrites = LinkRewriteIndex::new();
        let mut local_paths = LocalPathIndex::new();
        for root in roots {
            for entry in WalkDir::new(root) {
                let entry = entry?;
                let relative = entry.path().strip_prefix(output)?;
                if entry.file_type().is_file()
                    && relative.starts_with("products")
                    && entry.path().extension().and_then(|value| value.to_str()) == Some("typ")
                {
                    let parts = relative.components().collect::<Vec<_>>();
                    ensure!(
                        parts.windows(2).any(|parts| {
                            parts[0].as_os_str() == "assets" && parts[1].as_os_str() == "typst"
                        }),
                        "authored Typst source was published instead of rendered: {}",
                        relative.display()
                    );
                }
                local_paths.insert(entry.path().to_path_buf(), Some(entry.file_type()));
                let rustdoc = entry
                    .path()
                    .components()
                    .collect::<Vec<_>>()
                    .windows(2)
                    .any(|parts| {
                        parts[0].as_os_str() == "reference" && parts[1].as_os_str() == "rust"
                    });
                if !entry.file_type().is_file()
                    || entry.path().extension().and_then(|value| value.to_str()) != Some("html")
                    || (!include_rustdoc && rustdoc)
                {
                    continue;
                }
                let html = fs::read_to_string(entry.path())?;
                let rendered_html = patterns.rendered_html(&html);
                if !linked_pages.contains_key(entry.path()) {
                    linked_pages.insert(
                        entry.path().to_path_buf(),
                        patterns.page_metadata(&rendered_html),
                    );
                }
                for element in patterns.tag.find_iter(&rendered_html) {
                    for capture in patterns.href.captures_iter(element.as_str()) {
                        let target_capture = capture
                            .get(1)
                            .or_else(|| capture.get(2))
                            .or_else(|| capture.get(3))
                            .expect("one URL capture exists");
                        let target = target_capture.as_str();
                        let target_path = target.split(['?', '#']).next().unwrap_or_default();
                        if !include_rustdoc && target_path.contains("reference/rust/") {
                            continue;
                        }
                        if rustdoc
                            && target_path.ends_with(".js")
                            && target_path
                                .split('/')
                                .any(|segment| segment == "trait.impl")
                        {
                            // Rustdoc emits optional async implementor sidecars even when
                            // --no-deps leaves that sidecar absent from this crate-only tree.
                            continue;
                        }
                        let attribute_capture = capture.get(0).expect("URL attribute capture");
                        let offset = element.start();
                        self.validate_generated_target(
                            output,
                            LinkReference {
                                source: entry.path(),
                                href: target,
                                attribute: Some(LinkAttribute {
                                    attribute_range: offset + attribute_capture.start()
                                        ..offset + attribute_capture.end(),
                                    target_range: offset + target_capture.start()
                                        ..offset + target_capture.end(),
                                    attribute: attribute_capture.as_str().to_owned(),
                                }),
                                rustdoc,
                            },
                            &documented_revision,
                            &mut failures,
                            &patterns,
                            (
                                &mut linked_pages,
                                &mut link_rewrites,
                                &mut local_paths,
                                snapshot_tag,
                            ),
                        )?;
                    }
                }
            }
            for entry in WalkDir::new(root) {
                let entry = entry?;
                if !entry.file_type().is_file() || entry.file_name() != "search-index.json" {
                    continue;
                }
                let entries = serde_json::from_slice::<Vec<SearchEntry>>(&fs::read(entry.path())?)?;
                let source = entry
                    .path()
                    .parent()
                    .context("search index has no site directory")?
                    .join("index.html");
                for search in entries {
                    if !include_rustdoc && search.kind == "rust-api" {
                        continue;
                    }
                    self.validate_generated_target(
                        output,
                        LinkReference {
                            source: &source,
                            href: &search.href,
                            attribute: None,
                            rustdoc: false,
                        },
                        &documented_revision,
                        &mut failures,
                        &patterns,
                        (
                            &mut linked_pages,
                            &mut link_rewrites,
                            &mut local_paths,
                            snapshot_tag,
                        ),
                    )?;
                }
            }
        }
        for (source, mut replacements) in link_rewrites {
            let mut html = fs::read_to_string(&source)?;
            replacements.sort_by_key(|rewrite| rewrite.range.start);
            ensure!(
                replacements
                    .windows(2)
                    .all(|pair| pair[0].range.end <= pair[1].range.start),
                "overlapping link repairs in {}",
                source.display()
            );
            for rewrite in replacements.iter().rev() {
                ensure!(
                    html.get(rewrite.range.clone()) == Some(rewrite.expected.as_str()),
                    "generated link repair no longer matches {}",
                    source.display()
                );
                html.replace_range(rewrite.range.clone(), &rewrite.replacement);
            }
            let rendered_html = patterns.rendered_html(&html);
            let repaired_targets = patterns
                .tag
                .find_iter(&rendered_html)
                .flat_map(|element| patterns.href.captures_iter(element.as_str()))
                .filter_map(|capture| {
                    (1..=3)
                        .find_map(|index| capture.get(index))
                        .map(|target| target.as_str())
                })
                .collect::<HashSet<_>>();
            for rewrite in &replacements {
                ensure!(
                    !repaired_targets.contains(rewrite.target_before.as_str()),
                    "generated link repair left {} in {}",
                    rewrite.target_before,
                    source.display()
                );
                if let Some(target) = &rewrite.target_after {
                    ensure!(
                        repaired_targets.contains(target.as_str()),
                        "generated link repair did not emit {target} in {}",
                        source.display()
                    );
                }
            }
            fs::write(source, html)?;
        }
        ensure!(
            failures.is_empty(),
            "generated site has broken links:\n{}",
            failures.join("\n")
        );
        Ok(())
    }

    fn validate_generated_target(
        &self,
        output: &Path,
        link: LinkReference<'_>,
        documented_revision: &str,
        failures: &mut Vec<String>,
        patterns: &LinkValidationPatterns,
        state: LinkValidationState<'_>,
    ) -> Result<()> {
        let source_display = link
            .source
            .strip_prefix(output)
            .unwrap_or(link.source)
            .display();
        match repository_source_path(link.href) {
            Ok(Some((revision, _, _))) if revision != documented_revision => {
                failures.push(format!(
                    "{source_display} -> {} (repository source revision {revision} does not match documented revision {documented_revision})",
                    link.href
                ));
                Ok(())
            }
            Ok(Some((_, path, true))) if !self.root.join(&path).is_file() => {
                failures.push(format!(
                    "{source_display} -> {} (missing repository source file {})",
                    link.href,
                    path.display()
                ));
                Ok(())
            }
            Ok(Some((_, path, false))) if !self.root.join(&path).is_dir() => {
                failures.push(format!(
                    "{source_display} -> {} (missing repository source directory {})",
                    link.href,
                    path.display()
                ));
                Ok(())
            }
            Ok(Some(_)) => Ok(()),
            Ok(None) => validate_local_target(output, link, failures, patterns, state),
            Err(error) => {
                failures.push(format!(
                    "{source_display} -> {} (invalid repository source: {error})",
                    link.href
                ));
                Ok(())
            }
        }
    }

    fn component_version(&self, component: &ComponentConfig) -> Result<String> {
        let path = self.root.join(&component.version_source);
        let source = fs::read_to_string(&path)
            .wrap_err_with(|| format!("failed to read {}", path.display()))?;
        let value = toml::from_str::<toml::Value>(&source)
            .wrap_err_with(|| format!("failed to parse {}", path.display()))?;
        let key = if path.file_name().and_then(|name| name.to_str()) == Some("pyproject.toml") {
            ["project", "version"]
        } else {
            ["package", "version"]
        };
        value
            .get(key[0])
            .and_then(|value| value.get(key[1]))
            .and_then(toml::Value::as_str)
            .map(ToOwned::to_owned)
            .wrap_err_with(|| format!("{} has no {}.{}", path.display(), key[0], key[1]))
    }

    fn component_default_features(&self, component: &ComponentConfig) -> Result<Vec<String>> {
        let path = self.root.join(&component.version_source);
        if path.file_name().and_then(|name| name.to_str()) != Some("Cargo.toml") {
            return Ok(Vec::new());
        }
        let source = fs::read_to_string(&path)
            .wrap_err_with(|| format!("failed to read {}", path.display()))?;
        let value = toml::from_str::<toml::Value>(&source)
            .wrap_err_with(|| format!("failed to parse {}", path.display()))?;
        Ok(value
            .get("features")
            .and_then(|features| features.get("default"))
            .and_then(toml::Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(toml::Value::as_str)
            .map(ToOwned::to_owned)
            .collect())
    }

    fn validate_snapshot_tag(&self, tag: &str) -> Result<()> {
        validate_route_segment(tag)?;
        ensure!(!tag.contains(".."), "snapshot tag cannot contain '..'");
        let (prefix, version) = tag
            .rsplit_once("-v")
            .map(|(prefix, version)| (Some(prefix), version))
            .or_else(|| tag.strip_prefix('v').map(|version| (None, version)))
            .wrap_err_with(|| format!("unrecognized snapshot tag {tag}"))?;
        ensure!(
            looks_like_version(version),
            "invalid release version in {tag}"
        );

        let component = if let Some(prefix) = prefix {
            self.registry
                .product
                .iter()
                .flat_map(|product| {
                    product
                        .rust_components
                        .iter()
                        .chain(&product.python_components)
                })
                .find(|component| component.package == prefix || component.id == prefix)
                .wrap_err_with(|| format!("tag {tag} does not name a registered component"))?
        } else {
            self.registry
                .product
                .iter()
                .find(|product| product.id == "gammaloop")
                .and_then(|product| {
                    product
                        .python_components
                        .iter()
                        .find(|component| component.package == "gammaloop")
                })
                .context("legacy GammaLoop tag has no registered distribution component")?
        };
        {
            let actual = self.component_version(component)?;
            ensure!(
                version == actual,
                "tag {tag} does not match {} version {actual}",
                component.package
            );
        }
        Ok(())
    }

    fn require_file(&self, relative: &Path) -> Result<()> {
        ensure_relative_path(relative)?;
        let path = self.root.join(relative);
        ensure!(
            path.is_file(),
            "required documentation source is missing: {}",
            path.display()
        );
        Ok(())
    }

    fn git_commit(&self) -> Result<String> {
        if let Some(commit) = &self.documented_commit {
            return Ok(commit.clone());
        }
        if let Some(commit) = ["ALPHAL00P_DOCS_GIT_COMMIT", "GITHUB_SHA"]
            .iter()
            .filter_map(|name| env::var(name).ok())
            .find(|commit| !commit.trim().is_empty())
        {
            return Ok(commit.trim().to_owned());
        }
        let (program, args): (&str, &[&str]) = if self.root.join(".jj").is_dir() {
            (
                "jj",
                &[
                    "--ignore-working-copy",
                    "log",
                    "-r",
                    "@",
                    "--no-graph",
                    "-T",
                    "commit_id",
                ],
            )
        } else {
            ("git", &["rev-parse", "HEAD"])
        };
        let command = format!("{program} {}", args.join(" "));
        let output = Command::new(program)
            .current_dir(&self.root)
            .args(args)
            .output()
            .wrap_err_with(|| format!("failed to run {command} in {}", self.root.display()))?;
        ensure!(
            output.status.success(),
            "{command} failed in {}: {}; source archives must set ALPHAL00P_DOCS_GIT_COMMIT",
            self.root.display(),
            String::from_utf8_lossy(&output.stderr).trim()
        );
        Ok(String::from_utf8(output.stdout)?.trim().to_owned())
    }

    fn git_timestamp(&self) -> Result<u64> {
        if let Some(timestamp) = self.documented_timestamp {
            return Ok(timestamp);
        }
        if let Some(timestamp) = ["ALPHAL00P_DOCS_GIT_TIMESTAMP", "SOURCE_DATE_EPOCH"]
            .iter()
            .filter_map(|name| env::var(name).ok())
            .find_map(|timestamp| timestamp.trim().parse().ok())
        {
            return Ok(timestamp);
        }
        let (program, args): (&str, &[&str]) = if self.root.join(".jj").is_dir() {
            (
                "jj",
                &[
                    "--ignore-working-copy",
                    "log",
                    "-r",
                    self.documented_commit.as_deref().unwrap_or("@"),
                    "--no-graph",
                    "-T",
                    "committer.timestamp().format(\"%s\")",
                ],
            )
        } else {
            (
                "git",
                &[
                    "log",
                    "-1",
                    "--format=%ct",
                    self.documented_commit.as_deref().unwrap_or("HEAD"),
                ],
            )
        };
        let command = format!("{program} {}", args.join(" "));
        let output = Command::new(program)
            .current_dir(&self.root)
            .args(args)
            .output()
            .wrap_err_with(|| format!("failed to run {command} in {}", self.root.display()))?;
        ensure!(
            output.status.success(),
            "{command} failed in {}: {}; source archives must set SOURCE_DATE_EPOCH",
            self.root.display(),
            String::from_utf8_lossy(&output.stderr).trim()
        );
        String::from_utf8(output.stdout)?
            .trim()
            .parse()
            .wrap_err_with(|| format!("{command} returned an invalid documented commit timestamp"))
    }
}

fn favicon_links(asset_root: &str) -> String {
    let asset_root = escape_html(asset_root);
    format!(
        "<link rel=\"icon\" type=\"image/svg+xml\" href=\"{asset_root}local-unitarity-light.svg\"><link rel=\"icon\" type=\"image/svg+xml\" href=\"{asset_root}local-unitarity-dark.svg\" media=\"(prefers-color-scheme: dark)\">"
    )
}

fn documentation_issue_url(title: &str, route: &str, commit: &str) -> String {
    let title = format!("[docs] {title}");
    let route = route.trim_start_matches('/');
    let body = format!(
        "Documentation page: {PUBLISHED_DOCS_ROOT}/{route}\nDocumented revision: {commit}\n\nWhat should be corrected or clarified?"
    );
    format!(
        "https://github.com/alphal00p/gammaloop/issues/new?labels=documentation&title={}&body={}",
        utf8_percent_encode(&title, NON_ALPHANUMERIC),
        utf8_percent_encode(&body, NON_ALPHANUMERIC),
    )
}

fn rewrite_developer_source_links(
    html: &str,
    source: &Path,
    commit: &str,
    note_routes: &BTreeMap<PathBuf, String>,
    repository_root: &Path,
    channel: BuildChannel,
    snapshot_tag: Option<&str>,
) -> Result<String> {
    let attribute = Regex::new(r#"(?P<name>href|src)=\"(?P<target>[^\"]+)\""#)?;
    Ok(attribute
        .replace_all(html, |captures: &regex::Captures<'_>| {
            let name = captures.name("name").expect("attribute name").as_str();
            let target = captures.name("target").expect("attribute target").as_str();
            let external = target.is_empty()
                || target.starts_with('#')
                || target.starts_with('/')
                || target.starts_with("//")
                || target
                    .split(':')
                    .next()
                    .is_some_and(|scheme| matches!(scheme, "http" | "https" | "mailto" | "data"));
            if external {
                return format!("{name}=\"{target}\"");
            }

            if name == "href"
                && channel == BuildChannel::Snapshot
                && target.starts_with("../../../products/")
                && target.contains("/latest/")
            {
                let tag = snapshot_tag.expect("snapshot tags are validated before rendering");
                return format!(
                    "{name}=\"{}\"",
                    escape_html(&target.replacen("/latest/", &format!("/snapshots/{tag}/"), 1))
                );
            }

            let suffix_start = target.find(['?', '#']).unwrap_or(target.len());
            let (path, suffix) = target.split_at(suffix_start);
            let Some(parent) = source.parent() else {
                return captures[0].to_owned();
            };
            let Some(resolved) = normalize_repository_path(&parent.join(path)) else {
                return captures[0].to_owned();
            };
            let rewritten = if let Some(route) = note_routes.get(&resolved) {
                format!("../{route}/{suffix}")
            } else if repository_root.join(&resolved).exists() {
                let kind = if repository_root.join(&resolved).is_dir() {
                    "tree"
                } else {
                    "blob"
                };
                if name == "src" && kind == "blob" {
                    format!(
                        "https://raw.githubusercontent.com/alphal00p/gammaloop/{commit}/{}{suffix}",
                        resolved.to_string_lossy()
                    )
                } else {
                    format!(
                        "https://github.com/alphal00p/gammaloop/{kind}/{commit}/{}{suffix}",
                        resolved.to_string_lossy()
                    )
                }
            } else {
                target.to_owned()
            };
            format!("{name}=\"{}\"", escape_html(&rewritten))
        })
        .into_owned())
}

fn normalize_repository_path(path: &Path) -> Option<PathBuf> {
    let mut normalized = PathBuf::new();
    for component in path.components() {
        match component {
            Component::CurDir => {}
            Component::ParentDir => {
                if !normalized.pop() {
                    return None;
                }
            }
            Component::Normal(part) => normalized.push(part),
            Component::Prefix(_) | Component::RootDir => return None,
        }
    }
    Some(normalized)
}

fn repository_source_path(href: &str) -> Result<Option<(String, PathBuf, bool)>> {
    let target = href.split(['?', '#']).next().unwrap_or_default();
    let source = [
        ("https://github.com/alphal00p/gammaloop/blob/", true),
        ("https://github.com/alphal00p/gammaloop/tree/", false),
        (
            "https://raw.githubusercontent.com/alphal00p/gammaloop/",
            true,
        ),
    ]
    .into_iter()
    .find_map(|(prefix, file)| target.strip_prefix(prefix).map(|path| (path, file)));
    let Some((remainder, file)) = source else {
        return Ok(None);
    };
    let (revision, path) = remainder.split_once('/').unwrap_or((remainder, ""));
    ensure!(!revision.is_empty(), "missing repository revision");
    let path = normalize_repository_path(Path::new(path))
        .context("repository source path escapes the repository root")?;
    ensure!(
        !file || !path.as_os_str().is_empty(),
        "repository source file path is empty"
    );
    Ok(Some((revision.to_owned(), path, file)))
}

fn validate_developer_typst_body(source: &str) -> Result<()> {
    let active_element =
        Regex::new(r"(?is)<\s*(script|iframe|object|embed|form|base|link|meta|style)\b")?;
    let event_handler = Regex::new(r"(?is)[\s/]on[a-z0-9_-]+\s*=")?;
    let tag = Regex::new(r"(?is)<\s*(?P<tag>[a-z][a-z0-9-]*)\b(?P<attrs>[^>]*)>")?;
    let url_assignment = Regex::new(r"(?is)\b(?:href|src)\s*=")?;
    let quoted_url = Regex::new(r#"(?is)\b(?P<name>href|src)\s*=\s*\"(?P<target>[^\"]*)\""#)?;
    let style = Regex::new(r#"(?is)\bstyle\s*=\s*\"(?P<value>[^\"]*)\""#)?;
    let active_css = Regex::new(r"(?is)(?:@import|url\s*\()")?;
    let character_reference = Regex::new(r"(?is)&(?:#[x]?[0-9a-f]+|[a-z][a-z0-9]+);")?;
    ensure!(
        !active_element.is_match(source) && !event_handler.is_match(source),
        "compiled developer Typst cannot contain active HTML elements or event handlers"
    );
    for tag_capture in tag.captures_iter(source) {
        let element = tag_capture.name("tag").expect("HTML tag capture").as_str();
        let attributes = tag_capture
            .name("attrs")
            .expect("HTML attribute capture")
            .as_str();
        ensure!(
            url_assignment.find_iter(attributes).count()
                == quoted_url.captures_iter(attributes).count(),
            "compiled developer Typst href and src attributes must use double-quoted values"
        );
        for capture in style.captures_iter(attributes) {
            ensure!(
                !active_css.is_match(capture.name("value").expect("style value capture").as_str()),
                "compiled developer Typst cannot contain active inline CSS"
            );
        }
        for capture in quoted_url.captures_iter(attributes) {
            let name = capture.name("name").expect("URL name capture").as_str();
            let target = capture.name("target").expect("URL target capture").as_str();
            ensure!(
                !target.chars().any(char::is_control),
                "compiled developer Typst URLs cannot contain control characters"
            );
            let target = target.trim_start_matches(|character: char| character <= ' ');
            let prefix_end = target
                .find(':')
                .or_else(|| target.find(['/', '?', '#']))
                .unwrap_or(target.len());
            ensure!(
                !character_reference.is_match(&target[..prefix_end]),
                "compiled developer Typst URL schemes cannot contain character references"
            );
            if let Some(data) = target.strip_prefix("data:") {
                ensure!(
                    element.eq_ignore_ascii_case("img")
                        && name.eq_ignore_ascii_case("src")
                        && [
                            "image/png",
                            "image/jpeg",
                            "image/gif",
                            "image/webp",
                            "image/avif"
                        ]
                        .iter()
                        .any(|kind| {
                            data.strip_prefix(kind)
                                .is_some_and(|data| data.starts_with(";base64,"))
                        }),
                    "compiled developer Typst permits only base64 raster data images"
                );
                continue;
            }
            if let Some((scheme, _)) = target.split_once(':')
                && !scheme.is_empty()
                && scheme.chars().all(|character| {
                    character.is_ascii_alphanumeric() || matches!(character, '+' | '-' | '.')
                })
            {
                ensure!(
                    matches!(
                        scheme.to_ascii_lowercase().as_str(),
                        "http" | "https" | "mailto"
                    ),
                    "compiled developer Typst uses a forbidden URL scheme: {scheme}"
                );
            }
        }
    }
    Ok(())
}

fn extract_typst_head_styles(source: &str) -> Result<String> {
    let head_start = source
        .find("<head>")
        .map(|start| start + "<head>".len())
        .context("rendered Typst page has no head")?;
    let head_end = source
        .find("</head>")
        .context("rendered Typst page has no head end")?;
    ensure!(head_start <= head_end, "rendered Typst head is malformed");
    let style = Regex::new(r"(?is)<style>(?P<css>.*?)</style>")?;
    let active_css = Regex::new(r"(?is)(?:@import|url\s*\()")?;
    let mut styles = String::new();
    for capture in style.captures_iter(&source[head_start..head_end]) {
        ensure!(
            !active_css.is_match(capture.name("css").expect("Typst style capture").as_str()),
            "compiled developer Typst head contains active CSS"
        );
        styles.push_str(capture.get(0).expect("Typst style element").as_str());
    }
    Ok(styles)
}

fn developer_toc(headings: &[HeadingLink]) -> String {
    let links = headings
        .iter()
        .filter(|heading| matches!(heading.level, 2 | 3))
        .map(|heading| {
            format!(
                "<a class=\"toc-link\" data-level=\"{}\" href=\"#{}\">{}</a>",
                heading.level,
                escape_html(&heading.id),
                escape_html(&heading.title),
            )
        })
        .collect::<String>();
    if links.is_empty() {
        String::new()
    } else {
        format!(
            "<aside class=\"docs-toc\" aria-label=\"On this page\"><p class=\"toc-title\">On this page</p>{links}</aside>"
        )
    }
}

fn developer_inline_toc(headings: &[HeadingLink]) -> String {
    let links = headings
        .iter()
        .filter(|heading| matches!(heading.level, 2 | 3))
        .map(|heading| {
            format!(
                "<a class=\"toc-link\" data-level=\"{}\" href=\"#{}\">{}</a>",
                heading.level,
                escape_html(&heading.id),
                escape_html(&heading.title),
            )
        })
        .collect::<String>();
    if links.is_empty() {
        String::new()
    } else {
        format!(
            "<details class=\"developer-inline-toc\"><summary>On this page</summary><nav aria-label=\"On this page\">{links}</nav></details>"
        )
    }
}

/// Review state of a developer note, derived from its lifecycle and last review.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum DeveloperFreshness {
    Reviewed,
    ReviewDue,
    Stale,
    DispositionDue,
    Unreviewed,
    FrozenEvidence,
}

impl DeveloperFreshness {
    fn of(note: &DeveloperNote, today: NaiveDate) -> Self {
        let review_age = note
            .reviewed_at
            .as_deref()
            .and_then(|date| NaiveDate::parse_from_str(date, "%Y-%m-%d").ok())
            .map(|date| today.signed_duration_since(date).num_days());
        match (note.lifecycle.as_str(), review_age) {
            ("current", Some(age)) if age > 90 => Self::Stale,
            ("current", Some(age)) if age > 60 => Self::ReviewDue,
            ("proposal", Some(age)) if age > 180 => Self::DispositionDue,
            ("current" | "proposal", Some(_)) => Self::Reviewed,
            ("current" | "proposal", None) => Self::Unreviewed,
            _ => Self::FrozenEvidence,
        }
    }

    fn slug(self) -> &'static str {
        match self {
            Self::Reviewed => "reviewed",
            Self::ReviewDue => "review-due",
            Self::Stale => "stale",
            Self::DispositionDue => "disposition-due",
            Self::Unreviewed => "unreviewed",
            Self::FrozenEvidence => "frozen-evidence",
        }
    }

    /// Readers must see these states without opening the review record.
    fn warning(self) -> Option<&'static str> {
        match self {
            Self::Stale => Some("Review overdue"),
            Self::ReviewDue => Some("Review due"),
            Self::DispositionDue => Some("Disposition overdue"),
            Self::Unreviewed => Some("Not yet reviewed"),
            Self::Reviewed | Self::FrozenEvidence => None,
        }
    }
}

/// Names a developer note's state once: the more specific of its kind and
/// status, its lifecycle unless current or already named, and any review
/// warning, which stays visible while the review record is closed.
fn developer_status_line(note: &DeveloperNote, freshness: DeveloperFreshness) -> String {
    let label = if note.kind_names_status() {
        &note.kind
    } else {
        &note.status
    };
    let lifecycle = match note.lifecycle.as_str() {
        "current" => None,
        lifecycle if label.to_lowercase().contains(lifecycle) => None,
        "proposal" => Some("Proposal"),
        "investigation" => Some("Investigation"),
        "archived" => Some("Archived"),
        "superseded" => Some("Superseded"),
        lifecycle => unreachable!("developer lifecycle {lifecycle:?} was validated"),
    }
    .map_or_else(String::new, |lifecycle| {
        format!(" · <span class=\"developer-lifecycle\">{lifecycle}</span>")
    });
    let warning = freshness.warning().map_or_else(String::new, |warning| {
        format!(" · <strong class=\"developer-freshness\">{warning}</strong>")
    });
    format!(
        "<p class=\"developer-status-line\" data-freshness=\"{}\"><span class=\"developer-status developer-status-{}\">{}</span>{lifecycle}{warning}</p>",
        freshness.slug(),
        escape_html(&slug(&note.status)),
        escape_html(label),
    )
}

/// Collects a developer note's review, ownership, evidence, and verified
/// scopes in a closed disclosure so that the authored content leads the page.
fn developer_record_details(
    note: &DeveloperNote,
    owner: &DeveloperOwner,
    freshness: DeveloperFreshness,
) -> String {
    let review = note.reviewed_at.as_deref().map_or_else(
        || "No review record".to_owned(),
        |date| {
            format!(
                "{} · <code>{}</code>",
                escape_html(date),
                escape_html(note.review_ref.as_deref().unwrap_or("missing review ref"))
            )
        },
    );
    let kind = if note.kind_names_status() {
        String::new()
    } else {
        format!(
            "<div><dt>Record type</dt><dd>{}</dd></div>",
            escape_html(&note.kind)
        )
    };
    let evidence = if matches!(note.lifecycle.as_str(), "investigation" | "archived") {
        format!(
            "<div><dt>Evidence</dt><dd>{}{}</dd></div>",
            note.captured_at.as_deref().map_or_else(
                || "Capture date unavailable".to_owned(),
                |date| format!("Captured {}", escape_html(date))
            ),
            note.evidence_revision
                .as_deref()
                .map_or_else(String::new, |revision| {
                    format!(" · <code>{}</code>", escape_html(revision))
                })
        )
    } else {
        String::new()
    };
    let scopes = if note.scope.is_empty() {
        "<span class=\"developer-missing\">No verified code scopes recorded</span>".to_owned()
    } else {
        let items = note
            .scope
            .iter()
            .map(|scope| {
                let range = scope.end_anchor.as_ref().map_or_else(
                    || "entire file".to_owned(),
                    |end| {
                        format!(
                            "from <code>{}</code> up to <code>{}</code> (excluded)",
                            escape_html(&scope.anchor),
                            escape_html(end),
                        )
                    },
                );
                format!(
                    "<li><code>{}</code><br><span>{}</span> · digest <code>{}</code><br>{range}</li>",
                    escape_html(&scope.symbol),
                    escape_html(&scope.path.to_string_lossy()),
                    escape_html(&scope.digest.chars().take(12).collect::<String>()),
                )
            })
            .collect::<String>();
        format!("<ul>{items}</ul>")
    };
    format!(
        "<details class=\"developer-record-details\" data-freshness=\"{}\"><summary>Review and evidence</summary><dl class=\"developer-record-meta\"><div><dt>Review</dt><dd>{review}</dd></div><div><dt>Owner</dt><dd><a href=\"{}\">{}</a></dd></div>{kind}{evidence}<div class=\"developer-record-scopes\"><dt>Verified scopes</dt><dd>{scopes}</dd></div></dl></details>",
        freshness.slug(),
        escape_html(&owner.contact),
        escape_html(&owner.name),
    )
}

/// Injects heading IDs into a developer note article and places its inline
/// outline after the title, status, and summary, which form the article's first
/// header, and before the closed review record.
fn outline_developer_note(article: &str) -> Result<(String, Vec<HeadingLink>)> {
    let (mut article, headings) = inject_heading_ids(article)?;
    let hero_end = article
        .find("</header>")
        .map_or(0, |start| start + "</header>".len());
    article.insert_str(hero_end, &developer_inline_toc(&headings));
    Ok((article, headings))
}

fn developer_search_classification(note: &DeveloperNote) -> String {
    let lifecycle = note.lifecycle.to_lowercase();
    let status = note.status.to_lowercase();
    if status == lifecycle
        || status.starts_with(&format!("{lifecycle} "))
        || status.starts_with(&format!("{lifecycle} ·"))
    {
        status
    } else {
        format!("{lifecycle} {status}")
    }
}

fn developer_heading_search_entry(
    note: &DeveloperNote,
    route: &str,
    heading: HeadingLink,
) -> SearchEntry {
    SearchEntry {
        title: heading.title,
        summary: note.title.clone(),
        href: format!("{route}#{}", heading.id),
        kind: format!(
            "developer {} heading",
            developer_search_classification(note)
        ),
        text: String::new(),
    }
}

#[derive(Debug, Clone, Copy)]
struct SiteHeader<'a> {
    portal_root: &'a str,
    assets_root: &'a str,
}

impl SiteHeader<'_> {
    fn render(self) -> String {
        let portal = escape_html(self.portal_root);
        let assets = escape_html(self.assets_root);
        let links = [
            (portal.as_str(), "libraries/", "Documentation"),
            (
                "",
                "https://alphal00p.github.io/gammabench/ci-history/",
                "Benchmarks",
            ),
            (&portal, "about/", "About"),
            (&portal, "people/", "People"),
            (&portal, "talks/", "Talks"),
            (&portal, "publications/", "Publications"),
        ]
        .into_iter()
        .map(|(root, route, label)| {
            let current = if route == "libraries/" {
                " aria-current=\"location\""
            } else {
                ""
            };
            format!("<a href=\"{root}{route}\"{current}>{label}</a>")
        })
        .collect::<String>();
        format!(
            r#"<header class="portal-header site-header"><a class="portal-brand" href="{portal}" aria-label="αLoop home"><img class="site-brand-logo site-brand-logo-light" src="{assets}alphalooplogo-light.svg" alt="" aria-hidden="true"><img class="site-brand-logo site-brand-logo-dark" src="{assets}alphalooplogo-dark.svg" alt="" aria-hidden="true"></a><nav class="portal-nav" id="portal-navigation" aria-label="Primary">{links}</nav><div class="portal-header-actions"><button class="portal-search-button" type="button" data-search-open aria-label="Search all documentation" title="Search (⌘/Ctrl+K)"><span class="header-search-icon" aria-hidden="true"></span></button><button class="portal-theme-button" type="button" data-theme-toggle aria-label="Toggle color theme">◐</button><button class="portal-menu-button" type="button" data-portal-menu-toggle aria-controls="portal-navigation" aria-expanded="false" aria-label="Open site navigation"><span aria-hidden="true">☰</span></button></div></header>"#
        )
    }

    fn local_navigation(label: &str) -> String {
        format!(
            r#"<div class="docs-local-bar"><span>{}</span><button class="menu-button" type="button" data-menu-toggle aria-controls="docs-sidebar" aria-expanded="false" aria-label="Open documentation contents">Contents</button></div>"#,
            escape_html(label)
        )
    }
}

fn developer_document(
    metadata: (&str, &str),
    docs_root: &str,
    portal_root: &str,
    extra_head: &str,
    sidebar: &str,
    main: &str,
    toc: &str,
) -> String {
    let (title, description) = metadata;
    let header = SiteHeader {
        portal_root,
        assets_root: &format!("{docs_root}assets/"),
    }
    .render();
    let local_navigation = SiteHeader::local_navigation("Developer notes");
    let favicon = favicon_links(&format!("{docs_root}assets/"));
    format!(
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><meta name=\"description\" content=\"{}\"><meta name=\"theme-color\" content=\"#ffffff\">{favicon}<title>{}</title><script>document.documentElement.classList.add(\"js\")</script><link rel=\"stylesheet\" href=\"{}assets/site.css\">{extra_head}<script defer src=\"{}assets/site.js\"></script></head><body class=\"developer-body\" data-docs-root=\"{}\" data-search-index=\"{}search-index.json\" data-search-root=\"{}\"><a class=\"skip-link\" href=\"#main-content\">Skip to content</a>{header}{local_navigation}<div class=\"docs-shell\">{sidebar}<main class=\"docs-main developer-main\" id=\"main-content\">{main}</main>{toc}</div><button class=\"sidebar-backdrop\" type=\"button\" data-sidebar-backdrop aria-label=\"Close navigation\"></button><dialog class=\"search-dialog\" data-search-dialog aria-label=\"Search documentation\"><form class=\"search-form\" method=\"dialog\"><input class=\"search-input\" type=\"search\" data-search-input placeholder=\"Search manuals and notes\" aria-label=\"Search all documentation\"><button class=\"header-button\" type=\"button\" data-search-close>Close</button></form><ul class=\"search-results\" data-search-results></ul></dialog></body></html>",
        escape_html(description),
        escape_html(title),
        escape_html(docs_root),
        escape_html(docs_root),
        escape_html(docs_root),
        escape_html(portal_root),
        escape_html(portal_root),
    )
}

/// Replaces Typst's light-theme inline syntax colors with the theme-aware
/// syntax classes from `code.css`, so code reads correctly in both themes.
fn typst_syntax_classes(body: &str) -> String {
    let mut body = body.to_owned();
    for (color, class) in [
        ("#4b69c6", "syntax-call"),
        ("#d73948", "syntax-keyword"),
        ("#b60157", "syntax-number"),
        ("#198810", "syntax-string"),
        ("#6b6b6f", "syntax-raw"),
        ("#8b41b1", "syntax-property"),
        ("#1d6c76", "syntax-label"),
        ("#16718d", "syntax-label"),
        ("#74747c", "syntax-comment"),
        ("#301414", "syntax-attribute"),
    ] {
        body = body.replace(
            &format!("<span style=\"color: {color}\">"),
            &format!("<span class=\"{class}\">"),
        );
    }
    body
}

fn extract_html_body(html: &str) -> Result<&str> {
    let body = html.find("<body").context("rendered page has no body")?;
    let start = html[body..]
        .find('>')
        .map(|offset| body + offset + 1)
        .context("rendered page has an unterminated body tag")?;
    let end = html
        .rfind("</body>")
        .context("rendered page has no body end")?;
    ensure!(start <= end, "rendered page body is malformed");
    Ok(&html[start..end])
}

fn leading_developer_title(body: &str) -> Result<LeadingDeveloperTitle> {
    let heading = Regex::new(r"(?s)<h2(?:\s[^>]*)?>(?P<body>.*?)</h2>")?;
    let captures = heading
        .captures(body)
        .context("developer Typst note must begin with one level-one title")?;
    let whole = captures.get(0).expect("developer title capture");
    ensure!(
        body[..whole.start()].trim().is_empty() && !heading.is_match(&body[whole.end()..]),
        "developer Typst note must contain exactly one leading level-one title"
    );
    let tags = Regex::new(r"<[^>]+>")?;
    let title = decode_html_text(
        tags.replace_all(
            captures
                .name("body")
                .expect("developer title body capture")
                .as_str(),
            "",
        )
        .trim(),
    );
    Ok(LeadingDeveloperTitle {
        title,
        range: whole.start()..whole.end(),
    })
}

fn page_root_prefix(route: &str) -> String {
    "../".repeat(
        route
            .split('/')
            .filter(|segment| !segment.is_empty())
            .count(),
    )
}

fn product_hero(product: &ProductConfig) -> String {
    let quickstart = product
        .pages
        .iter()
        .find(|page| page.id == "quickstart")
        .expect("product quickstart was validated before rendering");
    format!(
        "<header class=\"product-hero\"><h1>{}</h1><p>{}</p><div class=\"hero-actions\"><a class=\"hero-action primary\" href=\"{}\">Get started</a><a class=\"hero-link\" href=\"reference/\">Reference</a></div></header>",
        escape_html(&product.title),
        escape_html(&product.tagline),
        escape_html(&quickstart.route),
    )
}

/// Places a page outline after the introduction as a direct child of the
/// article: before the top-level element of `body` that is, or contains,
/// `first`, the first heading the outline lists. Without that heading the
/// outline opens the article.
fn insert_inline_outline(mut body: String, first: &HeadingLink, outline: &str) -> String {
    let position = top_level_heading_container(&body, first).unwrap_or(0);
    body.insert_str(position, outline);
    body
}

/// Returns the start of the top-level element of `body` that is, or contains,
/// the `heading` element. Comments, attribute values, and the content of
/// code-like elements never match the heading.
fn top_level_heading_container(body: &str, heading: &HeadingLink) -> Option<usize> {
    let heading_name = format!("h{}", heading.level);
    let escaped_id = escape_html(&heading.id);
    let mut depth = 0_usize;
    let mut container_start = 0;
    let mut cursor = 0;
    while let Some(offset) = body[cursor..].find('<') {
        let start = cursor + offset;
        let rest = &body[start..];
        if rest.starts_with("<!--") {
            cursor = rest.find("-->").map_or(body.len(), |end| start + end + 3);
            continue;
        }
        let Some(tag) = HtmlTag::parse(body, start) else {
            cursor = if rest.starts_with("<!") || rest.starts_with("<?") {
                rest.find('>').map_or(body.len(), |end| start + end + 1)
            } else {
                start + 1
            };
            continue;
        };
        cursor = tag.end;
        if tag.closing {
            depth = depth.saturating_sub(1);
            continue;
        }
        if depth == 0 {
            container_start = start;
        }
        if tag.name.eq_ignore_ascii_case(&heading_name)
            && tag
                .id
                .is_some_and(|id| id == heading.id || id == escaped_id)
        {
            return Some(container_start);
        }
        if OPAQUE_HTML_ELEMENTS
            .iter()
            .any(|name| tag.name.eq_ignore_ascii_case(name))
        {
            cursor = closing_html_tag_end(body, tag.end, tag.name)?;
        } else if !tag.self_closing
            && !VOID_HTML_ELEMENTS
                .iter()
                .any(|name| tag.name.eq_ignore_ascii_case(name))
        {
            depth += 1;
        }
    }
    None
}

/// Returns the end of the first `</name>` tag at or after `from`.
fn closing_html_tag_end(body: &str, from: usize, name: &str) -> Option<usize> {
    let mut cursor = from;
    while let Some(offset) = body[cursor..].find("</") {
        let name_start = cursor + offset + 2;
        let name_end = name_start + name.len();
        if body
            .get(name_start..name_end)
            .is_some_and(|candidate| candidate.eq_ignore_ascii_case(name))
            && body[name_end..].starts_with(|next: char| next == '>' || next.is_ascii_whitespace())
        {
            return body[name_end..].find('>').map(|end| name_end + end + 1);
        }
        cursor = name_start;
    }
    None
}

/// An HTML start or end tag located by [`HtmlTag::parse`].
struct HtmlTag<'a> {
    name: &'a str,
    id: Option<&'a str>,
    closing: bool,
    self_closing: bool,
    /// Byte offset just past the tag's closing `>`.
    end: usize,
}

impl<'a> HtmlTag<'a> {
    /// Parses the tag opening at byte `start` of `html`, honouring quoted
    /// attribute values. Returns `None` when no complete element tag opens there.
    fn parse(html: &'a str, start: usize) -> Option<Self> {
        let bytes = html.as_bytes();
        let mut index = start + 1;
        let closing = bytes.get(index) == Some(&b'/');
        if closing {
            index += 1;
        }
        let name_start = index;
        if !bytes.get(index)?.is_ascii_alphabetic() {
            return None;
        }
        while bytes
            .get(index)
            .is_some_and(|byte| byte.is_ascii_alphanumeric() || *byte == b'-')
        {
            index += 1;
        }
        let name = &html[name_start..index];
        let mut id = None;
        let mut self_closing = false;
        loop {
            match *bytes.get(index)? {
                b'>' => break,
                b'/' => {
                    self_closing = true;
                    index += 1;
                }
                byte if byte.is_ascii_whitespace() => index += 1,
                _ => {
                    self_closing = false;
                    let attribute_start = index;
                    while bytes.get(index).is_some_and(|byte| {
                        !byte.is_ascii_whitespace() && !matches!(byte, b'=' | b'>' | b'/')
                    }) {
                        index += 1;
                    }
                    let attribute = &html[attribute_start..index];
                    if bytes.get(index) != Some(&b'=') {
                        continue;
                    }
                    index += 1;
                    let value = match *bytes.get(index)? {
                        quote @ (b'"' | b'\'') => {
                            let value_start = index + 1;
                            let value_end =
                                value_start + html[value_start..].find(char::from(quote))?;
                            index = value_end + 1;
                            &html[value_start..value_end]
                        }
                        _ => {
                            let value_start = index;
                            while bytes
                                .get(index)
                                .is_some_and(|byte| !byte.is_ascii_whitespace() && *byte != b'>')
                            {
                                index += 1;
                            }
                            &html[value_start..index]
                        }
                    };
                    if attribute.eq_ignore_ascii_case("id") {
                        id = Some(value);
                    }
                }
            }
        }
        Some(Self {
            name,
            id,
            closing,
            self_closing,
            end: index + 1,
        })
    }
}

/// Renders the shared page ending: revision-pinned feedback links, an
/// optional PDF manual link, and the already-escaped `provenance` markup.
fn render_page_footer(
    (source_url, source_label): (&str, &str),
    issue_url: &str,
    manual_href: Option<&str>,
    provenance: &str,
) -> String {
    let manual = manual_href.map_or_else(String::new, |href| {
        format!("<a href=\"{}\">Complete PDF manual</a>", escape_html(href))
    });
    format!(
        "<footer class=\"page-footer\"><nav class=\"page-feedback\" aria-label=\"Documentation feedback\"><a href=\"{}\">{} <span aria-hidden=\"true\">↗</span></a><a href=\"{}\">Report a documentation issue <span aria-hidden=\"true\">↗</span></a>{manual}</nav><p class=\"page-provenance\">{provenance}</p></footer>",
        escape_html(source_url),
        escape_html(source_label),
        escape_html(issue_url),
    )
}

fn promote_heading_hierarchy(body: &mut String) {
    if body.contains("<h1") {
        return;
    }
    for level in 2..=6 {
        *body = body
            .replace(&format!("<h{level}"), &format!("<h{}", level - 1))
            .replace(&format!("</h{level}>"), &format!("</h{}>", level - 1));
    }
}

fn omit_empty_release_headings(body: &str) -> Result<String> {
    let heading = Regex::new(r"(?s)<h(?P<level>[1-6])\b[^>]*>.*?</h[1-6]>")?;
    let headings = heading.captures_iter(body).collect::<Vec<_>>();
    let mut rendered = body.to_owned();
    for (index, current) in headings.iter().enumerate().rev() {
        let whole = current.get(0).expect("release heading capture");
        let next = headings.get(index + 1);
        let end = next.map_or(body.len(), |next| {
            next.get(0).expect("next release heading capture").start()
        });
        // A deeper heading belongs to this release. Keep that parent even when
        // its content starts immediately with a Fixed/Added/etc. subsection.
        if next.is_none_or(|next| next["level"] <= current["level"])
            && body[whole.end()..end].trim().is_empty()
        {
            rendered.replace_range(whole.range(), "");
        }
    }
    Ok(rendered)
}

fn rewrite_page_links(body: &str, docs_root: &str) -> Result<String> {
    if docs_root.is_empty() {
        return Ok(body.to_owned());
    }
    let attribute = Regex::new(r#"(?P<name>href|src)=\"(?P<target>[^\"]+)\""#)?;
    Ok(attribute
        .replace_all(body, |captures: &regex::Captures<'_>| {
            let name = captures.name("name").expect("attribute name").as_str();
            let target = captures.name("target").expect("attribute target").as_str();
            let external = target.starts_with('#')
                || target.starts_with('/')
                || target.starts_with("//")
                || target
                    .split(':')
                    .next()
                    .is_some_and(|scheme| matches!(scheme, "http" | "https" | "mailto" | "data"));
            if external {
                format!("{name}=\"{target}\"")
            } else {
                format!("{name}=\"{docs_root}{target}\"")
            }
        })
        .into_owned())
}

fn inject_heading_ids(body: &str) -> Result<(String, Vec<HeadingLink>)> {
    let heading = Regex::new(r"(?s)<h(?P<level>[1-6])(?P<attrs>[^>]*)>(?P<body>.*?)</h[1-6]>")?;
    let id_attribute = Regex::new(r#"\sid=\"(?P<id>[^\"]+)\""#)?;
    let tags = Regex::new(r"<[^>]+>")?;
    let mut used = BTreeSet::new();
    let mut headings = Vec::new();
    let mut rendered = String::with_capacity(body.len() + 256);
    let mut cursor = 0;
    for captures in heading.captures_iter(body) {
        let whole = captures.get(0).expect("heading capture exists");
        let level = captures
            .name("level")
            .expect("heading level exists")
            .as_str()
            .parse::<u8>()?;
        let attrs = captures
            .name("attrs")
            .expect("heading attributes exist")
            .as_str();
        let heading_body = captures.name("body").expect("heading body exists").as_str();
        let title = decode_html_text(tags.replace_all(heading_body, "").trim());
        let mut id = id_attribute
            .captures(attrs)
            .and_then(|captures| captures.name("id").map(|id| id.as_str().to_owned()))
            .unwrap_or_else(|| slug(&title));
        if id.is_empty() {
            id = "section".to_owned();
        }
        if !used.insert(id.clone()) {
            let base = id.clone();
            let mut suffix = 2;
            while !used.insert(format!("{base}-{suffix}")) {
                suffix += 1;
            }
            id = format!("{base}-{suffix}");
        }
        rendered.push_str(&body[cursor..whole.start()]);
        if id_attribute.is_match(attrs) {
            rendered.push_str(whole.as_str());
        } else {
            rendered.push_str(&format!(
                "<h{level}{attrs} id=\"{}\">{heading_body}</h{level}>",
                escape_html(&id)
            ));
        }
        headings.push(HeadingLink { level, title, id });
        cursor = whole.end();
    }
    rendered.push_str(&body[cursor..]);
    Ok((rendered, headings))
}

fn rendered_article_search_text(html: &str) -> Result<String> {
    const ARTICLE: &str = "<article class=\"docs-article\">";
    let start = html
        .find(ARTICLE)
        .map(|start| start + ARTICLE.len())
        .context("rendered page has no documentation article")?;
    let end = html
        .rfind("</article>")
        .context("rendered page has no documentation article end")?;
    ensure!(start <= end, "rendered documentation article is malformed");
    // Inline outlines repeat the headings and add an "On this page" label;
    // disclosure labels for module notes are navigation, not content.
    let ignored = Regex::new(
        r#"(?is)<details\b[^>]*\bclass="(?:docs|developer)-inline-toc"[^>]*>.*?</details>|<details\b[^>]*\bclass="reference-module-notes"[^>]*>\s*<summary\b[^>]*>.*?</summary>|<nav\b[^>]*>.*?</nav>|<pre\b[^>]*>.*?</pre>|<script\b[^>]*>.*?</script>|<style\b[^>]*>.*?</style>"#,
    )?;
    let tags = Regex::new(r"(?is)<[^>]+>")?;
    let without_noise = ignored.replace_all(&html[start..end], " ");
    Ok(decode_html_text(&tags.replace_all(&without_noise, " "))
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" "))
}

fn append_rendered_page_search(
    product: &ProductConfig,
    page: &PageConfig,
    page_href: &str,
    html: &str,
    entries: &mut Vec<SearchEntry>,
) -> Result<()> {
    const ARTICLE: &str = "<article class=\"docs-article\">";
    let body = if let Some(start) = html.find(ARTICLE).map(|start| start + ARTICLE.len()) {
        let end = html
            .rfind("</article>")
            .context("rendered page has no documentation article end")?;
        ensure!(start <= end, "rendered documentation article is malformed");
        &html[start..end]
    } else {
        extract_html_body(html)?
    };
    let (_, headings) = inject_heading_ids(body)?;
    let typst_scope = page
        .route
        .strip_prefix("reference/typst/")
        .map(|route| route.trim_matches('/'))
        .filter(|route| !route.is_empty() && !route.contains('/'));
    let module_scope = typst_scope.filter(|scope| matches!(*scope, "graph" | "subgraph"));
    let mut in_generated_reference = false;
    for heading in headings {
        if heading.level == 2 && module_scope == Some(heading.title.as_str()) {
            in_generated_reference = true;
        }
        if heading.level < 2
            || heading.title == page.title
            || page.group == "Typst API" && (heading.level > 3 || heading.title == "Parameters")
        {
            continue;
        }
        let title = if heading.level == 3 && heading.id.contains('.') {
            heading.id.clone()
        } else if let Some(scope) =
            module_scope.filter(|_| in_generated_reference && heading.level == 3)
        {
            format!("{scope}.{}", heading.title)
        } else {
            heading.title
        };
        entries.push(SearchEntry {
            title,
            summary: format!("{} · {}", product.title, page.title),
            href: format!("{page_href}#{}", heading.id),
            kind: page.group.to_lowercase(),
            text: String::new(),
        });
    }
    Ok(())
}

fn render_product_breadcrumbs(
    product: &ProductConfig,
    page: &SitePage,
    product_root: &str,
    docs_root: &str,
    generated_pages: &[SitePage],
) -> String {
    if page.route.is_empty() {
        return String::new();
    }
    let site_pages = product_site_pages(product);
    let find_route_title = |route: &str| -> Option<&str> {
        site_pages
            .iter()
            .chain(generated_pages.iter())
            .find(|candidate| candidate.route == route)
            .map(|candidate| candidate.title.as_str())
    };
    let mut parts = vec![format!(
        "<a href=\"{}\">{}</a>",
        escape_html(product_root),
        escape_html(&product.title)
    )];
    let segments = page
        .route
        .trim_end_matches('/')
        .split('/')
        .collect::<Vec<_>>();
    let mut matched_ancestor = false;
    let mut prefix = String::new();
    for segment in &segments[..segments.len().saturating_sub(1)] {
        prefix.push_str(segment);
        prefix.push('/');
        if let Some(title) = find_route_title(&prefix) {
            let label = if prefix.starts_with("reference/python/") && prefix != "reference/python/"
            {
                title.strip_suffix(" Python API").unwrap_or(title)
            } else {
                title
            };
            parts.push(format!(
                "<a href=\"{}{}\">{}</a>",
                escape_html(docs_root),
                escape_html(&prefix),
                escape_html(label)
            ));
            matched_ancestor = true;
        }
    }
    if !matched_ancestor && page.group != page.title {
        parts.push(escape_html(&page.group));
    }
    parts.push(escape_html(&page.title));
    format!(
        "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\">{}</nav>",
        parts.join(" / ")
    )
}

fn render_page_navigation(
    previous: Option<&SitePage>,
    next: Option<&SitePage>,
    docs_root: &str,
) -> String {
    if previous.is_none() && next.is_none() {
        return String::new();
    }
    // Only existing neighbours are emitted; CSS keeps a lone Next link at the end.
    let link = |page: &SitePage, class: &str, label: &str| {
        format!(
            "<a class=\"{class}\" href=\"{}{}\"><span class=\"page-nav-label\">{label}</span><span class=\"page-nav-title\">{}</span></a>",
            escape_html(docs_root),
            escape_html(&page.route),
            escape_html(&page.title)
        )
    };
    let previous = previous.map_or_else(String::new, |page| {
        link(page, "page-nav-link previous", "← Previous")
    });
    let next = next.map_or_else(String::new, |page| {
        link(page, "page-nav-link next", "Next →")
    });
    format!(
        "<nav class=\"page-nav\" aria-label=\"Documentation pagination\">{previous}{next}</nav>"
    )
}

fn catalog_surface_items(scope: &DocScope, supported: bool) -> Vec<(Vec<String>, &DocItem)> {
    fn collect<'a>(
        scope: &'a DocScope,
        path: &mut Vec<String>,
        supported: bool,
        items: &mut Vec<(Vec<String>, &'a DocItem)>,
    ) {
        items.extend(
            scope
                .items
                .values()
                .filter(|item| item.supported == supported)
                .map(|item| (path.clone(), item)),
        );
        for child in scope.scopes.values() {
            path.push(child.id.clone());
            collect(child, path, supported, items);
            path.pop();
        }
    }

    let mut items = Vec::new();
    collect(scope, &mut Vec::new(), supported, &mut items);
    items
}

fn python_item_routes(catalog: &DocCatalog) -> BTreeMap<String, String> {
    let items = catalog_surface_items(&catalog.root, true);
    items
        .into_iter()
        .map(|(path, item)| {
            let anchor = api_item_anchor(&path, item);
            let mut segments = path
                .iter()
                .filter(|segment| segment.as_str() != "exports")
                .cloned()
                .collect::<Vec<_>>();
            segments.push(python_item_disambiguated_segment(item, &item.name));
            (
                anchor,
                format!(
                    "reference/python/{}/{}/",
                    catalog.component.id,
                    segments.join("/")
                ),
            )
        })
        .collect()
}

fn python_item_links(
    catalog: &DocCatalog,
    routes: &BTreeMap<String, String>,
) -> BTreeMap<String, String> {
    let mut candidates = BTreeMap::<String, Vec<String>>::new();
    for (path, item) in catalog_surface_items(&catalog.root, true) {
        candidates
            .entry(item.name.clone())
            .or_default()
            .push(routes[&api_item_anchor(&path, item)].clone());
    }
    candidates
        .into_iter()
        .filter_map(|(name, routes)| {
            (routes.len() == 1).then(|| (name, routes.into_iter().next().unwrap()))
        })
        .collect()
}

fn api_item_kind_label(kind: alphal00p_docs_schema::DocItemKind) -> &'static str {
    match kind {
        alphal00p_docs_schema::DocItemKind::Function
        | alphal00p_docs_schema::DocItemKind::PythonFunction => "Function",
        alphal00p_docs_schema::DocItemKind::Type => "Type",
        alphal00p_docs_schema::DocItemKind::Trait => "Trait",
        alphal00p_docs_schema::DocItemKind::ExportedMacro => "Macro",
        alphal00p_docs_schema::DocItemKind::Method => "Method",
        alphal00p_docs_schema::DocItemKind::Field => "Field",
        alphal00p_docs_schema::DocItemKind::Variant => "Variant",
        alphal00p_docs_schema::DocItemKind::Command => "Command",
        alphal00p_docs_schema::DocItemKind::Setting => "Setting",
        alphal00p_docs_schema::DocItemKind::PythonClass => "Class",
        alphal00p_docs_schema::DocItemKind::PythonConstant => "Constant",
        alphal00p_docs_schema::DocItemKind::ContentPage => "Page",
    }
}

fn link_python_symbols(html: &str, links: &BTreeMap<String, String>) -> String {
    if links.is_empty() {
        return html.to_owned();
    }

    let mut rendered = String::new();
    let mut cursor = 0;
    let mut anchor_depth = 0_u32;
    let mut pre_depth = 0_u32;
    while cursor < html.len() {
        if html[cursor..].starts_with('<') {
            let Some(offset) = html[cursor..].find('>') else {
                rendered.push_str(&html[cursor..]);
                break;
            };
            let end = cursor + offset + 1;
            let tag = &html[cursor..end];
            if tag == "</a>" {
                anchor_depth = anchor_depth.saturating_sub(1);
            } else if tag.starts_with("<a ") || tag == "<a>" {
                anchor_depth += 1;
            } else if tag == "</pre>" {
                pre_depth = pre_depth.saturating_sub(1);
            } else if tag.starts_with("<pre ") || tag == "<pre>" {
                pre_depth += 1;
            }
            rendered.push_str(tag);
            cursor = end;
            continue;
        }
        if html[cursor..].starts_with('&')
            && let Some(offset) = html[cursor..].find(';')
        {
            let end = cursor + offset + 1;
            rendered.push_str(&html[cursor..end]);
            cursor = end;
            continue;
        }
        if anchor_depth == 0 && pre_depth == 0 {
            let token_end = html[cursor..]
                .char_indices()
                .find(|(_, character)| character.is_whitespace() || *character == '<')
                .map_or(html.len(), |(offset, _)| cursor + offset);
            let token = &html[cursor..token_end];
            let uri_scheme = token.split_once(':').is_some_and(|(scheme, _)| {
                scheme
                    .chars()
                    .next()
                    .is_some_and(|character| character.is_ascii_alphabetic())
                    && scheme.chars().all(|character| {
                        character.is_ascii_alphanumeric() || matches!(character, '+' | '-' | '.')
                    })
            });
            if uri_scheme
                || token
                    .get(..4)
                    .is_some_and(|prefix| prefix.eq_ignore_ascii_case("www."))
                || token.contains('/')
            {
                rendered.push_str(token);
                cursor = token_end;
                continue;
            }
        }

        let character = html[cursor..].chars().next().expect("valid HTML cursor");
        if anchor_depth == 0
            && pre_depth == 0
            && (character == '_' || character.is_ascii_alphabetic())
        {
            let end = html[cursor..]
                .char_indices()
                .take_while(|(_, character)| *character == '_' || character.is_ascii_alphanumeric())
                .last()
                .map_or(cursor + character.len_utf8(), |(offset, character)| {
                    cursor + offset + character.len_utf8()
                });
            let identifier = &html[cursor..end];
            if let Some(target) = links.get(identifier) {
                rendered.push_str(&format!(
                    "<a href=\"{}\">{identifier}</a>",
                    escape_html(target),
                ));
            } else {
                rendered.push_str(identifier);
            }
            cursor = end;
            continue;
        }
        rendered.push(character);
        cursor += character.len_utf8();
    }
    rendered
}

fn render_signature_code(signature: &str, links: &BTreeMap<String, String>) -> String {
    // Break qualified names and nested types at syntax boundaries. Insert these
    // before linking so markup and destinations never acquire break elements.
    let escaped = escape_html(signature)
        .replace('.', ".<wbr>")
        .replace('[', "[<wbr>")
        .replace(',', ",<wbr>");
    link_python_symbols(&escaped, links)
}

fn python_human_callable_signature(signature: &str) -> String {
    let signature = signature.trim().trim_end_matches(':').trim_end();
    let (prefix, callable) = signature
        .strip_prefix("async def ")
        .map_or(("", signature), |signature| ("async ", signature));
    let callable = callable.strip_prefix("def ").unwrap_or(callable);
    let Some(opening) = callable.find('(') else {
        return format!("{prefix}{callable}");
    };
    let Some(closing) = matching_python_parenthesis(callable, opening) else {
        return format!("{prefix}{callable}");
    };
    let parameters = callable[opening + 1..closing].trim();
    let parameters = ["self", "cls"].into_iter().find_map(|receiver| {
        (parameters == receiver).then_some("").or_else(|| {
            parameters
                .strip_prefix(&format!("{receiver},"))
                .map(str::trim_start)
        })
    });
    format!(
        "{prefix}{}({}){}",
        &callable[..opening],
        parameters.unwrap_or(&callable[opening + 1..closing]),
        &callable[closing + 1..],
    )
}

fn matching_python_parenthesis(signature: &str, opening: usize) -> Option<usize> {
    let mut depth = 0_u32;
    let mut quote = None;
    let mut escaped = false;
    for (offset, character) in signature[opening..].char_indices() {
        if let Some(active_quote) = quote {
            if escaped {
                escaped = false;
            } else if character == '\\' {
                escaped = true;
            } else if character == active_quote {
                quote = None;
            }
            continue;
        }
        if matches!(character, '\'' | '"') {
            quote = Some(character);
        } else if character == '(' {
            depth += 1;
        } else if character == ')' {
            depth -= 1;
            if depth == 0 {
                return Some(opening + offset);
            }
        }
    }
    None
}

fn python_constructor(item: &DocItem) -> Option<&DocMember> {
    (item.kind == alphal00p_docs_schema::DocItemKind::PythonClass)
        .then(|| {
            item.members.iter().find(|member| {
                member.name == "__new__" && member.kind == DocMemberKind::AssociatedFunction
            })
        })
        .flatten()
}

fn python_member_callable_signature(member: &DocMember) -> Option<&str> {
    member.signature.as_deref().or_else(|| {
        member
            .members
            .iter()
            .filter(|member| member.kind == DocMemberKind::Overload)
            .find_map(|member| member.signature.as_deref())
    })
}

fn python_item_display_signature(item: &DocItem) -> Option<String> {
    if item.kind != alphal00p_docs_schema::DocItemKind::PythonClass {
        return item
            .signature
            .as_deref()
            .map(python_human_callable_signature);
    }
    let Some(signature) = python_constructor(item).and_then(python_member_callable_signature)
    else {
        return Some(format!("{}()", item.name));
    };
    let signature = python_human_callable_signature(signature);
    let opening = signature.find('(')?;
    let closing = matching_python_parenthesis(&signature, opening)?;
    Some(format!("{}{}", item.name, &signature[opening..=closing]))
}

fn python_property_display_signature(member: &DocMember) -> String {
    let annotation = match member.kind {
        DocMemberKind::Getter => member.signature.as_deref().and_then(|signature| {
            let signature = python_human_callable_signature(signature);
            let closing = matching_python_parenthesis(&signature, signature.find('(')?)?;
            signature[closing + 1..]
                .trim()
                .strip_prefix("->")
                .map(str::trim)
                .filter(|annotation| !annotation.is_empty())
                .map(str::to_owned)
        }),
        DocMemberKind::Setter => member
            .members
            .iter()
            .find(|member| member.kind == DocMemberKind::Parameter)
            .and_then(|member| member.signature.clone()),
        _ => None,
    };
    annotation.map_or_else(
        || member.name.clone(),
        |annotation| format!("{}: {annotation}", member.name),
    )
}

fn python_member_display_signature(member: &DocMember) -> Option<String> {
    match member.kind {
        DocMemberKind::Getter | DocMemberKind::Setter => {
            Some(python_property_display_signature(member))
        }
        DocMemberKind::Method | DocMemberKind::AssociatedFunction | DocMemberKind::Overload => {
            member
                .signature
                .as_deref()
                .map(python_human_callable_signature)
        }
        _ => member.signature.clone(),
    }
}

fn python_associated_function_label(member: &DocMember) -> &'static str {
    let Some(signature) = python_member_callable_signature(member) else {
        return "Class or static method";
    };
    let Some(opening) = signature.find('(') else {
        return "Class or static method";
    };
    let Some(closing) = matching_python_parenthesis(signature, opening) else {
        return "Class or static method";
    };
    let parameters = signature[opening + 1..closing].trim_start();
    if parameters == "cls" || parameters.starts_with("cls,") {
        "Class method"
    } else {
        "Static method"
    }
}

/// Splits a multi-paragraph module docstring into its leading summary paragraph
/// and the remaining extended documentation. Single-paragraph docstrings, and
/// docstrings that open with a heading or example, stay whole.
fn split_module_docstring_summary(
    docs: &alphal00p_docs_schema::DocText,
) -> Option<(
    alphal00p_docs_schema::DocText,
    alphal00p_docs_schema::DocText,
)> {
    let lines = docs.body.lines().collect::<Vec<_>>();
    let start = lines.iter().position(|line| !line.trim().is_empty())?;
    let end = lines[start..]
        .iter()
        .position(|line| line.trim().is_empty())
        .map(|offset| start + offset)?;
    let opening = lines[start].trim_start();
    if opening.starts_with('#') || opening.starts_with(">>>") || opening.starts_with("```") {
        return None;
    }
    let notes = lines[end..].join("\n");
    if notes.trim().is_empty() {
        return None;
    }
    Some((
        alphal00p_docs_schema::DocText::new(docs.format, lines[start..end].join("\n")),
        alphal00p_docs_schema::DocText::new(docs.format, notes.trim_matches('\n')),
    ))
}

fn render_python_catalog_for_module(
    catalog: &DocCatalog,
    module: &str,
    stub_name: &str,
    git_commit: &str,
) -> String {
    let supported = catalog_surface_items(&catalog.root, true);
    let routes = python_item_routes(catalog);
    let item_links = python_item_links(catalog, &routes);
    let mut body = format!(
        "<p><code>{}</code> · version {}</p>",
        escape_html(module),
        escape_html(&catalog.component.version),
    );
    // The module docstring already opens with its summary sentence. Extended
    // prose and examples follow in a closed disclosure so the symbol filter
    // stays near the top of the page.
    if let Some(docs) = &catalog.root.docs {
        if let Some((summary, notes)) = split_module_docstring_summary(docs) {
            let notes = render_doc_text(&notes, 2);
            let label = if notes.contains("<pre") {
                "Module notes and example"
            } else {
                "Module notes"
            };
            body.push_str(&render_doc_text(&summary, 2));
            body.push_str(&format!(
                "<details class=\"reference-module-notes\"><summary>{label}</summary>{notes}</details>"
            ));
        } else {
            body.push_str(&render_doc_text(docs, 2));
        }
    } else if let Some(summary) = &catalog.root.summary {
        body.push_str(&format!("<p>{}</p>", escape_html(summary)));
    }
    let filter_id = format!("{}-symbol-filter", slug(&catalog.component.id));
    body.push_str(&format!(
        "<section id=\"python-inventory-title\" aria-label=\"Module symbols\" data-reference-filter-root><div class=\"reference-tools\"><label for=\"{}\">Filter symbols</label><input id=\"{}\" type=\"search\" data-reference-filter data-reference-filter-noun=\"symbols\" placeholder=\"Try a class, function, or constant name\"><output data-reference-filter-count aria-live=\"polite\"></output></div><div class=\"api-symbol-list\" data-reference-filter-scope>",
        escape_html(&filter_id),
        escape_html(&filter_id),
    ));
    for (path, item) in &supported {
        let anchor = api_item_anchor(path, item);
        let route = &routes[&anchor];
        let kind = api_item_kind_label(item.kind);
        let member_count = python_member_count(&item.members, &anchor);
        let member_meta = if member_count == 0 {
            String::new()
        } else {
            format!(
                "<span class=\"api-symbol-meta\">{member_count} member{}</span>",
                if member_count == 1 { "" } else { "s" },
            )
        };
        let summary = item.summary.clone().or_else(|| {
            item.docs.as_ref().and_then(|docs| {
                docs.body
                    .lines()
                    .map(str::trim)
                    .find(|line| !line.is_empty())
                    .map(str::to_owned)
            })
        });
        body.push_str(&format!(
            "<a class=\"legacy-reference-anchor\" id=\"{}\" href=\"{}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>",
            escape_html(&anchor),
            escape_html(route),
        ));
        append_python_legacy_member_links(&item.members, &anchor, route, &mut body);
        body.push_str(&format!(
            "<article class=\"api-symbol-card\" data-reference-entry data-reference-search=\"{}\"><div><span class=\"api-kind\">{kind}</span><strong class=\"api-symbol-name\"><a href=\"{}\"><code>{}</code></a></strong>{}</div>{member_meta}</article>",
            escape_html(&format!("{} {} {}", item.name, item.title, kind)),
            escape_html(route),
            escape_html(&item.name),
            summary
                .map(|summary| format!("<p>{}</p>", escape_html(&summary)))
                .unwrap_or_default(),
        ));
    }
    body.push_str("</div></section>");
    body.push_str(&format!(
        "<nav class=\"reference-guide-links\" aria-label=\"Python module resources\"><a href=\"quickstart/python/\">{}</a><a href=\"reference/interfaces/\">Python interface guide</a><a href=\"reference/python/\">All Python modules</a><a href=\"reference/python/{}\" download>Download <code>{}</code></a><a href=\"https://github.com/alphal00p/gammaloop/blob/{}/docs/api/python/{}\">Stub source</a></nav>",
        escape_html(&interface_guide_title(&catalog.product.title, "python")),
        escape_html(stub_name),
        escape_html(stub_name),
        escape_html(git_commit),
        escape_html(stub_name),
    ));
    if !catalog.component.features.is_empty() {
        body.push_str(&format!(
            "<p><strong>Source-build provenance:</strong> this catalog was generated with {}. These are binding build inputs, not Python call arguments.</p>",
            catalog
                .component
                .features
                .iter()
                .map(|feature| format!("<code>{}</code>", escape_html(feature)))
                .collect::<Vec<_>>()
                .join(", "),
        ));
    }
    link_python_symbols(&body, &item_links)
}

fn append_python_legacy_member_links(
    members: &[DocMember],
    parent_anchor: &str,
    route: &str,
    body: &mut String,
) {
    for (member, anchor) in anchored_api_members(members, parent_anchor) {
        body.push_str(&format!(
            "<a class=\"legacy-reference-anchor\" id=\"{}\" href=\"{}#{}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>",
            escape_html(&anchor),
            escape_html(route),
            escape_html(&anchor),
        ));
        append_python_legacy_member_links(&member.members, &anchor, route, body);
    }
}

type ReferenceSibling<'a> = Option<(&'a str, &'a str)>;

/// Member count at which a Python symbol page gains a member filter.
const PYTHON_MEMBER_FILTER_THRESHOLD: usize = 10;

/// Counts the member detail cards a Python symbol page renders: overloads,
/// the constructor, and setters folded into their property are not cards.
fn python_member_count(members: &[DocMember], parent_anchor: &str) -> usize {
    let anchored = anchored_api_members(members, parent_anchor);
    let (_, paired_setters) = paired_property_setters(&anchored);
    anchored
        .iter()
        .enumerate()
        .filter(|(index, (member, _))| {
            member.kind != DocMemberKind::Overload
                && member.name != "__new__"
                && !paired_setters.contains(index)
        })
        .count()
}

/// Filter text for a member detail card: its name, kind, and summary,
/// falling back to the setter's summary for a property.
fn python_member_search_text(member: &DocMember, kind: &str, setter: Option<&DocMember>) -> String {
    let summary = python_member_summary(member, setter).unwrap_or_default();
    format!("{} {kind} {summary}", member.name)
        .trim()
        .to_owned()
}

fn python_member_summary(member: &DocMember, setter: Option<&DocMember>) -> Option<String> {
    member
        .docs
        .as_ref()
        .map(|docs| compact_help_summary(&docs.body))
        .filter(|summary| !summary.is_empty())
        .or_else(|| {
            setter
                .and_then(|setter| setter.docs.as_ref())
                .map(|docs| compact_help_summary(&docs.body))
                .filter(|summary| !summary.is_empty())
        })
}

/// Renders the member jump overview. With `filtered`, each group and link
/// names the member detail card it follows, so a member filter hides them
/// in lockstep with the cards.
fn render_python_member_index(
    members: &[DocMember],
    parent_anchor: &str,
    filtered: bool,
) -> String {
    let anchored = anchored_api_members(members, parent_anchor);
    let (property_setters, paired_setters) = paired_property_setters(&anchored);
    let mut attributes = Vec::new();
    let mut methods = Vec::new();
    let mut class_methods = Vec::new();
    let mut types = Vec::new();
    let mut values = Vec::new();
    for (index, (member, anchor)) in anchored.iter().enumerate() {
        if member.name == "__new__"
            || member.kind == DocMemberKind::Overload
            || paired_setters.contains(&index)
        {
            continue;
        }
        let setter = property_setters
            .get(&index)
            .map(|setter| (anchored[*setter].0, anchored[*setter].1.as_str()));
        let entry = (member, anchor, setter);
        match member.kind {
            DocMemberKind::Getter | DocMemberKind::Setter | DocMemberKind::Field => {
                attributes.push(entry)
            }
            DocMemberKind::Method => methods.push(entry),
            DocMemberKind::AssociatedFunction => class_methods.push(entry),
            DocMemberKind::AssociatedType => types.push(entry),
            DocMemberKind::Variant | DocMemberKind::AssociatedConst => values.push(entry),
            DocMemberKind::Parameter | DocMemberKind::Overload => {}
        }
    }
    let groups = [
        ("Attributes", attributes),
        ("Methods", methods),
        ("Class and static methods", class_methods),
        ("Types", types),
        ("Values", values),
    ];
    if groups.iter().all(|(_, members)| members.is_empty()) {
        return String::new();
    }
    let mut body = "<nav class=\"reference-jump-nav\" aria-labelledby=\"member-overview-title\"><h2 id=\"member-overview-title\">Member overview</h2><div class=\"reference-jump-groups\">".to_owned();
    for (title, members) in groups {
        if members.is_empty() {
            continue;
        }
        body.push_str(&format!(
            "<section class=\"reference-jump-group\"{}><h3>{title}</h3><ul class=\"reference-jump-list\">",
            if filtered {
                " data-reference-jump-group"
            } else {
                ""
            },
        ));
        for (member, anchor, setter) in members {
            let label = match member.kind {
                DocMemberKind::Getter if setter.is_some() => "read/write",
                DocMemberKind::Getter => "read-only",
                DocMemberKind::AssociatedFunction => python_associated_function_label(member),
                DocMemberKind::AssociatedType => "type",
                DocMemberKind::AssociatedConst => "constant",
                DocMemberKind::Variant => "value",
                DocMemberKind::Field => "attribute",
                DocMemberKind::Method => "method",
                _ => "member",
            };
            let summary = python_member_summary(member, setter.map(|(setter, _)| setter))
                .map(|summary| {
                    format!(
                        "<span class=\"reference-jump-summary\">{}</span>",
                        escape_html(&summary),
                    )
                })
                .unwrap_or_default();
            // A read/write property card sits inside its setter's anchor
            // alias wrapper, which is then the filter entry.
            let jump_target = if filtered {
                format!(
                    " data-reference-jump-target=\"{}\"",
                    escape_html(setter.map_or(anchor.as_str(), |(_, setter_anchor)| setter_anchor)),
                )
            } else {
                String::new()
            };
            body.push_str(&format!(
                "<li><a href=\"#{}\"{jump_target}><span><code>{}</code>{summary}</span><small>{}</small></a></li>",
                escape_html(anchor),
                escape_html(&member.name),
                escape_html(label),
            ));
        }
        body.push_str("</ul></section>");
    }
    body.push_str("</div></nav>");
    body
}

fn render_python_item_page(
    catalog: &DocCatalog,
    module: &str,
    symbol: (&[String], &DocItem),
    stub_name: &str,
    git_commit: &str,
    routes: &BTreeMap<String, String>,
    siblings: (ReferenceSibling<'_>, ReferenceSibling<'_>),
) -> String {
    let (path, item) = symbol;
    let (previous, next) = siblings;
    let anchor = api_item_anchor(path, item);
    let anchored_members = anchored_api_members(&item.members, &anchor);
    let constructor = python_constructor(item).and_then(|_| {
        anchored_members.iter().find(|(member, _)| {
            member.name == "__new__" && member.kind == DocMemberKind::AssociatedFunction
        })
    });
    let current_route = &routes[&anchor];
    let mut item_links = python_item_links(catalog, routes);
    item_links.retain(|_, route| route != current_route);
    let kind = api_item_kind_label(item.kind);
    let module_route = format!("reference/python/{}/", catalog.component.id);
    let (workflow_route, workflow_title) = match catalog.product.id.as_str() {
        "gammaloop" => (
            "guides/events-and-observables/",
            "Events and observables workflow",
        ),
        "linnet" => ("guides/algorithms/", "Graph algorithms workflow"),
        "spenso" => ("guides/python/", "Python tensor workflow"),
        "idenso" => ("guides/algebra/", "Algebra and rewrites workflow"),
        "vakint" => ("guides/evaluation/", "Matching and evaluation workflow"),
        _ => ("quickstart/", "Getting started"),
    };
    let mut body = format!(
        "<span id=\"{}\" aria-hidden=\"true\"></span><p class=\"reference-context\"><a href=\"{}\"><code>{}</code></a> <span aria-hidden=\"true\">/</span> {kind}</p><nav class=\"reference-guide-links\" aria-label=\"Python reference navigation\"><a href=\"reference/interfaces/\">Python interface guide</a><a href=\"{}\">{}</a></nav>",
        escape_html(&anchor),
        escape_html(&module_route),
        escape_html(module),
        escape_html(workflow_route),
        escape_html(workflow_title),
    );
    if let Some(summary) = item.summary.as_ref().filter(|_| item.docs.is_none()) {
        body.push_str(&format!(
            "<p class=\"reference-lede\">{}</p>",
            escape_html(summary)
        ));
    }
    if let Some(signature) = python_item_display_signature(item) {
        body.push_str(&format!(
            "<div class=\"reference-copy-row\"><pre class=\"api-signature\" id=\"{}-signature\"><code data-lang=\"python\">{}</code></pre><button type=\"button\" data-copy-target=\"{}-signature\">Copy signature</button></div>",
            escape_html(&anchor),
            render_signature_code(&signature, &item_links),
            escape_html(&anchor),
        ));
    }
    let additional_features = item
        .required_features
        .iter()
        .filter(|feature| !catalog.component.features.contains(*feature))
        .collect::<Vec<_>>();
    if !additional_features.is_empty() {
        body.push_str(&format!(
            "<p class=\"api-feature-requirement\"><strong>Additional source-build feature{}:</strong> This binding is generated when {} {} enabled.</p>",
            if additional_features.len() == 1 {
                ""
            } else {
                "s"
            },
            additional_features
                .iter()
                .map(|feature| format!("<code>{}</code>", escape_html(feature)))
                .collect::<Vec<_>>()
                .join(", "),
            if additional_features.len() == 1 {
                "is"
            } else {
                "are"
            },
        ));
    }
    if let Some(docs) = &item.docs {
        body.push_str(&render_doc_text(docs, 2));
    } else if item.summary.is_none() {
        body.push_str(
            "<p class=\"reference-missing\">No description is available for this export.</p>",
        );
    }
    if let Some((constructor, constructor_anchor)) = constructor {
        body.push_str(&format!(
            "<section class=\"api-constructor\" id=\"{}\"><header class=\"reference-detail-heading\"><h2>Constructor</h2><a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to the constructor\">#</a></header>",
            escape_html(constructor_anchor),
            escape_html(constructor_anchor),
        ));
        if let Some(docs) = &constructor.docs {
            body.push_str(&render_doc_text_omitting_parameters(
                docs,
                3,
                constructor
                    .members
                    .iter()
                    .any(|member| member.kind == DocMemberKind::Parameter),
            ));
        }
        render_member_parameters(&constructor.members, 2, &item_links, &mut body);
        body.push_str("</section>");
    }
    for example in &item.examples {
        body.push_str(&format!(
            "<h2>{}</h2><pre><code data-lang=\"{}\">{}</code></pre>",
            escape_html(&example.title),
            escape_html(&example.language),
            escape_html(&example.code),
        ));
    }
    if !item.params.is_empty() {
        body.push_str("<h2>Parameters</h2><div class=\"reference-table-wrap\"><table class=\"api-parameter-table\" role=\"table\"><thead role=\"rowgroup\"><tr role=\"row\"><th scope=\"col\">Name</th><th scope=\"col\">Type</th><th scope=\"col\">Default</th><th scope=\"col\">Description</th></tr></thead><tbody role=\"rowgroup\">");
        for parameter in &item.params {
            let default = match parameter.default.as_deref() {
                Some("...") => "runtime default",
                Some(default) => default,
                None => "—",
            };
            let docs = parameter
                .docs
                .as_ref()
                .map(|docs| render_doc_text(docs, 3))
                .unwrap_or_else(|| {
                    "<span aria-label=\"No description available\">—</span>".to_owned()
                });
            body.push_str(&format!(
                "<tr role=\"row\"><th scope=\"row\" role=\"rowheader\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Name</span><code>{}</code>{}</th><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Type</span><code>{}</code></td><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Default</span><code>{}</code></td><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Description</span>{}</td></tr>",
                escape_html(&parameter.name),
                if parameter.required {
                    " <span class=\"api-kind\">required</span>"
                } else {
                    ""
                },
                render_signature_code(parameter.ty.as_deref().unwrap_or("—"), &item_links),
                escape_html(default),
                docs,
            ));
        }
        body.push_str("</tbody></table></div>");
    }
    if let Some(returns) = &item.returns {
        body.push_str("<h2>Returns</h2>");
        body.push_str(&render_doc_text(returns, 3));
    }
    let has_member_details = item
        .members
        .iter()
        .any(|member| member.kind != DocMemberKind::Parameter && member.name != "__new__");
    let member_count = python_member_count(&item.members, &anchor);
    // Dense symbols get a member filter over the jump overview and the detail
    // cards. The filter root is a direct child of the article, so the page
    // outline still lands before it.
    let filtered = has_member_details && member_count >= PYTHON_MEMBER_FILTER_THRESHOLD;
    if filtered {
        body.push_str(&format!(
            "<div data-reference-filter-root><div class=\"reference-tools\"><label for=\"member-filter\">Filter members</label><input id=\"member-filter\" type=\"search\" data-reference-filter data-reference-filter-noun=\"members\" placeholder=\"Filter by name or summary\"><output data-reference-filter-count aria-live=\"polite\">{member_count} members</output></div>"
        ));
    }
    body.push_str(&render_python_member_index(
        &item.members,
        &anchor,
        filtered,
    ));
    if has_member_details {
        body.push_str(if filtered {
            "<div data-reference-filter-scope><section data-reference-group><h2>Member details</h2><div class=\"api-member-list\">"
        } else {
            "<h2>Member details</h2><div class=\"api-member-list\">"
        });
        render_api_members_flat(&item.members, &anchor, 2, &item_links, filtered, &mut body);
        body.push_str(if filtered {
            "</div></section></div>"
        } else {
            "</div>"
        });
    }
    if filtered {
        body.push_str("</div>");
    }
    if let Some(source) = &item.source {
        body.push_str(&format!(
            "<p class=\"api-source-link\"><a href=\"https://github.com/alphal00p/gammaloop/blob/{}/{}#L{}\">View generated signature source: <code>{}:{}</code></a></p>",
            escape_html(git_commit),
            escape_html(&source.file),
            source.line,
            escape_html(&source.file),
            source.line,
        ));
    }
    body.push_str(&format!(
        "<aside class=\"stub-source\" aria-label=\"Type-checker stub\"><strong>Type-checker stub</strong><p><a href=\"reference/python/{}\" download>Download <code>{}</code></a>. The module index links every supported public symbol.</p></aside>",
        escape_html(stub_name),
        escape_html(stub_name),
    ));
    if previous.is_some() || next.is_some() {
        body.push_str("<nav class=\"api-symbol-siblings\" aria-label=\"Adjacent Python symbols\">");
        if let Some((name, route)) = previous {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Previous symbol</span><code>{}</code></a>",
                escape_html(route),
                escape_html(name),
            ));
        }
        if let Some((name, route)) = next {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Next symbol</span><code>{}</code></a>",
                escape_html(route),
                escape_html(name),
            ));
        }
        body.push_str("</nav>");
    }
    link_python_symbols(&body, &item_links)
}

/// Renders member detail cards. With `filter_entries`, each top-level card
/// (or its setter anchor alias wrapper) is a member filter entry.
fn render_api_members_flat(
    members: &[DocMember],
    parent_anchor: &str,
    level: usize,
    item_links: &BTreeMap<String, String>,
    filter_entries: bool,
    body: &mut String,
) {
    let member_kind_label = |member: &DocMember| match member.kind {
        alphal00p_docs_schema::DocMemberKind::Parameter => "Parameter",
        alphal00p_docs_schema::DocMemberKind::Overload => "Overload",
        alphal00p_docs_schema::DocMemberKind::Field => "Field",
        alphal00p_docs_schema::DocMemberKind::Variant => "Variant",
        alphal00p_docs_schema::DocMemberKind::AssociatedFunction => {
            python_associated_function_label(member)
        }
        alphal00p_docs_schema::DocMemberKind::AssociatedType => "Associated type",
        alphal00p_docs_schema::DocMemberKind::AssociatedConst => "Associated constant",
        alphal00p_docs_schema::DocMemberKind::Method => "Method",
        alphal00p_docs_schema::DocMemberKind::Getter => "Property · read-only",
        alphal00p_docs_schema::DocMemberKind::Setter => "Property setter",
    };
    render_api_overloads(members, parent_anchor, level, item_links, body);
    let anchored = anchored_api_members(members, parent_anchor);
    let (property_setters, paired_setters) = paired_property_setters(&anchored);
    for (index, (member, anchor)) in anchored.iter().enumerate() {
        if member.kind == DocMemberKind::Overload
            || member.name == "__new__"
            || paired_setters.contains(&index)
        {
            continue;
        }
        let setter = property_setters
            .get(&index)
            .map(|setter| &anchored[*setter]);
        let heading = (level + 1).clamp(3, 6);
        let kind = if setter.is_some() {
            "Property · read/write"
        } else {
            member_kind_label(member)
        };
        let entry = if filter_entries {
            format!(
                " data-reference-entry data-reference-search=\"{}\"",
                escape_html(&python_member_search_text(
                    member,
                    kind,
                    setter.map(|(setter, _)| *setter),
                )),
            )
        } else {
            String::new()
        };
        let (alias_entry, card_entry) = if setter.is_some() {
            (entry.as_str(), "")
        } else {
            ("", entry.as_str())
        };
        if let Some((_, setter_anchor)) = setter {
            body.push_str(&format!(
                "<div class=\"api-member-anchor-alias\" id=\"{}\"{alias_entry}>",
                escape_html(setter_anchor),
            ));
        }
        body.push_str(&format!(
            "<section class=\"api-member api-member-flat\" id=\"{}\"{card_entry}><header class=\"api-member-heading\"><h{heading}><code>{}</code></h{heading}><span class=\"api-kind\">{kind}</span>",
            escape_html(anchor),
            escape_html(&member.name),
        ));
        body.push_str(&format!(
            "<a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to {}\">#</a>{}",
            escape_html(anchor),
            escape_html(&member.name),
            setter.map_or_else(String::new, |(_, setter_anchor)| format!(
                "<a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to the {} setter\"># setter</a>",
                escape_html(setter_anchor),
                escape_html(&member.name),
            )),
        ));
        body.push_str("</header><div class=\"api-member-body\">");
        if let Some(signature) = python_member_display_signature(member) {
            body.push_str(&format!(
                "<pre class=\"api-member-signature\"><code data-lang=\"python\">{}</code></pre>",
                render_signature_code(&signature, item_links),
            ));
        }
        if let Some(docs) = &member.docs {
            body.push_str(&render_doc_text_omitting_parameters(
                docs,
                (heading + 1).clamp(4, 6),
                member
                    .members
                    .iter()
                    .any(|member| member.kind == DocMemberKind::Parameter),
            ));
        } else if !member
            .members
            .iter()
            .any(|member| member.kind == DocMemberKind::Overload)
        {
            body.push_str(
                "<p class=\"reference-missing\">No description is available for this member.</p>",
            );
        }
        if let Some(default) = &member.default {
            body.push_str(&format!(
                "<p><strong>{}:</strong> <code>{}</code></p>",
                if member.kind == DocMemberKind::Variant {
                    "Value"
                } else {
                    "Default"
                },
                escape_html(default)
            ));
        }
        render_member_parameters(&member.members, heading, item_links, body);
        render_api_members_flat(&member.members, anchor, heading, item_links, false, body);
        if let Some((setter, setter_anchor)) = setter {
            let setter_heading = (heading + 1).clamp(4, 6);
            body.push_str(&format!(
                "<section class=\"api-property-setter\"><h{setter_heading}>Setter</h{setter_heading}>"
            ));
            if let Some(signature) = python_member_display_signature(setter) {
                body.push_str(&format!(
                    "<pre class=\"api-member-signature api-property-setter-signature\"><code data-lang=\"python\">{}</code></pre>",
                    render_signature_code(&signature, item_links),
                ));
            }
            if let Some(docs) = &setter.docs {
                body.push_str(&render_doc_text_omitting_parameters(
                    docs,
                    (setter_heading + 1).clamp(5, 6),
                    setter
                        .members
                        .iter()
                        .any(|member| member.kind == DocMemberKind::Parameter),
                ));
            }
            if let Some(default) = &setter.default {
                body.push_str(&format!(
                    "<p><strong>Default:</strong> <code>{}</code></p>",
                    escape_html(default)
                ));
            }
            render_member_parameters(&setter.members, setter_heading, item_links, body);
            render_api_members_flat(
                &setter.members,
                setter_anchor,
                setter_heading,
                item_links,
                false,
                body,
            );
            body.push_str("</section>");
        }
        body.push_str("</div></section>");
        if setter.is_some() {
            body.push_str("</div>");
        }
    }
}

fn render_api_overloads(
    members: &[DocMember],
    parent_anchor: &str,
    level: usize,
    item_links: &BTreeMap<String, String>,
    body: &mut String,
) {
    let overloads = anchored_api_members(members, parent_anchor)
        .into_iter()
        .filter(|(member, _)| member.kind == DocMemberKind::Overload)
        .collect::<Vec<_>>();
    if overloads.is_empty() {
        return;
    }
    let heading = (level + 1).clamp(3, 6);
    let overload_heading = (heading + 1).clamp(4, 6);
    body.push_str(&format!(
        "<section class=\"api-overloads\"><h{heading}>Overloads</h{heading}>"
    ));
    for (index, (overload, anchor)) in overloads.iter().enumerate() {
        body.push_str(&format!(
            "<article class=\"api-overload\" id=\"{}\"><h{overload_heading}>Overload {} <a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to overload {} of {}\">#</a></h{overload_heading}>",
            escape_html(anchor),
            index + 1,
            escape_html(anchor),
            index + 1,
            escape_html(parent_anchor),
        ));
        if let Some(signature) = python_member_display_signature(overload) {
            body.push_str(&format!(
                "<pre class=\"api-member-signature api-overload-signature\"><code data-lang=\"python\">{}</code></pre>",
                render_signature_code(&signature, item_links),
            ));
        }
        if let Some(docs) = &overload.docs {
            body.push_str(&render_doc_text_omitting_parameters(
                docs,
                (overload_heading + 1).clamp(5, 6),
                overload
                    .members
                    .iter()
                    .any(|member| member.kind == DocMemberKind::Parameter),
            ));
        } else {
            body.push_str("<p class=\"reference-missing\">No additional description is available for this overload.</p>");
        }
        render_member_parameters(&overload.members, overload_heading, item_links, body);
        body.push_str("</article>");
    }
    body.push_str("</section>");
}

fn anchored_api_members<'a>(
    members: &'a [DocMember],
    parent_anchor: &str,
) -> Vec<(&'a DocMember, String)> {
    let mut anchor_counts = BTreeMap::new();
    members
        .iter()
        .filter(|member| member.kind != DocMemberKind::Parameter)
        .map(|member| {
            (
                member,
                next_api_member_anchor(parent_anchor, member, &mut anchor_counts),
            )
        })
        .collect()
}

fn paired_property_setters(
    members: &[(&DocMember, String)],
) -> (BTreeMap<usize, usize>, BTreeSet<usize>) {
    let mut pairs = BTreeMap::new();
    let mut setters = BTreeSet::new();
    for (getter_index, (getter, _)) in members.iter().enumerate() {
        if getter.kind != DocMemberKind::Getter {
            continue;
        }
        if let Some((setter_index, _)) = members.iter().enumerate().find(|(index, (setter, _))| {
            setter.kind == DocMemberKind::Setter
                && setter.name == getter.name
                && !setters.contains(index)
        }) {
            pairs.insert(getter_index, setter_index);
            setters.insert(setter_index);
        }
    }
    (pairs, setters)
}

fn render_member_parameters(
    members: &[DocMember],
    level: usize,
    item_links: &BTreeMap<String, String>,
    body: &mut String,
) {
    let parameters = members
        .iter()
        .filter(|member| member.kind == DocMemberKind::Parameter)
        .collect::<Vec<_>>();
    if parameters.is_empty() {
        return;
    }
    let heading = (level + 1).clamp(3, 6);
    body.push_str(&format!(
        "<h{heading}>Parameters</h{heading}><div class=\"reference-table-wrap\"><table class=\"api-parameter-table\" role=\"table\"><thead role=\"rowgroup\"><tr role=\"row\"><th scope=\"col\">Name</th><th scope=\"col\">Type</th><th scope=\"col\">Default</th><th scope=\"col\">Description</th></tr></thead><tbody role=\"rowgroup\">"
    ));
    for parameter in parameters {
        let default = match parameter.default.as_deref() {
            Some("...") => "runtime default",
            Some(default) => default,
            None => "—",
        };
        let docs = parameter
            .docs
            .as_ref()
            .map(|docs| render_doc_text(docs, (heading + 1).clamp(5, 6)))
            .unwrap_or_else(|| "<span class=\"reference-missing\">—</span>".to_owned());
        body.push_str(&format!(
            "<tr role=\"row\"><th scope=\"row\" role=\"rowheader\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Name</span><code>{}</code></th><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Type</span><code>{}</code></td><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Default</span><code>{}</code></td><td role=\"cell\"><span class=\"api-parameter-label\" aria-hidden=\"true\">Description</span>{}</td></tr>",
            escape_html(&parameter.name),
            render_signature_code(parameter.signature.as_deref().unwrap_or("—"), item_links),
            escape_html(default),
            docs,
        ));
    }
    body.push_str("</tbody></table></div>");
}

fn render_doc_inline(text: &str, format: DocFormat) -> String {
    let mut rendered = escape_html(text);
    match format {
        DocFormat::RustMarkdown => {
            let links = Regex::new(r"\[([^\]]+)\]\(([^)]+)\)").expect("static Markdown link regex");
            rendered = links
                .replace_all(&rendered, |captures: &regex::Captures<'_>| {
                    format!("<a href=\"{}\">{}</a>", &captures[2], &captures[1])
                })
                .into_owned();
            let intra_doc = Regex::new(r"\[`([^`]+)`\]").expect("static intra-doc link regex");
            rendered = intra_doc
                .replace_all(&rendered, "<code>$1</code>")
                .into_owned();
            let code = Regex::new(r"`([^`]+)`").expect("static Markdown code regex");
            rendered = code.replace_all(&rendered, "<code>$1</code>").into_owned();
            let strong = Regex::new(r"\*\*([^*]+)\*\*").expect("static Markdown strong regex");
            strong
                .replace_all(&rendered, "<strong>$1</strong>")
                .into_owned()
        }
        DocFormat::PythonDocstring => {
            let roles =
                Regex::new(r":(?:py:)?(?:class|meth|attr|func|mod|obj|data|const|exc):`([^`]+)`")
                    .expect("static Python role regex");
            rendered = roles.replace_all(&rendered, "<code>$1</code>").into_owned();
            let code = Regex::new(r"``([^`]+)``").expect("static Python code regex");
            rendered = code.replace_all(&rendered, "<code>$1</code>").into_owned();
            let code = Regex::new(r"`([^`]+)`").expect("static Python code regex");
            rendered = code.replace_all(&rendered, "<code>$1</code>").into_owned();
            let strong = Regex::new(r"\*\*([^*]+)\*\*").expect("static Python strong regex");
            strong
                .replace_all(&rendered, "<strong>$1</strong>")
                .into_owned()
        }
        DocFormat::TypstMarkup => {
            let links = Regex::new(r#"#link\(&quot;(.*?)&quot;\)\[([^\]]+)\]"#)
                .expect("static Typst link regex");
            rendered = links
                .replace_all(&rendered, |captures: &regex::Captures<'_>| {
                    format!("<a href=\"{}\">{}</a>", &captures[1], &captures[2])
                })
                .into_owned();
            let emphasis = Regex::new(r"#emph\[([^\]]+)\]").expect("static Typst emphasis regex");
            rendered = emphasis.replace_all(&rendered, "<em>$1</em>").into_owned();
            let raw = Regex::new(r#"#raw\(&quot;(.*?)&quot;\)"#).expect("static Typst raw regex");
            raw.replace_all(&rendered, "<code>$1</code>").into_owned()
        }
        DocFormat::PlainText => rendered,
    }
}

fn render_prose_blocks(lines: &[&str], format: DocFormat) -> String {
    let render_unfenced = |lines: &[&str]| {
        lines
            .split(|line| line.trim().is_empty())
            .filter(|paragraph| paragraph.iter().any(|line| !line.trim().is_empty()))
            .map(|paragraph| {
                let first_bullet = paragraph
                    .iter()
                    .position(|line| line.trim_start().starts_with("- "));
                let Some(first_bullet) = first_bullet else {
                    return format!(
                        "<p>{}</p>",
                        render_doc_inline(
                            &paragraph
                                .iter()
                                .map(|line| line.trim())
                                .collect::<Vec<_>>()
                                .join(" "),
                            format,
                        )
                    );
                };
                let mut rendered = String::new();
                if first_bullet > 0 {
                    rendered.push_str(&format!(
                        "<p>{}</p>",
                        render_doc_inline(
                            &paragraph[..first_bullet]
                                .iter()
                                .map(|line| line.trim())
                                .collect::<Vec<_>>()
                                .join(" "),
                            format,
                        )
                    ));
                }
                rendered.push_str("<ul>");
                for item in &paragraph[first_bullet..] {
                    rendered.push_str(&format!(
                        "<li>{}</li>",
                        render_doc_inline(item.trim().trim_start_matches("- "), format),
                    ));
                }
                rendered.push_str("</ul>");
                rendered
            })
            .collect::<String>()
    };
    let mut rendered = String::new();
    let mut prose_start = 0;
    let mut index = 0;
    while index < lines.len() {
        let Some(language) = lines[index].trim().strip_prefix("```") else {
            index += 1;
            continue;
        };
        rendered.push_str(&render_unfenced(&lines[prose_start..index]));
        index += 1;
        let code_start = index;
        while index < lines.len() && !lines[index].trim().starts_with("```") {
            index += 1;
        }
        let code_lines = &lines[code_start..index];
        let code = if format == DocFormat::PythonDocstring
            && language.trim() == "python"
            && code_lines
                .iter()
                .find(|line| !line.trim().is_empty())
                .is_some_and(|line| line.trim_start().starts_with(">>>"))
        {
            code_lines
                .iter()
                .filter_map(|line| {
                    let line = line.trim_start();
                    line.strip_prefix(">>>")
                        .or_else(|| line.strip_prefix("..."))
                        .map(|line| line.strip_prefix(' ').unwrap_or(line))
                })
                .collect::<Vec<_>>()
                .join("\n")
        } else {
            code_lines.join("\n")
        };
        rendered.push_str(&format!(
            "<pre><code data-lang=\"{}\">{}</code></pre>",
            escape_html(language.trim()),
            escape_html(&code),
        ));
        index += usize::from(index < lines.len());
        prose_start = index;
    }
    rendered.push_str(&render_unfenced(&lines[prose_start..]));
    rendered
}

fn render_rust_markdown(body: &str, heading_level: usize) -> String {
    let lines = body.lines().collect::<Vec<_>>();
    let mut rendered = String::new();
    let mut prose = Vec::new();
    let mut index = 0;
    while index < lines.len() {
        let line = lines[index].trim();
        if let Some(language) = line.strip_prefix("```") {
            rendered.push_str(&render_prose_blocks(&prose, DocFormat::RustMarkdown));
            prose.clear();
            index += 1;
            let start = index;
            while index < lines.len() && !lines[index].trim().starts_with("```") {
                index += 1;
            }
            rendered.push_str(&format!(
                "<pre><code data-lang=\"{}\">{}</code></pre>",
                escape_html(language.trim()),
                escape_html(&lines[start..index].join("\n")),
            ));
        } else if line.starts_with('#') {
            let hashes = line
                .chars()
                .take_while(|character| *character == '#')
                .count();
            let title = line[hashes..].trim();
            if !title.is_empty() {
                rendered.push_str(&render_prose_blocks(&prose, DocFormat::RustMarkdown));
                prose.clear();
                let level = (heading_level + hashes.saturating_sub(1)).clamp(2, 6);
                rendered.push_str(&format!(
                    "<h{level}>{}</h{level}>",
                    render_doc_inline(title, DocFormat::RustMarkdown),
                ));
            }
        } else {
            prose.push(lines[index]);
        }
        index += 1;
    }
    rendered.push_str(&render_prose_blocks(&prose, DocFormat::RustMarkdown));
    rendered
}

fn render_python_example(content: &[&str]) -> String {
    let start = content
        .iter()
        .position(|line| !line.trim().is_empty())
        .unwrap_or(content.len());
    let end = content
        .iter()
        .rposition(|line| !line.trim().is_empty())
        .map_or(start, |index| index + 1);
    let content = &content[start..end];
    if content
        .iter()
        .any(|line| line.trim_start().starts_with("```"))
    {
        return render_prose_blocks(content, DocFormat::PythonDocstring);
    }

    let render_code = |lines: &[&str]| {
        let indent = lines
            .iter()
            .filter(|line| !line.trim().is_empty())
            .map(|line| line.len() - line.trim_start().len())
            .min()
            .unwrap_or(0);
        let code = lines
            .iter()
            .map(|line| {
                if line.trim().is_empty() {
                    ""
                } else {
                    &line[indent.min(line.len())..]
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        format!(
            "<pre><code data-lang=\"python\">{}</code></pre>",
            escape_html(code.trim_end()),
        )
    };

    if let Some(marker) = content.iter().enumerate().position(|(index, line)| {
        line.trim_end().ends_with("::")
            && content[index + 1..].iter().any(|candidate| {
                !candidate.trim().is_empty() && candidate.len() > candidate.trim_start().len()
            })
    }) {
        let mut rendered = render_prose_blocks(&content[..marker], DocFormat::PythonDocstring);
        let marker_text = content[marker]
            .trim()
            .strip_suffix("::")
            .unwrap_or(content[marker].trim());
        rendered.push_str(&format!(
            "<p>{}:</p>",
            render_doc_inline(marker_text, DocFormat::PythonDocstring),
        ));
        let code_start = (marker + 1..content.len())
            .find(|index| !content[*index].trim().is_empty())
            .unwrap_or(content.len());
        let code_indent = content
            .get(code_start)
            .map_or(0, |line| line.len() - line.trim_start().len());
        let code_end = (code_start + 1..content.len())
            .find(|index| {
                let line = content[*index];
                !line.trim().is_empty() && line.len() - line.trim_start().len() < code_indent
            })
            .unwrap_or(content.len());
        rendered.push_str(&render_code(&content[code_start..code_end]));
        rendered.push_str(&render_prose_blocks(
            &content[code_end..],
            DocFormat::PythonDocstring,
        ));
        return rendered;
    }

    if content
        .iter()
        .any(|line| line.trim_start().starts_with(">>>"))
    {
        return content
            .split(|line| line.trim().is_empty())
            .map(|paragraph| {
                let code_start = paragraph
                    .iter()
                    .position(|line| line.trim_start().starts_with(">>>"));
                let Some(code_start) = code_start else {
                    return render_prose_blocks(paragraph, DocFormat::PythonDocstring);
                };
                let mut rendered =
                    render_prose_blocks(&paragraph[..code_start], DocFormat::PythonDocstring);
                let source = paragraph[code_start..]
                    .iter()
                    .filter_map(|line| {
                        let line = line.trim_start();
                        line.strip_prefix(">>>")
                            .or_else(|| line.strip_prefix("..."))
                            .map(|line| line.strip_prefix(' ').unwrap_or(line))
                    })
                    .collect::<Vec<_>>();
                rendered.push_str(&render_code(&source));
                rendered
            })
            .collect();
    }
    if let Some(code_start) = content
        .iter()
        .position(|line| !line.trim().is_empty() && line.len() > line.trim_start().len())
    {
        let mut rendered = render_prose_blocks(&content[..code_start], DocFormat::PythonDocstring);
        rendered.push_str(&render_code(&content[code_start..]));
        return rendered;
    }
    render_prose_blocks(content, DocFormat::PythonDocstring)
}

fn render_doc_text(docs: &alphal00p_docs_schema::DocText, heading_level: usize) -> String {
    render_doc_text_omitting_parameters(docs, heading_level, false)
}

fn render_doc_text_omitting_parameters(
    docs: &alphal00p_docs_schema::DocText,
    heading_level: usize,
    omit_parameters: bool,
) -> String {
    if docs.format == DocFormat::RustMarkdown {
        return format!(
            "<div class=\"api-docstring\">{}</div>",
            render_rust_markdown(&docs.body, heading_level),
        );
    }
    if docs.format != DocFormat::PythonDocstring {
        return format!(
            "<div class=\"api-docstring\">{}</div>",
            render_prose_blocks(&docs.body.lines().collect::<Vec<_>>(), docs.format),
        );
    }

    let render_paragraphs = |lines: &[&str]| {
        if lines
            .iter()
            .any(|line| line.trim_start().starts_with(">>>"))
        {
            render_python_example(lines)
        } else {
            render_prose_blocks(lines, docs.format)
        }
    };

    let lines = docs.body.lines().collect::<Vec<_>>();
    let mut sections = vec![];
    let mut start = 0;
    let mut title = None;
    let mut numpy_section = false;
    let mut index = 0;
    while index < lines.len() {
        let raw_heading = lines[index].trim();
        let heading = raw_heading
            .trim_start_matches('#')
            .trim()
            .trim_end_matches(':');
        let common_heading = matches!(
            heading.to_ascii_lowercase().as_str(),
            "parameters"
                | "arguments"
                | "other parameters"
                | "keyword arguments"
                | "attributes"
                | "variants"
                | "returns"
                | "yields"
                | "raises"
                | "warns"
                | "examples"
                | "example"
                | "notes"
                | "see also"
        );
        let numpy_heading = index + 1 < lines.len()
            && !heading.is_empty()
            && lines[index + 1].trim().len() >= 3
            && lines[index + 1]
                .trim()
                .chars()
                .all(|character| character == '-');
        let markdown_heading = raw_heading.starts_with('#') && common_heading;
        let labeled_heading = raw_heading.ends_with(':') && common_heading;
        if numpy_heading || markdown_heading || labeled_heading {
            if start < index {
                sections.push((title.take(), &lines[start..index], numpy_section));
            }
            title = Some(heading);
            numpy_section = numpy_heading;
            let consumed = if numpy_heading { 2 } else { 1 };
            start = index + consumed;
            index += consumed;
        } else {
            index += 1;
        }
    }
    if start < lines.len() {
        sections.push((title, &lines[start..], numpy_section));
    } else if let Some(title) = title {
        sections.push((Some(title), &lines[lines.len()..], numpy_section));
    }

    if let Some(first_param_index) = sections.iter().position(|(title, _, _)| {
        title.is_some_and(|heading| {
            matches!(
                heading.to_ascii_lowercase().as_str(),
                "parameters" | "arguments" | "other parameters" | "keyword arguments"
            )
        })
    }) {
        let mut before_params = Vec::with_capacity(sections.len());
        let mut examples_after_params = Vec::new();
        let mut from_params = Vec::new();
        for (index, section) in sections.into_iter().enumerate() {
            if index < first_param_index {
                before_params.push(section);
            } else if section.0.is_some_and(|heading| {
                matches!(
                    heading.to_ascii_lowercase().as_str(),
                    "examples" | "example"
                )
            }) {
                examples_after_params.push(section);
            } else {
                from_params.push(section);
            }
        }
        sections = before_params;
        sections.extend(examples_after_params);
        sections.extend(from_params);
    }

    let mut rendered = String::from("<div class=\"api-docstring\">");
    for (title, content, numpy_section) in sections {
        let Some(title) = title else {
            rendered.push_str(&render_paragraphs(content));
            continue;
        };
        if omit_parameters
            && matches!(
                title.to_ascii_lowercase().as_str(),
                "parameters" | "arguments" | "other parameters" | "keyword arguments"
            )
        {
            continue;
        }
        let section_class = slug(title);
        rendered.push_str(&format!(
            "<section class=\"api-doc-section api-doc-{}\"><h{heading_level}>{}</h{heading_level}>",
            escape_html(&section_class),
            escape_html(title),
        ));
        match title.to_ascii_lowercase().as_str() {
            "parameters" | "arguments" | "other parameters" | "keyword arguments"
            | "attributes" | "variants" => {
                let variants = title.eq_ignore_ascii_case("variants");
                let mut definitions = vec![];
                let mut term = None;
                let mut description = vec![];
                for line in content
                    .iter()
                    .map(|line| line.trim())
                    .filter(|line| !line.is_empty())
                {
                    if let Some((name, ty)) = line.split_once(" : ") {
                        if let Some((name, ty)) = term.take() {
                            definitions.push((name, ty, std::mem::take(&mut description)));
                        }
                        term = Some((name.trim(), ty.trim()));
                    } else {
                        description.push(line);
                    }
                }
                if let Some((name, ty)) = term {
                    definitions.push((name, ty, description));
                }
                if definitions.is_empty() {
                    rendered.push_str(&render_paragraphs(content));
                } else {
                    rendered.push_str("<dl class=\"api-doc-definitions\">");
                    for (name, ty, description) in definitions {
                        if variants {
                            let mut variant_description = vec![ty];
                            variant_description.extend(description);
                            rendered.push_str(&format!(
                                "<dt><code>{}</code></dt><dd>{}</dd>",
                                escape_html(name),
                                render_paragraphs(&variant_description),
                            ));
                        } else {
                            rendered.push_str(&format!(
                                "<dt><code>{}</code> <span>{}</span></dt><dd>{}</dd>",
                                escape_html(name),
                                escape_html(ty),
                                render_paragraphs(&description),
                            ));
                        }
                    }
                    rendered.push_str("</dl>");
                }
            }
            "returns" | "yields" => {
                if !numpy_section {
                    rendered.push_str(&render_paragraphs(content));
                    rendered.push_str("</section>");
                    continue;
                }
                let content = content
                    .iter()
                    .map(|line| line.trim())
                    .filter(|line| !line.is_empty())
                    .collect::<Vec<_>>();
                if let Some((name, ty)) = content.first().and_then(|line| line.split_once(" : ")) {
                    rendered.push_str(&format!(
                        "<dl class=\"api-doc-definitions\"><dt><code>{}</code> <span>{}</span></dt><dd>{}</dd></dl>",
                        escape_html(name.trim()),
                        escape_html(ty.trim()),
                        render_paragraphs(&content[1..]),
                    ));
                } else if let Some((ty, description)) = content.split_first() {
                    rendered.push_str(&format!(
                        "<p class=\"api-doc-type\"><code>{}</code></p>{}",
                        escape_html(ty),
                        render_paragraphs(description),
                    ));
                }
            }
            "raises" | "warns" => {
                let mut definitions = vec![];
                let mut exception = None;
                let mut description = vec![];
                for line in content
                    .iter()
                    .map(|line| line.trim())
                    .filter(|line| !line.is_empty())
                {
                    let is_exception = line.split(',').all(|candidate| {
                        let candidate = candidate.trim();
                        candidate.ends_with("Error")
                            || candidate.ends_with("Exception")
                            || candidate.ends_with("Warning")
                    });
                    if is_exception {
                        if let Some(exception) = exception.take() {
                            definitions.push((exception, std::mem::take(&mut description)));
                        }
                        exception = Some(line);
                    } else {
                        description.push(line);
                    }
                }
                if let Some(exception) = exception {
                    definitions.push((exception, description));
                }
                if definitions.is_empty() {
                    rendered.push_str(&render_paragraphs(content));
                } else {
                    rendered.push_str("<dl class=\"api-doc-definitions\">");
                    for (exception, description) in definitions {
                        rendered.push_str(&format!(
                            "<dt><code>{}</code></dt><dd>{}</dd>",
                            escape_html(exception),
                            render_paragraphs(&description),
                        ));
                    }
                    rendered.push_str("</dl>");
                }
            }
            "examples" => rendered.push_str(&render_python_example(content)),
            _ => rendered.push_str(&render_paragraphs(content)),
        }
        rendered.push_str("</section>");
    }
    rendered.push_str("</div>");
    rendered
}

fn python_item_disambiguated_segment(item: &DocItem, value: &str) -> String {
    match item.kind {
        alphal00p_docs_schema::DocItemKind::PythonConstant => format!("{value}-constant"),
        alphal00p_docs_schema::DocItemKind::PythonFunction => format!("{value}-function"),
        _ => value.to_owned(),
    }
}

fn api_item_anchor(path: &[String], item: &DocItem) -> String {
    let mut parts = path.to_vec();
    parts.push(python_item_disambiguated_segment(item, &item.id));
    slug(&parts.join("-"))
}

fn next_api_member_anchor(
    parent_anchor: &str,
    member: &DocMember,
    counts: &mut BTreeMap<String, usize>,
) -> String {
    let base = if member.kind == DocMemberKind::Overload {
        format!("{parent_anchor}-overload")
    } else {
        format!(
            "{parent_anchor}-{}-{}",
            slug(&member.name),
            slug(&format!("{:?}", member.kind))
        )
    };
    let occurrence = counts.entry(base.clone()).or_default();
    *occurrence += 1;
    if *occurrence == 1 {
        base
    } else {
        format!("{base}-{occurrence}")
    }
}

fn append_catalog_search_with_component_name(
    catalog: &DocCatalog,
    scope: &DocScope,
    component_name: &str,
    entries: &mut Vec<SearchEntry>,
) {
    let mut path = Vec::new();
    append_catalog_search_at(catalog, scope, component_name, &mut path, entries);
}

fn append_catalog_search_at(
    catalog: &DocCatalog,
    scope: &DocScope,
    component_name: &str,
    path: &mut Vec<String>,
    entries: &mut Vec<SearchEntry>,
) {
    for item in scope.items.values() {
        if !item.supported {
            continue;
        }
        let (href, kind, member_anchor) = match catalog.component.language {
            ApiLanguage::Rust => (rustdoc_href(catalog, item), "rust-api", None),
            ApiLanguage::Python => {
                let anchor = api_item_anchor(path, item);
                (
                    python_item_routes(catalog)[&anchor].clone(),
                    "python-api",
                    Some(anchor),
                )
            }
            _ => continue,
        };
        entries.push(SearchEntry {
            title: if catalog.component.language == ApiLanguage::Python {
                format!("{component_name}.{}", item.name)
            } else {
                format!("{component_name} · {}", item.title)
            },
            summary: compact_help_summary(item.summary.as_deref().unwrap_or_default()),
            href: href.clone(),
            kind: kind.to_owned(),
            text: [
                item.summary.as_deref(),
                item.docs.as_ref().map(|docs| docs.body.as_str()),
                item.signature.as_deref(),
            ]
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
            .join(" "),
        });
        if catalog.component.language == ApiLanguage::Python {
            append_member_search(
                component_name,
                &item.name,
                &href,
                kind,
                member_anchor.as_deref(),
                &item.members,
                entries,
            );
        }
    }
    for child in scope.scopes.values() {
        path.push(child.id.clone());
        append_catalog_search_at(catalog, child, component_name, path, entries);
        path.pop();
    }
}

fn append_member_search(
    component: &str,
    parent: &str,
    href: &str,
    kind: &str,
    parent_anchor: Option<&str>,
    members: &[DocMember],
    entries: &mut Vec<SearchEntry>,
) {
    let anchored = parent_anchor
        .map(|anchor| anchored_api_members(members, anchor))
        .unwrap_or_else(|| {
            members
                .iter()
                .filter(|member| member.kind != DocMemberKind::Parameter)
                .map(|member| (member, String::new()))
                .collect()
        });
    let (property_setters, paired_setters) = paired_property_setters(&anchored);
    let mut overload_index = 0;
    for (index, (member, member_anchor)) in anchored.iter().enumerate() {
        if paired_setters.contains(&index) {
            continue;
        }
        let setter = property_setters
            .get(&index)
            .map(|setter| &anchored[*setter]);
        let title = if member.name == "__new__" {
            format!("{parent} constructor")
        } else if member.kind == DocMemberKind::Overload {
            overload_index += 1;
            format!("{parent} · overload {overload_index}")
        } else {
            format!("{parent}.{}", member.name)
        };
        let member_href = if member_anchor.is_empty() {
            href.to_owned()
        } else {
            format!("{}#{member_anchor}", href.split('#').next().unwrap_or(href))
        };
        let setter = setter.map(|(setter, _)| *setter);
        let overload_signatures = member
            .members
            .iter()
            .filter(|member| member.kind == DocMemberKind::Overload)
            .filter_map(|member| member.signature.as_deref())
            .collect::<Vec<_>>()
            .join(" | ");
        let summary = [
            member.docs.as_ref().map(|docs| docs.body.as_str()),
            setter.and_then(|setter| setter.docs.as_ref().map(|docs| docs.body.as_str())),
            member.signature.as_deref(),
            setter.and_then(|setter| setter.signature.as_deref()),
            (!overload_signatures.is_empty()).then_some(overload_signatures.as_str()),
        ]
        .into_iter()
        .flatten()
        .map(compact_help_summary)
        .find(|summary| !summary.is_empty())
        .unwrap_or_default();
        let text = [
            member.docs.as_ref().map(|docs| docs.body.as_str()),
            setter.and_then(|setter| setter.docs.as_ref().map(|docs| docs.body.as_str())),
            member.signature.as_deref(),
            setter.and_then(|setter| setter.signature.as_deref()),
            (!overload_signatures.is_empty()).then_some(overload_signatures.as_str()),
        ]
        .into_iter()
        .flatten()
        .collect::<Vec<_>>()
        .join(" ");
        entries.push(SearchEntry {
            title: format!("{component}.{title}"),
            summary,
            href: member_href.clone(),
            kind: kind.to_owned(),
            text,
        });
        append_member_search(
            component,
            &title,
            &member_href,
            kind,
            (!member_anchor.is_empty()).then_some(member_anchor.as_str()),
            &member.members,
            entries,
        );
        if let Some((setter, setter_anchor)) = property_setters
            .get(&index)
            .map(|setter| &anchored[*setter])
        {
            let setter_href = format!("{}#{setter_anchor}", href.split('#').next().unwrap_or(href));
            append_member_search(
                component,
                &title,
                &setter_href,
                kind,
                Some(setter_anchor),
                &setter.members,
                entries,
            );
        }
    }
}

/// Move any Python docstring `Examples` sections ahead of the first `Parameters` section
/// so raw Typst export matches the HTML section ordering.
fn reorder_python_docstring_sections(body: &str) -> String {
    let lines = body.lines().collect::<Vec<_>>();
    let mut sections: Vec<(Option<&str>, usize, usize)> = Vec::new();
    let mut start = 0usize;
    let mut title = None;
    let mut index = 0usize;
    while index < lines.len() {
        let raw_heading = lines[index].trim();
        let heading = raw_heading
            .trim_start_matches('#')
            .trim()
            .trim_end_matches(':');
        let common_heading = matches!(
            heading.to_ascii_lowercase().as_str(),
            "parameters"
                | "arguments"
                | "other parameters"
                | "keyword arguments"
                | "attributes"
                | "variants"
                | "returns"
                | "yields"
                | "raises"
                | "warns"
                | "examples"
                | "example"
                | "notes"
                | "see also"
        );
        let numpy_heading = index + 1 < lines.len()
            && !heading.is_empty()
            && lines[index + 1].trim().len() >= 3
            && lines[index + 1]
                .trim()
                .chars()
                .all(|character| character == '-');
        let markdown_heading = raw_heading.starts_with('#') && common_heading;
        let labeled_heading = raw_heading.ends_with(':') && common_heading;
        if numpy_heading || markdown_heading || labeled_heading {
            if start < index {
                sections.push((title.take(), start, index));
            }
            title = Some(heading);
            start = index;
            index += if numpy_heading { 2 } else { 1 };
        } else {
            index += 1;
        }
    }
    if start < lines.len() {
        sections.push((title, start, lines.len()));
    }
    let Some(first_param_index) = sections.iter().position(|(heading, _, _)| {
        heading.is_some_and(|heading| {
            matches!(
                heading.to_ascii_lowercase().as_str(),
                "parameters" | "arguments" | "other parameters" | "keyword arguments"
            )
        })
    }) else {
        return body.to_owned();
    };
    let mut before_params = Vec::with_capacity(sections.len());
    let mut examples_after_params = Vec::new();
    let mut from_params = Vec::new();
    for (idx, section) in sections.into_iter().enumerate() {
        if idx < first_param_index {
            before_params.push(section);
        } else if section.0.is_some_and(|heading| {
            matches!(
                heading.to_ascii_lowercase().as_str(),
                "examples" | "example"
            )
        }) {
            examples_after_params.push(section);
        } else {
            from_params.push(section);
        }
    }
    if examples_after_params.is_empty() {
        return body.to_owned();
    }
    let mut reordered = Vec::with_capacity(lines.len());
    for (_, s, e) in before_params
        .into_iter()
        .chain(examples_after_params)
        .chain(from_params)
    {
        let mut slice = &lines[s..e];
        while slice.last().is_some_and(|line| line.trim().is_empty()) {
            slice = &slice[..slice.len() - 1];
        }
        if !reordered.is_empty() && !slice.is_empty() {
            reordered.push("");
        }
        reordered.extend_from_slice(slice);
    }
    reordered.join("\n")
}

fn typst_doc_raw_body(docs: &alphal00p_docs_schema::DocText) -> String {
    if docs.format == DocFormat::PythonDocstring {
        reorder_python_docstring_sections(&docs.body)
    } else {
        docs.body.clone()
    }
}

fn append_scope_typst(
    catalog: &DocCatalog,
    scope: &DocScope,
    path: &mut Vec<String>,
    git_commit: &str,
    output: &mut String,
) {
    if let Some(docs) = &scope.docs {
        match docs.format {
            DocFormat::TypstMarkup => {
                output.push_str(&docs.body);
                output.push_str("\n\n");
            }
            DocFormat::RustMarkdown | DocFormat::PythonDocstring | DocFormat::PlainText => {
                output.push_str(&format!(
                    "#raw(\"{}\", block: true)\n\n",
                    typst_string(&typst_doc_raw_body(docs))
                ));
            }
        }
    }
    for item in scope.items.values().filter(|item| item.supported) {
        output.push_str(&format!("\n=== #raw(\"{}\")\n", typst_string(&item.title)));
        if let Some(summary) = &item.summary {
            output.push_str(&format!("#raw(\"{}\")\n\n", typst_string(summary)));
        }
        if let Some(docs) = &item.docs {
            match docs.format {
                DocFormat::TypstMarkup => {
                    output.push_str(&docs.body);
                    output.push_str("\n\n");
                }
                DocFormat::RustMarkdown | DocFormat::PythonDocstring | DocFormat::PlainText => {
                    output.push_str(&format!(
                        "#raw(\"{}\", block: true)\n\n",
                        typst_string(&typst_doc_raw_body(docs))
                    ))
                }
            }
        }
        if let Some(signature) = &item.signature {
            output.push_str(&format!(
                "#raw(\"{}\", block: true)\n\n",
                typst_string(signature)
            ));
        }
        if !item.required_features.is_empty() {
            output.push_str(&format!(
                "*Requires features:* #raw(\"{}\")\n\n",
                typst_string(&item.required_features.join(", "))
            ));
        } else if !catalog.component.features.is_empty() {
            output.push_str(&format!(
                "*Reference feature matrix:* #raw(\"{}\") (item is available without an additional gate)\n\n",
                typst_string(&catalog.component.features.join(", "))
            ));
        }
        let render_examples_typst = |output: &mut String| {
            for example in &item.examples {
                output.push_str(&format!(
                    "*{}*\n#raw(\"{}\", block: true, lang: \"{}\")\n\n",
                    typst_string(&example.title),
                    typst_string(&example.code),
                    typst_string(&example.language),
                ));
            }
        };
        if catalog.component.language == ApiLanguage::Python {
            render_examples_typst(output);
        }
        if !item.params.is_empty() {
            let mut params = String::new();
            for param in &item.params {
                params.push_str(&format!(
                    "[#raw(\"{}\")], [#raw(\"{}\")],\n",
                    typst_string(&param.name),
                    typst_string(param.ty.as_deref().unwrap_or("unspecified")),
                ));
            }
            output.push_str(&format!(
                "#table(columns: (1fr, 2fr), table.header([*Parameter*], [*Type*]), {params})\n\n"
            ));
        }
        if let Some(returns) = &item.returns {
            output.push_str(&format!(
                "*Returns:* #raw(\"{}\")\n\n",
                typst_string(&returns.body)
            ));
        }
        if catalog.component.language != ApiLanguage::Python {
            render_examples_typst(output);
        }
        append_members_typst(&item.members, 4, output);
        let reference = match catalog.component.language {
            ApiLanguage::Rust => rustdoc_href(catalog, item),
            ApiLanguage::Python => {
                python_item_routes(catalog)[&api_item_anchor(path, item)].clone()
            }
            _ => String::new(),
        };
        if !reference.is_empty() {
            output.push_str(&format!(
                "#link(\"{}\")[Exhaustive reference]",
                typst_string(&reference)
            ));
        }
        if let Some(source) = &item.source {
            let url = format!(
                "https://github.com/alphal00p/gammaloop/blob/{git_commit}/{}#L{}",
                source.file, source.line
            );
            output.push_str(&format!(" · #link(\"{}\")[Source]\n", typst_string(&url)));
        }
    }
    for child in scope.scopes.values() {
        path.push(child.id.clone());
        append_scope_typst(catalog, child, path, git_commit, output);
        path.pop();
    }
}

fn append_members_typst(members: &[DocMember], depth: usize, output: &mut String) {
    for member in members {
        let heading = "=".repeat(depth.min(6));
        output.push_str(&format!(
            "\n{heading} #raw(\"{}\")\n*Kind:* #raw(\"{}\")\n\n",
            typst_string(&member.name),
            typst_string(&format!("{:?}", member.kind)),
        ));
        if let Some(signature) = &member.signature {
            output.push_str(&format!(
                "#raw(\"{}\", block: true)\n\n",
                typst_string(signature)
            ));
        }
        if let Some(default) = &member.default {
            output.push_str(&format!(
                "*Default:* #raw(\"{}\")\n\n",
                typst_string(default)
            ));
        }
        if let Some(docs) = &member.docs {
            match docs.format {
                DocFormat::TypstMarkup => {
                    output.push_str(&docs.body);
                    output.push_str("\n\n");
                }
                DocFormat::RustMarkdown | DocFormat::PythonDocstring | DocFormat::PlainText => {
                    output.push_str(&format!(
                        "#raw(\"{}\", block: true)\n\n",
                        typst_string(&typst_doc_raw_body(docs))
                    ));
                }
            }
        }
        append_members_typst(&member.members, depth + 1, output);
    }
}

fn rustdoc_href(catalog: &DocCatalog, item: &DocItem) -> String {
    let crate_name = catalog.component.package.replace('-', "_");
    let source = item
        .source
        .as_ref()
        .map(|source| source.identifier.as_str())
        .unwrap_or_default();
    let mut path = source.split("::").collect::<Vec<_>>();
    if path.first().is_some_and(|segment| *segment == crate_name) {
        path.remove(0);
    }
    let name = path.pop().unwrap_or(&item.name).trim_end_matches('!');
    let module = if path.len() > 1
        || path.first().is_some_and(|segment| {
            !matches!(item.kind, alphal00p_docs_schema::DocItemKind::Method) && *segment != name
        }) {
        path.join("/")
    } else {
        String::new()
    };
    let base = if module.is_empty() {
        format!("reference/rust/{crate_name}/")
    } else {
        format!("reference/rust/{crate_name}/{module}/")
    };
    use alphal00p_docs_schema::DocItemKind;
    match item.kind {
        DocItemKind::Function => format!("{base}fn.{name}.html"),
        DocItemKind::Trait => format!("{base}trait.{name}.html"),
        DocItemKind::ExportedMacro => format!(
            "{base}{}.{name}.html",
            rustdoc_macro_prefix(item.signature.as_deref())
        ),
        DocItemKind::Method => {
            let owner = path.pop().unwrap_or_default();
            let module = path.join("/");
            let base = if module.is_empty() {
                format!("reference/rust/{crate_name}/")
            } else {
                format!("reference/rust/{crate_name}/{module}/")
            };
            format!("{base}struct.{owner}.html#method.{name}")
        }
        DocItemKind::Type | DocItemKind::Setting => {
            format!("{base}{}.{name}.html", rustdoc_type_prefix(item))
        }
        _ => format!("reference/rust/{crate_name}/index.html"),
    }
}

fn rustdoc_macro_prefix(signature: Option<&str>) -> &'static str {
    if signature.is_some_and(|signature| signature.contains("#[derive(")) {
        "derive"
    } else {
        "macro"
    }
}

fn rustdoc_type_prefix(item: &DocItem) -> &'static str {
    let signature = item.signature.as_deref().unwrap_or_default();
    let tokens = signature
        .split(|character: char| !character.is_ascii_alphanumeric() && character != '_')
        .filter(|token| !token.is_empty())
        .collect::<Vec<_>>();

    // Match the declaration keyword immediately preceding this item's name.
    // This remains robust for compact signatures and older serialized catalogs
    // whose signature text may still include attributes or prose.
    tokens
        .windows(2)
        .rev()
        .find_map(|pair| {
            (pair[1] == item.name).then(|| match pair[0] {
                "type" => Some("type"),
                "enum" => Some("enum"),
                "union" => Some("union"),
                "struct" => Some("struct"),
                _ => None,
            })?
        })
        .unwrap_or("struct")
}

fn absolute_from(root: &Path, path: &Path) -> PathBuf {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        root.join(path)
    }
}

fn reference_page_tree_complete(product: &ProductConfig, root: &Path, pages: &[SitePage]) -> bool {
    fs::symlink_metadata(root)
        .is_ok_and(|metadata| metadata.is_dir() && !metadata.file_type().is_symlink())
        && [
            "reference/index.html",
            "reference/python/index.html",
            "reference/rust/index.html",
        ]
        .into_iter()
        .all(|path| root.join(path).is_file())
        && product.python_components.iter().all(|component| {
            root.join("reference/python")
                .join(&component.id)
                .join("index.html")
                .is_file()
        })
        && supplemental_reference(&product.id)
            .is_none_or(|supplemental| root.join(supplemental.route).join("index.html").is_file())
        && pages.iter().all(|page| {
            !Path::new(&page.route)
                .components()
                .any(|component| component == Component::ParentDir)
                && page.route.starts_with("reference/")
                && root.join(&page.route).join("index.html").is_file()
        })
}

fn rustdoc_tree_complete(product: &ProductConfig, root: &Path) -> bool {
    fs::symlink_metadata(root)
        .is_ok_and(|metadata| metadata.is_dir() && !metadata.file_type().is_symlink())
        && root.join("crates.js").is_file()
        && root.join("search.index").is_dir()
        && root.join("src").is_dir()
        && root.join("static.files").is_dir()
        && product.rust_components.iter().all(|component| {
            root.join(component.package.replace('-', "_"))
                .join("index.html")
                .is_file()
        })
}

fn prepare_persistent_rustdoc_cache(
    mode: RustdocCacheMode,
    target: &Path,
) -> Result<Option<PathBuf>> {
    if mode == RustdocCacheMode::Disabled {
        return Ok(None);
    }
    let cache = target.join("alphal00p-product-rustdoc-v1");
    match fs::symlink_metadata(&cache) {
        Ok(metadata) => ensure!(
            metadata.is_dir() && !metadata.file_type().is_symlink(),
            "persistent Rustdoc cache root must be a directory, not a symlink: {}",
            cache.display()
        ),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => fs::create_dir(&cache)
            .wrap_err_with(|| format!("failed to create Rustdoc cache {}", cache.display()))?,
        Err(error) => return Err(error.into()),
    }
    let canonical_target = fs::canonicalize(target)
        .wrap_err_with(|| format!("failed to resolve Rustdoc target {}", target.display()))?;
    let canonical_cache = fs::canonicalize(&cache)
        .wrap_err_with(|| format!("failed to resolve Rustdoc cache {}", cache.display()))?;
    ensure!(
        canonical_cache.starts_with(&canonical_target) && canonical_cache != canonical_target,
        "persistent Rustdoc cache escapes {}",
        target.display()
    );
    Ok(Some(cache))
}

fn prepare_persistent_rustdoc_target(root: &Path, requested_root: &Path) -> Result<PathBuf> {
    ensure!(
        !requested_root
            .components()
            .any(|component| component == Component::ParentDir),
        "persistent Rustdoc target cannot contain '..'"
    );

    let requested_root = absolute_from(root, requested_root);
    let workspace_target = root.join("target");
    fs::create_dir_all(&workspace_target)
        .wrap_err_with(|| format!("failed to create {}", workspace_target.display()))?;
    let temporary_root = env::temp_dir();

    let allowed_root = if requested_root.starts_with(&workspace_target) {
        &workspace_target
    } else {
        ensure!(
            !requested_root.starts_with(root),
            "persistent Rustdoc target must not be inside the workspace outside {}",
            workspace_target.display()
        );
        ensure!(
            requested_root.starts_with(&temporary_root) && requested_root != temporary_root,
            "persistent Rustdoc target must be a child of {} or {}",
            workspace_target.display(),
            temporary_root.display()
        );
        &temporary_root
    };

    let canonical_root = fs::canonicalize(root)
        .wrap_err_with(|| format!("failed to resolve workspace root {}", root.display()))?;
    let canonical_workspace_target = fs::canonicalize(&workspace_target)
        .wrap_err_with(|| format!("failed to resolve {}", workspace_target.display()))?;
    ensure!(
        canonical_workspace_target.starts_with(&canonical_root)
            && canonical_workspace_target != canonical_root,
        "workspace target escapes workspace root through a symlink"
    );
    let canonical_allowed_root = fs::canonicalize(allowed_root)
        .wrap_err_with(|| format!("failed to resolve {}", allowed_root.display()))?;
    let target = requested_root.join("cargo-target-v1");

    let existing = closest_existing_directory(&target)
        .context("persistent Rustdoc target has no existing directory ancestor")?;
    let canonical_existing = fs::canonicalize(&existing)
        .wrap_err_with(|| format!("failed to resolve {}", existing.display()))?;
    ensure!(
        canonical_existing.starts_with(&canonical_allowed_root),
        "persistent Rustdoc target escapes {} through a symlink",
        allowed_root.display()
    );
    ensure!(
        !canonical_existing.starts_with(&canonical_root)
            || canonical_existing.starts_with(&canonical_workspace_target),
        "persistent Rustdoc target must not resolve inside the workspace outside {}",
        workspace_target.display()
    );

    fs::create_dir_all(&target)
        .wrap_err_with(|| format!("failed to create {}", target.display()))?;
    let canonical_target = fs::canonicalize(&target)
        .wrap_err_with(|| format!("failed to resolve {}", target.display()))?;
    ensure!(
        canonical_target.starts_with(&canonical_allowed_root),
        "persistent Rustdoc target escapes {} through a symlink",
        allowed_root.display()
    );
    ensure!(
        !canonical_target.starts_with(&canonical_root)
            || canonical_target.starts_with(&canonical_workspace_target),
        "persistent Rustdoc target must not resolve inside the workspace outside {}",
        workspace_target.display()
    );
    Ok(target)
}

fn closest_existing_directory(path: &Path) -> Option<PathBuf> {
    path.ancestors()
        .find(|candidate| candidate.is_dir())
        .map(Path::to_path_buf)
}

fn clear_persistent_rustdoc_output(target: &Path) -> Result<()> {
    let rustdoc = target.join("doc");
    let metadata = match fs::symlink_metadata(&rustdoc) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error.into()),
    };

    if metadata.file_type().is_symlink() {
        remove_symlink(&rustdoc)
    } else if metadata.is_dir() {
        let canonical_target = fs::canonicalize(target)
            .wrap_err_with(|| format!("failed to resolve {}", target.display()))?;
        let canonical_rustdoc = fs::canonicalize(&rustdoc)
            .wrap_err_with(|| format!("failed to resolve {}", rustdoc.display()))?;
        ensure!(
            canonical_rustdoc.starts_with(&canonical_target)
                && canonical_rustdoc != canonical_target,
            "cached Rustdoc output escapes {}",
            target.display()
        );
        fs::remove_dir_all(&rustdoc)
    } else {
        fs::remove_file(&rustdoc)
    }
    .wrap_err_with(|| {
        format!(
            "failed to clear cached Rustdoc output {}",
            rustdoc.display()
        )
    })
}

#[cfg(not(windows))]
fn remove_symlink(path: &Path) -> std::io::Result<()> {
    fs::remove_file(path)
}

#[cfg(windows)]
fn remove_symlink(path: &Path) -> std::io::Result<()> {
    if path.is_dir() {
        fs::remove_dir(path)
    } else {
        fs::remove_file(path)
    }
}

fn ensure_safe_output(root: &Path, output: &Path) -> Result<PathBuf> {
    ensure!(
        output != Path::new("/"),
        "refusing to write documentation to /"
    );
    ensure!(
        output != root,
        "documentation output cannot be the workspace root"
    );
    ensure!(
        !output
            .components()
            .any(|component| component == Component::ParentDir),
        "documentation output cannot contain '..'"
    );
    let canonical_root = fs::canonicalize(root)
        .wrap_err_with(|| format!("failed to resolve workspace root {}", root.display()))?;
    let existing = closest_existing_directory(output)
        .context("documentation output has no existing directory ancestor")?;
    let canonical_existing = fs::canonicalize(&existing)
        .wrap_err_with(|| format!("failed to resolve {}", existing.display()))?;
    let resolved_output = canonical_existing.join(output.strip_prefix(&existing)?);
    ensure!(
        resolved_output != canonical_root && !canonical_root.starts_with(&resolved_output),
        "documentation output cannot contain the workspace root"
    );
    Ok(resolved_output)
}

fn clear_stale_staging(output: &Path) -> Result<()> {
    let staging = output.join(".staging");
    let metadata = match fs::symlink_metadata(&staging) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error.into()),
    };
    if metadata.is_dir() && !metadata.file_type().is_symlink() {
        fs::remove_dir_all(&staging)
    } else {
        fs::remove_file(&staging)
    }
    .wrap_err_with(|| format!("failed to clear stale staging path {}", staging.display()))
}

fn ensure_relative_path(path: &Path) -> Result<()> {
    ensure!(
        !path.is_absolute(),
        "{} must be workspace-relative",
        path.display()
    );
    ensure!(
        !path
            .components()
            .any(|component| component == Component::ParentDir),
        "{} cannot escape the workspace",
        path.display()
    );
    Ok(())
}

fn validate_route_segment(value: &str) -> Result<()> {
    ensure!(!value.is_empty(), "route segment cannot be empty");
    ensure!(
        value
            .chars()
            .all(|character| character.is_ascii_alphanumeric() || "._+-".contains(character)),
        "unsafe route segment {value}"
    );
    Ok(())
}

fn validate_page_route(route: &str) -> Result<()> {
    if route.is_empty() {
        return Ok(());
    }
    ensure!(
        route.ends_with('/'),
        "page route must end with '/': {route}"
    );
    ensure!(
        !route.starts_with('/'),
        "page route must be relative: {route}"
    );
    for segment in route.trim_end_matches('/').split('/') {
        validate_route_segment(segment)?;
    }
    ensure!(
        !route.contains(".."),
        "page route cannot contain '..': {route}"
    );
    Ok(())
}

fn validate_typst_symbol(symbol: &str) -> Result<()> {
    ensure!(!symbol.is_empty(), "Typst export symbol cannot be empty");
    ensure!(
        symbol
            .chars()
            .next()
            .is_some_and(|character| character.is_ascii_alphabetic() || character == '_'),
        "unsafe Typst export symbol {symbol}"
    );
    ensure!(
        symbol.chars().all(|character| {
            character.is_ascii_alphanumeric() || matches!(character, '_' | '-')
        }),
        "unsafe Typst export symbol {symbol}"
    );
    Ok(())
}

fn looks_like_version(value: &str) -> bool {
    let core = value.split(['+', '-']).next().unwrap_or(value);
    let parts = core.split('.').collect::<Vec<_>>();
    parts.len() == 3
        && parts
            .iter()
            .all(|part| !part.is_empty() && part.chars().all(|c| c.is_ascii_digit()))
}

fn typst_string(value: &str) -> String {
    value
        .replace('\\', "\\\\")
        .replace('"', "\\\"")
        .replace('\r', "\\r")
        .replace('\n', "\\n")
        .replace('\t', "\\t")
}

fn provenance_typst(metadata: &SnapshotMetadata<'_>) -> String {
    let channel = match metadata.channel {
        BuildChannel::Latest => "latest".to_owned(),
        BuildChannel::Snapshot => format!(
            "snapshot {}",
            metadata.snapshot_tag.unwrap_or("missing snapshot tag")
        ),
    };
    let mut components = String::new();
    for component in &metadata.components {
        let features = if component.features.is_empty() {
            "no optional features".to_owned()
        } else {
            format!("features: {}", component.features.join(", "))
        };
        components.push_str(&format!(
            "- #raw(\"{}/{}\") — #raw(\"{}\") (#raw(\"{}\"))\n",
            typst_string(component.product),
            typst_string(component.package),
            typst_string(&component.version),
            typst_string(&features),
        ));
    }
    format!(
        "= Version information <snapshot-version-metadata>\n\
         Save these identifiers with published results and include them in issue reports so that\n\
         collaborators can reproduce the same software environment.\n\n\
         - *Documentation channel:* #raw(\"{}\")\n\
         - *Documentation route:* #raw(\"{}\")\n\
         - *Source revision:* #raw(\"{}\")\n\n\
         == Package versions and enabled features\n\
         {components}",
        typst_string(&channel),
        typst_string(&metadata.route),
        typst_string(&metadata.git_commit),
    )
}

fn generated_reference_typst(
    product: &str,
    gamma: &GammaLoopReference,
    vakint: &VakintReference,
) -> String {
    match product {
        "gammaloop" => {
            let mut commands = String::new();
            for command in gamma
                .commands
                .iter()
                .filter(|command| !command.hidden && !command.generated_help)
            {
                commands.push_str(&format!(
                    "[#raw(\"{}\")], [#raw(\"{}\")],\n",
                    typst_string(&command.path),
                    typst_string(&command.about),
                ));
            }
            let mut settings = String::new();
            for setting in &gamma.settings {
                let default = setting
                    .default
                    .as_ref()
                    .map(Value::to_string)
                    .unwrap_or_else(|| "no serialized default".to_owned());
                settings.push_str(&format!(
                    "[#raw(\"{}\")], [#raw(\"{}\")], [#raw(\"{}\")],\n",
                    typst_string(&setting.path),
                    typst_string(&setting.value_type),
                    typst_string(&default),
                ));
            }
            format!(
                "= CLI commands and settings <generated-cli-settings>\n\
                 Commands and settings available in this version are listed below.\n\n\
                 == Command tree\n\
                 #table(columns: (2fr, 3fr), table.header([*Command*], [*Description*]), {commands})\n\n\
                 == Settings\n\
                 #table(columns: (2fr, 1fr, 2fr), table.header([*Path*], [*Type*], [*Default*]), {settings})"
            )
        }
        "vakint" => {
            let mut dependencies = String::new();
            for dependency in &vakint.dependencies {
                dependencies.push_str(&format!(
                    "[#raw(\"{}\")], [#raw(\"{}\")],\n",
                    typst_string(&dependency.name),
                    typst_string(&dependency.minimum_version),
                ));
            }
            let mut topologies = String::new();
            for topology in &vakint.topologies {
                topologies.push_str(&format!(
                    "[#raw(\"{}\")], [{}], [{}],\n",
                    typst_string(&topology.name),
                    topology.loops,
                    topology.propagator_slots,
                ));
            }
            format!(
                "= Topologies and dependencies <generated-vakint-reference>\n\
                 This version supports the topology patterns and external-tool versions below.\n\n\
                 == External dependencies\n\
                 #table(columns: (1fr, 1fr), table.header([*Dependency*], [*Minimum version*]), {dependencies})\n\n\
                 == Supported topology patterns\n\
                 #table(columns: (2fr, 1fr, 1fr), table.header([*Name*], [*Loops*], [*Propagator slots*]), {topologies})"
            )
        }
        _ => String::new(),
    }
}

fn slug(value: &str) -> String {
    value
        .chars()
        .flat_map(char::to_lowercase)
        .map(|character| {
            if character.is_ascii_alphanumeric() {
                character
            } else {
                '-'
            }
        })
        .collect::<String>()
        .split('-')
        .filter(|part| !part.is_empty())
        .collect::<Vec<_>>()
        .join("-")
}

fn generated_reference_redirect(product: &str, target: &str, label: &str) -> String {
    format!(
        "<!doctype html><meta charset=\"utf-8\"><meta name=\"robots\" content=\"noindex\"><meta http-equiv=\"refresh\" content=\"0; url={}\"><link rel=\"canonical\" href=\"{}\"><title>{} · {}</title><a href=\"{}\">Open the {} for {}</a>",
        escape_html(target),
        escape_html(target),
        escape_html(product),
        escape_html(label),
        escape_html(target),
        escape_html(label),
        escape_html(product),
    )
}

fn reference_page(product: &str, title: &str, body: &str) -> String {
    format!(
        "<!doctype html><html><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width\"><title>{} · {}</title><style>body{{max-width:75rem;margin:auto;padding:2rem 1rem;color:#172033;font:16px/1.5 system-ui}}a{{color:#5b4bdb}}pre{{overflow:auto;padding:1rem;background:#f1f3f7}}table{{width:100%;border-collapse:collapse;margin:1rem 0 2rem}}th,td{{padding:.45rem .6rem;border:1px solid #d9dce5;text-align:left;vertical-align:top}}th{{background:#f1f3f7}}section{{padding-top:.5rem}}</style></head><body><nav><a href=\"../../\">Documentation home</a></nav><h1>{}</h1>{body}</body></html>",
        escape_html(product),
        escape_html(title),
        escape_html(title),
    )
}

fn compact_help_summary(help: &str) -> String {
    const MAX_CHARACTERS: usize = 220;
    let summary = help
        .lines()
        .map(str::trim)
        .find(|line| !line.is_empty())
        .map(|line| {
            line.split(" # ")
                .next()
                .unwrap_or(line)
                .trim_start_matches('#')
                .trim()
                .trim_start_matches("- ")
                .replace('`', "")
                .split_whitespace()
                .collect::<Vec<_>>()
                .join(" ")
        })
        .unwrap_or_default();
    let Some(cut) = summary
        .char_indices()
        .nth(MAX_CHARACTERS)
        .map(|(index, _)| index)
    else {
        return summary;
    };
    let prefix = &summary[..cut];
    let boundary = prefix.rfind(char::is_whitespace).unwrap_or(cut);
    format!(
        "{}…",
        prefix[..boundary].trim_end_matches(['.', ',', ':', ';'])
    )
}

fn render_cli_help(help: &str) -> String {
    help.split("\n\n")
        .filter(|block| !block.trim().is_empty())
        .map(|block| {
            if let Some((lead, items)) = block.trim().split_once(": - ") {
                let items = items
                    .split(" - ")
                    .map(|item| {
                        format!(
                            "<li>{}</li>",
                            render_doc_inline(item.trim(), DocFormat::RustMarkdown)
                        )
                    })
                    .collect::<String>();
                format!(
                    "<p>{}:</p><ul>{items}</ul>",
                    render_doc_inline(lead.trim(), DocFormat::RustMarkdown),
                )
            } else {
                render_rust_markdown(block, 6)
            }
        })
        .collect()
}

fn cli_route_segment(value: &str) -> String {
    if value == "!" {
        return "bang".to_owned();
    }
    if let Some(sequence) = value.strip_suffix("[]") {
        return format!("{}-items", slug(sequence));
    }
    slug(value)
}

fn cli_command_route(path: &str) -> String {
    let segments = path
        .split_whitespace()
        .map(cli_route_segment)
        .collect::<Vec<_>>();
    format!("reference/cli/commands/{}/", segments.join("/"))
}

fn cli_setting_namespace(path: &str) -> &str {
    path.rsplit_once('.')
        .map(|(namespace, _)| namespace)
        .unwrap_or(path)
}

fn cli_setting_namespace_route(namespace: &str) -> String {
    format!(
        "reference/cli/settings/{}/",
        namespace
            .split('.')
            .map(cli_route_segment)
            .collect::<Vec<_>>()
            .join("/")
    )
}

fn cli_setting_namespaces(reference: &GammaLoopReference) -> BTreeSet<String> {
    let mut namespaces = BTreeSet::new();
    for setting in &reference.settings {
        let segments = setting.path.split('.').collect::<Vec<_>>();
        for end in 1..segments.len() {
            namespaces.insert(segments[..end].join("."));
        }
    }
    namespaces
}

fn visible_cli_commands(reference: &GammaLoopReference) -> Vec<&CliCommand> {
    reference
        .commands
        .iter()
        .filter(|command| !command.hidden && !command.generated_help)
        .collect()
}

fn render_gammaloop_reference_index(product: &str, reference: &GammaLoopReference) -> String {
    let commands = visible_cli_commands(reference);
    let argument_count = commands
        .iter()
        .flat_map(|command| &command.arguments)
        .filter(|argument| !argument.hidden)
        .count();
    let namespaces = cli_setting_namespaces(reference);
    let mut body = format!(
        "<p class=\"reference-summary\">{} public commands · {argument_count} public arguments · {} settings · {} settings namespaces · <a href=\"reference/generated/gammaloop-reference.json\">schema v{} JSON</a></p><nav class=\"reference-guide-links\" aria-label=\"Related task guides\"><a href=\"quickstart/cli/\">{}</a><a href=\"guides/process-generation/\">Generate a process</a><a href=\"guides/diagnostics/\">Diagnose a run</a><a href=\"reference/cli/settings/\">Browse settings namespaces</a></nav><div data-reference-filter-root><div class=\"reference-tools\"><label for=\"cli-reference-filter\">Filter commands, aliases, and options</label><input id=\"cli-reference-filter\" type=\"search\" data-reference-filter data-reference-filter-noun=\"commands\" placeholder=\"Try generate, integrate, or --help\"><output data-reference-filter-count aria-live=\"polite\"></output></div><div data-reference-filter-scope>",
        commands.len(),
        reference.settings.len(),
        namespaces.len(),
        reference.schema_version,
        escape_html(&interface_guide_title(product, "cli")),
    );
    let mut families = BTreeMap::<String, Vec<&CliCommand>>::new();
    for command in &commands {
        let family = command
            .path
            .split_whitespace()
            .nth(1)
            .unwrap_or("gammaloop")
            .to_owned();
        families.entry(family).or_default().push(command);
    }
    for (family, commands) in families {
        let (family_slug, family_heading) = if family == "!" {
            (
                "shell".to_owned(),
                "<h2 id=\"shell\"><code>!</code> (shell)</h2>".to_owned(),
            )
        } else {
            (
                slug(&family),
                format!("<h2><code>{}</code></h2>", escape_html(&family)),
            )
        };
        body.push_str(&format!(
            "<section class=\"cli-command-family\" id=\"command-family-{}\" data-reference-group>{family_heading}<div class=\"cli-command-list\">",
            escape_html(&family_slug),
        ));
        for command in commands {
            let route = cli_command_route(&command.path);
            let aliases = command
                .aliases
                .iter()
                .filter(|alias| alias.visible)
                .map(|alias| alias.name.as_str())
                .collect::<Vec<_>>()
                .join(" ");
            let options = command
                .arguments
                .iter()
                .filter(|argument| !argument.hidden)
                .flat_map(|argument| {
                    argument
                        .long
                        .iter()
                        .map(|name| format!("--{name}"))
                        .chain(argument.short.iter().map(|name| format!("-{name}")))
                })
                .collect::<Vec<_>>()
                .join(" ");
            body.push_str(&format!(
                "<a class=\"cli-command-link\" id=\"{}\" href=\"{}\" data-reference-entry data-reference-redirect data-reference-search=\"{}\"><span><code>{}</code><small>{}</small></span><span aria-hidden=\"true\">→</span></a>",
                escape_html(&generated_anchor("command", &command.path)),
                escape_html(&route),
                escape_html(&format!("{} {} {} {}", command.path, command.about, aliases, options)),
                escape_html(&command.path),
                if command.about.trim().is_empty() {
                    "Description missing at the parser boundary".to_owned()
                } else {
                    escape_html(&compact_help_summary(&command.about))
                },
            ));
            for argument in command.arguments.iter().filter(|argument| !argument.hidden) {
                body.push_str(&format!(
                    "<a class=\"legacy-reference-anchor\" id=\"{}\" href=\"{}#{}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>",
                    escape_html(&generated_anchor(
                        "argument",
                        &format!("{}::{}", command.path, argument.id),
                    )),
                    escape_html(&route),
                    escape_html(&generated_anchor(
                        "argument",
                        &format!("{}::{}", command.path, argument.id),
                    )),
                ));
            }
        }
        body.push_str("</div></section>");
    }
    body.push_str("</div></div><section class=\"cli-settings-callout\"><h2><a href=\"reference/cli/settings/\">Settings namespaces</a></h2><p>Every configurable setting, grouped by namespace.</p></section>");
    let mut legacy_setting_groups = BTreeMap::new();
    for setting in &reference.settings {
        let namespace = cli_setting_namespace(&setting.path);
        let route = cli_setting_namespace_route(namespace);
        body.push_str(&format!(
            "<a class=\"legacy-reference-anchor\" id=\"{}\" href=\"{}#{}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>",
            escape_html(&generated_anchor("setting", &setting.path)),
            escape_html(&route),
            escape_html(&generated_anchor("setting", &setting.path)),
        ));
        let segments = setting.path.split('.').take(2).collect::<Vec<_>>();
        legacy_setting_groups
            .entry(segments.join("."))
            .or_insert_with(|| namespace.to_owned());
    }
    for (group, fallback) in legacy_setting_groups {
        let target = if namespaces.contains(&group) {
            &group
        } else {
            &fallback
        };
        body.push_str(&format!(
            "<a class=\"legacy-reference-anchor\" id=\"settings-group-{}\" href=\"{}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>",
            escape_html(&slug(&group)),
            escape_html(&cli_setting_namespace_route(target)),
        ));
    }
    reference_page(product, "CLI commands and settings", &body)
}

fn render_cli_argument_names(argument: &CliArgument) -> String {
    let mut names = Vec::new();
    if let Some(short) = argument.short {
        names.push(format!("-{short}"));
    }
    if let Some(long) = &argument.long {
        names.push(format!("--{long}"));
    }
    if names.is_empty() {
        names.push(argument.id.clone());
    }
    names.extend(argument.aliases.iter().filter(|alias| alias.visible).map(
        |alias| match alias.kind {
            CliAliasKind::Name => alias.name.clone(),
            CliAliasKind::ShortFlag => format!("-{}", alias.name),
            CliAliasKind::LongFlag => format!("--{}", alias.name),
        },
    ));
    names.join(", ")
}

fn render_cli_argument_references(command: &CliCommand, ids: &[String]) -> String {
    ids.iter()
        .map(|id| {
            let Some(argument) = command.arguments.iter().find(|argument| argument.id == *id)
            else {
                return format!("<code>{}</code>", escape_html(id));
            };
            let label = format!(
                "<code>{}</code>",
                escape_html(&render_cli_argument_names(argument))
            );
            if argument.hidden {
                label
            } else {
                let anchor =
                    generated_anchor("argument", &format!("{}::{}", command.path, argument.id));
                format!("<a href=\"#{}\">{label}</a>", escape_html(&anchor))
            }
        })
        .collect::<Vec<_>>()
        .join(", ")
}

fn render_cli_argument_index(command: &CliCommand) -> String {
    let groups = [
        (
            "Positional arguments",
            command
                .arguments
                .iter()
                .filter(|argument| !argument.hidden && argument.positional)
                .collect::<Vec<_>>(),
        ),
        (
            "Options",
            command
                .arguments
                .iter()
                .filter(|argument| !argument.hidden && !argument.positional && !argument.inherited)
                .collect::<Vec<_>>(),
        ),
        (
            "Inherited and global options",
            command
                .arguments
                .iter()
                .filter(|argument| !argument.hidden && argument.inherited)
                .collect::<Vec<_>>(),
        ),
    ];
    if groups.iter().all(|(_, arguments)| arguments.is_empty()) {
        return String::new();
    }
    let mut body = "<nav class=\"reference-jump-nav\" aria-labelledby=\"argument-overview-title\"><h2 id=\"argument-overview-title\">Arguments and options</h2><div class=\"reference-jump-groups\">".to_owned();
    for (title, arguments) in groups {
        if arguments.is_empty() {
            continue;
        }
        body.push_str(&format!(
            "<section class=\"reference-jump-group\"><h3>{title}</h3><ul class=\"reference-jump-list\">"
        ));
        for argument in arguments {
            let anchor =
                generated_anchor("argument", &format!("{}::{}", command.path, argument.id));
            let summary = compact_help_summary(&argument.help);
            body.push_str(&format!(
                "<li><a href=\"#{}\"><span><code>{}</code>{}</span><small>{}</small></a></li>",
                escape_html(&anchor),
                escape_html(&render_cli_argument_names(argument)),
                if summary.is_empty() {
                    String::new()
                } else {
                    format!(
                        "<span class=\"reference-jump-summary\">{}</span>",
                        escape_html(&summary),
                    )
                },
                if argument.required {
                    "required"
                } else if argument.inherited {
                    "inherited"
                } else {
                    "optional"
                },
            ));
        }
        body.push_str("</ul></section>");
    }
    body.push_str("</div></nav>");
    body
}

fn render_cli_arguments<'a>(
    command: &CliCommand,
    title: &str,
    arguments: impl Iterator<Item = &'a CliArgument>,
) -> String {
    let arguments = arguments.collect::<Vec<_>>();
    if arguments.is_empty() {
        return String::new();
    }
    let mut body = format!("<section class=\"cli-argument-section\"><h2>{title}</h2>");
    for argument in arguments {
        let anchor = generated_anchor("argument", &format!("{}::{}", command.path, argument.id));
        let action = match argument.action {
            CliArgumentAction::Set => "sets one value",
            CliArgumentAction::Append => "accepts repeated values",
            CliArgumentAction::SetTrue => "sets true",
            CliArgumentAction::SetFalse => "sets false",
            CliArgumentAction::Count => "counts occurrences",
            CliArgumentAction::Help
            | CliArgumentAction::HelpShort
            | CliArgumentAction::HelpLong => "shows help",
            CliArgumentAction::Version => "shows the version",
        };
        let arity = match (argument.arity.min, argument.arity.max) {
            (0, Some(0)) => "no value".to_owned(),
            (min, Some(max)) if min == max => format!("{min} value(s)"),
            (min, Some(max)) => format!("{min}–{max} values"),
            (min, None) => format!("{min} or more values"),
        };
        let names = render_cli_argument_names(argument);
        let mut facts = format!(
            "<div><dt>Behavior</dt><dd>{action}; {arity}{}</dd></div>",
            if argument.required { "; required" } else { "" },
        );
        if argument.global || argument.inherited {
            facts.push_str(&format!(
                "<div><dt>Scope</dt><dd>{}</dd></div>",
                if argument.inherited {
                    "inherited global"
                } else {
                    "global"
                },
            ));
        }
        if argument.exclusive {
            facts.push_str("<div><dt>Exclusive</dt><dd>yes</dd></div>");
        }
        if argument.require_equals {
            facts.push_str("<div><dt>Requires equals sign</dt><dd>yes</dd></div>");
        }
        if !argument.value_names.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Value names</dt><dd>{}</dd></div>",
                argument
                    .value_names
                    .iter()
                    .map(|name| format!("<code>{}</code>", escape_html(name)))
                    .collect::<Vec<_>>()
                    .join(", "),
            ));
        }
        if let Some(delimiter) = argument.value_delimiter {
            facts.push_str(&format!(
                "<div><dt>Value delimiter</dt><dd><code>{}</code></dd></div>",
                escape_html(&delimiter.to_string()),
            ));
        }
        if let Some(terminator) = &argument.value_terminator {
            facts.push_str(&format!(
                "<div><dt>Value terminator</dt><dd><code>{}</code></dd></div>",
                escape_html(terminator),
            ));
        }
        if !argument.defaults.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Default</dt><dd><code>{}</code></dd></div>",
                escape_html(&argument.defaults.join(", ")),
            ));
        }
        if !argument.default_missing_values.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Default when value omitted</dt><dd>{}</dd></div>",
                argument
                    .default_missing_values
                    .iter()
                    .map(|value| format!("<code>{}</code>", escape_html(value)))
                    .collect::<Vec<_>>()
                    .join(", "),
            ));
        }
        if !argument.possible_values.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Values</dt><dd>{}</dd></div>",
                argument
                    .possible_values
                    .iter()
                    .map(|value| format!("<code>{}</code>", escape_html(value)))
                    .collect::<Vec<_>>()
                    .join(", "),
            ));
        }
        if !argument.requires.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Requires</dt><dd>{}</dd></div>",
                render_cli_argument_references(command, &argument.requires),
            ));
        }
        if !argument.conflicts_with.is_empty() {
            facts.push_str(&format!(
                "<div><dt>Conflicts with</dt><dd>{}</dd></div>",
                render_cli_argument_references(command, &argument.conflicts_with),
            ));
        }
        body.push_str(&format!(
            "<article class=\"cli-argument\" id=\"{}\"><header><h3><code>{}</code></h3><a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to {}\">#</a></header>{}<dl class=\"reference-facts\">{facts}</dl></article>",
            escape_html(&anchor),
            escape_html(&names),
            escape_html(&anchor),
            escape_html(&names),
            if argument.help.trim().is_empty() {
                "<p class=\"reference-missing\">No description is available for this argument.</p>".to_owned()
            } else {
                render_cli_help(&argument.help)
            },
        ));
    }
    body.push_str("</section>");
    body
}

fn render_cli_command_page(
    product: &str,
    reference: &GammaLoopReference,
    command: &CliCommand,
) -> String {
    let command_anchor = generated_anchor("command", &command.path);
    let command_line_guide = interface_guide_title(product, "cli");
    let (workflow_route, workflow_title) =
        if command.path == "gammaLoop inspect" || command.path == "gammaLoop approach" {
            (
                "reference/interfaces/#sample-evaluation-contract",
                "Sample evaluation contract",
            )
        } else if command.path.starts_with("gammaLoop generate")
            || command.path == "gammaLoop import graphs"
            || command.path.starts_with("gammaLoop save dot")
            || command.path.starts_with("gammaLoop save uv-forest")
        {
            ("guides/process-generation/", "Process generation workflow")
        } else if command.path.starts_with("gammaLoop integrate")
            || command.path.starts_with("gammaLoop evaluate")
            || command.path.starts_with("gammaLoop inspect")
            || command.path.starts_with("gammaLoop display integrand")
            || command.path.starts_with("gammaLoop display quantities")
            || command.path.starts_with("gammaLoop display observables")
            || command.path.starts_with("gammaLoop display selectors")
        {
            (
                "guides/events-and-observables/",
                "Events and observables workflow",
            )
        } else if command.path.starts_with("gammaLoop set")
            || command.path.starts_with("gammaLoop display settings")
            || command.path.starts_with("gammaLoop approach")
            || command.path.starts_with("gammaLoop bench")
            || command.path.starts_with("gammaLoop profile")
            || command.path.starts_with("gammaLoop batch")
        {
            ("guides/diagnostics/", "Configuration and diagnostics guide")
        } else {
            ("quickstart/cli/", command_line_guide.as_str())
        };
    let related_workflow = match command.path.as_str() {
        "gammaLoop inspect" => {
            "<a href=\"guides/events-and-observables/\">Events and observables workflow</a>"
        }
        "gammaLoop approach" => {
            "<a href=\"guides/diagnostics/\">Configuration and diagnostics guide</a>"
        }
        _ => "",
    };
    let mut body = format!(
        "<span id=\"{}\" aria-hidden=\"true\"></span><p class=\"reference-context\"><a href=\"reference/cli/\">CLI reference</a> <span aria-hidden=\"true\">/</span> Command</p><nav class=\"reference-guide-links\" aria-label=\"CLI reference navigation\"><a href=\"reference/cli/settings/\">Settings namespaces</a><a href=\"{}\">{}</a>{}</nav>",
        escape_html(&command_anchor),
        escape_html(workflow_route),
        escape_html(workflow_title),
        related_workflow,
    );
    if command.about.trim().is_empty() {
        body.push_str(
            "<p class=\"reference-missing\">No description is available for this command.</p>",
        );
    } else {
        body.push_str(&format!(
            "<div class=\"reference-description\">{}</div>",
            render_cli_help(&command.about),
        ));
    }
    body.push_str(&format!(
        "<h2>Synopsis</h2><div class=\"reference-copy-row\"><pre class=\"api-signature\" id=\"{}-usage\"><code data-lang=\"shell\">{}</code></pre><button type=\"button\" data-copy-target=\"{}-usage\">Copy usage</button></div>",
        escape_html(&command_anchor),
        escape_html(&command.usage),
        escape_html(&command_anchor),
    ));
    let aliases = command
        .aliases
        .iter()
        .filter(|alias| alias.visible)
        .map(|alias| match alias.kind {
            CliAliasKind::Name => alias.name.clone(),
            CliAliasKind::ShortFlag => format!("-{}", alias.name),
            CliAliasKind::LongFlag => format!("--{}", alias.name),
        })
        .collect::<Vec<_>>();
    if !aliases.is_empty() {
        body.push_str(&format!(
            "<p class=\"reference-aliases\"><strong>Aliases:</strong> {}</p>",
            aliases
                .iter()
                .map(|alias| format!("<code>{}</code>", escape_html(alias)))
                .collect::<Vec<_>>()
                .join(", "),
        ));
    }
    let prefix = format!("{} ", command.path);
    let direct_children = visible_cli_commands(reference)
        .into_iter()
        .filter(|candidate| {
            candidate.path.starts_with(&prefix) && !candidate.path[prefix.len()..].contains(' ')
        })
        .collect::<Vec<_>>();
    let parent = command.path.rsplit_once(' ').and_then(|(parent, _)| {
        reference
            .commands
            .iter()
            .find(|candidate| candidate.path == parent && !candidate.hidden)
    });
    if parent.is_some() || !direct_children.is_empty() {
        body.push_str("<section class=\"cli-related\"><h2>Command hierarchy</h2><nav aria-label=\"Related commands\">");
        if let Some(parent) = parent {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Parent</span><code>{}</code></a>",
                escape_html(&cli_command_route(&parent.path)),
                escape_html(&parent.path),
            ));
        }
        for child in direct_children {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Subcommand</span><code>{}</code></a>",
                escape_html(&cli_command_route(&child.path)),
                escape_html(&child.path),
            ));
        }
        body.push_str("</nav></section>");
    }
    body.push_str(&render_cli_argument_index(command));
    body.push_str(&render_cli_arguments(
        command,
        "Positional arguments",
        command
            .arguments
            .iter()
            .filter(|argument| !argument.hidden && argument.positional),
    ));
    body.push_str(&render_cli_arguments(
        command,
        "Options",
        command
            .arguments
            .iter()
            .filter(|argument| !argument.hidden && !argument.positional && !argument.inherited),
    ));
    body.push_str(&render_cli_arguments(
        command,
        "Inherited and global options",
        command
            .arguments
            .iter()
            .filter(|argument| !argument.hidden && argument.inherited),
    ));
    reference_page(product, &command.path, &body)
}

fn render_cli_settings_index(product: &str, reference: &GammaLoopReference) -> String {
    let namespaces = cli_setting_namespaces(reference);
    let mut body = format!(
        "<p>{} settings, grouped by namespace. Open a namespace to see its settings and child namespaces.</p><nav class=\"reference-guide-links\" aria-label=\"CLI settings navigation\"><a href=\"reference/cli/\">CLI commands</a><a href=\"guides/diagnostics/\">Precedence and live reload</a></nav><div data-reference-filter-root><div class=\"reference-tools\"><label for=\"settings-namespace-filter\">Filter settings namespaces</label><input id=\"settings-namespace-filter\" type=\"search\" data-reference-filter data-reference-filter-noun=\"namespaces\" placeholder=\"Try runtime.integrator or cli.global\"><output data-reference-filter-count aria-live=\"polite\"></output></div><div class=\"settings-namespace-list\" data-reference-filter-scope>",
        reference.settings.len(),
    );
    for namespace in namespaces {
        let direct = reference
            .settings
            .iter()
            .filter(|setting| cli_setting_namespace(&setting.path) == namespace)
            .count();
        let prefix = format!("{namespace}.");
        let descendants = reference
            .settings
            .iter()
            .filter(|setting| setting.path.starts_with(&prefix))
            .count();
        body.push_str(&format!(
            "<a href=\"{}\" data-reference-entry data-reference-search=\"{}\"><code>{}</code><span>{direct} direct · {descendants} total settings</span></a>",
            escape_html(&cli_setting_namespace_route(&namespace)),
            escape_html(&namespace),
            escape_html(&namespace),
        ));
    }
    body.push_str("</div></div>");
    reference_page(product, "Settings namespaces", &body)
}

fn render_cli_setting(setting: &SettingReference, body: &mut String) {
    let default = setting.default.as_ref().map_or_else(
        || "<span>Not set</span>".to_owned(),
        |value| match value {
            Value::Array(_) | Value::Object(_) => format!(
                "<details><summary>Show structured value</summary><pre><code>{}</code></pre></details>",
                escape_html(&serde_json::to_string_pretty(value).unwrap_or_else(|_| value.to_string())),
            ),
            _ => format!("<code>{}</code>", escape_html(&value.to_string())),
        },
    );
    let anchor = generated_anchor("setting", &setting.path);
    let name = setting
        .path
        .rsplit('.')
        .next()
        .unwrap_or(setting.path.as_str());
    body.push_str(&format!(
        "<section class=\"reference-setting reference-setting-flat\" id=\"{}\"><header><h3><code>{}</code></h3><a class=\"reference-permalink\" href=\"#{}\" aria-label=\"Permanent link to {}\">#</a></header><p class=\"reference-setting-path\">{}</p><div class=\"reference-description\">{}</div><dl class=\"reference-facts\"><div><dt>Type</dt><dd><code>{}</code></dd></div><div><dt>Required</dt><dd>{}</dd></div><div class=\"reference-default\"><dt>Default</dt><dd>{}</dd></div><div><dt>Allowed values</dt><dd>{}</dd></div></dl></section>",
        escape_html(&anchor),
        escape_html(name),
        escape_html(&anchor),
        escape_html(&setting.path),
        escape_html(&setting.path),
        if setting.description.trim().is_empty() {
            "<p class=\"reference-missing\">No description is available for this setting.</p>".to_owned()
        } else {
            render_cli_help(&setting.description)
        },
        escape_html(&setting.value_type),
        if setting.required { "yes" } else { "no" },
        default,
        if setting.possible_values.is_empty() {
            "Any value accepted by the declared type".to_owned()
        } else {
            setting
                .possible_values
                .iter()
                .map(|value| format!("<code>{}</code>", escape_html(value)))
                .collect::<Vec<_>>()
                .join(", ")
        },
    ));
}

fn render_cli_settings_namespace_page(
    product: &str,
    reference: &GammaLoopReference,
    namespace: &str,
    namespaces: &BTreeSet<String>,
) -> String {
    let parent = namespace.rsplit_once('.').map(|(parent, _)| parent);
    let prefix = format!("{namespace}.");
    let children = namespaces
        .iter()
        .filter(|candidate| {
            candidate.starts_with(&prefix) && !candidate[prefix.len()..].contains('.')
        })
        .collect::<Vec<_>>();
    let settings = reference
        .settings
        .iter()
        .filter(|setting| cli_setting_namespace(&setting.path) == namespace)
        .collect::<Vec<_>>();
    let mut body = "<p class=\"reference-context\"><a href=\"reference/cli/settings/\">Settings namespaces</a> <span aria-hidden=\"true\">/</span> Namespace</p><nav class=\"reference-guide-links\" aria-label=\"Settings reference navigation\"><a href=\"reference/cli/\">CLI commands</a><a href=\"guides/diagnostics/\">Configuration and diagnostics guide</a></nav>".to_owned();
    if parent.is_some() || !children.is_empty() {
        body.push_str("<section class=\"settings-hierarchy\"><h2>Namespace hierarchy</h2><nav aria-label=\"Related settings namespaces\">");
        if let Some(parent) = parent {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Parent</span><code>{}</code></a>",
                escape_html(&cli_setting_namespace_route(parent)),
                escape_html(parent),
            ));
        }
        for child in children {
            body.push_str(&format!(
                "<a href=\"{}\"><span>Child</span><code>{}</code></a>",
                escape_html(&cli_setting_namespace_route(child)),
                escape_html(child),
            ));
        }
        body.push_str("</nav></section>");
    }
    if settings.is_empty() {
        body.push_str("<p>This namespace owns child namespaces but no settings directly.</p>");
    } else {
        body.push_str("<nav class=\"reference-jump-nav\" aria-labelledby=\"setting-overview-title\"><h2 id=\"setting-overview-title\">Settings in this namespace</h2><div class=\"reference-jump-groups\"><section class=\"reference-jump-group\"><h3>Setting</h3><ul class=\"reference-jump-list\">");
        for setting in &settings {
            let anchor = generated_anchor("setting", &setting.path);
            let name = setting
                .path
                .rsplit('.')
                .next()
                .unwrap_or(setting.path.as_str());
            let summary = compact_help_summary(&setting.description);
            body.push_str(&format!(
                "<li><a href=\"#{}\"><span><code>{}</code>{}</span><small>{}</small></a></li>",
                escape_html(&anchor),
                escape_html(name),
                if summary.is_empty() {
                    String::new()
                } else {
                    format!(
                        "<span class=\"reference-jump-summary\">{}</span>",
                        escape_html(&summary),
                    )
                },
                escape_html(&setting.value_type),
            ));
        }
        body.push_str(
            "</ul></section></div></nav><h2>Settings</h2><div class=\"reference-setting-list\">",
        );
        for setting in settings {
            render_cli_setting(setting, &mut body);
        }
        body.push_str("</div>");
    }
    reference_page(product, &format!("{namespace} settings"), &body)
}

fn write_gammaloop_reference_pages(
    product: &str,
    reference: &GammaLoopReference,
    site: &Path,
) -> Result<Vec<SitePage>> {
    let mut pages = Vec::new();
    let mut routes = BTreeSet::new();
    for command in visible_cli_commands(reference) {
        let route = cli_command_route(&command.path);
        ensure!(
            routes.insert(route.clone()),
            "duplicate generated CLI route {route}"
        );
        let destination = site.join(&route);
        fs::create_dir_all(&destination)?;
        fs::write(
            destination.join("index.html"),
            render_cli_command_page(product, reference, command),
        )?;
        pages.push(SitePage::new(route, command.path.clone(), "CLI reference"));
    }
    let settings_index = site.join("reference/cli/settings");
    fs::create_dir_all(&settings_index)?;
    fs::write(
        settings_index.join("index.html"),
        render_cli_settings_index(product, reference),
    )?;
    pages.push(SitePage::new(
        "reference/cli/settings/",
        "Settings namespaces",
        "CLI reference",
    ));
    let namespaces = cli_setting_namespaces(reference);
    for namespace in &namespaces {
        let route = cli_setting_namespace_route(namespace);
        ensure!(
            routes.insert(route.clone()),
            "duplicate generated settings route {route}"
        );
        let destination = site.join(&route);
        fs::create_dir_all(&destination)?;
        fs::write(
            destination.join("index.html"),
            render_cli_settings_namespace_page(product, reference, namespace, &namespaces),
        )?;
        pages.push(SitePage::new(
            route,
            format!("{namespace} settings"),
            "CLI reference",
        ));
    }
    Ok(pages)
}

fn render_vakint_generated_reference(product: &str, reference: &VakintReference) -> String {
    let mut body = "<p>This version supports the external tools and topology patterns below. <a href=\"reference/generated/vakint-reference.json\">Download JSON for tooling</a>.</p><h2 id=\"external-dependencies\">External dependencies</h2><table><thead><tr><th>Dependency</th><th>Minimum version</th></tr></thead><tbody>".to_owned();
    for dependency in &reference.dependencies {
        body.push_str(&format!(
            "<tr><td>{}</td><td><code>{}</code></td></tr>",
            escape_html(&dependency.name),
            escape_html(&dependency.minimum_version),
        ));
    }
    body.push_str("</tbody></table><h2>Supported topology patterns</h2><table><thead><tr><th>Name</th><th>Loops</th><th>Top-level propagator slots</th></tr></thead><tbody>");
    for topology in &reference.topologies {
        body.push_str(&format!(
            "<tr id=\"{}\"><td><code>{}</code></td><td>{}</td><td>{}</td></tr>",
            generated_anchor("topology", &topology.name),
            escape_html(&topology.name),
            topology.loops,
            topology.propagator_slots,
        ));
    }
    body.push_str("</tbody></table>");
    reference_page(product, "Topologies and dependencies", &body)
}

fn generated_anchor(kind: &str, key: &str) -> String {
    let hash = key.bytes().fold(0xcbf29ce484222325_u64, |hash, byte| {
        (hash ^ u64::from(byte)).wrapping_mul(0x100000001b3)
    });
    format!("{kind}-{}-{hash:016x}", slug(key))
}

fn validate_generated_anchors(values: impl Iterator<Item = String>) -> Result<()> {
    let mut seen = BTreeSet::new();
    for value in values {
        ensure!(
            seen.insert(value.clone()),
            "duplicate generated anchor {value}"
        );
    }
    Ok(())
}

fn escape_html(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

fn copy_tree(source: &Path, destination: &Path) -> Result<()> {
    let source_metadata = fs::symlink_metadata(source)?;
    ensure!(
        source_metadata.is_dir() && !source_metadata.file_type().is_symlink(),
        "documentation source is not a directory: {}",
        source.display()
    );
    match fs::symlink_metadata(destination) {
        Ok(metadata) => {
            ensure!(
                metadata.is_dir() && !metadata.file_type().is_symlink(),
                "documentation destination is not a directory: {}",
                destination.display()
            );
            for entry in WalkDir::new(destination) {
                let entry = entry?;
                ensure!(
                    entry.file_type().is_dir() || entry.file_type().is_file(),
                    "unsupported documentation artifact {}",
                    entry.path().display()
                );
            }
        }
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
        Err(error) => return Err(error.into()),
    }
    fs::create_dir_all(destination)?;
    for entry in WalkDir::new(source) {
        let entry = entry?;
        let relative = entry.path().strip_prefix(source)?;
        if relative.as_os_str().is_empty() {
            continue;
        }
        let target = destination.join(relative);
        if entry.file_type().is_dir() {
            fs::create_dir_all(&target)?;
        } else if entry.file_type().is_file() {
            if let Some(parent) = target.parent() {
                fs::create_dir_all(parent)?;
            }
            fs::copy(entry.path(), &target)?;
        } else {
            bail!(
                "unsupported documentation artifact {}",
                entry.path().display()
            );
        }
    }
    Ok(())
}

fn replace_cached_tree(source: &Path, destination: &Path) -> Result<()> {
    let parent = destination.parent().context("cached tree has no parent")?;
    fs::create_dir_all(parent)?;
    let staging = TempDirBuilder::new()
        .prefix(".alphal00p-cache-stage-")
        .tempdir_in(parent)?;
    let staged = staging.path().join("tree");
    copy_tree(source, &staged)?;

    let backup = TempDirBuilder::new()
        .prefix(".alphal00p-cache-backup-")
        .tempdir_in(parent)?;
    let backup_path = backup.path().to_path_buf();
    backup.close()?;
    let had_destination = generated_path_exists(destination);
    if had_destination {
        fs::rename(destination, &backup_path)
            .wrap_err_with(|| format!("failed to move cached tree {}", destination.display()))?;
    }
    if let Err(error) = fs::rename(&staged, destination) {
        if had_destination {
            let _ = fs::rename(&backup_path, destination);
        }
        return Err(error)
            .wrap_err_with(|| format!("failed to publish cache {}", destination.display()));
    }
    if had_destination {
        remove_generated_path(&backup_path)?;
    }
    Ok(())
}

fn generated_path_exists(path: &Path) -> bool {
    fs::symlink_metadata(path).is_ok()
}

fn remove_generated_path(path: &Path) -> Result<()> {
    let metadata = match fs::symlink_metadata(path) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error.into()),
    };
    if metadata.is_dir() && !metadata.file_type().is_symlink() {
        fs::remove_dir_all(path)
    } else if metadata.file_type().is_symlink() {
        remove_symlink(path)
    } else {
        fs::remove_file(path)
    }
    .wrap_err_with(|| format!("failed to remove generated path {}", path.display()))
}

fn replace_generated_tree(source: &Path, destination: &Path) -> Result<()> {
    let resolved_source = fs::canonicalize(source)
        .wrap_err_with(|| format!("failed to resolve {}", source.display()))?;
    let existing_destination = closest_existing_directory(destination)
        .context("documentation destination has no existing directory ancestor")?;
    let resolved_destination = fs::canonicalize(&existing_destination)
        .wrap_err_with(|| format!("failed to resolve {}", existing_destination.display()))?
        .join(destination.strip_prefix(&existing_destination)?);
    ensure!(
        resolved_source != resolved_destination
            && !resolved_source.starts_with(&resolved_destination)
            && !resolved_destination.starts_with(&resolved_source),
        "cannot replace overlapping documentation trees {} and {}",
        source.display(),
        destination.display()
    );
    remove_generated_path(destination)
        .wrap_err_with(|| format!("failed to replace {}", destination.display()))?;
    copy_tree(source, destination)
}

fn directory_files(root: &Path) -> Result<BTreeMap<PathBuf, Vec<u8>>> {
    let mut files = BTreeMap::new();
    for entry in WalkDir::new(root) {
        let entry = entry?;
        if entry.file_type().is_file() {
            files.insert(
                entry.path().strip_prefix(root)?.to_path_buf(),
                fs::read(entry.path())?,
            );
        } else if !entry.file_type().is_dir() {
            bail!(
                "unsupported documentation artifact {}",
                entry.path().display()
            );
        }
    }
    Ok(files)
}

fn directories_equal(left: &Path, right: &Path) -> Result<bool> {
    Ok(directory_files(left)? == directory_files(right)?)
}

fn validate_local_target(
    output: &Path,
    link: LinkReference<'_>,
    failures: &mut Vec<String>,
    patterns: &LinkValidationPatterns,
    state: LinkValidationState<'_>,
) -> Result<()> {
    let (linked_pages, link_rewrites, local_paths, snapshot_tag) = state;
    let Some(mut resolved) = resolve_local_link(output, link.source, link.href, local_paths) else {
        return Ok(());
    };
    let source_display = link
        .source
        .strip_prefix(output)
        .unwrap_or(link.source)
        .display();
    if !resolved.starts_with(output) {
        failures.push(format!(
            "{source_display} -> {} (escapes generated output root)",
            link.href
        ));
        return Ok(());
    }
    let mut target_is_file = local_paths
        .entry(resolved.clone())
        .or_insert_with(|| {
            fs::metadata(&resolved)
                .ok()
                .map(|metadata| metadata.file_type())
        })
        .as_ref()
        .is_some_and(|file_type| file_type.is_file());
    if !target_is_file
        && let Some(tag) = snapshot_tag
        && link
            .source
            .strip_prefix(output)
            .is_ok_and(|source| source.starts_with("developers"))
        && let Ok(relative) = resolved.strip_prefix(output)
    {
        let mut components = relative.components();
        if matches!(components.next(), Some(Component::Normal(part)) if part == "products")
            && let Some(Component::Normal(product)) = components.next()
            && matches!(components.next(), Some(Component::Normal(part)) if part == "latest")
        {
            // Snapshot bundles are merged beside the deployed `latest` tree. Validate
            // developer links to that tree against the same route in this snapshot.
            let mut candidate = output
                .join("products")
                .join(product)
                .join("snapshots")
                .join(tag);
            candidate.extend(components.map(|component| component.as_os_str()));
            let candidate_is_directory = local_paths
                .entry(candidate.clone())
                .or_insert_with(|| {
                    fs::metadata(&candidate)
                        .ok()
                        .map(|metadata| metadata.file_type())
                })
                .as_ref()
                .is_some_and(|file_type| file_type.is_dir());
            if candidate_is_directory {
                candidate.push("index.html");
            }
            target_is_file = local_paths
                .entry(candidate.clone())
                .or_insert_with(|| {
                    fs::metadata(&candidate)
                        .ok()
                        .map(|metadata| metadata.file_type())
                })
                .as_ref()
                .is_some_and(|file_type| file_type.is_file());
            if target_is_file {
                resolved = candidate;
            }
        }
    }
    if !target_is_file {
        let target_path = link.href.split(['?', '#']).next().unwrap_or_default();
        let inherited_rust_path = target_path.contains("::")
            || (!target_path.is_empty()
                && !target_path.contains(['/', '.'])
                && !target_path.starts_with('#'));
        if link.rustdoc
            && inherited_rust_path
            && let Some(attribute) = &link.attribute
        {
            // Rustdoc can inline dependency prose whose Rust paths were never
            // resolved to site URLs. Retain the prose, but remove only this
            // confirmed-missing, non-navigable attribute from the copied site.
            link_rewrites
                .entry(link.source.to_path_buf())
                .or_default()
                .push(LinkRewrite {
                    range: attribute.attribute_range.clone(),
                    expected: attribute.attribute.clone(),
                    replacement: String::new(),
                    target_before: link.href.to_owned(),
                    target_after: None,
                });
            return Ok(());
        }
        failures.push(format!("{source_display} -> {}", link.href));
        return Ok(());
    }
    let Some((_, fragment)) = link.href.split_once('#') else {
        return Ok(());
    };
    let fragment = fragment.split('?').next().unwrap_or_default();
    if fragment.is_empty() {
        return Ok(());
    }
    let load_page = |path: &Path| -> Result<(HashSet<String>, Option<String>)> {
        let html = fs::read_to_string(path)?;
        Ok(patterns.page_metadata(&patterns.rendered_html(&html)))
    };
    let mut fragment_exists = |anchors: &HashSet<String>| {
        let rustdoc_source = resolved
            .ancestors()
            .any(|ancestor| ancestor.ends_with(Path::new("reference/rust/src")));
        let rustdoc_target = resolved
            .ancestors()
            .any(|ancestor| ancestor.ends_with(Path::new("reference/rust")));
        let exact_fragment = anchors.contains(fragment)
            || (rustdoc_source
                && fragment.split_once('-').is_some_and(|(start, end)| {
                    start.chars().all(|character| character.is_ascii_digit())
                        && end.chars().all(|character| character.is_ascii_digit())
                        && anchors.contains(start)
                        && anchors.contains(end)
                }));
        let normalized = if exact_fragment {
            Some(fragment.to_owned())
        } else if rustdoc_target
            && let Some(method) = fragment.strip_prefix("tymethod.")
            && anchors.contains(&format!("method.{method}"))
        {
            Some(format!("method.{method}"))
        } else if rustdoc_target
            && let Some((variant, field)) = fragment.split_once(".field.")
            && variant.starts_with("variant.")
            && !field.is_empty()
            && field.chars().all(|character| character.is_ascii_digit())
            && anchors.contains(variant)
        {
            Some(variant.to_owned())
        } else {
            None
        };
        let Some(normalized) = normalized else {
            return false;
        };
        if normalized != fragment {
            let Some(attribute) = &link.attribute else {
                return false;
            };
            let (prefix, raw_fragment) = link
                .href
                .split_once('#')
                .expect("fragment-bearing links were checked above");
            let query = raw_fragment
                .find('?')
                .map_or("", |index| &raw_fragment[index..]);
            link_rewrites
                .entry(link.source.to_path_buf())
                .or_default()
                .push(LinkRewrite {
                    range: attribute.target_range.clone(),
                    expected: link.href.to_owned(),
                    replacement: format!("{prefix}#{normalized}{query}"),
                    target_before: link.href.to_owned(),
                    target_after: Some(format!("{prefix}#{normalized}{query}")),
                });
        }
        true
    };
    if !linked_pages.contains_key(&resolved) {
        linked_pages.insert(resolved.clone(), load_page(&resolved)?);
    }
    let redirect_target = {
        let (anchors, redirect_target) = linked_pages
            .get(&resolved)
            .expect("linked page was inserted before fragment validation");
        if fragment_exists(anchors) {
            return Ok(());
        }
        redirect_target.clone()
    };
    if let Some(redirect_target) = redirect_target
        && let Some(redirected) =
            resolve_local_link(output, &resolved, &redirect_target, local_paths)
        && redirected.starts_with(output)
    {
        let redirected_is_file = local_paths
            .entry(redirected.clone())
            .or_insert_with(|| {
                fs::metadata(&redirected)
                    .ok()
                    .map(|metadata| metadata.file_type())
            })
            .as_ref()
            .is_some_and(|file_type| file_type.is_file());
        if !redirected_is_file {
            failures.push(format!(
                "{source_display} -> {} (missing redirect target {})",
                link.href,
                redirected.display()
            ));
            return Ok(());
        }
        if !linked_pages.contains_key(&redirected) {
            linked_pages.insert(redirected.clone(), load_page(&redirected)?);
        }
        if fragment_exists(
            &linked_pages
                .get(&redirected)
                .expect("redirected page was inserted before fragment validation")
                .0,
        ) {
            return Ok(());
        }
    }
    if link.rustdoc
        && link.href == "index.html#insert-and-complex-keys"
        && let Some(attribute) = &link.attribute
    {
        // Deref-inherited BTreeMap/BTreeSet prose retains this relative link
        // to std::collections even when Rustdoc inlines it into another crate.
        let target = "https://doc.rust-lang.org/std/collections/index.html#insert-and-complex-keys";
        link_rewrites
            .entry(link.source.to_path_buf())
            .or_default()
            .push(LinkRewrite {
                range: attribute.target_range.clone(),
                expected: link.href.to_owned(),
                replacement: target.to_owned(),
                target_before: link.href.to_owned(),
                target_after: Some(target.to_owned()),
            });
        return Ok(());
    }
    failures.push(format!(
        "{source_display} -> {} (missing fragment)",
        link.href
    ));
    Ok(())
}

fn decode_html_text(value: &str) -> String {
    value
        .replace("&amp;", "&")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&quot;", "\"")
        .replace("&#39;", "'")
}

fn resolve_local_link(
    output: &Path,
    source: &Path,
    href: &str,
    local_paths: &mut LocalPathIndex,
) -> Option<PathBuf> {
    let external_scheme = href.split_once(':').is_some_and(|(scheme, remainder)| {
        !remainder.starts_with(':')
            && scheme
                .chars()
                .next()
                .is_some_and(|character| character.is_ascii_alphabetic())
            && scheme
                .chars()
                .all(|character| character.is_ascii_alphanumeric() || "+-.".contains(character))
    });
    if href.is_empty() || href.starts_with("//") || external_scheme {
        return None;
    }
    let href = href.split(['?', '#']).next().unwrap_or_default();
    let relative = Path::new(href);
    let joined = if href.is_empty() {
        source.to_path_buf()
    } else if relative.is_absolute() {
        output.join(relative.strip_prefix("/").ok()?)
    } else {
        source.parent()?.join(relative)
    };
    let mut normalized = PathBuf::new();
    for component in joined.components() {
        match component {
            Component::Prefix(prefix) => normalized.push(prefix.as_os_str()),
            Component::RootDir => normalized.push(Path::new("/")),
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            Component::Normal(part) => normalized.push(part),
        }
    }
    let target_is_directory = local_paths
        .entry(normalized.clone())
        .or_insert_with(|| {
            fs::metadata(&normalized)
                .ok()
                .map(|metadata| metadata.file_type())
        })
        .as_ref()
        .is_some_and(|file_type| file_type.is_dir());
    if href.ends_with('/') || target_is_directory {
        normalized.push("index.html");
    }
    Some(normalized)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn discovers_relocated_workspace_from_temporary_cwd() {
        const EXPECTED_ROOT: &str = "ALPHAL00P_DOCS_DISCOVERY_TEST_ROOT";
        if let Some(expected) = env::var_os(EXPECTED_ROOT) {
            let builder = SiteBuilder::discover().unwrap();
            assert_eq!(builder.root, PathBuf::from(expected));
            assert_eq!(builder.api_root, builder.root.join("docs/api"));
            return;
        }

        let source = SiteBuilder::discover().unwrap();
        let temporary = tempfile::tempdir().unwrap();
        let root = temporary.path().join("staged workspace");
        for file in [
            "docs/products/registry.toml",
            "docs/portal.toml",
            "docs/talks.toml",
            "docs/developers.toml",
            "docs/legacy-prose.toml",
            "docs/data/publications.json",
        ] {
            let destination = root.join(file);
            fs::create_dir_all(destination.parent().unwrap()).unwrap();
            fs::copy(source.root.join(file), destination).unwrap();
        }

        // Subprocesses isolate both the working directory and environment from parallel tests.
        for case in ["nextest", "docs", "precedence"] {
            let mut command = Command::new(env::current_exe().unwrap());
            command
                .args([
                    "--exact",
                    "tests::discovers_relocated_workspace_from_temporary_cwd",
                    "--nocapture",
                ])
                .current_dir(temporary.path())
                .env(EXPECTED_ROOT, &root)
                .env_remove("NEXTEST_WORKSPACE_ROOT")
                .env_remove("GAMMALOOP_WORKSPACE_ROOT")
                .env_remove("ALPHAL00P_DOCS_API_ROOT");
            if case != "docs" {
                command.env("NEXTEST_WORKSPACE_ROOT", &root);
            }
            if case == "docs" {
                command.env("GAMMALOOP_WORKSPACE_ROOT", &root);
            } else if case == "precedence" {
                command.env("GAMMALOOP_WORKSPACE_ROOT", temporary.path().join("missing"));
            }
            assert!(command.status().unwrap().success(), "case: {case}");
        }
    }

    fn write_test_portal(
        builder: &SiteBuilder,
        output: &Path,
        channel: BuildChannel,
        tag: Option<&str>,
    ) {
        let mut renderer = CliTypstRenderer::new(&builder.root);
        builder
            .write_portal(output, channel, tag, None, &mut renderer)
            .unwrap();
    }

    fn generated_component_catalogs(builder: &SiteBuilder, product: &ProductConfig) -> TempDir {
        let catalogs = tempfile::tempdir().unwrap();
        let exporter = builder.catalog_exporter().unwrap();
        for (language, component) in product
            .rust_components
            .iter()
            .map(|component| (ApiLanguage::Rust, component))
            .chain(
                product
                    .python_components
                    .iter()
                    .map(|component| (ApiLanguage::Python, component)),
            )
        {
            builder
                .component_catalog_from(
                    product,
                    language,
                    component,
                    ComponentCatalogSource::Generate {
                        root: catalogs.path(),
                        exporter: exporter.as_ref(),
                    },
                )
                .unwrap();
        }
        catalogs
    }

    #[test]
    fn snapshot_tags_are_safe_semver_routes() {
        assert!(looks_like_version("0.17.0"));
        assert!(looks_like_version("1.2.3-rc.1"));
        assert!(!looks_like_version("main"));
        assert!(validate_route_segment("linnet-v0.17.0").is_ok());
        assert!(validate_route_segment("../latest").is_err());
    }

    #[test]
    fn immutable_snapshot_navigation_does_not_link_mutable_developer_notes() {
        let builder = SiteBuilder::discover().unwrap();
        let product = &builder.registry.product[0];
        let current = SitePage::new("", &product.title, "Overview");
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Snapshot,
            snapshot_tag: Some("v0.3.4"),
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/gammaloop/snapshots/v0.3.4/".to_owned(),
            components: Vec::new(),
        };
        let sidebar =
            builder.site_sidebar(product, &metadata, &current, "", BuildScope::FullSite, &[]);
        assert!(!sidebar.contains("developers/"));
        assert!(!sidebar.contains("For developers"));
        assert!(!sidebar.contains("citations/"));
    }

    #[test]
    fn snapshot_developer_product_links_follow_the_documented_revision() {
        let html =
            r#"<a href="../../../products/spenso/latest/tutorial/#first-result">Tutorial</a>"#;
        let rendered = rewrite_developer_source_links(
            html,
            Path::new("docs/architecture/spenso-architecture.typ"),
            "0123456789abcdef",
            &BTreeMap::new(),
            Path::new("."),
            BuildChannel::Snapshot,
            Some("v0.3.4"),
        )
        .unwrap();

        assert_eq!(
            rendered,
            r#"<a href="../../../products/spenso/snapshots/v0.3.4/tutorial/#first-result">Tutorial</a>"#
        );
    }

    #[test]
    fn python_sidebar_lists_only_the_current_module_and_marks_one_page() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let component = product.python_components.first().unwrap();
        let module_route = format!("reference/python/{}/", component.id);
        let engine_route = format!("{module_route}Engine/");
        let result_route = format!("{module_route}results/EvaluationResult/");
        let generated = vec![
            SitePage::new(&engine_route, "gammaloop.Engine", "Python API"),
            SitePage::new(&result_route, "gammaloop.EvaluationResult", "Python API"),
            SitePage::new(
                "reference/cli/generate/",
                "gammaloop generate",
                "CLI reference",
            ),
        ];
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/gammaloop/latest/".to_owned(),
            components: Vec::new(),
        };
        let current = SitePage::new(&result_route, "EvaluationResult", "Python API");
        let sidebar = builder.site_sidebar(
            product,
            &metadata,
            &current,
            "",
            BuildScope::FullSite,
            &generated,
        );

        assert!(sidebar.contains(&format!(
            "<p class=\"sidebar-group-title\">{} symbols</p>",
            python_display_module(component)
        )));
        assert!(sidebar.contains(&format!(
            "<nav class=\"sidebar-group sidebar-python-group\" aria-label=\"{} Python symbols\">",
            python_display_module(component)
        )));
        assert!(sidebar.contains(&format!("href=\"{module_route}\">Module overview</a>")));
        assert!(sidebar.contains(&format!("href=\"{engine_route}\"><code>Engine</code></a>")));
        assert!(sidebar.contains(
            "href=\"reference/python/gammaloop-python/results/EvaluationResult/\" aria-current=\"page\"><code>results.EvaluationResult</code></a>"
        ));
        assert!(
            sidebar.contains("href=\"reference/python/\" aria-current=\"location\">Python API</a>")
        );
        assert!(!sidebar.contains("gammaloop generate"));
        assert_eq!(sidebar.matches("aria-current=\"page\"").count(), 1);

        let module = SitePage::new(&module_route, "gammaloop Python API", "Reference");
        let module_sidebar = builder.site_sidebar(
            product,
            &metadata,
            &module,
            "",
            BuildScope::FullSite,
            &generated,
        );
        assert!(module_sidebar.contains(&format!(
            "href=\"{module_route}\" aria-current=\"page\">Module overview</a>"
        )));
        assert_eq!(module_sidebar.matches("aria-current=\"page\"").count(), 1);

        let tutorial = SitePage::new("tutorial/", "Tutorial", "Tutorial");
        let tutorial_sidebar = builder.site_sidebar(
            product,
            &metadata,
            &tutorial,
            "",
            BuildScope::FullSite,
            &generated,
        );
        assert!(!tutorial_sidebar.contains("sidebar-python-group"));
    }

    #[test]
    fn every_registered_component_tag_family_matches_its_manifest_version() {
        let builder = SiteBuilder::discover().unwrap();
        for product in &builder.registry.product {
            for component in product
                .rust_components
                .iter()
                .chain(&product.python_components)
            {
                let version = builder.component_version(component).unwrap();
                for prefix in [&component.package, &component.id] {
                    builder
                        .validate_snapshot_tag(&format!("{prefix}-v{version}"))
                        .unwrap();
                }
            }
        }
        let gamma = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap()
            .python_components
            .iter()
            .find(|component| component.package == "gammaloop")
            .unwrap();
        builder
            .validate_snapshot_tag(&format!("v{}", builder.component_version(gamma).unwrap()))
            .unwrap();
        assert!(builder.validate_snapshot_tag("linnet-v0.0.0").is_err());
    }

    #[test]
    fn slugs_are_stable() {
        assert_eq!(slug("Dirac & color algebra"), "dirac-color-algebra");
    }

    #[test]
    fn cli_special_path_segments_have_stable_routes() {
        assert_eq!(
            cli_command_route("gammaLoop !"),
            "reference/cli/commands/gammaloop/bang/"
        );
        assert_eq!(
            cli_command_route("gammaLoop result[]"),
            "reference/cli/commands/gammaloop/result-items/"
        );
    }

    #[test]
    fn product_bundles_render_authored_typst_but_allow_package_assets() {
        let builder = SiteBuilder::discover().unwrap();
        let site = tempfile::tempdir().unwrap();
        let package = site
            .path()
            .join("products/linnet/latest/assets/typst/linnest/src");
        fs::create_dir_all(&package).unwrap();
        fs::write(package.join("lib.typ"), "#let package-asset = true\n").unwrap();
        builder
            .validate_generated_links(site.path(), false, None)
            .unwrap();

        let leaked = site
            .path()
            .join("products/linnet/latest/reference/content/changelog.typ");
        fs::create_dir_all(leaked.parent().unwrap()).unwrap();
        fs::write(&leaked, "= Changelog\n").unwrap();
        let error = builder
            .validate_generated_links(site.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains(
            "authored Typst source was published instead of rendered: products/linnet/latest/reference/content/changelog.typ"
        ));
        assert!(package.join("lib.typ").is_file());
    }

    #[test]
    fn cli_reference_index_and_manpages_preserve_parser_semantics() {
        let builder = SiteBuilder::discover().unwrap();
        let (reference, _) = builder.generated_references().unwrap();
        let commands = visible_cli_commands(&reference);
        let index = render_gammaloop_reference_index("GammaLoop", &reference);
        let (command, argument) = commands
            .iter()
            .find_map(|command| {
                command
                    .arguments
                    .iter()
                    .find(|argument| argument.long.as_deref() == Some("clean-state"))
                    .map(|argument| (*command, argument))
            })
            .unwrap();
        let route = cli_command_route(&command.path);
        let argument_anchor =
            generated_anchor("argument", &format!("{}::{}", command.path, argument.id));
        let command_page = render_cli_command_page("GammaLoop", &reference, command);
        let quit_page = render_cli_command_page(
            "GammaLoop",
            &reference,
            commands
                .iter()
                .find(|command| command.path == "gammaLoop quit")
                .expect("the CLI exposes quit"),
        );
        let all_command_pages = commands
            .iter()
            .map(|command| render_cli_command_page("GammaLoop", &reference, command))
            .collect::<String>();

        assert!(index.contains(&format!("{} public commands", commands.len())));
        assert!(index.contains(&format!(
            "<a href=\"reference/generated/gammaloop-reference.json\">schema v{} JSON</a>",
            reference.schema_version
        )));
        assert!(index.contains("data-reference-filter-noun=\"commands\""));
        assert!(!index.contains("Clap parser"));
        assert!(!index.contains("portal-kicker"));
        assert!(index.contains("class=\"cli-command-link\""));
        assert!(index.contains("data-reference-filter"));
        assert!(
            index.contains("data-reference-entry data-reference-redirect data-reference-search")
        );
        assert!(!index.contains("gammaLoop help"));
        assert!(!index.contains("<details"));
        assert!(
            index.contains("href=\"quickstart/cli/\">Using GammaLoop from the command line</a>")
        );
        assert!(index.contains(&format!(
            "id=\"{}\" href=\"{route}#{argument_anchor}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"",
            argument_anchor,
        )));
        assert!(command_page.contains(&format!(
            "<article class=\"cli-argument\" id=\"{argument_anchor}\""
        )));
        assert!(command_page.contains("--clean-state"));
        assert!(command_page.contains("sets true; no value"));
        assert!(command_page.contains("Copy usage"));
        assert!(!command_page.contains("Copy command"));
        // The contextual parent link is not repeated in the navigation row.
        assert!(command_page.contains("<a href=\"reference/cli/\">CLI reference</a>"));
        assert!(!command_page.contains(">All commands</a>"));
        assert!(command_page.contains("href=\"reference/cli/settings/\">Settings namespaces</a>"));
        assert!(!command_page.contains("--clean-state &lt;"));
        assert!(!command_page.contains("<details"));
        assert!(!command_page.contains("data-reference-entry"));
        assert!(!command_page.contains("data-reference-search"));
        assert!(
            quit_page
                .contains("href=\"quickstart/cli/\">Using GammaLoop from the command line</a>")
        );
        assert!(all_command_pages.contains(
            "Process reference: <code>#&lt;id&gt;</code>, <code>name:&lt;name&gt;</code>"
        ));
        assert!(all_command_pages.contains("dotted <code>KEY=VALUE</code> assignments"));
    }

    #[test]
    fn multiline_cli_help_uses_compact_summaries_and_block_markup() {
        let help = "Quote-free process specification.\n\nNotes: - `veto` excludes particles. - `only` keeps particles.\n\nA final paragraph\ncontinues on another line.";

        assert_eq!(
            compact_help_summary(help),
            "Quote-free process specification."
        );
        assert_eq!(
            compact_help_summary(
                "Wrap indices with a header. # Arguments - `header`: wrapper # Returns Expression"
            ),
            "Wrap indices with a header."
        );
        let rendered = render_cli_help(help);
        assert!(rendered.contains("<p>Quote-free process specification.</p>"));
        assert!(rendered.contains("<p>Notes:</p><ul>"));
        assert!(rendered.contains("<li><code>veto</code> excludes particles.</li>"));
        assert!(rendered.contains("<li><code>only</code> keeps particles.</li>"));
        assert!(rendered.contains("<p>A final paragraph continues on another line.</p>"));
    }

    #[test]
    fn cli_manpages_preserve_value_and_global_parser_facts() {
        let builder = SiteBuilder::discover().unwrap();
        let (reference, _) = builder.generated_references().unwrap();
        let page = |path: &str| {
            let command = visible_cli_commands(&reference)
                .into_iter()
                .find(|command| command.path == path)
                .unwrap();
            render_cli_command_page("GammaLoop", &reference, command)
        };

        let import_model = page("gammaLoop import model");
        assert!(import_model.contains("<div><dt>Requires equals sign</dt><dd>yes</dd></div>"));
        assert!(
            import_model
                .contains("<div><dt>Value names</dt><dd><code>SIMPLIFY_MODEL</code></dd></div>")
        );

        let inspect = page("gammaLoop inspect");
        let graph_id_anchor = generated_anchor("argument", "gammaLoop inspect::graph_id");
        let discrete_dim_anchor = generated_anchor("argument", "gammaLoop inspect::discrete_dim");
        assert!(inspect.contains("href=\"guides/events-and-observables/\""));
        assert!(inspect.contains("<div><dt>Value names</dt><dd><code>POINT</code></dd></div>"));
        assert!(inspect.contains(&format!(
            "<div><dt>Requires</dt><dd><a href=\"#{graph_id_anchor}\"><code>--graph-id</code></a></dd></div>"
        )));
        assert!(inspect.contains(&format!(
            "<div><dt>Conflicts with</dt><dd><a href=\"#{discrete_dim_anchor}\"><code>-d, --discrete-dim</code></a></dd></div>"
        )));
        assert_eq!(
            inspect
                .matches("<div><dt>Value delimiter</dt><dd><code>,</code></dd></div>")
                .count(),
            2
        );

        let approach = page("gammaLoop approach");
        assert!(approach.contains("href=\"guides/diagnostics/\""));

        let generate = page("gammaLoop generate");
        assert!(generate.contains("href=\"guides/process-generation/\""));
        assert!(generate.contains("<div><dt>Scope</dt><dd>global</dd></div>"));
        let generate_xs = page("gammaLoop generate xs");
        assert!(generate_xs.contains("<div><dt>Scope</dt><dd>inherited global</dd></div>"));

        let save_dot = page("gammaLoop save dot");
        assert!(
            save_dot.contains(
                "<div><dt>Default when value omitted</dt><dd><code>true</code></dd></div>"
            )
        );
    }

    #[test]
    fn cli_settings_use_namespace_pages_and_canonical_fragments() {
        let builder = SiteBuilder::discover().unwrap();
        let (reference, _) = builder.generated_references().unwrap();
        let setting = reference.settings.first().unwrap();
        let namespace = cli_setting_namespace(&setting.path);
        let route = cli_setting_namespace_route(namespace);
        let anchor = generated_anchor("setting", &setting.path);
        let namespaces = cli_setting_namespaces(&reference);
        let index = render_gammaloop_reference_index("GammaLoop", &reference);
        let settings_index = render_cli_settings_index("GammaLoop", &reference);
        let namespace_page =
            render_cli_settings_namespace_page("GammaLoop", &reference, namespace, &namespaces);
        let site = tempfile::tempdir().unwrap();
        let pages = write_gammaloop_reference_pages("GammaLoop", &reference, site.path()).unwrap();

        assert!(settings_index.contains(&format!("href=\"{route}\"")));
        assert!(settings_index.contains("data-reference-entry data-reference-search"));
        assert!(settings_index.contains("data-reference-filter-noun=\"namespaces\""));
        assert!(!settings_index.contains("actual schema namespaces"));
        assert!(namespace_page.contains(
            "<a href=\"reference/cli/settings/\">Settings namespaces</a> <span aria-hidden=\"true\">/</span> Namespace"
        ));
        assert!(!namespace_page.contains(">All namespaces</a>"));
        assert!(namespace_page.contains("<h2>Settings</h2>"));
        assert!(namespace_page.contains("href=\"guides/diagnostics/\""));
        assert!(namespace_page.contains(&format!(
            "<section class=\"reference-setting reference-setting-flat\" id=\"{anchor}\""
        )));
        assert!(!namespace_page.contains("<details"));
        assert!(!namespace_page.contains("data-reference-entry"));
        assert!(!namespace_page.contains("data-reference-search"));
        assert!(index.contains(&format!(
            "id=\"{anchor}\" href=\"{route}#{anchor}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\""
        )));
        assert!(site.path().join(&route).join("index.html").is_file());
        assert!(pages.iter().any(|page| page.route == route));
    }

    #[test]
    fn python_module_indexes_use_the_public_module_name() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "spenso")
            .unwrap();
        let component = product.python_components.first().unwrap();
        let module = python_display_module(component);
        let catalog = builder
            .component_catalog(product, ApiLanguage::Python, component)
            .unwrap();
        let rendered =
            render_python_catalog_for_module(&catalog, module, "spynso3.pyi", "0123456789abcdef");
        let routes = python_item_routes(&catalog);
        let supported = catalog_surface_items(&catalog.root, true);
        let (path, item) = supported
            .first()
            .map(|(path, item)| (path.as_slice(), *item))
            .unwrap();
        let symbol = render_python_item_page(
            &catalog,
            module,
            (path, item),
            "spynso3.pyi",
            "0123456789abcdef",
            &routes,
            (None, None),
        );

        assert_eq!(module, "symbolica.community.tensor");
        assert_ne!(module, catalog.component.package);
        assert_eq!(item.required_features.as_slice(), ["python-stubs"]);
        assert!(rendered.contains(&format!("<p><code>{module}</code> · version")));
        assert!(!rendered.contains(&format!(
            "<p><code>{}</code> · version",
            catalog.component.package
        )));
        assert!(rendered.contains(
            "<strong>Source-build provenance:</strong> this catalog was generated with <code>python-stubs</code>."
        ));
        assert!(!symbol.contains("api-feature-requirement"));
        assert!(symbol.contains("href=\"guides/python/\""));
        // Only the summary paragraph precedes the symbol filter; the extended
        // module prose and its example wait in a closed disclosure.
        assert_in_order(
            &rendered,
            &[
                "<p>Symbolic and component-based tensor manipulation.</p></div>",
                "<details class=\"reference-module-notes\"><summary>Module notes and example</summary>",
                "AUTO (also exported as _)",
                "<pre><code data-lang=\"python\">",
                "</details><section id=\"python-inventory-title\"",
                ">Filter symbols</label>",
            ],
        );
        assert!(!rendered.contains("<details class=\"reference-module-notes\" open"));
        assert_eq!(
            rendered.matches("class=\"reference-module-notes\"").count(),
            1
        );
    }

    #[test]
    fn python_symbol_links_cover_prose_and_inline_code_but_not_existing_links_or_examples() {
        let links = BTreeMap::from([
            (
                "EvaluationResult".to_owned(),
                "reference/python/gammaloop-python/EvaluationResult/".to_owned(),
            ),
            (
                "amp".to_owned(),
                "reference/python/gammaloop-python/amp/".to_owned(),
            ),
        ]);
        let rendered = link_python_symbols(
            "<article><p>EvaluationResult and gammaloop.EvaluationResult, but not EvaluationResults.</p><p><code>EvaluationResult</code> at https://example.test/EvaluationResult?value=amp, HTTPS://example.test/EvaluationResult, ftp://example.test/EvaluationResult, data:text/plain,EvaluationResult, docs.example/EvaluationResult, or reference/EvaluationResult/ &amp; standalone amp.</p><a href=\"manual/\">EvaluationResult</a><pre><code>EvaluationResult()</code></pre></article>",
            &links,
        );

        assert_eq!(
            rendered
                .matches("href=\"reference/python/gammaloop-python/EvaluationResult/\"")
                .count(),
            3
        );
        assert!(rendered.contains("<code><a href=\"reference/python/gammaloop-python/EvaluationResult/\">EvaluationResult</a></code>"));
        assert!(rendered.contains("EvaluationResults"));
        assert!(rendered.contains("https://example.test/EvaluationResult?value=amp"));
        assert!(rendered.contains("HTTPS://example.test/EvaluationResult"));
        assert!(rendered.contains("ftp://example.test/EvaluationResult"));
        assert!(rendered.contains("data:text/plain,EvaluationResult"));
        assert!(rendered.contains("docs.example/EvaluationResult"));
        assert!(rendered.contains("reference/EvaluationResult/"));
        assert!(rendered.contains("<a href=\"manual/\">EvaluationResult</a>"));
        assert!(rendered.contains("<pre><code>EvaluationResult()</code></pre>"));
        assert!(rendered.contains(
            "&amp; standalone <a href=\"reference/python/gammaloop-python/amp/\">amp</a>"
        ));
    }

    #[test]
    fn catalog_doc_text_renders_markup_instead_of_exposing_source_syntax() {
        let rust = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::RustMarkdown,
                "Use [`Engine`] with the [interface guide](reference/interfaces/).\n\n# Safety\nKeep `state` alive.",
            ),
            3,
        );
        assert!(rust.contains("<code>Engine</code>"));
        assert!(rust.contains("href=\"reference/interfaces/\""));
        assert!(rust.contains("<h3>Safety</h3>"));
        assert!(!rust.contains("[`Engine`]"));

        let typst = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::TypstMarkup,
                "Read the #link(\"reference/rust/\")[Rust API] for the #emph[complete] surface.",
            ),
            3,
        );
        assert!(typst.contains("href=\"reference/rust/\""));
        assert!(typst.contains("<em>complete</em>"));
        assert!(!typst.contains("#link"));

        let python = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Construct one engine.\n\n**Lifecycle:** retained.\n\n# Arguments\n- engine: active engine\n\n```python\nengine = Engine()\n```\n\n## Examples\n```python\nengine.run()\n```\n\nReuse the engine.\n\n",
            ),
            3,
        );
        assert!(python.contains("<strong>Lifecycle:</strong> retained."));
        assert!(python.contains("<h3>Arguments</h3>"));
        assert!(python.contains("<code data-lang=\"python\">engine = Engine()</code>"));
        assert!(python.contains("<code data-lang=\"python\">engine.run()</code>"));
        assert!(python.contains("<p>Reuse the engine.</p>"));
        assert!(!python.contains("```"));
        assert_eq!(
            render_doc_inline(
                "Use :class:`Particle`, :meth:`Model.particle`, and :attr:`name`.",
                DocFormat::PythonDocstring,
            ),
            "Use <code>Particle</code>, <code>Model.particle</code>, and <code>name</code>."
        );
    }

    #[test]
    fn markdown_style_python_returns_render_as_prose() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "# Returns\nThe simplified expression is returned without changing the input.",
            ),
            3,
        );

        assert!(rendered.contains(
            "<section class=\"api-doc-section api-doc-returns\"><h3>Returns</h3><p>The simplified expression is returned without changing the input.</p>"
        ));
        assert!(!rendered.contains("class=\"api-doc-type\""));
    }

    #[test]
    fn python_variant_sections_render_as_definitions() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Execution modes.\n\nVariants\n--------\nSingle : Execute one rewrite\nAll : Execute every rewrite",
            ),
            3,
        );

        assert!(rendered.contains("class=\"api-doc-section api-doc-variants\""));
        assert!(rendered.contains("<dt><code>Single</code></dt>"));
        assert!(rendered.contains("<dd><p>Execute one rewrite</p></dd>"));
        assert!(!rendered.contains("<p>Single : Execute one rewrite"));
    }

    #[test]
    fn numpy_examples_render_prose_and_indented_python_separately() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Examples\n--------\nIterate over grouped values::\n\n    for name, values in groups.items():\n        for value in values:\n            print(name, value)",
            ),
            3,
        );

        assert!(rendered.contains("<p>Iterate over grouped values:</p>"));
        assert!(rendered.contains(
            "<code data-lang=\"python\">for name, values in groups.items():\n    for value in values:\n        print(name, value)</code>"
        ));
        assert!(!rendered.contains("<code data-lang=\"python\">Iterate over grouped values"));

        let prose =
            render_python_example(&["Leave ``model`` as the final expression in a notebook cell."]);
        assert!(prose.contains(
            "<p>Leave <code>model</code> as the final expression in a notebook cell.</p>"
        ));
        assert!(!prose.contains("data-lang=\"python\""));
    }

    #[test]
    fn numpy_literal_examples_end_before_dedented_prose() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Examples\n--------\nEvaluate one value::\n\n    result = evaluate(1)\n    assert result\n\nThe fixture checks API plumbing.",
            ),
            3,
        );

        assert!(
            rendered
                .contains("<code data-lang=\"python\">result = evaluate(1)\nassert result</code>")
        );
        assert!(rendered.contains("<p>The fixture checks API plumbing.</p>"));
    }

    #[test]
    fn python_doctest_examples_render_as_copyable_source() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Examples\n--------\n>>> values = [\n...     1,\n...     2,\n... ]\n>>> sum(values)\n3",
            ),
            3,
        );

        assert!(rendered.contains(
            "<code data-lang=\"python\">values = [\n    1,\n    2,\n]\nsum(values)</code>"
        ));
        assert!(!rendered.contains("&gt;&gt;&gt;"));
        assert!(!rendered.contains("\n3</code>"));

        let mixed = render_python_example(&[
            "Load a model:",
            "",
            ">>> model = Model(path)",
            "",
            "Then generate diagrams:",
            "",
            ">>> model.generate_diagrams(incoming, outgoing)",
        ]);
        assert!(mixed.contains("<p>Load a model:</p>"));
        assert!(mixed.contains("<code data-lang=\"python\">model = Model(path)</code>"));
        assert!(mixed.contains("<p>Then generate diagrams:</p>"));
        assert!(mixed.contains(
            "<code data-lang=\"python\">model.generate_diagrams(incoming, outgoing)</code>"
        ));
        assert!(!mixed.contains("&gt;&gt;&gt;"));
    }

    #[test]
    fn python_doctests_without_an_examples_heading_render_as_source() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Call with a value:\n\n>>> value = 2\n>>> value * value\n4",
            ),
            3,
        );

        assert!(rendered.contains("<p>Call with a value:</p>"));
        assert!(rendered.contains("<code data-lang=\"python\">value = 2\nvalue * value</code>"));
        assert!(!rendered.contains("&gt;&gt;&gt;"));
    }

    #[test]
    fn python_doctest_main_remains_at_module_scope() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Examples\n--------\n>>> def main():\n...     return 1\n>>> main()\n1",
            ),
            3,
        );

        assert!(
            rendered
                .contains("<code data-lang=\"python\">def main():\n    return 1\nmain()</code>")
        );
        assert!(!rendered.contains("&gt;&gt;&gt;"));
    }

    #[test]
    fn fenced_python_doctests_render_source_without_prompts_or_output() {
        let rendered = render_doc_text(
            &alphal00p_docs_schema::DocText::new(
                DocFormat::PythonDocstring,
                "Examples\n--------\n```python\n>>> def main():\n...     return 1\n>>> main()\n1\n```",
            ),
            3,
        );

        assert!(
            rendered
                .contains("<code data-lang=\"python\">def main():\n    return 1\nmain()</code>")
        );
        assert!(!rendered.contains("&gt;&gt;&gt;"));
        assert!(!rendered.contains("\n1</code>"));
    }

    #[test]
    fn compiled_developer_typst_allows_safe_urls_images_and_prose() {
        let source = "<main><a href=\"guide?x=1&amp;y=2\">Guide</a><img src=\"data:image/png;base64,AAAA\"><pre><code>url(example)</code></pre></main>";
        assert!(validate_developer_typst_body(source).is_ok());
    }

    #[test]
    fn compiled_developer_typst_rejects_active_content() {
        for source in [
            "<script>alert(1)</script>",
            "<main onload=\"alert(1)\"></main>",
            "<svg/onload=alert(1)></svg>",
            "<a href=\"javascript:alert(1)\">Open</a>",
            "<a href=\"   javascript:alert(1)\">Open</a>",
            "<a href=javascript:alert(1)>Open</a>",
            "<a href=\"java&#x73;cript:alert(1)\">Open</a>",
            "<iframe src=\"page.html\"></iframe>",
            "<meta http-equiv=\"refresh\" content=\"0; url=/\">",
            "<main style=\"background: url(javascript:alert(1))\"></main>",
            "<img src=\"data:image/svg+xml;base64,AAAA\">",
        ] {
            assert!(validate_developer_typst_body(source).is_err(), "{source}");
        }
    }

    #[test]
    fn developer_typst_requires_one_matching_leading_title() {
        let source = "<h2>Architecture &amp; design</h2><h3>Scope</h3>";
        let title = leading_developer_title(source).unwrap();
        assert_eq!(title.title, "Architecture & design");
        assert_eq!(&source[title.range], "<h2>Architecture &amp; design</h2>");
        assert!(leading_developer_title("<p>Before</p><h2>Title</h2>").is_err());
        assert!(leading_developer_title("<h2>One</h2><h2>Two</h2>").is_err());
    }

    #[test]
    fn documentation_issue_routes_have_one_root_separator() {
        let url = documentation_issue_url(
            "GammaLoop tutorial",
            "/products/gammaloop/latest/tutorial/",
            "0123456789abcdef",
        );
        assert!(url.contains("%2Fgammaloop%2Fproducts%2Fgammaloop"));
        assert!(!url.contains("%2Fgammaloop%2F%2Fproducts"));
    }

    #[test]
    fn developer_note_code_uses_theme_aware_syntax_classes() {
        let builder = SiteBuilder::discover().unwrap();
        let note = builder
            .developers
            .section
            .iter()
            .flat_map(|section| &section.note)
            .next()
            .unwrap();
        let rendered = format!(
            "<html><head><title>Note</title></head><body><h2>{}</h2><pre><code><span style=\"color: #d73948\">let</span> x = <span style=\"color: #4b69c6\">call</span>(<span style=\"color: #198810\">\"text\"</span>, <span style=\"color: #b60157\">1</span>) <span style=\"color: #74747c\">// note</span> <span style=\"color: #16718d\">slot!</span><span style=\"color: #301414\">derive</span></code></pre></body></html>",
            escape_html(&note.title),
        );
        let (body, _) = builder
            .developer_note_body(
                &rendered,
                note,
                "0123456789abcdef",
                &BTreeMap::new(),
                BuildChannel::Latest,
                None,
            )
            .unwrap();
        assert!(!body.contains("style=\"color:"), "{body}");
        for class in [
            "syntax-keyword",
            "syntax-call",
            "syntax-string",
            "syntax-number",
            "syntax-comment",
            "syntax-label",
            "syntax-attribute",
        ] {
            assert!(
                body.contains(&format!("<span class=\"{class}\">")),
                "{body}"
            );
        }
    }

    #[test]
    fn developer_typst_preserves_safe_compiler_head_styles() {
        let html = "<html><head><title>Note</title><style>math { display: block; }</style></head><body></body></html>";
        assert_eq!(
            extract_typst_head_styles(html).unwrap(),
            "<style>math { display: block; }</style>"
        );
        assert!(
            extract_typst_head_styles(
                "<html><head><style>@import url(https://example.test)</style></head><body></body></html>"
            )
            .is_err()
        );
    }

    #[test]
    fn prose_source_gate_rejects_new_and_parallel_markdown() {
        let temporary = tempfile::tempdir().unwrap();
        fs::write(temporary.path().join("README.md"), "Compatibility readme").unwrap();
        fs::write(temporary.path().join("new-note.md"), "New prose").unwrap();
        let mut builder = SiteBuilder::discover().unwrap();
        builder.root = temporary.path().to_path_buf();
        builder.legacy_prose = LegacyProseConfig {
            schema: LEGACY_PROSE_SCHEMA_VERSION,
            source: Vec::new(),
        };
        assert!(builder.check_prose_sources().is_err());

        builder.legacy_prose.source.push("new-note.md".into());
        assert!(builder.check_prose_sources().is_err());
        builder.legacy_prose.source.clear();
        fs::write(temporary.path().join("new-note.typ"), "= New prose").unwrap();
        assert!(builder.check_prose_sources().is_err());
    }

    #[test]
    fn prose_source_gate_distinguishes_runtime_assets_from_neighboring_prose() {
        let temporary = tempfile::tempdir().unwrap();
        let mut builder = SiteBuilder::discover().unwrap();
        builder.root = temporary.path().to_path_buf();
        for asset in [
            "crates/feynkit-py/src/cff/display.html",
            "examples/layout/impred/playground.html",
        ] {
            let path = temporary.path().join(asset);
            fs::create_dir_all(path.parent().unwrap()).unwrap();
            fs::write(&path, "Asset").unwrap();
            assert!(builder.check_prose_sources().is_ok(), "{asset}");
            let prose = path.parent().unwrap().join("new-note.html");
            fs::write(&prose, "New prose").unwrap();
            assert!(builder.check_prose_sources().is_err(), "{asset}");
            fs::remove_file(prose).unwrap();
        }
    }

    #[test]
    fn prose_source_gate_rejects_format_variants_and_readme_typ() {
        let temporary = tempfile::tempdir().unwrap();
        fs::write(temporary.path().join("README.md"), "Compatibility readme").unwrap();
        let mut builder = SiteBuilder::discover().unwrap();
        builder.root = temporary.path().to_path_buf();
        builder.legacy_prose = LegacyProseConfig {
            schema: LEGACY_PROSE_SCHEMA_VERSION,
            source: Vec::new(),
        };
        assert!(builder.check_prose_sources().is_ok());
        // On a case-insensitive filesystem, writing readme.md over README.md
        // preserves the original directory entry's allowed spelling.
        fs::remove_file(temporary.path().join("README.md")).unwrap();

        for source in [
            "new-note.MD",
            "new-note.markdown",
            "new-note.mdx",
            "new-note.HTML",
            "new-note.htm",
            "new-note.shtml",
            "new-note.rst",
            "new-note.adoc",
            "new-note.org",
            "new-note.TYP",
            "readme.md",
            "readme.typ",
        ] {
            let path = temporary.path().join(source);
            fs::write(&path, "New prose").unwrap();
            assert!(builder.check_prose_sources().is_err(), "{source}");
            fs::remove_file(path).unwrap();
        }

        fs::write(temporary.path().join("README.md"), "Compatibility readme").unwrap();
        fs::write(temporary.path().join("README.typ"), "= Duplicate readme").unwrap();
        assert!(builder.check_prose_sources().is_err());
    }

    #[test]
    fn rustdoc_uses_the_derive_page_for_derive_macros() {
        assert_eq!(
            rustdoc_macro_prefix(Some(
                "#[derive(SimpleRepresentation)] #[representation(...)]"
            )),
            "derive"
        );
        assert_eq!(rustdoc_macro_prefix(Some("macro_rules! graph")), "macro");
        assert_eq!(rustdoc_macro_prefix(None), "macro");

        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "spenso")
            .unwrap();
        let component = product
            .rust_components
            .iter()
            .find(|component| component.id == "spenso-macros")
            .unwrap();
        let catalog = builder
            .component_catalog(product, ApiLanguage::Rust, component)
            .unwrap();
        let item = catalog
            .root
            .scopes
            .get("supported")
            .unwrap()
            .items
            .values()
            .find(|item| item.id == "SimpleRepresentation")
            .unwrap();
        assert_eq!(
            rustdoc_href(&catalog, item),
            "reference/rust/spenso_macros/derive.SimpleRepresentation.html"
        );
        let mut entries = Vec::new();
        append_catalog_search_with_component_name(
            &catalog,
            &catalog.root,
            &catalog.component.id,
            &mut entries,
        );
        assert!(entries.iter().any(|entry| {
            entry.href == "reference/rust/spenso_macros/derive.SimpleRepresentation.html"
        }));
    }

    #[test]
    fn rustdoc_type_prefix_uses_the_declaration_not_doc_prose() {
        let mut structure = DocItem::new(
            "HedgeGraph",
            "HedgeGraph",
            "Half-edge graph",
            alphal00p_docs_schema::DocItemKind::Type,
        );
        structure.signature = Some(
            "#[doc = \"The type used by clients.\"] pub struct HedgeGraph<T> { value: T }".into(),
        );
        assert_eq!(rustdoc_type_prefix(&structure), "struct");

        let mut alias = DocItem::new(
            "Graph",
            "Graph",
            "Graph alias",
            alphal00p_docs_schema::DocItemKind::Type,
        );
        alias.signature =
            Some("/// A structure-shaped type. pub type Graph = HedgeGraph<()>;".into());
        assert_eq!(rustdoc_type_prefix(&alias), "type");

        let mut enumeration = DocItem::new(
            "Flow",
            "Flow",
            "Flow",
            alphal00p_docs_schema::DocItemKind::Type,
        );
        enumeration.signature = Some("/// The type of flow. pub enum Flow { Source, Sink }".into());
        assert_eq!(rustdoc_type_prefix(&enumeration), "enum");
    }

    #[test]
    fn rustdoc_sidecars_reject_invalid_documentation_links_and_markup() {
        for lint in [
            "rustdoc::broken_intra_doc_links",
            "rustdoc::invalid_html_tags",
            "rustdoc::bare_urls",
        ] {
            assert!(STRICT_RUSTDOC_FLAGS.contains(&format!("-D {lint}")));
        }
    }

    #[test]
    fn rustdoc_cache_requires_every_product_root_crate() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "spenso")
            .unwrap();
        let cache = tempfile::tempdir().unwrap();
        fs::write(cache.path().join("crates.js"), "crate data").unwrap();
        for directory in ["search.index", "src", "static.files"] {
            fs::create_dir(cache.path().join(directory)).unwrap();
        }
        for component in &product.rust_components {
            let root = cache.path().join(component.package.replace('-', "_"));
            fs::create_dir_all(&root).unwrap();
            fs::write(root.join("index.html"), component.id.as_bytes()).unwrap();
        }
        assert!(rustdoc_tree_complete(product, cache.path()));

        fs::remove_file(cache.path().join("spenso_macros/index.html")).unwrap();
        assert!(!rustdoc_tree_complete(product, cache.path()));
    }

    #[test]
    fn disabled_rustdoc_caching_creates_no_sidecar_root() {
        let temporary = tempfile::tempdir().unwrap();
        let target = temporary.path().join("cargo-target-v1");
        fs::create_dir(&target).unwrap();

        assert_eq!(
            prepare_persistent_rustdoc_cache(RustdocCacheMode::Disabled, &target).unwrap(),
            None
        );
        assert!(!target.join("alphal00p-product-rustdoc-v1").exists());

        let cache = prepare_persistent_rustdoc_cache(RustdocCacheMode::Refresh, &target)
            .unwrap()
            .unwrap();
        assert_eq!(cache, target.join("alphal00p-product-rustdoc-v1"));
        assert!(cache.is_dir());
    }

    #[cfg(unix)]
    #[test]
    fn persistent_rustdoc_cache_rejects_a_symlinked_root() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let target = temporary.path().join("cargo-target-v1");
        let external = temporary.path().join("external");
        fs::create_dir(&target).unwrap();
        fs::create_dir(&external).unwrap();
        symlink(&external, target.join("alphal00p-product-rustdoc-v1")).unwrap();

        let error =
            prepare_persistent_rustdoc_cache(RustdocCacheMode::Refresh, &target).unwrap_err();
        assert!(format!("{error:#}").contains("not a symlink"));
        assert!(external.read_dir().unwrap().next().is_none());
    }

    #[test]
    fn replacing_a_rustdoc_cache_removes_stale_files() {
        let temporary = tempfile::tempdir().unwrap();
        let source = temporary.path().join("source");
        let cache = temporary.path().join("cache/product");
        fs::create_dir_all(&source).unwrap();
        fs::create_dir_all(&cache).unwrap();
        fs::write(source.join("current.html"), "current").unwrap();
        fs::write(cache.join("stale.html"), "stale").unwrap();

        replace_cached_tree(&source, &cache).unwrap();

        assert_eq!(
            fs::read_to_string(cache.join("current.html")).unwrap(),
            "current"
        );
        assert!(!cache.join("stale.html").exists());
    }

    #[test]
    fn component_catalogs_are_loaded_from_the_watch_cache() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let component = product.rust_components.first().unwrap();
        let catalog = DocCatalog::new(
            alphal00p_docs_schema::DocProduct::new(&product.id, &product.title),
            alphal00p_docs_schema::DocComponent::new(
                &component.id,
                &component.package,
                "cached component",
                "1.0.0",
                ApiLanguage::Rust,
            ),
            DocScope::new("root", "Cached API"),
        );
        let cache = tempfile::tempdir().unwrap();
        let path = cache
            .path()
            .join(&product.id)
            .join(format!("{}.json", component.id));
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, serde_json::to_vec(&catalog).unwrap()).unwrap();

        let loaded = builder
            .component_catalog_from(
                product,
                ApiLanguage::Rust,
                component,
                ComponentCatalogSource::Reuse(cache.path()),
            )
            .unwrap();
        assert_eq!(loaded, catalog);

        fs::remove_file(path).unwrap();
        assert!(
            builder
                .component_catalog_from(
                    product,
                    ApiLanguage::Rust,
                    component,
                    ComponentCatalogSource::Reuse(cache.path()),
                )
                .is_err()
        );
    }

    #[test]
    fn complete_reference_page_caches_are_reused() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let cache_root = tempfile::tempdir().unwrap();
        let cache = cache_root.path().join(&product.id);
        let generated = SitePage::new(
            "reference/cli/generate/",
            "gammaloop generate",
            "CLI reference",
        );
        for route in [
            "reference/",
            "reference/python/",
            "reference/rust/",
            "reference/cli/",
            "reference/cli/generate/",
        ] {
            let directory = cache.join(route);
            fs::create_dir_all(&directory).unwrap();
            fs::write(directory.join("index.html"), format!("cached {route}")).unwrap();
        }
        for component in &product.python_components {
            let directory = cache.join("reference/python").join(&component.id);
            fs::create_dir_all(&directory).unwrap();
            fs::write(directory.join("index.html"), &component.id).unwrap();
        }
        fs::write(
            cache.join("generated-pages.json"),
            serde_json::to_vec(std::slice::from_ref(&generated)).unwrap(),
        )
        .unwrap();
        fs::write(cache.join("cache-key.json"), b"current metadata").unwrap();
        assert!(reference_page_tree_complete(
            product,
            &cache,
            std::slice::from_ref(&generated)
        ));

        let site = tempfile::tempdir().unwrap();
        let restored = builder
            .restore_reference_pages(product, site.path(), cache_root.path(), b"current metadata")
            .unwrap()
            .unwrap();
        assert_eq!(restored.len(), 1);
        assert_eq!(restored[0].route, generated.route);
        assert_eq!(
            fs::read_to_string(site.path().join("reference/cli/generate/index.html")).unwrap(),
            "cached reference/cli/generate/"
        );
        assert!(
            builder
                .restore_reference_pages(
                    product,
                    site.path(),
                    cache_root.path(),
                    b"different metadata",
                )
                .unwrap()
                .is_none()
        );

        fs::remove_file(cache.join("reference/cli/generate/index.html")).unwrap();
        assert!(
            builder
                .restore_reference_pages(
                    product,
                    site.path(),
                    cache_root.path(),
                    b"current metadata",
                )
                .unwrap()
                .is_none()
        );
    }

    #[cfg(unix)]
    #[test]
    fn failed_rustdoc_cache_staging_preserves_the_previous_tree() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let source = temporary.path().join("source");
        let cache = temporary.path().join("cache/product");
        fs::create_dir_all(&source).unwrap();
        fs::create_dir_all(&cache).unwrap();
        fs::write(cache.join("previous.html"), "previous").unwrap();
        symlink(cache.join("previous.html"), source.join("unsupported-link")).unwrap();

        assert!(replace_cached_tree(&source, &cache).is_err());
        assert_eq!(
            fs::read_to_string(cache.join("previous.html")).unwrap(),
            "previous"
        );
    }

    #[test]
    fn persistent_rustdoc_targets_accept_dedicated_safe_roots() {
        let temporary = tempfile::tempdir().unwrap();
        let workspace = temporary.path().join("workspace");
        fs::create_dir_all(workspace.join("target")).unwrap();

        let watch_root = workspace.join("target/watch-session/rustdoc");
        assert_eq!(
            prepare_persistent_rustdoc_target(&workspace, &watch_root).unwrap(),
            watch_root.join("cargo-target-v1")
        );

        let nix_root = temporary.path().join("nix-build/alphal00p-docs-rustdoc");
        assert_eq!(
            prepare_persistent_rustdoc_target(&workspace, &nix_root).unwrap(),
            nix_root.join("cargo-target-v1")
        );
    }

    #[test]
    fn persistent_rustdoc_targets_reject_workspace_and_arbitrary_roots() {
        let builder = SiteBuilder::discover().unwrap();
        let workspace = &builder.root;
        let arbitrary = workspace
            .parent()
            .unwrap()
            .join("alphal00p-docs-unrelated-cache");

        assert!(prepare_persistent_rustdoc_target(workspace, workspace).is_err());
        assert!(prepare_persistent_rustdoc_target(workspace, &arbitrary).is_err());
        assert!(
            prepare_persistent_rustdoc_target(workspace, Path::new("target/watch/../../outside"))
                .is_err()
        );
    }

    #[cfg(unix)]
    #[test]
    fn persistent_rustdoc_target_rejects_symlink_escape() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let workspace = temporary.path().join("workspace");
        fs::create_dir_all(workspace.join("target")).unwrap();
        let repository = SiteBuilder::discover().unwrap().root;
        let escape = temporary.path().join("escape");
        symlink(repository, &escape).unwrap();

        let error =
            prepare_persistent_rustdoc_target(&workspace, &escape.join("cache")).unwrap_err();
        assert!(format!("{error:#}").contains("escapes"));
    }

    #[cfg(unix)]
    #[test]
    fn cached_rustdoc_symlink_is_unlinked_without_touching_its_target() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let target = temporary.path().join("cargo-target-v1");
        let external = temporary.path().join("external-docs");
        fs::create_dir_all(&target).unwrap();
        fs::create_dir_all(&external).unwrap();
        fs::write(external.join("keep.txt"), "keep").unwrap();
        symlink(&external, target.join("doc")).unwrap();

        clear_persistent_rustdoc_output(&target).unwrap();

        assert!(external.join("keep.txt").is_file());
        assert!(fs::symlink_metadata(target.join("doc")).is_err());
    }

    #[test]
    fn local_links_resolve_lexically() {
        let output = Path::new("/tmp/site");
        let source = output.join("products/gammaloop/latest/index.html");
        let mut local_paths = LocalPathIndex::new();
        assert_eq!(
            resolve_local_link(output, &source, "../../linnet/latest/", &mut local_paths).unwrap(),
            output.join("products/linnet/latest/index.html")
        );
        assert!(
            resolve_local_link(output, &source, "https://example.com", &mut local_paths).is_none()
        );
    }

    #[test]
    fn generated_links_cannot_escape_the_output_root() {
        let builder = SiteBuilder::discover().unwrap();
        let temporary = tempfile::tempdir().unwrap();
        let output = temporary.path().join("site");
        fs::create_dir_all(&output).unwrap();
        fs::write(temporary.path().join("outside.html"), "outside").unwrap();
        fs::write(
            output.join("index.html"),
            r#"<a href="../outside.html">outside</a>"#,
        )
        .unwrap();

        let error = builder
            .validate_generated_links(&output, false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("escapes generated output root"));
    }

    #[test]
    fn snapshot_developer_links_validate_against_the_same_snapshot_route() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let developer = output
            .path()
            .join("developers/architecture/example/index.html");
        let snapshot = output
            .path()
            .join("products/linnet/snapshots/v1.2.3/guides/clinnet/index.html");
        fs::create_dir_all(developer.parent().unwrap()).unwrap();
        fs::create_dir_all(snapshot.parent().unwrap()).unwrap();
        fs::write(&snapshot, r#"<h1 id="python-api">Python API</h1>"#).unwrap();
        fs::write(
            &developer,
            r#"<a href="/products/linnet/latest/guides/clinnet/#python-api">Clinnet</a>"#,
        )
        .unwrap();

        builder
            .validate_generated_links(output.path(), false, Some("v1.2.3"))
            .unwrap();

        fs::write(
            developer,
            r#"<a href="/products/linnet/latest/guides/misspelled/">broken</a>"#,
        )
        .unwrap();
        let error = builder
            .validate_generated_links(output.path(), false, Some("v1.2.3"))
            .unwrap_err();
        assert!(format!("{error:#}").contains("guides/misspelled"));
    }

    #[test]
    fn rustdoc_links_are_validated_only_when_rustdoc_is_included() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let rustdoc = output.path().join("reference/rust/example");
        fs::create_dir_all(&rustdoc).unwrap();
        fs::write(
            rustdoc.join("index.html"),
            r#"<a href="missing.html">missing</a>"#,
        )
        .unwrap();

        builder
            .validate_generated_links(output.path(), false, None)
            .unwrap();
        let error = builder
            .validate_generated_links(output.path(), true, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing.html"));
    }

    #[test]
    fn rustdoc_link_validation_uses_rendered_tags_and_source_line_ranges() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let rustdoc = output.path().join("reference/rust/example");
        let source = output.path().join("reference/rust/src/example");
        fs::create_dir_all(&rustdoc).unwrap();
        fs::create_dir_all(rustdoc.join("traits")).unwrap();
        fs::create_dir_all(&source).unwrap();
        fs::write(
            rustdoc.join("index.html"),
            r##"<script>const template = `<link href="missing/${f}">`;</script>
                <div data-href="missing-data-link.html">not a link</div>
                <a href="../src/example/lib.rs.html#10-12">source</a>
                <a HREF = "enum.Value.html#variant.Grouped.field.0">tuple variant field</a>
                <a HREF=enum.Value.html#variant.Grouped>unquoted link</a>
                <a href="traits/trait.Iterable.html#associatedtype.Data">redirected item</a>
                <a HrEf = trait.Iterable.html#tymethod.iter_flat>trait method</a>
                <a href=guide>extensionless local page</a>
                <a HREF = "crate::Span">inherited type</a>
                <a href="dispatcher#default">inherited module</a>
                <a href="javascript:void(0)">rustdoc control</a>"##,
        )
        .unwrap();
        fs::write(
            rustdoc.join("enum.Value.html"),
            r#"<section id="variant.Grouped">Grouped</section>"#,
        )
        .unwrap();
        fs::write(
            rustdoc.join("traits/trait.Iterable.html"),
            r#"<meta http-equiv="refresh" content="0;URL=../trait.Iterable.html">"#,
        )
        .unwrap();
        fs::write(
            rustdoc.join("trait.Iterable.html"),
            r#"<section id="associatedtype.Data">Data</section><section id="method.iter_flat">iter_flat</section>"#,
        )
        .unwrap();
        fs::write(
            source.join("lib.rs.html"),
            "<a href=#10 id=10 data-nosnippet>10</a><a href=#12 id=12 data-nosnippet>12</a>",
        )
        .unwrap();
        fs::write(rustdoc.join("guide"), "extensionless page").unwrap();

        builder
            .validate_generated_links(output.path(), true, None)
            .unwrap();
        let normalized = fs::read_to_string(rustdoc.join("index.html")).unwrap();
        assert!(normalized.contains("HREF = \"enum.Value.html#variant.Grouped\""));
        assert!(normalized.contains("HrEf = trait.Iterable.html#method.iter_flat"));
        assert!(normalized.contains("href=guide"));
        assert!(normalized.contains("href=\"javascript:void(0)\""));
        assert!(!normalized.contains("crate::Span"));
        assert!(!normalized.contains("href=\"dispatcher#default\""));
    }

    #[test]
    fn rustdoc_link_repairs_can_run_before_whole_site_validation() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let rustdoc = output.path().join("reference/rust/example");
        fs::create_dir_all(&rustdoc).unwrap();
        fs::write(
            output.path().join("index.html"),
            r#"<a href="not-built-yet.html">unfinished site</a>"#,
        )
        .unwrap();
        fs::write(
            rustdoc.join("index.html"),
            r#"<a href="crate::Span">inherited type</a>"#,
        )
        .unwrap();

        builder
            .validate_generated_links_in_roots(output.path(), true, &[rustdoc.as_path()], None)
            .unwrap();

        let normalized = fs::read_to_string(rustdoc.join("index.html")).unwrap();
        assert_eq!(normalized, "<a>inherited type</a>");
    }

    #[test]
    fn generated_link_validation_rejects_phantom_anchors() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        fs::write(
            output.path().join("index.html"),
            r#"<a href="target.html#description">phantom</a>"#,
        )
        .unwrap();
        fs::write(
            output.path().join("target.html"),
            r#"<meta name="description"><div data-id="description"></div><!-- <p id="description">comment</p> -->"#,
        )
        .unwrap();

        let error = builder
            .validate_generated_links(output.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing fragment"));
    }

    #[test]
    fn generated_link_validation_accepts_named_anchors() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        fs::write(
            output.path().join("index.html"),
            r#"<a href="target.html#legacy">legacy anchor</a>"#,
        )
        .unwrap();
        fs::write(
            output.path().join("target.html"),
            r#"<meta name="legacy"><a name="legacy"></a>"#,
        )
        .unwrap();

        builder
            .validate_generated_links(output.path(), false, None)
            .unwrap();
    }

    #[test]
    fn generated_link_validation_rejects_source_ranges_on_ordinary_pages() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        fs::write(
            output.path().join("index.html"),
            r#"<a href="target.html#10-12">not a source range</a>"#,
        )
        .unwrap();
        fs::write(
            output.path().join("target.html"),
            r#"<a id="10"></a><a id="12"></a>"#,
        )
        .unwrap();

        let error = builder
            .validate_generated_links(output.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing fragment"));
    }

    #[test]
    fn generated_search_links_are_validated_without_rewriting_html() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let rustdoc = output.path().join("reference/rust");
        fs::create_dir_all(&rustdoc).unwrap();
        let search_index = rustdoc.join("search-index.json");
        fs::write(rustdoc.join("index.html"), "index").unwrap();
        fs::write(
            rustdoc.join("target.html"),
            r#"<section id="method.run"></section>"#,
        )
        .unwrap();
        let search = serde_json::to_vec(&vec![SearchEntry {
            title: "Run".to_owned(),
            summary: "Run the example".to_owned(),
            href: "target.html#tymethod.run".to_owned(),
            kind: "rust-api".to_owned(),
            text: String::new(),
        }])
        .unwrap();
        fs::write(&search_index, &search).unwrap();

        let error = builder
            .validate_generated_links(output.path(), true, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing fragment"));
        assert_eq!(fs::read(search_index).unwrap(), search);
        assert_eq!(
            fs::read_to_string(rustdoc.join("index.html")).unwrap(),
            "index"
        );
    }

    #[test]
    fn repository_source_links_are_checked_against_the_workspace() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        let revision = builder.git_commit().unwrap();
        fs::write(
            output.path().join("index.html"),
            format!(
                r#"<a href="https://github.com/alphal00p/gammaloop/blob/{revision}/Cargo.toml#L1">source</a>"#
            ),
        )
        .unwrap();
        builder
            .validate_generated_links(output.path(), false, None)
            .unwrap();

        fs::write(
            output.path().join("index.html"),
            format!(
                r#"<a href="https://github.com/alphal00p/gammaloop/blob/{revision}/does-not-exist.rs#L1">source</a>"#
            ),
        )
        .unwrap();
        let error = builder
            .validate_generated_links(output.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing repository source"));

        for target in [
            format!("https://github.com/alphal00p/gammaloop/blob/{revision}/docs"),
            format!("https://raw.githubusercontent.com/alphal00p/gammaloop/{revision}/docs"),
        ] {
            fs::write(
                output.path().join("index.html"),
                format!(r#"<a href="{target}">source</a>"#),
            )
            .unwrap();
            let error = builder
                .validate_generated_links(output.path(), false, None)
                .unwrap_err();
            assert!(format!("{error:#}").contains("missing repository source file"));
        }

        fs::write(
            output.path().join("index.html"),
            r#"<a href="https://github.com/alphal00p/gammaloop/blob/wrong-revision/Cargo.toml#L1">source</a>"#,
        )
        .unwrap();
        let error = builder
            .validate_generated_links(output.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("does not match documented revision"));
    }

    #[test]
    fn repository_source_paths_are_normalized_and_contained() {
        assert_eq!(
            repository_source_path(
                "https://github.com/alphal00p/gammaloop/blob/revision/crates/example/src/lib.rs#L4"
            )
            .unwrap(),
            Some((
                "revision".to_owned(),
                PathBuf::from("crates/example/src/lib.rs"),
                true
            ))
        );
        assert_eq!(
            repository_source_path(
                "https://raw.githubusercontent.com/alphal00p/gammaloop/revision/docs/README.md"
            )
            .unwrap(),
            Some(("revision".to_owned(), PathBuf::from("docs/README.md"), true))
        );
        assert!(
            repository_source_path("https://github.com/other/repository/blob/revision/file.rs")
                .unwrap()
                .is_none()
        );
        assert!(
            repository_source_path(
                "https://github.com/alphal00p/gammaloop/blob/revision/../../outside.rs"
            )
            .is_err()
        );
        assert!(
            repository_source_path("https://github.com/alphal00p/gammaloop/blob/revision/docs")
                .unwrap()
                .is_some()
        );
        assert!(
            repository_source_path("https://github.com/alphal00p/gammaloop/blob/revision/")
                .is_err()
        );
    }

    #[test]
    fn full_site_developer_links_rebase_from_root_and_nested_pages() {
        assert_eq!(page_root_prefix(""), "");
        assert_eq!(page_root_prefix("tutorial/"), "../");
        assert_eq!(page_root_prefix("reference/interfaces/"), "../../");
        assert_eq!(page_root_prefix("reference/python/component/"), "../../../");

        let developer_link = r#"<a href="../../../developers/architecture/gammaloop-architecture/">Architecture</a>"#;
        let output = Path::new("/tmp/site");
        let mut local_paths = LocalPathIndex::new();
        for (route, expected) in [
            (
                "",
                "../../../developers/architecture/gammaloop-architecture/",
            ),
            (
                "tutorial/",
                "../../../../developers/architecture/gammaloop-architecture/",
            ),
            (
                "reference/interfaces/",
                "../../../../../developers/architecture/gammaloop-architecture/",
            ),
        ] {
            let rendered = rewrite_page_links(developer_link, &page_root_prefix(route)).unwrap();
            assert!(rendered.contains(&format!("href=\"{expected}\"")));
            let source = output
                .join("products/gammaloop/latest")
                .join(route)
                .join("index.html");
            assert_eq!(
                resolve_local_link(output, &source, expected, &mut local_paths).unwrap(),
                output.join("developers/architecture/gammaloop-architecture/index.html"),
            );
        }

        let rendered = rewrite_page_links(
            r##"<a href="reference/python/">API</a><a href="#local">Local</a><a href="https://example.test">External</a>"##,
            "../../",
        )
        .unwrap();
        assert!(rendered.contains(r#"href="../../reference/python/""#));
        assert!(rendered.contains(r##"href="#local""##));
        assert!(rendered.contains(r#"href="https://example.test""#));

        let mut headings = "<h2>Tutorial</h2><h3>Step</h3><h4>Detail</h4>".to_owned();
        promote_heading_hierarchy(&mut headings);
        assert_eq!(headings, "<h1>Tutorial</h1><h2>Step</h2><h3>Detail</h3>");
    }

    #[test]
    fn release_headings_omit_only_empty_sections() {
        let body = "<h1>Versions</h1>\n<h2>Unreleased</h2>\n<h2>0.5.6</h2>\n<h3>Fixed</h3><ul><li>Metric initialization</li></ul>\n<h2>0.5.5</h2><p>Kept notes</p>\n<h2>Empty tail</h2>\n";
        let rendered = omit_empty_release_headings(body).unwrap();
        assert!(!rendered.contains("Unreleased"));
        assert!(!rendered.contains("Empty tail"));
        assert!(rendered.contains("<h2>0.5.6</h2>\n<h3>Fixed</h3>"));
        assert!(rendered.contains("<li>Metric initialization</li>"));
        assert!(rendered.contains("<h2>0.5.5</h2><p>Kept notes</p>"));
    }

    #[test]
    fn pagination_keeps_generated_reference_before_version_history() {
        let builder = SiteBuilder::discover().unwrap();
        for product in &builder.registry.product {
            let pages = product_site_pages(product);
            let authored = product
                .pages
                .iter()
                .map(|page| page.route.as_str())
                .collect::<BTreeSet<_>>();
            let last_authored_reference = pages
                .iter()
                .rposition(|page| {
                    page.group == "Reference" && authored.contains(page.route.as_str())
                })
                .unwrap();
            let first_version_history = pages
                .iter()
                .position(|page| page.group == "Version history")
                .unwrap();
            let generated_reference = pages
                .iter()
                .enumerate()
                .filter(|(_, page)| {
                    page.group == "Reference" && !authored.contains(page.route.as_str())
                })
                .map(|(index, _)| index)
                .collect::<Vec<_>>();

            assert!(!generated_reference.is_empty(), "{}", product.id);
            assert!(
                generated_reference.iter().all(|index| {
                    *index > last_authored_reference && *index < first_version_history
                }),
                "{}",
                product.id
            );
        }
    }

    #[test]
    fn rendered_search_text_keeps_prose_without_chrome_or_code_blocks() {
        let html = r#"<!doctype html><html><body><nav>Install chrome noise</nav><article class="docs-article"><h1>Install Linnet</h1><p>Install Linnet for graph work.</p><nav>Draw graph navigation</nav><pre><code>cargo install noisy-example</code></pre><p>Version <code>0.6</code> is current.</p></article><footer>Footer noise</footer></body></html>"#;

        let text = rendered_article_search_text(html).unwrap();

        assert_eq!(
            text,
            "Install Linnet Install Linnet for graph work. Version 0.6 is current."
        );
    }

    #[test]
    fn rendered_search_text_omits_inline_outlines() {
        let html = concat!(
            "<!doctype html><html><body><article class=\"docs-article\"><p>Persisted state.</p>",
            "<details class=\"docs-inline-toc\"><summary>On this page</summary>",
            "<nav aria-label=\"On this page\"><a href=\"#choose-a-task\">Choose a task</a></nav></details>",
            "<h2 id=\"choose-a-task\">Choose a task</h2><p>Pick one.</p>",
            "<details class=\"developer-inline-toc\"><summary>On this page</summary></details>",
            "<details><summary>Show details</summary><p>Kept.</p></details></article></body></html>",
        );

        assert_eq!(
            rendered_article_search_text(html).unwrap(),
            "Persisted state. Choose a task Pick one. Show details Kept."
        );
    }

    #[test]
    fn site_search_uses_body_text_and_de_ranks_non_current_developer_hits() {
        let script = fs::read_to_string(
            SiteBuilder::discover()
                .unwrap()
                .root
                .join("docs/assets/site.js"),
        )
        .unwrap();
        for contract in [
            "const text = normalizeSearch(entry.text);",
            "if (text.includes(term)) score += 3;",
            "if (/command|setting/.test(kind)) score += 120;",
            "if (!/developer current /.test(kind)) score -= 120;",
        ] {
            assert!(
                script.contains(contract),
                "missing search contract: {contract}"
            );
        }
    }

    #[test]
    fn rendered_transitive_typst_headings_are_searchable() {
        let builder = SiteBuilder::discover().unwrap();
        for (product_id, page_id, html, expected_title, expected_href) in [
            (
                "linnet",
                "linnest",
                r#"<!doctype html><html><body><article><h3 id="graph-objects">Graph <code>Objects</code></h3></article></body></html>"#,
                "Graph Objects",
                "guides/linnest/#graph-objects",
            ),
            (
                "gammaloop",
                "kurvst",
                r#"<!doctype html><html><body><article><h2 id="path-wire-format">Path Wire Format</h2></article></body></html>"#,
                "Path Wire Format",
                "guides/kurvst/#path-wire-format",
            ),
            (
                "linnet",
                "clinnet-releases",
                r#"<!doctype html><html><body><article><h2 id="0-1-8-2025-12-04"><a href="https://example.test">0.1.8</a> - 2025-12-04</h2></article></body></html>"#,
                "0.1.8 - 2025-12-04",
                "version-history/clinnet/#0-1-8-2025-12-04",
            ),
        ] {
            let product = builder
                .registry
                .product
                .iter()
                .find(|product| product.id == product_id)
                .unwrap();
            let page = product
                .pages
                .iter()
                .find(|page| page.id == page_id)
                .unwrap();
            let mut entries = Vec::new();

            append_rendered_page_search(product, page, &page.route, html, &mut entries).unwrap();

            assert_eq!(entries.len(), 1);
            assert_eq!(entries[0].title, expected_title);
            assert_eq!(entries[0].href, expected_href);
            assert_eq!(
                entries[0].summary,
                format!("{} · {}", product.title, page.title)
            );
        }
    }

    #[test]
    fn typst_reference_search_uses_qualified_symbols_without_parameter_noise() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "linnet")
            .unwrap();
        let page = product
            .pages
            .iter()
            .find(|page| page.id == "typst-graph")
            .unwrap();
        let html = r#"<!doctype html><html><body><article class="docs-article"><h2 id="graph">graph</h2><h3 id="build">build</h3><h4 id="parameters">Parameters</h4><h5 id="input">input</h5><p>Input graph data.</p></article></body></html>"#;
        let mut entries = Vec::new();

        append_rendered_page_search(product, page, &page.route, html, &mut entries).unwrap();

        assert!(
            entries
                .iter()
                .any(|entry| entry.title == "graph.build" && entry.href.ends_with("#build"))
        );
        assert!(
            entries
                .iter()
                .all(|entry| entry.title != "Parameters" && entry.title != "input")
        );
        assert!(
            rendered_article_search_text(html)
                .unwrap()
                .contains("Input graph data")
        );
    }

    #[test]
    fn typst_module_symbol_anchors_are_qualified_without_qualifying_concepts() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "linnet")
            .unwrap();
        let page = SitePage::new("reference/typst/graph/", "graph module", "Typst API");
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        fs::write(
            destination.join("index.html"),
            r##"<!doctype html><html><body><h1>graph module</h1><h2>Concepts</h2><h3>Graph Specs</h3><div><h2>graph</h2><h3>build</h3><code data-lang="typc"><span style="color: #d73948">none</span></code><p><h5>value</h5><code>int</code></p></div></body></html>"##,
        )
        .unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/linnet/latest/".to_owned(),
            components: Vec::new(),
        };

        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();

        assert!(rendered.contains("<h3 id=\"graph.build\">build</h3>"));
        assert!(rendered.contains("<h3 id=\"graph-specs\">Graph Specs</h3>"));
        assert!(!rendered.contains("id=\"graph.graph-specs\""));
        assert!(rendered.contains("<div class=\"typst-api-module\"><h2 id=\"graph\">"));
        assert!(rendered.contains("<span class=\"syntax-keyword\">none</span>"));
        assert!(!rendered.contains("style=\"color: #d73948\""));
        assert!(!rendered.contains("<p><h5"));
    }

    #[test]
    fn product_preview_developer_links_use_revision_pinned_sources() {
        let builder = SiteBuilder::discover().unwrap();
        for product in &builder.registry.product {
            let related = builder
                .registry
                .product
                .iter()
                .find(|candidate| candidate.id != product.id)
                .unwrap();
            let developer_note = builder
                .developers
                .section
                .iter()
                .flat_map(|section| &section.note)
                .find(|note| {
                    note.products
                        .iter()
                        .any(|candidate| candidate == &product.id)
                })
                .unwrap();
            let page = SitePage::new("tutorial/", "Tutorial", "Tutorial");
            let metadata = SnapshotMetadata {
                schema: SCHEMA_VERSION,
                product: &product.id,
                title: &product.title,
                channel: BuildChannel::Latest,
                snapshot_tag: None,
                git_commit: "0123456789abcdef".to_owned(),
                git_timestamp: 1,
                route: format!("products/{}/latest/", product.id),
                components: Vec::new(),
            };

            let sidebar = builder.site_sidebar(
                product,
                &metadata,
                &page,
                "../",
                BuildScope::ProductPreview,
                &[],
            );
            assert!(!sidebar.contains("developers/"), "{}", product.id);
            assert!(!sidebar.contains("citations/"), "{}", product.id);
            let options =
                builder.product_options(product, &metadata, "../", BuildScope::ProductPreview);
            assert_eq!(options.matches("<option ").count(), 1, "{}", product.id);
            assert!(options.contains(&format!(">{}</option>", product.title)));

            let body = format!(
                "<a href=\"../../../{}/latest/#overview\">Related</a><a href=\"../guides/\">Local</a><a href=\"../../../../developers/architecture/{}/\">Developer</a>",
                related.id, developer_note.id,
            );
            let rendered = builder
                .rewrite_product_preview_links(&body, &metadata, &page)
                .unwrap();
            assert!(
                rendered.contains(&format!(
                    "href=\"{PUBLISHED_DOCS_ROOT}/products/{}/latest/#overview\"",
                    related.id
                )),
                "{}",
                product.id
            );
            assert!(rendered.contains("href=\"../guides/\""), "{}", product.id);
            assert!(
                rendered.contains(&format!(
                    "href=\"https://github.com/alphal00p/gammaloop/blob/0123456789abcdef/{}\"",
                    developer_note.source.to_string_lossy().replace('\\', "/"),
                )),
                "{}",
                product.id,
            );

            let snapshot_link = format!(
                "<a href=\"https://github.com/alphal00p/gammaloop/blob/0123456789abcdef/{}\">Developer at this revision</a>",
                developer_note.source.to_string_lossy().replace('\\', "/"),
            );
            assert_eq!(
                builder
                    .rewrite_product_preview_links(&snapshot_link, &metadata, &page)
                    .unwrap(),
                snapshot_link,
            );
        }
    }

    #[test]
    fn every_product_preview_entrypoint_validates_from_an_empty_output() {
        let builder = SiteBuilder::discover().unwrap();
        for product in &builder.registry.product {
            let output = tempfile::tempdir().unwrap();
            let product_root = output
                .path()
                .join("products")
                .join(&product.id)
                .join("latest");
            fs::create_dir_all(&product_root).unwrap();
            fs::write(
                product_root.join("index.html"),
                "<!doctype html><html><body><h1 id=\"overview\">Overview</h1></body></html>",
            )
            .unwrap();
            fs::write(
                product_root.join("search-index.json"),
                serde_json::to_vec(&vec![SearchEntry {
                    title: product.title.clone(),
                    summary: product.tagline.clone(),
                    href: "index.html#overview".to_owned(),
                    kind: "product".to_owned(),
                    text: String::new(),
                }])
                .unwrap(),
            )
            .unwrap();

            builder
                .write_product_preview(output.path(), product, BuildChannel::Latest, None)
                .unwrap();
            builder
                .validate_generated_links(output.path(), false, None)
                .unwrap();

            let entrypoint = fs::read_to_string(output.path().join("index.html")).unwrap();
            assert!(
                entrypoint.contains(&format!("products/{}/latest/", product.id)),
                "{}",
                product.id
            );
            assert!(
                !entrypoint.contains("portal-project-card"),
                "{}",
                product.id
            );
            assert!(!output.path().join("developers").exists(), "{}", product.id);
            assert!(output.path().join(".nojekyll").is_file());
        }
    }

    #[test]
    fn product_preview_validation_rejects_a_broken_search_fragment() {
        let builder = SiteBuilder::discover().unwrap();
        let product = &builder.registry.product[0];
        let output = tempfile::tempdir().unwrap();
        let product_root = output
            .path()
            .join("products")
            .join(&product.id)
            .join("latest");
        fs::create_dir_all(&product_root).unwrap();
        fs::write(
            product_root.join("index.html"),
            "<!doctype html><html><body><h1 id=\"overview\">Overview</h1></body></html>",
        )
        .unwrap();
        fs::write(
            product_root.join("search-index.json"),
            serde_json::to_vec(&vec![SearchEntry {
                title: product.title.clone(),
                summary: product.tagline.clone(),
                href: "index.html#missing".to_owned(),
                kind: "product".to_owned(),
                text: String::new(),
            }])
            .unwrap(),
        )
        .unwrap();
        builder
            .write_product_preview(output.path(), product, BuildChannel::Latest, None)
            .unwrap();

        let error = builder
            .validate_generated_links(output.path(), false, None)
            .unwrap_err();
        assert!(format!("{error:#}").contains("missing fragment"));
    }

    #[test]
    fn python_callable_signatures_use_call_syntax_without_bound_receivers() {
        assert_eq!(
            python_human_callable_signature(
                "def run(self, values: tuple[int, int] = (1, 2)) -> str:"
            ),
            "run(values: tuple[int, int] = (1, 2)) -> str"
        );
        assert_eq!(
            python_human_callable_signature("async def load(cls, path: str) -> Engine:"),
            "async load(path: str) -> Engine"
        );
        assert_eq!(
            python_human_callable_signature("def version() -> str:"),
            "version() -> str"
        );
    }

    #[test]
    fn python_constants_keep_their_annotated_signature_and_label() {
        let mut item = DocItem::new(
            "AUTO",
            "AUTO",
            "AUTO",
            alphal00p_docs_schema::DocItemKind::PythonConstant,
        );
        item.signature = Some("AUTO: Auto".to_owned());

        assert_eq!(api_item_kind_label(item.kind), "Constant");
        assert_eq!(
            python_item_display_signature(&item).as_deref(),
            Some("AUTO: Auto")
        );
        let class = DocItem::new(
            "Auto",
            "Auto",
            "Auto",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        assert_eq!(api_item_anchor(&[], &item), "auto-constant");
        assert_eq!(api_item_anchor(&[], &class), "auto");
        assert_eq!(
            python_item_disambiguated_segment(&item, &item.name),
            "AUTO-constant"
        );
        let function = DocItem::new(
            "edge",
            "edge",
            "edge",
            alphal00p_docs_schema::DocItemKind::PythonFunction,
        );
        let edge = DocItem::new(
            "Edge",
            "Edge",
            "Edge",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        assert_eq!(api_item_anchor(&[], &function), "edge-function");
        assert_eq!(api_item_anchor(&[], &edge), "edge");
        assert_eq!(
            python_item_disambiguated_segment(&function, &function.name),
            "edge-function"
        );
    }

    #[test]
    fn python_overload_doc_sections_follow_their_parent_heading() {
        use alphal00p_docs_schema::DocText;

        let mut overload = DocMember::new("choose", DocMemberKind::Overload);
        overload.signature = Some("def choose(value: int) -> int:".to_owned());
        overload.docs = Some(DocText::new(
            DocFormat::PythonDocstring,
            "Choose one value.\n\nParameters\n----------\nvalue : int\n    Input value.\n\nReturns\n-------\nint\n    Selected value.\n\nNotes\n-----\nKeep `value` unchanged.\n\nExamples\n--------\n```python\n# This stays source.\nvalue = 1 < 2\n```",
        ));
        let mut parameter = DocMember::new("value", DocMemberKind::Parameter);
        parameter.signature = Some("int".to_owned());
        parameter.docs = Some(DocText::new(DocFormat::PythonDocstring, "Input value."));
        overload.members.push(parameter);
        let headings = Regex::new(r"<h([1-6])>").unwrap();

        // Free functions and nested methods have different overload parents.
        for (parent_level, expected_levels, section_level) in
            [(2, [3, 4, 5, 5, 5, 5], 5), (3, [4, 5, 6, 6, 6, 6], 6)]
        {
            let mut rendered = String::new();
            render_api_overloads(
                std::slice::from_ref(&overload),
                "choose",
                parent_level,
                &BTreeMap::new(),
                &mut rendered,
            );
            let actual_levels = headings
                .captures_iter(&rendered)
                .map(|capture| capture[1].parse::<usize>().unwrap())
                .collect::<Vec<_>>();
            assert_eq!(actual_levels, expected_levels);
            for title in ["Returns", "Notes", "Examples", "Parameters"] {
                assert!(
                    rendered.contains(&format!("<h{section_level}>{title}</h{section_level}>"))
                );
            }
            assert_eq!(rendered.matches(">Parameters</h").count(), 1);
            assert!(rendered.contains("choose(value: int)"));
            assert!(rendered.contains("<p>Choose one value.</p>"));
            assert!(rendered.contains("Selected value."));
            assert!(rendered.contains("Input value."));
            assert!(rendered.contains("Keep <code>value</code> unchanged."));
            assert!(rendered.contains(
                "<pre><code data-lang=\"python\"># This stays source.\nvalue = 1 &lt; 2</code></pre>"
            ));
        }
    }

    #[test]
    fn python_examples_render_before_parameters() {
        use alphal00p_docs_schema::{
            DocComponent, DocExample, DocParam, DocProduct, DocText, SCHEMA_VERSION,
        };

        // Docstring sections with Parameters before Examples still render Examples first.
        let docstring = DocText::new(
            DocFormat::PythonDocstring,
            "Build a value.\n\nParameters\n----------\nvalue : int\n    Input value.\n\nExamples\n--------\n>>> build(1)\n1",
        );
        let rendered = render_doc_text(&docstring, 2);
        let examples_pos = rendered
            .find("<h2>Examples</h2>")
            .expect("Examples heading");
        let params_pos = rendered
            .find("<h2>Parameters</h2>")
            .expect("Parameters heading");
        assert!(
            examples_pos < params_pos,
            "Examples must appear before Parameters:\n{rendered}"
        );

        // Top-level Python items with structured examples and params also render Examples first.
        let mut root = DocScope::new("module", "Module exports");
        let mut item = DocItem::new(
            "build",
            "build",
            "build",
            alphal00p_docs_schema::DocItemKind::PythonFunction,
        );
        let mut param = DocParam::new("value");
        param.ty = Some("int".to_owned());
        item.params.push(param);
        item.examples
            .push(DocExample::new("Examples", "python", "build(1)"));
        root.define_item(item).unwrap();
        let catalog = DocCatalog {
            schema_version: SCHEMA_VERSION,
            product: DocProduct::new("example", "Example"),
            component: DocComponent::new(
                "example-python",
                "example",
                "Example Python",
                "1.0.0",
                ApiLanguage::Python,
            ),
            root,
        };
        let routes = python_item_routes(&catalog);
        let supported = catalog_surface_items(&catalog.root, true);
        let (path, item) = supported
            .iter()
            .find(|(_, item)| item.name == "build")
            .map(|(path, item)| (path.as_slice(), *item))
            .expect("build item");
        let page = render_python_item_page(
            &catalog,
            "example",
            (path, item),
            "demo.pyi",
            "deadbeef",
            &routes,
            (None, None),
        );
        let page_examples_pos = page.find("<h2>Examples</h2>").expect("Examples heading");
        let page_params_pos = page
            .find("<h2>Parameters</h2>")
            .expect("Parameters heading");
        assert!(
            page_examples_pos < page_params_pos,
            "Examples must appear before Parameters on item pages:\n{page}"
        );

        // Typst export also places Examples before Parameters in Python docstrings.
        let typst_reordered = reorder_python_docstring_sections(&docstring.body);
        assert!(
            typst_reordered.find("Examples\n").expect("Examples")
                < typst_reordered.find("Parameters\n").expect("Parameters"),
            "Typst export must place Examples before Parameters:\n{typst_reordered}"
        );
    }

    #[test]
    fn dense_python_symbol_pages_filter_members_below_the_outline() {
        use alphal00p_docs_schema::{
            DocComponent, DocMemberKind, DocProduct, DocText, SCHEMA_VERSION,
        };

        let mut root = DocScope::new("module", "Module exports");
        let mut item = DocItem::new(
            "Diagram",
            "Diagram",
            "Diagram",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        item.summary = Some("A dense class.".to_owned());
        for index in 0..PYTHON_MEMBER_FILTER_THRESHOLD {
            let mut method = DocMember::new(format!("step_{index}"), DocMemberKind::Method);
            method.signature = Some(format!("def step_{index}(self) -> None:"));
            method.docs = Some(DocText::new(
                DocFormat::PythonDocstring,
                format!("Advances stage {index}."),
            ));
            item.members.push(method);
        }
        let mut getter = DocMember::new("label", DocMemberKind::Getter);
        getter.signature = Some("def label(self) -> str:".to_owned());
        getter.docs = Some(DocText::new(DocFormat::PythonDocstring, "Display label."));
        item.members.push(getter);
        let mut setter = DocMember::new("label", DocMemberKind::Setter);
        setter.signature = Some("def label(self, value: str) -> None:".to_owned());
        item.members.push(setter);
        root.define_item(item).unwrap();
        let catalog = DocCatalog {
            schema_version: SCHEMA_VERSION,
            product: DocProduct::new("example", "Example"),
            component: DocComponent::new(
                "example-python",
                "example",
                "Example Python",
                "1.0.0",
                ApiLanguage::Python,
            ),
            root,
        };
        let routes = python_item_routes(&catalog);
        let supported = catalog_surface_items(&catalog.root, true);
        let (path, item) = supported
            .iter()
            .find(|(_, item)| item.name == "Diagram")
            .map(|(path, item)| (path.as_slice(), *item))
            .unwrap();
        let page = render_python_item_page(
            &catalog,
            "public.example",
            (path, item),
            "example-python.pyi",
            "0123456789abcdef",
            &routes,
            (None, None),
        );

        let member_count = PYTHON_MEMBER_FILTER_THRESHOLD + 1;
        assert_eq!(
            python_member_count(&item.members, &api_item_anchor(path, item)),
            member_count
        );
        assert_in_order(
            &page,
            &[
                "<div data-reference-filter-root><div class=\"reference-tools\">",
                "<label for=\"member-filter\">Filter members</label>",
                "data-reference-filter-noun=\"members\"",
                &format!(">{member_count} members</output></div>"),
                "<section class=\"reference-jump-group\" data-reference-jump-group>",
                "<div data-reference-filter-scope><section data-reference-group><h2>Member details</h2><div class=\"api-member-list\">",
            ],
        );
        let ids = |pattern: &str| {
            Regex::new(pattern)
                .unwrap()
                .captures_iter(&page)
                .map(|capture| capture[1].to_owned())
                .collect::<BTreeSet<_>>()
        };
        let entries = ids(r#"id="([^"]+)" data-reference-entry data-reference-search=""#);
        let targets = ids(r#"data-reference-jump-target="([^"]+)""#);
        assert_eq!(entries.len(), member_count);
        assert_eq!(entries, targets);
        assert_eq!(page.matches("data-reference-entry").count(), member_count);
        // A read/write property filters as its setter alias wrapper.
        assert!(page.contains(
            "<div class=\"api-member-anchor-alias\" id=\"diagram-label-setter\" data-reference-entry data-reference-search=\"label Property · read/write Display label.\">"
        ));
        assert!(page.contains("data-reference-search=\"step_3 Method Advances stage 3.\""));

        // Decorate as `decorate_site_pages_with_generated` does for Python API pages.
        let (body, headings) = inject_heading_ids(&page).unwrap();
        let first = headings.iter().find(|heading| heading.level == 2).unwrap();
        let body = insert_inline_outline(
            body.clone(),
            first,
            "<details class=\"docs-inline-toc\"><summary>On this page</summary></details>",
        );
        let html = format!("<article class=\"docs-article\">{body}</article>");
        assert_eq!(inline_outline_depths(&html), [0]);
        assert_in_order(
            &html,
            &[
                "<details class=\"docs-inline-toc\">",
                "</details><div data-reference-filter-root>",
            ],
        );
    }

    #[test]
    fn python_symbol_pages_and_search_use_canonical_routes() {
        use alphal00p_docs_schema::{
            DocComponent, DocExample, DocMemberKind, DocProduct, DocText, SCHEMA_VERSION,
        };

        let mut root = DocScope::new("module", "Module exports");
        let mut internal = DocItem::new(
            "InternalEngine",
            "InternalEngine",
            "InternalEngine",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        internal.supported = false;
        internal.summary = Some("Internal binding machinery.".to_owned());
        internal
            .members
            .push(DocMember::new("debug", DocMemberKind::Method));
        root.define_item(internal).unwrap();
        let mut item = DocItem::new(
            "Engine",
            "Engine",
            "Engine",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        item.summary = Some("Runs the documented workflow.".to_owned());
        item.docs = Some(DocText::new(
            DocFormat::PythonDocstring,
            "Runs the documented workflow.\n\nConstruct one engine and reuse it.",
        ));
        item.signature = Some("class Engine:".to_owned());
        item.required_features = vec!["binding".to_owned(), "accelerated".to_owned()];
        let mut constructor = DocMember::new("__new__", DocMemberKind::AssociatedFunction);
        constructor.signature = Some("def __new__(cls, state: str = None) -> Engine:".to_owned());
        constructor.docs = Some(DocText::new(
            DocFormat::PythonDocstring,
            "Create an engine.\n\nParameters\n----------\nstate : str, optional\n    Initial state.",
        ));
        let mut state = DocMember::new("state", DocMemberKind::Parameter);
        state.signature = Some("str".to_owned());
        state.default = Some("None".to_owned());
        state.docs = Some(DocText::new(DocFormat::PythonDocstring, "Initial state."));
        constructor.members.push(state);
        item.members.push(constructor);
        let mut method = DocMember::new("run", DocMemberKind::Method);
        let mut integer_overload = DocMember::new("run", DocMemberKind::Overload);
        integer_overload.signature = Some("def run(self, value: int) -> LateSupported:".to_owned());
        integer_overload.docs = Some(DocText::new(
            DocFormat::PythonDocstring,
            "Run one value.\n\nParameters\n----------\nvalue : int\n    Input value.\n\nReturns\n-------\nLateSupported\n    Processed value.\n\nRaises\n------\nValueError\n    If the value is invalid.\n\nExamples\n--------\n>>> engine.run(1)\n1\n\nNotes\n-----\nThe engine retains its state.",
        ));
        let mut value = DocMember::new("value", DocMemberKind::Parameter);
        value.signature = Some("int".to_owned());
        value.docs = Some(DocText::new(DocFormat::PythonDocstring, "Input value."));
        integer_overload.members.push(value);
        method.members.push(integer_overload);
        let mut overload = DocMember::new("run", DocMemberKind::Overload);
        overload.signature = Some("def run(self, value: str) -> str:".to_owned());
        method.members.push(overload);
        item.members.push(method);
        let mut property_getter = DocMember::new("global_data", DocMemberKind::Getter);
        property_getter.signature = Some("def global_data(self) -> str:".to_owned());
        property_getter.docs = Some(DocText::new(
            DocFormat::PythonDocstring,
            "Current global data.",
        ));
        item.members.push(property_getter);
        let mut property_setter = DocMember::new("global_data", DocMemberKind::Setter);
        property_setter.signature = Some("def global_data(self, value: str) -> None:".to_owned());
        let mut property_value = DocMember::new("value", DocMemberKind::Parameter);
        property_value.signature = Some("str".to_owned());
        property_setter.members.push(property_value);
        item.members.push(property_setter);
        let mut read_only = DocMember::new("status", DocMemberKind::Getter);
        read_only.signature = Some("def status(self) -> str:".to_owned());
        item.members.push(read_only);
        let mut from_value = DocMember::new("from_value", DocMemberKind::AssociatedFunction);
        from_value.signature = Some("def from_value(cls, value: int) -> Engine:".to_owned());
        item.members.push(from_value);
        let mut version = DocMember::new("version", DocMemberKind::AssociatedFunction);
        version.signature = Some("def version() -> str:".to_owned());
        item.members.push(version);
        root.define_item(item).unwrap();
        let mut curated = DocScope::new("curated", "Curated helpers");
        let mut later_supported = DocItem::new(
            "LateSupported",
            "LateSupported",
            "LateSupported",
            alphal00p_docs_schema::DocItemKind::PythonClass,
        );
        later_supported.summary = Some("A supported export in a later scope.".to_owned());
        later_supported.examples.push(DocExample::new(
            "Example usage",
            "python",
            "LateSupported()",
        ));
        curated.define_item(later_supported).unwrap();
        root.define_scope(curated).unwrap();
        let mut component = DocComponent::new(
            "example-python",
            "example",
            "Example Python",
            "1.0.0",
            ApiLanguage::Python,
        );
        component.features.push("binding".to_owned());
        let catalog = DocCatalog {
            schema_version: SCHEMA_VERSION,
            product: DocProduct::new("example", "Example"),
            component,
            root,
        };

        let module = "public.example";
        let routes = python_item_routes(&catalog);
        let module_page = render_python_catalog_for_module(
            &catalog,
            module,
            "example-python.pyi",
            "0123456789abcdef",
        );
        let supported = catalog_surface_items(&catalog.root, true);
        let (engine_path, engine) = supported
            .iter()
            .find(|(_, item)| item.name == "Engine")
            .map(|(path, item)| (path.as_slice(), *item))
            .unwrap();
        let engine_anchor = api_item_anchor(engine_path, engine);
        let engine_route = &routes[&engine_anchor];
        let engine_page = render_python_item_page(
            &catalog,
            module,
            (engine_path, engine),
            "example-python.pyi",
            "0123456789abcdef",
            &routes,
            (None, None),
        );
        let (late_path, late) = supported
            .iter()
            .find(|(_, item)| item.name == "LateSupported")
            .map(|(path, item)| (path.as_slice(), *item))
            .unwrap();
        let late_anchor = api_item_anchor(late_path, late);
        let late_route = &routes[&late_anchor];
        let late_page = render_python_item_page(
            &catalog,
            module,
            (late_path, late),
            "example-python.pyi",
            "0123456789abcdef",
            &routes,
            (None, None),
        );

        assert_eq!(engine_route, "reference/python/example-python/Engine/");
        assert_eq!(
            late_route,
            "reference/python/example-python/curated/LateSupported/"
        );
        assert!(module_page.contains("data-reference-filter"));
        assert!(module_page.contains("data-reference-entry data-reference-search"));
        // The symbol filter leads the page; inventory bookkeeping stays internal.
        assert_in_order(
            &module_page,
            &[
                "<p><code>public.example</code> · version 1.0.0</p>",
                "<section id=\"python-inventory-title\"",
                ">Filter symbols</label>",
                "data-reference-filter-noun=\"symbols\"",
                "class=\"api-symbol-card\"",
                "aria-label=\"Python module resources\"",
                "href=\"reference/python/example-python.pyi\" download",
            ],
        );
        for boilerplate in [
            "API inventory",
            "supported exports",
            "implementation-detail exports",
            "signature-first",
            "reference-coverage",
        ] {
            assert!(!module_page.contains(boilerplate), "{boilerplate}");
        }
        assert!(!module_page.contains("<progress"));
        assert!(!module_page.contains("full descriptions"));
        assert_eq!(module_page.matches("class=\"api-symbol-card\"").count(), 2);
        assert_eq!(module_page.matches("class=\"api-symbol-meta\"").count(), 1);
        assert!(module_page.contains(">5 members</span>"));
        assert!(!module_page.contains("0 members"));
        assert!(module_page.contains(&format!("href=\"{engine_route}\"")));
        assert!(module_page.contains(&format!("href=\"{late_route}\"")));
        assert!(!module_page.contains("InternalEngine"));
        assert!(!module_page.contains("<details"));
        assert!(module_page.contains("href=\"quickstart/python/\""));
        assert!(module_page.contains("href=\"reference/interfaces/\""));
        assert!(module_page.contains("href=\"reference/python/example-python.pyi\""));
        assert!(module_page.contains(
            "<strong>Source-build provenance:</strong> this catalog was generated with <code>binding</code>."
        ));
        assert!(module_page.contains(&format!(
            "<a class=\"legacy-reference-anchor\" id=\"{engine_anchor}\" href=\"{engine_route}\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\"></a>"
        )));
        assert!(module_page.contains(&format!(
            "id=\"engine-run-method\" href=\"{engine_route}#engine-run-method\" data-reference-redirect tabindex=\"-1\" aria-hidden=\"true\""
        )));

        let member = engine_page
            .split("id=\"engine-run-method\"")
            .nth(1)
            .unwrap();
        let heading = member.split("</header>").next().unwrap();
        assert!(heading.contains("reference-permalink"));
        assert!(
            !member
                .split("api-member-body")
                .nth(1)
                .unwrap()
                .starts_with("\"><a class=\"reference-permalink")
        );
        assert!(engine_page.contains("Engine(state: str = None)"));
        assert!(!engine_page.contains("class Engine:"));
        assert!(engine_page.contains(
            "<strong>Additional source-build feature:</strong> This binding is generated when <code>accelerated</code> is enabled."
        ));
        assert!(!engine_page.contains("<code>binding</code> is enabled"));
        assert!(!engine_page.contains("data-reference-entry"));
        assert!(engine_page.contains(
            "<p class=\"reference-context\"><a href=\"reference/python/example-python/\"><code>public.example</code></a>"
        ));
        assert!(!engine_page.contains("All module symbols"));
        assert!(!engine_page.contains("data-reference-search"));
        assert!(engine_page.contains("Construct one engine and reuse it."));
        assert!(engine_page.contains("href=\"quickstart/\">Getting started</a>"));
        assert_eq!(
            engine_page.matches("Runs the documented workflow.").count(),
            1
        );
        assert!(
            engine_page
                .contains("<section class=\"api-member api-member-flat\" id=\"engine-run-method\"")
        );
        assert!(!engine_page.contains("<details"));
        assert!(engine_page.contains(">Method</span>"));
        assert!(engine_page.contains(">Class method</span>"));
        assert!(engine_page.contains(">Static method</span>"));
        assert!(!engine_page.contains(">Class or static method</span>"));
        assert!(engine_page.contains(">Property · read/write</span>"));
        assert!(engine_page.contains(">Property · read-only</span>"));
        assert!(engine_page.contains("run(value: int)"));
        assert!(engine_page.contains("from_value(value: int)"));
        assert!(engine_page.contains("version() -&gt; str"));
        assert!(!engine_page.contains("def run(self"));
        assert!(!engine_page.contains("from_value(cls"));
        assert!(engine_page.contains("global_data: str"));
        assert!(engine_page.contains("status: str"));
        assert!(!engine_page.contains("def global_data"));
        assert!(!engine_page.contains("def status"));
        assert!(engine_page.contains(&format!(
            "<p class=\"api-doc-type\"><code><a href=\"{late_route}\">LateSupported</a></code></p>"
        )));
        assert!(!engine_page.contains(&format!("href=\"{engine_route}\">Engine</a>")));
        assert!(engine_page.contains("class=\"api-parameter-table\""));
        assert!(engine_page.contains("<th scope=\"col\">Type</th>"));
        assert!(engine_page.contains("scope=\"row\" role=\"rowheader\""));
        assert!(engine_page.contains("aria-hidden=\"true\">Name</span><code>value</code></th>"));
        assert!(engine_page.contains("aria-hidden=\"true\">Type</span><code>int</code></td>"));
        assert!(engine_page.contains("class=\"api-doc-section api-doc-returns\""));
        assert!(engine_page.contains("class=\"api-doc-section api-doc-raises\""));
        assert!(engine_page.contains("class=\"api-doc-section api-doc-examples\""));
        assert!(engine_page.contains("class=\"api-doc-section api-doc-notes\""));
        assert_eq!(
            engine_page
                .matches("id=\"engine-run-method-overload\"")
                .count(),
            1
        );
        assert_eq!(
            engine_page
                .matches("id=\"engine-run-method-overload-2\"")
                .count(),
            1
        );
        assert_eq!(engine_page.matches("<h4>Overloads</h4>").count(), 1);
        assert_eq!(engine_page.matches("<h5>Overload ").count(), 2);
        assert_eq!(
            engine_page
                .matches("<h3><code>global_data</code></h3>")
                .count(),
            1
        );
        assert_eq!(
            engine_page
                .matches("id=\"engine-global-data-setter\"")
                .count(),
            1
        );
        assert!(
            engine_page.contains(
                "<div class=\"api-member-anchor-alias\" id=\"engine-global-data-setter\">"
            )
        );
        assert!(engine_page.contains("api-property-setter-signature"));
        assert!(engine_page.contains("<h2>Constructor</h2>"));
        assert!(
            engine_page.find("<h2>Constructor</h2>").unwrap()
                < engine_page.find("Member overview</h2>").unwrap()
        );
        assert!(engine_page.contains("id=\"engine-new-associatedfunction\""));
        assert!(!engine_page.contains("<code>__new__</code>"));
        assert_eq!(engine_page.matches("Initial state.").count(), 1);
        assert!(late_page.contains("<h2>Example usage</h2>"));
        assert!(late_page.contains("LateSupported()"));

        let mut entries = Vec::new();
        append_catalog_search_with_component_name(&catalog, &catalog.root, module, &mut entries);
        assert!(entries.iter().any(|entry| {
            entry.title == "public.example.Engine" && entry.href == *engine_route
        }));
        assert!(entries.iter().any(|entry| {
            entry.title == "public.example.LateSupported" && entry.href == *late_route
        }));
        assert!(
            entries
                .iter()
                .any(|entry| { entry.href == format!("{engine_route}#engine-run-method") })
        );
        assert!(entries.iter().any(|entry| {
            entry.href == format!("{engine_route}#engine-new-associatedfunction")
        }));
        assert!(
            entries.iter().any(|entry| {
                entry.href == format!("{engine_route}#engine-run-method-overload")
            })
        );
        assert!(
            entries.iter().any(|entry| {
                entry.href == format!("{engine_route}#engine-run-method-overload-2")
            })
        );
        assert_eq!(
            entries
                .iter()
                .filter(|entry| entry.title.ends_with("Engine.run"))
                .count(),
            1
        );
        assert_eq!(
            entries
                .iter()
                .filter(|entry| entry.title.contains("Engine.run · overload"))
                .count(),
            2
        );
        assert!(
            entries
                .iter()
                .any(|entry| { entry.href == format!("{engine_route}#engine-global-data-getter") })
        );
        assert!(
            !entries
                .iter()
                .any(|entry| { entry.href == format!("{engine_route}#engine-global-data-setter") })
        );
        assert_eq!(
            entries
                .iter()
                .filter(|entry| entry.title.ends_with("Engine.global_data"))
                .count(),
            1
        );
        assert!(entries.iter().all(|entry| {
            !entry.title.contains("InternalEngine") && !entry.href.contains("internalengine")
        }));
    }

    #[test]
    fn stale_staging_is_cleared_without_touching_published_files() {
        let temporary = tempfile::tempdir().unwrap();
        let output = temporary.path().join("site");
        let staging = output.join(".staging");
        fs::create_dir_all(staging.join("nested")).unwrap();
        fs::write(staging.join("nested/incomplete.html"), "partial").unwrap();
        fs::write(output.join("published.html"), "last good generation").unwrap();

        clear_stale_staging(&output).unwrap();

        assert!(!staging.exists());
        assert_eq!(
            fs::read_to_string(output.join("published.html")).unwrap(),
            "last good generation"
        );
    }

    #[cfg(unix)]
    #[test]
    fn stale_staging_symlink_is_unlinked_without_removing_its_target() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let output = temporary.path().join("site");
        let external = temporary.path().join("external");
        fs::create_dir_all(&output).unwrap();
        fs::create_dir_all(&external).unwrap();
        fs::write(external.join("keep.txt"), "keep").unwrap();
        symlink(&external, output.join(".staging")).unwrap();

        clear_stale_staging(&output).unwrap();

        assert!(external.join("keep.txt").is_file());
        assert!(fs::symlink_metadata(output.join(".staging")).is_err());
    }

    #[test]
    fn copying_generated_trees_requires_a_directory_source() {
        let temporary = tempfile::tempdir().unwrap();
        let source = temporary.path().join("source.html");
        let destination = temporary.path().join("destination");
        fs::write(&source, "not a generated tree").unwrap();

        let error = copy_tree(&source, &destination).unwrap_err();

        assert!(format!("{error:#}").contains("documentation source is not a directory"));
        assert!(!destination.exists());
    }

    #[test]
    fn replacing_generated_trees_rejects_overlapping_paths() {
        let temporary = tempfile::tempdir().unwrap();
        let destination = temporary.path().join("site");
        let source = destination.join("candidate");
        fs::create_dir_all(&source).unwrap();
        fs::write(destination.join("keep.html"), "keep").unwrap();

        let error = replace_generated_tree(&source, &destination).unwrap_err();

        assert!(format!("{error:#}").contains("overlapping documentation trees"));
        assert_eq!(
            fs::read_to_string(destination.join("keep.html")).unwrap(),
            "keep"
        );
        assert!(source.is_dir());
    }

    #[cfg(unix)]
    #[test]
    fn safe_outputs_reject_a_symlink_alias_to_the_workspace_root() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let root = temporary.path().join("workspace");
        let alias = temporary.path().join("alias");
        fs::create_dir(&root).unwrap();
        symlink(&root, &alias).unwrap();

        let error = ensure_safe_output(&root, &alias).unwrap_err();

        assert!(format!("{error:#}").contains("cannot contain the workspace root"));
        assert!(root.is_dir());
    }

    #[cfg(unix)]
    #[test]
    fn replacing_generated_trees_resolves_symlinked_ancestors() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let work = temporary.path().join("work");
        let source = work.join("site");
        let alias = temporary.path().join("alias");
        fs::create_dir_all(&source).unwrap();
        fs::write(source.join("keep.html"), "keep").unwrap();
        symlink(&work, &alias).unwrap();

        let error = replace_generated_tree(&source, &alias.join("site")).unwrap_err();

        assert!(format!("{error:#}").contains("overlapping documentation trees"));
        assert_eq!(
            fs::read_to_string(source.join("keep.html")).unwrap(),
            "keep"
        );
    }

    #[cfg(unix)]
    #[test]
    fn copying_generated_trees_rejects_destination_symlinks() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let source = temporary.path().join("source");
        let destination = temporary.path().join("destination");
        let external = temporary.path().join("external");
        fs::create_dir_all(source.join("developers")).unwrap();
        fs::create_dir_all(&destination).unwrap();
        fs::create_dir_all(&external).unwrap();
        fs::write(source.join("developers/index.html"), "generated").unwrap();
        fs::write(external.join("keep.html"), "keep").unwrap();
        symlink(&external, destination.join("developers")).unwrap();

        let error = copy_tree(&source, &destination).unwrap_err();

        assert!(format!("{error:#}").contains("unsupported documentation artifact"));
        assert_eq!(
            fs::read_to_string(external.join("keep.html")).unwrap(),
            "keep"
        );
        assert!(!external.join("index.html").exists());
    }

    #[cfg(unix)]
    #[test]
    fn immutable_directory_comparison_rejects_symlinks() {
        use std::os::unix::fs::symlink;

        let temporary = tempfile::tempdir().unwrap();
        let generated = temporary.path().join("generated");
        let existing = temporary.path().join("existing");
        fs::create_dir_all(&generated).unwrap();
        fs::create_dir_all(&existing).unwrap();
        fs::write(generated.join("index.html"), "same").unwrap();
        fs::write(existing.join("index.html"), "same").unwrap();
        symlink(generated.join("index.html"), existing.join("extra.html")).unwrap();

        let error = directories_equal(&generated, &existing).unwrap_err();

        assert!(format!("{error:#}").contains("unsupported documentation artifact"));
    }

    #[test]
    fn checked_in_registry_is_valid() {
        SiteBuilder::discover().unwrap().check().unwrap();
    }

    #[test]
    fn every_product_requires_a_task_chooser_and_each_supported_interface() {
        let mut builder = SiteBuilder::discover().unwrap();
        let quickstart = builder.registry.product[0]
            .pages
            .iter_mut()
            .find(|page| page.id == "quickstart")
            .unwrap();
        quickstart.id = "getting-started".to_owned();
        // Keep portal links valid so this fixture reaches the quickstart invariant.
        for destination in builder
            .portal
            .topic
            .iter_mut()
            .flat_map(|topic| [&mut topic.guide, &mut topic.examples])
            .chain(
                builder
                    .portal
                    .example
                    .iter_mut()
                    .map(|example| &mut example.target),
            )
        {
            if destination.product == "gammaloop" && destination.page == "quickstart" {
                destination.page = "getting-started".to_owned();
            }
        }

        let error = builder.check().unwrap_err();
        assert!(format!("{error:#}").contains("has no quickstart page"));

        let mut builder = SiteBuilder::discover().unwrap();
        let quickstart = builder.registry.product[0]
            .pages
            .iter_mut()
            .find(|page| page.id == "quickstart")
            .unwrap();
        quickstart.route = "start/".to_owned();

        let error = builder.check().unwrap_err();
        assert!(
            format!("{error:#}").contains("quickstart chooser must use an outcome-specific title")
        );

        let mut builder = SiteBuilder::discover().unwrap();
        builder.registry.product[0]
            .pages
            .iter_mut()
            .find(|page| page.id == "quickstart-cli")
            .unwrap()
            .id = "getting-started-cli".to_owned();

        let error = builder.check().unwrap_err();
        assert!(format!("{error:#}").contains("gammaloop has no CLI quickstart"));
    }

    #[test]
    fn developer_header_shares_site_destinations_and_one_named_brand() {
        for docs_root in ["", "../../"] {
            let html = developer_document(
                ("Developer notes", "Architecture"),
                docs_root,
                "../../../",
                "",
                "",
                "<h1>Architecture</h1>",
                "",
            );
            assert!(html.contains(&format!(
                "href=\"{docs_root}assets/local-unitarity-light.svg\""
            )));
            assert!(html.contains("href=\"../../../libraries/\" aria-current=\"location\""));
            assert_eq!(html.matches("aria-label=\"αLoop home\"").count(), 1);
            assert!(html.contains("class=\"portal-nav\""));
            for route in ["about", "people", "talks", "publications"] {
                assert!(html.contains(&format!("href=\"../../../{route}/\"")));
            }
            assert!(!html.contains("data-product-select"));
            assert!(html.contains("aria-label=\"αLoop home\""));
            assert!(html.contains("data-search-open"));
            assert!(html.contains("data-menu-toggle"));
        }
    }

    #[test]
    fn site_assets_replace_read_only_generated_files() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        builder.write_site_assets(output.path(), true).unwrap();
        let source_fonts = builder.root.join("docs/assets/fonts");
        for entry in WalkDir::new(&source_fonts) {
            let entry = entry.unwrap();
            if entry.file_type().is_file() {
                let relative = entry.path().strip_prefix(&source_fonts).unwrap();
                let copied = output.path().join("assets/fonts").join(relative);
                assert_eq!(fs::read(&copied).unwrap(), fs::read(entry.path()).unwrap());
                let mut permissions = fs::metadata(&copied).unwrap().permissions();
                permissions.set_readonly(true);
                fs::set_permissions(&copied, permissions).unwrap();
            }
        }
        fs::write(output.path().join("assets/fonts/obsolete.woff2"), "stale").unwrap();
        let font = output.path().join("assets/STIXTwoMath-Regular.woff2");
        let mut permissions = fs::metadata(&font).unwrap().permissions();
        permissions.set_readonly(true);
        fs::set_permissions(&font, permissions).unwrap();

        builder.write_site_assets(output.path(), true).unwrap();

        assert!(!output.path().join("assets/fonts/obsolete.woff2").exists());
        for entry in WalkDir::new(&source_fonts) {
            let entry = entry.unwrap();
            if entry.file_type().is_file() {
                let relative = entry.path().strip_prefix(&source_fonts).unwrap();
                assert_eq!(
                    fs::read(output.path().join("assets/fonts").join(relative)).unwrap(),
                    fs::read(entry.path()).unwrap()
                );
            }
        }
        assert_eq!(
            fs::read(font).unwrap(),
            fs::read(
                builder
                    .root
                    .join("crates/linnet-render-py/fonts/STIXTwoMath-Regular.woff2")
            )
            .unwrap()
        );
    }

    /// The page, the loader in `site.js` and the published files have to agree.
    #[test]
    fn linnet_playground_is_published_with_its_kernel() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        builder.write_site_assets(output.path(), false).unwrap();

        let read = |path: &str| fs::read_to_string(builder.root.join(path)).unwrap();
        let page = read("docs/products/linnet/content/playground.typ");
        assert!(page.contains("\"data-linnet-playground\""));
        assert!(!page.contains("live-notebook"));
        let loader = read("docs/assets/site.js");
        assert!(loader.contains("[data-linnet-playground]"));
        for asset in ["linnet-playground.css", "linnet-playground.js"] {
            assert!(loader.contains(asset), "site.js loads {asset}");
            assert!(output.path().join("assets").join(asset).is_file());
        }
        let script = read("docs/assets/linnet-playground.js");
        assert!(script.contains("linnet-playground.wasm.gz"));
        let kernel = fs::read(output.path().join("assets/linnet-playground.wasm.gz")).unwrap();
        assert!(kernel.starts_with(&[0x1f, 0x8b]), "the kernel is gzipped");
    }

    /// The homepage hero reads its inlined layouts and shares the playground kernel.
    #[test]
    fn hero_graphs_are_published_beside_the_kernel() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        builder.write_site_assets(output.path(), false).unwrap();

        let read = |path: &str| fs::read_to_string(builder.root.join(path)).unwrap();
        let graphs = read("docs/assets/hero-graphs.json");
        assert_eq!(
            fs::read_to_string(output.path().join("assets/hero-graphs.json")).unwrap(),
            graphs
        );
        assert!(
            !graphs.contains("</"),
            "the layouts can sit in a script element"
        );
        let components = read("docs/portal/components.typ");
        assert!(components.contains("\"../assets/hero-graphs.json\""));
        let loader = read("docs/assets/site.js");
        assert!(loader.contains("[data-hero-graphs]"));
        assert!(loader.contains("linnet-playground.js"));
        let playground = read("docs/assets/linnet-playground.js");
        assert!(playground.contains("kernel: loadKernel"));
    }

    /// The About workbench reads its inlined Linnest diagram, with the asset beside it.
    #[test]
    fn lu_workbench_graph_is_published_beside_the_workbench() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        builder.write_site_assets(output.path(), false).unwrap();

        let read = |path: &str| fs::read_to_string(builder.root.join(path)).unwrap();
        let graph = read("docs/assets/lu-workbench-graph.json");
        assert_eq!(
            fs::read_to_string(output.path().join("assets/lu-workbench-graph.json")).unwrap(),
            graph
        );
        assert!(
            !graph.contains("</"),
            "the diagram can sit in a script element"
        );
        let components = read("docs/portal/components.typ");
        assert!(components.contains("\"../assets/lu-workbench-graph.json\""));
        let workbench = read("docs/assets/lu-showcase.js");
        assert!(workbench.contains("[data-lu-graph]"));
        assert!(workbench.contains("lu-workbench-graph.json"));
    }

    #[test]
    fn pdf_manual_chapter_order_must_match_the_page_registry() {
        let mut builder = SiteBuilder::discover().unwrap();
        builder.registry.product[0].pages.swap(0, 1);

        let error = builder.check().unwrap_err();
        assert!(format!("{error:#}").contains("PDF manual chapter order differs"));
    }

    #[test]
    fn developer_scope_ranges_ignore_unrelated_edits_and_warn_only_while_watching() {
        let mut builder = SiteBuilder::discover().unwrap();
        let directory = tempfile::tempdir_in(builder.root.join("target")).unwrap();
        let path = directory.path().join("scope.rs");
        let scope = &mut builder.developers.section[0].note[0].scope[0];
        scope.path = path.strip_prefix(&builder.root).unwrap().to_path_buf();
        scope.anchor = "review-start\n".to_owned();
        scope.end_anchor = Some("review-end\n".to_owned());
        scope.digest = "42446349c33c38def204961159a7530e81db9dbc".to_owned();

        let catalogs = tempfile::tempdir().unwrap();
        let exporter = builder.catalog_exporter().unwrap();
        for (outside, catalog_source) in [
            (
                "original",
                ComponentCatalogSource::Generate {
                    root: catalogs.path(),
                    exporter: exporter.as_ref(),
                },
            ),
            (
                "unrelated edit",
                ComponentCatalogSource::Reuse(catalogs.path()),
            ),
        ] {
            fs::write(
                &path,
                format!("{outside}\nreview-start\nowned declaration\nreview-end\n{outside}\n"),
            )
            .unwrap();
            builder.check_with_catalogs(catalog_source).unwrap();
        }
        fs::write(&path, "review-start\nchanged declaration\nreview-end\n").unwrap();
        let cached = ComponentCatalogSource::Reuse(catalogs.path());
        let error = builder.check_with_catalogs(cached).unwrap_err();
        assert!(format!("{error:#}").contains("owner review or an explicit no-impact attestation"));
        let error = builder
            .build(BuildRequest {
                product: "linnet".to_owned(),
                channel: BuildChannel::Latest,
                output: directory.path().join("site"),
                snapshot_tag: None,
                include_rustdoc: false,
                include_typst: false,
                rustdoc_target_root: None,
                rustdoc_cache: RustdocCacheMode::Disabled,
                dependency_output: None,
            })
            .unwrap_err();
        assert!(format!("{error:#}").contains("owner review or an explicit no-impact attestation"));

        builder.watching = true;
        builder.check_with_catalogs(cached).unwrap();
    }

    #[test]
    fn developer_scope_boundaries_remain_required_while_watching() {
        let mut builder = SiteBuilder::discover().unwrap();
        let directory = tempfile::tempdir_in(builder.root.join("target")).unwrap();
        let path = directory.path().join("scope.rs");
        let scope = &mut builder.developers.section[0].note[0].scope[0];
        scope.path = path.strip_prefix(&builder.root).unwrap().to_path_buf();
        scope.anchor = "review-start".to_owned();
        scope.end_anchor = Some("review-end".to_owned());
        builder.watching = true;

        for (source, diagnostic) in [
            ("review-start\n", "end anchor is missing or ambiguous"),
            (
                "review-start\nreview-end\nreview-end",
                "end anchor is missing or ambiguous",
            ),
            (
                "review-end\nreview-start",
                "end anchor must follow its start",
            ),
            ("review-end", "anchor is missing or ambiguous"),
            (
                "review-start\nreview-start\nreview-end",
                "anchor is missing or ambiguous",
            ),
        ] {
            fs::write(&path, source).unwrap();
            let error = builder.check().unwrap_err();
            assert!(format!("{error:#}").contains(diagnostic), "{error:#}");
        }
        fs::write(&path, "review-start\nreview-end").unwrap();
        builder.developers.section[0].note[0].scope[0].end_anchor = Some(String::new());
        let error = builder.check().unwrap_err();
        assert!(format!("{error:#}").contains("end anchor is missing or ambiguous"));
    }

    #[test]
    fn current_developer_notes_require_a_verified_code_scope() {
        let mut builder = SiteBuilder::discover().unwrap();
        let note = builder
            .developers
            .section
            .iter_mut()
            .flat_map(|section| &mut section.note)
            .find(|note| note.lifecycle == "current")
            .expect("checked-in registry has a current developer note");
        note.scope.clear();

        let error = builder.check().unwrap_err();
        assert!(format!("{error:#}").contains("current note must declare a verified code scope"));
    }

    #[test]
    fn portal_emits_routes_and_valid_assets() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        fs::create_dir(output.path().join("citations")).unwrap();
        fs::write(output.path().join("citations/index.html"), "obsolete page").unwrap();
        write_test_portal(&builder, output.path(), BuildChannel::Latest, None);

        for page in [
            "index.html",
            "about/index.html",
            "people/index.html",
            "talks/index.html",
            "publications/index.html",
            "libraries/index.html",
        ] {
            let html = fs::read_to_string(output.path().join(page)).unwrap();
            assert!(html.contains("assets/site.css"));
            assert!(html.contains("assets/site.js"));
            assert!(!html.contains("citations/"));
        }
        assert!(!output.path().join("citations").exists());

        for asset in [
            "about-double-triangle-light.svg",
            "about-double-triangle-dark.svg",
            "about-local-unitarity-equation-light.svg",
            "about-local-unitarity-equation-dark.svg",
            "lu-showcase.css",
            "lu-showcase.js",
            "lu-workbench-graph.json",
            "local-unitarity-light.svg",
            "local-unitarity-dark.svg",
            "gammalooplogo-light.svg",
            "gammalooplogo-dark.svg",
            "gammaloop-construction-light.svg",
            "gammaloop-construction-dark.svg",
            "spensologo.svg",
            "STIXTwoMath-Regular.woff2",
            "STIX-Two-OFL.txt",
            "fonts.css",
            "code.css",
            "documentation-full.css",
            "code-blocks.js",
            "alphalooplogo-light.svg",
            "alphalooplogo-dark.svg",
            "publications.json",
        ] {
            assert!(output.path().join("assets").join(asset).is_file());
        }
        // Keep the same framing across every cut and theme.
        let frame_boxes = DOUBLE_TRIANGLE_CUTS
            .into_iter()
            .flat_map(|cut| ["light", "dark"].map(|theme| (cut, theme)))
            .map(|(cut, theme)| {
                let frame = output.path().join(format!(
                    "assets/about-double-triangle-cut-{cut}-{theme}.svg"
                ));
                let svg = fs::read_to_string(&frame).unwrap();
                svg.split_once("viewBox=\"")
                    .and_then(|(_, rest)| rest.split_once('"'))
                    .map(|(view_box, _)| view_box.to_owned())
                    .unwrap_or_else(|| panic!("missing viewBox in {}", frame.display()))
            })
            .collect::<BTreeSet<_>>();
        assert_eq!(
            frame_boxes.len(),
            1,
            "Cut Explorer frames differ: {frame_boxes:?}"
        );
        let mut svg_assets = portal_graph_assets(&builder.portal.graphs)
            .map(|graph| output.path().join("assets/graphs").join(graph))
            .collect::<Vec<_>>();
        svg_assets.extend(about_assets().map(|asset| output.path().join("assets").join(asset)));
        svg_assets.extend(
            [
                "local-unitarity-light.svg",
                "local-unitarity-dark.svg",
                "gammalooplogo-light.svg",
                "gammalooplogo-dark.svg",
                "gammaloop-construction-light.svg",
                "gammaloop-construction-dark.svg",
                "spensologo.svg",
            ]
            .map(|asset| output.path().join("assets").join(asset)),
        );
        for asset in svg_assets {
            let svg = fs::read_to_string(&asset).unwrap();
            assert!(
                svg.contains("<svg"),
                "missing SVG root in {}",
                asset.display()
            );
            assert!(
                svg.contains("viewBox="),
                "missing SVG viewBox in {}",
                asset.display()
            );
            for forbidden in ["<script", "<foreignObject", "<image", "href=\"http"] {
                assert!(
                    !svg.contains(forbidden),
                    "unsafe or external SVG content in {}: {forbidden}",
                    asset.display()
                );
            }
        }
        let people = fs::read_to_string(output.path().join("people/index.html")).unwrap();
        let (active_section, past_section) = people
            .split_once("class=\"past-collaborators\"")
            .expect("past collaborators section should render when past people exist");
        assert!(people.contains("id=\"past-collaborators\""));
        assert!(!past_section.contains("itp.unibe.ch"));
        for person in &builder.portal.people {
            assert!(people.contains(&format!("id=\"{}\"", person.id)));
            if person.past {
                assert!(past_section.contains(&format!("id=\"{}\"", person.id)));
                assert!(!active_section.contains(&format!("id=\"{}\"", person.id)));
            } else {
                assert!(active_section.contains(&format!("id=\"{}\"", person.id)));
            }
            if let Some(portrait) = &person.portrait {
                assert!(output.path().join("assets/people").join(portrait).is_file());
            }
        }
        let publications =
            fs::read_to_string(output.path().join("publications/index.html")).unwrap();
        for control in ["search", "author", "year", "type", "sort", "count", "list"] {
            assert!(publications.contains(&format!("data-publication-{control}")));
        }
    }

    #[test]
    fn portal_topics_and_examples_follow_registered_pages_in_each_channel() {
        let builder = SiteBuilder::discover().unwrap();
        for (channel, tag, channel_route) in [
            (BuildChannel::Latest, None, "latest"),
            (BuildChannel::Snapshot, Some("v1.2.3"), "snapshots/v1.2.3"),
        ] {
            let output = tempfile::tempdir().unwrap();
            write_test_portal(&builder, output.path(), channel, tag);
            let html = fs::read_to_string(output.path().join("index.html")).unwrap();
            assert!(html.contains("Software for perturbative quantum field theory"));
            assert_eq!(
                html.matches("class=\"portal-topic-card plate-card\"")
                    .count(),
                builder.portal.topic.len()
            );
            // Unbounded interactive Linnet Chalk-Slice hero pile + compact LU equation on landing.
            assert_eq!(html.matches("class=\"hero-slice-stage\"").count(), 1);
            assert_eq!(html.matches("data-hero-slice-mode").count(), 1);
            assert_eq!(html.matches("data-hero-slice-scatter").count(), 1);
            assert_eq!(html.matches("data-hero-slice-heal").count(), 1);
            // The hero draws its first frame from the inlined Linnest layouts.
            let graphs =
                fs::read_to_string(builder.root.join("docs/assets/hero-graphs.json")).unwrap();
            let (_, inline) = html
                .split_once("<script type=\"application/json\" data-hero-graphs>")
                .unwrap();
            assert_eq!(inline.split_once("</script>").unwrap().0, graphs);
            assert!(html.contains("src=\"assets/about-local-unitarity-equation-light.svg\""));
            assert!(!html.contains("data-lu-workbench"));
            let about = fs::read_to_string(output.path().join("about/index.html")).unwrap();
            assert_eq!(about.matches("data-lu-workbench").count(), 1);
            let (_, workbench) = about.split_once("data-lu-workbench").unwrap();
            let (workbench, _) = workbench.split_once("</figure>").unwrap();
            assert_eq!(
                workbench.matches("data-lu-cut=").count(),
                DOUBLE_TRIANGLE_CUTS.len()
            );
            // The workbench draws the inlined Linnest diagram, whose cuts are the ledger's.
            let diagram =
                fs::read_to_string(builder.root.join("docs/assets/lu-workbench-graph.json"))
                    .unwrap();
            let (_, inline) = workbench
                .split_once("<script type=\"application/json\" data-lu-graph>")
                .unwrap();
            assert_eq!(inline.split_once("</script>").unwrap().0, diagram);
            let diagram: Value = serde_json::from_str(&diagram).unwrap();
            let cuts = diagram["cuts"].as_array().unwrap();
            assert_eq!(cuts.len(), DOUBLE_TRIANGLE_CUTS.len());
            for (index, cut) in cuts.iter().enumerate() {
                let edges: String = (cut["edges"].as_array().unwrap().iter())
                    .map(|edge| edge.as_u64().unwrap().to_string())
                    .collect();
                assert!(
                    workbench.contains(&format!("data-lu-cut=\"{index}\" data-edges=\"{edges}\"")),
                    "the diagram's cut {index} crosses the ledger's propagators"
                );
            }
            for theme in ["light", "dark"] {
                for asset in ["double-triangle-cut-1", "local-unitarity-equation"] {
                    assert!(
                        workbench.contains(&format!("src=\"../assets/about-{asset}-{theme}.svg\""))
                    );
                }
            }
            // Every library has a package mark, and the tensor plate is interactive.
            for product in &builder.registry.product {
                assert!(html.contains(&format!("data-pkg=\"{}\"", product.title)));
            }
            assert!(html.contains("data-tensor-stage"));
            for example in &builder.portal.example {
                let (runtime, label) = match example.runtime {
                    NotebookRuntime::Browser => ("browser", "Browser example"),
                    NotebookRuntime::Native => ("native", "Run locally"),
                };
                assert!(html.contains(&format!("data-runtime=\"{runtime}\"")));
                assert!(html.contains(label));
            }
            for destination in builder
                .portal
                .topic
                .iter()
                .flat_map(|topic| [&topic.guide, &topic.examples])
                .chain(builder.portal.example.iter().map(|example| &example.target))
            {
                let product = builder
                    .registry
                    .product
                    .iter()
                    .find(|product| product.id == destination.product)
                    .unwrap();
                let page = product
                    .pages
                    .iter()
                    .find(|page| page.id == destination.page)
                    .unwrap();
                assert!(html.contains(&format!(
                    "href=\"products/{}/{channel_route}/{}\"",
                    product.id, page.route
                )));
                if let Some(label) = &destination.label {
                    assert!(html.contains(label));
                }
            }
            assert!(!html.contains("Read the guide"));
            assert!(!html.contains("class=\"portal-kicker\""));
            let libraries = fs::read_to_string(output.path().join("libraries/index.html")).unwrap();
            for product in &builder.registry.product {
                for route in ["quickstart/", "reference/rust/", "reference/python/"] {
                    assert!(libraries.contains(&format!(
                        "href=\"../products/{}/{channel_route}/{route}\"",
                        product.id
                    )));
                }
            }
        }
    }

    /// Innermost `selectors { declarations }` blocks of a stylesheet in source order,
    /// including those nested in at-rules.
    fn css_rule_blocks(stylesheet: &str) -> Vec<(String, String)> {
        let comment = Regex::new(r"(?s)/\*.*?\*/").unwrap();
        let block = Regex::new(r"([^{}]*)\{([^{}]*)\}").unwrap();
        let stylesheet = comment.replace_all(stylesheet, "");
        block
            .captures_iter(&stylesheet)
            .map(|rule| {
                let prelude = &rule[1];
                let selectors = prelude.rsplit_once(';').map_or(prelude, |(_, last)| last);
                (selectors.trim().to_owned(), rule[2].to_owned())
            })
            .collect()
    }

    /// Pieces of `text` between separator characters outside parentheses and attribute
    /// brackets, trimmed, without empty pieces.
    fn split_top_level(text: &str, is_separator: impl Fn(char) -> bool) -> Vec<&str> {
        let mut depth = 0usize;
        let mut start = 0;
        let mut pieces = Vec::new();
        for (index, character) in text.char_indices() {
            match character {
                '(' | '[' => depth += 1,
                ')' | ']' => depth = depth.saturating_sub(1),
                _ if depth == 0 && is_separator(character) => {
                    pieces.push(&text[start..index]);
                    start = index + character.len_utf8();
                }
                _ => {}
            }
        }
        pieces.push(&text[start..]);
        pieces
            .into_iter()
            .map(str::trim)
            .filter(|piece| !piece.is_empty())
            .collect()
    }

    /// A compound selector without its parenthesised arguments and attribute selectors,
    /// so `:not(.a)` and `[data-x=".b"]` contribute no classes.
    fn outside_brackets(compound: &str) -> String {
        let mut depth = 0usize;
        compound
            .chars()
            .filter(|&character| {
                let outside = depth == 0;
                match character {
                    '(' | '[' => depth += 1,
                    ')' | ']' => depth = depth.saturating_sub(1),
                    _ => return outside,
                }
                false
            })
            .collect()
    }

    /// A compound selector without its parenthesised arguments but with its attribute
    /// selectors, so `:not([data-x])` contributes nothing while `[data-x]` stays.
    fn outside_parens(compound: &str) -> String {
        let mut depth = 0usize;
        compound
            .chars()
            .filter(|&character| {
                let outside = depth == 0;
                match character {
                    '(' => depth += 1,
                    ')' => depth = depth.saturating_sub(1),
                    _ => return outside,
                }
                false
            })
            .collect()
    }

    /// Checks that the landing hero copy stacks above every layer of the slice stage and
    /// that no rule takes pointers away from the hero buttons.
    fn check_landing_hero_precedence(css: &str) -> Result<(), String> {
        const STAGE: &str = ".hero-slice-stage";
        const COPY: &str = ".portal-hero-copy";
        const BUTTON: &str = ".portal-hero-actions .portal-button";
        let z_index = Regex::new(r"(?:^|;)\s*z-index\s*:\s*(-?\d+)").unwrap();
        let pointer_events = Regex::new(r"(?:^|;)\s*pointer-events\s*:\s*([a-z-]+)").unwrap();
        let token = Regex::new(r"[.#][\w-]+").unwrap();
        let generic_subject = Regex::new(r"^(?:a|\*)?(?::.*)?$").unwrap();
        // `[data-hero-slice]` and its value matches, but not `[data-hero-slice-mode]`.
        const STAGE_ATTRIBUTE: &str = r"\[\s*data-hero-slice\s*(?:\]|[~|^$*]?=)";
        let stage_attribute = Regex::new(STAGE_ATTRIBUTE).unwrap();
        let universal_subject = Regex::new(r"^\*?(?::.*)?$").unwrap();
        // The copy comes before the stage, so these pick the copy alone.
        let first_child = Regex::new(r":first-(?:child|of-type)(?:[^\w-]|$)").unwrap();
        let stage_negation = Regex::new(&format!(
            r":not\([^)]*(?:\.hero-slice-stage(?:[^\w-]|$)|{STAGE_ATTRIBUTE})"
        ))
        .unwrap();
        let has = |text: &str, wanted: &[&str]| {
            token
                .find_iter(text)
                .any(|found| wanted.contains(&found.as_str()))
        };
        // The stage is reached through its class or its `data-hero-slice` attribute,
        // but not through a negation such as `:not(.hero-slice-stage)`.
        let is_stage = |compound: &str| {
            has(&outside_brackets(compound), &[STAGE])
                || stage_attribute.is_match(&outside_parens(compound))
        };

        let (mut copy_z, mut copy_pointer, mut button_pointer) = (None, None, None);
        let mut stage_z: Option<i32> = None;
        let mut copy_layers = Vec::new();
        for (selectors, body) in css_rule_blocks(css) {
            let last = |property: &Regex| {
                property
                    .captures_iter(&body)
                    .last()
                    .map(|value| value[1].to_owned())
            };
            let layer = last(&z_index).map(|value| value.parse::<i32>().unwrap());
            let pointer = last(&pointer_events);
            for selector in split_top_level(&selectors, |character| character == ',') {
                match selector {
                    COPY => {
                        copy_z = layer.or(copy_z);
                        copy_pointer = pointer.clone().or(copy_pointer);
                        continue;
                    }
                    BUTTON => {
                        button_pointer = pointer.clone().or(button_pointer);
                        continue;
                    }
                    _ => {}
                }
                let compounds = split_top_level(selector, |character| {
                    character.is_whitespace() || matches!(character, '>' | '+' | '~')
                });
                let Some((subject, ancestors)) = compounds.split_last() else {
                    continue;
                };
                // Descendants of the stage stack inside it and never compete with the copy.
                if ancestors.iter().any(|ancestor| is_stage(ancestor)) {
                    continue;
                }
                let targets_stage = is_stage(subject);
                let negates_stage = stage_negation.is_match(subject);
                let subject = outside_brackets(subject);
                let scoped =
                    |scopes: &[&str]| ancestors.iter().any(|ancestor| has(ancestor, scopes));
                // A universal subject in the hero, such as `#overview > *`, raises the
                // stage along with the copy unless it leaves the stage out or picks
                // the copy alone.
                let reaches_stage = targets_stage
                    || (universal_subject.is_match(&subject)
                        && !negates_stage
                        && !first_child.is_match(&subject)
                        && scoped(&["#overview", ".portal-hero"]));
                if reaches_stage {
                    stage_z = stage_z.max(layer);
                }
                if let Some(layer) = layer
                    && !targets_stage
                    && (has(&subject, &[COPY]) || scoped(&["#overview", ".portal-hero"]))
                {
                    copy_layers.push((selector.to_owned(), layer));
                }
                let reaches_button = token
                    .find_iter(&subject)
                    .any(|found| found.as_str().starts_with(".portal-button"))
                    || (generic_subject.is_match(&subject)
                        && scoped(&["#overview", ".portal-hero", COPY, ".portal-hero-actions"]));
                // Any value but `auto`, `inherit` included, can hand the buttons the
                // `none` of `.portal-hero-actions`.
                if reaches_button && pointer.as_deref().is_some_and(|value| value != "auto") {
                    return Err(format!(
                        "`{selector}` disables pointers on the hero buttons"
                    ));
                }
            }
        }

        let copy_z = copy_z.ok_or("site.css declares no z-index for the hero copy")?;
        let stage_z = stage_z.ok_or("site.css declares no z-index for the slice stage")?;
        if copy_z <= stage_z {
            return Err(format!(
                "the hero copy (z-index {copy_z}) must stack above the slice stage ({stage_z})"
            ));
        }
        // Any other rule that can reach the hero's children, such as one through the
        // section id, may outrank `.portal-hero-copy` and must not drop it to the stage.
        if let Some((selector, layer)) = copy_layers.iter().find(|(_, layer)| *layer <= stage_z) {
            return Err(format!(
                "`{selector}` stacks hero children at z-index {layer}, \
                 not above the slice stage ({stage_z})"
            ));
        }
        // Only the copy's buttons take pointers; the rest of the copy passes them
        // through to the pile so diagrams around the text stay cuttable.
        if copy_pointer.as_deref() != Some("none") {
            return Err(format!(
                "the hero copy must pass pointers through, not {copy_pointer:?}"
            ));
        }
        if button_pointer.as_deref() != Some("auto") {
            return Err(format!(
                "the hero buttons must take pointers, not {button_pointer:?}"
            ));
        }
        Ok(())
    }

    #[test]
    fn landing_hero_copy_takes_precedence_over_the_slice_stage() {
        let builder = SiteBuilder::discover().unwrap();
        let css = fs::read_to_string(builder.root.join("docs/assets/site.css")).unwrap();
        assert_eq!(check_landing_hero_precedence(&css), Ok(()));

        let with = |rule: &str| check_landing_hero_precedence(&format!("{css}\n{rule}\n"));
        for broken in [
            ":is(.portal-landing, #overview) > :not(.hero-slice-stage) \
             { position: relative; z-index: 1; }",
            "#overview > .hero-slice-stage { z-index: 3; }",
            "#overview > [data-hero-slice] { z-index: 3; }",
            "#overview > * { z-index: 3; }",
            "#overview > :not([data-hero-slice-mode]) { z-index: 3; }",
            "#overview > :not(.hero-slice-stage-copy) { z-index: 3; }",
            "#overview .portal-button { pointer-events: none; }",
            "#overview .portal-button { pointer-events: inherit; }",
            "#overview a { pointer-events: none; }",
        ] {
            assert!(
                with(broken).is_err(),
                "`{broken}` should break the hero precedence"
            );
        }
        for harmless in [
            "#overview > .hero-slice-stage { z-index: 1; }",
            "#overview > [data-hero-slice] { z-index: 1; }",
            "#overview > :not(.hero-slice-stage) { z-index: 3; }",
            "#overview > :not([data-hero-slice]) { z-index: 3; }",
            "#overview > :first-child { z-index: 3; }",
            "#overview > :first-of-type { z-index: 3; }",
        ] {
            assert_eq!(
                with(harmless),
                Ok(()),
                "`{harmless}` should keep the precedence"
            );
        }
    }

    #[test]
    fn portal_topics_reject_unknown_destinations_and_duplicate_ids() {
        let mut builder = SiteBuilder::discover().unwrap();
        builder.portal.topic[0].guide.page = "missing-page".to_owned();
        assert!(format!("{:#}", builder.check().unwrap_err()).contains("is not a registered page"));

        let mut builder = SiteBuilder::discover().unwrap();
        builder.portal.topic[0]
            .products
            .push("missing-library".to_owned());
        assert!(
            format!("{:#}", builder.check().unwrap_err())
                .contains("must cover every registered library")
        );

        let mut builder = SiteBuilder::discover().unwrap();
        builder.portal.topic[1].id = builder.portal.topic[0].id.clone();
        assert!(format!("{:#}", builder.check().unwrap_err()).contains("duplicate portal topic"));
    }

    #[test]
    fn every_product_orients_rust_to_native_rustdoc_and_keeps_legacy_redirects() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        for product in &builder.registry.product {
            let site = output.path().join(&product.id);
            fs::create_dir_all(&site).unwrap();
            builder.write_site_assets(&site, true).unwrap();
            let catalogs = generated_component_catalogs(&builder, product);
            builder
                .write_component_catalogs(product, &site, catalogs.path())
                .unwrap();
            let mut generated_pages = builder.write_generated_reference(product, &site).unwrap();
            let metadata = builder
                .metadata(product, BuildChannel::Latest, None, Path::new("latest"))
                .unwrap();
            let python_pages = builder
                .write_python_reference(product, &metadata, &site)
                .unwrap();
            generated_pages.extend(python_pages.iter().cloned());
            builder
                .write_rust_reference_with_availability(product, &site, true)
                .unwrap();
            builder.write_reference_hub(product, &site).unwrap();

            let hub = fs::read_to_string(site.join("reference/index.html")).unwrap();
            assert!(hub.contains("Rust API"), "{}", product.id);
            assert!(hub.contains("Python API"), "{}", product.id);
            assert!(
                hub.contains(&format!(
                    "<p>{}: classes, functions, and constants, with type-checker stubs.</p>",
                    counted(product.python_components.len(), "module"),
                )),
                "{}",
                product.id
            );
            assert!(!hub.contains(">1 modules") && !hub.contains(">1 crates"));
            assert!(!hub.contains("Version-specific reference data"));
            if let Some(supplemental) = supplemental_reference(&product.id) {
                assert!(hub.contains(&format!("<p>{}</p>", supplemental.summary)));
            }
            if product
                .pages
                .iter()
                .any(|page| page.route == "reference/typst/")
            {
                assert!(hub.contains("href=\"reference/typst/\">Typst API</a>"));
            }
            let rust_index = fs::read_to_string(site.join("reference/rust/index.html")).unwrap();
            assert!(
                rust_index.contains("Rustdoc is the canonical Rust API reference"),
                "{}",
                product.id
            );
            assert!(
                rust_index.contains("href=\"quickstart/rust/\""),
                "{}",
                product.id
            );
            assert!(!rust_index.contains("class=\"api-item\""), "{}", product.id);
            for component in &product.python_components {
                let module_route = format!("reference/python/{}/", component.id);
                let component_pages = python_pages
                    .iter()
                    .filter(|page| page.route.starts_with(&module_route))
                    .collect::<Vec<_>>();
                let module_page = SitePage::new(
                    &module_route,
                    format!("{} Python API", python_display_module(component)),
                    "Reference",
                );
                let sidebar = builder.site_sidebar(
                    product,
                    &metadata,
                    &module_page,
                    "",
                    BuildScope::FullSite,
                    &generated_pages,
                );
                assert_eq!(
                    sidebar.matches("sidebar-python-symbol").count(),
                    component_pages.len(),
                    "{}:{}",
                    product.id,
                    component.id,
                );
                for page in component_pages {
                    assert!(
                        sidebar.contains(&format!("href=\"{}\"", page.route)),
                        "{}:{}:{}",
                        product.id,
                        component.id,
                        page.route,
                    );
                    let symbol =
                        fs::read_to_string(site.join(&page.route).join("index.html")).unwrap();
                    let short_title = page.title.rsplit('.').next().unwrap();
                    assert!(
                        symbol.contains(&format!("<h1>{}</h1>", escape_html(short_title))),
                        "{}:{}:{}",
                        product.id,
                        component.id,
                        page.route,
                    );
                    if symbol.contains("class=\"api-signature\"") {
                        assert!(symbol.contains("<code data-lang=\"python\">"));
                    }
                }
            }
            for component in &product.rust_components {
                let legacy = site
                    .join("reference/rust/supported")
                    .join(&component.id)
                    .join("index.html");
                let crate_name = component.package.replace('-', "_");
                assert!(legacy.is_file(), "{}:{}", product.id, component.id);
                assert!(rust_index.contains(&format!(
                    "href=\"reference/rust/{crate_name}/\">Open canonical Rustdoc"
                )));
                let redirect = fs::read_to_string(legacy).unwrap();
                assert!(redirect.contains("name=\"robots\" content=\"noindex\""));
                assert!(redirect.contains(&format!(
                    "http-equiv=\"refresh\" content=\"0; url=../../{crate_name}/\""
                )));
                assert!(
                    redirect.contains(&format!("rel=\"canonical\" href=\"../../{crate_name}/\""))
                );
                assert!(!redirect.contains("assets/site.css"));
            }
        }
        assert!(
            output
                .path()
                .join("gammaloop/reference/cli/index.html")
                .is_file()
        );
        assert!(
            output
                .path()
                .join("vakint/reference/topologies/index.html")
                .is_file()
        );
        for product in &builder.registry.product {
            let hero = product_hero(product);
            // The text heading names the product; a wordmark beside it would repeat it.
            assert!(
                hero.starts_with(&format!(
                    "<header class=\"product-hero\"><h1>{}</h1><p>",
                    escape_html(&product.title)
                )),
                "{}",
                product.id
            );
            assert!(!hero.contains("logo"), "{}", product.id);
            assert!(hero.contains("href=\"quickstart/\""), "{}", product.id);
            assert!(
                hero.contains(
                    "<a class=\"hero-action primary\" href=\"quickstart/\">Get started</a>"
                ),
                "{}",
                product.id
            );
            assert_eq!(
                hero.matches("<a class=\"hero-action").count(),
                1,
                "{}",
                product.id
            );
            assert!(
                hero.contains("<a class=\"hero-link\" href=\"reference/\">Reference</a>"),
                "{}",
                product.id
            );
            assert!(!hero.contains("Read the guides"), "{}", product.id);
            assert!(!hero.contains("role=\"img\""), "{}", product.id);
        }
    }

    #[test]
    fn generated_search_uses_cli_leaf_routes_and_setting_namespaces() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let site = tempfile::tempdir().unwrap();
        let catalogs = generated_component_catalogs(&builder, product);
        builder
            .write_component_catalogs(product, site.path(), catalogs.path())
            .unwrap();
        // Generated landing pages are indexed only when they were rendered.
        for route in [
            "reference/",
            "reference/python/",
            "reference/cli/",
            "reference/cli/settings/",
        ] {
            let directory = site.path().join(route);
            fs::create_dir_all(&directory).unwrap();
            fs::write(directory.join("index.html"), "<!doctype html>").unwrap();
        }
        builder
            .write_search_index(product, site.path(), false)
            .unwrap();
        let entries = serde_json::from_slice::<Vec<SearchEntry>>(
            &fs::read(site.path().join("search-index.json")).unwrap(),
        )
        .unwrap();
        for (title, route) in [
            ("CLI commands and settings", "reference/cli/"),
            ("Settings namespaces", "reference/cli/settings/"),
            ("Reference", "reference/"),
            ("Python API", "reference/python/"),
        ] {
            assert_eq!(
                entries
                    .iter()
                    .filter(|entry| entry.href == route)
                    .map(|entry| (entry.title.as_str(), entry.kind.as_str()))
                    .collect::<Vec<_>>(),
                [(title, "reference")],
                "{route}"
            );
        }
        // Rustdoc is excluded from this build and its landing page is absent.
        assert!(!entries.iter().any(|entry| entry.href == "reference/rust/"));
        let (reference, _) = builder.generated_references().unwrap();
        let command = visible_cli_commands(&reference).into_iter().next().unwrap();
        let setting = reference.settings.first().unwrap();
        let namespace = cli_setting_namespace(&setting.path);
        let setting_route = format!(
            "{}#{}",
            cli_setting_namespace_route(namespace),
            generated_anchor("setting", &setting.path)
        );

        assert!(entries.iter().any(|entry| {
            entry.kind == "command"
                && entry.title == command.path
                && entry.href == cli_command_route(&command.path)
        }));
        assert!(entries.iter().any(|entry| {
            entry.kind == "setting" && entry.title == setting.path && entry.href == setting_route
        }));
        assert!(entries.iter().any(|entry| {
            entry.kind == "settings namespace"
                && entry.title == format!("{namespace} settings")
                && entry.href == cli_setting_namespace_route(namespace)
        }));
    }

    #[test]
    fn developer_architecture_is_classified_searchable_and_source_backed() {
        let builder = SiteBuilder::discover().unwrap();
        let mut renderer = CliTypstRenderer::new(&builder.root);
        let output = tempfile::tempdir().unwrap();
        let stale = output
            .path()
            .join("developers/architecture/removed-note/index.html");
        fs::create_dir_all(stale.parent().unwrap()).unwrap();
        fs::write(&stale, "stale route").unwrap();
        builder
            .write_developer_docs(
                output.path(),
                BuildChannel::Latest,
                None,
                false,
                None,
                &mut renderer,
            )
            .unwrap();

        let developer_root = output.path().join("developers");
        assert!(!stale.exists());
        let hub = fs::read_to_string(developer_root.join("index.html")).unwrap();
        assert!(!hub.contains("class=\"product-eyebrow\""));
        assert!(hub.contains("href=\"assets/local-unitarity-light.svg\""));
        assert!(hub.contains("Implemented architecture"));
        assert!(hub.contains("Design proposals"));
        assert!(hub.contains("Investigation record"));
        assert!(hub.contains("Performance investigation"));
        let expected_notes = builder
            .developers
            .section
            .iter()
            .map(|section| section.note.len())
            .sum::<usize>();
        assert_eq!(
            hub.matches("class=\"developer-card\"").count(),
            expected_notes
        );
        assert!(hub.contains("GammaLoop drawing style migration"));
        assert!(!hub.contains("<article class=\"developer-card\"><div class=\"developer-card-meta\"><span class=\"developer-status developer-status-implemented\">Implemented</span><span class=\"developer-lifecycle\">current</span><span>System architecture</span></div><h3><a href=\"architecture/gammaloop-architecture/\">"));
        assert!(hub.contains("<article class=\"developer-card\"><h3><a href=\"architecture/gammaloop-architecture/\">GammaLoop architecture</a></h3>"));
        assert!(hub.contains("Partially current"));
        assert!(!hub.contains("developer-audience"));
        assert!(hub.contains(
            "<p class=\"developer-hero-link\"><a href=\"../libraries/\">Browse product documentation</a></p></header>"
        ));

        let current = fs::read_to_string(
            developer_root.join("architecture/gammaloop-architecture/index.html"),
        )
        .unwrap();
        assert!(current.contains("developer-status-implemented"));
        let current_note = builder
            .developers
            .section
            .iter()
            .flat_map(|section| &section.note)
            .find(|note| note.id == "gammaloop-architecture")
            .unwrap();
        let freshness = DeveloperFreshness::of(current_note, Utc::now().date_naive());
        // A compact hero leads; review and evidence stay in a closed disclosure
        // while any review warning remains visible in the hero.
        assert_in_order(
            &current,
            &[
                "<header class=\"developer-note-hero\"><h1 id=\"gammaloop-architecture\">GammaLoop architecture</h1>",
                &developer_status_line(current_note, freshness),
                &format!("<p>{}</p></header>", escape_html(&current_note.summary)),
                &format!(
                    "<details class=\"developer-record-details\" data-freshness=\"{}\"><summary>Review and evidence</summary>",
                    freshness.slug()
                ),
                "<dt>Owner</dt><dd><a href=\"https://github.com/alphal00p/gammaloop/issues\">Ownership decision required</a>",
                "<dt>Verified scopes</dt>",
                "</details>",
                "Typst rendering was disabled",
            ],
        );
        assert_eq!(
            current.contains("class=\"developer-freshness\""),
            freshness.warning().is_some()
        );
        for removed in [
            "developer-note-badges",
            "developer-kind",
            "<dt>Lifecycle</dt>",
            "<dt>Freshness</dt>",
            "Not an evidence record",
            "<details class=\"developer-record-details\" open",
        ] {
            assert!(!current.contains(removed), "{removed}");
        }

        let proposal = fs::read_to_string(
            developer_root.join("architecture/tensor-engine-consolidation-plan/index.html"),
        )
        .unwrap();
        assert!(proposal.contains(
            "<span class=\"developer-status developer-status-proposal\">Design proposal</span>"
        ));
        assert!(!proposal.contains("<dt>Record type</dt>"));
        assert!(!proposal.contains("<dt>Evidence</dt>"));
        let superseded = fs::read_to_string(
            developer_root
                .join("architecture/gammaloop-drawing-evaluated-fields-history/index.html"),
        )
        .unwrap();
        assert!(superseded.contains(
            "<span class=\"developer-status developer-status-archived-superseded\">Archived · superseded</span></p>"
        ));
        assert!(superseded.contains("<dt>Record type</dt><dd>Superseded drawing proposal</dd>"));
        assert!(superseded.contains("<dt>Evidence</dt>"));
        assert!(current.contains("View the source note"));
        assert_eq!(
            current
                .matches("/docs/architecture/architecture-current.typ\"")
                .count(),
            1
        );
        assert!(!current.contains("class=\"developer-source\""));
        assert_in_order(
            &current,
            &[
                "<footer class=\"page-footer\">",
                "View the source note",
                "Report a documentation issue",
                "Developer architecture · documented revision",
            ],
        );
        assert!(current.contains("architecture-current.typ"));
        assert!(current.contains("Typst rendering was disabled"));
        assert!(current.contains("aria-label=\"Developer note pagination\""));

        let investigation = fs::read_to_string(
            developer_root.join("architecture/spenso-improvement-effects/index.html"),
        )
        .unwrap();
        assert!(investigation.contains("developer-status-historical-experiment"));

        let parsing =
            fs::read_to_string(developer_root.join("architecture/schoonschip-network/index.html"))
                .unwrap();
        assert!(!parsing.contains("class=\"product-eyebrow\""));
        assert!(parsing.contains("schoonschip-net-parsing.typ"));

        let search = serde_json::from_slice::<Vec<SearchEntry>>(
            &fs::read(developer_root.join("search-index.json")).unwrap(),
        )
        .unwrap();
        assert!(search.iter().any(|entry| {
            entry.href == "architecture/gammaloop-architecture/"
                && entry.kind == "developer current implemented"
        }));
        assert!(search.iter().any(|entry| {
            entry.href == "architecture/documentation-improvement-plan/"
                && entry.kind == "developer proposal in progress"
        }));
        assert!(!search.iter().any(|entry| {
            [&entry.title, &entry.summary, &entry.text]
                .iter()
                .any(|field| {
                    field.contains("Review and evidence") || field.contains("On this page")
                })
        }));

        let heading = HeadingLink {
            level: 2,
            title: "Scope".to_owned(),
            id: "scope".to_owned(),
        };
        let current_note = builder
            .developers
            .section
            .iter()
            .flat_map(|section| &section.note)
            .find(|note| note.lifecycle == "current")
            .unwrap();
        let archived_note = builder
            .developers
            .section
            .iter()
            .flat_map(|section| &section.note)
            .find(|note| note.lifecycle == "archived")
            .unwrap();
        let current_heading =
            developer_heading_search_entry(current_note, "architecture/current/", heading.clone());
        let archived_heading =
            developer_heading_search_entry(archived_note, "architecture/archived/", heading);
        assert!(current_heading.kind.starts_with("developer current "));
        assert!(current_heading.kind.ends_with(" heading"));
        assert!(archived_heading.kind.starts_with("developer archived "));
        assert!(archived_heading.kind.ends_with(" heading"));
    }

    #[test]
    fn federated_search_covers_every_product_and_developer_notes() {
        let builder = SiteBuilder::discover().unwrap();
        let output = tempfile::tempdir().unwrap();
        for product in &builder.registry.product {
            let product_root = output
                .path()
                .join("products")
                .join(&product.id)
                .join("latest");
            fs::create_dir_all(&product_root).unwrap();
            fs::write(
                product_root.join("search-index.json"),
                serde_json::to_vec(&vec![SearchEntry {
                    title: product.title.clone(),
                    summary: product.tagline.clone(),
                    href: "tutorial/#first-result".to_owned(),
                    kind: "tutorial".to_owned(),
                    text: String::new(),
                }])
                .unwrap(),
            )
            .unwrap();
        }
        let developer_root = output.path().join("developers");
        fs::create_dir_all(&developer_root).unwrap();
        fs::write(
            developer_root.join("search-index.json"),
            serde_json::to_vec(&vec![SearchEntry {
                title: "Current architecture".to_owned(),
                summary: "Implementation boundaries".to_owned(),
                href: "architecture/current/".to_owned(),
                kind: "developer current implemented".to_owned(),
                text: String::new(),
            }])
            .unwrap(),
        )
        .unwrap();

        builder
            .write_federated_search_index(output.path(), BuildChannel::Latest, None)
            .unwrap();
        let search = serde_json::from_slice::<Vec<SearchEntry>>(
            &fs::read(output.path().join("search-index.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(
            search.len(),
            PRODUCT_IDS.len() + builder.talks.talk.len() + 3
        );
        for product in &builder.registry.product {
            assert!(search.iter().any(|entry| {
                entry.href == format!("products/{}/latest/tutorial/#first-result", product.id)
                    && entry.kind == format!("{} · tutorial", product.title)
            }));
        }
        assert!(
            !search
                .iter()
                .any(|entry| entry.href.starts_with("citations/"))
        );
        assert!(search.iter().any(|entry| {
            entry.href == "developers/architecture/current/"
                && entry.kind == "Developers · developer current implemented"
        }));
    }

    #[test]
    fn rendered_product_and_reference_pages_offer_revision_pinned_feedback() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let site = tempfile::tempdir().unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/gammaloop/latest/".to_owned(),
            components: Vec::new(),
        };
        for (page, expected_source, expected_search) in [
            (
                SitePage::new("tutorial/", "Create your first state", "Tutorial"),
                "docs/products/gammaloop/content/tutorial.typ",
                "../../../../search-index.json",
            ),
            (
                SitePage::new("reference/cli/", "CLI commands and settings", "Reference"),
                "crates/gammaloop-api/src/commands/mod.rs",
                "../../../../../search-index.json",
            ),
        ] {
            let destination = site.path().join(&page.route);
            fs::create_dir_all(&destination).unwrap();
            fs::write(
                destination.join("index.html"),
                "<!doctype html><html><body><h2>Page title</h2></body></html>",
            )
            .unwrap();
            builder
                .decorate_html_page(
                    product,
                    &metadata,
                    site.path(),
                    &page,
                    (None, None),
                    (BuildScope::FullSite, &[]),
                )
                .unwrap();
            let rendered = fs::read_to_string(destination.join("index.html")).unwrap();
            assert!(rendered.contains(&format!("data-search-index=\"{expected_search}\"")));
            assert!(!rendered.contains("citations/"));
            assert_eq!(rendered.matches("aria-label=\"αLoop home\"").count(), 1);
            let header_start = rendered.find("<header class=\"portal-header").unwrap();
            let header_end = rendered[header_start..].find("</header>").unwrap() + header_start;
            assert!(!rendered[header_start..header_end].contains("data-product-select"));
            assert!(rendered.contains("class=\"sidebar-project\""));
            let expected_home = expected_search.replace("search-index.json", "libraries/");
            assert!(rendered.contains(&format!(
                "href=\"{expected_home}\" aria-current=\"location\""
            )));
            assert!(rendered.contains(&format!(
                "https://github.com/alphal00p/gammaloop/blob/0123456789abcdef/{expected_source}"
            )));
            assert!(rendered.contains("issues/new?labels=documentation&amp;title="));
        }
    }

    #[test]
    fn inline_graph_frames_use_inspection_controls_and_preserve_document_links() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|p| p.id == "linnet")
            .unwrap();
        let page = SitePage::new("guides/linnest/", "Linnest", "Guide");
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        let ordinary = r##"<svg xmlns="http://www.w3.org/2000/svg"><a href="#topic"><path d="M 1 2 L 3 4"/></a></svg>"##;
        let drawing = r##"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 40 50"><a href="#linnet-node-2?{&quot;name&quot;:&quot;v&quot;}"><path d="M 0 0 L 1 1"/></a></svg>"##;
        fs::write(destination.join("index.html"), format!(
            "<!doctype html><html><body><h1>Linnest</h1><h2 id=\"topic\">Topic</h2>{ordinary}{drawing}{drawing}</body></html>"
        )).unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/linnet/latest/".to_owned(),
            components: Vec::new(),
        };
        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();
        assert!(rendered.contains(ordinary));
        assert_eq!(
            rendered.matches("data-linnet-interactive=\"true\"").count(),
            2
        );
        assert_eq!(rendered.matches("viewBox=\"0 0 40 50\"").count(), 2);
        assert_eq!(rendered.matches("<path d=\"M 0 0 L 1 1\"/>").count(), 2);
        assert_eq!(
            rendered.matches("role=\"button\" tabindex=\"0\"").count(),
            2
        );
        assert!(!rendered.contains("href=\"#linnet-node-"));
    }

    #[test]
    fn inline_frames_sharing_typst_glyphs_receive_page_unique_ids() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|p| p.id == "linnet")
            .unwrap();
        let page = SitePage::new("reference/typst/graph/", "Graph", "Typst API");
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        let frame = concat!(
            r##"<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" viewBox="0 0 9 9">"##,
            r##"<defs><symbol id="g0123456789ABCDEF0123456789ABCDEF" overflow="visible"><path d="M 0 0"/></symbol>"##,
            r##"<clipPath id="c0123456789ABCDEF0123456789ABCDEF"><rect width="9" height="9"/></clipPath></defs>"##,
            r##"<g clip-path="url(#c0123456789ABCDEF0123456789ABCDEF)">"##,
            r##"<use xlink:href="#g0123456789ABCDEF0123456789ABCDEF" fill="#000000"/></g>"##,
            r##"<a href="#linnet-node-2?{}"><path d="M 0 0 L 1 1"/></a></svg>"##,
        );
        fs::write(
            destination.join("index.html"),
            format!(
                "<!doctype html><html><body><h1>Graph</h1><h2 id=\"topic\">Topic</h2>{frame}{frame}{frame}</body></html>"
            ),
        )
        .unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/linnet/latest/".to_owned(),
            components: Vec::new(),
        };
        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();
        let declared = Regex::new(r#"\sid="([^"]+)""#).unwrap();
        let mut ids = declared
            .captures_iter(&rendered)
            .map(|captures| captures[1].to_owned())
            .collect::<Vec<_>>();
        let count = ids.len();
        ids.sort();
        ids.dedup();
        assert_eq!(ids.len(), count, "duplicate IDs in {rendered}");
        for serial in 1..=3 {
            let glyph = format!("svg{serial}-g0123456789ABCDEF0123456789ABCDEF");
            let clip = format!("svg{serial}-c0123456789ABCDEF0123456789ABCDEF");
            assert!(rendered.contains(&format!("<symbol id=\"{glyph}\"")));
            assert!(rendered.contains(&format!("<clipPath id=\"{clip}\">")));
            assert!(rendered.contains(&format!("clip-path=\"url(#{clip})\"")));
            assert!(rendered.contains(&format!("<use xlink:href=\"#{glyph}\" fill=\"#000000\"/>")));
        }
        assert!(!rendered.contains("\"#g0123456789ABCDEF0123456789ABCDEF\""));
        assert_eq!(
            rendered.matches("data-linnet-interactive=\"true\"").count(),
            3
        );
        assert!(!rendered.contains("href=\"#linnet-node-"));
    }

    #[test]
    fn inline_frames_skip_script_markup_and_keep_linked_anchors() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|p| p.id == "linnet")
            .unwrap();
        let page = SitePage::new("reference/typst/graph/", "Graph", "Typst API");
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        let script = r#"<script>const icon='<svg id="a"></svg>';</script>"#;
        let comment = r#"<!-- <svg id="a"></svg> -->"#;
        let glyphs =
            r##"<svg viewBox="0 0 9 9"><defs><symbol id="a"/></defs><use href="#a"/></svg>"##;
        let diagram = r##"<svg id="diagram" viewBox="0 0 9 9"><defs><symbol id="a"/></defs><use href="#a"/></svg>"##;
        fs::write(
            destination.join("index.html"),
            format!(
                "<!doctype html><html><body><h1>Graph</h1><p><a href=\"#diagram\">Go</a></p>{script}{comment}{glyphs}{diagram}</body></html>"
            ),
        )
        .unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/linnet/latest/".to_owned(),
            components: Vec::new(),
        };
        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();
        assert!(rendered.contains(script), "{rendered}");
        assert!(rendered.contains("<symbol id=\"svg1-a\"/>"), "{rendered}");
        assert!(rendered.contains("<use href=\"#svg1-a\"/>"), "{rendered}");
        assert!(rendered.contains("<symbol id=\"svg2-a\"/>"), "{rendered}");
        assert!(rendered.contains("<use href=\"#svg2-a\"/>"), "{rendered}");
        assert!(
            rendered.contains("<a href=\"#diagram\">Go</a>"),
            "{rendered}"
        );
        assert_eq!(rendered.matches("id=\"diagram\"").count(), 1, "{rendered}");
        assert!(!rendered.contains("svg1-diagram") && !rendered.contains("svg2-diagram"));
    }

    #[test]
    fn dense_reference_tocs_only_list_sections_and_omit_empty_pagination() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let component = product.python_components.first().unwrap();
        let page = SitePage::new(
            format!("reference/python/{}/Engine/", component.id),
            "Engine",
            "Python API",
        );
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        fs::write(
            destination.join("index.html"),
            "<!doctype html><html><body><h1>Engine</h1><h2>Members</h2><h3>run</h3></body></html>",
        )
        .unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/gammaloop/latest/".to_owned(),
            components: Vec::new(),
        };
        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();

        assert!(
            rendered
                .contains("<a class=\"toc-link\" data-level=\"2\" href=\"#members\">Members</a>")
        );
        assert!(!rendered.contains("<a class=\"toc-link\" data-level=\"3\" href=\"#run\">run</a>"));
        assert!(rendered.contains("<h3 id=\"run\">run</h3>"));
        assert!(!rendered.contains("aria-label=\"Documentation pagination\""));
        assert_in_order(
            &rendered,
            &[
                "<h1",
                "<details class=\"docs-inline-toc\">",
                "<h2 id=\"members\">",
            ],
        );
        assert_eq!(inline_outline_depths(&rendered), [0]);
        assert!(rendered.contains("View generated type stub at this revision"));
    }

    #[test]
    fn complex_reference_pages_keep_an_inline_outline_below_the_right_rail() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "linnet")
            .unwrap();
        let page = SitePage::new("reference/typst/graph/", "graph module", "Typst API");
        let site = tempfile::tempdir().unwrap();
        let destination = site.path().join(&page.route);
        fs::create_dir_all(&destination).unwrap();
        fs::write(
            destination.join("index.html"),
            "<!doctype html><html><body><h1>graph module</h1><h2>Concepts</h2><h2>Reference</h2><h3>build</h3></body></html>",
        )
        .unwrap();
        let metadata = SnapshotMetadata {
            schema: SCHEMA_VERSION,
            product: &product.id,
            title: &product.title,
            channel: BuildChannel::Latest,
            snapshot_tag: None,
            git_commit: "0123456789abcdef".to_owned(),
            git_timestamp: 1,
            route: "products/linnet/latest/".to_owned(),
            components: Vec::new(),
        };

        builder
            .decorate_html_page(
                product,
                &metadata,
                site.path(),
                &page,
                (None, None),
                (BuildScope::FullSite, &[]),
            )
            .unwrap();
        let rendered = fs::read_to_string(destination.join("index.html")).unwrap();

        assert!(rendered.contains("<aside class=\"docs-toc\" aria-label=\"On this page\">"));
        assert!(rendered.contains("<details class=\"docs-inline-toc\">"));
        assert_in_order(
            &rendered,
            &[
                "<nav class=\"breadcrumbs\"",
                "<article class=\"docs-article\">",
                "<h1",
                "<details class=\"docs-inline-toc\">",
                "<h2 id=\"concepts\">",
            ],
        );
        assert_eq!(inline_outline_depths(&rendered), [0]);
    }

    /// Returns the element depth of each inline outline below the
    /// documentation article in `html`; 0 is a direct child of the article.
    fn inline_outline_depths(html: &str) -> Vec<usize> {
        const ARTICLE: &str = "<article class=\"docs-article\">";
        let mut cursor = html.find(ARTICLE).expect("documentation article") + ARTICLE.len();
        let mut depth = 0_usize;
        let mut depths = Vec::new();
        while let Some(offset) = html[cursor..].find('<') {
            let start = cursor + offset;
            let Some(tag) = HtmlTag::parse(html, start) else {
                cursor = start + 1;
                continue;
            };
            cursor = tag.end;
            if tag.closing {
                let Some(parent) = depth.checked_sub(1) else {
                    break;
                };
                depth = parent;
            } else if OPAQUE_HTML_ELEMENTS.contains(&tag.name) {
                cursor = closing_html_tag_end(html, tag.end, tag.name).expect("closed element");
            } else {
                if html[start..].starts_with("<details class=\"docs-inline-toc\">") {
                    depths.push(depth);
                }
                if !tag.self_closing && !VOID_HTML_ELEMENTS.contains(&tag.name) {
                    depth += 1;
                }
            }
        }
        depths
    }

    #[test]
    fn inline_outline_is_an_article_child_before_its_first_listed_heading() {
        const OUTLINE: &str = "<details class=\"docs-inline-toc\"></details>";
        let heading = |level, id: &str| HeadingLink {
            level,
            title: String::new(),
            id: id.to_owned(),
        };
        // Decoys in a comment, an attribute value, and code must not match;
        // void and self-closing elements must not deepen the nesting.
        let body = concat!(
            "<h1>Title</h1><!-- <h3 id=\"early\">comment</h3> -->",
            "<p data-note=\"<h3 id='early'>\">Intro<br>line<img src=\"a.svg\" alt=\"a > b\"></p>",
            "<pre><code><h3 id=\"early\">code</h3></code></pre><hr/>",
            "<div class=\"intro\"><input type=\"text\"><wbr><br /></div>",
            "<section class=\"card\"><div><h3 id=\"early\">Early</h3></div>",
            "<h2 id=\"later\">Later</h2></section><h2 id=\"top\">Top</h2>",
        );

        let wrapped = insert_inline_outline(body.to_owned(), &heading(3, "early"), OUTLINE);
        assert!(
            wrapped.contains(&format!("<br /></div>{OUTLINE}<section class=\"card\">")),
            "{wrapped}"
        );
        assert_eq!(wrapped.matches(OUTLINE).count(), 1);

        let direct = insert_inline_outline(body.to_owned(), &heading(2, "top"), OUTLINE);
        assert!(direct.contains(&format!("</section>{OUTLINE}<h2 id=\"top\">")));

        // Only the listed heading counts, not another heading of its level.
        let missing = insert_inline_outline(body.to_owned(), &heading(2, "early"), OUTLINE);
        assert!(missing.starts_with(OUTLINE));
    }

    #[test]
    fn generated_reference_outlines_are_article_children() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let output = tempfile::tempdir().unwrap();
        let site = output.path();
        let catalogs = generated_component_catalogs(&builder, product);
        builder
            .write_component_catalogs(product, site, catalogs.path())
            .unwrap();
        let mut generated_pages = builder.write_generated_reference(product, site).unwrap();
        let metadata = builder
            .metadata(product, BuildChannel::Latest, None, Path::new("latest"))
            .unwrap();
        generated_pages.extend(
            builder
                .write_python_reference(product, &metadata, site)
                .unwrap(),
        );
        builder.write_reference_hub(product, site).unwrap();
        builder
            .decorate_site_pages_with_generated(
                product,
                &metadata,
                site,
                BuildScope::FullSite,
                &generated_pages,
                false,
            )
            .unwrap();

        let mut outlined = 0;
        for entry in WalkDir::new(site) {
            let entry = entry.unwrap();
            if entry.file_name() != "index.html" {
                continue;
            }
            let html = fs::read_to_string(entry.path()).unwrap();
            if !html.contains("<article class=\"docs-article\">") {
                continue;
            }
            let depths = inline_outline_depths(&html);
            assert!(
                depths.iter().all(|depth| *depth == 0),
                "{}: {depths:?}",
                entry.path().display()
            );
            outlined += depths.len();
        }
        assert!(outlined > 50, "{outlined}");

        let page = |route: &str| fs::read_to_string(site.join(route).join("index.html")).unwrap();
        // Filtering the command list must never hide the outline.
        assert_in_order(
            &page("reference/cli/"),
            &[
                "<details class=\"docs-inline-toc\">",
                "<div data-reference-filter-root>",
                "<section class=\"cli-command-family\"",
            ],
        );
        assert_in_order(
            &page("reference/cli/settings/runtime/"),
            &[
                "</nav><details class=\"docs-inline-toc\">",
                "</details><section class=\"settings-hierarchy\">",
                "<h2 id=\"namespace-hierarchy\">",
            ],
        );
        let python_route = format!(
            "reference/python/{}/",
            product.python_components.first().unwrap().id
        );
        let python_pages = WalkDir::new(site.join(&python_route))
            .into_iter()
            .map(|entry| entry.unwrap())
            .filter(|entry| entry.file_name() == "index.html")
            .map(|entry| inline_outline_depths(&fs::read_to_string(entry.path()).unwrap()))
            .filter(|depths| !depths.is_empty())
            .collect::<Vec<_>>();
        assert!(!python_pages.is_empty());
        assert!(python_pages.iter().all(|depths| depths == &[0]));
    }

    /// Asserts that each marker occurs in `html`, in the given order.
    fn assert_in_order(html: &str, markers: &[&str]) {
        let mut cursor = 0;
        for marker in markers {
            let offset = html[cursor..]
                .find(marker)
                .unwrap_or_else(|| panic!("{marker:?} is missing after byte {cursor}"));
            cursor += offset + marker.len();
        }
    }

    #[test]
    fn product_roots_omit_breadcrumbs_and_outline_after_the_introduction() {
        let builder = SiteBuilder::discover().unwrap();
        let product = builder
            .registry
            .product
            .iter()
            .find(|product| product.id == "gammaloop")
            .unwrap();
        let root = SitePage::new("", &product.title, "Overview");
        let nested = SitePage::new("guides/conventions/", "Conventions", "Guides");
        for (channel, snapshot_tag, route) in [
            (BuildChannel::Latest, None, "products/gammaloop/latest/"),
            (
                BuildChannel::Snapshot,
                Some("v1.2.3"),
                "products/gammaloop/snapshots/v1.2.3/",
            ),
        ] {
            let site = tempfile::tempdir().unwrap();
            // Typst exports `==` sections as h3; the builder promotes them.
            for page in [&root, &nested] {
                let destination = site.path().join(&page.route);
                fs::create_dir_all(&destination).unwrap();
                fs::write(
                    destination.join("index.html"),
                    "<!doctype html><html><body><p>Introduction.</p><h3>Choose a task</h3><p>Tasks.</p><h3>A stateful run</h3><h4>Resume</h4></body></html>",
                )
                .unwrap();
            }
            let metadata = SnapshotMetadata {
                schema: SCHEMA_VERSION,
                product: &product.id,
                title: &product.title,
                channel,
                snapshot_tag,
                git_commit: "0123456789abcdef".to_owned(),
                git_timestamp: 1,
                route: route.to_owned(),
                components: Vec::new(),
            };
            for page in [&root, &nested] {
                builder
                    .decorate_html_page(
                        product,
                        &metadata,
                        site.path(),
                        page,
                        (None, None),
                        (BuildScope::FullSite, &[]),
                    )
                    .unwrap();
            }
            let root_html = fs::read_to_string(site.path().join("index.html")).unwrap();
            let nested_html =
                fs::read_to_string(site.path().join(&nested.route).join("index.html")).unwrap();

            assert!(!root_html.contains("class=\"breadcrumbs\""), "{route}");
            assert!(
                root_html.contains("<div class=\"docs-local-bar\">"),
                "{route}"
            );
            assert!(
                root_html.contains("aria-controls=\"docs-sidebar\""),
                "{route}"
            );
            assert!(root_html.contains("class=\"skip-link\""), "{route}");
            assert_in_order(
                &root_html,
                &[
                    "<article class=\"docs-article\">",
                    "<header class=\"product-hero\">",
                    "<h1",
                    "</header>",
                    "<p>Introduction.</p>",
                    "<details class=\"docs-inline-toc\">",
                    "<h2 id=\"choose-a-task\">",
                ],
            );
            assert_eq!(inline_outline_depths(&root_html), [0], "{route}");
            assert_eq!(inline_outline_depths(&nested_html), [0], "{route}");
            assert_in_order(
                &nested_html,
                &[
                    "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\">",
                    "Conventions</nav>",
                    "<article class=\"docs-article\">",
                    "<p>Introduction.</p>",
                    "<details class=\"docs-inline-toc\">",
                    "<h2 id=\"choose-a-task\">",
                ],
            );
            assert_in_order(
                &root_html,
                &[
                    "<footer class=\"page-footer\">",
                    "<nav class=\"page-feedback\" aria-label=\"Documentation feedback\">",
                    "View page source at this revision",
                    "Report a documentation issue",
                    "Complete PDF manual",
                    "documented revision <code>0123456789ab</code>",
                    "</footer>",
                ],
            );
        }
    }

    #[test]
    fn page_navigation_emits_only_existing_neighbours() {
        let first = SitePage::new("quickstart/", "Quickstart", "Start");
        let middle = SitePage::new("tutorial/", "Tutorial", "Start");
        let last = SitePage::new("guides/", "Guides", "Guides");
        for (previous, next, links) in [
            (None, Some(&middle), 1),
            (Some(&first), Some(&last), 2),
            (Some(&middle), None, 1),
        ] {
            let navigation = render_page_navigation(previous, next, "../");
            assert!(!navigation.contains("<span></span>"), "{navigation}");
            assert_eq!(
                navigation.matches("<a class=\"page-nav-link").count(),
                links
            );
            assert_eq!(
                navigation.contains("page-nav-link previous"),
                previous.is_some()
            );
            assert_eq!(navigation.contains("page-nav-link next"), next.is_some());
        }
        assert!(render_page_navigation(None, None, "").is_empty());
    }

    #[test]
    fn counted_nouns_agree_with_their_count() {
        assert_eq!(counted(0, "module"), "0 modules");
        assert_eq!(counted(1, "module"), "1 module");
        assert_eq!(counted(2, "crate"), "2 crates");
    }

    #[test]
    fn developer_status_line_names_each_state_once() {
        let builder = SiteBuilder::discover().unwrap();
        let note = |id: &str| {
            builder
                .developers
                .section
                .iter()
                .flat_map(|section| &section.note)
                .find(|note| note.id == id)
                .unwrap()
                .clone()
        };

        let current = note("gammaloop-architecture");
        let stale = developer_status_line(&current, DeveloperFreshness::Stale);
        assert_eq!(
            stale,
            "<p class=\"developer-status-line\" data-freshness=\"stale\"><span class=\"developer-status developer-status-implemented\">Implemented</span> · <strong class=\"developer-freshness\">Review overdue</strong></p>"
        );
        let proposal = developer_status_line(
            &note("tensor-engine-consolidation-plan"),
            DeveloperFreshness::Reviewed,
        );
        assert_eq!(
            proposal,
            "<p class=\"developer-status-line\" data-freshness=\"reviewed\"><span class=\"developer-status developer-status-proposal\">Design proposal</span></p>"
        );
        let superseded = developer_status_line(
            &note("gammaloop-drawing-evaluated-fields-history"),
            DeveloperFreshness::FrozenEvidence,
        );
        assert_eq!(
            superseded,
            "<p class=\"developer-status-line\" data-freshness=\"frozen-evidence\"><span class=\"developer-status developer-status-archived-superseded\">Archived · superseded</span></p>"
        );
        let in_progress = developer_status_line(
            &note("on-shell-counterterms"),
            DeveloperFreshness::DispositionDue,
        );
        assert!(in_progress.contains(
            ">Implementation in progress</span> · <span class=\"developer-lifecycle\">Proposal</span> · <strong class=\"developer-freshness\">Disposition overdue</strong>"
        ));

        let reviewed = |note: &DeveloperNote, reviewed_at: Option<&str>, today: &str| {
            let mut note = note.clone();
            note.reviewed_at = reviewed_at.map(str::to_owned);
            DeveloperFreshness::of(&note, NaiveDate::parse_from_str(today, "%Y-%m-%d").unwrap())
        };
        let proposal = note("tensor-engine-consolidation-plan");
        let archived = note("gammaloop-drawing-evaluated-fields-history");
        assert_eq!(
            reviewed(&current, Some("2026-01-01"), "2026-02-15"),
            DeveloperFreshness::Reviewed
        );
        assert_eq!(
            reviewed(&current, Some("2026-01-01"), "2026-03-15"),
            DeveloperFreshness::ReviewDue
        );
        assert_eq!(
            reviewed(&current, Some("2026-01-01"), "2026-05-01"),
            DeveloperFreshness::Stale
        );
        assert_eq!(
            reviewed(&current, None, "2026-05-01"),
            DeveloperFreshness::Unreviewed
        );
        assert_eq!(
            reviewed(&proposal, Some("2026-01-01"), "2026-08-01"),
            DeveloperFreshness::DispositionDue
        );
        assert_eq!(
            reviewed(&archived, Some("2020-01-01"), "2026-08-01"),
            DeveloperFreshness::FrozenEvidence
        );
    }

    #[test]
    fn developer_note_outline_follows_the_title_and_summary() {
        let (article, headings) = outline_developer_note(
            "<header class=\"developer-note-hero\"><h1>Note</h1><p class=\"developer-status-line\" data-freshness=\"reviewed\"><span class=\"developer-status developer-status-implemented\">Implemented</span></p><p>Summary.</p></header><details class=\"developer-record-details\" data-freshness=\"reviewed\"><summary>Review and evidence</summary><dl class=\"developer-record-meta\"></dl></details><h2>Scope</h2><h3>Detail</h3>",
        )
        .unwrap();

        assert_eq!(headings.len(), 3);
        assert_in_order(
            &article,
            &[
                "<h1",
                "developer-status-line",
                "<p>Summary.</p></header><details class=\"developer-inline-toc\">",
                "</details><details class=\"developer-record-details\" data-freshness=\"reviewed\"><summary>Review and evidence</summary>",
                "<h2 id=\"scope\">",
            ],
        );
        assert!(article.contains(
            "<a class=\"toc-link\" data-level=\"2\" href=\"#scope\">Scope</a><a class=\"toc-link\" data-level=\"3\" href=\"#detail\">Detail</a>"
        ));
        assert!(!article.contains("<a data-level="));
    }

    #[test]
    fn moved_manual_routes_redirect_without_entering_navigation() {
        let builder = SiteBuilder::discover().unwrap();
        let site = tempfile::tempdir().unwrap();
        let mut alias_count = 0;

        for product in &builder.registry.product {
            let product_site = site.path().join(&product.id);
            for page in &product.pages {
                let directory = product_site.join(&page.route);
                fs::create_dir_all(&directory).unwrap();
                fs::write(
                    directory.join("index.html"),
                    "<!doctype html><html><body><h1>Page</h1></body></html>",
                )
                .unwrap();
            }
            let metadata = SnapshotMetadata {
                schema: SCHEMA_VERSION,
                product: &product.id,
                title: &product.title,
                channel: BuildChannel::Latest,
                snapshot_tag: None,
                git_commit: "0123456789abcdef".to_owned(),
                git_timestamp: 1,
                route: format!("products/{}/latest/", product.id),
                components: Vec::new(),
            };
            builder
                .decorate_site_pages_with_generated(
                    product,
                    &metadata,
                    &product_site,
                    BuildScope::FullSite,
                    &[],
                    false,
                )
                .unwrap();

            let navigation_routes = product_site_pages(product)
                .into_iter()
                .map(|page| page.route)
                .collect::<BTreeSet<_>>();
            for page in &product.pages {
                for alias in &page.aliases {
                    alias_count += 1;
                    assert!(alias.starts_with("manual/"), "{}:{alias}", product.id);
                    assert!(!navigation_routes.contains(alias));
                    let target = format!("{}{}", page_root_prefix(alias), page.route);
                    let redirect =
                        fs::read_to_string(product_site.join(alias).join("index.html")).unwrap();
                    assert!(redirect.contains(&format!(
                        "http-equiv=\"refresh\" content=\"0; url={target}\""
                    )));
                    assert!(redirect.contains(&format!("rel=\"canonical\" href=\"{target}\"")));
                    assert!(!redirect.contains("assets/site.css"));
                }
            }
        }

        assert_eq!(alias_count, 23);
    }

    #[test]
    fn portal_and_developer_pages_use_federated_search_and_feedback() {
        let builder = SiteBuilder::discover().unwrap();
        let mut renderer = CliTypstRenderer::new(&builder.root);
        let output = tempfile::tempdir().unwrap();
        write_test_portal(&builder, output.path(), BuildChannel::Latest, None);
        let portal = fs::read_to_string(output.path().join("index.html")).unwrap();
        assert!(portal.contains("data-search-index=\"search-index.json\""));
        assert!(portal.contains("data-search-open"));
        assert!(portal.contains("data-search-dialog"));

        builder
            .write_developer_docs(
                output.path(),
                BuildChannel::Latest,
                None,
                false,
                None,
                &mut renderer,
            )
            .unwrap();
        let hub = fs::read_to_string(output.path().join("developers/index.html")).unwrap();
        assert!(hub.contains("data-search-index=\"../search-index.json\""));
        assert!(hub.contains("issues/new?labels=documentation&amp;title="));
        assert!(hub.contains("blob/"));
        assert!(hub.contains("/docs/developers.toml"));

        let note = fs::read_to_string(
            output
                .path()
                .join("developers/architecture/gammaloop-architecture/index.html"),
        )
        .unwrap();
        assert!(note.contains("data-search-index=\"../../../search-index.json\""));
        assert!(note.contains("architecture-current.typ"));
        assert!(note.contains("issues/new?labels=documentation&amp;title="));
    }

    #[test]
    fn product_breadcrumbs_link_existing_ancestors() {
        let builder = SiteBuilder::discover().unwrap();
        let feynkit = builder
            .registry
            .product
            .iter()
            .find(|p| p.id == "feynkit")
            .unwrap();
        let generated = vec![
            SitePage::new("reference/", "Reference", "Reference"),
            SitePage::new("reference/python/", "Python API", "Reference"),
            SitePage::new(
                "reference/python/hepkit-diagram/",
                "symbolica.community.hepkit.diagram Python API",
                "Reference",
            ),
        ];
        let symbol = SitePage::new(
            "reference/python/hepkit-diagram/FeynmanDiagram/",
            "FeynmanDiagram",
            "Python API",
        );
        let crumbs = render_product_breadcrumbs(
            feynkit,
            &symbol,
            "../../../../",
            "../../../../",
            &generated,
        );
        assert_eq!(
            crumbs,
            "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\"><a href=\"../../../../\">FeynKit</a> / <a href=\"../../../../reference/\">Reference</a> / <a href=\"../../../../reference/python/\">Python API</a> / <a href=\"../../../../reference/python/hepkit-diagram/\">symbolica.community.hepkit.diagram</a> / FeynmanDiagram</nav>"
        );

        let quickstart = SitePage::new("quickstart/python/", "Python quickstart", "Start here");
        let linked =
            render_product_breadcrumbs(feynkit, &quickstart, "../../", "../../", &generated);
        assert_eq!(
            linked,
            "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\"><a href=\"../../\">FeynKit</a> / <a href=\"../../quickstart/\">Generate your first FeynKit diagram</a> / Python quickstart</nav>"
        );

        let guide = SitePage::new("guides/models/", "Models", "Guides");
        let fallback = render_product_breadcrumbs(feynkit, &guide, "../../", "../../", &generated);
        assert_eq!(
            fallback,
            "<nav class=\"breadcrumbs\" aria-label=\"Breadcrumb\"><a href=\"../../\">FeynKit</a> / Guides / Models</nav>"
        );
    }
}
