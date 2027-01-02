//! Self-contained interactive HTML viewer, multi-diagram gallery, and live layout
//! trajectory player for Linnest SVGs.
//!
//! Works with SVGs emitted by either the native `linnest::svg` renderer or Typst's
//! `linnest` package (`--input linnest-identity-targets=true`). Produces a single
//! zero-dependency, iframe-safe HTML5 document with:
//! - Side-by-side **Both** comparison (`Strip | Annulus | Both`) with linked edge hover.
//! - Interactive **Expand** modal with wheel-zoom, drag-pan, `←`/`→` card stepping,
//!   and DOM reparenting (zero duplicate SVG `<defs>` IDs).
//! - Actionable tag filtering, shareable `#card/view` URL hashes, `localStorage`
//!   light/dark theme persistence, structured metadata chips, and SVG copy/download.
//! - Optional embedded **`LayoutTrace` playback** (Play / Pause / Step / Scrubber /
//!   Speed / EC-planar → ImPrEd → Conformal wrap → Final typeset SVG).

use std::collections::BTreeSet;
use std::io;
use std::path::Path;

use std::sync::OnceLock;

use super::trace::LayoutTrace;

/// Gzipped slim `wasm32-unknown-unknown` `linnet::ImpredLayoutSession` browser kernel
/// (~125 KB), embedded on-demand only when a gallery includes a live ImPrEd trace.
pub const IMPRED_WASM_GZ: &[u8] = include_bytes!("impred_browser.wasm.gz");

fn impred_wasm_b64() -> &'static str {
    static B64: OnceLock<String> = OnceLock::new();
    B64.get_or_init(|| encode_base64(IMPRED_WASM_GZ))
}

fn compact_js(src: &str) -> String {
    let mut out = String::with_capacity(src.len());
    for line in src.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with("//") {
            continue;
        }
        out.push_str(t);
        out.push('\n');
    }
    out
}

fn gallery_js_compact() -> &'static str {
    static JS: OnceLock<String> = OnceLock::new();
    JS.get_or_init(|| compact_js(GALLERY_JS))
}

fn gallery_css_compact() -> &'static str {
    static CSS: OnceLock<String> = OnceLock::new();
    CSS.get_or_init(|| {
        let mut out = String::with_capacity(GALLERY_CSS.len());
        for line in GALLERY_CSS.lines() {
            let t = line.trim();
            if t.is_empty() {
                continue;
            }
            out.push_str(t);
            out.push('\n');
        }
        out
    })
}

fn encode_base64(bytes: &[u8]) -> String {
    const TABLE: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = if chunk.len() > 1 {
            u32::from(chunk[1])
        } else {
            0
        };
        let b2 = if chunk.len() > 2 {
            u32::from(chunk[2])
        } else {
            0
        };
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(TABLE[((n >> 18) & 63) as usize] as char);
        out.push(TABLE[((n >> 12) & 63) as usize] as char);
        out.push(if chunk.len() > 1 {
            TABLE[((n >> 6) & 63) as usize] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            TABLE[(n & 63) as usize] as char
        } else {
            '='
        });
    }
    out
}

/// Layout and chrome options for an [`HtmlGallery`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HtmlOptions {
    /// Document `<title>` and top-bar heading.
    pub title: String,
    /// Optional subtitle shown beneath the heading.
    pub subtitle: Option<String>,
    /// Default grid column count on wide viewports (clamped to `1..=4`).
    pub columns: usize,
    /// Initial dark-mode override (`None` follows `localStorage` / `prefers-color-scheme`).
    pub dark_mode: Option<bool>,
    /// Whether to show the search and section filter bar when there are multiple cards.
    pub searchable: bool,
    /// Start cards that include a [`LayoutTrace`] directly in live playback mode.
    pub autoplay_trace: bool,
    /// Render a bare single-diagram view (no gallery card header, borders, or view switcher).
    pub bare: bool,
    /// Start live ImPrEd directly in the canonical conformal annulus projection (when available).
    pub start_annulus: bool,
    /// Smoothly animate the conformal strip-to-annulus roll (`0 -> 1`).
    pub animate_annulus: bool,
    /// Optional external URL for the gzipped ImPrEd WASM kernel (avoids inlining
    /// ~171 KB base64 in notebook `srcdoc` iframes; falls back to inline base64 when `None`).
    pub wasm_url: Option<String>,
}

impl Default for HtmlOptions {
    fn default() -> Self {
        Self {
            title: "Linnest Diagrams".to_owned(),
            subtitle: None,
            columns: 2,
            dark_mode: None,
            searchable: true,
            autoplay_trace: false,
            bare: false,
            start_annulus: false,
            animate_annulus: false,
            wasm_url: None,
        }
    }
}

/// One renderable SVG view inside an [`HtmlCard`] (e.g., `"Strip"` or `"Annulus"`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HtmlView {
    pub label: String,
    pub svg: String,
}

impl HtmlView {
    #[must_use]
    pub fn new(label: impl Into<String>, svg: impl Into<String>) -> Self {
        Self {
            label: label.into(),
            svg: svg.into(),
        }
    }
}

/// One diagram card inside an [`HtmlGallery`].
#[derive(Clone, Debug, PartialEq)]
pub struct HtmlCard {
    /// Stable identifier used in DOM `id` and `#id/view` deep links.
    pub id: String,
    /// Display title for the card header.
    pub title: String,
    /// Optional grouping section (e.g., folder path or `"Physical cuts"`).
    pub section: Option<String>,
    /// Optional monospace subtitle (e.g., topology ID, cut summary, or file path).
    pub subtitle: Option<String>,
    /// Optional clickable filter tag pills (e.g., cut edge IDs `e3`, `e5`).
    pub tags: Vec<String>,
    /// One or more SVG views for this card; multiple views render as switchable tabs + `Both`.
    pub views: Vec<HtmlView>,
    /// Optional recorded solver trajectory enabling live Play/Scrub layout playback.
    pub trace: Option<LayoutTrace>,
}

impl HtmlCard {
    /// Build a single-view card without a layout trace.
    #[must_use]
    pub fn single(id: impl Into<String>, title: impl Into<String>, svg: impl Into<String>) -> Self {
        Self {
            id: id.into(),
            title: title.into(),
            section: None,
            subtitle: None,
            tags: Vec::new(),
            views: vec![HtmlView::new("Diagram", svg)],
            trace: None,
        }
    }
}

/// A collection of [`HtmlCard`]s rendered into one self-contained HTML5 page.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HtmlGallery {
    pub options: HtmlOptions,
    pub cards: Vec<HtmlCard>,
}

impl HtmlGallery {
    #[must_use]
    pub fn new(title: impl Into<String>) -> Self {
        Self {
            options: HtmlOptions {
                title: title.into(),
                ..HtmlOptions::default()
            },
            cards: Vec::new(),
        }
    }

    pub fn push(&mut self, card: HtmlCard) {
        self.cards.push(card);
    }

    /// Render the gallery to a self-contained HTML5 string.
    #[must_use]
    pub fn render(&self) -> String {
        render_gallery(self)
    }

    /// Write the rendered HTML5 gallery to `path`.
    pub fn write_to(&self, path: &Path) -> io::Result<()> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        std::fs::write(path, self.render())
    }
}

/// Render a single diagram SVG into a standalone interactive HTML5 document.
#[must_use]
pub fn render_standalone_svg(title: &str, svg: &str) -> String {
    let mut gallery = HtmlGallery::new(title);
    gallery.options.columns = 1;
    gallery.options.searchable = false;
    gallery.push(HtmlCard::single("diagram-0", title, svg));
    gallery.render()
}

/// Render a standalone interactive live-layout playback page for a [`LayoutTrace`]
/// paired with its final typeset SVG(s).
#[must_use]
pub fn render_trace_player(
    title: &str,
    subtitle: Option<&str>,
    trace: LayoutTrace,
    views: Vec<HtmlView>,
) -> String {
    let mut gallery = HtmlGallery::new(title);
    gallery.options.subtitle = subtitle.map(str::to_owned);
    gallery.options.columns = 1;
    gallery.options.searchable = false;
    gallery.options.autoplay_trace = true;
    gallery.push(HtmlCard {
        id: "live-layout".to_owned(),
        title: title.to_owned(),
        section: None,
        subtitle: subtitle.map(str::to_owned),
        tags: Vec::new(),
        views,
        trace: Some(trace),
    });
    gallery.render()
}

/// Surface properties declared by SVGs that recolor themselves for dark mode:
/// Linnet's own drawings, standalone interactive Linnet SVGs, the Linnet
/// playground and FeynKit's themed diagrams.
const THEMED_SURFACE_MARKERS: [&str; 4] = [
    "--linnet-surface",
    "--linnet-paper",
    "--linnet-playground-surface",
    "--feynkit-surface",
];

/// Whether `svg` follows the page theme, so its stage needs the themed surface
/// rather than a fixed white canvas that would hide its dark-mode ink.
fn is_themed_svg(svg: &str) -> bool {
    THEMED_SURFACE_MARKERS
        .iter()
        .any(|marker| svg.contains(marker))
}

fn escape_html(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for ch in text.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            _ => out.push(ch),
        }
    }
    out
}

fn escape_script_json(json: &str) -> String {
    json.replace("</", "<\\/")
}

fn strip_xml_prolog(svg: &str) -> &str {
    let trimmed = svg.trim();
    if let Some(rest) = trimmed.strip_prefix("<?xml") {
        if let Some(end) = rest.find("?>") {
            return rest[end + 2..].trim_start();
        }
    }
    trimmed
}

fn strip_embedded_interactive_script(svg: &str) -> String {
    if let Some(start) = svg.rfind("<script><![CDATA[") {
        if let Some(rel_end) = svg[start..].find("]]></script>") {
            let end = start + rel_end + "]]></script>".len();
            let mut out = String::with_capacity(svg.len() - (end - start));
            out.push_str(&svg[..start]);
            out.push_str(&svg[end..]);
            return out;
        }
    }
    svg.to_owned()
}

fn decorate_svg_for_html(svg: &str) -> String {
    let clean = strip_xml_prolog(svg);
    if clean.contains("data-linnet-interactive=\"true\"") {
        return strip_embedded_interactive_script(clean);
    }
    super::Scene::interactive_svg_markup(clean).unwrap_or_else(|_| clean.to_owned())
}

/// Extract `<style ...>...</style>` blocks from an inline SVG so identical font
/// and theme stylesheets (often 700+ KB of embedded STIX WOFF2 per SVG) are
/// emitted once in `<head>` instead of repeated per view/card.
fn hoist_svg_styles(
    svg: &str,
    seen_styles: &mut BTreeSet<String>,
    hoisted_styles: &mut Vec<String>,
) -> String {
    let mut out = String::with_capacity(svg.len());
    let mut rest = svg;
    while let Some(rel_start) = rest.find("<style") {
        let after_tag = &rest[rel_start + "<style".len()..];
        let next_ch = after_tag.chars().next();
        if !matches!(next_ch, Some('>' | ' ' | '\t' | '\n' | '\r')) {
            out.push_str(&rest[..rel_start + "<style".len()]);
            rest = after_tag;
            continue;
        }
        let Some(open_end_rel) = after_tag.find('>') else {
            break;
        };
        let body_start = rel_start + "<style".len() + open_end_rel + 1;
        let Some(close_rel) = rest[body_start..].find("</style>") else {
            break;
        };
        let raw_body = rest[body_start..body_start + close_rel].trim();
        let css_body = raw_body
            .strip_prefix("<![CDATA[")
            .and_then(|s| s.strip_suffix("]]>"))
            .unwrap_or(raw_body)
            .trim();
        if !css_body.is_empty() && seen_styles.insert(css_body.to_owned()) {
            hoisted_styles.push(css_body.to_owned());
        }
        out.push_str(&rest[..rel_start]);
        rest = &rest[body_start + close_rel + "</style>".len()..];
    }
    out.push_str(rest);
    out
}

/// Render an [`HtmlGallery`] into a standalone HTML5 document.
#[must_use]
pub fn render_gallery(gallery: &HtmlGallery) -> String {
    let cols = if gallery.cards.len() <= 1 {
        1
    } else {
        gallery.options.columns.clamp(1, 4)
    };
    let theme_attr = match gallery.options.dark_mode {
        Some(true) => " data-theme=\"dark\"",
        Some(false) => " data-theme=\"light\"",
        None => "",
    };
    let autoplay_attr = if gallery.options.autoplay_trace {
        " data-autoplay-trace=\"true\""
    } else {
        ""
    };
    let bare_attr = if gallery.options.bare {
        " data-bare=\"true\""
    } else {
        ""
    };
    let start_ann_attr = if gallery.options.start_annulus {
        " data-start-annulus=\"true\""
    } else {
        ""
    };
    let animate_ann_attr = if gallery.options.animate_annulus {
        " data-animate-annulus=\"true\""
    } else {
        ""
    };

    let mut sections: Vec<String> = Vec::new();
    let mut seen_sections = BTreeSet::new();
    let mut view_labels: Vec<String> = Vec::new();
    let mut seen_views = BTreeSet::new();
    let mut has_multi_view = false;
    let mut seen_styles = BTreeSet::new();
    let mut hoisted_styles: Vec<String> = Vec::new();
    let mut decorated_views: Vec<Vec<String>> = Vec::with_capacity(gallery.cards.len());
    for card in &gallery.cards {
        if let Some(sec) = &card.section {
            if !sec.is_empty() && seen_sections.insert(sec.clone()) {
                sections.push(sec.clone());
            }
        }
        if card.views.len() > 1 {
            has_multi_view = true;
            for view in &card.views {
                if seen_views.insert(view.label.clone()) {
                    view_labels.push(view.label.clone());
                }
            }
        }
        let mut card_svgs = Vec::with_capacity(card.views.len());
        for view in &card.views {
            let decorated = decorate_svg_for_html(&view.svg);
            card_svgs.push(hoist_svg_styles(
                &decorated,
                &mut seen_styles,
                &mut hoisted_styles,
            ));
        }
        decorated_views.push(card_svgs);
    }

    let mut out = String::with_capacity(24_576 + gallery.cards.len() * 4096);
    out.push_str("<!doctype html>\n<html lang=\"en\"");
    out.push_str(theme_attr);
    out.push_str(autoplay_attr);
    out.push_str(bare_attr);
    out.push_str(start_ann_attr);
    out.push_str(animate_ann_attr);
    out.push_str(">\n<head>\n<meta charset=\"utf-8\">\n");
    out.push_str("<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n");
    out.push_str("<title>");
    out.push_str(&escape_html(&gallery.options.title));
    out.push_str("</title>\n<style>\n");
    out.push_str(gallery_css_compact());
    out.push_str("\n</style>\n");
    for css in &hoisted_styles {
        out.push_str("<style data-linnest-hoisted=\"1\">\n");
        out.push_str(css);
        out.push_str("\n</style>\n");
    }
    out.push_str("</head>\n<body>\n");

    // Top chrome bar.
    out.push_str(
        "<header class=\"topbar\">\n<div class=\"topbar-main\">\n<div class=\"brand\">\n<h1>",
    );
    out.push_str(&escape_html(&gallery.options.title));
    out.push_str("</h1>\n");
    if let Some(sub) = &gallery.options.subtitle {
        out.push_str("<p class=\"brand-sub\">");
        out.push_str(&escape_html(sub));
        out.push_str("</p>\n");
    }
    out.push_str("</div>\n<div class=\"controls\">\n");
    if gallery.options.searchable && gallery.cards.len() > 1 {
        out.push_str("<input id=\"linnest-search\" class=\"search\" type=\"search\" placeholder=\"Filter diagrams, cuts, tags... (/)\" aria-label=\"Filter diagrams\">\n");
    }
    if has_multi_view {
        out.push_str("<div class=\"btn-group\" role=\"group\" aria-label=\"Switch all views\">\n");
        for (i, label) in view_labels.iter().enumerate() {
            let active = if i == 0 { " is-active" } else { "" };
            out.push_str("<button type=\"button\" class=\"btn global-view");
            out.push_str(active);
            out.push_str("\" data-global-view=\"");
            out.push_str(&escape_html(label));
            out.push_str("\">");
            out.push_str(&escape_html(label));
            out.push_str("</button>\n");
        }
        out.push_str("<button type=\"button\" class=\"btn global-view\" data-global-view=\"__both__\">Both</button>\n");
        out.push_str("</div>\n");
    }
    if gallery.cards.len() > 1 {
        out.push_str("<div class=\"btn-group\" role=\"group\" aria-label=\"Grid columns\">\n");
        for c in 1..=3 {
            let active = if c == cols { " is-active" } else { "" };
            out.push_str(&format!(
                "<button type=\"button\" class=\"btn col-btn{active}\" data-cols=\"{c}\">{c} col</button>\n"
            ));
        }
        out.push_str("</div>\n");
    }
    out.push_str("<button type=\"button\" id=\"linnest-theme\" class=\"btn\" title=\"Toggle light/dark theme (t)\" aria-label=\"Toggle dark theme\">Theme</button>\n");
    out.push_str("</div>\n</div>\n");

    if sections.len() > 1 && gallery.options.searchable {
        out.push_str("<nav class=\"section-bar\" aria-label=\"Sections\">\n");
        out.push_str("<button type=\"button\" class=\"pill is-active\" data-section=\"\">All (");
        out.push_str(&gallery.cards.len().to_string());
        out.push_str(")</button>\n");
        for sec in &sections {
            let count = gallery
                .cards
                .iter()
                .filter(|c| c.section.as_deref() == Some(sec.as_str()))
                .count();
            out.push_str("<button type=\"button\" class=\"pill\" data-section=\"");
            out.push_str(&escape_html(sec));
            out.push_str("\">");
            out.push_str(&escape_html(sec));
            out.push_str(&format!(" ({count})</button>\n"));
        }
        out.push_str("<span id=\"linnest-active-tag\" class=\"active-tag-chip\" hidden></span>\n");
        out.push_str("</nav>\n");
    }
    out.push_str("</header>\n");

    // Card grid.
    out.push_str(&format!(
        "<main class=\"grid\" id=\"linnest-grid\" style=\"--cols:{cols}\">\n"
    ));
    for (idx, card) in gallery.cards.iter().enumerate() {
        let mut search_blob = String::new();
        search_blob.push_str(&card.title);
        if let Some(sec) = &card.section {
            search_blob.push(' ');
            search_blob.push_str(sec);
        }
        if let Some(sub) = &card.subtitle {
            search_blob.push(' ');
            search_blob.push_str(sub);
        }
        for tag in &card.tags {
            search_blob.push(' ');
            search_blob.push_str(tag);
        }
        let sec_attr = card.section.as_deref().unwrap_or("");
        let tags_attr = card
            .tags
            .iter()
            .map(|t| t.to_lowercase())
            .collect::<Vec<_>>()
            .join(",");
        let has_trace = card.trace.is_some();
        out.push_str("<article class=\"card\" id=\"card-");
        out.push_str(&escape_html(&card.id));
        out.push_str("\" data-card-id=\"");
        out.push_str(&escape_html(&card.id));
        out.push_str("\" data-section=\"");
        out.push_str(&escape_html(sec_attr));
        out.push_str("\" data-tags=\"");
        out.push_str(&escape_html(&tags_attr));
        out.push_str("\" data-search=\"");
        out.push_str(&escape_html(&search_blob.to_lowercase()));
        out.push_str("\">\n<div class=\"card-head\">\n<div class=\"card-titles\">\n<div class=\"card-title-row\">\n");
        if let Some(sec) = &card.section {
            if !sec.is_empty() {
                out.push_str("<span class=\"sec-badge\">");
                out.push_str(&escape_html(sec));
                out.push_str("</span>");
            }
        }
        out.push_str("<h2>");
        out.push_str(&escape_html(&card.title));
        out.push_str("</h2>\n<span class=\"card-idx\">#");
        out.push_str(&(idx + 1).to_string());
        out.push_str("</span>\n</div>\n");
        if let Some(sub) = &card.subtitle {
            out.push_str("<div class=\"card-sub\">");
            out.push_str(&escape_html(sub));
            out.push_str("</div>\n");
        }
        out.push_str("</div>\n<div class=\"card-actions\">\n");
        if card.views.len() > 1 {
            out.push_str("<div class=\"btn-group\" role=\"tablist\">\n");
            for (v_idx, view) in card.views.iter().enumerate() {
                let active = if v_idx == 0 { " is-active" } else { "" };
                out.push_str("<button type=\"button\" role=\"tab\" class=\"btn view-tab");
                out.push_str(active);
                out.push_str("\" data-view-label=\"");
                out.push_str(&escape_html(&view.label));
                out.push_str("\">");
                out.push_str(&escape_html(&view.label));
                out.push_str("</button>\n");
            }
            out.push_str("<button type=\"button\" role=\"tab\" class=\"btn view-tab\" data-view-label=\"__both__\">Both</button>\n");
            out.push_str("</div>\n");
        }
        if has_trace {
            let active = if gallery.options.autoplay_trace {
                " is-active"
            } else {
                ""
            };
            out.push_str(&format!(
                "<button type=\"button\" class=\"btn trace-toggle{active}\" title=\"Watch ImPrEd &amp; annulus layout settle live\">▶ Layout</button>\n"
            ));
        }
        out.push_str("<button type=\"button\" class=\"btn copy-svg-btn\" title=\"Copy active SVG to clipboard\">Copy</button>\n");
        out.push_str("<button type=\"button\" class=\"btn dl-svg-btn\" title=\"Download active SVG\">SVG</button>\n");
        out.push_str("<button type=\"button\" class=\"btn expand-btn\" title=\"Expand with pan/zoom (←/→ to browse)\">Expand</button>\n");
        out.push_str("</div>\n</div>\n");

        if !card.tags.is_empty() {
            out.push_str("<div class=\"tag-row\">");
            for tag in &card.tags {
                out.push_str("<button type=\"button\" class=\"tag\" data-tag=\"");
                out.push_str(&escape_html(&tag.to_lowercase()));
                out.push_str("\" title=\"Filter by tag ");
                out.push_str(&escape_html(tag));
                out.push_str("\">");
                out.push_str(&escape_html(tag));
                out.push_str("</button>");
            }
            out.push_str("</div>\n");
        }

        out.push_str("<div class=\"stage-frame\">\n");
        // Embedded live layout trace player (when trace is present).
        let start_live = gallery.options.autoplay_trace || gallery.options.bare;
        if let Some(trace) = &card.trace {
            let hidden = if start_live { "" } else { " hidden" };
            let json = serde_json::to_string(trace).unwrap_or_else(|_| "{}".to_owned());
            out.push_str(&format!(
                "<div class=\"trace-panel\"{hidden}>\n\
                 <div class=\"trace-bar\">\n\
                   <div class=\"btn-group trace-playback\">\n\
                     <button type=\"button\" class=\"btn trace-play\">Pause</button>\n\
                     <button type=\"button\" class=\"btn trace-prev\" title=\"Previous frame\">⟨</button>\n\
                     <button type=\"button\" class=\"btn trace-next\" title=\"Next frame\">⟩</button>\n\
                     <button type=\"button\" class=\"btn trace-replay\" title=\"Restart from EC-planar seed\">↺</button>\n\
                   </div>\n\
                   <input type=\"range\" class=\"trace-scrub trace-playback\" min=\"0\" max=\"{}\" value=\"0\" aria-label=\"Layout iteration scrubber\">\n\
                   <div class=\"btn-group trace-playback\" role=\"group\" aria-label=\"Playback speed\">\n\
                     <button type=\"button\" class=\"btn trace-speed\" data-speed=\"0.5\">0.5×</button>\n\
                     <button type=\"button\" class=\"btn trace-speed is-active\" data-speed=\"1\">1×</button>\n\
                     <button type=\"button\" class=\"btn trace-speed\" data-speed=\"2\">2×</button>\n\
                   </div>\n\
                   <button type=\"button\" class=\"btn trace-proj\" title=\"Toggle flat Strip vs Conformal Annulus view\" hidden>Annulus</button>\n\
                   <button type=\"button\" class=\"btn trace-fit\" title=\"Recenter &amp; fit view (keeps pins)\">Fit</button>\n\
                   <button type=\"button\" class=\"btn trace-unpin\" title=\"Clear all vertex pins\" hidden>Unpin</button>\n\
                   <button type=\"button\" class=\"btn trace-reset\" title=\"Reset layout &amp; clear pins\">Reset</button>\n\
                   <span class=\"trace-phase\">ImPrEd</span>\n\
                   <span class=\"trace-status\">ready</span>\n\
                 </div>\n\
                 <div class=\"trace-stage\">\n\
                   <svg class=\"trace-svg\" viewBox=\"0 0 640 340\" role=\"img\" aria-label=\"Live interactive layout\"></svg>\n\
                   <span class=\"trace-hint\">Click to select · Drag ≥4px for ImPrEd · dbl-click vertex to pin</span>\n\
                 </div>\n\
                 <script type=\"application/json\" class=\"trace-data\">{}</script>\n\
                 </div>\n",
                trace.frames.len().saturating_sub(1),
                escape_script_json(&json),
            ));
        }

        let stage_hidden = if has_trace && start_live {
            " hidden"
        } else {
            ""
        };
        out.push_str(&format!("<div class=\"stage-slot\"{stage_hidden}>\n"));
        out.push_str("<div class=\"stage-wrap\">\n");
        for (v_idx, view) in card.views.iter().enumerate() {
            let hidden = if v_idx == 0 { "" } else { " hidden" };
            let surface_cls = if is_themed_svg(&view.svg) {
                " is-themed"
            } else {
                ""
            };
            out.push_str(&format!(
                "<div class=\"stage{surface_cls}\" data-view-idx=\"{v_idx}\" data-view-label=\"{}\"{hidden}>\n",
                escape_html(&view.label)
            ));
            if card.views.len() > 1 {
                out.push_str(&format!(
                    "<span class=\"stage-caption\">{}</span>\n",
                    escape_html(&view.label)
                ));
            }
            out.push_str(&decorated_views[idx][v_idx]);
            out.push_str("\n</div>\n");
        }
        out.push_str(
            "</div>\n\
             </div>\n\
             <div class=\"bare-corner\" hidden>\n\
               <button type=\"button\" class=\"bare-btn bare-anim-toggle\" title=\"Play / pause conformal annulus wrap\" hidden>⏸</button>\n\
               <input type=\"range\" class=\"bare-anim-scrub\" min=\"0\" max=\"1000\" value=\"0\" title=\"Strip ↔ Annulus wrap\" hidden>\n\
               <button type=\"button\" class=\"bare-btn bare-reset-btn\" title=\"Reset layout\" hidden>Reset</button>\n\
             </div>\n\
             <div class=\"sel-bar\" hidden>\n\
               <span class=\"sel-count\"></span>\n\
               <div class=\"sel-chips\"></div>\n\
               <div class=\"cut-seg\" hidden>\n\
                 <button type=\"button\" class=\"btn cut-seg-btn is-l\" data-cut-part=\"L\" title=\"Select L-side subgraph\">L</button>\n\
                 <button type=\"button\" class=\"btn cut-seg-btn is-c\" data-cut-part=\"C\" title=\"Select cut edges\">Cut</button>\n\
                 <button type=\"button\" class=\"btn cut-seg-btn is-r\" data-cut-part=\"R\" title=\"Select R-side subgraph\">R</button>\n\
               </div>\n\
               <div class=\"sel-actions\">\n\
                 <button type=\"button\" class=\"btn sel-cut-btn\" title=\"Cut diagram along selected edges &amp; partition L/R\">✂ Cut</button>\n\
                 <button type=\"button\" class=\"btn sel-grow-btn\" title=\"Grow subgraph by 1 hop\">+1 hop</button>\n\
                 <button type=\"button\" class=\"btn sel-invert-btn\" title=\"Invert edge selection\">Invert</button>\n\
                 <button type=\"button\" class=\"btn sel-pin-btn\" title=\"Pin vertices in selected subgraph (live ImPrEd)\" hidden>Pin sel</button>\n\
                 <button type=\"button\" class=\"btn sel-focus-btn\" title=\"Dim unrelated geometry\">Focus</button>\n\
                 <button type=\"button\" class=\"btn sel-copy-btn\" title=\"Copy Python snippet for selection/cut\">Copy Py</button>\n\
                 <button type=\"button\" class=\"btn sel-clear-btn\" title=\"Clear selection (Esc)\">×</button>\n\
               </div>\n\
             </div>\n\
             </div>\n\
             <div class=\"inspector-row is-idle\">\n\
             <div class=\"inspector\" aria-live=\"polite\">Hover to inspect · Click to select · Drag for live ImPrEd</div>\n\
             <button type=\"button\" class=\"btn copy-meta-btn\" title=\"Copy inspector summary\">Copy</button>\n\
             </div>\n",
        );
        out.push_str("</article>\n");
    }
    out.push_str("</main>\n");

    // Full-screen interactive browser modal (reparents live .stage-wrap, zero ID clones).
    out.push_str(
        "<dialog id=\"linnest-modal\" class=\"modal\">\n\
         <div class=\"modal-bar\">\n\
           <div class=\"modal-left\">\n\
             <div class=\"btn-group\">\n\
               <button type=\"button\" id=\"linnest-modal-prev\" class=\"btn\" title=\"Previous card (←)\">←</button>\n\
               <button type=\"button\" id=\"linnest-modal-next\" class=\"btn\" title=\"Next card (→)\">→</button>\n\
             </div>\n\
             <span id=\"linnest-modal-counter\" class=\"modal-counter\"></span>\n\
             <span id=\"linnest-modal-title\" class=\"modal-title\"></span>\n\
           </div>\n\
           <div class=\"modal-right\">\n\
             <div id=\"linnest-modal-views\" class=\"btn-group\"></div>\n\
             <div class=\"btn-group\">\n\
               <button type=\"button\" id=\"linnest-zoom-out\" class=\"btn\" title=\"Zoom out (-)\">−</button>\n\
               <button type=\"button\" id=\"linnest-zoom-fit\" class=\"btn\" title=\"Reset pan &amp; zoom (0)\">100%</button>\n\
               <button type=\"button\" id=\"linnest-zoom-in\" class=\"btn\" title=\"Zoom in (+)\">+</button>\n\
             </div>\n\
             <button type=\"button\" id=\"linnest-modal-close\" class=\"btn\">Close (Esc)</button>\n\
           </div>\n\
         </div>\n\
         <div id=\"linnest-modal-host\" class=\"modal-host\"></div>\n\
         <div class=\"inspector-row is-idle\">\n\
           <div id=\"linnest-modal-inspector\" class=\"inspector\">Scroll to zoom, drag to pan, ←/→ to browse</div>\n\
           <button type=\"button\" id=\"linnest-modal-copy-meta\" class=\"btn copy-meta-btn\">Copy</button>\n\
         </div>\n\
         </dialog>\n",
    );

    let needs_impred_wasm = gallery.cards.iter().any(|c| {
        c.trace
            .as_ref()
            .and_then(|t| t.impred_state.as_ref())
            .is_some()
    });
    if needs_impred_wasm {
        if let Some(url) = &gallery.options.wasm_url {
            out.push_str(
                "<script id=\"linnest-impred-wasm\" type=\"application/wasm+gzip\" data-src=\"",
            );
            out.push_str(&escape_html(url));
            out.push_str("\"></script>\n");
        } else {
            out.push_str(
                "<script id=\"linnest-impred-wasm\" type=\"application/wasm+gzip+base64\">",
            );
            out.push_str(impred_wasm_b64());
            out.push_str("</script>\n");
        }
    }

    out.push_str("<script>\n");
    out.push_str(gallery_js_compact());
    out.push_str("\n</script>\n</body>\n</html>\n");
    out
}

const GALLERY_CSS: &str = r##":root {
  --bg: #ffffff;
  --fg: #302c35;
  --muted: #6b6572;
  --card: #ffffff;
  --stage: #ffffff;
  --border: color-mix(in srgb, #302c35 14%, transparent);
  --accent: #c18a18;
  --accent-soft: color-mix(in srgb, #c18a18 13%, transparent);
  --panel-bg: #fffdf9;
  --panel-ink: #302c35;
  --radius: 8px;
  --font-sans: system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  --font-mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  --linnet-ink: #000000;
  --feynkit-ink: #3d2645;
  --linnet-cut: #dc2626;
  --linnet-seam: #2563eb;
  --linnet-surface: #ffffff;
  --linnet-grid: #e4e4e7;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #1c2025;
    --fg: #f5eff8;
    --muted: #b4bdc9;
    --card: #1c2025;
    --stage: #1c2025;
    --border: color-mix(in srgb, #f5eff8 16%, transparent);
    --accent: #ffd166;
    --accent-soft: color-mix(in srgb, #ffd166 16%, transparent);
    --panel-bg: #25212b;
    --panel-ink: #f5eff8;
    --linnet-ink: #e6ebf1;
    --feynkit-ink: #f5eff8;
    --linnet-cut: #f87171;
    --linnet-seam: #60a5fa;
    --linnet-surface: #1c2025;
    --linnet-grid: #3f3f46;
  }
}
:root[data-theme="dark"] {
  --bg: #1c2025;
  --fg: #f5eff8;
  --muted: #b4bdc9;
  --card: #1c2025;
  --stage: #1c2025;
  --border: color-mix(in srgb, #f5eff8 16%, transparent);
  --accent: #ffd166;
  --accent-soft: color-mix(in srgb, #ffd166 16%, transparent);
  --panel-bg: #25212b;
  --panel-ink: #f5eff8;
  --linnet-ink: #e6ebf1;
  --feynkit-ink: #f5eff8;
  --linnet-cut: #f87171;
  --linnet-seam: #60a5fa;
  --linnet-surface: #1c2025;
  --linnet-grid: #3f3f46;
}
:root[data-embedded="true"] body { background: transparent; }
:root[data-embedded="true"] #linnest-theme { display: none; }
:root[data-embedded="true"][data-compact-gallery="true"] .topbar { display: none; }
:root[data-embedded="true"] .topbar { padding: 6px 2px; background: transparent; backdrop-filter: none; }
:root[data-embedded="true"] .grid { margin: 0 auto; padding: 2px 0 8px; gap: 14px; }
:root[data-embedded="true"] .card { border: none; background: transparent; padding: 0; gap: 6px; border-radius: 0; }
:root[data-embedded="true"] .sec-badge,
:root[data-embedded="true"] .card-idx,
:root[data-embedded="true"] .card-sub { display: none; }
:root[data-embedded="true"] .tag-row:not(:has(.is-cut-action)) { display: none; }
:root[data-embedded="true"] .tag-row .tag:not(.is-cut-action) { display: none; }
:root[data-embedded="true"] .stage-wrap,
:root[data-embedded="true"] .trace-stage { border-color: color-mix(in srgb, var(--fg) 12%, transparent); padding: 6px; min-height: 220px; }
/* Info lives in the anchored MathML popover; controls float in .sel-bar with zero layout shift. */
.inspector-row { display: none !important; }
/* Bare single-diagram mode (live=True / animate=True): zero gallery chrome, zero extra buttons. */
:root[data-bare="true"] .topbar,
:root[data-bare="true"] .card-head,
:root[data-bare="true"] .tag-row,
:root[data-bare="true"] .trace-bar,
:root[data-bare="true"] .trace-hint { display: none !important; }
:root[data-bare="true"] .grid { padding: 0 !important; gap: 0 !important; max-width: none !important; }
:root[data-bare="true"] .card { background: transparent !important; border: none !important; box-shadow: none !important; padding: 0 !important; gap: 0 !important; border-radius: 0 !important; }
:root[data-bare="true"] .trace-panel { border: none !important; border-radius: 0 !important; background: transparent !important; }
:root[data-bare="true"] .stage-wrap { border: none !important; border-radius: 0 !important; padding: 0 !important; min-height: 220px; }
:root[data-bare="true"] .trace-stage { border: none !important; border-radius: 0 !important; background: transparent !important; padding: 0 !important; min-height: 220px; }
/* Bare mode drops the canvas only where the visible SVG follows the page theme;
   plain and explicitly themed SVGs keep the surface their ink was drawn for. */
:root[data-bare="true"] .stage-wrap:not(.is-compare):has(.stage.is-themed:not([hidden]) > svg:not([data-theme])),
:root[data-bare="true"] .stage-wrap.is-compare .stage.is-themed:has(> svg:not([data-theme])) { background: transparent !important; }
.bare-corner[hidden] { display: none; }
.bare-corner {
  position: absolute;
  top: 6px;
  right: 8px;
  z-index: 8;
  display: inline-flex;
  align-items: center;
  gap: 5px;
  padding: 2px 6px;
  border-radius: 999px;
  border: 1px solid color-mix(in srgb, var(--fg) 16%, transparent);
  background: color-mix(in srgb, var(--panel-bg) 92%, transparent);
  color: var(--muted);
  font: 11px/1 var(--font-sans);
  opacity: 0;
  transition: opacity 150ms ease;
}
.stage-frame:hover .bare-corner,
.bare-corner:focus-within,
.bare-corner.is-visible { opacity: 0.92; }
.bare-corner.is-anim { opacity: 0.55; }
.stage-frame:hover .bare-corner.is-anim,
.bare-corner.is-anim:focus-within { opacity: 0.96; }
.bare-btn[hidden], .bare-anim-scrub[hidden] { display: none; }
.bare-btn {
  appearance: none;
  border: none;
  background: transparent;
  color: var(--fg);
  font: 500 11px/1 var(--font-sans);
  padding: 2px 4px;
  cursor: pointer;
}
.bare-btn:hover { color: var(--accent); }
.bare-anim-scrub {
  width: 74px;
  height: 14px;
  accent-color: var(--accent);
  cursor: pointer;
  outline: none;
}
#linnest-popover[hidden] { display: none; }
#linnest-popover {
  position: fixed;
  z-index: 60;
  pointer-events: none;
  box-sizing: border-box;
  width: max-content;
  max-width: min(340px, calc(100vw - 16px));
  max-height: calc(100vh - 16px);
  overflow-y: auto;
  padding: 5px 8px;
  border: 1px solid color-mix(in srgb, var(--accent) 60%, transparent);
  border-radius: 7px;
  background: color-mix(in srgb, var(--panel-bg) 97%, transparent);
  backdrop-filter: blur(6px);
  color: var(--panel-ink);
  font: 11.5px/1.3 var(--font-sans);
  box-shadow: 0 2px 10px #00000018;
}
#linnest-popover[data-pinned] { pointer-events: auto; }
#linnest-popover .linnet-inspector-header { display: flex; flex-wrap: wrap; align-items: center; gap: 4px 6px; font-size: 11.5px; }
#linnest-popover .linnet-inspector-header math { font-size: 12px; line-height: 1; }
#linnest-popover .linnet-inspector-id { display: inline-flex; align-items: center; padding: 1px 5px; border-radius: 4px; background: color-mix(in srgb, var(--accent) 16%, transparent); color: var(--accent); font: 700 10.5px/1.2 var(--font-mono); }
#linnest-popover .linnet-inspector-chip { display: inline-flex; align-items: center; box-sizing: border-box; min-width: 0; max-width: 100%; overflow-wrap: anywhere; white-space: normal; padding: 0 5px; min-height: 18px; border-radius: 999px; background: var(--card); border: 1px solid var(--border); font-weight: 600; font-size: 11px; }
#linnest-popover .linnet-inspector-badge { display: inline-flex; align-items: center; box-sizing: border-box; min-width: 0; max-width: 100%; overflow-wrap: anywhere; white-space: normal; padding: 2px 4px; min-height: 16px; border-radius: 4px; font: 700 9px/1.1 var(--font-mono); background: color-mix(in srgb, #2563eb 12%, transparent); color: #2563eb; border: 1px solid color-mix(in srgb, #2563eb 28%, transparent); }
#linnest-popover .linnet-inspector-details { display: flex; flex-wrap: wrap; align-items: center; gap: 2px 8px; margin-top: 2px; font-size: 10.5px; color: color-mix(in srgb, var(--panel-ink) 74%, var(--panel-bg)); }
#linnest-popover .linnet-inspector-details math { font-size: 11px; line-height: 1; }
#linnest-popover .linnet-inspector-properties { display: grid; grid-template-columns: max-content minmax(0, 1fr); gap: 2px 10px; margin: 4px 0 0; font-size: 10.5px; }
#linnest-popover .linnet-inspector-properties dt { color: color-mix(in srgb, var(--panel-ink) 74%, var(--panel-bg)); }
#linnest-popover .linnet-inspector-properties dd { margin: 0; white-space: pre-wrap; overflow-wrap: anywhere; }
/* Pinning a card adds its badge, its close button and the expanded rows, as in interactive.css. */
#linnest-popover .linnet-inspector-pinned { color: color-mix(in srgb, var(--panel-ink) 74%, var(--panel-bg)); font-size: 10.5px; }
#linnest-popover .linnet-inspector-close { margin-left: auto; border: 0; padding: 0 2px 0 6px; background: transparent; color: color-mix(in srgb, var(--panel-ink) 74%, var(--panel-bg)); cursor: pointer; font: 13px/1 var(--font-sans); }
#linnest-popover .linnet-inspector-close:hover { color: var(--accent); }
#linnest-popover .linnet-inspector-close:focus-visible { outline: 2px solid var(--accent); outline-offset: 1px; }
#linnest-popover .linnet-inspector-expanded { margin-top: 5px; padding-top: 5px; border-top: 1px solid var(--border); }
#linnest-popover .linnet-inspector-expanded dd { font-family: var(--font-mono); font-size: 10px; user-select: text; -webkit-user-select: text; }
#linnest-popover .linnet-inspector-more { margin-top: 3px; font-size: 9.5px; color: color-mix(in srgb, var(--panel-ink) 74%, var(--panel-bg)); }
.trace-panel.is-live-only .trace-playback { display: none !important; }
* { box-sizing: border-box; }
body {
  margin: 0;
  background: var(--bg);
  color: var(--fg);
  font-family: var(--font-sans);
  line-height: 1.45;
}
.topbar {
  position: sticky;
  top: 0;
  z-index: 20;
  background: color-mix(in srgb, var(--card) 92%, transparent);
  backdrop-filter: blur(8px);
  border-bottom: 1px solid var(--border);
  padding: 10px 18px;
}
.topbar-main {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  justify-content: space-between;
  gap: 10px;
  max-width: 1600px;
  margin: 0 auto;
}
.brand h1 { margin: 0; font-size: 15.5px; font-weight: 650; }
.brand-sub { margin: 2px 0 0; font-size: 11.5px; color: var(--muted); }
.controls { display: flex; flex-wrap: wrap; align-items: center; gap: 7px; }
.search {
  min-width: 210px;
  padding: 5px 9px;
  border-radius: 7px;
  border: 1px solid var(--border);
  background: var(--bg);
  color: var(--fg);
  font-size: 12px;
}
.btn-group {
  display: inline-flex;
  border: 1px solid var(--border);
  border-radius: 7px;
  overflow: hidden;
}
.btn-group .btn { border: none; border-radius: 0; border-right: 1px solid var(--border); }
.btn-group .btn:last-child { border-right: none; }
.btn {
  appearance: none;
  background: var(--card);
  color: var(--fg);
  border: 1px solid var(--border);
  border-radius: 7px;
  padding: 4px 9px;
  font-size: 11.5px;
  font-weight: 500;
  cursor: pointer;
  white-space: nowrap;
}
.btn:hover { background: var(--accent-soft); }
.btn.is-active { background: var(--accent); color: #ffffff; border-color: var(--accent); }
.section-bar {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 6px;
  max-width: 1600px;
  margin: 9px auto 0;
}
.pill {
  appearance: none;
  border: 1px solid var(--border);
  background: var(--bg);
  color: var(--muted);
  border-radius: 999px;
  padding: 3px 10px;
  font-size: 11px;
  cursor: pointer;
}
.pill.is-active { background: var(--accent-soft); color: var(--accent); border-color: var(--accent); font-weight: 600; }
.active-tag-chip {
  font-size: 11px;
  font-family: var(--font-mono);
  padding: 2px 8px;
  border-radius: 999px;
  background: #fef2f2;
  color: #dc2626;
  border: 1px solid #fecaca;
  cursor: pointer;
}
.grid {
  display: grid;
  grid-template-columns: repeat(var(--cols, 2), minmax(0, 1fr));
  gap: 14px;
  max-width: 1600px;
  margin: 14px auto 24px;
  padding: 0 18px;
}
@media (max-width: 820px) { .grid { grid-template-columns: 1fr !important; } }
.card {
  background: var(--card);
  border: 1px solid var(--border);
  border-radius: var(--radius);
  padding: 13px;
  display: flex;
  flex-direction: column;
  gap: 9px;
  min-width: 0;
  max-width: 100%;
  overflow: hidden;
}
.card[hidden] { display: none; }
.card-head { display: flex; flex-wrap: wrap; justify-content: space-between; align-items: flex-start; gap: 8px; }
.card-title-row { display: flex; align-items: center; gap: 6px; flex-wrap: wrap; }
.card-titles h2 { margin: 0; font-size: 13.5px; font-weight: 600; }
.card-idx { font-size: 11px; color: var(--muted); font-family: var(--font-mono); }
.sec-badge {
  font-size: 10.5px;
  font-weight: 600;
  padding: 1px 7px;
  border-radius: 999px;
  background: var(--accent-soft);
  color: var(--accent);
}
.card-sub { margin-top: 2px; font-size: 11px; color: var(--muted); font-family: var(--font-mono); }
.card-actions { display: flex; flex-wrap: wrap; align-items: center; gap: 4px; }
.card-actions .btn { padding: 3px 7px; font-size: 11px; }
.tag-row { display: flex; flex-wrap: wrap; gap: 5px; }
.tag {
  appearance: none;
  font-size: 10.5px;
  font-family: var(--font-mono);
  padding: 1px 7px;
  border-radius: 5px;
  background: var(--bg);
  border: 1px solid var(--border);
  color: var(--muted);
  cursor: pointer;
}
.tag:hover { border-color: var(--accent); color: var(--accent); }
.tag.is-active { background: var(--accent); color: #ffffff; border-color: var(--accent); }
.stage-frame { position: relative; }
.stage-slot { position: relative; }
.stage-slot[hidden] { display: none; }
.stage-wrap {
  background: #ffffff;
  color: #0f172a;
  border: 1px solid var(--border);
  border-radius: calc(var(--radius) - 2px);
  padding: 10px;
  min-height: 220px;
  display: flex;
  align-items: center;
  justify-content: center;
  gap: 10px;
  overflow: hidden;
}
/* The canvas follows the visible view: themed SVGs take the page surface,
   plain SVGs keep white, and an SVG pinned by its own data-theme keeps the
   surface of that theme whatever the page theme is. */
.stage-wrap:not(.is-compare):has(.stage.is-themed:not([hidden]) > svg:not([data-theme])) {
  background: var(--linnet-surface);
  color: var(--linnet-ink);
}
.stage-wrap:not(.is-compare):has(.stage:not([hidden]) > svg[data-theme="light"]) {
  background: #ffffff;
  color: #0f172a;
}
.stage-wrap:not(.is-compare):has(.stage:not([hidden]) > svg[data-theme="dark"]) {
  background: #1c2025;
  color: #e6ebf1;
}
/* Embedded themed SVGs paint vertex fills and label halos with the stage surface. */
.stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg):not([data-theme]) {
  --feynkit-surface: var(--linnet-surface);
  --linnet-playground-surface: var(--linnet-surface);
}
.stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg)[data-theme="light"] {
  --feynkit-surface: #ffffff;
  --linnet-playground-surface: #ffffff;
}
.stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg)[data-theme="dark"] {
  --feynkit-surface: #1c2025;
  --linnet-playground-surface: #1c2025;
}
/* Gallery-injected fills (punctures, halos) read --linnet-surface; pin it for
   SVGs that pin their own theme. */
.stage > svg[data-theme="light"] { --linnet-surface: #ffffff; }
.stage > svg[data-theme="dark"] { --linnet-surface: #1c2025; }
/* The gallery Theme toggle overrides the OS scheme that standalone interactive
   Linnet SVGs follow; mirror interactive.css's tokens for the chosen theme. */
:root[data-theme="light"] .stage.is-themed svg[data-linnet-interactive]:not([data-theme]) {
  --linnet-paper: #ffffff;
  --linnet-ink: #000000;
  --linnet-neutral: #333333;
  --linnet-selection: #c18a18;
  --linnet-panel-bg: #fffdf9;
  --linnet-panel-ink: #302c35;
  --linnet-accent: #855600;
  --linnet-on-accent: #ffffff;
  --linnet-note: #1d4ed8;
}
:root[data-theme="dark"] .stage.is-themed svg[data-linnet-interactive]:not([data-theme]) {
  --linnet-paper: #1c2025;
  --linnet-ink: #e6ebf1;
  --linnet-neutral: #b4bdc9;
  --linnet-selection: #ffd166;
  --linnet-panel-bg: #25212b;
  --linnet-panel-ink: #f5eff8;
  --linnet-accent: #ffd166;
  --linnet-on-accent: #1a1920;
  --linnet-note: #a9c4ff;
}
.stage-wrap.is-compare {
  display: grid;
  grid-template-columns: repeat(2, minmax(0, 1fr));
  align-items: center;
  background: transparent;
}
/* Side by side, each view carries the canvas its own ink needs. */
.stage-wrap.is-compare .stage {
  background: #ffffff;
  color: #0f172a;
  border-radius: calc(var(--radius) - 4px);
  padding: 6px;
}
.stage-wrap.is-compare .stage.is-themed:has(> svg:not([data-theme])) {
  background: var(--linnet-surface);
  color: var(--linnet-ink);
}
.stage-wrap.is-compare .stage:has(> svg[data-theme="dark"]) {
  background: #1c2025;
  color: #e6ebf1;
}
.stage {
  position: relative;
  width: 100%;
  display: flex;
  align-items: center;
  justify-content: center;
  min-height: 200px;
}
.stage[hidden] { display: none; }
.stage-caption {
  display: none;
  position: absolute;
  top: 2px;
  left: 4px;
  font-size: 10px;
  font-weight: 600;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--muted);
  background: color-mix(in srgb, var(--card) 85%, transparent);
  padding: 1px 5px;
  border-radius: 4px;
}
.stage-wrap.is-compare .stage-caption { display: inline-block; }
.stage svg { max-width: 100%; max-height: 400px; width: auto; height: auto; display: block; user-select: none; -webkit-user-select: none; }
/* Suppress duplicate floating SVG popups inside the gallery (gallery renders a compact bar). */
.linnet-inspector-popup { display: none !important; }
/* Interactive target cursors & invisible hitboxes without strokes or focus boxes. */
svg[data-linnet-interactive] [data-linnet-kind] { cursor: pointer; outline: none; }
svg[data-linnet-interactive] [data-linnet-kind] rect { pointer-events: all; fill: transparent; stroke: none !important; }
svg[data-linnet-interactive] [data-linnet-hit] path { pointer-events: stroke; fill: none; stroke: transparent; }
/* Clean cross-view linked hover & persistent selection overlays (carrier glow + actual node shape). */
.stage .linnest-linked-glow {
  pointer-events: none;
  fill: none;
  stroke: var(--accent);
  stroke-opacity: 0.28;
  stroke-linecap: round;
  stroke-linejoin: round;
}
.stage .linnest-selected-glow {
  pointer-events: none;
  fill: none;
  stroke: var(--accent);
  stroke-opacity: 0.58;
  stroke-linecap: round;
  stroke-linejoin: round;
}
.stage .linnest-cut-glow-l { pointer-events: none; fill: none; stroke: #2563eb; stroke-opacity: 0.34; stroke-linecap: round; }
.stage .linnest-cut-glow-r { pointer-events: none; fill: none; stroke: #d97706; stroke-opacity: 0.34; stroke-linecap: round; }
.stage .linnest-cut-glow-c { pointer-events: none; fill: none; stroke: #dc2626; stroke-opacity: 0.52; stroke-linecap: round; }
.stage .linnest-user-cut { pointer-events: none; }
.stage [data-linnet-node].is-linked-node,
.stage [data-linnet-node].is-selected-node {
  filter: drop-shadow(0 0 3px var(--accent));
  stroke: var(--accent) !important;
}
.stage-wrap.is-focus-dim .stage svg > *:not(.linnest-selected-glow):not(.linnest-linked-glow):not(.linnest-cut-glow-l):not(.linnest-cut-glow-r):not(.linnest-cut-glow-c):not(.linnest-user-cut):not([data-linnet-node].is-selected-node):not(defs) {
  opacity: 0.24;
  transition: opacity 120ms ease;
}
.trace-svg.is-focus-dim .trace-edge-vis:not(.is-sel),
.trace-svg.is-focus-dim .trace-node-g:not(.is-sel) {
  opacity: 0.24;
  transition: opacity 120ms ease;
}
.cut-seg[hidden] { display: none; }
.cut-seg {
  display: inline-flex;
  border: 1px solid var(--border);
  border-radius: 5px;
  overflow: hidden;
  flex: 0 0 auto;
}
.cut-seg .btn { border: none; border-radius: 0; border-right: 1px solid var(--border); padding: 1px 6px; font-size: 10px; height: 20px; }
.cut-seg .btn:last-child { border-right: none; }
.cut-seg .btn.is-l.is-active { background: #2563eb; color: #fff; }
.cut-seg .btn.is-c.is-active { background: #dc2626; color: #fff; }
.cut-seg .btn.is-r.is-active { background: #d97706; color: #fff; }
.insp-id {
  display: inline-flex;
  align-items: center;
  padding: 0 6px;
  height: 19px;
  border-radius: 4px;
  background: var(--accent-soft);
  color: var(--accent);
  font-weight: 700;
  font-size: 10.5px;
  flex: 0 0 auto;
}
.insp-particle {
  display: inline-flex;
  align-items: center;
  padding: 0 6px;
  height: 19px;
  border-radius: 999px;
  background: var(--card);
  border: 1px solid var(--border);
  color: var(--fg);
  font-family: var(--font-sans);
  font-weight: 600;
  font-size: 11px;
  flex: 0 0 auto;
}
.insp-topo {
  color: var(--fg);
  font-family: var(--font-mono);
  font-size: 10.5px;
  flex: 0 0 auto;
}
.insp-mom {
  color: var(--fg);
  font-size: 12px;
  padding: 0 4px;
  flex: 0 0 auto;
  display: inline-flex;
  align-items: center;
}
.insp-mom math, .insp-particle math, .insp-topo math, .insp-id math {
  font-size: 12px;
  line-height: 1;
}
.insp-badge {
  display: inline-flex;
  align-items: center;
  padding: 0 5px;
  height: 18px;
  border-radius: 4px;
  font-size: 9.5px;
  font-weight: 700;
  letter-spacing: 0.03em;
  flex: 0 0 auto;
}
.insp-badge.is-cut { background: #fef2f2; color: #dc2626; border: 1px solid #fecaca; }
.insp-badge.is-ext { background: #eff6ff; color: #2563eb; border: 1px solid #bfdbfe; }
.insp-sep { color: var(--border); flex: 0 0 auto; }
.sel-bar[hidden] { display: none; }
.sel-bar {
  position: absolute;
  left: 8px;
  right: 8px;
  bottom: 8px;
  z-index: 6;
  display: flex;
  flex-wrap: nowrap;
  align-items: center;
  gap: 5px;
  min-width: 0;
  padding: 4px 8px;
  border-radius: 8px;
  background: color-mix(in srgb, var(--panel-bg) 96%, transparent);
  backdrop-filter: blur(8px);
  border: 1px solid color-mix(in srgb, var(--accent) 55%, transparent);
  box-shadow: 0 4px 14px #0000001c;
  color: var(--panel-ink);
  font-size: 10.5px;
  font-family: var(--font-mono);
}
.sel-count { color: var(--accent); font-weight: 600; white-space: nowrap; flex: 0 0 auto; }
.sel-chips {
  flex: 1 1 auto;
  min-width: 0;
  display: flex;
  flex-wrap: nowrap;
  align-items: center;
  gap: 4px;
  overflow-x: auto;
  white-space: nowrap;
  scrollbar-width: none;
}
.sel-chips::-webkit-scrollbar { display: none; }
.sel-chip {
  appearance: none;
  display: inline-flex;
  align-items: center;
  gap: 3px;
  padding: 0 6px;
  height: 19px;
  border-radius: 4px;
  background: var(--card);
  border: 1px solid var(--border);
  color: var(--fg);
  font-family: var(--font-mono);
  font-size: 10.5px;
  cursor: pointer;
  flex: 0 0 auto;
}
.sel-chip:hover { border-color: var(--accent); color: var(--accent); }
.sel-actions { display: inline-flex; align-items: center; gap: 4px; flex: 0 0 auto; }
.sel-actions .btn { padding: 1px 6px; font-size: 10px; height: 20px; }
.trace-panel[hidden] { display: none; }
.trace-panel {
  border: 1px solid var(--border);
  border-radius: calc(var(--radius) - 2px);
  overflow: hidden;
  background: var(--bg);
}
.trace-bar {
  display: flex;
  flex-wrap: wrap;
  align-items: center;
  gap: 7px;
  padding: 6px 10px;
  border-bottom: 1px solid var(--border);
  background: var(--card);
}
.trace-scrub { flex: 1 1 120px; accent-color: var(--accent); cursor: pointer; }
.trace-phase {
  font-size: 10.5px;
  font-weight: 600;
  padding: 2px 7px;
  border-radius: 999px;
  background: var(--accent-soft);
  color: var(--accent);
}
.trace-phase.is-wrap { background: #fef2f2; color: #dc2626; }
.trace-phase.is-live { background: #ecfdf5; color: #059669; }
.trace-status {
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--muted);
}
.trace-stage {
  position: relative;
  background: var(--linnet-surface);
  padding: 8px;
  display: flex;
  align-items: center;
  justify-content: center;
  min-height: 250px;
  user-select: none;
  touch-action: pan-y;
}
.trace-stage.is-dragging { touch-action: none; }
.trace-svg { width: 100%; max-height: 360px; height: auto; display: block; overflow: hidden; }
.trace-node-hit, .trace-edge-hit, .trace-tip-hit { cursor: grab; }
.trace-node-hit:active, .trace-edge-hit:active, .trace-tip-hit:active,
.trace-stage.is-dragging .trace-node-hit,
.trace-stage.is-dragging .trace-edge-hit,
.trace-stage.is-dragging .trace-tip-hit { cursor: grabbing; }
.trace-tip-dot { opacity: 0; transition: opacity 120ms ease; }
.trace-tip-g:hover .trace-tip-dot { opacity: 0.75; }
/* Hover feedback is the `.linnest-hover-glow` path: a half-edge's portion or the whole edge. */
.trace-edge-hit { fill: none; stroke: transparent; stroke-width: 13; stroke-linecap: round; }
.trace-svg .linnest-hover-glow { transition: opacity 80ms ease; }
.trace-hint {
  position: absolute;
  bottom: 5px;
  right: 9px;
  font-size: 10px;
  color: var(--muted);
  opacity: 0.72;
  pointer-events: none;
}
.inspector-row {
  display: flex;
  align-items: center;
  gap: 5px;
  height: 26px;
  min-width: 0;
  width: 100%;
  max-width: 100%;
  overflow: hidden;
}
.inspector-row.is-idle .copy-meta-btn { display: none; }
.inspector-row .copy-meta-btn {
  padding: 2px 7px;
  font-size: 10.5px;
  height: 24px;
}
.inspector {
  flex: 1 1 auto;
  min-width: 0;
  display: flex;
  flex-wrap: nowrap;
  align-items: center;
  gap: 4px;
  font-family: var(--font-mono);
  font-size: 10.5px;
  color: var(--muted);
  background: var(--bg);
  border: 1px solid var(--border);
  border-radius: 6px;
  padding: 2px 7px;
  height: 26px;
  overflow-x: auto;
  white-space: nowrap;
  scrollbar-width: none;
}
.inspector::-webkit-scrollbar { display: none; }
.kv-chip {
  display: inline-flex;
  align-items: center;
  gap: 2px;
  padding: 0 5px;
  height: 19px;
  border-radius: 4px;
  background: var(--card);
  border: 1px solid var(--border);
  color: var(--fg);
  flex: 0 0 auto;
  max-width: 190px;
  overflow: hidden;
  text-overflow: ellipsis;
}
.kv-k { color: var(--muted); }
.kv-pin {
  appearance: none;
  border: none;
  background: var(--accent);
  color: #ffffff;
  padding: 0 6px;
  height: 19px;
  border-radius: 4px;
  font-family: var(--font-mono);
  font-size: 10px;
  font-weight: 600;
  cursor: pointer;
  flex: 0 0 auto;
}
.kv-pin:hover { opacity: 0.88; }
.modal {
  width: min(94vw, 1320px);
  max-height: 860px;
  padding: 14px;
  border-radius: 12px;
  border: 1px solid var(--border);
  background: var(--card);
  color: var(--fg);
}
.modal::backdrop { background: rgba(15, 23, 42, 0.55); backdrop-filter: blur(3px); }
.modal-bar {
  display: flex;
  flex-wrap: wrap;
  justify-content: space-between;
  align-items: center;
  gap: 8px;
  margin-bottom: 10px;
}
.modal-left, .modal-right { display: flex; flex-wrap: wrap; align-items: center; gap: 7px; }
.modal-title { font-weight: 650; font-size: 14px; }
.modal-counter { font-family: var(--font-mono); font-size: 11.5px; color: var(--muted); }
.modal-host {
  margin-bottom: 10px;
}
.modal-host .stage-wrap {
  min-height: 460px;
  max-height: 640px;
  cursor: grab;
}
.modal-host .stage-wrap.is-panning { cursor: grabbing; }
.modal-host .stage svg { max-height: 600px; width: 100%; height: 100%; }
"##;

const GALLERY_JS: &str = r##"(function () {
  const root = document.documentElement;
  const grid = document.getElementById("linnest-grid");
  const search = document.getElementById("linnest-search");
  const themeBtn = document.getElementById("linnest-theme");
  const activeTagChip = document.getElementById("linnest-active-tag");
  const modal = document.getElementById("linnest-modal");
  const modalTitle = document.getElementById("linnest-modal-title");
  const modalCounter = document.getElementById("linnest-modal-counter");
  const modalViews = document.getElementById("linnest-modal-views");
  const modalHost = document.getElementById("linnest-modal-host");
  const modalInspector = document.getElementById("linnest-modal-inspector");
  const modalCopyMeta = document.getElementById("linnest-modal-copy-meta");
  const modalPrev = document.getElementById("linnest-modal-prev");
  const modalNext = document.getElementById("linnest-modal-next");
  const modalClose = document.getElementById("linnest-modal-close");
  const zoomInBtn = document.getElementById("linnest-zoom-in");
  const zoomOutBtn = document.getElementById("linnest-zoom-out");
  const zoomFitBtn = document.getElementById("linnest-zoom-fit");

  let activeSection = "";
  let activeTag = "";
  let modalState = null; // { card, slot, wrap, zoom, panCleanup }

  // Host notebook integration: detect iframe embedding, mirror host theme/font, and auto-fit height.
  let isEmbeddedNotebook = false;
  (function initNotebookHostBridge() {
    let frame = null;
    try { frame = window.frameElement; } catch (_) {}
    if (!frame) return;
    isEmbeddedNotebook = true;
    root.setAttribute("data-embedded", "true");
    if (document.querySelectorAll(".card").length <= 2) {
      root.setAttribute("data-compact-gallery", "true");
    }
    const parentOf = (el) => {
      const c = el.assignedSlot || el.parentElement || (el.getRootNode && el.getRootNode().host);
      if (c) return c;
      try { return el.ownerDocument.defaultView.frameElement; } catch (_) { return null; }
    };
    const detectTheme = () => {
      let el = frame;
      while (el) {
        const exp = el.getAttribute && el.getAttribute("data-theme");
        const jp = el.getAttribute && el.getAttribute("data-jp-theme-light");
        if (exp === "dark" || exp === "light") return exp;
        if (jp !== null && jp !== undefined) return jp === "true" ? "light" : "dark";
        if (el.classList && el.classList.contains("dark")) return "dark";
        if (el.classList && el.classList.contains("light")) return "light";
        el = parentOf(el);
      }
      return null;
    };
    const syncHost = () => {
      const t = detectTheme();
      if (t) root.setAttribute("data-theme", t);
      else root.removeAttribute("data-theme");
      try {
        if (frame.parentElement && document.body) {
          const st = frame.ownerDocument.defaultView.getComputedStyle(frame.parentElement);
          if (document.body.style.fontFamily !== st.fontFamily) document.body.style.fontFamily = st.fontFamily;
          const scheme = frame.ownerDocument.defaultView.getComputedStyle(frame).colorScheme;
          if (root.style.colorScheme !== scheme) root.style.colorScheme = scheme;
        }
      } catch (_) {}
    };
    syncHost();
    try {
      const obs = new MutationObserver(syncHost);
      let el = frame;
      while (el) {
        obs.observe(el, { attributes: true, attributeFilter: ["class", "style", "data-theme", "data-jp-theme-light"] });
        el = parentOf(el);
      }
    } catch (_) {}
    try {
      root.style.overflow = "hidden";
      frame.style.display = "block";
      frame.style.border = "0";
      const resizeFrame = () => {
        const h = Math.ceil(document.body.scrollHeight);
        if (h > 40) frame.style.height = h + "px";
      };
      const ro = new ResizeObserver(resizeFrame);
      ro.observe(document.body);
      window.addEventListener("load", resizeFrame);
      setTimeout(resizeFrame, 60);
    } catch (_) {}
  })();

  const popEl = document.createElement("div");
  popEl.id = "linnest-popover";
  popEl.className = "linnet-inspector";
  popEl.hidden = true;
  document.body.appendChild(popEl);
  let popKey = "";
  // The pinned card `{ card, key, el, x, y }`: the gallery card and selection key it belongs
  // to, and the element it is anchored to, at the fractions `x` and `y` of its box.
  let popPin = null;
  function positionPopover(cx, cy) {
    if (popEl.hidden) return;
    const pad = 12, vw = window.innerWidth || 800, vh = window.innerHeight || 600;
    const r = popEl.getBoundingClientRect();
    let left = cx + 14, top = cy + 14;
    if (left + r.width + pad > vw) left = Math.max(pad, cx - r.width - 14);
    if (top + r.height + pad > vh) top = Math.max(pad, cy - r.height - 14);
    popEl.style.left = `${Math.round(left)}px`;
    popEl.style.top = `${Math.round(top)}px`;
  }
  // The `[label, value]` rows of a detail: the compact `properties` of an element, such as the
  // tensor indices of a half-edge, or the `expanded-properties` that its pinned card adds.
  function detailRows(rows) {
    return Array.isArray(rows) ? rows.filter(Array.isArray) : [];
  }
  function appendRows(rows, className) {
    if (!rows.length) return;
    const dl = document.createElement("dl");
    dl.className = className;
    for (const [label, value] of rows) {
      dl.appendChild(document.createElement("dt")).textContent = String(label);
      dl.appendChild(document.createElement("dd")).textContent = String(value);
    }
    popEl.appendChild(dl);
  }
  // The compact card of a hovered element, which a pinned card outlives. Clicking an
  // unselected element selects it and pins its card with the full details.
  function showPopover(meta, ev, isSelected) {
    if (!popPin) renderPopover(meta, ev.clientX, ev.clientY, isSelected);
  }
  function pinPopover(card, meta, ev) {
    const el = ev.target.closest("[data-linnet-kind]") || ev.target;
    const box = el.getBoundingClientRect();
    const fraction = (at, start, size) => (ev.type === "keydown" || !size ? 0.5 : (at - start) / size);
    popPin = {
      card,
      key: `${meta.kind}:${meta.id}`,
      el,
      x: fraction(ev.clientX, box.left, box.width),
      y: fraction(ev.clientY, box.top, box.height),
    };
    popKey = "";
    renderPopover(meta, box.left + popPin.x * box.width, box.top + popPin.y * box.height, true);
  }
  function followPin() {
    if (!popPin || !popPin.el.isConnected) return;
    const box = popPin.el.getBoundingClientRect();
    positionPopover(box.left + popPin.x * box.width, box.top + popPin.y * box.height);
  }
  function renderPopover(meta, cx, cy, isSelected) {
    const key = `${meta.kind}:${meta.id}:${isSelected ? 1 : 0}`;
    if (key !== popKey) {
      popKey = key;
      popEl.replaceChildren();
      const o = meta.obj || {};
      const hdr = document.createElement("div");
      hdr.className = "linnet-inspector-header";
      const idChip = document.createElement("span");
      idChip.className = "linnet-inspector-id";
      const pref = meta.kind === "node" ? "v" : (meta.kind === "halfedge" ? "h" : "e");
      idChip.appendChild(renderIndexMath(pref, meta.id));
      hdr.appendChild(idChip);
      if (meta.kind !== "node" && o.particle) {
        const pChip = document.createElement("span");
        pChip.className = "linnet-inspector-chip";
        pChip.appendChild(renderParticleMath(o.particle));
        hdr.appendChild(pChip);
      } else if (o.chip) {
        const chip = document.createElement("span");
        chip.className = "linnet-inspector-chip";
        chip.textContent = String(o.chip);
        hdr.appendChild(chip);
      }
      if (meta.kind !== "node" && o.momentum) {
        hdr.appendChild(renderExprMath(o.momentum));
      }
      if (meta.kind !== "node" && o["external-state"]) {
        const s = String(o["external-state"]);
        const b = document.createElement("span");
        b.className = "linnet-inspector-badge";
        b.textContent = s === "incoming" ? "IN" : (s === "outgoing" ? "OUT" : s.toUpperCase());
        hdr.appendChild(b);
      } else if (o.badge) {
        const badge = document.createElement("span");
        badge.className = "linnet-inspector-badge";
        badge.textContent = String(o.badge);
        hdr.appendChild(badge);
      }
      if (meta.kind === "node" && Array.isArray(o.edges)) {
        const d = document.createElement("span");
        d.textContent = `deg ${o.edges.length}`;
        hdr.appendChild(d);
      }
      if (popPin) {
        const pinState = document.createElement("span");
        pinState.className = "linnet-inspector-pinned";
        pinState.textContent = "Pinned";
        const dismiss = document.createElement("button");
        dismiss.type = "button";
        dismiss.className = "linnet-inspector-close";
        dismiss.setAttribute("aria-label", "Close graph details");
        dismiss.textContent = "×";
        dismiss.addEventListener("click", closePopover);
        hdr.append(pinState, dismiss);
      }
      popEl.appendChild(hdr);
      let abridged = false;
      const det = document.createElement("div");
      det.className = "linnet-inspector-details";
      const addDetail = (...parts) => {
        const sp = document.createElement("span");
        sp.append(...parts);
        det.appendChild(sp);
      };
      if (meta.kind === "halfedge" && o.edge != null) {
        // Half-edge: its parent edge and the vertex it is attached to.
        const place = o.node != null ? [renderIndexMath("v", o.node)] : [];
        if (o.flow) place.push(` ${o.flow}`);
        if (o.context) {
          addDetail(renderIndexMath("e", o.edge), ` · ${o.context}`, ...(place.length ? [" (", ...place, ")"] : []));
        } else {
          addDetail(renderIndexMath("e", o.edge), ...(o.node != null ? [" · "] : []), ...place);
        }
      } else if (o.context) {
        addDetail(String(o.context));
      }
      if (meta.kind !== "node") {
        if (o.source !== undefined || o.sink !== undefined) {
          const conn = o.orientation === "undirected" ? " — " : (o.orientation === "reversed" ? " ← " : " → ");
          addDetail(o.source == null ? "ext" : renderIndexMath("v", o.source), conn, o.sink == null ? "ext" : renderIndexMath("v", o.sink));
        }
        if (meta.kind === "edge") {
          const halves = [o["source-hedge"], o["sink-hedge"]].filter((h) => h != null).map((h) => renderIndexMath("h", h));
          if (halves.length) addDetail(...halves.flatMap((h, idx) => (idx ? [" ↔ ", h] : [h])));
        }
        if (o.pdg != null) addDetail(`PDG ${o.pdg}`);
      } else if (Array.isArray(o.edges) && o.edges.length) {
        const shown = popPin ? o.edges : o.edges.slice(0, 8);
        const more = o.edges.length - shown.length;
        abridged = more > 0;
        addDetail(...shown.flatMap((eid, idx) => (idx ? [", "] : []).concat(renderIndexMath("e", eid))),
          more ? ` +${more}` : "");
      }
      if (det.childNodes.length) popEl.appendChild(det);
      appendRows(detailRows(o.properties), "linnet-inspector-properties");
      const expanded = detailRows(o["expanded-properties"]);
      if (popPin) {
        appendRows(expanded, "linnet-inspector-properties linnet-inspector-expanded");
      } else if (!isSelected && (abridged || expanded.length)) {
        // Clicking a selected element deselects it instead of pinning its card.
        const hint = document.createElement("div");
        hint.className = "linnet-inspector-more";
        hint.textContent = "Click to pin full details";
        popEl.appendChild(hint);
      }
    }
    popEl.toggleAttribute("data-pinned", !!popPin);
    popEl.setAttribute("role", popPin ? "dialog" : "tooltip");
    // An open modal paints over the page and makes the rest of it inert.
    const host = modal && modal.open ? modal : document.body;
    if (popEl.parentNode !== host) host.appendChild(popEl);
    popEl.hidden = false;
    positionPopover(cx, cy);
  }
  function hidePopover() { if (!popPin) closePopover(); }
  // Dismisses the card, pinned or not. The selection stays.
  function closePopover() {
    const pin = popPin;
    popPin = null;
    popKey = "";
    if (pin && popEl.contains(document.activeElement)) pin.el.focus({ preventScroll: true });
    popEl.hidden = true;
  }
  // Pressing anywhere but on the pinned card or the selection's own controls dismisses it.
  document.addEventListener("pointerdown", (ev) => {
    if (popPin && !popEl.contains(ev.target) && !ev.target.closest(".sel-bar")) closePopover();
  }, true);
  window.addEventListener("scroll", followPin, { capture: true, passive: true });
  window.addEventListener("resize", followPin, { passive: true });

  // Restore saved theme preference in standalone mode (notebooks supply their own theme).
  if (!isEmbeddedNotebook) {
    try {
      const saved = localStorage.getItem("linnest-theme");
      if (!root.dataset.theme && (saved === "dark" || saved === "light")) {
        root.dataset.theme = saved;
      }
    } catch (_) {}
  }

  function visibleCards() {
    return Array.from(document.querySelectorAll(".card")).filter((c) => !c.hidden);
  }

  function applyFilters() {
    const q = search ? search.value.trim().toLowerCase() : "";
    document.querySelectorAll(".card").forEach((card) => {
      const sec = card.dataset.section || "";
      const hay = card.dataset.search || "";
      const tags = (card.dataset.tags || "").split(",").filter(Boolean);
      const okSec = !activeSection || sec === activeSection;
      const okTag = !activeTag || tags.includes(activeTag);
      const okSearch = !q || hay.includes(q);
      card.hidden = !(okSec && okTag && okSearch);
    });
    document.querySelectorAll(".tag[data-tag]").forEach((t) => {
      t.classList.toggle("is-active", activeTag && t.dataset.tag === activeTag);
    });
    if (activeTagChip) {
      if (activeTag) {
        activeTagChip.hidden = false;
        activeTagChip.textContent = "tag: " + activeTag + " ×";
      } else {
        activeTagChip.hidden = true;
      }
    }
  }

  if (search) search.addEventListener("input", applyFilters);
  if (activeTagChip) {
    activeTagChip.addEventListener("click", () => {
      activeTag = "";
      applyFilters();
    });
  }

  document.querySelectorAll(".pill[data-section]").forEach((pill) => {
    pill.addEventListener("click", () => {
      activeSection = pill.dataset.section || "";
      document.querySelectorAll(".pill[data-section]").forEach((p) => {
        p.classList.toggle("is-active", p === pill);
      });
      applyFilters();
    });
  });

  document.querySelectorAll(".tag[data-tag]").forEach((btn) => {
    btn.addEventListener("click", () => {
      const tag = btn.dataset.tag || "";
      activeTag = activeTag === tag ? "" : tag;
      applyFilters();
    });
  });

  document.querySelectorAll(".col-btn[data-cols]").forEach((btn) => {
    btn.addEventListener("click", () => {
      if (grid) grid.style.setProperty("--cols", btn.dataset.cols);
      document.querySelectorAll(".col-btn").forEach((b) => {
        b.classList.toggle("is-active", b === btn);
      });
    });
  });

  function activeViewLabel(card) {
    const activeTab = card.querySelector(".view-tab.is-active");
    return activeTab ? activeTab.dataset.viewLabel : "";
  }

  function updateHash(cardId, viewLabel) {
    try {
      const v = viewLabel === "__both__" ? "both" : (viewLabel || "").toLowerCase();
      const target = "#" + encodeURIComponent(cardId) + (v ? "/" + encodeURIComponent(v) : "");
      if (location.hash !== target) history.replaceState(null, "", target);
    } catch (_) {}
  }

  function switchCardView(card, label, writeHash) {
    closePopover();
    // If the live trace player is open, close it so clicking Strip/Annulus/Both immediately shows that view.
    const panel = card.querySelector(".trace-panel");
    const slot = card.querySelector(".stage-slot");
    const toggle = card.querySelector(".trace-toggle");
    if (panel && !panel.hidden && slot && toggle) {
      panel.hidden = true;
      slot.hidden = false;
      toggle.classList.remove("is-active");
      toggle.textContent = "▶ Layout";
      if (card._sel) card._sel.setLiveVisible(false);
    }
    const wrap = (modalState && modalState.card === card)
      ? modalState.wrap
      : card.querySelector(".stage-wrap");
    if (!wrap) return;
    const stages = Array.from(wrap.querySelectorAll(".stage[data-view-label]"));
    if (label === "__both__") {
      if (stages.length < 2) return;
      wrap.classList.add("is-compare");
      stages.forEach((st) => { st.hidden = false; });
    } else {
      const matched = stages.some((st) => st.dataset.viewLabel === label);
      if (!matched) return;
      wrap.classList.remove("is-compare");
      stages.forEach((st) => { st.hidden = st.dataset.viewLabel !== label; });
    }
    card.querySelectorAll(".view-tab[data-view-label]").forEach((tb) => {
      tb.classList.toggle("is-active", tb.dataset.viewLabel === label);
    });
    if (modalState && modalState.card === card) {
      syncModalViewButtons(card);
      resetModalZoom();
    }
    if (card._resyncSelection) card._resyncSelection();
    if (writeHash && card.dataset.cardId) updateHash(card.dataset.cardId, label);
  }

  document.querySelectorAll(".card").forEach((card) => {
    card.querySelectorAll(".view-tab").forEach((tab) => {
      tab.addEventListener("click", () => {
        switchCardView(card, tab.dataset.viewLabel, true);
      });
    });
  });

  document.querySelectorAll(".global-view").forEach((btn) => {
    btn.addEventListener("click", () => {
      const label = btn.dataset.globalView;
      document.querySelectorAll(".global-view").forEach((b) => {
        b.classList.toggle("is-active", b === btn);
      });
      document.querySelectorAll(".card").forEach((card) => switchCardView(card, label, false));
    });
  });

  function toggleTheme() {
    const dark = root.dataset.theme === "dark"
      || (!root.dataset.theme && window.matchMedia("(prefers-color-scheme: dark)").matches);
    const next = dark ? "light" : "dark";
    root.dataset.theme = next;
    try { localStorage.setItem("linnest-theme", next); } catch (_) {}
  }
  if (themeBtn) themeBtn.addEventListener("click", toggleTheme);

  // Native MathML builders for momenta, particles, and graph indices (zero external deps, XSS-safe).
  const MATH_NS = "http://www.w3.org/1998/Math/MathML";
  const GREEK_MAP = {
    alpha: "α", beta: "β", gamma: "γ", delta: "δ", eps: "ε", epsilon: "ε",
    zeta: "ζ", eta: "η", theta: "θ", lambda: "λ", mu: "μ", nu: "ν",
    xi: "ξ", pi: "π", rho: "ρ", sigma: "σ", tau: "τ", phi: "ϕ",
    chi: "χ", psi: "ψ", omega: "ω", a: "γ", photon: "γ",
  };
  function mathEl(tag, text) {
    const el = document.createElementNS(MATH_NS, tag);
    if (text !== undefined) el.textContent = text;
    return el;
  }
  function makeSub(baseTag, baseText, subText) {
    const sub = mathEl("msub");
    sub.append(mathEl(baseTag, baseText), mathEl(/^\d+$/.test(subText) ? "mn" : "mi", subText));
    return sub;
  }
  function renderParticleMath(raw) {
    const math = mathEl("math");
    const s = String(raw || "").trim();
    if (!s) return math;
    // Handle charge/antiparticle suffixes: e-, e+, mu-, W+, t~, q~, etc.
    const anti = s.endsWith("~") || s.endsWith("bar");
    const baseRaw = anti ? (s.endsWith("~") ? s.slice(0, -1) : s.slice(0, -3)) : s;
    const chgMatch = baseRaw.match(/^([A-Za-z_]+)([+-])$/);
    const symRaw = chgMatch ? chgMatch[1] : baseRaw;
    const chg = chgMatch ? (chgMatch[2] === "-" ? "−" : "+") : null;
    const lower = symRaw.toLowerCase();
    const symText = GREEK_MAP[lower] || symRaw;
    let core = mathEl("mi", symText);
    if (anti) {
      const ov = mathEl("mover");
      ov.append(core, mathEl("mo", "¯"));
      core = ov;
    }
    if (chg) {
      const sup = mathEl("msup");
      sup.append(core, mathEl("mo", chg));
      core = sup;
    }
    math.append(core);
    return math;
  }
  function renderExprMath(raw) {
    const math = mathEl("math");
    const s = String(raw || "").trim();
    if (!s) return math;
    const tokens = s.match(/[A-Za-z]+(?:_[0-9A-Za-z]+)?|\d+(?:\.\d+)?|[+\-*/()^]/g) || [s];
    for (let i = 0; i < tokens.length; i++) {
      const tok = tokens[i];
      if (tok === "+") { math.append(mathEl("mo", "+")); continue; }
      if (tok === "-") { math.append(mathEl("mo", "−")); continue; }
      if (tok === "*") { math.append(mathEl("mo", "·")); continue; }
      if (tok === "/" || tok === "(" || tok === ")") { math.append(mathEl("mo", tok)); continue; }
      if (/^\d/.test(tok)) { math.append(mathEl("mn", tok)); continue; }
      const subMatch = tok.match(/^([A-Za-z]+)_([0-9A-Za-z]+)$/);
      if (subMatch) {
        const b = GREEK_MAP[subMatch[1].toLowerCase()] || subMatch[1];
        math.append(makeSub("mi", b, subMatch[2]));
      } else {
        const b = GREEK_MAP[tok.toLowerCase()] || tok;
        math.append(mathEl("mi", b));
      }
    }
    return math;
  }
  function renderIndexMath(prefix, id) {
    const math = mathEl("math");
    math.append(makeSub("mi", prefix, String(id)));
    return math;
  }
  function renderTopoMath(src, snk, directed) {
    const math = mathEl("math");
    math.append(src !== null ? makeSub("mi", "v", String(src)) : mathEl("mtext", "ext"));
    math.append(mathEl("mo", directed ? "→" : "—"));
    math.append(snk !== null ? makeSub("mi", "v", String(snk)) : mathEl("mtext", "ext"));
    return math;
  }

  // Inline `data-linnet-detail` JSON, or a `data-linnet-detail-ref` into the SVG's
  // deduplicated `script[data-linnet-details]` table (widget transport).
  function readLinnetDetail(el) {
    const raw = el.getAttribute("data-linnet-detail");
    if (raw) {
      try { return JSON.parse(raw) || {}; } catch (_) { return {}; }
    }
    const ref = el.getAttribute("data-linnet-detail-ref");
    const svgRoot = ref !== null && el.closest("svg");
    if (!svgRoot) return {};
    if (svgRoot._linnetDetailTable === undefined) {
      const tbl = svgRoot.querySelector("script[data-linnet-details]");
      try { svgRoot._linnetDetailTable = tbl ? JSON.parse(tbl.textContent || "[]") : []; } catch (_) { svgRoot._linnetDetailTable = []; }
    }
    return svgRoot._linnetDetailTable[Number(ref)] || {};
  }

  function parseElementMeta(el) {
    if (!el) return null;
    const kind = el.getAttribute("data-linnet-kind");
    const id = el.getAttribute("data-linnet-id");
    if (!kind || !id) return null;
    const obj = readLinnetDetail(el);
    const entries = [];
    for (const [k, v] of Object.entries(obj)) {
      if (v === null || v === undefined || k === "source-hedge" || k === "sink-hedge") continue;
      const val = typeof v === "object" ? JSON.stringify(v) : String(v);
      entries.push([k, val]);
    }
    return { kind, id, obj, entries };
  }

  function renderInspector(output, meta, pinned, onUnpin) {
    if (!output) return;
    const row = output.closest(".inspector-row");
    if (!meta) {
      output.dataset.plainMeta = "";
      output.textContent = output === modalInspector
        ? "Scroll to zoom, drag to pan, ←/→ to browse · Click edges/vertices to select"
        : "Hover to inspect · Click to select · Drag for live ImPrEd";
      if (row) row.classList.add("is-idle");
      return;
    }
    if (row) row.classList.remove("is-idle");
    output.innerHTML = "";
    const o = meta.obj || {};
    const plain = [];
    const add = (cls, nodeOrText, title) => {
      const s = document.createElement("span");
      s.className = cls;
      if (typeof nodeOrText === "string") s.textContent = nodeOrText;
      else s.appendChild(nodeOrText);
      if (title) s.title = title;
      output.appendChild(s);
    };
    const addSep = () => add("insp-sep", "·");

    if (pinned) {
      const pin = document.createElement("button");
      pin.type = "button";
      pin.className = "kv-pin";
      pin.textContent = "Selected ×";
      pin.title = "Click to clear selection";
      if (onUnpin) pin.addEventListener("click", onUnpin);
      output.appendChild(pin);
    }

    const prefix = shortKindPrefix(meta.kind);
    add("insp-id", renderIndexMath(prefix, meta.id), `${meta.kind} #${meta.id}`);
    plain.push(`${prefix}${meta.id}`);

    if (meta.kind === "edge" || meta.kind === "halfedge") {
      if (meta.kind === "halfedge" && o.edge !== undefined && o.edge !== null) {
        const w = document.createElement("span");
        w.className = "insp-topo";
        w.append("(", renderIndexMath("e", o.edge));
        if (o.node !== undefined && o.node !== null) w.append(" · ", renderIndexMath("v", o.node));
        w.append(")");
        output.appendChild(w);
        plain.push(`e${o.edge}${o.node !== undefined && o.node !== null ? ` v${o.node}` : ""}`);
      }
      if (o.particle) {
        add("insp-particle", renderParticleMath(o.particle), `particle: ${o.particle}`);
        plain.push(String(o.particle));
      }
      if (o.source !== undefined || o.sink !== undefined) {
        const src = o.source !== undefined && o.source !== null ? Number(o.source) : null;
        const snk = o.sink !== undefined && o.sink !== null ? Number(o.sink) : null;
        addSep();
        add("insp-topo", renderTopoMath(src, snk, o.orientation !== "undirected"));
        plain.push(`${src !== null ? "v" + src : "ext"}->${snk !== null ? "v" + snk : "ext"}`);
      }
      if (o.momentum) {
        addSep();
        add("insp-mom", renderExprMath(o.momentum), `momentum: ${o.momentum}`);
        plain.push(String(o.momentum));
      }
      if (o.cut || o["is-cut"]) {
        add("insp-badge is-cut", "CUT");
        plain.push("CUT");
      }
      if (o.external || o["external-state"]) {
        const extLbl = o["external-state"] === "incoming" ? "IS IN" : (o["external-state"] === "outgoing" ? "FS OUT" : "EXT");
        add("insp-badge is-ext", extLbl);
        plain.push(extLbl);
      }
    } else if (meta.kind === "node") {
      const inc = Array.isArray(o.edges) ? o.edges : (Array.isArray(o["incident-edges"]) ? o["incident-edges"] : null);
      if (o.side) {
        add("insp-badge is-ext", String(o.side));
        plain.push(String(o.side));
      }
      if (inc) {
        addSep();
        add("insp-topo", `deg ${inc.length}`);
        addSep();
        const list = document.createElement("span");
        list.className = "insp-topo";
        inc.forEach((e, idx) => {
          if (idx > 0) list.append(" ");
          list.appendChild(renderIndexMath("e", e));
        });
        output.appendChild(list);
        plain.push(`deg=${inc.length} [${inc.map((e) => `e${e}`).join(", ")}]`);
      } else if (o.summary) {
        addSep();
        add("insp-topo", String(o.summary));
        plain.push(String(o.summary));
      }
    } else if (o.summary) {
      addSep();
      add("insp-topo", String(o.summary));
      plain.push(String(o.summary));
    }
    for (const [label, value] of [...detailRows(o.properties), ...detailRows(o["expanded-properties"])]) {
      const chip = document.createElement("span");
      chip.className = "kv-chip";
      const key = chip.appendChild(document.createElement("span"));
      key.className = "kv-k";
      key.textContent = String(label);
      chip.append(` ${value}`);
      output.appendChild(chip);
      plain.push(`${label}: ${value}`);
    }
    output.dataset.plainMeta = plain.join(" · ");
  }

  function appendCarrierGlow(wrap, kind, id, cls, width) {
    const selId = CSS.escape(String(id));
    if (kind === "node") {
      const nodeCls = cls === "linnest-selected-glow" ? "is-selected-node" : "is-linked-node";
      wrap.querySelectorAll(`[data-linnet-node="${selId}"]`).forEach((el) => {
        el.classList.add(nodeCls);
      });
      return;
    }
    wrap.querySelectorAll(".stage:not([hidden]) svg").forEach((svg) => {
      const ds = kind === "halfedge"
        ? halfEdgeGlowDs(svg, id)
        : edgeCarrierPaths(svg, kind, id).map((p) => p.getAttribute("d"));
      ds.forEach((d) => {
        if (!d) return;
        const glow = document.createElementNS("http://www.w3.org/2000/svg", "path");
        glow.setAttribute("class", cls);
        glow.setAttribute("d", d);
        glow.setAttribute("stroke-width", String(width));
        svg.appendChild(glow);
      });
    });
  }

  // Fraction of an edge, measured from a half-edge's attached vertex, glowed for that half-edge.
  const HALF_EDGE_GLOW = 0.38;

  // Carrier paths of an edge (or of one `kind`/`id` carrier). Internal split/cut edges emit
  // carriers on their two half-edges, which are matched by their `edge` detail.
  function edgeCarrierPaths(svg, kind, id) {
    const own = Array.from(svg.querySelectorAll(
      `[data-linnet-carrier="true"][data-linnet-kind="${CSS.escape(kind)}"][data-linnet-id="${CSS.escape(String(id))}"] path`
    ));
    if (own.length || kind !== "edge") return own;
    const wantedEdge = Number(id);
    const matched = [];
    svg.querySelectorAll('[data-linnet-carrier="true"][data-linnet-kind="halfedge"]').forEach((a) => {
      if (readLinnetDetail(a).edge === wantedEdge) a.querySelectorAll("path").forEach((p) => matched.push(p));
    });
    return matched;
  }

  // `d` of the arc-length fraction [f0, f1] of a path (sampled, so it follows curves).
  function partialPathD(path, f0, f1) {
    let len = 0;
    try { len = path.getTotalLength(); } catch (_) { return ""; }
    if (!(len > 0)) return "";
    const n = 24;
    let d = "";
    for (let k = 0; k <= n; k++) {
      const p = path.getPointAtLength(len * (f0 + (f1 - f0) * (k / n)));
      d += `${k ? " L" : "M"}${p.x.toFixed(2)},${p.y.toFixed(2)}`;
    }
    return d;
  }

  // Glow geometry of one half-edge: its own carrier when the edge is split into halves,
  // otherwise the vertex-side portion of the single carrier shared by both halves.
  function halfEdgeGlowDs(svg, id) {
    const anchor = svg.querySelector(`[data-linnet-kind="halfedge"][data-linnet-id="${CSS.escape(String(id))}"]`);
    if (!anchor) return [];
    const info = readLinnetDetail(anchor);
    if (info.edge === undefined || info.edge === null) return [];
    const parent = [];
    svg.querySelectorAll('[data-linnet-carrier="true"][data-linnet-kind="halfedge"]').forEach((a) => {
      if (readLinnetDetail(a).edge === info.edge) parent.push(a);
    });
    const own = parent.filter((a) => a.getAttribute("data-linnet-id") === String(id));
    if (parent.length >= 2 && own.length) {
      return own.flatMap((a) => Array.from(a.querySelectorAll("path")).map((p) => p.getAttribute("d")));
    }
    const path = parent.length
      ? parent[0].querySelector("path")
      : edgeCarrierPaths(svg, "edge", info.edge)[0];
    if (!path) return [];
    return [info.flow === "sink" ? partialPathD(path, 1 - HALF_EDGE_GLOW, 1) : partialPathD(path, 0, HALF_EDGE_GLOW)];
  }

  function setLinkedHover(wrap, kind, id) {
    const key = kind && id ? `${kind}:${id}` : "";
    if (wrap.dataset.hoverKey === key) return;
    wrap.dataset.hoverKey = key;
    wrap.querySelectorAll(".linnest-linked-glow").forEach((el) => el.remove());
    wrap.querySelectorAll(".is-linked-node").forEach((el) => el.classList.remove("is-linked-node"));
    if (!key) return;
    appendCarrierGlow(wrap, kind, id, "linnest-linked-glow", 6);
  }

  function shortKindPrefix(kind) {
    if (kind === "edge") return "e";
    if (kind === "halfedge") return "h";
    if (kind === "node") return "v";
    return kind + "#";
  }

  function linnetNum(v) {
    return v === undefined || v === null || v === "" || !Number.isFinite(Number(v)) ? null : Number(v);
  }

  // Index one half-edge `{ id, edge, node, flow, pair, meta }`; the first record of an id wins.
  function addGraphHalfEdge(graphIdx, h) {
    if (!Number.isFinite(h.id) || graphIdx.halfedges.has(h.id)) return;
    graphIdx.halfedges.set(h.id, h);
    const e = h.edge === null ? null : graphIdx.edges.get(h.edge);
    if (!e) return;
    if (h.flow === "source" && e.sourceHalfEdge === null) e.sourceHalfEdge = h.id;
    else if (h.flow === "sink" && e.sinkHalfEdge === null) e.sinkHalfEdge = h.id;
  }

  function buildGraphIndex(wrap) {
    const edges = new Map(); // edgeId -> { id, source, sink, sourceHalfEdge, sinkHalfEdge, meta }
    const nodes = new Map(); // nodeId -> { id, edges: Set, meta }
    const halfedges = new Map(); // halfEdgeId -> { id, edge, node, flow, pair, meta }
    const halfMetas = [];
    wrap.querySelectorAll("[data-linnet-kind]").forEach((el) => {
      const meta = parseElementMeta(el);
      if (!meta) return;
      const o = meta.obj || {};
      if (meta.kind === "edge" || (meta.kind === "halfedge" && linnetNum(o.edge) !== null)) {
        const eid = meta.kind === "edge" ? Number(meta.id) : linnetNum(o.edge);
        const known = edges.get(eid);
        // Prefer an edge anchor's details over those of a half-edge region.
        if (!known || (meta.kind === "edge" && known.fromHalfEdge)) {
          edges.set(eid, {
            id: eid,
            source: linnetNum(o.source),
            sink: linnetNum(o.sink),
            sourceHalfEdge: null,
            sinkHalfEdge: null,
            fromHalfEdge: meta.kind === "halfedge",
            meta: { kind: "edge", id: String(eid), obj: o, entries: meta.entries },
          });
        }
      } else if (meta.kind === "node") {
        const nid = Number(meta.id);
        if (!nodes.has(nid)) nodes.set(nid, { id: nid, edges: new Set(), meta });
      }
      if (meta.kind === "halfedge") halfMetas.push(meta);
    });
    const graphIdx = { edges, nodes, halfedges };
    halfMetas.forEach((meta) => {
      const o = meta.obj || {};
      addGraphHalfEdge(graphIdx, {
        id: Number(meta.id),
        edge: linnetNum(o.edge),
        node: linnetNum(o.node),
        flow: o.flow || null,
        pair: linnetNum(o.pair),
        meta,
      });
    });
    edges.forEach((e) => {
      for (const nid of [e.source, e.sink]) {
        if (nid === null) continue;
        if (!nodes.has(nid)) {
          nodes.set(nid, { id: nid, edges: new Set(), meta: { kind: "node", id: String(nid), obj: {}, entries: [] } });
        }
        nodes.get(nid).edges.add(e.id);
      }
    });
    nodes.forEach((n) => {
      if (n.meta.obj && !n.meta.obj.edges) n.meta.obj.edges = Array.from(n.edges).sort((a, b) => a - b);
    });
    return graphIdx;
  }

  // Initial-state edges glue the two sides of a forward-scattering cross-section across
  // its seam, so they never connect vertices within one side of a cut.
  function isSeamEdge(e) {
    const o = (e.meta && e.meta.obj) || {};
    return e.source !== null && e.sink !== null && !!o["external-state"];
  }

  // The sides a cut splits the graph into: L grows from `seeds` along uncut edges and every
  // other vertex is on R. Null unless each cut edge joining two vertices runs between L and R.
  function cutSides(graphIdx, cutEdgeIds, seeds) {
    const cutSet = new Set(cutEdgeIds);
    const leftNodes = new Set(seeds);
    const queue = Array.from(leftNodes);
    while (queue.length) {
      const u = queue.shift();
      const node = graphIdx.nodes.get(u);
      if (!node) continue;
      for (const eid of node.edges) {
        if (cutSet.has(eid)) continue;
        const e = graphIdx.edges.get(eid);
        if (!e || isSeamEdge(e)) continue;
        const v = e.source === u ? e.sink : (e.sink === u ? e.source : null);
        if (v !== null && !leftNodes.has(v)) {
          leftNodes.add(v);
          queue.push(v);
        }
      }
    }
    for (const eid of cutSet) {
      const e = graphIdx.edges.get(eid);
      if (e && e.source !== null && e.sink !== null && leftNodes.has(e.source) === leftNodes.has(e.sink)) return null;
    }
    const rightNodes = new Set(Array.from(graphIdx.nodes.keys()).filter((n) => !leftNodes.has(n)));
    const leftEdges = new Set();
    const rightEdges = new Set();
    graphIdx.edges.forEach((e) => {
      if (cutSet.has(e.id)) return;
      const inL = (e.source !== null && leftNodes.has(e.source)) || (e.sink !== null && leftNodes.has(e.sink));
      if (inL) leftEdges.add(e.id);
      else rightEdges.add(e.id);
    });
    return { leftNodes, rightNodes, leftEdges, rightEdges };
  }

  // The L sides to try for a cut: the vertices of its selected half-edges. Without any, L
  // holds the first vertex if that separates the graph, else one end of a cut edge, so that
  // whether a cut separates does not depend on the vertex numbering. A cut through legs
  // alone separates nothing.
  function cutSeeds(graphIdx, spec) {
    const crossed = spec.edges
      .map((eid) => graphIdx.edges.get(eid))
      .find((e) => e && e.source !== null && e.sink !== null);
    if (spec.contradictory || !crossed) return [];
    const seeds = (spec.seeds || []).filter((n) => graphIdx.nodes.has(n));
    return seeds.length
      ? [seeds]
      : [Math.min(...graphIdx.nodes.keys()), crossed.source, crossed.sink].map((n) => [n]);
  }

  function emptyCutSides() {
    return { leftNodes: new Set(), rightNodes: new Set(), leftEdges: new Set(), rightEdges: new Set() };
  }

  // Whether the drawing carries physics metadata (a Feynman diagram, not a bare graph).
  function graphHasPhysics(graphIdx) {
    return Array.from(graphIdx.edges.values()).some((e) => {
      const o = (e.meta && e.meta.obj) || {};
      return o.particle !== undefined || o.pdg !== undefined;
    });
  }

  // Valid Python for a cut `{ edges, halfEdges, oriented }`: a diagram renders it through
  // `DiagramStyle(cut_edges=...)`, a bare graph selects its edges. An oriented cut also
  // records its L-side half-edges, which `DiagramStyle` does not take.
  function cutPythonSnippet(cut, physics) {
    const edges = `[${cut.edges.join(", ")}]`;
    const call = physics
      ? `diagram.render(style=DiagramStyle(cut_edges=${edges}))`
      : `graph.subgraph(edges=${edges})`;
    return cut.oriented
      ? `cut_half_edges = [${cut.halfEdges.join(", ")}]  # oriented cut: L-side half-edges\n${call}`
      : call;
  }

  // Valid Python selecting `{ nodes, edges, half_edges }` (empty lists omitted).
  function subgraphPythonSnippet(sel, physics) {
    const args = Object.entries(sel)
      .filter(([, ids]) => ids.length)
      .map(([k, ids]) => `${k}=[${ids.join(", ")}]`)
      .join(", ");
    return `${physics ? "diagram" : "graph"}.subgraph(${args})`;
  }

  // Positions `{ l, r }` of a cut edge's L-side and R-side vertices (either may be null).
  function cutEdgeSidePoints(graphIdx, sides, eid, nodePos) {
    const e = graphIdx.edges.get(eid);
    if (!e || !sides) return null;
    let l = null, r = null;
    for (const nid of [e.source, e.sink]) {
      if (nid === null) continue;
      if (!l && sides.leftNodes.has(nid)) l = nodePos(nid);
      else if (!r && sides.rightNodes.has(nid)) r = nodePos(nid);
    }
    return l || r ? { l, r } : null;
  }

  // Flag wing side of an oriented cut through `curvePts` (SVG coordinates; the k-th cut
  // edge crosses at curvePts[k + 1] with vertex positions sidePts[k]). The wing takes the
  // right-hand normal (-dy, dx) for +1 and its mirror for -1, chosen to point from L across
  // the cut into R: the +1 crossing direction of the L -> R oriented cut edges, like the
  // default static `CutOverlay` flag.
  function orientedFlagSide(curvePts, sidePts) {
    let score = 0;
    sidePts.forEach((s, k) => {
      if (!s) return;
      const i = k + 1;
      const a = curvePts[Math.max(0, i - 1)];
      const b = curvePts[Math.min(curvePts.length - 1, i + 1)];
      const p = curvePts[i];
      const tx = b[0] - a[0], ty = b[1] - a[1];
      const tl = Math.hypot(tx, ty);
      if (!p || tl < 1e-6) return;
      const nx = -ty / tl, ny = tx / tl;
      if (s.l) score += (s.l[0] - p[0]) * nx + (s.l[1] - p[1]) * ny;
      if (s.r) score -= (s.r[0] - p[0]) * nx + (s.r[1] - p[1]) * ny;
    });
    return score > 0 ? -1 : 1;
  }

  // Pennant flag triangle at `tip` along the unit direction (dx, dy), its wing on `side`.
  function cutFlagD(tip, dx, dy, hoist, fly, side) {
    const nx = -dy * side, ny = dx * side;
    const base = [tip[0] - dx * hoist, tip[1] - dy * hoist];
    const mid = [(tip[0] + base[0]) * 0.5, (tip[1] + base[1]) * 0.5];
    const wing = [mid[0] + nx * fly, mid[1] + ny * fly];
    return `M${tip[0].toFixed(2)},${tip[1].toFixed(2)} L${base[0].toFixed(2)},${base[1].toFixed(2)} L${wing[0].toFixed(2)},${wing[1].toFixed(2)} Z`;
  }

  // Where a cut crosses an edge's carriers, `{ p, t }`: the gap between split halves, else
  // the midpoint, with the edge's unit tangent `t` there (null when degenerate).
  function carrierCrossing(paths) {
    const unit = (dx, dy) => {
      const l = Math.hypot(dx, dy);
      return l > 1e-6 ? [dx / l, dy / l] : null;
    };
    const tangentAt = (path, s) => {
      const total = path.getTotalLength();
      const q0 = path.getPointAtLength(Math.max(0, s - 0.5));
      const q1 = path.getPointAtLength(Math.min(total, s + 0.5));
      return unit(q1.x - q0.x, q1.y - q0.y);
    };
    try {
      if (paths.length >= 2) {
        const a = paths[0], b = paths[paths.length - 1];
        const la = a.getTotalLength();
        const pa = a.getPointAtLength(la);
        const pb = b.getPointAtLength(0);
        return {
          p: [(pa.x + pb.x) * 0.5, (pa.y + pb.y) * 0.5],
          t: unit(pb.x - pa.x, pb.y - pa.y) || tangentAt(a, la),
        };
      }
      if (paths.length === 1) {
        const mid = paths[0].getTotalLength() * 0.5;
        const q = paths[0].getPointAtLength(mid);
        return { p: [q.x, q.y], t: tangentAt(paths[0], mid) };
      }
    } catch (_) {}
    return null;
  }

  // Unit direction of a cut through one edge with unit tangent `t`: perpendicular to the
  // edge (so the oriented flag side is well defined), pointing up the page like the
  // bottom-to-top multi-edge cuts. Vertical without a tangent.
  function singleEdgeCutDir(t) {
    if (!t) return [0, -1];
    let dx = -t[1], dy = t[0];
    if (dy > 1e-9 || (Math.abs(dy) <= 1e-9 && dx < 0)) { dx = -dx; dy = -dy; }
    return [dx, dy];
  }

  // Edge ids of a cut as one comparable string, like the renderer's `data-linnet-cut-edges`.
  function cutKey(edgeIds) {
    return Array.from(new Set(edgeIds)).sort((a, b) => a - b).join(",");
  }

  // Static cut overlays (curve, flag, puncture) an active user cut replaces carry this
  // attribute while hidden.
  const CUT_REPLACED_ATTR = "data-linnest-cut-replaced";

  function restoreReplacedStaticCuts(root) {
    root.querySelectorAll(`[${CUT_REPLACED_ATTR}]`).forEach((el) => {
      el.removeAttribute(CUT_REPLACED_ATTR);
      el.style.removeProperty("visibility");
    });
  }

  // Hide the static cut over exactly the edges in `edgeIds`. The renderer groups its marks
  // and names those edges, so none lingers under the user cut and no other dashed drawing
  // is mistaken for one.
  function hideReplacedStaticCut(svg, edgeIds) {
    const key = cutKey(edgeIds);
    svg.querySelectorAll('[data-linnet-cut-overlay="true"]').forEach((el) => {
      if (el.getAttribute("data-linnet-cut-edges") !== key) return;
      el.setAttribute(CUT_REPLACED_ATTR, "true");
      el.style.visibility = "hidden";
    });
  }

  function staticNodeCenter(svg, nid) {
    const el = svg.querySelector(`[data-linnet-node="${CSS.escape(String(nid))}"]`);
    if (!el) return null;
    if (el.cx && el.cx.baseVal) return [el.cx.baseVal.value, el.cy.baseVal.value];
    try {
      const b = el.getBBox();
      return [b.x + b.width * 0.5, b.y + b.height * 0.5];
    } catch (_) {
      return null;
    }
  }

  // Red dashed cut curve over the static SVG. Only oriented cuts (built from half-edges)
  // carry a flag; an unoriented edge cut has none.
  function drawInteractiveCutOverlay(wrap, cut, graphIdx) {
    wrap.querySelectorAll(".linnest-user-cut").forEach((el) => el.remove());
    restoreReplacedStaticCuts(wrap);
    if (!cut || !cut.edges || !cut.edges.length) return;
    wrap.querySelectorAll(".stage:not([hidden]) svg").forEach((svg) => {
      const mids = [];
      for (const eid of cut.edges) {
        const c = carrierCrossing(edgeCarrierPaths(svg, "edge", eid));
        if (c) mids.push({ eid, p: c.p, t: c.t });
      }
      if (!mids.length) return;
      hideReplacedStaticCut(svg, cut.edges);
      mids.sort((a, b) => b.p[1] - a.p[1]);
      const first = mids[0].p, last = mids[mids.length - 1].p;
      let [dx, dy] = mids.length === 1 ? singleEdgeCutDir(mids[0].t) : [0, -1];
      if (mids.length >= 2) {
        const len = Math.hypot(last[0] - first[0], last[1] - first[1]);
        if (len > 1) { dx = (last[0] - first[0]) / len; dy = (last[1] - first[1]) / len; }
      }
      const ext = 18;
      const start = [first[0] - dx * ext, first[1] - dy * ext];
      const end = [last[0] + dx * ext, last[1] + dy * ext];
      const pts = [start, ...mids.map((m) => m.p), end];
      let d = `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)}`;
      for (let i = 1; i < pts.length; i++) d += ` L${pts[i][0].toFixed(2)},${pts[i][1].toFixed(2)}`;
      const g = document.createElementNS("http://www.w3.org/2000/svg", "g");
      g.setAttribute("class", "linnest-user-cut");
      g.setAttribute("data-oriented", cut.oriented ? "true" : "false");
      const curve = document.createElementNS("http://www.w3.org/2000/svg", "path");
      curve.setAttribute("d", d);
      curve.setAttribute("fill", "none");
      curve.setAttribute("stroke", "#dc2626");
      curve.setAttribute("stroke-width", "1.6");
      curve.setAttribute("stroke-dasharray", "4 3");
      curve.setAttribute("stroke-linecap", "round");
      const punc = document.createElementNS("http://www.w3.org/2000/svg", "circle");
      punc.setAttribute("cx", start[0].toFixed(2));
      punc.setAttribute("cy", start[1].toFixed(2));
      punc.setAttribute("r", "3.8");
      punc.setAttribute("fill", "var(--linnet-surface, #ffffff)");
      punc.setAttribute("stroke", "#dc2626");
      punc.setAttribute("stroke-width", "1.4");
      g.append(curve, punc);
      if (cut.oriented) {
        const sidePts = mids.map(({ eid }) =>
          cutEdgeSidePoints(graphIdx, cut.sides, eid, (nid) => staticNodeCenter(svg, nid)));
        const flag = document.createElementNS("http://www.w3.org/2000/svg", "path");
        flag.setAttribute("class", "linnest-cut-flag");
        flag.setAttribute("d", cutFlagD(end, dx, dy, 8.5, 7.0, orientedFlagSide(pts, sidePts)));
        flag.setAttribute("fill", "#dc2626");
        g.append(flag);
      }
      svg.appendChild(g);
    });
  }

  function bindStageInspector(card, wrap, getOutput) {
    const graphIdx = buildGraphIndex(wrap);
    const selected = new Map(); // key -> meta
    let focusDim = false;
    // null | { edges: number[], halfEdges: number[], oriented, part: "ALL"|"C"|"L"|"R", sides }
    let activeCut = null;
    let lastInspectorKey = "";
    const selBar = card.querySelector(".sel-bar");
    const selCount = selBar && selBar.querySelector(".sel-count");
    const selChips = selBar && selBar.querySelector(".sel-chips");
    const cutSeg = selBar && selBar.querySelector(".cut-seg");
    const cutSegBtns = cutSeg ? Array.from(cutSeg.querySelectorAll(".cut-seg-btn")) : [];
    const selCutBtn = selBar && selBar.querySelector(".sel-cut-btn");
    const selGrowBtn = selBar && selBar.querySelector(".sel-grow-btn");
    const selInvertBtn = selBar && selBar.querySelector(".sel-invert-btn");
    const selPinBtn = selBar && selBar.querySelector(".sel-pin-btn");
    const selFocusBtn = selBar && selBar.querySelector(".sel-focus-btn");
    const selCopyBtn = selBar && selBar.querySelector(".sel-copy-btn");
    const selClearBtn = selBar && selBar.querySelector(".sel-clear-btn");
    const changeListeners = [];
    let pinSelectedHandler = null;

    const selectedEdgeIds = () => {
      const ids = [];
      selected.forEach((m) => {
        if (m.kind === "edge") ids.push(Number(m.id));
        else if (m.kind === "halfedge" && m.obj && m.obj.edge !== undefined && m.obj.edge !== null) {
          const eid = Number(m.obj.edge);
          if (!ids.includes(eid)) ids.push(eid);
        }
      });
      return ids.sort((a, b) => a - b);
    };

    // Index a half-edge known only from its meta (e.g. a live-only view without static anchors).
    const rememberHalfEdge = (meta) => {
      if (!meta || meta.kind !== "halfedge") return;
      const o = meta.obj || {};
      addGraphHalfEdge(graphIdx, {
        id: Number(meta.id),
        edge: linnetNum(o.edge),
        node: linnetNum(o.node),
        flow: o.flow || null,
        pair: linnetNum(o.pair),
        meta,
      });
    };

    // The cut spanned by the selection. Selected half-edges orient it: their attached
    // vertices seed the L side. Every cut edge needs one, so plain edges, alone or mixed in,
    // leave the cut unoriented. Both halves of one edge contradict each other.
    const cutFromSelection = () => {
      const edges = new Set();
      const halfByEdge = new Map();
      let contradictory = false;
      selected.forEach((m) => {
        if (m.kind === "edge") {
          edges.add(Number(m.id));
        } else if (m.kind === "halfedge") {
          rememberHalfEdge(m);
          const h = graphIdx.halfedges.get(Number(m.id));
          if (!h || h.edge === null) return;
          edges.add(h.edge);
          const prev = halfByEdge.get(h.edge);
          if (!prev) halfByEdge.set(h.edge, h);
          else if (prev.id !== h.id) contradictory = true;
        }
      });
      const halves = Array.from(halfByEdge.values());
      return {
        edges: Array.from(edges).sort((a, b) => a - b),
        halfEdges: halves.map((h) => h.id).sort((a, b) => a - b),
        seeds: halves.map((h) => h.node).filter((n) => n !== null),
        oriented: !contradictory && halves.length > 0 && halves.length === edges.size
          && halves.every((h) => h.node !== null),
        contradictory,
      };
    };

    // Selection mirrors the active cut part: the L or R edges, or the cut itself (its
    // orienting half-edges plus the remaining cut edges).
    const selectCutPart = () => {
      selected.clear();
      const s = activeCut.sides;
      if (activeCut.part === "L" || activeCut.part === "R") {
        (activeCut.part === "L" ? s.leftEdges : s.rightEdges).forEach((eid) => {
          const e = graphIdx.edges.get(eid);
          if (e) selected.set(`edge:${eid}`, e.meta);
        });
        return;
      }
      const orientedEdges = new Set();
      activeCut.halfEdges.forEach((hid) => {
        const h = graphIdx.halfedges.get(hid);
        if (!h) return;
        selected.set(`halfedge:${hid}`, h.meta);
        orientedEdges.add(h.edge);
      });
      activeCut.edges.forEach((eid) => {
        const e = graphIdx.edges.get(eid);
        if (e && !orientedEdges.has(eid)) selected.set(`edge:${eid}`, e.meta);
      });
    };

    const syncSelectionVisuals = () => {
      // A pinned card never outlives the selection of its element.
      if (popPin && popPin.card === card && !selected.has(popPin.key)) closePopover();
      wrap.querySelectorAll(".linnest-selected-glow, .linnest-cut-glow-l, .linnest-cut-glow-r, .linnest-cut-glow-c").forEach((el) => el.remove());
      wrap.querySelectorAll(".is-selected-node").forEach((el) => el.classList.remove("is-selected-node"));
      if (activeCut) {
        drawInteractiveCutOverlay(wrap, activeCut, graphIdx);
        const s = activeCut.sides;
        if (activeCut.part === "L" || activeCut.part === "ALL") {
          s.leftEdges.forEach((eid) => appendCarrierGlow(wrap, "edge", eid, "linnest-cut-glow-l", 6));
        }
        if (activeCut.part === "R" || activeCut.part === "ALL") {
          s.rightEdges.forEach((eid) => appendCarrierGlow(wrap, "edge", eid, "linnest-cut-glow-r", 6));
        }
        activeCut.edges.forEach((eid) => appendCarrierGlow(wrap, "edge", eid, "linnest-cut-glow-c", 6));
      } else {
        drawInteractiveCutOverlay(wrap, null, graphIdx);
        selected.forEach((meta) => {
          appendCarrierGlow(wrap, meta.kind, meta.id, "linnest-selected-glow", 5);
        });
      }
      wrap.classList.toggle("is-focus-dim", focusDim && (selected.size > 0 || !!activeCut));
      if (selFocusBtn) selFocusBtn.classList.toggle("is-active", focusDim && (selected.size > 0 || !!activeCut));
      if (selCutBtn) {
        selCutBtn.classList.toggle("is-active", !!activeCut);
        selCutBtn.title = activeCut
          ? (activeCut.separating
            ? `Clear the ${activeCut.oriented ? "oriented" : "unoriented"} cut`
            : "Clear the cut (it does not separate the graph, so it has no sides or flag)")
          : (cutFromSelection().oriented
            ? "Oriented cut: the selected half-edges' vertices form the L side (flagged)"
            : "Unoriented cut across the selected edges (no flag) · select a half-edge of each cut edge to orient it");
      }
      if (cutSeg) {
        cutSeg.hidden = !activeCut;
        if (activeCut) {
          const s = activeCut.sides;
          cutSegBtns.forEach((b) => {
            const p = b.dataset.cutPart;
            b.classList.toggle("is-active", p === activeCut.part);
            // A non-separating cut has no L or R side to show.
            b.hidden = !activeCut.separating && p !== "C";
            if (p === "L") b.textContent = `L (${s.leftEdges.size})`;
            else if (p === "C") b.textContent = `Cut (${activeCut.edges.length})`;
            else if (p === "R") b.textContent = `R (${s.rightEdges.size})`;
          });
        }
      }
      if (selBar && selCount && selChips) {
        if (selected.size === 0 && !activeCut) {
          selBar.hidden = true;
          selChips.innerHTML = "";
        } else {
          selBar.hidden = false;
          selCount.textContent = !activeCut
            ? `Subgraph (${selected.size})`
            : (activeCut.separating
              ? `${activeCut.oriented ? "Oriented cut" : "Cut"} (${activeCut.edges.length})`
              : "Cut (not separating)");
          selChips.innerHTML = "";
          selected.forEach((meta, key) => {
            const chip = document.createElement("button");
            chip.type = "button";
            chip.className = "sel-chip";
            chip.textContent = `${shortKindPrefix(meta.kind)}${meta.id} ×`;
            chip.title = `Click to remove ${meta.kind} #${meta.id}`;
            chip.addEventListener("mouseenter", () => setLinkedHover(wrap, meta.kind, meta.id));
            chip.addEventListener("mouseleave", () => setLinkedHover(wrap, null, null));
            chip.addEventListener("click", () => {
              selected.delete(key);
              activeCut = null;
              if (selected.size === 0) focusDim = false;
              syncSelectionVisuals();
              renderSelectionFallback();
            });
            selChips.appendChild(chip);
          });
        }
      }
      const detail = {
        edges: [],
        halfedges: [],
        nodes: [],
        cut: activeCut ? activeCut.edges : null,
        cutHalfEdges: activeCut ? activeCut.halfEdges : null,
        cutOriented: activeCut ? activeCut.oriented : null,
      };
      selected.forEach((meta) => {
        const n = Number(meta.id);
        if (meta.kind === "edge") detail.edges.push(n);
        else if (meta.kind === "halfedge") detail.halfedges.push(n);
        else if (meta.kind === "node") detail.nodes.push(n);
      });
      card.dispatchEvent(new CustomEvent("linnest:select", { bubbles: true, detail }));
      changeListeners.forEach((fn) => { try { fn(); } catch (_) {} });
    };

    const renderSelectionFallback = () => {
      if (selected.size === 0) {
        lastInspectorKey = "";
        renderInspector(getOutput(), null, false);
        return;
      }
      const last = Array.from(selected.values())[selected.size - 1];
      lastInspectorKey = `sel:${last.kind}:${last.id}`;
      renderInspector(getOutput(), last, true, clearSelection);
    };

    // Click or keyboard activation of an element: selecting it pins its card, and
    // deselecting it closes the card.
    const toggleSelected = (meta, ev) => {
      activeCut = null;
      const key = `${meta.kind}:${meta.id}`;
      if (ev.shiftKey) {
        if (selected.has(key)) selected.delete(key);
        else selected.set(key, meta);
      } else {
        const onlyThis = selected.size === 1 && selected.has(key);
        selected.clear();
        if (!onlyThis) selected.set(key, meta);
      }
      if (selected.size === 0) focusDim = false;
      if (selected.has(key)) pinPopover(card, meta, ev);
      else closePopover();
      syncSelectionVisuals();
      renderSelectionFallback();
    };

    const clearSelection = () => {
      selected.clear();
      activeCut = null;
      focusDim = false;
      syncSelectionVisuals();
      renderSelectionFallback();
    };

    // `spec`: { edges, halfEdges, seeds, oriented, contradictory } from `cutFromSelection`
    // (or unoriented `{ edges }` for a card's pre-existing cut tags). A cut with an edge that
    // does not run between its sides has no sides and no flag.
    const activateCut = (spec) => {
      if (!spec || !spec.edges.length) return;
      let sides = null;
      for (const seeds of cutSeeds(graphIdx, spec)) sides = sides || cutSides(graphIdx, spec.edges, seeds);
      const separating = !!sides;
      const oriented = separating && !!spec.oriented;
      activeCut = {
        edges: spec.edges,
        halfEdges: oriented ? spec.halfEdges : [],
        oriented,
        separating,
        part: "ALL",
        sides: sides || emptyCutSides(),
      };
      selectCutPart();
      syncSelectionVisuals();
      renderSelectionFallback();
    };

    if (selCutBtn) {
      selCutBtn.addEventListener("click", () => {
        if (activeCut) {
          activeCut = null;
          syncSelectionVisuals();
          return;
        }
        activateCut(cutFromSelection());
      });
    }
    cutSegBtns.forEach((b) => {
      b.addEventListener("click", () => {
        if (!activeCut) return;
        const part = b.dataset.cutPart;
        activeCut.part = activeCut.part === part ? "ALL" : part;
        selectCutPart();
        syncSelectionVisuals();
        renderSelectionFallback();
      });
    });
    if (selGrowBtn) {
      selGrowBtn.addEventListener("click", () => {
        activeCut = null;
        const frontierNodes = new Set();
        selected.forEach((m) => {
          if (m.kind === "node") frontierNodes.add(Number(m.id));
          else if (m.kind === "edge" || m.kind === "halfedge") {
            const eid = m.kind === "edge" ? Number(m.id) : Number(m.obj && m.obj.edge);
            const e = graphIdx.edges.get(eid);
            if (e) {
              if (e.source !== null) frontierNodes.add(e.source);
              if (e.sink !== null) frontierNodes.add(e.sink);
            }
          }
        });
        frontierNodes.forEach((nid) => {
          const n = graphIdx.nodes.get(nid);
          if (!n) return;
          selected.set(`node:${nid}`, n.meta);
          n.edges.forEach((eid) => {
            const e = graphIdx.edges.get(eid);
            if (e) selected.set(`edge:${eid}`, e.meta);
          });
        });
        syncSelectionVisuals();
        renderSelectionFallback();
      });
    }
    if (selInvertBtn) {
      selInvertBtn.addEventListener("click", () => {
        activeCut = null;
        const curEdges = new Set(selectedEdgeIds());
        selected.clear();
        graphIdx.edges.forEach((e, eid) => {
          if (!curEdges.has(eid)) selected.set(`edge:${eid}`, e.meta);
        });
        syncSelectionVisuals();
        renderSelectionFallback();
      });
    }
    if (selFocusBtn) {
      selFocusBtn.addEventListener("click", () => {
        focusDim = !focusDim;
        syncSelectionVisuals();
      });
    }
    if (selCopyBtn) {
      selCopyBtn.addEventListener("click", async () => {
        const physics = graphHasPhysics(graphIdx);
        let snippet;
        if (activeCut) {
          snippet = cutPythonSnippet(activeCut, physics);
        } else {
          const sel = { nodes: [], edges: [], half_edges: [] };
          selected.forEach((m) => {
            const key = m.kind === "node" ? "nodes" : m.kind === "edge" ? "edges" : m.kind === "halfedge" ? "half_edges" : null;
            if (key) sel[key].push(Number(m.id));
          });
          Object.values(sel).forEach((ids) => ids.sort((a, b) => a - b));
          snippet = subgraphPythonSnippet(sel, physics);
        }
        try {
          await navigator.clipboard.writeText(snippet);
          flashButton(selCopyBtn, "Copied");
        } catch (_) {}
      });
    }
    if (selPinBtn) {
      selPinBtn.addEventListener("click", () => {
        if (!pinSelectedHandler) return;
        const nodeIds = new Set();
        selected.forEach((m) => {
          if (m.kind === "node") nodeIds.add(Number(m.id));
          else if (m.kind === "edge" || m.kind === "halfedge") {
            const eid = m.kind === "edge" ? Number(m.id) : Number(m.obj && m.obj.edge);
            const e = graphIdx.edges.get(eid);
            if (e) {
              if (e.source !== null) nodeIds.add(e.source);
              if (e.sink !== null) nodeIds.add(e.sink);
            }
          }
        });
        if (nodeIds.size) {
          pinSelectedHandler(Array.from(nodeIds));
          flashButton(selPinBtn, `Pinned ${nodeIds.size}`);
        }
      });
    }
    if (selClearBtn) selClearBtn.addEventListener("click", clearSelection);
    card._clearSelection = clearSelection;
    card._hasSelection = () => selected.size > 0 || !!activeCut;
    card._resyncSelection = syncSelectionVisuals;
    card._sel = {
      // `fallbackMeta` describes entities the static anchors lack (live-only half-edges).
      selectEntity(kind, id, ev, fallbackMeta) {
        let meta = card._sel.getMeta(kind, id);
        if (!meta && fallbackMeta) {
          rememberHalfEdge(fallbackMeta);
          meta = card._sel.getMeta(kind, id) || fallbackMeta;
        }
        toggleSelected(meta || { kind, id: String(id), obj: {}, entries: [] }, ev);
      },
      isSelected(meta) { return selected.has(`${meta.kind}:${meta.id}`); },
      clear: clearSelection,
      // Whole selected edges, selected half-edges (glowed on their own), and vertices.
      getState() {
        const edgeIds = new Set();
        const halfEdgeIds = new Set();
        const nodeIds = new Set();
        selected.forEach((m) => {
          if (m.kind === "edge") edgeIds.add(Number(m.id));
          else if (m.kind === "halfedge") halfEdgeIds.add(Number(m.id));
          else if (m.kind === "node") nodeIds.add(Number(m.id));
        });
        return { edgeIds, halfEdgeIds, nodeIds, focusDim, activeCut };
      },
      getMeta(kind, id) {
        const numId = Number(id);
        if (kind === "edge" && graphIdx.edges.has(numId)) return graphIdx.edges.get(numId).meta;
        if (kind === "node" && graphIdx.nodes.has(numId)) return graphIdx.nodes.get(numId).meta;
        if (kind === "halfedge" && graphIdx.halfedges.has(numId)) return graphIdx.halfedges.get(numId).meta;
        return null;
      },
      // Index half-edge metas (`kind: "halfedge"`, obj with edge/node/flow/pair) that the
      // static anchors lack, e.g. from a live layout trace.
      registerHalfEdges(metas) { metas.forEach(rememberHalfEdge); },
      onChange(fn) { changeListeners.push(fn); },
      setPinHandler(fn) { pinSelectedHandler = fn; },
      setLiveVisible(isLive) { if (selPinBtn) selPinBtn.hidden = !isLive; },
    };

    // Add a one-click "✂ Cut" pill in the tag row if the card already lists cut edge tags (e.g. e3, e5).
    const tagRow = card.querySelector(".tag-row");
    if (tagRow) {
      const cardCutEdges = (card.dataset.tags || "")
        .split(",")
        .filter((t) => /^e\d+$/.test(t))
        .map((t) => Number(t.slice(1)))
        .filter((eid) => graphIdx.edges.has(eid));
      if (cardCutEdges.length) {
        const cutPill = document.createElement("button");
        cutPill.type = "button";
        cutPill.className = "tag is-cut-action";
        cutPill.textContent = `✂ Inspect cut (${cardCutEdges.map((e) => "e" + e).join(", ")})`;
        cutPill.title = "Inspect L-side, Cut edges, and R-side subgraphs";
        cutPill.addEventListener("click", (ev) => {
          ev.stopPropagation();
          // Tags list plain edges: inspect them as an unoriented cut, which replaces a
          // physical cut drawing over the same edges (flag included) while active.
          activateCut({ edges: cardCutEdges, oriented: false });
        });
        tagRow.appendChild(cutPill);
      }
    }

    const hover = (ev) => {
      const target = ev.target.closest("[data-linnet-kind]");
      const meta = parseElementMeta(target);
      setLinkedHover(wrap, meta && meta.kind, meta && meta.id);
      if (meta) {
        const key = `hov:${meta.kind}:${meta.id}`;
        if (key !== lastInspectorKey) {
          lastInspectorKey = key;
          renderInspector(getOutput(), meta, selected.has(`${meta.kind}:${meta.id}`), clearSelection);
        }
        showPopover(meta, ev, selected.has(`${meta.kind}:${meta.id}`));
      } else {
        hidePopover();
      }
    };
    wrap.addEventListener("mouseover", hover);
    wrap.addEventListener("pointermove", (ev) => {
      // Motion also brings back the card of an element under a dismissed one.
      if (popEl.hidden) hover(ev);
      else if (!popPin) positionPopover(ev.clientX, ev.clientY);
    });
    wrap.addEventListener("mouseleave", () => {
      setLinkedHover(wrap, null, null);
      hidePopover();
      renderSelectionFallback();
    });
    // Direct drag >= 4px on static SVG immediately hands off into live ImPrEd WASM when available.
    wrap.addEventListener("pointerdown", (ev) => {
      if (ev.button !== 0 || !card._startLiveFromStatic) return;
      const target = ev.target.closest("[data-linnet-kind]");
      if (!target) return;
      const sx = ev.clientX, sy = ev.clientY;
      const onMove = (me) => {
        if (Math.hypot(me.clientX - sx, me.clientY - sy) >= 4) {
          cleanup();
          card._startLiveFromStatic();
        }
      };
      const cleanup = () => {
        window.removeEventListener("pointermove", onMove);
        window.removeEventListener("pointerup", cleanup);
        window.removeEventListener("pointercancel", cleanup);
      };
      window.addEventListener("pointermove", onMove);
      window.addEventListener("pointerup", cleanup);
      window.addEventListener("pointercancel", cleanup);
    });
    wrap.addEventListener("click", (ev) => {
      const target = ev.target.closest("[data-linnet-kind]");
      const meta = parseElementMeta(target);
      if (meta) toggleSelected(meta, ev);
      else if (selected.size > 0 || activeCut) clearSelection();
    });
    wrap.addEventListener("keydown", (ev) => {
      const meta = ev.key === "Enter" || ev.key === " " ? parseElementMeta(ev.target.closest("[data-linnet-kind]")) : null;
      if (!meta) return;
      ev.preventDefault();
      toggleSelected(meta, ev);
    });
  }

  function activeSvgMarkup(card) {
    const wrap = (modalState && modalState.card === card)
      ? modalState.wrap
      : card.querySelector(".stage-wrap");
    if (!wrap) return null;
    const st = wrap.querySelector(".stage:not([hidden]) svg");
    if (!st) return null;
    const hoisted = document.querySelectorAll("style[data-linnest-hoisted]");
    if (!hoisted.length) return st.outerHTML;
    const clone = st.cloneNode(true);
    for (let i = hoisted.length - 1; i >= 0; i--) {
      const styleEl = document.createElementNS(SVG_NS, "style");
      styleEl.textContent = hoisted[i].textContent || "";
      clone.insertBefore(styleEl, clone.firstChild);
    }
    return new XMLSerializer().serializeToString(clone);
  }

  function flashButton(btn, label) {
    const prev = btn.textContent;
    btn.textContent = label;
    setTimeout(() => { btn.textContent = prev; }, 1100);
  }

  document.querySelectorAll(".card").forEach((card) => {
    const wrap = card.querySelector(".stage-wrap");
    const inspector = card.querySelector(".inspector");
    if (wrap) {
      bindStageInspector(card, wrap, () => (modalState && modalState.card === card ? modalInspector : inspector));
    }
    const copySvg = card.querySelector(".copy-svg-btn");
    if (copySvg) {
      copySvg.addEventListener("click", async () => {
        const svg = activeSvgMarkup(card);
        if (!svg) return;
        try {
          await navigator.clipboard.writeText(svg);
          flashButton(copySvg, "Copied");
        } catch (_) {
          flashButton(copySvg, "No clipboard");
        }
      });
    }
    const dlSvg = card.querySelector(".dl-svg-btn");
    if (dlSvg) {
      dlSvg.addEventListener("click", () => {
        const svg = activeSvgMarkup(card);
        if (!svg) return;
        const blob = new Blob([svg], { type: "image/svg+xml;charset=utf-8" });
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url;
        a.download = (card.dataset.cardId || "diagram") + ".svg";
        a.click();
        setTimeout(() => URL.revokeObjectURL(url), 1000);
      });
    }
    const copyMeta = card.querySelector(".copy-meta-btn");
    if (copyMeta && inspector) {
      copyMeta.addEventListener("click", async () => {
        const txt = inspector.dataset.plainMeta || inspector.textContent || "";
        try {
          await navigator.clipboard.writeText(txt);
          flashButton(copyMeta, "Copied");
        } catch (_) {}
      });
    }
    const expand = card.querySelector(".expand-btn");
    if (expand) expand.addEventListener("click", () => openModalForCard(card));
  });

  if (modalCopyMeta && modalInspector) {
    modalCopyMeta.addEventListener("click", async () => {
      const txt = modalInspector.dataset.plainMeta || modalInspector.textContent || "";
      try {
        await navigator.clipboard.writeText(txt);
        flashButton(modalCopyMeta, "Copied");
      } catch (_) {}
    });
  }

  // Interactive Expand modal: reparent live .stage-wrap (zero ID duplication) + viewBox pan/zoom.
  function syncModalViewButtons(card) {
    if (!modalViews) return;
    modalViews.innerHTML = "";
    const tabs = Array.from(card.querySelectorAll(".view-tab"));
    tabs.forEach((tab) => {
      const b = document.createElement("button");
      b.type = "button";
      b.className = "btn" + (tab.classList.contains("is-active") ? " is-active" : "");
      b.textContent = tab.textContent;
      b.addEventListener("click", () => switchCardView(card, tab.dataset.viewLabel, true));
      modalViews.appendChild(b);
    });
  }

  function modalSvgs() {
    if (!modalState) return [];
    return Array.from(modalState.wrap.querySelectorAll(".stage:not([hidden]) svg"));
  }

  function ensureBaseViewBox(svg) {
    if (!svg.dataset.origVb) {
      const vb = svg.getAttribute("viewBox");
      if (vb) {
        svg.dataset.origVb = vb;
      } else {
        const box = svg.getBBox();
        svg.dataset.origVb = `${box.x} ${box.y} ${Math.max(box.width, 1)} ${Math.max(box.height, 1)}`;
      }
    }
    return svg.dataset.origVb.split(/[\s,]+/).map(Number);
  }

  function applyModalViewBox(svg, x, y, w, h) {
    svg.setAttribute("viewBox", `${x.toFixed(3)} ${y.toFixed(3)} ${w.toFixed(3)} ${h.toFixed(3)}`);
    followPin();
  }

  function resetModalZoom() {
    if (!modalState) return;
    modalState.zoom = 1.0;
    modalSvgs().forEach((svg) => {
      const [x, y, w, h] = ensureBaseViewBox(svg);
      applyModalViewBox(svg, x, y, w, h);
    });
    if (zoomFitBtn) zoomFitBtn.textContent = "100%";
  }

  function zoomModal(factor, clientX, clientY) {
    if (!modalState) return;
    const svgs = modalSvgs();
    if (!svgs.length) return;
    const nextZoom = Math.min(8, Math.max(0.4, modalState.zoom * factor));
    const ratio = modalState.zoom / nextZoom;
    modalState.zoom = nextZoom;
    svgs.forEach((svg) => {
      ensureBaseViewBox(svg);
      const [vx, vy, vw, vh] = svg.getAttribute("viewBox").split(/[\s,]+/).map(Number);
      const rect = svg.getBoundingClientRect();
      const fx = clientX !== undefined && rect.width > 0 ? (clientX - rect.left) / rect.width : 0.5;
      const fy = clientY !== undefined && rect.height > 0 ? (clientY - rect.top) / rect.height : 0.5;
      const nw = vw * ratio;
      const nh = vh * ratio;
      const nx = vx + (vw - nw) * fx;
      const ny = vy + (vh - nh) * fy;
      applyModalViewBox(svg, nx, ny, nw, nh);
    });
    if (zoomFitBtn) zoomFitBtn.textContent = Math.round(modalState.zoom * 100) + "%";
  }

  function restoreModalWrap() {
    closePopover();
    if (!modalState) return;
    resetModalZoom();
    if (modalState.panCleanup) modalState.panCleanup();
    modalState.slot.appendChild(modalState.wrap);
    modalState = null;
  }

  function openModalForCard(card) {
    if (!modal || !modalHost) return;
    restoreModalWrap();
    const slot = card.querySelector(".stage-slot");
    const wrap = card.querySelector(".stage-wrap");
    if (!slot || !wrap) return;
    // If card is showing trace panel, reveal stage-slot behind the modal.
    modalHost.innerHTML = "";
    modalHost.appendChild(wrap);

    let dragging = false;
    let lastX = 0;
    let lastY = 0;
    const onWheel = (ev) => {
      ev.preventDefault();
      zoomModal(ev.deltaY < 0 ? 1.15 : 1 / 1.15, ev.clientX, ev.clientY);
    };
    const onDown = (ev) => {
      if (ev.button !== 0 || ev.target.closest("[data-linnet-kind]")) return;
      dragging = true;
      lastX = ev.clientX;
      lastY = ev.clientY;
      wrap.classList.add("is-panning");
    };
    const onMove = (ev) => {
      if (!dragging) return;
      const dx = ev.clientX - lastX;
      const dy = ev.clientY - lastY;
      lastX = ev.clientX;
      lastY = ev.clientY;
      modalSvgs().forEach((svg) => {
        ensureBaseViewBox(svg);
        const [vx, vy, vw, vh] = svg.getAttribute("viewBox").split(/[\s,]+/).map(Number);
        const rect = svg.getBoundingClientRect();
        if (rect.width <= 0 || rect.height <= 0) return;
        applyModalViewBox(svg, vx - dx * (vw / rect.width), vy - dy * (vh / rect.height), vw, vh);
      });
    };
    const onUp = () => {
      dragging = false;
      wrap.classList.remove("is-panning");
    };
    const onDbl = () => resetModalZoom();
    wrap.addEventListener("wheel", onWheel, { passive: false });
    wrap.addEventListener("pointerdown", onDown);
    window.addEventListener("pointermove", onMove);
    window.addEventListener("pointerup", onUp);
    wrap.addEventListener("dblclick", onDbl);

    modalState = {
      card,
      slot,
      wrap,
      zoom: 1.0,
      panCleanup: () => {
        wrap.removeEventListener("wheel", onWheel);
        wrap.removeEventListener("pointerdown", onDown);
        window.removeEventListener("pointermove", onMove);
        window.removeEventListener("pointerup", onUp);
        wrap.removeEventListener("dblclick", onDbl);
      },
    };
    const vis = visibleCards();
    const idx = vis.indexOf(card);
    modalTitle.textContent = card.querySelector("h2")?.textContent || "Diagram";
    modalCounter.textContent = idx >= 0 ? `${idx + 1} / ${vis.length}` : "";
    syncModalViewButtons(card);
    resetModalZoom();
    renderInspector(modalInspector, null, false);
    if (card.dataset.cardId) updateHash(card.dataset.cardId, activeViewLabel(card));
    if (!modal.open) modal.showModal();
  }

  function stepModal(delta) {
    if (!modalState) return;
    const vis = visibleCards();
    if (vis.length <= 1) return;
    const curView = activeViewLabel(modalState.card);
    const idx = vis.indexOf(modalState.card);
    const next = vis[(idx + delta + vis.length) % vis.length];
    if (curView) switchCardView(next, curView, false);
    openModalForCard(next);
  }

  if (modalPrev) modalPrev.addEventListener("click", () => stepModal(-1));
  if (modalNext) modalNext.addEventListener("click", () => stepModal(1));
  if (zoomInBtn) zoomInBtn.addEventListener("click", () => zoomModal(1.2));
  if (zoomOutBtn) zoomOutBtn.addEventListener("click", () => zoomModal(1 / 1.2));
  if (zoomFitBtn) zoomFitBtn.addEventListener("click", resetModalZoom);
  if (modalClose) modalClose.addEventListener("click", () => modal.close());
  if (modal) {
    modal.addEventListener("close", restoreModalWrap);
    modal.addEventListener("click", (ev) => {
      if (ev.target === modal) modal.close();
    });
  }

  // Global keyboard shortcuts.
  document.addEventListener("keydown", (ev) => {
    if (ev.target && /^(INPUT|TEXTAREA|SELECT)$/.test(ev.target.tagName)) {
      if (ev.key === "Escape") ev.target.blur();
      return;
    }
    if (ev.key === "Escape") {
      // The pinned card goes first, then the selection.
      if (popPin) {
        closePopover();
        ev.preventDefault();
        return;
      }
      let cleared = false;
      document.querySelectorAll(".card").forEach((c) => {
        if (c._hasSelection && c._hasSelection()) {
          c._clearSelection();
          cleared = true;
        }
      });
      if (cleared) {
        ev.preventDefault();
        return;
      }
    }
    if (ev.key === "/" && search) {
      ev.preventDefault();
      search.focus();
    } else if (ev.key === "t" || ev.key === "T") {
      toggleTheme();
    } else if (modal && modal.open) {
      if (ev.key === "ArrowRight") { ev.preventDefault(); stepModal(1); }
      else if (ev.key === "ArrowLeft") { ev.preventDefault(); stepModal(-1); }
      else if (ev.key === "0") { ev.preventDefault(); resetModalZoom(); }
      else if (ev.key === "+" || ev.key === "=") { ev.preventDefault(); zoomModal(1.2); }
      else if (ev.key === "-") { ev.preventDefault(); zoomModal(1 / 1.2); }
      else if (ev.key === "a" || ev.key === "A") {
        const tabs = Array.from(modalState.card.querySelectorAll(".view-tab"));
        if (tabs.length > 1) {
          const cur = tabs.findIndex((t) => t.classList.contains("is-active"));
          switchCardView(modalState.card, tabs[(cur + 1) % tabs.length].dataset.viewLabel, true);
        }
      }
    }
  });

  // Restore deep link (#card-id/view) on initial load.
  function applyInitialHash() {
    if (!location.hash || location.hash.length < 2) return;
    const raw = location.hash.slice(1);
    const [cardPart, viewPart] = raw.split("/");
    const cardId = decodeURIComponent(cardPart || "");
    const card = document.querySelector(`.card[data-card-id="${CSS.escape(cardId)}"]`);
    if (!card) return;
    if (viewPart) {
      const wanted = decodeURIComponent(viewPart).toLowerCase();
      if (wanted === "both") {
        switchCardView(card, "__both__", false);
      } else {
        const tab = Array.from(card.querySelectorAll(".view-tab")).find(
          (t) => (t.dataset.viewLabel || "").toLowerCase() === wanted
        );
        if (tab) switchCardView(card, tab.dataset.viewLabel, false);
      }
    }
    card.scrollIntoView({ behavior: "smooth", block: "center" });
  }
  applyInitialHash();

  // Embedded fully-styled, user-reactive LayoutTrace players (ImPrEd WASM + Conformal Wrap + Live Drag).
  const SVG_NS = "http://www.w3.org/2000/svg";
  const _textEnc = new TextEncoder();
  const _textDec = new TextDecoder();
  let _impredWasm = null;
  let _impredWasmPromise = null;

  function loadImpredWasm() {
    if (_impredWasm) return Promise.resolve(_impredWasm);
    if (_impredWasmPromise) return _impredWasmPromise;
    // Share one compiled WASM kernel across sibling same-origin notebook iframes.
    try {
      const host = window.parent && window.parent !== window ? window.parent : null;
      if (host && host.__linnestImpredWasmPromise) {
        _impredWasmPromise = host.__linnestImpredWasmPromise.then((w) => {
          if (w) _impredWasm = w;
          return w;
        });
        return _impredWasmPromise;
      }
    } catch (_) {}
    const el = document.getElementById("linnest-impred-wasm");
    if (!el || typeof WebAssembly === "undefined" || typeof DecompressionStream === "undefined") {
      return Promise.resolve(null);
    }
    const p = (async () => {
      try {
        let gzStream;
        const src = el.getAttribute("data-src");
        if (src) {
          let base = window.location.href;
          try {
            if (base === "about:srcdoc" && window.parent && window.parent.location) {
              base = window.parent.location.href;
            }
          } catch (_) {}
          const resp = await fetch(new URL(src, base).href, { credentials: "same-origin" });
          if (!resp.ok || !resp.body) return null;
          gzStream = resp.body;
        } else {
          const b64 = (el.textContent || "").trim();
          if (!b64) return null;
          const bin = atob(b64);
          const gz = new Uint8Array(bin.length);
          for (let i = 0; i < bin.length; i++) gz[i] = bin.charCodeAt(i);
          gzStream = new Blob([gz]).stream();
        }
        const ds = new DecompressionStream("gzip");
        const wasmBytes = await new Response(gzStream.pipeThrough(ds)).arrayBuffer();
        const { instance } = await WebAssembly.instantiate(wasmBytes, {});
        const ex = instance.exports;
        const readOut = (len) => {
          if (len <= 0) return null;
          const bytes = new Uint8Array(ex.memory.buffer, ex.impred_out_ptr(), len);
          return JSON.parse(_textDec.decode(bytes));
        };
        const api = {
          create(stateObj) {
            const payload = _textEnc.encode(JSON.stringify(stateObj));
            const ptr = ex.impred_alloc(payload.length);
            new Uint8Array(ex.memory.buffer, ptr, payload.length).set(payload);
            const h = ex.impred_create(ptr, payload.length);
            ex.impred_free(ptr, payload.length);
            return h;
          },
          frame(h) { return readOut(ex.impred_frame(h)); },
          step(h, n) { return readOut(ex.impred_step(h, n)); },
          setDrag(h, node, x, y) { ex.impred_set_drag(h, node, x, y); },
          setDragEdge(h, edge, x, y) { ex.impred_set_drag_edge(h, edge, x, y); },
          setDragSeamPair(h, leftEdge, rightEdge, y) { ex.impred_set_drag_seam_pair(h, leftEdge, rightEdge, y); },
          clearDrag(h) { ex.impred_clear_drag(h); },
          setPinned(h, node, pinned) { return ex.impred_set_pinned(h, node, pinned ? 1 : 0) !== 0; },
          clearPins(h) { ex.impred_clear_pins(h); },
          reheat(h, u) { ex.impred_reheat(h, u); },
          drop(h) { if (h) ex.impred_drop(h); },
        };
        _impredWasm = api;
        return api;
      } catch (_) {
        try {
          if (window.parent && window.parent.__linnestImpredWasmPromise === p) {
            window.parent.__linnestImpredWasmPromise = null;
          }
        } catch (_) {}
        return null;
      }
    })();
    _impredWasmPromise = p;
    try {
      const host = window.parent && window.parent !== window ? window.parent : null;
      if (host && !host.__linnestImpredWasmPromise) {
        host.__linnestImpredWasmPromise = p;
      }
    } catch (_) {}
    return _impredWasmPromise;
  }
  function svgEl(tag, attrs) {
    const el = document.createElementNS(SVG_NS, tag);
    for (const [k, v] of Object.entries(attrs || {})) el.setAttribute(k, String(v));
    return el;
  }

  function polyCumLen(pts) {
    const cum = [0];
    for (let i = 1; i < pts.length; i++) {
      cum.push(cum[i - 1] + Math.hypot(pts[i][0] - pts[i - 1][0], pts[i][1] - pts[i - 1][1]));
    }
    return cum;
  }

  function evalPolyAt(pts, cum, s) {
    const total = cum[cum.length - 1];
    if (pts.length < 2 || total <= 1e-6) {
      const p = pts[0] || [0, 0];
      return { x: p[0], y: p[1], tx: 1, ty: 0, nx: 0, ny: -1 };
    }
    const clamped = Math.max(0, Math.min(total, s));
    let seg = 0;
    while (seg + 1 < cum.length - 1 && cum[seg + 1] < clamped) seg++;
    const segLen = Math.max(cum[seg + 1] - cum[seg], 1e-9);
    const t = (clamped - cum[seg]) / segLen;
    const x0 = pts[seg][0], y0 = pts[seg][1], x1 = pts[seg + 1][0], y1 = pts[seg + 1][1];
    const tx = (x1 - x0) / segLen, ty = (y1 - y0) / segLen;
    return { x: x0 + (x1 - x0) * t, y: y0 + (y1 - y0) * t, tx, ty, nx: -ty, ny: tx };
  }

  // Live hover regions: static SVGs split every edge into four equal arc-length regions
  // (source half-edge, edge, edge, sink half-edge), see `output::edge_hrefs`.
  const HALF_EDGE_HOVER = 0.25;
  // Fraction of a glued seam half, from its vertex, that hovers its half-edge.
  const SEAM_HALF_EDGE_HOVER = 0.45;

  // Arc length along `pts` of the point closest to `p`.
  function nearestArcLength(pts, cum, p) {
    let best = Infinity, bestS = 0;
    for (let k = 0; k + 1 < pts.length; k++) {
      const a = pts[k], b = pts[k + 1];
      const sx = b[0] - a[0], sy = b[1] - a[1];
      const l2 = sx * sx + sy * sy;
      const u = l2 > 1e-12 ? Math.max(0, Math.min(1, ((p[0] - a[0]) * sx + (p[1] - a[1]) * sy) / l2)) : 0;
      const dx = a[0] + u * sx - p[0], dy = a[1] + u * sy - p[1];
      const d2 = dx * dx + dy * dy;
      if (d2 < best) {
        best = d2;
        bestS = cum[k] + u * (cum[k + 1] - cum[k]);
      }
    }
    return bestS;
  }

  function slicePolyline(pts, cum, s0, s1) {
    if (s1 <= s0 + 0.5) return [];
    const out = [];
    const a = evalPolyAt(pts, cum, s0);
    out.push([a.x, a.y]);
    for (let i = 1; i < pts.length - 1; i++) {
      if (cum[i] > s0 && cum[i] < s1) out.push(pts[i]);
    }
    const b = evalPolyAt(pts, cum, s1);
    out.push([b.x, b.y]);
    return out;
  }

  function sampleSmoothRoute(pts) {
    if (!pts || pts.length < 3) return pts || [];
    const out = [pts[0]];
    const STEPS = 8;
    let cx = pts[0][0], cy = pts[0][1];
    for (let i = 1; i < pts.length - 1; i++) {
      const qx = pts[i][0], qy = pts[i][1];
      const ex = (pts[i][0] + pts[i + 1][0]) * 0.5;
      const ey = (pts[i][1] + pts[i + 1][1]) * 0.5;
      for (let k = 1; k <= STEPS; k++) {
        const t = k / STEPS, mt = 1 - t;
        out.push([
          mt * mt * cx + 2 * mt * t * qx + t * t * ex,
          mt * mt * cy + 2 * mt * t * qy + t * t * ey,
        ]);
      }
      cx = ex; cy = ey;
    }
    const last = pts[pts.length - 1];
    if (Math.hypot(last[0] - cx, last[1] - cy) > 1e-4) out.push(last);
    return out;
  }

  function cutCurvePathD(pts) {
    if (!pts || pts.length < 2) return "";
    if (pts.length === 2) {
      return `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)} L${pts[1][0].toFixed(2)},${pts[1][1].toFixed(2)}`;
    }
    // Catmull-Rom spline interpolating every point so the cut passes dead-center through each split gap.
    let d = `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)}`;
    for (let i = 0; i < pts.length - 1; i++) {
      const p0 = pts[Math.max(0, i - 1)];
      const p1 = pts[i];
      const p2 = pts[i + 1];
      const p3 = pts[Math.min(pts.length - 1, i + 2)];
      const c1x = p1[0] + (p2[0] - p0[0]) / 6;
      const c1y = p1[1] + (p2[1] - p0[1]) / 6;
      const c2x = p2[0] - (p3[0] - p1[0]) / 6;
      const c2y = p2[1] - (p3[1] - p1[1]) / 6;
      d += ` C${c1x.toFixed(2)},${c1y.toFixed(2)} ${c2x.toFixed(2)},${c2y.toFixed(2)} ${p2[0].toFixed(2)},${p2[1].toFixed(2)}`;
    }
    return d;
  }

  function routeToPathD(pts) {
    if (!pts || pts.length < 2) return "";
    if (pts.length === 2) {
      return `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)} L${pts[1][0].toFixed(2)},${pts[1][1].toFixed(2)}`;
    }
    let d = `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)}`;
    for (let i = 1; i < pts.length - 1; i++) {
      const mx = (pts[i][0] + pts[i + 1][0]) / 2;
      const my = (pts[i][1] + pts[i + 1][1]) / 2;
      d += ` Q${pts[i][0].toFixed(2)},${pts[i][1].toFixed(2)} ${mx.toFixed(2)},${my.toFixed(2)}`;
    }
    const last = pts[pts.length - 1];
    d += ` L${last[0].toFixed(2)},${last[1].toFixed(2)}`;
    return d;
  }

  function decoratedPathD(pts, pattern, scale) {
    if (!pts || pts.length < 2) return "";
    if (!pattern) return routeToPathD(pts);
    const cum = polyCumLen(pts);
    const total = cum[cum.length - 1];
    if (total < 4) return routeToPathD(pts);
    const amp = Math.max(1.2, (pattern.amplitude || 0.14) * scale);
    const wl = Math.max(3.5, (pattern.wavelength || 0.36) * scale);
    if (pattern.kind === "wave") {
      const cycles = Math.max(2, Math.round(total / wl));
      const steps = cycles * 12;
      let d = "";
      for (let i = 0; i <= steps; i++) {
        const u = i / steps;
        const p = evalPolyAt(pts, cum, u * total);
        const env = Math.min(1, u * 18, (1 - u) * 18);
        const off = Math.sin(u * cycles * Math.PI * 2) * amp * env;
        const x = p.x + p.nx * off, y = p.y + p.ny * off;
        d += (i === 0 ? "M" : "L") + `${x.toFixed(2)},${y.toFixed(2)}`;
      }
      return d;
    }
    if (pattern.kind === "coil") {
      const cycles = Math.max(2, Math.round(total / wl));
      const lscale = pattern["longitudinal-scale"] || 0.65;
      const rx = wl * 0.34 * lscale;
      const steps = cycles * 14;
      let d = "";
      for (let i = 0; i <= steps; i++) {
        const u = i / steps;
        const theta = u * cycles * Math.PI * 2;
        const env = Math.min(1, u * 12, (1 - u) * 12);
        const p = evalPolyAt(pts, cum, u * total);
        const along = -Math.sin(theta) * rx * env;
        const across = (1 - Math.cos(theta)) * amp * 0.72 * env;
        const x = p.x + p.tx * along + p.nx * across;
        const y = p.y + p.ty * along + p.ny * across;
        d += (i === 0 ? "M" : "L") + `${x.toFixed(2)},${y.toFixed(2)}`;
      }
      return d;
    }
    if (pattern.kind === "zigzag") {
      const halfCycles = Math.max(3, Math.round((2 * total) / wl));
      let d = `M${pts[0][0].toFixed(2)},${pts[0][1].toFixed(2)}`;
      for (let i = 1; i < halfCycles; i++) {
        const p = evalPolyAt(pts, cum, (i / halfCycles) * total);
        const sign = i % 2 === 1 ? 1 : -1;
        d += ` L${(p.x + p.nx * amp * sign).toFixed(2)},${(p.y + p.ny * amp * sign).toFixed(2)}`;
      }
      const last = pts[pts.length - 1];
      d += ` L${last[0].toFixed(2)},${last[1].toFixed(2)}`;
      return d;
    }
    return routeToPathD(pts);
  }

  function arrowTriangleD(pts, forward, atFrac, scale) {
    if (!pts || pts.length < 2) return "";
    const cum = polyCumLen(pts);
    const total = cum[cum.length - 1];
    if (total < 10) return "";
    // Match linnest::svg::marks::TRIANGLE exact dimensions (0.440945 x 0.165354 layout units) & centered chord alignment.
    const len = scale ? Math.max(4.5, 0.4409448818897638 * scale) : 7.4;
    const halfW = scale ? Math.max(1.7, 0.16535433070866143 * scale) : len * 0.375;
    const at = total * atFrac;
    const c = evalPolyAt(pts, cum, at);
    const b = evalPolyAt(pts, cum, Math.max(0, at - len * 0.5));
    const a = evalPolyAt(pts, cum, Math.min(total, at + len * 0.5));
    let dx = forward ? (a.x - b.x) : (b.x - a.x);
    let dy = forward ? (a.y - b.y) : (b.y - a.y);
    const dlen = Math.hypot(dx, dy);
    if (dlen <= 1e-6) return "";
    dx /= dlen; dy /= dlen;
    const nx = -dy, ny = dx;
    const tipX = c.x + dx * (len * 0.5), tipY = c.y + dy * (len * 0.5);
    const baseX = c.x - dx * (len * 0.5), baseY = c.y - dy * (len * 0.5);
    const lx = baseX + nx * halfW, ly = baseY + ny * halfW;
    const rx = baseX - nx * halfW, ry = baseY - ny * halfW;
    return `M${tipX.toFixed(2)},${tipY.toFixed(2)} L${lx.toFixed(2)},${ly.toFixed(2)} L${rx.toFixed(2)},${ry.toFixed(2)} Z`;
  }

  function initTracePlayer(card) {
    const panel = card.querySelector(".trace-panel");
    const toggle = card.querySelector(".trace-toggle");
    const slot = card.querySelector(".stage-slot");
    const dataEl = panel && panel.querySelector(".trace-data");
    if (!panel || !toggle || !slot || !dataEl) return;
    let trace;
    try { trace = JSON.parse(dataEl.textContent || "{}"); } catch (_) { return; }
    if (!trace.frames || !trace.frames.length) return;

    const stage = panel.querySelector(".trace-stage");
    const svg = panel.querySelector(".trace-svg");
    const playBtn = panel.querySelector(".trace-play");
    const prevBtn = panel.querySelector(".trace-prev");
    const nextBtn = panel.querySelector(".trace-next");
    const replayBtn = panel.querySelector(".trace-replay");
    const projBtn = panel.querySelector(".trace-proj");
    const fitBtn = panel.querySelector(".trace-fit");
    const unpinBtn = panel.querySelector(".trace-unpin");
    const resetBtn = panel.querySelector(".trace-reset");
    const scrub = panel.querySelector(".trace-scrub");
    const phaseEl = panel.querySelector(".trace-phase");
    const statusEl = panel.querySelector(".trace-status");
    const speedBtns = Array.from(panel.querySelectorAll(".trace-speed"));

    const W = 640, H = 340;
    const nodesMeta = trace.nodes || [];
    const edgesMeta = trace.edges || [];
    const ovMeta = trace.overlays || {};

    function frameBounds(nodes, routes) {
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
      for (const p of nodes || []) {
        if (p[0] < x0) x0 = p[0]; if (p[0] > x1) x1 = p[0];
        if (p[1] < y0) y0 = p[1]; if (p[1] > y1) y1 = p[1];
      }
      for (const r of routes || []) {
        for (const p of r) {
          if (p[0] < x0) x0 = p[0]; if (p[0] > x1) x1 = p[0];
          if (p[1] < y0) y0 = p[1]; if (p[1] > y1) y1 = p[1];
        }
      }
      if (!Number.isFinite(x0)) return [-1, 1, -1, 1];
      const spanX = x1 - x0, spanY = y1 - y0;
      const px = Math.max(spanX * 0.16, 0.75);
      const py = spanY > 8 ? Math.max(spanY * 0.14, 1.45) : Math.max(spanY * 0.30, 1.45);
      return [x0 - px, x1 + px, y0 - py, y1 + py];
    }

    let cam = frameBounds(trace.frames[0].nodes, trace.frames[0].routes);
    let camScale = 1, camCx = 0, camCy = 0;

    svg.innerHTML = "";
    const guideGroup = svgEl("g", { class: "trace-guides" });
    const glowGroup = svgEl("g", { class: "trace-glows", "pointer-events": "none" });
    const edgeGroup = svgEl("g", { class: "trace-edges" });
    const arrowGroup = svgEl("g", { class: "trace-arrows" });
    const overlayGroup = svgEl("g", { class: "trace-overlays" });
    const userCutGroup = svgEl("g", { class: "trace-user-cut", "pointer-events": "none" });
    const nodeGroup = svgEl("g", { class: "trace-nodes" });
    svg.append(guideGroup, glowGroup, edgeGroup, arrowGroup, overlayGroup, userCutGroup, nodeGroup);

    // Optional annulus guide circles & exact forward/inverse conformal map.
    const annRadii = ovMeta["annulus-radii"] || null;
    const annTf = ovMeta["annulus-transform"] || null;
    const seamPairs = ovMeta["seam-pairs"] || [];
    const seamMap = new Map();
    seamPairs.forEach(([a, b]) => {
      seamMap.set(a, { left: a, right: b, primary: true });
      seamMap.set(b, { left: a, right: b, primary: false });
    });

    function annMapPoint(p, tf) {
      if (!tf) return p;
      const es = tf["external-stretch"] || 1;
      const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
      let sx = p[0];
      if (Math.abs(es - 1) > 1e-12) {
        if (sx < xcl) sx = xcl - es * (xcl - sx);
        else if (sx > xcr) sx = xcr + es * (sx - xcr);
      }
      const b = tf.bounds;
      const xSpan = Math.max(b.right - b.left, 1e-6);
      const ySpan = Math.max(b.top - b.bottom, 1e-6);
      const u = (sx - b.left) / xSpan;
      const vRaw = tf.root === "top" ? (b.top - p[1]) / ySpan : (p[1] - b.bottom) / ySpan;
      const warp = tf["radial-warp"] || 1;
      const v = Math.max(-0.08, Math.min(1.08, vRaw <= 0 ? vRaw : (vRaw >= 1 ? 1 + warp * (vRaw - 1) : Math.pow(vRaw, warp))));
      const rIn = tf["r-in"], rOut = tf["r-out"];
      let r;
      if (tf["radial-scale"] === "conformal" && rIn > 0 && rOut > 0) {
        r = rIn * Math.pow(rOut / rIn, v);
      } else if (tf["radial-scale"] === "area") {
        const r2 = rIn * rIn + v * (rOut * rOut - rIn * rIn);
        r = r2 > 0 ? Math.sqrt(r2) : 0;
      } else {
        r = rIn + v * (rOut - rIn);
      }
      const seamRad = ((tf["seam-angle-deg"] ?? -90) * Math.PI) / 180;
      const theta = seamRad + (tf.direction || -1) * Math.PI * 2 * u;
      return [r * Math.cos(theta), r * Math.sin(theta)];
    }

    function annUnmapPoint(q, tf, clampSeam) {
      if (!tf) return q;
      const r = Math.hypot(q[0], q[1]);
      const theta = Math.atan2(q[1], q[0]);
      const seamRad = ((tf["seam-angle-deg"] ?? -90) * Math.PI) / 180;
      const dir = tf.direction || -1;
      let u = ((theta - seamRad) * dir) / (Math.PI * 2);
      u = u - Math.floor(u);
      if (clampSeam) u = Math.max(0.06, Math.min(0.94, u));
      const b = tf.bounds;
      const xSpan = Math.max(b.right - b.left, 1e-6);
      const ySpan = Math.max(b.top - b.bottom, 1e-6);
      const sx = b.left + u * xSpan;
      const es = tf["external-stretch"] || 1;
      const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
      let x = sx;
      if (Math.abs(es - 1) > 1e-12) {
        if (sx < xcl) x = xcl - (xcl - sx) / es;
        else if (sx > xcr) x = xcr + (sx - xcr) / es;
      }
      const rIn = tf["r-in"], rOut = tf["r-out"];
      let v;
      if (tf["radial-scale"] === "conformal" && rIn > 0 && rOut > 0) {
        v = Math.log(Math.max(r, 1e-4) / rIn) / Math.log(rOut / rIn);
      } else if (tf["radial-scale"] === "area") {
        v = (r * r - rIn * rIn) / Math.max(rOut * rOut - rIn * rIn, 1e-6);
      } else {
        v = (r - rIn) / Math.max(rOut - rIn, 1e-6);
      }
      v = Math.max(0.02, Math.min(0.98, v));
      const warp = tf["radial-warp"] || 1;
      const vRaw = v <= 0 ? v : (v >= 1 ? 1 + (v - 1) / warp : Math.pow(v, 1 / warp));
      const y = tf.root === "top" ? b.top - vRaw * ySpan : b.bottom + vRaw * ySpan;
      return [x, y];
    }

    function annMorphPoint(p, tf, morphT, collapseToCenter) {
      if (!tf) return p;
      const t = Math.max(0, Math.min(1, morphT));
      const s = t * t * (3 - 2 * t);
      const es = tf["external-stretch"] || 1;
      const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
      const unstretchX = (vx) => {
        if (Math.abs(es - 1) <= 1e-12) return vx;
        if (vx < xcl) return xcl - (xcl - vx) / es;
        if (vx > xcr) return xcr + (vx - xcr) / es;
        return vx;
      };
      const b = tf.bounds;
      const xL0 = unstretchX(b.left), xR0 = unstretchX(b.right);
      const origXSpan = Math.max(xR0 - xL0, 1e-6);
      const esEff = 1 + (es - 1) * s;
      const stretchEff = (vx) => {
        if (Math.abs(esEff - 1) <= 1e-12) return vx;
        if (vx < xcl) return xcl - esEff * (xcl - vx);
        if (vx > xcr) return xcr + esEff * (vx - xcr);
        return vx;
      };
      const sx = stretchEff(p[0]);
      const xLEff = stretchEff(xL0);
      const xREff = stretchEff(xR0);
      const xSpanEff = Math.max(xREff - xLEff, 1e-6);
      const ySpan = Math.max(b.top - b.bottom, 1e-6);
      const u = (sx - xLEff) / xSpanEff;
      const uc = u - 0.5;
      // Orientation-preserving bottom-rooted wrap: at t = 0 this is the exact right-side-up,
      // non-stretched FS strip, and as t -> 1 the bottom rail collapses smoothly into (0, 0).
      const vRaw = (p[1] - b.bottom) / ySpan;
      const warp = tf["radial-warp"] || 1;
      const v = Math.max(-0.08, Math.min(1.08, vRaw <= 0 ? vRaw : (vRaw >= 1 ? 1 + warp * (vRaw - 1) : Math.pow(vRaw, warp))));
      const rIn = tf["r-in"], rOut = tf["r-out"];
      const rMid = 0.5 * (rIn + rOut);
      let rConf;
      if (tf["radial-scale"] === "conformal" && rIn > 0 && rOut > 0) {
        rConf = rIn * Math.pow(rOut / rIn, v);
      } else if (tf["radial-scale"] === "area") {
        const r2 = rIn * rIn + v * (rOut * rOut - rIn * rIn);
        rConf = r2 > 0 ? Math.sqrt(r2) : 0;
      } else {
        rConf = rIn + v * (rOut - rIn);
      }
      const rLin = rMid + (vRaw - 0.5) * ySpan;
      const r = collapseToCenter
        ? rLin * (1 - s)
        : (rLin * (1 - s) + rConf * s);
      const dr = r - rMid;
      const arcLen = origXSpan * (1 - s) + Math.PI * 2 * rMid * s;
      const seamRad = ((tf["seam-angle-deg"] ?? -90) * Math.PI) / 180;
      const dir = tf.direction || -1;
      const centerAngle = seamRad + dir * Math.PI;
      const cCos = Math.cos(centerAngle), cSin = Math.sin(centerAngle);
      const shiftX = rMid * (1 - s) * cCos;
      const shiftY = rMid * (1 - s) * cSin;
      if (t <= 0.0005) {
        const tang = dir * arcLen * uc;
        return [
          r * cCos - tang * cSin - shiftX,
          r * cSin + tang * cCos - shiftY,
        ];
      }
      const alpha = Math.PI * 2 * t;
      const rBend = arcLen / alpha;
      const phi = centerAngle + dir * alpha * uc;
      return [
        (rBend + dr) * Math.cos(phi) - (rBend - rMid) * cCos - shiftX,
        (rBend + dr) * Math.sin(phi) - (rBend - rMid) * cSin - shiftY,
      ];
    }

    function annMorphUnmap(q, tf, morphT, clampSeam) {
      if (!tf) return q;
      const t = Math.max(0, Math.min(1, morphT));
      const s = t * t * (3 - 2 * t);
      const es = tf["external-stretch"] || 1;
      const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
      const unstretchX = (vx) => {
        if (Math.abs(es - 1) <= 1e-12) return vx;
        if (vx < xcl) return xcl - (xcl - vx) / es;
        if (vx > xcr) return xcr + (vx - xcr) / es;
        return vx;
      };
      const b = tf.bounds;
      const xL0 = unstretchX(b.left), xR0 = unstretchX(b.right);
      const origXSpan = Math.max(xR0 - xL0, 1e-6);
      const esEff = 1 + (es - 1) * s;
      const stretchEff = (vx) => {
        if (Math.abs(esEff - 1) <= 1e-12) return vx;
        if (vx < xcl) return xcl - esEff * (xcl - vx);
        if (vx > xcr) return xcr + esEff * (vx - xcr);
        return vx;
      };
      const xLEff = stretchEff(xL0), xREff = stretchEff(xR0);
      const ySpan = Math.max(b.top - b.bottom, 1e-6);
      const rIn = tf["r-in"], rOut = tf["r-out"];
      const rMid = 0.5 * (rIn + rOut);
      const arcLen = origXSpan * (1 - s) + Math.PI * 2 * rMid * s;
      const seamRad = ((tf["seam-angle-deg"] ?? -90) * Math.PI) / 180;
      const dir = tf.direction || -1;
      const centerAngle = seamRad + dir * Math.PI;
      const cCos = Math.cos(centerAngle), cSin = Math.sin(centerAngle);
      const qx = q[0] + rMid * (1 - s) * cCos;
      const qy = q[1] + rMid * (1 - s) * cSin;
      let u, r;
      if (t <= 0.0005) {
        r = qx * cCos + qy * cSin;
        const tang = -qx * cSin + qy * cCos;
        u = 0.5 + tang / (dir * arcLen);
      } else {
        const rBend = arcLen / (Math.PI * 2 * t);
        const dx = qx + (rBend - rMid) * cCos;
        const dy = qy + (rBend - rMid) * cSin;
        r = Math.hypot(dx, dy) - rBend + rMid;
        let dphi = Math.atan2(dy, dx) - centerAngle;
        while (dphi > Math.PI) dphi -= Math.PI * 2;
        while (dphi < -Math.PI) dphi += Math.PI * 2;
        u = 0.5 + (dphi * dir) / (Math.PI * 2 * t);
      }
      u = clampSeam ? Math.max(0.06, Math.min(0.94, u)) : Math.max(0.0, Math.min(1.0, u));
      const sx = xLEff + u * (xREff - xLEff);
      let x = sx;
      if (Math.abs(esEff - 1) > 1e-12) {
        if (sx < xcl) x = xcl - (xcl - sx) / esEff;
        else if (sx > xcr) x = xcr + (sx - xcr) / esEff;
      }
      const warp = tf["radial-warp"] || 1;
      const evalR = (vr) => {
        const v = Math.max(-0.08, Math.min(1.08, vr <= 0 ? vr : (vr >= 1 ? 1 + warp * (vr - 1) : Math.pow(vr, warp))));
        let rC;
        if (tf["radial-scale"] === "conformal" && rIn > 0 && rOut > 0) rC = rIn * Math.pow(rOut / rIn, v);
        else if (tf["radial-scale"] === "area") rC = Math.sqrt(Math.max(0, rIn * rIn + v * (rOut * rOut - rIn * rIn)));
        else rC = rIn + v * (rOut - rIn);
        return (rMid + (vr - 0.5) * ySpan) * (1 - s) + rC * s;
      };
      let lo = -0.05, hi = 1.05;
      for (let it = 0; it < 12; it++) {
        const mid = 0.5 * (lo + hi);
        if (evalR(mid) < r) lo = mid; else hi = mid;
      }
      const vRaw = Math.max(0.02, Math.min(0.98, 0.5 * (lo + hi)));
      const y = b.bottom + vRaw * ySpan;
      return [x, y];
    }

    function mapRouteMorph(route, tf, morphT) {
      if (!tf || !route || route.length < 2) return route || [];
      const out = [];
      for (let i = 0; i < route.length - 1; i++) {
        const a = route[i], b = route[i + 1];
        const steps = 4;
        for (let k = 0; k < steps; k++) {
          const s = k / steps;
          out.push(annMorphPoint([a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s], tf, morphT));
        }
      }
      out.push(annMorphPoint(route[route.length - 1], tf, morphT));
      return out;
    }

    function mapRouteToAnnulus(route, tf) {
      if (!tf || !route || route.length < 2) return route || [];
      const out = [];
      for (let i = 0; i < route.length - 1; i++) {
        const a = route[i], b = route[i + 1];
        const steps = 4;
        for (let k = 0; k < steps; k++) {
          const t = k / steps;
          out.push(annMapPoint([a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t], tf));
        }
      }
      out.push(annMapPoint(route[route.length - 1], tf));
      return out;
    }

    const guideRings = annRadii
      ? annRadii.map((r, i) => {
          const c = svgEl("circle", {
            fill: "none",
            stroke: "var(--linnet-grid, #e4e4e7)",
            "stroke-width": i === 1 ? "0.9" : "0.75",
            "stroke-dasharray": i === 1 ? "3 3" : "none",
            opacity: "0",
          });
          guideGroup.appendChild(c);
          return { el: c, r };
        })
      : [];

    function themePaint(c, fallback) {
      const v = (c || "").trim().toLowerCase();
      if (!v) return fallback;
      if (v === "#3d2645") return "var(--feynkit-ink, #3d2645)";
      if (v === "#000000" || v === "#000" || v === "#1e293b") return "var(--linnet-ink, #000000)";
      if (v === "#ffffff" || v === "#fff") return "var(--linnet-surface, #ffffff)";
      return c;
    }

    // Full Feynman-styled edge & arrow elements (matched to static linnest SVG weights).
    const edgeEls = edgesMeta.map((e) => {
      const sw = Math.max(1.15, Math.min(2.2, (e["stroke-width"] || 1.1) * 1.25));
      const attrs = {
        fill: "none",
        stroke: themePaint(e.stroke, "var(--feynkit-ink, #3d2645)"),
        "stroke-width": sw.toFixed(2),
        "stroke-linecap": e["round-cap"] || e.dashed ? "round" : "butt",
        "stroke-linejoin": "round",
      };
      if (e.dash) attrs["stroke-dasharray"] = e.dash;
      else if (e.dashed) attrs["stroke-dasharray"] = "4 3";
      const path = svgEl("path", attrs);
      path.classList.add("trace-edge-vis");
      if (e.label) path.appendChild(svgEl("title")).textContent = e.label;
      edgeGroup.appendChild(path);
      return path;
    });

    const edgeGlowEls = edgesMeta.map(() => {
      const g = svgEl("path", {
        fill: "none",
        stroke: "var(--accent, #2563eb)",
        "stroke-width": "7.5",
        "stroke-linecap": "round",
        "stroke-linejoin": "round",
        opacity: "0",
      });
      glowGroup.appendChild(g);
      return g;
    });

    // Live hover feedback above the selection glows: only the hovered half-edge's
    // vertex-side portion of its edge, or the whole edge when hovering its middle.
    const hoverGlowEl = svgEl("path", {
      class: "linnest-hover-glow",
      fill: "none",
      stroke: "var(--accent, #2563eb)",
      "stroke-linecap": "round",
      "stroke-linejoin": "round",
      "pointer-events": "none",
      opacity: "0",
    });
    glowGroup.appendChild(hoverGlowEl);

    // Ids of the matching static `#linnet-*` anchors (`link-id`), which differ from scene
    // indices e.g. once an initial-state edge is opened into two dangling halves.
    const edgeLinkId = (i) => (edgesMeta[i] ? (edgesMeta[i]["link-id"] ?? edgesMeta[i].id) : i);
    const nodeLinkId = (i) => (nodesMeta[i] ? (nodesMeta[i]["link-id"] ?? nodesMeta[i].id) : i);
    const halfEdgeAt = (i, end) => {
      const hid = edgesMeta[i] && edgesMeta[i][`${end}-half-edge`];
      return hid === undefined || hid === null ? null : Number(hid);
    };
    // Inspection meta of the half-edge at `end` ("source" | "sink") of trace edge i.
    const traceHalfEdgeMeta = (i, end) => {
      const hid = halfEdgeAt(i, end);
      if (hid === null) return null;
      const e = edgesMeta[i];
      const edgeMeta = card._sel && card._sel.getMeta("edge", edgeLinkId(i));
      const nodeIdx = e[end];
      const obj = {
        ...((edgeMeta && edgeMeta.obj) || (e.label ? { particle: e.label } : {})),
        edge: edgeLinkId(i),
        "half-edge": hid,
        node: nodeIdx === undefined || nodeIdx === null ? null : nodeLinkId(nodeIdx),
        flow: end,
        pair: halfEdgeAt(i, end === "source" ? "sink" : "source"),
      };
      return { kind: "halfedge", id: String(hid), obj, entries: [] };
    };
    // Every half-edge of the trace, as (edge index, end) occurrences.
    const halfEdgeEnds = new Map();
    edgesMeta.forEach((_, i) => {
      for (const end of ["source", "sink"]) {
        const hid = halfEdgeAt(i, end);
        if (hid === null) continue;
        if (!halfEdgeEnds.has(hid)) halfEdgeEnds.set(hid, []);
        halfEdgeEnds.get(hid).push({ idx: i, end });
      }
    });
    if (card._sel && card._sel.registerHalfEdges) {
      const metas = [];
      halfEdgeEnds.forEach(([{ idx, end }]) => metas.push(traceHalfEdgeMeta(idx, end)));
      card._sel.registerHalfEdges(metas);
    }

    // Generous transparent hit-paths so every edge & dangling half-edge is draggable.
    const edgeHitEls = edgesMeta.map((e, i) => {
      const hit = svgEl("path", { class: "trace-edge-hit", "data-trace-edge": String(i) });
      const kindLbl = e.external ? "Half-edge" : "Edge";
      hit.appendChild(svgEl("title")).textContent = `${kindLbl} #${edgeLinkId(i)}${e.label ? " (" + e.label + ")" : ""} — drag to reshape`;
      edgeGroup.appendChild(hit);
      return hit;
    });

    // Draggable tip handles for dangling/external half-edges (invisible at rest, ring on hover).
    const tipEls = edgesMeta.map((e, i) => {
      if (!e.external) return null;
      const g = svgEl("g", { class: "trace-tip-g", "data-trace-tip": String(i) });
      const dot = svgEl("circle", {
        class: "trace-tip-dot",
        r: "3.0",
        fill: "var(--linnet-surface, #ffffff)",
        stroke: "var(--linnet-seam, #2563eb)",
        "stroke-width": "1.3",
        "pointer-events": "none",
      });
      const hit = svgEl("circle", { r: "11", fill: "transparent", stroke: "none", class: "trace-tip-hit" });
      hit.appendChild(svgEl("title")).textContent = `Dangling leg #${e.id}${e.label ? " (" + e.label + ")" : ""} — drag`;
      g.append(dot, hit);
      nodeGroup.appendChild(g);
      return { g, dot, hit, edgeIdx: i };
    });

    const arrowEls = edgesMeta.map((e) => {
      if (e.flow === undefined || e.flow === null) return null;
      const paint = themePaint(e.stroke, "var(--feynkit-ink, #3d2645)");
      const a = svgEl("path", {
        fill: paint,
        stroke: paint,
        "stroke-linejoin": "miter",
        "pointer-events": "none",
      });
      arrowGroup.appendChild(a);
      return a;
    });

    // Live cut & seam overlay elements (weights scaled dynamically by ptScale = camScale / 13.5).
    const cutEls = (ovMeta.cuts || []).map((c) => {
      const g = svgEl("g", { "pointer-events": "none" });
      const col = c.color || "#dc2626";
      const path = svgEl("path", {
        fill: "none",
        stroke: col,
        "stroke-linecap": "round",
      });
      const flag = svgEl("path", {
        fill: col,
        stroke: col,
        "stroke-linejoin": "round",
        "stroke-linecap": "round",
      });
      const puncOuter = svgEl("circle", {
        fill: "var(--linnet-surface, #ffffff)",
        stroke: col,
      });
      const puncMark = svgEl("path", {
        fill: "none",
        stroke: col,
        "stroke-linecap": "round",
      });
      g.append(path, flag, puncOuter, puncMark);
      overlayGroup.appendChild(g);
      return { meta: c, g, path, flag, puncOuter, puncMark };
    });

    const seamColor = ovMeta["seam-color"] || null;
    const seamEls = seamColor
      ? [0, 1].map(() => {
          const line = svgEl("line", {
            stroke: seamColor,
            "stroke-linecap": "round",
            "pointer-events": "none",
            opacity: "0.95",
          });
          overlayGroup.appendChild(line);
          return line;
        })
      : [];
    const seamFlagEls = seamColor
      ? [0, 1].map(() => {
          const f = svgEl("path", {
            fill: seamColor,
            stroke: seamColor,
            "stroke-linejoin": "round",
            "stroke-linecap": "round",
            "pointer-events": "none",
            opacity: "0",
          });
          overlayGroup.appendChild(f);
          return f;
        })
      : [];
    const seamPuncOuter = seamColor
      ? svgEl("circle", {
          fill: "var(--linnet-surface, #ffffff)",
          stroke: seamColor,
          "pointer-events": "none",
          opacity: "0",
        })
      : null;
    const seamPuncMark = seamColor
      ? svgEl("path", {
          fill: "none",
          stroke: seamColor,
          "stroke-linecap": "round",
          "pointer-events": "none",
          opacity: "0",
        })
      : null;
    if (seamPuncOuter && seamPuncMark) overlayGroup.append(seamPuncOuter, seamPuncMark);

    // Interactive draggable vertex elements (visual shape + pin halo + generous hit circle).
    const nodeEls = nodesMeta.map((n, i) => {
      const g = svgEl("g", { class: "trace-node-g", "data-trace-node": String(i) });
      const pinHalo = svgEl("circle", {
        r: "8.5",
        fill: "none",
        stroke: "var(--accent, #2563eb)",
        "stroke-width": "1.3",
        "stroke-dasharray": "2.5 2",
        opacity: "0",
        "pointer-events": "none",
      });
      const shape = n.rectangular
        ? svgEl("rect", {
            rx: "2.5",
            fill: themePaint(n.fill, "var(--linnet-surface, #ffffff)"),
            stroke: themePaint(n.stroke, "var(--linnet-ink, #3d2645)"),
            "stroke-width": String(Math.max(1.2, (n["stroke-width"] || 1.0) * 1.35)),
            "pointer-events": "none",
          })
        : svgEl("circle", {
            r: "4.8",
            fill: themePaint(n.fill, "var(--linnet-surface, #ffffff)"),
            stroke: themePaint(n.stroke, "var(--linnet-ink, #3d2645)"),
            "stroke-width": String(Math.max(1.2, (n["stroke-width"] || 1.0) * 1.35)),
            "pointer-events": "none",
          });
      const hit = svgEl("circle", {
        r: "12",
        fill: "transparent",
        stroke: "none",
        class: "trace-node-hit",
      });
      hit.appendChild(svgEl("title")).textContent = `Vertex #${n.id} — drag to pull, double-click to pin`;
      g.append(pinHalo, shape, hit);
      nodeGroup.appendChild(g);
      return { meta: n, g, pinHalo, shape, hit };
    });

    // Playback + interactive live-physics state.
    let frameIdx = 0;
    let playing = root.dataset.autoplayTrace === "true";
    let speed = 1.0;
    let timer = null;

    let liveMode = false;
    let liveAnnulus = false;
    let liveRaf = null;
    let dragState = null;   // null | { kind: "node" | "edge" | "seam", id, left, right }
    let wasmHandle = 0;
    let pinnedNodes = new Set();
    let curNodes = [];      // [[x, y], ...] in world coordinates
    let curRoutes = [];     // [[[x, y], ...], ...]
    let velNodes = [];      // [[vx, vy], ...]
    let baseNodes = [];     // snapshot at live-mode entry (for fallback route deformation)
    let baseRoutes = [];    // routes at live-mode entry
    let springEdges = [];   // [{ u, v, rest }]
    // Drawn geometry per edge index from the last render: { pts, cum, total, fullD,
    // glowWidth, seam: null | { left, right, split } } (null for a hidden glued half).
    let edgeGeom = [];
    // Hovered live entity: null | { kind: "edge" | "halfedge", id, idx, part }, where `part`
    // ("start" | "end" | "whole" | "seam-left" | "seam-right") is the glowed piece of edge idx.
    let liveHover = null;
    let liveHoverKey = "";

    function worldToSvg(p) {
      return [W / 2 + (p[0] - camCx) * camScale, H / 2 - (p[1] - camCy) * camScale];
    }

    // Client pixels -> SVG px of the drawn edge geometry (robust to letterboxing).
    function clientToSvgPx(clientX, clientY) {
      try {
        const m = svg.getScreenCTM();
        if (m) {
          const q = new DOMPoint(clientX, clientY).matrixTransform(m.inverse());
          return [q.x, q.y];
        }
      } catch (_) {}
      return worldToSvg(svgClientToWorld(clientX, clientY));
    }

    // Arc-length range [s0, s1] of a glowed `part` on an edge's drawn geometry.
    function partRange(geo, part) {
      const total = geo.total;
      if (part === "start") return [0, HALF_EDGE_GLOW * total];
      if (part === "end") return [(1 - HALF_EDGE_GLOW) * total, total];
      if (part === "seam-left" && geo.seam) return [0, geo.seam.split];
      if (part === "seam-right" && geo.seam) return [geo.seam.split, total];
      return [0, total];
    }

    function partPathD(geo, part) {
      const [s0, s1] = partRange(geo, part);
      if (s0 <= 0 && s1 >= geo.total) return geo.fullD;
      return routeToPathD(slicePolyline(geo.pts, geo.cum, s0, s1));
    }

    // The entity under the pointer on edge idx, mirroring the static hover regions of
    // `output::edge_hrefs`: the first and last quarter of an edge belong to the half-edge
    // at that end (a dangling edge's single half-edge owns both), the middle to the edge.
    // A glued annulus seam pair is one propagator of two dangling halves: near either
    // half's vertex the pointer is on that half's half-edge, elsewhere on the edge.
    function liveEdgeTarget(idx, clientX, clientY) {
      const geo = edgeGeom[idx];
      const whole = { kind: "edge", id: edgeLinkId(idx), idx, part: "whole" };
      if (!geo || geo.total <= 1e-6) return whole;
      const s = nearestArcLength(geo.pts, geo.cum, clientToSvgPx(clientX, clientY));
      if (geo.seam) {
        const { left, right, split } = geo.seam;
        const onlyHalf = (i) => halfEdgeAt(i, "source") ?? halfEdgeAt(i, "sink");
        if (s < split) {
          const hid = onlyHalf(left);
          return hid !== null && s / Math.max(split, 1e-6) < SEAM_HALF_EDGE_HOVER
            ? { kind: "halfedge", id: hid, idx, part: "seam-left" }
            : { kind: "edge", id: edgeLinkId(left), idx, part: "whole" };
        }
        const hid = onlyHalf(right);
        return hid !== null && (geo.total - s) / Math.max(geo.total - split, 1e-6) < SEAM_HALF_EDGE_HOVER
          ? { kind: "halfedge", id: hid, idx, part: "seam-right" }
          : { kind: "edge", id: edgeLinkId(right), idx, part: "whole" };
      }
      const t = s / geo.total;
      const src = halfEdgeAt(idx, "source"), snk = halfEdgeAt(idx, "sink");
      if (t < HALF_EDGE_HOVER && (src ?? snk) !== null) return { kind: "halfedge", id: src ?? snk, idx, part: "start" };
      if (t > 1 - HALF_EDGE_HOVER && (snk ?? src) !== null) return { kind: "halfedge", id: snk ?? src, idx, part: "end" };
      return whole;
    }

    // The free tip of a dangling edge belongs to its single half-edge (static outer region).
    function liveTipTarget(idx) {
      const src = halfEdgeAt(idx, "source"), snk = halfEdgeAt(idx, "sink");
      const hid = src ?? snk;
      if (hid === null) return { kind: "edge", id: edgeLinkId(idx), idx, part: "whole" };
      return { kind: "halfedge", id: hid, idx, part: src !== null ? "end" : "start" };
    }

    function paintHoverGlow() {
      const geo = liveHover && !dragState ? edgeGeom[liveHover.idx] : null;
      const d = geo ? partPathD(geo, liveHover.part) : "";
      if (!d) {
        hoverGlowEl.setAttribute("opacity", "0");
        return;
      }
      hoverGlowEl.setAttribute("d", d);
      hoverGlowEl.setAttribute("stroke-width", geo.glowWidth.toFixed(2));
      hoverGlowEl.setAttribute("opacity", liveHover.kind === "halfedge" ? "0.42" : "0.3");
    }

    function clearLiveHover() {
      liveHover = null;
      liveHoverKey = "";
      paintHoverGlow();
    }

    function svgClientToWorld(clientX, clientY) {
      const rect = svg.getBoundingClientRect();
      if (rect.width <= 0 || rect.height <= 0) return [camCx, camCy];
      const sx = ((clientX - rect.left) / rect.width) * W;
      const sy = ((clientY - rect.top) / rect.height) * H;
      return [camCx + (sx - W / 2) / camScale, camCy - (sy - H / 2) / camScale];
    }

    function deformedRoutes(nodes) {
      if (!liveMode) return baseRoutes;
      return baseRoutes.map((orig, ei) => {
        const meta = edgesMeta[ei];
        if (!meta || !orig || orig.length < 2) return orig || [];
        const hasSrc = meta.source !== undefined && meta.source !== null && nodes[meta.source];
        const hasSnk = meta.sink !== undefined && meta.sink !== null && nodes[meta.sink];
        if (hasSrc && hasSnk) {
          const dsx = nodes[meta.source][0] - baseNodes[meta.source][0];
          const dsy = nodes[meta.source][1] - baseNodes[meta.source][1];
          const dtx = nodes[meta.sink][0] - baseNodes[meta.sink][0];
          const dty = nodes[meta.sink][1] - baseNodes[meta.sink][1];
          const n = orig.length;
          return orig.map((p, k) => {
            const t = n > 1 ? k / (n - 1) : 0;
            return [p[0] + dsx * (1 - t) + dtx * t, p[1] + dsy * (1 - t) + dty * t];
          });
        }
        const anchor = hasSrc ? meta.source : (hasSnk ? meta.sink : null);
        if (anchor !== null) {
          const dx = nodes[anchor][0] - baseNodes[anchor][0];
          const dy = nodes[anchor][1] - baseNodes[anchor][1];
          return orig.map((p) => [p[0] + dx, p[1] + dy]);
        }
        return orig;
      });
    }

    function renderGeometry(nodes, routes, phaseLabel, wrapAlpha) {
      camScale = Math.min((W - 44) / Math.max(cam[1] - cam[0], 0.5), (H - 44) / Math.max(cam[3] - cam[2], 0.5));
      camCx = (cam[0] + cam[1]) / 2;
      camCy = (cam[2] + cam[3]) / 2;
      // Exact 1-to-1 scale factor from static linnest SVG points (1 layout unit = 13.5 pt) into live SVG px.
      const ptScale = camScale / 13.5;

      // Annulus concentric guide rings fade in smoothly as the strip closes into the annulus.
      const [ox, oy] = worldToSvg([0, 0]);
      const ringAlpha = wrapAlpha > 0.55 ? ((wrapAlpha - 0.55) / 0.45) * 0.72 : 0;
      guideRings.forEach(({ el, r }, i) => {
        el.setAttribute("cx", ox.toFixed(2));
        el.setAttribute("cy", oy.toFixed(2));
        el.setAttribute("r", Math.max(1, r * camScale).toFixed(2));
        el.setAttribute("stroke-width", ((i === 1 ? 0.6 : 0.5) * ptScale).toFixed(2));
        if (i === 1) {
          el.setAttribute("stroke-dasharray", `${(2.5 * ptScale).toFixed(2)} ${(2.5 * ptScale).toFixed(2)}`);
        }
        el.setAttribute("opacity", ringAlpha > 0.01 ? ringAlpha.toFixed(2) : "0");
      });

      // Render fully-styled edges, hit paths, dangling tip handles, & fermion arrowheads.
      // When fully wrapped onto the annulus (wrapAlpha >= 0.96), glued seam half-edge pairs combine
      // into one continuous propagator across the seam (no duplicate seam break or tip handles).
      const combineSeams = wrapAlpha >= 0.96 && seamPairs.length > 0;
      const stripPadWorld = 1.15;
      const annPuncR = 3.6 * ptScale;

      // Blue initial-state seam ray(s) in SVG px, shared by the seam overlay and the seam split gaps.
      // Morph: [[left], [right]] rays collapsing onto each other; annulus: one ray from the puncture rim.
      let seamSegs = null;
      if (morphT !== null && annTf) {
        const tf = annulusSeamTf(curRoutes && curRoutes.length ? curRoutes : baseRoutes, annTf);
        const b = tf.bounds;
        const es = tf["external-stretch"] || 1;
        const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
        const unstretch = (sx) => {
          if (Math.abs(es - 1) <= 1e-12) return sx;
          if (sx < xcl) return xcl - (xcl - sx) / es;
          if (sx > xcr) return xcr + (sx - xcr) / es;
          return sx;
        };
        const xL = unstretch(b.left), xR = unstretch(b.right);
        const yInner = b.bottom - stripPadWorld;
        const yOuter = b.top + stripPadWorld;
        // Collapse along the exact seam rays phi_L / phi_R so blue seams stay 100% collinear with external legs at every frame.
        seamSegs = [
          [worldToSvg(annMorphPoint([xL, yInner], tf, morphT, true)), worldToSvg(annMorphPoint([xL, yOuter], tf, morphT, false))],
          [worldToSvg(annMorphPoint([xR, yInner], tf, morphT, true)), worldToSvg(annMorphPoint([xR, yOuter], tf, morphT, false))],
        ];
      } else if (wrapAlpha > 0.15 && annTf) {
        const rOut = annTf["r-out"] || 2.0;
        const seamRad = ((annTf["seam-angle-deg"] ?? -90) * Math.PI) / 180;
        const c = worldToSvg([0, 0]);
        const outer = worldToSvg([(rOut + 0.80) * Math.cos(seamRad), (rOut + 0.80) * Math.sin(seamRad)]);
        const ol = Math.hypot(outer[0] - c[0], outer[1] - c[1]);
        // Start on the puncture rim (static `r0`), exactly like the red cut rays.
        const rim = ol > annPuncR + 2
          ? [c[0] + ((outer[0] - c[0]) / ol) * annPuncR, c[1] + ((outer[1] - c[1]) / ol) * annPuncR]
          : c;
        seamSegs = [[rim, outer]];
      }

      // Option A seam split gap (static `AnnulusOverlay::seam_split_gap`), faded in as the strip closes so
      // that combining the glued halves at wrapAlpha = 0.96 is pop-free.
      const seamGapWorld = Math.max(0, Number(ovMeta["seam-split-gap"] ?? 0.40) || 0);
      const seamGapRamp = (seamColor && annTf && seamGapWorld > 0)
        ? (() => { const t = Math.max(0, Math.min(1, (wrapAlpha - 0.75) / 0.21)); return t * t * (3 - 2 * t); })()
        : 0;
      // Mirrors `overlays::effective_cut_gap`: dashed/dotted strokes widen to DEFAULT_DASHED_CUT_GAP.
      const seamGapPxFor = (meta) => {
        const dashed = !!(meta.dash || meta.dashed);
        return (dashed ? Math.max(seamGapWorld, 0.78) : seamGapWorld) * camScale;
      };
      // Arc length along the smoothed combined route where it crosses the blue seam ray, searched near the
      // raw junction (left tip) so dragging either side keeps the gap centred on the ray.
      const seamCrossingArc = (pts, cum, junction, tipSvg) => {
        const STEPS = 8; // sampleSmoothRoute samples per interior control point
        const lo = Math.max(0, (junction - 2) * STEPS);
        const hi = Math.min(pts.length - 1, (junction + 1) * STEPS);
        const ray = seamSegs && seamSegs[0];
        let best = null;
        if (ray) {
          const [o, e] = ray;
          const dx = e[0] - o[0], dy = e[1] - o[1];
          for (let k = lo; k < hi; k++) {
            const a = pts[k], b = pts[k + 1];
            const sx = b[0] - a[0], sy = b[1] - a[1];
            const den = sx * dy - sy * dx;
            if (Math.abs(den) < 1e-9) continue;
            const u = ((o[0] - a[0]) * dy - (o[1] - a[1]) * dx) / den;
            const t = ((o[0] - a[0]) * sy - (o[1] - a[1]) * sx) / den;
            if (u < 0 || u > 1 || t < 0) continue;
            const px = a[0] + u * sx, py = a[1] + u * sy;
            const dist = Math.hypot(px - tipSvg[0], py - tipSvg[1]);
            if (!best || dist < best.dist) best = { s: cum[k] + u * (cum[k + 1] - cum[k]), dist };
          }
        }
        if (best) return best.s;
        for (let k = lo; k < hi; k++) {
          const a = pts[k], b = pts[k + 1];
          const sx = b[0] - a[0], sy = b[1] - a[1];
          const l2 = sx * sx + sy * sy;
          const u = l2 > 1e-12 ? Math.max(0, Math.min(1, ((tipSvg[0] - a[0]) * sx + (tipSvg[1] - a[1]) * sy) / l2)) : 0;
          const dist = Math.hypot(a[0] + u * sx - tipSvg[0], a[1] + u * sy - tipSvg[1]);
          if (!best || dist < best.dist) best = { s: cum[k] + u * (cum[k + 1] - cum[k]), dist };
        }
        return best ? best.s : cum[cum.length - 1] * 0.5;
      };
      // Visible [s0, s1] pieces of [lo, hi] after removing (possibly overlapping) gap intervals.
      const visiblePieces = (lo, hi, gaps) => {
        const sorted = gaps.slice().sort((g, h) => g[0] - h[0]);
        const out = [];
        let s = lo;
        for (const [g0, g1] of sorted) {
          if (g1 <= s) continue;
          if (g0 >= hi) break;
          if (g0 > s) out.push([s, g0]);
          s = Math.max(s, g1);
        }
        if (s < hi) out.push([s, hi]);
        return out;
      };
      const edgeMidSvg = [];
      const stripSrcRoutes = (curRoutes && curRoutes.length === routes.length) ? curRoutes : (baseRoutes || routes);
      const edgeMidStrip = (stripSrcRoutes || []).map((sr) => {
        if (!sr || sr.length < 2) return null;
        const c = polyCumLen(sr);
        const p = evalPolyAt(sr, c, c[c.length - 1] * 0.5);
        return [p.x, p.y];
      });
      const combinePairRoute = (leftIdx, rightIdx) => {
        const ra = routes[leftIdx], rb = routes[rightIdx];
        if (!ra || ra.length < 2 || !rb || rb.length < 2) return null;
        const ma = edgesMeta[leftIdx], mb = edgesMeta[rightIdx];
        // Orient left route from node -> seam tip, and right route from seam tip -> node.
        const aHasSrc = !!(ma && ma.source !== undefined && ma.source !== null);
        const bHasSrc = !!(mb && mb.source !== undefined && mb.source !== null);
        const aNodeToTip = aHasSrc ? ra : ra.slice().reverse();
        const bTipToNode = bHasSrc ? rb.slice().reverse() : rb;
        return {
          route: aNodeToTip.concat(bTipToNode.slice(1)),
          // Raw index of the seam junction (left tip) in the combined route.
          junction: aNodeToTip.length - 1,
          // Fermion-flow orientation of each half relative to the combined left -> right direction.
          leftForward: aHasSrc === !!(ma && ma.flow === true),
          rightForward: bHasSrc !== !!(mb && mb.flow === true),
        };
      };
      edgeGeom = [];
      (routes || []).forEach((r, i) => {
        const meta = edgesMeta[i];
        const pathEl = edgeEls[i];
        const hitEl = edgeHitEls[i];
        if (!meta || !pathEl || !r || r.length < 2) return;

        const seamInfo = combineSeams ? seamMap.get(i) : null;
        if (seamInfo && !seamInfo.primary) {
          pathEl.setAttribute("d", "");
          if (hitEl) hitEl.setAttribute("d", "");
          if (edgeGlowEls[i]) edgeGlowEls[i].setAttribute("d", "");
          // The primary half paints this half's arrow; clear it only if the primary cannot.
          const pr = routes[seamInfo.left];
          if (arrowEls[i] && !(pr && pr.length >= 2 && edgesMeta[seamInfo.left] && edgeEls[seamInfo.left])) {
            arrowEls[i].setAttribute("d", "");
          }
          // Its invisible tip must not catch hover or start a single-leg drag.
          if (tipEls[i]) {
            tipEls[i].g.setAttribute("opacity", "0");
            tipEls[i].hit.setAttribute("pointer-events", "none");
          }
          return;
        }

        const pair = (seamInfo && seamInfo.primary) ? combinePairRoute(seamInfo.left, seamInfo.right) : null;
        if (seamInfo && !pair && arrowEls[seamInfo.right]) arrowEls[seamInfo.right].setAttribute("d", "");
        const effectiveRoute = pair ? pair.route : r;
        const rawPts = effectiveRoute.map(worldToSvg);
        const pts = sampleSmoothRoute(rawPts);
        const cum = polyCumLen(pts);
        const total = cum[cum.length - 1];
        const mid = evalPolyAt(pts, cum, total * 0.5);
        edgeMidSvg[i] = [mid.x, mid.y];
        const baseD = meta.pattern ? null : routeToPathD(rawPts);
        // Hit & glow paths stay continuous across every gap (like red-cut edges), so drag/hover is seamless.
        if (hitEl) hitEl.setAttribute("d", baseD || routeToPathD(pts));
        const edgeSw = (meta["stroke-width"] || 1.1) * ptScale;
        pathEl.setAttribute("stroke-width", edgeSw.toFixed(2));
        const isDashed = !!(meta.dash || meta.dashed);
        if (meta.dash) {
          const scaledDash = meta.dash
            .trim()
            .split(/\s+/)
            .map((tok) => {
              const v = parseFloat(tok);
              return Number.isFinite(v) ? (v * ptScale).toFixed(2) : tok;
            })
            .join(" ");
          pathEl.setAttribute("stroke-dasharray", scaledDash);
        } else if (meta.dashed) {
          pathEl.setAttribute("stroke-dasharray", `${(3.0 * ptScale).toFixed(2)} ${(3.0 * ptScale).toFixed(2)}`);
        }
        if (edgeGlowEls[i]) {
          edgeGlowEls[i].setAttribute("d", baseD || routeToPathD(pts));
          edgeGlowEls[i].setAttribute("stroke-width", Math.max(7.5, edgeSw * 4.5).toFixed(2));
        }

        // Gap intervals [s0, s1] (px of arc length along `pts`) and the visible extent [lo, hi].
        const gaps = [];
        const startTrim = (meta.source !== undefined && meta.source !== null && nodesMeta[meta.source])
          ? (nodesMeta[meta.source].radius || 0) * camScale : 0;
        const endTrim = (meta.sink !== undefined && meta.sink !== null && nodesMeta[meta.sink])
          ? (nodesMeta[meta.sink].radius || 0) * camScale : 0;
        const usablePx = Math.max(0, total - startTrim - endTrim);
        const rawGapPx = (meta["split-gap"] || 0) * camScale;
        const refGapPx = Math.max(rawGapPx, (meta["split-gap-ref"] || 0) * camScale);
        const maxGapPx = 0.7 * usablePx;
        const gapPx = (refGapPx > maxGapPx && refGapPx > 0) ? rawGapPx * (maxGapPx / refGapPx) : rawGapPx;
        const splitMid = startTrim + usablePx * 0.5;
        const redGap = gapPx > 2.5 && usablePx > gapPx + 2;
        if (redGap) gaps.push([splitMid - gapPx * 0.5, splitMid + gapPx * 0.5]);
        const seamGapPx = seamGapRamp > 0 ? seamGapPxFor(meta) : 0;
        let lo = 0, hi = total, seamSplitS = null;
        if (pair) {
          // Glued IS propagator: open the seam gap straddling the exact blue-ray crossing (static Option A).
          seamSplitS = seamCrossingArc(pts, cum, pair.junction, rawPts[pair.junction]);
          const half = seamGapPx * 0.5;
          if (seamGapPx > 2.5 && seamSplitS > half + 4 && total - seamSplitS > half + 4) {
            gaps.push([Math.max(2, seamSplitS - half), Math.min(total - 2, seamSplitS + half)]);
          }
        } else if (meta.external && seamGapPx > 0) {
          // Unglued dangling half-edge folding onto the seam: trim its free tip (static `split_gap / 2`).
          const trim = 0.5 * seamGapPx * seamGapRamp;
          if (trim > 0.05 && total > trim + 8) {
            if (meta.source !== undefined && meta.source !== null) hi = total - trim;
            else lo = trim;
          }
        }
        edgeGeom[i] = {
          pts,
          cum,
          total,
          fullD: baseD || routeToPathD(pts),
          glowWidth: Math.max(7.5, edgeSw * 4.5),
          seam: pair ? { left: seamInfo.left, right: seamInfo.right, split: seamSplitS } : null,
        };
        const pieces = visiblePieces(lo, hi, gaps);
        const gapped = pieces.length !== 1 || pieces[0][0] > 0 || pieces[0][1] < total;
        // Static Option A splits use butt caps on solid strokes so the gap reads at its full width.
        const baseCap = meta["round-cap"] || meta.dashed ? "round" : "butt";
        pathEl.setAttribute("stroke-linecap", gapped && !isDashed ? "butt" : baseCap);
        if (arrowEls[i]) {
          arrowEls[i].setAttribute("stroke-width", (0.3 * ptScale).toFixed(2));
        }
        if (pair) {
          // Like static annulus, each glued half keeps its own fermion-flow arrow, at the middle
          // of its longest visible piece, oriented by that half: [0, split] is the left half.
          const halfArrowD = (a, b, forward) => {
            let best = null;
            pieces.forEach(([s0, s1]) => {
              const x0 = Math.max(s0, a), x1 = Math.min(s1, b);
              if (x1 - x0 > 0.5 && (!best || x1 - x0 > best[1] - best[0])) best = [x0, x1];
            });
            return best ? arrowTriangleD(slicePolyline(pts, cum, best[0], best[1]), forward, 0.5, camScale) : "";
          };
          if (arrowEls[i]) arrowEls[i].setAttribute("d", halfArrowD(0, seamSplitS, pair.leftForward));
          const right = seamInfo.right;
          if (arrowEls[right]) {
            arrowEls[right].setAttribute("stroke-width", (0.3 * ptScale).toFixed(2));
            arrowEls[right].setAttribute("d", halfArrowD(seamSplitS, total, pair.rightForward));
          }
        }
        if (!gapped) {
          pathEl.setAttribute("d", meta.pattern ? decoratedPathD(pts, meta.pattern, camScale) : baseD);
          if (arrowEls[i] && !pair) arrowEls[i].setAttribute("d", arrowTriangleD(pts, !!meta.flow, 0.5, camScale));
        } else {
          const slices = pieces.map(([s0, s1]) => slicePolyline(pts, cum, s0, s1));
          pathEl.setAttribute("d", slices
            .map((p) => decoratedPathD(p, meta.pattern, camScale))
            .filter(Boolean)
            .join(" "));
          if (!pair && arrowEls[i]) {
            // Red cut keeps the arrow on the first half off the gap; a trimmed tip keeps it centred.
            arrowEls[i].setAttribute("d", slices.length
              ? arrowTriangleD(slices[0], !!meta.flow, redGap ? 0.55 : 0.5, camScale)
              : "");
          }
        }

        if (tipEls[i]) {
          if (seamInfo) {
            tipEls[i].g.setAttribute("opacity", "0");
            tipEls[i].hit.setAttribute("pointer-events", "none");
          } else {
            const tipPt = (meta.source !== undefined && meta.source !== null)
              ? pts[pts.length - 1]
              : pts[0];
            // Glued seam tips fade out as their gap opens, so combining at wrapAlpha = 0.96 is pop-free.
            const tipAlpha = seamMap.has(i) ? 1 - seamGapRamp : 1;
            tipEls[i].g.setAttribute("opacity", tipAlpha.toFixed(3));
            tipEls[i].hit.setAttribute("pointer-events", "all");
            tipEls[i].dot.setAttribute("cx", tipPt[0].toFixed(2));
            tipEls[i].dot.setAttribute("cy", tipPt[1].toFixed(2));
            tipEls[i].dot.setAttribute("r", (2.4 * ptScale).toFixed(2));
            tipEls[i].dot.setAttribute("stroke-width", (1.0 * ptScale).toFixed(2));
            tipEls[i].hit.setAttribute("cx", tipPt[0].toFixed(2));
            tipEls[i].hit.setAttribute("cy", tipPt[1].toFixed(2));
          }
        }
      });

      // Full graph Y extents in world coordinates (for aligned FS strip bottom rail & seams).
      let graphWorldMinY = Infinity, graphWorldMaxY = -Infinity;
      for (const p of nodes || []) {
        if (p[1] < graphWorldMinY) graphWorldMinY = p[1];
        if (p[1] > graphWorldMaxY) graphWorldMaxY = p[1];
      }
      for (const r of routes || []) {
        for (const p of r || []) {
          if (p[1] < graphWorldMinY) graphWorldMinY = p[1];
          if (p[1] > graphWorldMaxY) graphWorldMaxY = p[1];
        }
      }

      // Unified live cut geometry:
      // - Forward-scattering Annulus: root locked at center (0, 0), only the ray moves.
      // - Forward-scattering Strip: NO red puncture root; bottom end glides on a lower horizontal rail.
      // - Strip -> Annulus animation: the open bottom rail collapses smoothly into center (0, 0).
      // - Generic amplitude cuts (no annTf): free unrooted curve.
      // Unit tangent (SVG px) of live edge `idx` at its midpoint, or null when degenerate.
      const liveEdgeTangent = (idx) => {
        const geo = edgeGeom[idx];
        if (!geo || geo.total <= 1e-6) return null;
        const s = geo.total * 0.5;
        const a = evalPolyAt(geo.pts, geo.cum, Math.max(0, s - 2));
        const b = evalPolyAt(geo.pts, geo.cum, Math.min(geo.total, s + 2));
        const l = Math.hypot(b.x - a.x, b.y - a.y);
        return l > 1e-6 ? [(b.x - a.x) / l, (b.y - a.y) / l] : null;
      };
      const computeCutGeom = (edgeIndices) => {
        const items = edgeIndices
          .map((id) => (edgeMidSvg[id] ? { id, svg: edgeMidSvg[id], strip: edgeMidStrip[id] } : null))
          .filter(Boolean);
        if (!items.length) return null;
        const ext = Math.max(20, camScale * 1.15);
        const centerSvg = worldToSvg([0, 0]);
        const isForward = !!annTf;

        if (isForward && morphT !== null) {
          const tf = annulusSeamTf(stripSrcRoutes, annTf);
          const b = tf.bounds;
          const ySpan = Math.max(b.top - b.bottom, 0.5);
          const vOf = (sp) => sp ? (sp[1] - b.bottom) / ySpan : 0.5;
          items.sort((a, c) => vOf(a.strip) - vOf(c.strip));
          const mids = items.map((it) => it.svg);
          const innerStrip = items[0].strip || [0.5 * (b.left + b.right), b.bottom];
          const es = tf["external-stretch"] || 1;
          const xcl = tf["x-core-left"], xcr = tf["x-core-right"];
          const unstretch = (sx) => {
            if (Math.abs(es - 1) <= 1e-12) return sx;
            if (sx < xcl) return xcl - (xcl - sx) / es;
            if (sx > xcr) return xcr + (sx - xcr) / es;
            return sx;
          };
          const yRailStrip = b.bottom - stripPadWorld;
          let rawRailX = innerStrip[0];
          if (items.length >= 2 && items[1].strip) {
            const dx = innerStrip[0] - items[1].strip[0];
            const dy = innerStrip[1] - items[1].strip[1];
            const len = Math.hypot(dx, dy);
            if (len > 1e-4 && Math.abs(dy / len) > 0.25) {
              const tRay = (yRailStrip - innerStrip[1]) / dy;
              if (tRay > 0) rawRailX = innerStrip[0] + Math.max(-1.8, Math.min(1.8, dx * tRay));
            }
          }
          const railX = Math.max(unstretch(b.left), Math.min(unstretch(b.right), rawRailX));
          // Collapse along the exact radial morph ray so the cut never kinks mid-roll and lands at (0, 0) at t = 1.
          const rootSvg = worldToSvg(annMorphPoint([railX, yRailStrip], tf, morphT, true));
          const first = mids[0], last = mids[mids.length - 1];
          const prev = mids.length >= 2 ? mids[mids.length - 2] : rootSvg;
          let dirX = last[0] - prev[0], dirY = last[1] - prev[1];
          const dLen = Math.hypot(dirX, dirY);
          if (dLen > 1) { dirX /= dLen; dirY /= dLen; } else { dirX = 0; dirY = -1; }
          let end = [last[0] + dirX * ext, last[1] + dirY * ext];
          if (morphT > 0.65) {
            const rOutPx = ((tf["r-out"] || 2.0) + 0.55) * camScale;
            const endR = Math.hypot(end[0] - centerSvg[0], end[1] - centerSvg[1]);
            if (endR < rOutPx) {
              const bump = (rOutPx - endR) * ((morphT - 0.65) / 0.35);
              end = [end[0] + dirX * bump, end[1] + dirY * bump];
            }
          }
          // Trim cleanly outside the central blue puncture rim when fully collapsed.
          let start = rootSvg;
          if (morphT >= 0.92) {
            const rx = first[0] - rootSvg[0], ry = first[1] - rootSvg[1];
            const rl = Math.hypot(rx, ry);
            if (rl > annPuncR + 2) start = [rootSvg[0] + (rx / rl) * annPuncR, rootSvg[1] + (ry / rl) * annPuncR];
          }
          return {
            curvePts: [start, ...mids, end],
            order: items.map((it) => it.id),
            puncPt: rootSvg,
            puncOpacity: 0,
            end,
            dirX,
            dirY,
          };
        }

        if (isForward && wrapAlpha > 0.5) {
          // Annulus mode: strictly rooted at center (0, 0); only the ray moves!
          items.sort((a, c) =>
            Math.hypot(a.svg[0] - centerSvg[0], a.svg[1] - centerSvg[1]) -
            Math.hypot(c.svg[0] - centerSvg[0], c.svg[1] - centerSvg[1])
          );
          const mids = items.map((it) => it.svg);
          const first = mids[0], last = mids[mids.length - 1];
          const prev = mids.length >= 2 ? mids[mids.length - 2] : centerSvg;
          let dirX = last[0] - prev[0], dirY = last[1] - prev[1];
          const dLen = Math.hypot(dirX, dirY);
          if (dLen > 1) { dirX /= dLen; dirY /= dLen; }
          else {
            const rl = Math.hypot(last[0] - centerSvg[0], last[1] - centerSvg[1]) || 1;
            dirX = (last[0] - centerSvg[0]) / rl;
            dirY = (last[1] - centerSvg[1]) / rl;
          }
          // Ensure outward ray always exits cleanly beyond r_out.
          const rOutPx = ((annTf["r-out"] || 2.0) + 0.55) * camScale;
          let end = [last[0] + dirX * ext, last[1] + dirY * ext];
          const endR = Math.hypot(end[0] - centerSvg[0], end[1] - centerSvg[1]);
          if (endR < rOutPx) {
            const bump = rOutPx - endR;
            end = [end[0] + dirX * bump, end[1] + dirY * bump];
          }
          const rx = first[0] - centerSvg[0], ry = first[1] - centerSvg[1];
          const rl = Math.hypot(rx, ry);
          const start = rl > annPuncR + 2 ? [centerSvg[0] + (rx / rl) * annPuncR, centerSvg[1] + (ry / rl) * annPuncR] : centerSvg;
          return {
            curvePts: [start, ...mids, end],
            order: items.map((it) => it.id),
            puncPt: centerSvg,
            puncOpacity: 0,
            end,
            dirX,
            dirY,
          };
        }

        // A flat-strip cut runs up the page. So does a steep edge, which a cut through it alone
        // must cross at right angles instead, or it would run along the edge.
        const loneTangent = items.length === 1 ? liveEdgeTangent(items[0].id) : null;
        const steep = !!loneTangent && Math.abs(loneTangent[1]) > 0.7;
        if (isForward && !steep) {
          // Flat-strip forward-scattering cut: open bottom end glides along the lower horizontal rail (no root puncture).
          items.sort((a, c) => c.svg[1] - a.svg[1]); // bottom to top in SVG coords
          const mids = items.map((it) => it.svg);
          const railWorldY = (Number.isFinite(graphWorldMinY) ? graphWorldMinY : annTf.bounds.bottom) - stripPadWorld;
          const topWorldY = (Number.isFinite(graphWorldMaxY) ? graphWorldMaxY : annTf.bounds.top) + stripPadWorld * 0.65;
          const railSvgY = worldToSvg([0, railWorldY])[1];
          const topSvgY = worldToSvg([0, topWorldY])[1];
          const first = mids[0], last = mids[mids.length - 1];
          let start = [first[0], Math.max(railSvgY, first[1] + 14)];
          if (mids.length >= 2) {
            const dx = first[0] - mids[1][0], dy = first[1] - mids[1][1];
            const len = Math.hypot(dx, dy);
            if (len > 1 && dy / len > 0.25) {
              const ux = dx / len, uy = dy / len;
              const t = (start[1] - first[1]) / uy;
              const sx = Math.max(-1.8 * camScale, Math.min(1.8 * camScale, ux * t));
              start = [first[0] + sx, start[1]];
            }
          }
          const prev = mids.length >= 2 ? mids[mids.length - 2] : start;
          let dirX = last[0] - prev[0], dirY = last[1] - prev[1];
          const dLen = Math.hypot(dirX, dirY);
          if (dLen > 1) { dirX /= dLen; dirY /= dLen; } else { dirX = 0; dirY = -1; }
          let end = [last[0] + dirX * ext, last[1] + dirY * ext];
          if (end[1] > topSvgY && dirY < -0.25) {
            const t = (topSvgY - last[1]) / dirY;
            const sx = Math.max(-1.4 * camScale, Math.min(1.4 * camScale, dirX * t));
            end = [last[0] + sx, topSvgY];
          }
          return {
            curvePts: [start, ...mids, end],
            order: items.map((it) => it.id),
            puncPt: start,
            puncOpacity: 0,
            end,
            dirX,
            dirY,
          };
        }

        // Free unrooted curve (amplitudes, and a lone steep edge of a flat strip). Through one
        // edge it crosses that edge at right angles, so the oriented flag side is well defined.
        items.sort((a, c) => c.svg[1] - a.svg[1]);
        const mids = items.map((it) => it.svg);
        const first = mids[0], last = mids[mids.length - 1];
        let [dirX, dirY] = mids.length === 1 ? singleEdgeCutDir(loneTangent) : [0, -1];
        if (mids.length >= 2) {
          const dx = last[0] - first[0], dy = last[1] - first[1];
          const len = Math.hypot(dx, dy);
          if (len > 1) { dirX = dx / len; dirY = dy / len; }
        }
        const start = [first[0] - dirX * ext, first[1] - dirY * ext];
        const end = [last[0] + dirX * ext, last[1] + dirY * ext];
        return {
          curvePts: [start, ...mids, end],
          order: items.map((it) => it.id),
          puncPt: start,
          puncOpacity: isForward ? 0 : 1,
          end,
          dirX,
          dirY,
        };
      };

      // Shared subgraph selection & active user cut (edge ids are static `link-id`s).
      const selState = card._sel ? card._sel.getState() : null;
      const ac = selState && selState.activeCut;
      const acKey = ac ? cutKey(ac.edges) : null;

      // Render live red FS cut curves + flag (+ puncture only when enabled & visible). The
      // flag marks an oriented cut. A user cut over the same edges replaces the drawing,
      // flag included: an unoriented one has no flag, an oriented one draws its own.
      cutEls.forEach(({ meta, g, path, flag, puncOuter, puncMark }) => {
        const replacedByUser = !!ac && cutKey((meta.edges || []).map(edgeLinkId)) === acKey;
        g.setAttribute("data-replaced", replacedByUser ? "true" : "false");
        const cg = replacedByUser ? null : computeCutGeom(meta.edges || []);
        if (!cg) { g.setAttribute("opacity", "0"); return; }
        g.setAttribute("opacity", "1");
        const cutSw = (meta.width ?? 1.15) * ptScale;
        path.setAttribute("d", cutCurvePathD(cg.curvePts));
        path.setAttribute("stroke-width", cutSw.toFixed(2));
        path.setAttribute("stroke-dasharray", `${(4.0 * ptScale).toFixed(2)} ${(3.0 * ptScale).toFixed(2)}`);
        if (meta["show-puncture"] && cg.puncOpacity > 0.02) {
          const prOuter = (meta["puncture-radius-pt"] ?? 3.4) * ptScale;
          const prCross = prOuter * Math.SQRT1_2;
          puncOuter.setAttribute("cx", cg.puncPt[0].toFixed(2));
          puncOuter.setAttribute("cy", cg.puncPt[1].toFixed(2));
          puncOuter.setAttribute("r", prOuter.toFixed(2));
          puncOuter.setAttribute("stroke-width", cutSw.toFixed(2));
          puncOuter.setAttribute("opacity", cg.puncOpacity.toFixed(2));
          puncMark.setAttribute("d",
            `M${(cg.puncPt[0] - prCross).toFixed(2)},${(cg.puncPt[1] - prCross).toFixed(2)} L${(cg.puncPt[0] + prCross).toFixed(2)},${(cg.puncPt[1] + prCross).toFixed(2)} ` +
            `M${(cg.puncPt[0] + prCross).toFixed(2)},${(cg.puncPt[1] - prCross).toFixed(2)} L${(cg.puncPt[0] - prCross).toFixed(2)},${(cg.puncPt[1] + prCross).toFixed(2)}`
          );
          puncMark.setAttribute("stroke-width", cutSw.toFixed(2));
          puncMark.setAttribute("opacity", cg.puncOpacity.toFixed(2));
        } else {
          puncOuter.setAttribute("opacity", "0");
          puncMark.setAttribute("opacity", "0");
        }
        const fScale = meta["flag-scale"] ?? 0.88;
        if (meta.flag && fScale > 0) {
          const hoist = 5.8 * fScale * ptScale;
          const fly = 5.0 * fScale * ptScale;
          flag.setAttribute("d", cutFlagD(cg.end, cg.dirX, cg.dirY, hoist, fly, 1));
          flag.setAttribute("stroke-width", (cutSw * 0.6).toFixed(2));
          flag.setAttribute("opacity", "1");
        } else {
          flag.setAttribute("opacity", "0");
        }
      });

      // Render live solid blue IS seam rays + pennant flags + annulus puncture (1-to-1 with static linnest).
      // An explicit 0 hides the ray or its flags; only absent settings take the defaults.
      const seamSw = (ovMeta["seam-width"] ?? (wrapAlpha > 0.5 ? 1.0 : 0.95)) * ptScale;
      const seamFScale = ovMeta["seam-flag-scale"] ?? 0.85;
      const seamFlagged = ovMeta["seam-show-flag"] !== false && seamFScale > 0;
      const paintSeamFlag = (flagEl, a, b, sideSign, visible) => {
        if (!flagEl) return;
        if (!visible || !seamFlagged) { flagEl.setAttribute("opacity", "0"); return; }
        const dx = b[0] - a[0], dy = b[1] - a[1];
        const len = Math.hypot(dx, dy);
        if (len < 4) { flagEl.setAttribute("opacity", "0"); return; }
        const ux = dx / len, uy = dy / len;
        const nx = -uy * sideSign, ny = ux * sideSign;
        const hoist = 5.8 * seamFScale * ptScale;
        const fly = 5.0 * seamFScale * ptScale;
        const tip = [b[0], b[1]];
        const base = [b[0] - ux * hoist, b[1] - uy * hoist];
        const mid = [(tip[0] + base[0]) * 0.5, (tip[1] + base[1]) * 0.5];
        const wing = [mid[0] + nx * fly, mid[1] + ny * fly];
        flagEl.setAttribute("d", `M${tip[0].toFixed(2)},${tip[1].toFixed(2)} L${base[0].toFixed(2)},${base[1].toFixed(2)} L${wing[0].toFixed(2)},${wing[1].toFixed(2)} Z`);
        flagEl.setAttribute("stroke-width", (seamSw * 0.6).toFixed(2));
        flagEl.setAttribute("opacity", "1");
      };
      const paintSeamPunc = (pt, visible) => {
        if (!seamPuncOuter || !seamPuncMark) return;
        if (!visible) {
          seamPuncOuter.setAttribute("opacity", "0");
          seamPuncMark.setAttribute("opacity", "0");
          return;
        }
        seamPuncOuter.setAttribute("cx", pt[0].toFixed(2));
        seamPuncOuter.setAttribute("cy", pt[1].toFixed(2));
        seamPuncOuter.setAttribute("r", annPuncR.toFixed(2));
        seamPuncOuter.setAttribute("stroke-width", seamSw.toFixed(2));
        seamPuncOuter.setAttribute("opacity", "1");
        const pr = annPuncR * Math.SQRT1_2;
        seamPuncMark.setAttribute("d",
          `M${(pt[0] - pr).toFixed(2)},${(pt[1] - pr).toFixed(2)} L${(pt[0] + pr).toFixed(2)},${(pt[1] + pr).toFixed(2)} ` +
          `M${(pt[0] + pr).toFixed(2)},${(pt[1] - pr).toFixed(2)} L${(pt[0] - pr).toFixed(2)},${(pt[1] + pr).toFixed(2)}`
        );
        seamPuncMark.setAttribute("stroke-width", seamSw.toFixed(2));
        seamPuncMark.setAttribute("opacity", "1");
      };
      if (seamEls.length === 2) {
        seamEls.forEach((l) => l.setAttribute("stroke-width", seamSw.toFixed(2)));
        if (morphT !== null && annTf && seamSegs) {
          const segs = seamSegs;
          const closed = morphT >= 0.96;
          seamEls.forEach((l, k) => {
            l.setAttribute("x1", segs[k][0][0].toFixed(2));
            l.setAttribute("y1", segs[k][0][1].toFixed(2));
            l.setAttribute("x2", segs[k][1][0].toFixed(2));
            l.setAttribute("y2", segs[k][1][1].toFixed(2));
            l.setAttribute("opacity", k === 1 && closed ? "0" : "0.95");
          });
          paintSeamFlag(seamFlagEls[0], segs[0][0], segs[0][1], 1, true);
          paintSeamFlag(seamFlagEls[1], segs[1][0], segs[1][1], 1, !closed);
          paintSeamPunc(worldToSvg([0, 0]), closed);
        } else if (wrapAlpha > 0.15) {
          if (annTf && seamSegs) {
            const [p0, p1] = seamSegs[0];
            seamEls[0].setAttribute("x1", p0[0].toFixed(2));
            seamEls[0].setAttribute("y1", p0[1].toFixed(2));
            seamEls[0].setAttribute("x2", p1[0].toFixed(2));
            seamEls[0].setAttribute("y2", p1[1].toFixed(2));
            seamEls[0].setAttribute("opacity", "0.95");
            seamEls[1].setAttribute("opacity", "0");
            paintSeamFlag(seamFlagEls[0], p0, p1, 1, true);
            paintSeamFlag(seamFlagEls[1], p0, p1, 1, false);
            paintSeamPunc(worldToSvg([0, 0]), true);
          } else {
            seamEls.forEach((l) => l.setAttribute("opacity", "0"));
            seamFlagEls.forEach((f) => f.setAttribute("opacity", "0"));
            paintSeamPunc([0, 0], false);
          }
        } else {
          let leftX = Infinity, rightX = -Infinity;
          (routes || []).forEach((r, i) => {
            if (!edgesMeta[i] || !edgesMeta[i].external || !r || r.length < 2) return;
            const tip = worldToSvg(r[r.length - 1]);
            const base = worldToSvg(r[0]);
            const extPt = (edgesMeta[i].source !== undefined && edgesMeta[i].source !== null) ? tip : base;
            if (extPt[0] < leftX) leftX = extPt[0];
            if (extPt[0] > rightX) rightX = extPt[0];
          });
          if (Number.isFinite(leftX) && rightX - leftX > 20 && Number.isFinite(graphWorldMinY)) {
            const yBotSvg = worldToSvg([0, graphWorldMinY - stripPadWorld])[1];
            const yTopSvg = worldToSvg([0, graphWorldMaxY + stripPadWorld])[1];
            const xs = [leftX, rightX];
            seamEls.forEach((l, k) => {
              l.setAttribute("x1", xs[k].toFixed(2));
              l.setAttribute("x2", xs[k].toFixed(2));
              l.setAttribute("y1", yBotSvg.toFixed(2));
              l.setAttribute("y2", yTopSvg.toFixed(2));
              l.setAttribute("opacity", "0.95");
              paintSeamFlag(seamFlagEls[k], [xs[k], yBotSvg], [xs[k], yTopSvg], 1, true);
            });
          } else {
            seamEls.forEach((l) => l.setAttribute("opacity", "0"));
            seamFlagEls.forEach((f) => f.setAttribute("opacity", "0"));
          }
          paintSeamPunc([0, 0], false);
        }
      }

      // Render vertices (hollow L / solid R + pin halo, 1-to-1 with static linnest proportions).
      (nodes || []).forEach((p, i) => {
        const entry = nodeEls[i];
        if (!entry) return;
        const [sx, sy] = worldToSvg(p);
        const rad = (entry.meta.radius || 0.16) * camScale;
        const nodeSw = (entry.meta["stroke-width"] || 1.0) * ptScale;
        entry.shape.setAttribute("stroke-width", nodeSw.toFixed(2));
        if (entry.meta.rectangular) {
          entry.shape.setAttribute("x", (sx - rad).toFixed(2));
          entry.shape.setAttribute("y", (sy - rad).toFixed(2));
          entry.shape.setAttribute("width", (rad * 2).toFixed(2));
          entry.shape.setAttribute("height", (rad * 2).toFixed(2));
        } else {
          entry.shape.setAttribute("cx", sx.toFixed(2));
          entry.shape.setAttribute("cy", sy.toFixed(2));
          entry.shape.setAttribute("r", rad.toFixed(2));
        }
        entry.pinHalo.setAttribute("cx", sx.toFixed(2));
        entry.pinHalo.setAttribute("cy", sy.toFixed(2));
        entry.pinHalo.setAttribute("r", (rad + 2.8 * ptScale).toFixed(2));
        entry.pinHalo.setAttribute("stroke-width", (1.1 * ptScale).toFixed(2));
        entry.pinHalo.setAttribute("stroke-dasharray", `${(2.2 * ptScale).toFixed(2)} ${(1.8 * ptScale).toFixed(2)}`);
        entry.pinHalo.setAttribute("opacity", pinnedNodes.has(i) ? "1" : "0");
        entry.hit.setAttribute("cx", sx.toFixed(2));
        entry.hit.setAttribute("cy", sy.toFixed(2));
      });

      if (phaseLabel) {
        phaseEl.textContent = phaseLabel;
        phaseEl.classList.toggle("is-wrap", phaseLabel.toLowerCase().includes("wrap"));
        phaseEl.classList.toggle("is-live", liveMode);
      }

      // Sync shared subgraph selection, L/Cut/R glows, Focus dimming, and live interactive cut curve!
      const hasSel = selState && (selState.edgeIds.size > 0 || selState.halfEdgeIds.size > 0 || selState.nodeIds.size > 0 || !!ac);
      svg.classList.toggle("is-focus-dim", !!(selState && selState.focusDim && hasSel));

      // Glowed parts of drawn edge i covered by selected half-edges (both halves of a glued pair).
      const selectedHalfParts = (i) => {
        const geo = edgeGeom[i];
        if (!geo || !selState || !selState.halfEdgeIds.size) return [];
        const members = geo.seam
          ? [[geo.seam.left, "seam-left"], [geo.seam.right, "seam-right"]]
          : [[i, null]];
        const parts = [];
        for (const [ei, seamPart] of members) {
          for (const end of ["source", "sink"]) {
            const hid = halfEdgeAt(ei, end);
            if (hid !== null && selState.halfEdgeIds.has(hid)) parts.push(seamPart || (end === "source" ? "start" : "end"));
          }
        }
        return parts;
      };

      edgesMeta.forEach((meta, i) => {
        const g = edgeGlowEls[i];
        const v = edgeEls[i];
        if (!g || !v) return;
        const eid = edgeLinkId(i);
        let color = null, op = 0, isSel = false, parts = null;
        if (ac) {
          if (ac.edges.includes(eid)) { color = "#dc2626"; op = 0.50; isSel = true; }
          else if ((ac.part === "L" || ac.part === "ALL") && ac.sides.leftEdges.has(eid)) { color = "#2563eb"; op = 0.34; isSel = true; }
          else if ((ac.part === "R" || ac.part === "ALL") && ac.sides.rightEdges.has(eid)) { color = "#d97706"; op = 0.34; isSel = true; }
        } else if (selState && selState.edgeIds.has(eid)) {
          color = "var(--accent, #2563eb)"; op = 0.45; isSel = true;
        } else {
          const halfParts = selectedHalfParts(i);
          if (halfParts.length) { color = "var(--accent, #2563eb)"; op = 0.45; isSel = true; parts = halfParts; }
        }
        const geo = edgeGeom[i];
        if (geo) g.setAttribute("d", parts ? parts.map((p) => partPathD(geo, p)).join(" ") : geo.fullD);
        g.setAttribute("opacity", String(op));
        if (color) g.setAttribute("stroke", color);
        v.classList.toggle("is-sel", isSel);
      });

      nodeEls.forEach((entry, i) => {
        const nid = nodeLinkId(i);
        let isSel = !!(selState && selState.nodeIds.has(nid));
        if (ac && !isSel) {
          if ((ac.part === "L" || ac.part === "ALL") && ac.sides.leftNodes.has(nid)) isSel = true;
          if ((ac.part === "R" || ac.part === "ALL") && ac.sides.rightNodes.has(nid)) isSel = true;
        }
        entry.g.classList.toggle("is-sel", isSel);
      });

      // Draw the user's cut (it replaces any trace cut over the same edges, see above); only
      // an oriented one carries a flag.
      userCutGroup.innerHTML = "";
      if (ac && ac.edges && ac.edges.length) {
        const edgeIndices = edgesMeta
          .map((_, i) => i)
          .filter((i) => ac.edges.includes(edgeLinkId(i)) && edgeGeom[i]);
        const cg = computeCutGeom(edgeIndices);
        if (cg) {
          const uSw = 1.15 * ptScale;
          const path = svgEl("path", {
            d: cutCurvePathD(cg.curvePts),
            fill: "none",
            stroke: "#dc2626",
            "stroke-width": uSw.toFixed(2),
            "stroke-dasharray": `${(4.0 * ptScale).toFixed(2)} ${(3.0 * ptScale).toFixed(2)}`,
            "stroke-linecap": "round",
          });
          userCutGroup.setAttribute("data-oriented", ac.oriented ? "true" : "false");
          userCutGroup.append(path);
          if (cg.puncOpacity > 0.02) {
            const prO = 3.4 * ptScale;
            const punc = svgEl("circle", {
              cx: cg.puncPt[0].toFixed(2),
              cy: cg.puncPt[1].toFixed(2),
              r: prO.toFixed(2),
              fill: "var(--linnet-surface, #ffffff)",
              stroke: "#dc2626",
              "stroke-width": uSw.toFixed(2),
              opacity: cg.puncOpacity.toFixed(2),
            });
            userCutGroup.append(punc);
          }
          if (ac.oriented) {
            // Wing from the L side (the selected half-edges' vertices) across the cut into R.
            const sidePts = cg.order.map((ci) => {
              const em = edgesMeta[ci];
              let l = null, r = null;
              for (const ni of [em.source, em.sink]) {
                if (ni === undefined || ni === null || !nodes[ni]) continue;
                const nid = nodeLinkId(ni);
                if (!l && ac.sides.leftNodes.has(nid)) l = worldToSvg(nodes[ni]);
                else if (!r && ac.sides.rightNodes.has(nid)) r = worldToSvg(nodes[ni]);
              }
              return l || r ? { l, r } : null;
            });
            const flag = svgEl("path", {
              class: "linnest-cut-flag",
              d: cutFlagD(cg.end, cg.dirX, cg.dirY, 5.8 * 0.88 * ptScale, 5.0 * 0.88 * ptScale, orientedFlagSide(cg.curvePts, sidePts)),
              fill: "#dc2626",
              stroke: "#dc2626",
              "stroke-width": (uSw * 0.6).toFixed(2),
              "stroke-linejoin": "round",
            });
            userCutGroup.append(flag);
          }
        }
      }
      paintHoverGlow();
    }

    function stopLiveLoop() {
      if (liveRaf) { cancelAnimationFrame(liveRaf); liveRaf = null; }
    }

    function dropWasmSession() {
      if (wasmHandle && _impredWasm) {
        _impredWasm.drop(wasmHandle);
      }
      wasmHandle = 0;
    }

    if (projBtn && annTf) {
      projBtn.hidden = false;
      projBtn.addEventListener("click", () => {
        if (!liveMode) enterLiveMode();
        liveAnnulus = !liveAnnulus;
        projBtn.classList.toggle("is-active", liveAnnulus);
        projBtn.textContent = liveAnnulus ? "Flat Strip" : "Annulus";
        const disp = displaySnapshot(curNodes, curRoutes);
        cam = frameBounds(disp.nodes, disp.routes);
        renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
      });
    }

    function syncPinButton() {
      if (!unpinBtn) return;
      unpinBtn.hidden = pinnedNodes.size === 0;
      unpinBtn.textContent = pinnedNodes.size > 0 ? `Unpin (${pinnedNodes.size})` : "Unpin";
    }

    function annulusSeamTf(stripRoutes, baseTf) {
      if (!baseTf) return null;
      if (!seamPairs.length) return baseTf;
      let leftX = Infinity, rightX = -Infinity;
      for (const [ea, eb] of seamPairs) {
        for (const ei of [ea, eb]) {
          const r = stripRoutes[ei];
          const meta = edgesMeta[ei];
          if (!r || r.length < 2 || !meta) continue;
          const tip = (meta.source !== undefined && meta.source !== null) ? r[r.length - 1] : r[0];
          if (tip[0] < leftX) leftX = tip[0];
          if (tip[0] > rightX) rightX = tip[0];
        }
      }
      if (!Number.isFinite(leftX) || rightX - leftX < 0.2) return baseTf;
      const es = baseTf["external-stretch"] || 1;
      const xcl = baseTf["x-core-left"], xcr = baseTf["x-core-right"];
      const stretchX = (x) => {
        if (Math.abs(es - 1) <= 1e-12) return x;
        if (x < xcl) return xcl - es * (xcl - x);
        if (x > xcr) return xcr + es * (x - xcr);
        return x;
      };
      return {
        ...baseTf,
        bounds: {
          ...baseTf.bounds,
          left: stretchX(leftX),
          right: stretchX(rightX),
        },
      };
    }

    let morphT = null; // null = static strip/annulus; [0, 1] = continuous conformal roll
    let animMorphRunning = false;
    let animMorphRaf = null;
    let animMorphStartMs = 0;

    function displaySnapshot(stripNodes, stripRoutes) {
      // Simulate ImPrEd strictly in the flat strip, mapping smoothly via morphT or annulus.
      if (morphT !== null && annTf) {
        const tf = annulusSeamTf(stripRoutes, annTf);
        return {
          nodes: stripNodes.map((p) => annMorphPoint(p, tf, morphT)),
          routes: stripRoutes.map((r) => mapRouteMorph(r, tf, morphT)),
          wrapAlpha: morphT,
        };
      }
      if (liveAnnulus && annTf) {
        const tf = annulusSeamTf(stripRoutes, annTf);
        return {
          nodes: stripNodes.map((p) => annMapPoint(p, tf)),
          routes: stripRoutes.map((r) => mapRouteToAnnulus(r, tf)),
          wrapAlpha: 1.0,
        };
      }
      return { nodes: stripNodes, routes: stripRoutes, wrapAlpha: 0.0 };
    }

    function enterLiveMode(forceAnnulus) {
      if (liveMode) return;
      setPlaying(false);
      liveMode = true;
      const f = trace.frames[frameIdx];
      if (typeof forceAnnulus === "boolean") {
        liveAnnulus = forceAnnulus && !!annTf;
      } else {
        const activeTab = card.querySelector(".view-tab.is-active");
        const tabLbl = activeTab ? (activeTab.dataset.viewLabel || "").toLowerCase() : "";
        const isWrap = (f.phase || "").toLowerCase().includes("wrap") || tabLbl === "annulus";
        liveAnnulus = isWrap && !!annTf;
      }
      if (projBtn) {
        projBtn.classList.toggle("is-active", liveAnnulus);
        projBtn.textContent = liveAnnulus ? "Flat Strip" : "Annulus";
      }
      const bootWasm = (wasm) => {
        if (!liveMode) return;
        if (trace["impred-state"] && wasm) {
          dropWasmSession();
          wasmHandle = wasm.create(trace["impred-state"]);
          if (wasmHandle) {
            const snap = wasm.frame(wasmHandle);
            if (snap) {
              curNodes = snap.nodes || [];
              curRoutes = snap.routes || [];
              const disp = displaySnapshot(curNodes, curRoutes);
              if (morphT === null) cam = frameBounds(disp.nodes, disp.routes);
              renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
              statusEl.textContent = `linnet ImPrEd · drag vertices, edges, or legs`;
            }
            return true;
          }
        }
        return false;
      };
      if (trace["impred-state"]) {
        // Paint immediately from the settled layout frame before asynchronously warming WASM.
        curNodes = (f.nodes || []).map((p) => [p[0], p[1]]);
        curRoutes = (f.routes || []).map((r) => r.map((p) => [p[0], p[1]]));
        const initDisp = displaySnapshot(curNodes, curRoutes);
        if (morphT === null) cam = frameBounds(initDisp.nodes, initDisp.routes);
        renderGeometry(initDisp.nodes, initDisp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", initDisp.wrapAlpha);
        if (_impredWasm && bootWasm(_impredWasm)) return;
        statusEl.textContent = "linnet ImPrEd · ready";
        const warm = () => {
          loadImpredWasm().then((wasm) => {
            if (!bootWasm(wasm) && liveMode) {
              startLiveLoop();
            }
          });
        };
        if (typeof requestIdleCallback === "function") {
          requestIdleCallback(warm, { timeout: 250 });
        } else {
          setTimeout(warm, 32);
        }
        return;
      }
      // Fallback for legacy traces without impred-state.
      curNodes = (f.nodes || []).map((p) => [p[0], p[1]]);
      baseNodes = curNodes.map((p) => [p[0], p[1]]);
      baseRoutes = (f.routes || []).map((r) => r.map((p) => [p[0], p[1]]));
      curRoutes = baseRoutes;
      velNodes = curNodes.map(() => [0, 0]);
      springEdges = [];
      edgesMeta.forEach((e) => {
        if (e.source !== undefined && e.source !== null && e.sink !== undefined && e.sink !== null && e.source !== e.sink) {
          const a = baseNodes[e.source], b = baseNodes[e.sink];
          if (a && b) {
            springEdges.push({
              u: e.source,
              v: e.sink,
              rest: Math.max(0.35, Math.hypot(b[0] - a[0], b[1] - a[1])),
            });
          }
        }
      });
      startLiveLoop();
    }

    function stepPhysics() {
      const n = curNodes.length;
      const fx = new Float64Array(n);
      const fy = new Float64Array(n);

      // Hooke springs along internal edges (preserve settled proportions).
      const kSpring = 0.14;
      for (const s of springEdges) {
        const a = curNodes[s.u], b = curNodes[s.v];
        const dx = b[0] - a[0], dy = b[1] - a[1];
        const d = Math.hypot(dx, dy) || 1e-4;
        const f = kSpring * (d - s.rest);
        const ux = (dx / d) * f, uy = (dy / d) * f;
        fx[s.u] += ux; fy[s.u] += uy;
        fx[s.v] -= ux; fy[s.v] -= uy;
      }

      // Soft vertex-vertex repulsion so nodes never collapse onto each other.
      const kRepel = 0.045;
      for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
          const dx = curNodes[j][0] - curNodes[i][0];
          const dy = curNodes[j][1] - curNodes[i][1];
          const d2 = dx * dx + dy * dy + 0.08;
          const d = Math.sqrt(d2);
          if (d < 2.2) {
            const f = kRepel / d2;
            const rx = (dx / d) * f, ry = (dy / d) * f;
            fx[i] -= rx; fy[i] -= ry;
            fx[j] += rx; fy[j] += ry;
          }
        }
      }

      // Gentle anchor tether toward original frame so the graph stays grounded & responsive.
      const kAnchor = 0.012;
      for (let i = 0; i < n; i++) {
        fx[i] += (baseNodes[i][0] - curNodes[i][0]) * kAnchor;
        fy[i] += (baseNodes[i][1] - curNodes[i][1]) * kAnchor;
      }

      let maxMove = 0;
      const damp = 0.78;
      for (let i = 0; i < n; i++) {
        if ((dragState && dragState.kind === "node" && dragState.id === i) || pinnedNodes.has(i)) {
          velNodes[i][0] = 0;
          velNodes[i][1] = 0;
          continue;
        }
        velNodes[i][0] = (velNodes[i][0] + fx[i]) * damp;
        velNodes[i][1] = (velNodes[i][1] + fy[i]) * damp;
        curNodes[i][0] += velNodes[i][0];
        curNodes[i][1] += velNodes[i][1];
        const m = Math.hypot(velNodes[i][0], velNodes[i][1]);
        if (m > maxMove) maxMove = m;
      }
      return maxMove;
    }

    function applyDragAt(clientX, clientY) {
      if (!dragState) return;
      const world = svgClientToWorld(clientX, clientY);
      const useMorph = morphT !== null && !!annTf;
      const tf = (useMorph || liveAnnulus) ? annulusSeamTf(curRoutes, annTf) : null;
      const strip = useMorph && tf
        ? annMorphUnmap(world, tf, morphT, dragState.kind !== "seam")
        : ((liveAnnulus && tf) ? annUnmapPoint(world, tf, dragState.kind !== "seam") : world);
      if (wasmHandle && _impredWasm) {
        if (dragState.kind === "node") {
          _impredWasm.setDrag(wasmHandle, dragState.id, strip[0], strip[1]);
        } else if (dragState.kind === "seam") {
          _impredWasm.setDragSeamPair(wasmHandle, dragState.left, dragState.right, strip[1]);
        } else if (dragState.kind === "edge") {
          _impredWasm.setDragEdge(wasmHandle, dragState.id, strip[0], strip[1]);
        }
      } else if (dragState.kind === "node" && curNodes[dragState.id]) {
        curNodes[dragState.id][0] = world[0];
        curNodes[dragState.id][1] = world[1];
      }
    }

    function startLiveLoop() {
      stopLiveLoop();
      const loop = () => {
        if (!liveMode || panel.hidden) { liveRaf = null; return; }
        const pinNote = pinnedNodes.size ? ` · ${pinnedNodes.size} pinned` : "";
        if (wasmHandle && _impredWasm) {
          const snap = _impredWasm.step(wasmHandle, dragState ? 2 : 1);
          if (snap) {
            curNodes = snap.nodes || curNodes;
            curRoutes = snap.routes || curRoutes;
            const mv = Number(snap["max-movement"] || 0);
            const disp = displaySnapshot(curNodes, curRoutes);
            renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
            statusEl.textContent = `linnet ImPrEd · iter ${snap.iteration} · Δ ${mv.toFixed(3)}${pinNote}`;
            if (mv > 0.0008 && (dragState || !snap.done)) {
              liveRaf = requestAnimationFrame(loop);
            } else {
              liveRaf = null;
            }
            return;
          }
        }
        const maxMove = stepPhysics();
        const routes = deformedRoutes(curNodes);
        const f = trace.frames[frameIdx];
        const wrapAlpha = (f.phase || "").toLowerCase().includes("wrap") ? 1.0 : 0.0;
        renderGeometry(curNodes, routes, "Interactive", wrapAlpha);
        statusEl.textContent = `live spring · Δ ${maxMove.toFixed(3)}${pinNote}`;
        if (dragState || maxMove > 0.0004) {
          liveRaf = requestAnimationFrame(loop);
        } else {
          liveRaf = null;
        }
      };
      liveRaf = requestAnimationFrame(loop);
    }

    // 4px pointer-movement threshold distinguishes click (inspect/select) from live ImPrEd drag.
    // Track move/up/cancel on window so dragState can never get stuck if the cursor leaves the element.
    function bindDragHandle(el, makeDragState, onClickSelect) {
      let pending = null; // { pointerId, startX, startY, active }
      const onMove = (ev) => {
        if (!pending || pending.pointerId !== ev.pointerId) return;
        if (!pending.active) {
          if (Math.hypot(ev.clientX - pending.startX, ev.clientY - pending.startY) < 4) return;
          pending.active = true;
          enterLiveMode();
          dragState = makeDragState();
          clearLiveHover();
          hidePopover();
          if (stage) stage.classList.add("is-dragging");
        }
        applyDragAt(ev.clientX, ev.clientY);
        if (!liveRaf) startLiveLoop();
      };
      const finish = (ev, cancelled) => {
        if (!pending || (ev && ev.pointerId !== undefined && pending.pointerId !== ev.pointerId)) return;
        const wasActive = pending.active;
        pending = null;
        window.removeEventListener("pointermove", onMove);
        window.removeEventListener("pointerup", onUp);
        window.removeEventListener("pointercancel", onCancel);
        window.removeEventListener("blur", onBlur);
        if (wasActive) {
          dragState = null;
          if (stage) stage.classList.remove("is-dragging");
          if (wasmHandle && _impredWasm) _impredWasm.clearDrag(wasmHandle);
          if (!liveRaf) startLiveLoop();
        } else if (!cancelled && onClickSelect) {
          onClickSelect(ev);
        }
      };
      const onUp = (ev) => finish(ev, false);
      const onCancel = (ev) => finish(ev, true);
      const onBlur = () => finish(null, true);

      el.addEventListener("pointerdown", (ev) => {
        if (ev.button !== 0) return;
        ev.stopPropagation();
        if (trace["impred-state"] && !_impredWasm) loadImpredWasm();
        pending = { pointerId: ev.pointerId, startX: ev.clientX, startY: ev.clientY, active: false };
        window.addEventListener("pointermove", onMove);
        window.addEventListener("pointerup", onUp);
        window.addEventListener("pointercancel", onCancel);
        window.addEventListener("blur", onBlur);
      });
    }

    const cardInspector = card.querySelector(".inspector");
    const selectLiveEntity = (kind, id, label, ev) => {
      if (card._sel) {
        card._sel.selectEntity(kind, id, ev);
        return;
      }
      if (!cardInspector) return;
      const entries = [];
      if (label) entries.push(["particle", label]);
      renderInspector(cardInspector, { kind, id: String(id), obj: { particle: label }, entries }, false);
    };

    const repaintCurrentLive = () => {
      if (panel.hidden) return;
      if (liveMode) {
        const disp = displaySnapshot(curNodes, curRoutes);
        renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
      } else {
        const f = trace.frames[frameIdx];
        if (!f) return;
        const isWrap = (f.phase || "").toLowerCase().includes("wrap");
        const wrapAlpha = isWrap ? Math.max(0.15, 1.0 - Number(f["max-movement"] || 0)) : 0.0;
        renderGeometry(baseNodes, baseRoutes, f.phase || "Solving", wrapAlpha);
      }
    };

    if (card._sel) {
      card._sel.onChange(repaintCurrentLive);
      card._sel.setLiveVisible(!panel.hidden);
      card._sel.setPinHandler((nodeIds) => {
        enterLiveMode();
        nodeIds.forEach((nid) => {
          const idx = nodesMeta.findIndex((_, i) => nodeLinkId(i) === nid);
          if (idx < 0) return;
          if (wasmHandle && _impredWasm) {
            if (_impredWasm.setPinned(wasmHandle, idx, true)) pinnedNodes.add(idx);
          } else {
            pinnedNodes.add(idx);
          }
        });
        syncPinButton();
        repaintCurrentLive();
      });
    }

    svg.addEventListener("click", (ev) => {
      if (ev.target === svg && card._sel && card._hasSelection && card._hasSelection()) {
        card._sel.clear();
      }
    });

    const liveHoverMeta = (kind, id, fallbackLabel) => {
      const fromGraph = card._sel && card._sel.getMeta(kind, id);
      if (fromGraph) return fromGraph;
      return { kind, id: String(id), obj: fallbackLabel ? { particle: fallbackLabel } : {}, entries: [] };
    };
    // Inspection meta of a live edge/half-edge target from `liveEdgeTarget`/`liveTipTarget`.
    const liveTargetMeta = (target) => {
      if (target.kind !== "halfedge") return liveHoverMeta("edge", target.id, edgesMeta[target.idx] && edgesMeta[target.idx].label);
      const fromGraph = card._sel && card._sel.getMeta("halfedge", target.id);
      if (fromGraph) return fromGraph;
      const [occurrence] = halfEdgeEnds.get(target.id) || [];
      return (occurrence && traceHalfEdgeMeta(occurrence.idx, occurrence.end))
        || { kind: "halfedge", id: String(target.id), obj: {}, entries: [] };
    };
    // Without selection a click pins nothing either, as on a selected element.
    const isSelected = (meta) => !card._sel || card._sel.isSelected(meta);
    const selectLiveTarget = (target, ev) => {
      const meta = liveTargetMeta(target);
      if (card._sel) {
        card._sel.selectEntity(target.kind, target.id, ev, meta);
        return;
      }
      if (cardInspector) renderInspector(cardInspector, meta, false);
    };
    // Hover resolves the entity under the pointer on every move, so sliding along an edge
    // switches between its source half-edge, the edge, and its sink half-edge.
    const bindLiveTargetHover = (el, resolve) => {
      const update = (ev) => {
        if (dragState) {
          clearLiveHover();
          hidePopover();
          return;
        }
        const target = resolve(ev.clientX, ev.clientY);
        const key = `${target.kind}:${target.id}:${target.idx}:${target.part}`;
        liveHover = target;
        paintHoverGlow();
        const m = liveTargetMeta(target);
        if (key !== liveHoverKey) {
          liveHoverKey = key;
          if (cardInspector) renderInspector(cardInspector, m, false);
        }
        showPopover(m, ev, isSelected(m));
      };
      el.addEventListener("pointerenter", update);
      el.addEventListener("pointermove", update);
      el.addEventListener("pointerleave", () => {
        clearLiveHover();
        hidePopover();
        if (!cardInspector) return;
        if (card._hasSelection && card._hasSelection()) return;
        renderInspector(cardInspector, null, false);
      });
    };
    const bindLiveHover = (el, kind, id, fallbackLabel) => {
      el.addEventListener("pointerenter", (ev) => {
        if (dragState) return;
        const m = liveHoverMeta(kind, id, fallbackLabel);
        if (cardInspector) renderInspector(cardInspector, m, false);
        showPopover(m, ev, isSelected(m));
      });
      el.addEventListener("pointermove", (ev) => {
        if (dragState) { hidePopover(); return; }
        const m = liveHoverMeta(kind, id, fallbackLabel);
        showPopover(m, ev, isSelected(m));
      });
      el.addEventListener("pointerleave", () => {
        hidePopover();
        if (!cardInspector) return;
        if (card._hasSelection && card._hasSelection()) return;
        renderInspector(cardInspector, null, false);
      });
    };

    // Bind pointer drag (>=4px), click-to-select (<4px), unified hover, & double-click pin on every vertex.
    nodeEls.forEach(({ hit }, idx) => {
      const nid = nodeLinkId(idx);
      bindLiveHover(hit, "node", nid, null);
      bindDragHandle(hit, () => ({ kind: "node", id: idx }), (ev) => selectLiveEntity("node", nid, null, ev));
      hit.addEventListener("dblclick", (ev) => {
        ev.preventDefault();
        ev.stopPropagation();
        enterLiveMode();
        const nextPin = !pinnedNodes.has(idx);
        if (wasmHandle && _impredWasm) {
          if (_impredWasm.setPinned(wasmHandle, idx, nextPin)) {
            if (nextPin) pinnedNodes.add(idx);
            else pinnedNodes.delete(idx);
          }
        } else {
          if (nextPin) pinnedNodes.add(idx);
          else pinnedNodes.delete(idx);
        }
        syncPinButton();
        repaintCurrentLive();
      });
    });

    // Bind pointer drag (>=4px), half-edge-aware hover, & click-to-select (<4px) on every
    // edge: a click selects the half-edge or edge under the pointer.
    edgeHitEls.forEach((hit, idx) => {
      const resolve = (x, y) => liveEdgeTarget(idx, x, y);
      bindLiveTargetHover(hit, resolve);
      bindDragHandle(
        hit,
        () => {
          const seamInfo = liveAnnulus ? seamMap.get(idx) : null;
          if (seamInfo) return { kind: "seam", id: idx, left: seamInfo.left, right: seamInfo.right };
          return { kind: "edge", id: idx };
        },
        (ev) => selectLiveTarget(resolve(ev.clientX, ev.clientY), ev)
      );
    });

    // Bind pointer drag & hover on every dangling tip handle (the tip is its half-edge).
    tipEls.forEach((entry) => {
      if (!entry) return;
      const resolve = () => liveTipTarget(entry.edgeIdx);
      bindLiveTargetHover(entry.hit, resolve);
      bindDragHandle(
        entry.hit,
        () => ({ kind: "edge", id: entry.edgeIdx }),
        (ev) => selectLiveTarget(resolve(), ev)
      );
    });

    function drawFrame(idx, snapCamera) {
      liveMode = false;
      liveAnnulus = false;
      stopLiveLoop();
      dropWasmSession();
      dragState = null;
      frameIdx = Math.max(0, Math.min(trace.frames.length - 1, idx));
      const f = trace.frames[frameIdx];
      baseNodes = (f.nodes || []).map((p) => [p[0], p[1]]);
      baseRoutes = (f.routes || []).map((r) => r.map((p) => [p[0], p[1]]));
      const target = frameBounds(baseNodes, baseRoutes);
      if (snapCamera || frameIdx === 0) {
        cam = target;
      } else {
        const a = 0.22;
        cam = [
          cam[0] + (target[0] - cam[0]) * a,
          cam[1] + (target[1] - cam[1]) * a,
          cam[2] + (target[2] - cam[2]) * a,
          cam[3] + (target[3] - cam[3]) * a,
        ];
      }
      const isWrap = (f.phase || "").toLowerCase().includes("wrap");
      const wrapAlpha = isWrap ? Math.max(0.15, 1.0 - Number(f["max-movement"] || 0)) : 0.0;
      renderGeometry(baseNodes, baseRoutes, f.phase || "Solving", wrapAlpha);
      scrub.value = String(frameIdx);
      statusEl.textContent = `frame ${frameIdx + 1}/${trace.frames.length} · iter ${f.iteration} · Δ ${Number(f["max-movement"] || 0).toFixed(3)}`;
    }

    function stopTimer() {
      if (timer) { clearTimeout(timer); timer = null; }
    }

    function tick() {
      stopTimer();
      if (!playing || panel.hidden) return;
      drawFrame(frameIdx);
      if (frameIdx + 1 < trace.frames.length) {
        frameIdx += 1;
        const f = trace.frames[frameIdx];
        const baseMs = (f.phase || "").toLowerCase().includes("wrap") ? 55 : 42;
        timer = setTimeout(tick, Math.max(16, Math.round(baseMs / speed)));
      } else {
        playing = false;
        playBtn.textContent = "Replay";
      }
    }

    function setPlaying(next) {
      playing = next;
      playBtn.textContent = playing ? "Pause" : (frameIdx + 1 >= trace.frames.length ? "Replay" : "Play");
      if (playing) {
        liveMode = false;
        stopLiveLoop();
        if (frameIdx + 1 >= trace.frames.length) frameIdx = 0;
        tick();
      } else {
        stopTimer();
      }
    }

    playBtn.addEventListener("click", () => setPlaying(!playing));
    prevBtn.addEventListener("click", () => { setPlaying(false); drawFrame(frameIdx - 1, true); });
    nextBtn.addEventListener("click", () => { setPlaying(false); drawFrame(frameIdx + 1, true); });
    replayBtn.addEventListener("click", () => { pinnedNodes.clear(); syncPinButton(); frameIdx = 0; setPlaying(true); });
    if (fitBtn) {
      // Fit only recenters & rescales the camera; preserves all vertex pins!
      fitBtn.addEventListener("click", () => {
        if (liveMode) {
          const disp = displaySnapshot(curNodes, curRoutes);
          cam = frameBounds(disp.nodes, disp.routes);
          renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
        } else {
          drawFrame(frameIdx, true);
        }
      });
    }
    if (unpinBtn) {
      unpinBtn.addEventListener("click", () => {
        pinnedNodes.clear();
        syncPinButton();
        if (wasmHandle && _impredWasm) {
          _impredWasm.clearPins(wasmHandle);
          _impredWasm.reheat(wasmHandle, 0.9);
        }
        if (liveMode && !liveRaf) startLiveLoop();
      });
    }
    if (resetBtn) {
      resetBtn.addEventListener("click", () => {
        pinnedNodes.clear();
        syncPinButton();
        setPlaying(false);
        drawFrame(frameIdx, true);
      });
    }
    scrub.addEventListener("input", () => { setPlaying(false); drawFrame(Number(scrub.value), true); });
    speedBtns.forEach((b) => {
      b.addEventListener("click", () => {
        speed = Number(b.dataset.speed) || 1.0;
        speedBtns.forEach((x) => x.classList.toggle("is-active", x === b));
      });
    });

    const isLiveOnly = !!trace["impred-state"] && trace.frames.length <= 3;
    if (isLiveOnly) {
      panel.classList.add("is-live-only");
      toggle.textContent = "Live";
      toggle.title = "Switch to interactive live linnet ImPrEd WASM layout";
    }

    // Sync card Strip/Annulus view tabs directly with live projection when live is open.
    card.querySelectorAll(".view-tab").forEach((tab) => {
      tab.addEventListener("click", () => {
        if (panel.hidden || !liveMode) return;
        const lbl = (tab.dataset.viewLabel || "").toLowerCase();
        if (lbl === "strip" || lbl === "annulus") {
          const wantAnn = lbl === "annulus" && !!annTf;
          if (wantAnn !== liveAnnulus) {
            liveAnnulus = wantAnn;
            if (projBtn) {
              projBtn.classList.toggle("is-active", liveAnnulus);
              projBtn.textContent = liveAnnulus ? "Flat Strip" : "Annulus";
            }
            const disp = displaySnapshot(curNodes, curRoutes);
            cam = frameBounds(disp.nodes, disp.routes);
            renderGeometry(disp.nodes, disp.routes, liveAnnulus ? "Annulus ImPrEd" : "ImPrEd WASM", disp.wrapAlpha);
          }
        }
      });
    });

    const openLivePanel = () => {
      panel.hidden = false;
      slot.hidden = true;
      toggle.classList.add("is-active");
      toggle.textContent = isLiveOnly ? "Static" : "■ Final SVG";
      if (card._sel) card._sel.setLiveVisible(true);
      if (isLiveOnly) {
        frameIdx = trace.frames.length - 1;
        drawFrame(frameIdx, true);
        enterLiveMode();
      } else {
        frameIdx = 0;
        setPlaying(true);
      }
    };
    card._startLiveFromStatic = () => {
      if (panel.hidden) openLivePanel();
    };

    toggle.addEventListener("click", () => {
      closePopover();
      const open = panel.hidden;
      if (open) {
        openLivePanel();
      } else {
        panel.hidden = true;
        slot.hidden = false;
        toggle.classList.remove("is-active");
        toggle.textContent = isLiveOnly ? "Live" : "▶ Layout";
        if (card._sel) card._sel.setLiveVisible(false);
        setPlaying(false);
        stopLiveLoop();
        if (card._resyncSelection) card._resyncSelection();
      }
    });

    const isBare = root.dataset.bare === "true";
    const startAnnulus = root.dataset.startAnnulus === "true";
    const animateAnnulus = root.dataset.animateAnnulus === "true" && !!annTf;
    const bareCorner = card.querySelector(".bare-corner");
    const bareAnimToggle = card.querySelector(".bare-anim-toggle");
    const bareAnimScrub = card.querySelector(".bare-anim-scrub");
    const bareResetBtn = card.querySelector(".bare-reset-btn");

    let morphCamPair = null;
    const computeMorphBounds = (t) => {
      if (!annTf) return frameBounds(curNodes, curRoutes);
      const tf = annulusSeamTf(curRoutes && curRoutes.length ? curRoutes : baseRoutes, annTf);
      const srcN = curNodes && curNodes.length ? curNodes : baseNodes;
      const srcR = curRoutes && curRoutes.length ? curRoutes : baseRoutes;
      const b0 = frameBounds(srcN.map((p) => annMorphPoint(p, tf, 0)), srcR.map((r) => mapRouteMorph(r, tf, 0)));
      const b1 = frameBounds(srcN.map((p) => annMorphPoint(p, tf, 1)), srcR.map((r) => mapRouteMorph(r, tf, 1)));
      morphCamPair = [b0, b1];
      const u = typeof t === "number" ? Math.max(0, Math.min(1, t)) : 0;
      const s = u * u * (3 - 2 * u);
      return [
        b0[0] + (b1[0] - b0[0]) * s,
        b0[1] + (b1[1] - b0[1]) * s,
        b0[2] + (b1[2] - b0[2]) * s,
        b0[3] + (b1[3] - b0[3]) * s,
      ];
    };

    const paintMorphAt = (t) => {
      morphT = Math.max(0, Math.min(1, t));
      liveAnnulus = morphT >= 0.96;
      if (bareAnimScrub) bareAnimScrub.value = String(Math.round(morphT * 1000));
      if (!morphCamPair) computeMorphBounds(morphT);
      if (morphCamPair) {
        const [b0, b1] = morphCamPair;
        const s = morphT * morphT * (3 - 2 * morphT);
        cam = [
          b0[0] + (b1[0] - b0[0]) * s,
          b0[1] + (b1[1] - b0[1]) * s,
          b0[2] + (b1[2] - b0[2]) * s,
          b0[3] + (b1[3] - b0[3]) * s,
        ];
      }
      const srcN = curNodes && curNodes.length ? curNodes : baseNodes;
      const srcR = curRoutes && curRoutes.length ? curRoutes : baseRoutes;
      const disp = displaySnapshot(srcN, srcR);
      renderGeometry(disp.nodes, disp.routes, morphT > 0.5 ? "Annulus wrap" : "Strip", disp.wrapAlpha);
    };

    const stopAnimMorph = () => {
      animMorphRunning = false;
      if (animMorphRaf) { cancelAnimationFrame(animMorphRaf); animMorphRaf = null; }
      if (bareAnimToggle) bareAnimToggle.textContent = "▶";
    };

    const startAnimMorph = () => {
      if (!annTf) return;
      stopAnimMorph();
      animMorphRunning = true;
      if (bareAnimToggle) bareAnimToggle.textContent = "⏸";
      // Smooth ping-pong cycle: 0.7s Strip -> 1.8s Roll -> 1.4s Annulus -> 1.8s Unroll (5.7s total).
      const HOLD_S = 700, ROLL = 1800, HOLD_A = 1400, UNROLL = 1800;
      const CYCLE = HOLD_S + ROLL + HOLD_A + UNROLL;
      const ease = (u) => u * u * (3 - 2 * u);
      const curPhaseMs = morphT !== null ? HOLD_S + morphT * ROLL : 0;
      animMorphStartMs = performance.now() - curPhaseMs;
      const stepAnim = (now) => {
        if (!animMorphRunning || panel.hidden) { animMorphRaf = null; return; }
        const dt = ((now - animMorphStartMs) % CYCLE + CYCLE) % CYCLE;
        let t;
        if (dt < HOLD_S) t = 0;
        else if (dt < HOLD_S + ROLL) t = ease((dt - HOLD_S) / ROLL);
        else if (dt < HOLD_S + ROLL + HOLD_A) t = 1;
        else t = 1 - ease((dt - HOLD_S - ROLL - HOLD_A) / UNROLL);
        paintMorphAt(t);
        animMorphRaf = requestAnimationFrame(stepAnim);
      };
      animMorphRaf = requestAnimationFrame(stepAnim);
    };

    if (isBare && bareCorner) {
      bareCorner.hidden = false;
      if (animateAnnulus) {
        bareCorner.classList.add("is-anim");
        if (bareAnimToggle) {
          bareAnimToggle.hidden = false;
          bareAnimToggle.addEventListener("click", () => {
            if (animMorphRunning) stopAnimMorph();
            else startAnimMorph();
          });
        }
        if (bareAnimScrub) {
          bareAnimScrub.hidden = false;
          bareAnimScrub.addEventListener("input", () => {
            stopAnimMorph();
            paintMorphAt(Number(bareAnimScrub.value) / 1000);
          });
        }
      }
      if (bareResetBtn && trace["impred-state"]) {
        bareResetBtn.hidden = false;
        bareResetBtn.addEventListener("click", () => {
          pinnedNodes.clear();
          syncPinButton();
          dropWasmSession();
          liveMode = false;
          drawFrame(trace.frames.length - 1, true);
          enterLiveMode(startAnnulus || (morphT !== null && morphT >= 0.96));
          if (animateAnnulus) cam = computeMorphBounds();
        });
      }
    }

    if (isBare) {
      panel.hidden = false;
      slot.hidden = true;
      if (card._sel) card._sel.setLiveVisible(true);
      frameIdx = trace.frames.length - 1;
      const f = trace.frames[frameIdx];
      baseNodes = (f.nodes || []).map((p) => [p[0], p[1]]);
      baseRoutes = (f.routes || []).map((r) => r.map((p) => [p[0], p[1]]));
      curNodes = baseNodes.map((p) => [p[0], p[1]]);
      curRoutes = baseRoutes.map((r) => r.map((p) => [p[0], p[1]]));
      if (animateAnnulus) {
        morphT = 0;
        cam = computeMorphBounds(0);
        if (trace["impred-state"]) enterLiveMode(false);
        paintMorphAt(0);
        startAnimMorph();
      } else {
        enterLiveMode(startAnnulus);
      }
    } else {
      drawFrame(0);
      if (!panel.hidden && playing) {
        toggle.textContent = isLiveOnly ? "Static" : "■ Final SVG";
        if (isLiveOnly) enterLiveMode();
        else tick();
      } else {
        playBtn.textContent = "Play";
      }
    }
  }

  document.querySelectorAll(".card").forEach(initTracePlayer);
})();
"##;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::svg::trace::{TraceEdge, TraceFrame, TraceNode, TraceOverlays, TracePattern};

    #[test]
    fn gallery_renders_multi_view_both_tags_trace_and_escapes_metadata() {
        let mut gallery = HtmlGallery::new("QED <2-loop> & Cuts");
        gallery.options.subtitle = Some("strip & annulus".to_owned());
        gallery.push(HtmlCard {
            id: "gl38".to_owned(),
            title: "GL38 <cut 0>".to_owned(),
            section: Some("cross_sections".to_owned()),
            subtitle: Some("e+ e- -> t t~ H".to_owned()),
            tags: vec!["e3".to_owned(), "annulus".to_owned()],
            views: vec![
                HtmlView::new(
                    "Strip",
                    r##"<?xml version="1.0"?><svg viewBox="0 0 10 10"><a href="#linnet-edge-0?{&quot;particle&quot;:&quot;g&quot;}"><rect width="4" height="4"/></a></svg>"##,
                ),
                HtmlView::new(
                    "Annulus",
                    r#"<svg viewBox="0 0 10 10"><circle cx="5" cy="5" r="3"/></svg>"#,
                ),
            ],
            trace: Some(LayoutTrace {
                nodes: vec![TraceNode {
                    id: 0,
                    link_id: None,
                    radius: 0.16,
                    rectangular: false,
                    fill: "#ffffff".to_owned(),
                    stroke: "#3d2645".to_owned(),
                    stroke_width: 1.0,
                }],
                edges: vec![TraceEdge {
                    id: 0,
                    link_id: None,
                    source: Some(0),
                    sink: None,
                    stroke: "#3d2645".to_owned(),
                    stroke_width: 1.1,
                    dash: None,
                    round_cap: false,
                    dashed: false,
                    pattern: Some(TracePattern::Wave {
                        amplitude: 0.14,
                        wavelength: 0.36,
                    }),
                    flow: Some(true),
                    split_gap: 0.4,
                    split_gap_ref: None,
                    cut: true,
                    external: true,
                    label: Some("t".to_owned()),
                    source_half_edge: Some(0),
                    sink_half_edge: None,
                }],
                overlays: TraceOverlays::default(),
                impred_state: None,
                frames: vec![TraceFrame {
                    iteration: 0,
                    phase: "EC-planar seed".to_owned(),
                    max_movement: 0.0,
                    nodes: vec![[0.0, 0.0]],
                    routes: vec![vec![[0.0, 0.0], [1.0, 0.0]]],
                }],
            }),
        });
        let html = gallery.render();
        assert!(html.contains("<!doctype html>"));
        assert!(html.contains("QED &lt;2-loop&gt; &amp; Cuts"));
        assert!(html.contains("data-global-view=\"Strip\""));
        assert!(html.contains("data-global-view=\"Annulus\""));
        assert!(html.contains("data-global-view=\"__both__\""));
        assert!(html.contains("data-tag=\"e3\""));
        assert!(html.contains("class=\"trace-panel\""));
        // The live player resolves half-edges by these keys; absent ends are omitted.
        assert!(html.contains("\"source-half-edge\":0"));
        assert!(!html.contains("sink-half-edge"));
        assert!(html.contains("data-linnet-interactive=\"true\""));
        assert!(!html.contains("<?xml"));
    }

    #[test]
    fn standalone_svg_wraps_single_card() {
        let html = render_standalone_svg("Demo", "<svg viewBox=\"0 0 20 20\"></svg>");
        assert!(html.contains("<title>Demo</title>"));
        assert!(html.contains("style=\"--cols:1\""));
        assert!(!html.contains("id=\"linnest-search\""));
    }

    #[test]
    fn themed_svgs_get_the_themed_stage_surface() {
        let mut gallery = HtmlGallery::new("Themes");
        for (id, svg) in [
            (
                "feynkit",
                r#"<svg class="feynkit-diagram-svg" viewBox="0 0 10 10"><style>.feynkit-diagram-svg{--feynkit-surface:#ffffff;}</style><circle cx="5" cy="5" r="3"/></svg>"#,
            ),
            (
                "plain",
                r#"<svg viewBox="0 0 10 10"><circle cx="5" cy="5" r="3"/></svg>"#,
            ),
        ] {
            gallery.push(HtmlCard::single(id, id, svg));
        }
        let html = gallery.render();
        let stages: Vec<_> = html
            .match_indices("<div class=\"stage")
            .map(|(start, _)| &html[start..start + html[start..].find('>').unwrap()])
            .filter(|tag| tag.contains("data-view-idx"))
            .collect();
        assert_eq!(stages.len(), 2, "{stages:?}");
        assert!(stages[0].starts_with("<div class=\"stage is-themed\""));
        assert!(stages[1].starts_with("<div class=\"stage\""));
        // FeynKit vertex fills and halos must match the gallery's stage surface.
        assert!(html.contains("--feynkit-surface: var(--linnet-surface);"));
    }

    /// Body of the first `GALLERY_CSS` rule whose selector list ends with the
    /// line `selector`.
    fn gallery_rule(selector: &str) -> &'static str {
        let head = format!("\n{selector} {{");
        let start = GALLERY_CSS
            .find(&head)
            .unwrap_or_else(|| panic!("missing rule {selector}"))
            + head.len();
        let len = GALLERY_CSS[start..].find('}').expect("unterminated rule");
        &GALLERY_CSS[start..start + len]
    }

    /// Declarations of the first `interactive.css` rule for `selector`.
    fn interactive_declarations(selector: &str) -> Vec<&'static str> {
        let css = include_str!("interactive.css");
        let start = css.find(&format!("{selector} {{")).expect("selector") + selector.len() + 2;
        let len = css[start..].find('}').expect("unterminated rule");
        css[start..start + len]
            .split(';')
            .map(str::trim)
            .filter(|decl| !decl.is_empty())
            .collect()
    }

    #[test]
    fn standalone_interactive_svgs_are_themed() {
        let svg = format!(
            "<svg data-linnet-interactive=\"true\"><style>{}</style></svg>",
            include_str!("interactive.css")
        );
        assert!(is_themed_svg(&svg));
        assert!(is_themed_svg(
            "<svg style=\"--linnet-paper:#ffffff\"><rect/></svg>"
        ));
        assert!(!is_themed_svg("<svg><rect fill=\"#ffffff\"/></svg>"));
    }

    #[test]
    fn gallery_theme_toggle_mirrors_interactive_tokens() {
        for (theme, interactive) in [
            (
                "light",
                "svg[data-linnet-interactive][data-theme=\"light\"]",
            ),
            ("dark", "svg[data-linnet-interactive][data-theme=\"dark\"]"),
        ] {
            let rule = gallery_rule(&format!(
                ":root[data-theme=\"{theme}\"] .stage.is-themed svg[data-linnet-interactive]:not([data-theme])"
            ));
            let decls = interactive_declarations(interactive);
            assert_eq!(decls.len(), 9, "{decls:?}");
            for decl in decls {
                assert!(rule.contains(&format!("{decl};")), "{theme}: {decl}");
            }
        }
    }

    #[test]
    fn mixed_view_card_themes_only_the_visible_stage() {
        let mut gallery = HtmlGallery::new("Mixed");
        let mut card = HtmlCard::single(
            "mixed",
            "Mixed",
            r#"<svg class="feynkit-diagram-svg" viewBox="0 0 10 10"><style>.feynkit-diagram-svg{--feynkit-surface:#ffffff;}</style></svg>"#,
        );
        card.views[0].label = "Themed".to_owned();
        card.views.push(HtmlView::new(
            "Plain",
            r#"<svg viewBox="0 0 10 10"><circle cx="5" cy="5" r="3"/></svg>"#,
        ));
        gallery.push(card);
        let html = gallery.render();
        assert!(html.contains("<div class=\"stage is-themed\" data-view-idx=\"0\""));
        assert!(html.contains("<div class=\"stage\" data-view-idx=\"1\""));
        assert!(html.contains("data-view-idx=\"1\" data-view-label=\"Plain\" hidden>"));

        // A hidden themed sibling must not repaint the wrapper of a plain view.
        assert!(!GALLERY_CSS.contains(".stage-wrap:has(.stage.is-themed)"));
        let single = gallery_rule(
            ".stage-wrap:not(.is-compare):has(.stage.is-themed:not([hidden]) > svg:not([data-theme]))",
        );
        assert!(single.contains("background: var(--linnet-surface);"));
        assert!(gallery_rule(".stage-wrap").contains("background: #ffffff;"));

        // Compare mode paints each stage with the canvas its own ink needs.
        assert!(gallery_rule(".stage-wrap.is-compare").contains("background: transparent;"));
        assert!(gallery_rule(".stage-wrap.is-compare .stage").contains("background: #ffffff;"));
        assert!(gallery_rule(
            ".stage-wrap.is-compare .stage.is-themed:has(> svg:not([data-theme]))"
        )
        .contains("background: var(--linnet-surface);"));
        assert!(
            gallery_rule(".stage-wrap.is-compare .stage:has(> svg[data-theme=\"dark\"])")
                .contains("background: #1c2025;")
        );
    }

    #[test]
    fn bare_mode_keeps_the_canvas_of_unthemed_stages() {
        let mut gallery = HtmlGallery::new("Bare");
        gallery.options.bare = true;
        gallery.push(HtmlCard::single(
            "plain",
            "Plain",
            r#"<svg viewBox="0 0 10 10"><circle cx="5" cy="5" r="3"/></svg>"#,
        ));
        let html = gallery.render();
        assert!(html.contains(" data-bare=\"true\""));
        assert!(html.contains("<div class=\"stage\" data-view-idx=\"0\""));

        let bare_wrap = gallery_rule(":root[data-bare=\"true\"] .stage-wrap");
        assert!(!bare_wrap.contains("background"), "{bare_wrap}");
        // Only stages that follow the page theme drop their canvas.
        let transparent = gallery_rule(
            ":root[data-bare=\"true\"] .stage-wrap.is-compare .stage.is-themed:has(> svg:not([data-theme]))",
        );
        assert!(transparent.contains("background: transparent !important;"));
        assert!(GALLERY_CSS.contains(
            ":root[data-bare=\"true\"] .stage-wrap:not(.is-compare):has(.stage.is-themed:not([hidden]) > svg:not([data-theme])),\n"
        ));
        let transparent_rules = GALLERY_CSS
            .lines()
            .filter(|line| line.starts_with(":root[data-bare=\"true\"]"))
            .filter(|line| line.contains("background: transparent !important"))
            .collect::<Vec<_>>();
        assert!(
            transparent_rules
                .iter()
                .all(|line| !line.contains(".stage-wrap {")),
            "{transparent_rules:?}"
        );
    }

    #[test]
    fn explicitly_themed_svgs_keep_their_own_surface() {
        let mut gallery = HtmlGallery::new("Explicit");
        gallery.push(HtmlCard::single(
            "light",
            "Light",
            r#"<svg class="feynkit-diagram-svg" data-theme="light" viewBox="0 0 10 10"><style>.feynkit-diagram-svg{--feynkit-surface:#ffffff;}</style></svg>"#,
        ));
        let html = gallery.render();
        assert!(html.contains("<div class=\"stage is-themed\" data-view-idx=\"0\""));

        // The page surface must not override an SVG that pins its own theme.
        assert!(!GALLERY_CSS
            .contains(".stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg) {"));
        let aligned = gallery_rule(
            ".stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg):not([data-theme])",
        );
        assert!(aligned.contains("--feynkit-surface: var(--linnet-surface);"));
        assert!(aligned.contains("--linnet-playground-surface: var(--linnet-surface);"));

        for (theme, background) in [("light", "#ffffff"), ("dark", "#1c2025")] {
            let wrap = gallery_rule(&format!(
                ".stage-wrap:not(.is-compare):has(.stage:not([hidden]) > svg[data-theme=\"{theme}\"])"
            ));
            assert!(
                wrap.contains(&format!("background: {background};")),
                "{theme}"
            );
            let surface = gallery_rule(&format!(".stage > svg[data-theme=\"{theme}\"]"));
            assert!(
                surface.contains(&format!("--linnet-surface: {background};")),
                "{theme}"
            );
            let pinned_surface = gallery_rule(&format!(
                ".stage.is-themed :is(.feynkit-diagram-svg, .linnet-playground-svg)[data-theme=\"{theme}\"]"
            ));
            assert!(
                pinned_surface.contains(&format!("--feynkit-surface: {background};")),
                "{theme}"
            );
            assert!(
                pinned_surface.contains(&format!("--linnet-playground-surface: {background};")),
                "{theme}"
            );
        }
    }
}
