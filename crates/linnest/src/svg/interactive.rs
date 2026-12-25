use std::collections::{BTreeMap, BTreeSet};

/// Marks the hit box of a half-edge label among the links of its half-edge.
const HALF_EDGE_TARGET: &str = "data-linnet-half-edge-target";

/// Browser script that drives the identity links of an interactive Linnest SVG.
///
/// [`Scene::interactive_svg`](super::Scene::interactive_svg) inlines it into standalone SVG
/// output; notebook hosts that render several scenes in one document load it once instead.
pub const INTERACTIVE_SCRIPT: &str = include_str!("interactive.js");

/// Stylesheet for the controls of [`INTERACTIVE_SCRIPT`], inlined and loaded alongside it.
pub const INTERACTIVE_STYLE: &str = include_str!("interactive.css");

impl super::Scene {
    /// Decorate only the identity links emitted by Linnest, leaving its drawing intact.
    pub fn interactive_svg(svg: &str) -> Result<String, String> {
        Self::decorate_interactive_svg(svg, true, false)
    }

    /// Decorate Linnest identity links (`data-linnet-kind`, `data-linnet-id`,
    /// `data-linnet-detail`) without embedding the standalone SVG `<script>`
    /// runtime — used by host pages like [`super::html::HtmlGallery`] that provide
    /// their own inspector, pan/zoom, and cross-view linked highlighting.
    pub(crate) fn interactive_svg_markup(svg: &str) -> Result<String, String> {
        Self::decorate_interactive_svg(svg, false, false)
    }

    /// Compact widget-transport decoration: omits the embedded `<style>` /
    /// `<script>` runtime (cached once per parent document by hash) and
    /// deduplicates repeated `data-linnet-detail` JSON payloads into a single
    /// `<script type="application/json" data-linnet-details="true">` table.
    pub fn interactive_svg_widget(svg: &str) -> Result<String, String> {
        Self::decorate_interactive_svg(svg, false, true)
    }

    fn decorate_interactive_svg(
        svg: &str,
        embed_runtime: bool,
        dedup_details: bool,
    ) -> Result<String, String> {
        let document = roxmltree::Document::parse(svg)
            .map_err(|error| format!("invalid Typst SVG: {error}"))?;
        let root = document.root_element();
        let mut edits = Vec::new();
        let mut seen = BTreeSet::new();
        let mut details = BTreeMap::new();
        let mut detail_table: Vec<String> = Vec::new();
        let mut detail_indices: BTreeMap<String, usize> = BTreeMap::new();
        let links: Vec<_> = root
            .descendants()
            .filter(|node| node.has_tag_name("a"))
            .filter_map(|node| {
                let href = node
                    .attribute("href")
                    .or_else(|| node.attribute(("http://www.w3.org/1999/xlink", "href")))?;
                Some((node, href, href.strip_prefix("#linnet-")?))
            })
            .collect();
        // The label of a half-edge follows its hit regions but takes the focus.
        let labelled: BTreeSet<_> = links
            .iter()
            .filter(|(node, ..)| node.has_attribute(HALF_EDGE_TARGET))
            .map(|(_, _, identity)| identity.split_once('?').map_or(*identity, |(id, _)| id))
            .collect();
        for (node, href, identity) in links {
            let (identity, detail) = identity.split_once('?').unwrap_or((identity, "{}"));
            let Some((kind, id)) = identity.split_once('-') else {
                continue;
            };
            if !matches!(kind, "node" | "edge" | "halfedge")
                || id.is_empty()
                || !id.bytes().all(|byte| byte.is_ascii_digit())
            {
                continue;
            }
            // An edge's many hit targets carry the same inspection payload.
            // Cache by the full href: one identity may have distinct details.
            let (title, detail_attr, detail_json) = details.entry(href).or_insert_with(|| {
                let label = match kind {
                    "node" => "Node",
                    "halfedge" => "Half-edge",
                    _ => "Edge",
                };
                let detail = serde_json::from_str::<serde_json::Value>(detail)
                    .ok()
                    .filter(serde_json::Value::is_object)
                    .unwrap_or_else(|| serde_json::json!({}));
                let title = match detail.get("summary").and_then(serde_json::Value::as_str) {
                    Some(summary) => format!("{label} {id} · {summary}"),
                    None => format!("{label} {id}"),
                };
                let title = title
                    .replace('&', "&amp;")
                    .replace('"', "&quot;")
                    .replace('<', "&lt;")
                    .replace('>', "&gt;");
                let detail_raw = detail.to_string();
                // Attribute text is encoded, not interpreted as markup or executable source.
                let detail_attr = detail_raw
                    .replace('&', "&amp;")
                    .replace('"', "&quot;")
                    .replace('<', "&lt;")
                    .replace('>', "&gt;");
                (title, detail_attr, detail_raw)
            });
            let is_label = node.has_attribute(HALF_EDGE_TARGET);
            let focusable = !node.has_attribute("data-linnet-carrier")
                && (is_label || !labelled.contains(identity));
            let tabindex = if focusable && seen.insert(identity) {
                0
            } else {
                -1
            };
            let range = node.range();
            let open_end = range.start + svg[range.clone()].find('>').expect("SVG anchor") + 1;
            // Keep the original transform and link geometry byte-for-byte. Removing the
            // destination prevents fragment navigation when scripts are unavailable.
            let mut opening = svg[range.start..open_end].to_owned();
            let mut destinations = node
                .attributes()
                .filter(|attribute| attribute.name() == "href")
                .map(|attribute| attribute.range())
                .collect::<Vec<_>>();
            destinations.sort_by_key(|range| range.start);
            for attribute in destinations.into_iter().rev() {
                opening.replace_range(
                    attribute.start - range.start..attribute.end - range.start,
                    "",
                );
            }
            if dedup_details {
                let ref_idx = *detail_indices
                    .entry(detail_json.clone())
                    .or_insert_with(|| {
                        let idx = detail_table.len();
                        detail_table.push(detail_json.clone());
                        idx
                    });
                opening.insert_str(
                    opening.len() - 1,
                    &format!(
                        " role=\"button\" tabindex=\"{tabindex}\" aria-label=\"{title}\" aria-pressed=\"false\" data-linnet-kind=\"{kind}\" data-linnet-id=\"{id}\" data-linnet-detail-ref=\"{ref_idx}\""
                    ),
                );
                // The sampled hit targets of one identity share its first tooltip;
                // a half-edge label always names its half-edge itself.
                if tabindex == 0 || is_label {
                    opening.push_str(&format!("<title>{title}</title>"));
                }
            } else {
                opening.insert_str(
                    opening.len() - 1,
                    &format!(
                        " role=\"button\" tabindex=\"{tabindex}\" aria-label=\"{title}\" aria-pressed=\"false\" data-linnet-kind=\"{kind}\" data-linnet-id=\"{id}\" data-linnet-detail=\"{detail_attr}\""
                    ),
                );
                opening.push_str(&format!("<title>{title}</title>"));
            }
            edits.push((range.start..open_end, opening));
        }
        if edits.is_empty() {
            return Ok(svg.to_owned());
        }
        let start = root.range().start + "<svg".len();
        edits.push((start..start, " data-linnet-interactive=\"true\"".to_owned()));
        if dedup_details && !detail_table.is_empty() {
            let end = root.range().end - "</svg>".len();
            // JSON holds these characters only inside strings. Escaped there, no
            // text can close the element or break the XML, in SVG and HTML alike,
            // and `JSON.parse` still reads the original text.
            let table_json = format!("[{}]", detail_table.join(","))
                .replace('&', "\\u0026")
                .replace('<', "\\u003c")
                .replace('>', "\\u003e");
            edits.push((
                end..end,
                format!(
                    "<script type=\"application/json\" data-linnet-details=\"true\">{table_json}</script>"
                ),
            ));
        }
        if embed_runtime {
            let end = root.range().end - "</svg>".len();
            edits.push((
                end..end,
                format!(
                    "<style>{}</style><script><![CDATA[{}]]></script>",
                    INTERACTIVE_STYLE, INTERACTIVE_SCRIPT
                ),
            ));
        }
        edits.sort_by_key(|(range, _)| range.start);
        let capacity = edits.iter().fold(svg.len(), |size, (range, replacement)| {
            size + replacement.len() - range.len()
        });
        let mut output = String::with_capacity(capacity);
        let mut cursor = 0;
        for (range, replacement) in edits {
            output.push_str(&svg[cursor..range.start]);
            output.push_str(&replacement);
            cursor = range.end;
        }
        output.push_str(&svg[cursor..]);
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use super::super::{output, Scene};
    use roxmltree::Document;
    use serde_json::{json, Value};

    #[test]
    fn repeated_targets_retain_exact_markup_and_identity_focus_order() {
        // These openings are the previous decorator's byte-for-byte output,
        // including whitespace left behind when href attributes are removed.
        let links = [
            (
                r##"<a href="#linnet-edge-2?{&quot;summary&quot;:&quot;&lt;&amp;&gt;&quot;}" transform="translate(1 2)">"##,
                r#"<a  transform="translate(1 2)" role="button" tabindex="0" aria-label="Edge 2 · &lt;&amp;&gt;" aria-pressed="false" data-linnet-kind="edge" data-linnet-id="2" data-linnet-detail="{&quot;summary&quot;:&quot;&lt;&amp;&gt;&quot;}"><title>Edge 2 · &lt;&amp;&gt;</title>"#,
            ),
            (
                r##"<a href="#linnet-edge-2?{&quot;summary&quot;:&quot;&lt;&amp;&gt;&quot;}">"##,
                r#"<a  role="button" tabindex="-1" aria-label="Edge 2 · &lt;&amp;&gt;" aria-pressed="false" data-linnet-kind="edge" data-linnet-id="2" data-linnet-detail="{&quot;summary&quot;:&quot;&lt;&amp;&gt;&quot;}"><title>Edge 2 · &lt;&amp;&gt;</title>"#,
            ),
            (
                r##"<a href="#linnet-edge-2?{&quot;summary&quot;:&quot;different&quot;}">"##,
                r#"<a  role="button" tabindex="-1" aria-label="Edge 2 · different" aria-pressed="false" data-linnet-kind="edge" data-linnet-id="2" data-linnet-detail="{&quot;summary&quot;:&quot;different&quot;}"><title>Edge 2 · different</title>"#,
            ),
            (
                r##"<a xlink:href="#linnet-halfedge-03?[]" class="target">"##,
                r#"<a  class="target" role="button" tabindex="0" aria-label="Half-edge 03" aria-pressed="false" data-linnet-kind="halfedge" data-linnet-id="03" data-linnet-detail="{}"><title>Half-edge 03</title>"#,
            ),
            (
                r##"<a href="#linnet-node-7?invalid-json">"##,
                r#"<a  role="button" tabindex="0" aria-label="Node 7" aria-pressed="false" data-linnet-kind="node" data-linnet-id="7" data-linnet-detail="{}"><title>Node 7</title>"#,
            ),
        ];
        let mut source = String::from(r#"<svg xmlns:xlink="http://www.w3.org/1999/xlink">"#);
        let mut expected = String::from(
            r#"<svg data-linnet-interactive="true" xmlns:xlink="http://www.w3.org/1999/xlink">"#,
        );
        for (original, decorated) in links {
            source.push_str(original);
            expected.push_str(decorated);
            source.push_str("<rect width=\"8\" height=\"8\"/></a>");
            expected.push_str("<rect width=\"8\" height=\"8\"/></a>");
        }
        source.push_str("</svg>");
        expected.push_str(&format!(
            "<style>{}</style><script><![CDATA[{}]]></script></svg>",
            include_str!("interactive.css"),
            include_str!("interactive.js"),
        ));
        assert_eq!(Scene::interactive_svg(&source).unwrap(), expected);
    }

    /// The compact transport gives sampled targets of one identity a single
    /// tooltip, but a half-edge label always has its own. The label also takes
    /// the focus, although it follows the hit regions of its half-edge.
    #[test]
    fn half_edge_labels_keep_their_tooltip_in_compact_transport() {
        let link = "#linnet-halfedge-4?{&quot;summary&quot;:&quot;g · source · μ, a&quot;}";
        let source = format!(
            r#"<svg><a href="{link}"><path/></a><a href="{link}"><path/></a><a href="{link}" data-linnet-half-edge-target="source"><rect/></a></svg>"#
        );
        let compact = Scene::interactive_svg_widget(&source).unwrap();
        let document = Document::parse(&compact).unwrap();
        let anchors: Vec<_> = document
            .descendants()
            .filter(|node| node.has_tag_name("a"))
            .map(|anchor| {
                let title = anchor.children().find(|child| child.has_tag_name("title"));
                (
                    anchor.attribute("tabindex").unwrap(),
                    anchor.attribute("data-linnet-half-edge-target"),
                    title.and_then(|title| title.text()),
                )
            })
            .collect();
        let title = Some("Half-edge 4 · g · source · μ, a");
        assert_eq!(
            anchors,
            [
                ("-1", None, None),
                ("-1", None, None),
                ("0", Some("source"), title),
            ]
        );
    }

    /// The compact detail table stays valid XML and valid JSON, and returns
    /// every detail exactly, whatever markup its text contains.
    #[test]
    fn compact_details_escape_markup_and_round_trip() {
        let details = [
            json!({
                "summary": "a & b &amp; <math><mi>x</mi></math>",
                "properties": [["Index", "</script><script>alert(1)</script>"]],
            }),
            json!({"summary": "]]> <!-- \\u003c \\ \" ' \n μ", "<key>&": "<![CDATA[x]]>"}),
        ];
        let anchors: String = (details.iter().enumerate())
            .map(|(id, detail)| {
                let link = output::xml_escape(&format!("#linnet-edge-{id}?{detail}"));
                format!(r#"<a href="{link}"><path/></a>"#)
            })
            .collect();
        let source = format!("<svg>{anchors}</svg>");
        let compact = Scene::interactive_svg_widget(&source).unwrap();

        let document = Document::parse(&compact).unwrap();
        let table = document
            .descendants()
            .find(|node| node.has_attribute("data-linnet-details"))
            .unwrap();
        assert_eq!(table.children().count(), 1, "the table is one text node");
        let text = table.text().unwrap();
        for markup in ["&", "<", ">"] {
            assert!(!text.contains(markup), "{markup} in {text}");
        }
        // HTML parsers read the raw text of the element, without entities.
        assert!(compact.contains(&format!(">{text}</script>")));
        assert_eq!(
            serde_json::from_str::<Vec<Value>>(text).unwrap(),
            details,
            "{text}"
        );
        let references: Vec<_> = document
            .descendants()
            .filter_map(|node| node.attribute("data-linnet-detail-ref"))
            .collect();
        assert_eq!(references, ["0", "1"]);
    }

    #[test]
    fn unrelated_links_and_xml_errors_are_unchanged() {
        let source = r##"<svg><a href="https://example.com"><path/></a><a href="#linnet-other-2"/><a href="#linnet-edge-x"/><a href="#linnet-node-"/></svg>"##;
        assert_eq!(Scene::interactive_svg(source).unwrap(), source);
        let invalid = "<svg><a></svg>";
        let error = Document::parse(invalid).unwrap_err();
        assert_eq!(
            Scene::interactive_svg(invalid).unwrap_err(),
            format!("invalid Typst SVG: {error}"),
        );
    }
}
