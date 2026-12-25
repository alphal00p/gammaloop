//! Theme-neutral HTML summaries for the notebook display of tabular graph results.
//!
//! Cards inherit the notebook's text color and derive secondary text and hairlines from it
//! through opacity and `currentColor`, so they read equally well in light and dark themes.

use std::fmt::Write;

use pyo3::types::{PyAny, PyAnyMethods};
use pyo3::{Bound, PyResult};

const STYLE: &str = concat!(
    ".linnet-summary{color:inherit;max-width:100%;overflow-x:auto;padding:.25rem 0;",
    "font-variant-numeric:tabular-nums}",
    ".linnet-summary .linnet-summary-head{display:flex;align-items:baseline;gap:.5rem;",
    "margin:0 0 .3rem}",
    ".linnet-summary .linnet-summary-title{font-weight:600}",
    ".linnet-summary .linnet-summary-badge{font-size:.85em;opacity:.65}",
    ".linnet-summary table{border-collapse:collapse;margin:0;border:0;background:transparent;",
    "color:inherit;font-size:.9em}",
    ".linnet-summary tr{border:0;background:transparent}",
    ".linnet-summary th,.linnet-summary td{padding:.2rem .6rem;border:0;background:transparent;",
    "text-align:right;vertical-align:top;",
    "border-bottom:1px solid color-mix(in srgb,currentColor 18%,transparent)}",
    ".linnet-summary th:first-child,.linnet-summary td:first-child{padding-left:0}",
    ".linnet-summary thead th{font-weight:500;opacity:.65}",
    ".linnet-summary tbody th{text-align:left;font-weight:600}",
    ".linnet-summary tbody tr:last-child th,.linnet-summary tbody tr:last-child td{",
    "border-bottom:0}",
    ".linnet-summary td.linnet-summary-text{text-align:left;overflow-wrap:anywhere;",
    "white-space:normal}",
    ".linnet-summary code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;",
    "font-size:.95em;background:none;color:inherit;padding:0}",
);

/// One summary table row: a row header followed by its cells, all plain text.
pub(super) struct Row {
    pub(super) header: String,
    pub(super) cells: Vec<Cell>,
}

/// A plain-text table cell, either numeric (right-aligned) or free-flowing monospace text.
pub(super) enum Cell {
    Number(String),
    Code(String),
}

/// A titled, script-free summary card holding one table.
///
/// `columns` names the row-header column first; an empty slice omits the header row.
pub(super) fn summary_card(
    title: &str,
    badge: Option<&str>,
    columns: &[&str],
    rows: &[Row],
) -> String {
    let mut html = format!(
        "<section class=\"linnet-summary\"><style>{STYLE}</style>\
         <div class=\"linnet-summary-head\"><span class=\"linnet-summary-title\">{}</span>",
        escape_html(title)
    );
    if let Some(badge) = badge {
        write!(
            html,
            "<span class=\"linnet-summary-badge\">{}</span>",
            escape_html(badge)
        )
        .expect("writing to String cannot fail");
    }
    html.push_str("</div><table>");
    if !columns.is_empty() {
        html.push_str("<thead><tr>");
        for column in columns {
            write!(html, "<th scope=\"col\">{}</th>", escape_html(column))
                .expect("writing to String cannot fail");
        }
        html.push_str("</tr></thead>");
    }
    html.push_str("<tbody>");
    for row in rows {
        write!(
            html,
            "<tr><th scope=\"row\">{}</th>",
            escape_html(&row.header)
        )
        .expect("writing to String cannot fail");
        for cell in &row.cells {
            match cell {
                Cell::Number(value) => write!(html, "<td>{}</td>", escape_html(value)),
                Cell::Code(value) => write!(
                    html,
                    "<td class=\"linnet-summary-text\"><code>{}</code></td>",
                    escape_html(value)
                ),
            }
            .expect("writing to String cannot fail");
        }
        html.push_str("</tr>");
    }
    html.push_str("</tbody></table></section>");
    html
}

/// Print `repr` through an IPython pretty printer.
pub(super) fn pretty(printer: &Bound<'_, PyAny>, repr: String) -> PyResult<()> {
    printer.call_method1("text", (repr,))?;
    Ok(())
}

/// Escape text for HTML element content and quoted attribute values.
pub(super) fn escape_html(value: &str) -> String {
    let mut escaped = String::with_capacity(value.len());
    for character in value.chars() {
        match character {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' => escaped.push_str("&quot;"),
            '\'' => escaped.push_str("&#39;"),
            _ => escaped.push(character),
        }
    }
    escaped
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn summary_cards_escape_text_and_stay_theme_neutral() {
        let html = summary_card(
            "<script>alert(1)</script>",
            Some("a & \"b\""),
            &["Kind", "Value"],
            &[Row {
                header: "x<y".to_owned(),
                cells: vec![Cell::Number("1/2".to_owned()), Cell::Code("'q'".to_owned())],
            }],
        );
        assert!(!html.contains("<script>"));
        assert!(html.contains("&lt;script&gt;alert(1)&lt;/script&gt;"));
        assert!(html.contains("a &amp; &quot;b&quot;"));
        assert!(html.contains("<th scope=\"row\">x&lt;y</th>"));
        assert!(html.contains("<code>&#39;q&#39;</code>"));
        assert!(html.contains("border-collapse:collapse"));
        assert!(html.contains("color:inherit"));
        assert!(
            !STYLE.contains('#'),
            "theme-neutral cards use no fixed colors"
        );
        assert!(html.starts_with("<section") && html.ends_with("</section>"));
    }

    #[test]
    fn summary_cards_omit_an_empty_header() {
        let html = summary_card("Loop counts", None, &[], &[]);
        assert!(!html.contains("<thead>"));
        assert!(!html.contains("linnet-summary-badge\">"));
    }
}
