//! Page-unique IDs for inline SVG frames.
//!
//! Typst names glyph symbols and clip paths by content hash, so two
//! `html.frame` drawings on one page declare the same `id` values. HTML IDs are
//! document-global: a duplicate makes the page invalid, and a `<use>` resolves
//! to the first match, whose glyphs vanish once its figure is hidden. Each frame
//! therefore prefixes the IDs that belong to its own drawing, together with
//! every reference to them inside the frame.
//!
//! A frame-owned ID is one declared on or inside an SVG resource element, one
//! the frame references itself, or one declared more than once on the page.
//! Document anchors stay intact: the root `<svg>` ID and IDs referenced from
//! outside the frame keep their name when the frame holds their first
//! declaration in document order, so page links such as `#link(<diagram>)`
//! still reach their target. Later frame duplicates of an anchor are scoped,
//! because the first declaration already receives the link. Scoped IDs take a
//! prefix `svgN-` that no ID on the page starts with.
//!
//! IDs and references are compared after HTML character references are
//! decoded, and rewritten values are re-escaped for their attribute quoting.
//! Within `<style>` text and CSS-bearing attributes only `url(#id)` references
//! are rewritten; Typst frames carry no ID selectors. Script bodies, CSS
//! comments, CSS string literals, and references to IDs the frame does not
//! scope are left byte-for-byte unchanged.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::ops::{Bound, Range};

/// Attributes naming one ID.
const IDREF_ATTRIBUTES: [&str; 9] = [
    "for",
    "form",
    "list",
    "anchor",
    "popovertarget",
    "commandfor",
    "aria-activedescendant",
    "aria-details",
    "aria-errormessage",
];

/// Attributes holding whitespace-separated ID references.
const IDREF_LIST_ATTRIBUTES: [&str; 7] = [
    "aria-labelledby",
    "aria-describedby",
    "aria-controls",
    "aria-owns",
    "aria-flowto",
    "headers",
    "itemref",
];

/// Attributes whose CSS value may hold `url(#id)` references.
const CSS_ATTRIBUTES: [&str; 11] = [
    "style",
    "clip-path",
    "mask",
    "filter",
    "fill",
    "stroke",
    "marker",
    "marker-start",
    "marker-mid",
    "marker-end",
    "cursor",
];

/// SVG elements whose IDs, and those of their descendants, name drawing resources.
const RESOURCE_ELEMENTS: [&str; 9] = [
    "defs",
    "symbol",
    "clipPath",
    "mask",
    "pattern",
    "filter",
    "marker",
    "linearGradient",
    "radialGradient",
];

/// Named character references decoded in IDs and ID references, sorted by name.
///
/// The table holds every HTML5 name whose replacement lies in ASCII, Latin-1,
/// or the Windows-1252 repertoire, plus `minus`. Other names are kept verbatim;
/// none of them starts with a character of a generated `svgN-` prefix, so
/// prefix selection stays sound.
const NAMED_REFERENCES: [(&str, &str); 200] = [
    ("AElig", "\u{c6}"),
    ("AMP", "&"),
    ("Aacute", "\u{c1}"),
    ("Acirc", "\u{c2}"),
    ("Agrave", "\u{c0}"),
    ("Aring", "\u{c5}"),
    ("Atilde", "\u{c3}"),
    ("Auml", "\u{c4}"),
    ("COPY", "\u{a9}"),
    ("Ccedil", "\u{c7}"),
    ("Cedilla", "\u{b8}"),
    ("CenterDot", "\u{b7}"),
    ("CloseCurlyDoubleQuote", "\u{201d}"),
    ("CloseCurlyQuote", "\u{2019}"),
    ("Dagger", "\u{2021}"),
    ("DiacriticalAcute", "\u{b4}"),
    ("DiacriticalGrave", "`"),
    ("DiacriticalTilde", "\u{2dc}"),
    ("Dot", "\u{a8}"),
    ("DoubleDot", "\u{a8}"),
    ("ETH", "\u{d0}"),
    ("Eacute", "\u{c9}"),
    ("Ecirc", "\u{ca}"),
    ("Egrave", "\u{c8}"),
    ("Euml", "\u{cb}"),
    ("GT", ">"),
    ("Hat", "^"),
    ("Iacute", "\u{cd}"),
    ("Icirc", "\u{ce}"),
    ("Igrave", "\u{cc}"),
    ("Iuml", "\u{cf}"),
    ("LT", "<"),
    ("NewLine", "\n"),
    ("NonBreakingSpace", "\u{a0}"),
    ("Ntilde", "\u{d1}"),
    ("OElig", "\u{152}"),
    ("Oacute", "\u{d3}"),
    ("Ocirc", "\u{d4}"),
    ("Ograve", "\u{d2}"),
    ("OpenCurlyDoubleQuote", "\u{201c}"),
    ("OpenCurlyQuote", "\u{2018}"),
    ("Oslash", "\u{d8}"),
    ("Otilde", "\u{d5}"),
    ("Ouml", "\u{d6}"),
    ("PlusMinus", "\u{b1}"),
    ("QUOT", "\""),
    ("REG", "\u{ae}"),
    ("Scaron", "\u{160}"),
    ("THORN", "\u{de}"),
    ("TRADE", "\u{2122}"),
    ("Tab", "\t"),
    ("Uacute", "\u{da}"),
    ("Ucirc", "\u{db}"),
    ("Ugrave", "\u{d9}"),
    ("UnderBar", "_"),
    ("Uuml", "\u{dc}"),
    ("VerticalLine", "|"),
    ("Yacute", "\u{dd}"),
    ("Yuml", "\u{178}"),
    ("Zcaron", "\u{17d}"),
    ("aacute", "\u{e1}"),
    ("acirc", "\u{e2}"),
    ("acute", "\u{b4}"),
    ("aelig", "\u{e6}"),
    ("agrave", "\u{e0}"),
    ("amp", "&"),
    ("angst", "\u{c5}"),
    ("apos", "'"),
    ("aring", "\u{e5}"),
    ("ast", "*"),
    ("atilde", "\u{e3}"),
    ("auml", "\u{e4}"),
    ("bdquo", "\u{201e}"),
    ("brvbar", "\u{a6}"),
    ("bsol", "\\"),
    ("bull", "\u{2022}"),
    ("bullet", "\u{2022}"),
    ("ccedil", "\u{e7}"),
    ("cedil", "\u{b8}"),
    ("cent", "\u{a2}"),
    ("centerdot", "\u{b7}"),
    ("circ", "\u{2c6}"),
    ("circledR", "\u{ae}"),
    ("colon", ":"),
    ("comma", ","),
    ("commat", "@"),
    ("copy", "\u{a9}"),
    ("curren", "\u{a4}"),
    ("dagger", "\u{2020}"),
    ("ddagger", "\u{2021}"),
    ("deg", "\u{b0}"),
    ("die", "\u{a8}"),
    ("div", "\u{f7}"),
    ("divide", "\u{f7}"),
    ("dollar", "$"),
    ("eacute", "\u{e9}"),
    ("ecirc", "\u{ea}"),
    ("egrave", "\u{e8}"),
    ("equals", "="),
    ("eth", "\u{f0}"),
    ("euml", "\u{eb}"),
    ("euro", "\u{20ac}"),
    ("excl", "!"),
    ("fjlig", "fj"),
    ("fnof", "\u{192}"),
    ("frac12", "\u{bd}"),
    ("frac14", "\u{bc}"),
    ("frac34", "\u{be}"),
    ("grave", "`"),
    ("gt", ">"),
    ("half", "\u{bd}"),
    ("hellip", "\u{2026}"),
    ("iacute", "\u{ed}"),
    ("icirc", "\u{ee}"),
    ("iexcl", "\u{a1}"),
    ("igrave", "\u{ec}"),
    ("iquest", "\u{bf}"),
    ("iuml", "\u{ef}"),
    ("laquo", "\u{ab}"),
    ("lbrace", "{"),
    ("lbrack", "["),
    ("lcub", "{"),
    ("ldquo", "\u{201c}"),
    ("ldquor", "\u{201e}"),
    ("lowbar", "_"),
    ("lpar", "("),
    ("lsaquo", "\u{2039}"),
    ("lsqb", "["),
    ("lsquo", "\u{2018}"),
    ("lsquor", "\u{201a}"),
    ("lt", "<"),
    ("macr", "\u{af}"),
    ("mdash", "\u{2014}"),
    ("micro", "\u{b5}"),
    ("midast", "*"),
    ("middot", "\u{b7}"),
    ("minus", "\u{2212}"),
    ("mldr", "\u{2026}"),
    ("nbsp", "\u{a0}"),
    ("ndash", "\u{2013}"),
    ("not", "\u{ac}"),
    ("ntilde", "\u{f1}"),
    ("num", "#"),
    ("oacute", "\u{f3}"),
    ("ocirc", "\u{f4}"),
    ("oelig", "\u{153}"),
    ("ograve", "\u{f2}"),
    ("ordf", "\u{aa}"),
    ("ordm", "\u{ba}"),
    ("oslash", "\u{f8}"),
    ("otilde", "\u{f5}"),
    ("ouml", "\u{f6}"),
    ("para", "\u{b6}"),
    ("percnt", "%"),
    ("period", "."),
    ("permil", "\u{2030}"),
    ("plus", "+"),
    ("plusmn", "\u{b1}"),
    ("pm", "\u{b1}"),
    ("pound", "\u{a3}"),
    ("quest", "?"),
    ("quot", "\""),
    ("raquo", "\u{bb}"),
    ("rbrace", "}"),
    ("rbrack", "]"),
    ("rcub", "}"),
    ("rdquo", "\u{201d}"),
    ("rdquor", "\u{201d}"),
    ("reg", "\u{ae}"),
    ("rpar", ")"),
    ("rsaquo", "\u{203a}"),
    ("rsqb", "]"),
    ("rsquo", "\u{2019}"),
    ("rsquor", "\u{2019}"),
    ("sbquo", "\u{201a}"),
    ("scaron", "\u{161}"),
    ("sect", "\u{a7}"),
    ("semi", ";"),
    ("shy", "\u{ad}"),
    ("sol", "/"),
    ("strns", "\u{af}"),
    ("sup1", "\u{b9}"),
    ("sup2", "\u{b2}"),
    ("sup3", "\u{b3}"),
    ("szlig", "\u{df}"),
    ("thorn", "\u{fe}"),
    ("tilde", "\u{2dc}"),
    ("times", "\u{d7}"),
    ("trade", "\u{2122}"),
    ("uacute", "\u{fa}"),
    ("ucirc", "\u{fb}"),
    ("ugrave", "\u{f9}"),
    ("uml", "\u{a8}"),
    ("uuml", "\u{fc}"),
    ("verbar", "|"),
    ("vert", "|"),
    ("yacute", "\u{fd}"),
    ("yen", "\u{a5}"),
    ("yuml", "\u{ff}"),
    ("zcaron", "\u{17e}"),
];

/// Names an HTML parser also decodes without a terminating semicolon.
const LEGACY_REFERENCES: [&str; 106] = [
    "AElig", "AMP", "Aacute", "Acirc", "Agrave", "Aring", "Atilde", "Auml", "COPY", "Ccedil",
    "ETH", "Eacute", "Ecirc", "Egrave", "Euml", "GT", "Iacute", "Icirc", "Igrave", "Iuml", "LT",
    "Ntilde", "Oacute", "Ocirc", "Ograve", "Oslash", "Otilde", "Ouml", "QUOT", "REG", "THORN",
    "Uacute", "Ucirc", "Ugrave", "Uuml", "Yacute", "aacute", "acirc", "acute", "aelig", "agrave",
    "amp", "aring", "atilde", "auml", "brvbar", "ccedil", "cedil", "cent", "copy", "curren", "deg",
    "divide", "eacute", "ecirc", "egrave", "eth", "euml", "frac12", "frac14", "frac34", "gt",
    "iacute", "icirc", "iexcl", "igrave", "iquest", "iuml", "laquo", "lt", "macr", "micro",
    "middot", "nbsp", "not", "ntilde", "oacute", "ocirc", "ograve", "ordf", "ordm", "oslash",
    "otilde", "ouml", "para", "plusmn", "pound", "quot", "raquo", "reg", "sect", "shy", "sup1",
    "sup2", "sup3", "szlig", "thorn", "times", "uacute", "ucirc", "ugrave", "uml", "uuml",
    "yacute", "yen", "yuml",
];

/// Characters that numeric references to C1 code points denote, per the HTML
/// numeric character reference end state (Windows-1252).
const C1_REPLACEMENTS: [(u32, char); 27] = [
    (0x80, '\u{20ac}'),
    (0x82, '\u{201a}'),
    (0x83, '\u{0192}'),
    (0x84, '\u{201e}'),
    (0x85, '\u{2026}'),
    (0x86, '\u{2020}'),
    (0x87, '\u{2021}'),
    (0x88, '\u{02c6}'),
    (0x89, '\u{2030}'),
    (0x8a, '\u{0160}'),
    (0x8b, '\u{2039}'),
    (0x8c, '\u{0152}'),
    (0x8e, '\u{017d}'),
    (0x91, '\u{2018}'),
    (0x92, '\u{2019}'),
    (0x93, '\u{201c}'),
    (0x94, '\u{201d}'),
    (0x95, '\u{2022}'),
    (0x96, '\u{2013}'),
    (0x97, '\u{2014}'),
    (0x98, '\u{02dc}'),
    (0x99, '\u{2122}'),
    (0x9a, '\u{0161}'),
    (0x9b, '\u{203a}'),
    (0x9c, '\u{0153}'),
    (0x9e, '\u{017e}'),
    (0x9f, '\u{0178}'),
];

/// A markup token relevant to ID declarations and references.
enum Token<'a> {
    Start(StartTag<'a>),
    End {
        name: &'a str,
        span: Range<usize>,
    },
    /// The raw text of a `<style>` element.
    Stylesheet(Range<usize>),
}

struct StartTag<'a> {
    name: &'a str,
    attributes: Vec<Attribute<'a>>,
    self_closing: bool,
    span: Range<usize>,
}

struct Attribute<'a> {
    name: &'a str,
    /// The raw value, excluding its quotes.
    value: Range<usize>,
    quote: Option<u8>,
}

/// How an attribute refers to IDs.
#[derive(Clone, Copy)]
enum Reference {
    /// A URL whose fragment names an ID, such as `href="#id"`.
    Fragment,
    /// A single ID.
    Single,
    /// Whitespace-separated IDs.
    List,
    /// CSS with `url(#id)` references.
    Css,
}

/// IDs a piece of markup declares and references.
#[derive(Default)]
struct IdUsage {
    /// Distinct declarations in document order.
    declared: Vec<Declaration>,
    references: BTreeSet<String>,
}

struct Declaration {
    id: String,
    /// The byte offset of its first declaring tag.
    offset: usize,
    /// Declared on the root `<svg>` element.
    root: bool,
    /// Declared on or inside an SVG resource element.
    resource: bool,
}

/// A `url()` reference in CSS.
struct CssUrl {
    /// The URL token, including its quotes.
    span: Range<usize>,
    quote: Option<char>,
    /// The URL with CSS escapes resolved.
    target: String,
}

/// Locate the top-level `<svg>…</svg>` elements in `page`.
///
/// Markup inside comments, scripts, stylesheets, and attribute values is not
/// an element and is skipped. Nested `<svg>` elements belong to their frame.
pub(crate) fn inline_svg_frames(page: &str) -> Vec<Range<usize>> {
    let mut frames = Vec::new();
    let mut depth = 0_usize;
    let mut start = 0;
    scan_markup(page, |token| match token {
        Token::Start(tag) if !tag.self_closing && tag.name.eq_ignore_ascii_case("svg") => {
            if depth == 0 {
                start = tag.span.start;
            }
            depth += 1;
        }
        Token::End { name, span } if depth > 0 && name.eq_ignore_ascii_case("svg") => {
            depth -= 1;
            if depth == 0 {
                frames.push(start..span.end);
            }
        }
        _ => {}
    });
    frames
}

/// Give the IDs each frame owns a prefix that is unique on the page.
///
/// `frames` pairs each frame's byte range in `page`, in document order, with
/// the markup that replaces it; the rest of `page` is the surrounding markup.
/// A frame anchor keeps its ID unless an earlier declaration, outside or in an
/// earlier frame, already holds it. Every scoped ID starts with a prefix
/// `svgN-` that no ID declared on the page or assigned to an earlier frame
/// starts with. Frames that own no IDs are returned unchanged.
pub(crate) fn scope_inline_svg_ids(page: &str, frames: Vec<(Range<usize>, String)>) -> Vec<String> {
    let mut surroundings = String::with_capacity(page.len());
    let mut cuts = Vec::with_capacity(frames.len());
    let mut cursor = 0;
    for (range, _) in &frames {
        surroundings.push_str(&page[cursor..range.start]);
        cuts.push(surroundings.len());
        cursor = range.end;
    }
    surroundings.push_str(&page[cursor..]);
    let frames = frames
        .into_iter()
        .map(|(_, frame)| frame)
        .collect::<Vec<_>>();
    let outside = id_usage(&surroundings);
    let usages = frames
        .iter()
        .map(|frame| id_usage(frame))
        .collect::<Vec<_>>();
    let mut external = outside
        .references
        .iter()
        .map(String::as_str)
        .collect::<BTreeSet<_>>();
    let mut declarations = BTreeMap::<&str, usize>::new();
    for declaration in &outside.declared {
        *declarations.entry(&declaration.id).or_default() += 1;
    }
    for usage in &usages {
        let local = usage
            .declared
            .iter()
            .map(|declaration| declaration.id.as_str())
            .collect::<BTreeSet<_>>();
        external.extend(
            usage
                .references
                .iter()
                .map(String::as_str)
                .filter(|id| !local.contains(id)),
        );
        for declaration in &usage.declared {
            *declarations.entry(&declaration.id).or_default() += 1;
        }
    }
    let mut taken = declarations
        .keys()
        .map(|id| (*id).to_owned())
        .collect::<BTreeSet<_>>();
    // Anchors are claimed in document order: outside declarations before a
    // frame, then the frame's own anchors.
    let mut preceding = outside.declared.iter().peekable();
    let mut anchored = BTreeSet::new();
    let mut owned = Vec::with_capacity(usages.len());
    for (usage, &cut) in usages.iter().zip(&cuts) {
        while let Some(declaration) = preceding.next_if(|declaration| declaration.offset < cut) {
            anchored.insert(declaration.id.as_str());
        }
        owned.push(
            usage
                .declared
                .iter()
                .filter(|declaration| {
                    let id = declaration.id.as_str();
                    if declaration.root || external.contains(id) {
                        !anchored.insert(id)
                    } else {
                        declaration.resource
                            || usage.references.contains(id)
                            || declarations[id] > 1
                    }
                })
                .map(|declaration| declaration.id.clone())
                .collect::<Vec<_>>(),
        );
    }
    let mut serial = 0_usize;
    frames
        .into_iter()
        .zip(owned)
        .map(|(frame, ids)| {
            if ids.is_empty() {
                return frame;
            }
            // Skip any prefix that a declared ID already starts with, so no
            // scoped ID can meet one, whatever follows the prefix. Decoding
            // never alters the `&`-free prefix of a raw ID, so checking decoded
            // IDs covers their raw spelling too.
            let prefix = loop {
                serial += 1;
                let prefix = format!("svg{serial}-");
                let used = taken
                    .range::<str, _>((Bound::Included(prefix.as_str()), Bound::Unbounded))
                    .next()
                    .is_some_and(|id| id.starts_with(&prefix));
                if !used {
                    break prefix;
                }
            };
            let scoped = ids
                .into_iter()
                .map(|id| {
                    let scoped = format!("{prefix}{id}");
                    (id, scoped)
                })
                .collect::<BTreeMap<_, _>>();
            taken.extend(scoped.values().cloned());
            rewrite_ids(&frame, &scoped)
        })
        .collect()
}

/// The IDs `markup` declares and references, with character references decoded.
fn id_usage(markup: &str) -> IdUsage {
    let mut usage = IdUsage::default();
    let mut index = BTreeMap::<String, usize>::new();
    let mut open: Vec<&str> = Vec::new();
    let mut first = true;
    scan_markup(markup, |token| match token {
        Token::Start(tag) => {
            let root = first && tag.name.eq_ignore_ascii_case("svg");
            first = false;
            let resource = is_resource(tag.name) || open.iter().any(|name| is_resource(name));
            for attribute in &tag.attributes {
                let value = decode_character_references(&markup[attribute.value.clone()]);
                if attribute.name.eq_ignore_ascii_case("id") {
                    if value.is_empty() {
                        continue;
                    }
                    if let Some(&position) = index.get(value.as_ref()) {
                        usage.declared[position].resource |= resource;
                    } else {
                        index.insert(value.to_string(), usage.declared.len());
                        usage.declared.push(Declaration {
                            id: value.into_owned(),
                            offset: tag.span.start,
                            root,
                            resource,
                        });
                    }
                } else if let Some(kind) = reference_kind(attribute.name) {
                    usage.references.extend(referenced_ids(kind, &value));
                }
            }
            if !tag.self_closing {
                open.push(tag.name);
            }
        }
        Token::End { name, .. } => {
            if let Some(position) = open
                .iter()
                .rposition(|open| open.eq_ignore_ascii_case(name))
            {
                open.truncate(position);
            }
        }
        Token::Stylesheet(span) => {
            usage
                .references
                .extend(referenced_ids(Reference::Css, &markup[span]));
        }
    });
    usage
}

fn is_resource(element: &str) -> bool {
    RESOURCE_ELEMENTS
        .iter()
        .any(|resource| element.eq_ignore_ascii_case(resource))
}

fn reference_kind(attribute: &str) -> Option<Reference> {
    let matches = |names: &[&str]| {
        names
            .iter()
            .any(|name| attribute.eq_ignore_ascii_case(name))
    };
    if attribute.eq_ignore_ascii_case("href") || ends_with_ignore_case(attribute, ":href") {
        Some(Reference::Fragment)
    } else if matches(&IDREF_ATTRIBUTES) {
        Some(Reference::Single)
    } else if matches(&IDREF_LIST_ATTRIBUTES) {
        Some(Reference::List)
    } else if matches(&CSS_ATTRIBUTES) {
        Some(Reference::Css)
    } else {
        None
    }
}

/// The IDs a decoded attribute value or stylesheet refers to.
fn referenced_ids(kind: Reference, value: &str) -> Vec<String> {
    match kind {
        Reference::Fragment => value
            .strip_prefix('#')
            .filter(|id| !id.is_empty())
            .map(str::to_owned)
            .into_iter()
            .collect(),
        Reference::Single => (!value.is_empty())
            .then(|| value.to_owned())
            .into_iter()
            .collect(),
        Reference::List => value.split_ascii_whitespace().map(str::to_owned).collect(),
        Reference::Css => css_urls(value)
            .into_iter()
            .filter_map(|url| url.target.strip_prefix('#').map(str::to_owned))
            .filter(|id| !id.is_empty())
            .collect(),
    }
}

/// Rename the IDs in `scoped` and every reference to them in `markup`.
fn rewrite_ids(markup: &str, scoped: &BTreeMap<String, String>) -> String {
    let mut edits = Vec::new();
    scan_markup(markup, |token| match token {
        Token::Start(tag) => {
            for attribute in tag.attributes {
                let value = decode_character_references(&markup[attribute.value.clone()]);
                let rewritten = if attribute.name.eq_ignore_ascii_case("id") {
                    scoped.get(value.as_ref()).cloned()
                } else {
                    reference_kind(attribute.name)
                        .and_then(|kind| rewrite_references(kind, &value, scoped))
                };
                if let Some(rewritten) = rewritten {
                    edits.push((
                        attribute.value,
                        escape_attribute(&rewritten, attribute.quote),
                    ));
                }
            }
        }
        Token::End { .. } => {}
        Token::Stylesheet(span) => {
            edits.extend(
                css_url_edits(&markup[span.clone()], scoped)
                    .into_iter()
                    .map(|(range, url)| (span.start + range.start..span.start + range.end, url)),
            );
        }
    });
    apply_edits(markup, edits)
}

/// The decoded attribute value with references to scoped IDs renamed, if any.
fn rewrite_references(
    kind: Reference,
    value: &str,
    scoped: &BTreeMap<String, String>,
) -> Option<String> {
    match kind {
        Reference::Fragment => value
            .strip_prefix('#')
            .and_then(|id| scoped.get(id))
            .map(|id| format!("#{id}")),
        Reference::Single => scoped.get(value).cloned(),
        Reference::List => {
            let mut changed = false;
            let mut rewritten = String::with_capacity(value.len());
            let mut rest = value;
            while !rest.is_empty() {
                let gap = rest
                    .find(|character: char| !character.is_ascii_whitespace())
                    .unwrap_or(rest.len());
                rewritten.push_str(&rest[..gap]);
                rest = &rest[gap..];
                let length = rest
                    .find(|character: char| character.is_ascii_whitespace())
                    .unwrap_or(rest.len());
                let token = &rest[..length];
                if let Some(id) = scoped.get(token) {
                    changed = true;
                    rewritten.push_str(id);
                } else {
                    rewritten.push_str(token);
                }
                rest = &rest[length..];
            }
            changed.then_some(rewritten)
        }
        Reference::Css => {
            let edits = css_url_edits(value, scoped);
            (!edits.is_empty()).then(|| apply_edits(value, edits))
        }
    }
}

/// Replacements of `url()` tokens in `css` whose fragment names a scoped ID.
fn css_url_edits(css: &str, scoped: &BTreeMap<String, String>) -> Vec<(Range<usize>, String)> {
    css_urls(css)
        .into_iter()
        .filter_map(|url| {
            let id = scoped.get(url.target.strip_prefix('#')?)?;
            let mut token = String::with_capacity(id.len() + 3);
            token.extend(url.quote);
            token.push('#');
            escape_css(id, &mut token);
            token.extend(url.quote);
            Some((url.span, token))
        })
        .collect()
}

/// Apply sorted, non-overlapping replacements to `text`.
fn apply_edits(text: &str, edits: Vec<(Range<usize>, String)>) -> String {
    let mut output = String::with_capacity(text.len() + edits.len() * 8);
    let mut cursor = 0;
    for (range, replacement) in edits {
        output.push_str(&text[cursor..range.start]);
        output.push_str(&replacement);
        cursor = range.end;
    }
    output.push_str(&text[cursor..]);
    output
}

fn ends_with_ignore_case(text: &str, suffix: &str) -> bool {
    text.len() >= suffix.len()
        && text.as_bytes()[text.len() - suffix.len()..].eq_ignore_ascii_case(suffix.as_bytes())
}

/// Decode HTML character references in an attribute value: numeric ones and
/// the names in [`NAMED_REFERENCES`].
fn decode_character_references(text: &str) -> Cow<'_, str> {
    if !text.contains('&') {
        return Cow::Borrowed(text);
    }
    let mut decoded = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(ampersand) = rest.find('&') {
        decoded.push_str(&rest[..ampersand]);
        let tail = &rest[ampersand + 1..];
        if let Some((character, length)) = numeric_reference(tail) {
            decoded.push(character);
            rest = &tail[length..];
        } else if let Some((replacement, length)) = named_reference(tail) {
            decoded.push_str(replacement);
            rest = &tail[length..];
        } else {
            decoded.push('&');
            rest = tail;
        }
    }
    decoded.push_str(rest);
    Cow::Owned(decoded)
}

/// The character a numeric reference following `&` denotes, and its length.
///
/// As in the HTML numeric character reference end state, C1 code points map
/// to their Windows-1252 characters, and NUL, surrogates, and values beyond
/// Unicode become U+FFFD.
fn numeric_reference(tail: &str) -> Option<(char, usize)> {
    let numeric = tail.strip_prefix('#')?;
    let (radix, prefix) = if numeric.starts_with(['x', 'X']) {
        (16, 2)
    } else {
        (10, 1)
    };
    let digits = &tail[prefix..];
    let length = digits
        .find(|character: char| !character.is_digit(radix))
        .unwrap_or(digits.len());
    if length == 0 {
        return None;
    }
    let code = u32::from_str_radix(&digits[..length], radix).unwrap_or(u32::MAX);
    let character = C1_REPLACEMENTS
        .iter()
        .find(|&&(c1, _)| c1 == code)
        .map(|&(_, character)| character)
        .or_else(|| char::from_u32(code).filter(|&character| character != '\0'))
        .unwrap_or(char::REPLACEMENT_CHARACTER);
    let terminator = usize::from(digits[length..].starts_with(';'));
    Some((character, prefix + length + terminator))
}

/// The text a named reference following `&` denotes, and its length.
///
/// In attribute values a legacy name without its semicolon is decoded only
/// when it is not followed by an alphanumeric character or `=`.
fn named_reference(tail: &str) -> Option<(&'static str, usize)> {
    let length = tail
        .find(|character: char| !character.is_ascii_alphanumeric())
        .unwrap_or(tail.len());
    let name = &tail[..length];
    let replacement = NAMED_REFERENCES
        .binary_search_by(|&(entry, _)| entry.cmp(name))
        .ok()
        .map(|position| NAMED_REFERENCES[position].1)?;
    let after = &tail[length..];
    if after.starts_with(';') {
        Some((replacement, length + 1))
    } else {
        (!after.starts_with('=') && LEGACY_REFERENCES.binary_search(&name).is_ok())
            .then_some((replacement, length))
    }
}

/// Escape `value` for an attribute quoted with `quote`, or unquoted.
fn escape_attribute(value: &str, quote: Option<u8>) -> String {
    let mut escaped = String::with_capacity(value.len());
    for character in value.chars() {
        match character {
            '&' => escaped.push_str("&amp;"),
            '<' => escaped.push_str("&lt;"),
            '>' => escaped.push_str("&gt;"),
            '"' if quote != Some(b'\'') => escaped.push_str("&quot;"),
            '\'' if quote != Some(b'"') => escaped.push_str("&#39;"),
            '\t' | '\n' | '\x0c' | '\r' | ' ' | '=' | '`' if quote.is_none() => {
                write!(escaped, "&#{};", u32::from(character)).expect("write to String");
            }
            character => escaped.push(character),
        }
    }
    escaped
}

/// Append `id` to `output` with characters outside CSS name characters escaped.
fn escape_css(id: &str, output: &mut String) {
    for character in id.chars() {
        if character.is_ascii_alphanumeric()
            || matches!(character, '-' | '_')
            || !character.is_ascii()
        {
            output.push(character);
        } else {
            write!(output, "\\{:x} ", u32::from(character)).expect("write to String");
        }
    }
}

/// The `url()` references in `css`, outside comments and string literals.
///
/// As in CSS tokenization, the function name is an identifier compared
/// case-insensitively after its escapes are resolved, so `URL(` and `u\72l(`
/// match while `myurl(` and `#url(` do not. A quoted URL may be followed by
/// whitespace and comments before `)`; an unquoted URL token admits only
/// whitespace, and a comment directly after `url(` makes the token a bad URL.
/// CSS escapes in the URL are resolved. Malformed URLs are ignored.
fn css_urls(css: &str) -> Vec<CssUrl> {
    let bytes = css.as_bytes();
    let mut urls = Vec::new();
    let mut cursor = 0;
    while cursor < bytes.len() {
        match bytes[cursor] {
            b'/' if bytes.get(cursor + 1) == Some(&b'*') => cursor = css_comment_end(css, cursor),
            quote @ (b'"' | b'\'') => cursor = css_string(css, cursor, char::from(quote)).end,
            // Hash tokens and at-keywords are not function names.
            b'#' | b'@' => cursor = css_name(css, cursor + 1).1,
            _ if starts_css_name(css, cursor) => {
                let (name, end) = css_name(css, cursor);
                cursor = end;
                if bytes.get(end) == Some(&b'(') && name.eq_ignore_ascii_case("url") {
                    let (url, end) = css_url(css, end + 1);
                    urls.extend(url);
                    cursor = end;
                }
            }
            _ => cursor += 1,
        }
    }
    urls
}

/// The `url()` argument starting after the parenthesis at `from - 1`, if well
/// formed, and the offset at which tokenization resumes.
fn css_url(css: &str, from: usize) -> (Option<CssUrl>, usize) {
    let bytes = css.as_bytes();
    let start = skip_css_whitespace(css, from);
    match bytes.get(start) {
        Some(&quote @ (b'"' | b'\'')) => {
            let quote = char::from(quote);
            let string = css_string(css, start, quote);
            let closed =
                bytes.get(skip_css_whitespace_and_comments(css, string.end)) == Some(&b')');
            let url = CssUrl {
                span: start..string.end,
                quote: Some(quote),
                target: string.value,
            };
            ((string.terminated && closed).then_some(url), string.end)
        }
        _ => {
            let (target, end) = css_unquoted_url(css, start);
            let closed = bytes.get(skip_css_whitespace(css, end)) == Some(&b')');
            let url = CssUrl {
                span: start..end,
                quote: None,
                target,
            };
            if closed {
                (Some(url), end)
            } else {
                (None, css_bad_url_end(css, end))
            }
        }
    }
}

/// The offset after the remnants of a bad URL token from `from`: up to and
/// including the next unescaped `)`, or the end of input.
fn css_bad_url_end(css: &str, from: usize) -> usize {
    let mut cursor = from;
    while let Some(character) = css[cursor..].chars().next() {
        match character {
            ')' => return cursor + 1,
            '\\' if starts_css_name(css, cursor) => cursor = css_escape(css, cursor + 1).1,
            character => cursor += character.len_utf8(),
        }
    }
    cursor
}

/// Whether an identifier, possibly starting with an escape, begins at `at`.
fn starts_css_name(css: &str, at: usize) -> bool {
    let bytes = css.as_bytes();
    match bytes.get(at) {
        Some(&b'\\') => bytes
            .get(at + 1)
            .is_some_and(|&next| !matches!(next, b'\n' | b'\r' | b'\x0c')),
        Some(&byte) => is_css_name_byte(byte),
        None => false,
    }
}

/// The run of name characters and escapes at `from`, with escapes resolved,
/// and the offset after it.
fn css_name(css: &str, from: usize) -> (String, usize) {
    let mut name = String::new();
    let mut cursor = from;
    while starts_css_name(css, cursor) {
        if css.as_bytes()[cursor] == b'\\' {
            let (escaped, next) = css_escape(css, cursor + 1);
            name.extend(escaped);
            cursor = next;
        } else {
            let character = css[cursor..].chars().next().expect("name character");
            name.push(character);
            cursor += character.len_utf8();
        }
    }
    (name, cursor)
}

fn is_css_name_byte(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_') || !byte.is_ascii()
}

/// The offset after the comment starting at `start`, or the end of input.
fn css_comment_end(css: &str, start: usize) -> usize {
    css[start + 2..]
        .find("*/")
        .map_or(css.len(), |end| start + 2 + end + 2)
}

fn skip_css_whitespace(css: &str, from: usize) -> usize {
    css[from..]
        .find(|character: char| !matches!(character, ' ' | '\t' | '\n' | '\r' | '\x0c'))
        .map_or(css.len(), |offset| from + offset)
}

fn skip_css_whitespace_and_comments(css: &str, from: usize) -> usize {
    let mut cursor = skip_css_whitespace(css, from);
    while css[cursor..].starts_with("/*") {
        cursor = skip_css_whitespace(css, css_comment_end(css, cursor));
    }
    cursor
}

/// A CSS string literal.
struct CssString {
    /// The string with CSS escapes resolved.
    value: String,
    /// The offset after its closing quote, or of the newline or end of input
    /// that ends it early.
    end: usize,
    terminated: bool,
}

/// The CSS string literal starting at the quote at `start`.
fn css_string(css: &str, start: usize, quote: char) -> CssString {
    let mut value = String::new();
    let mut cursor = start + 1;
    while let Some(character) = css[cursor..].chars().next() {
        match character {
            '\n' | '\r' | '\x0c' => break,
            '\\' => {
                let (escaped, next) = css_escape(css, cursor + 1);
                value.extend(escaped);
                cursor = next;
            }
            character if character == quote => {
                return CssString {
                    value,
                    end: cursor + 1,
                    terminated: true,
                };
            }
            character => {
                value.push(character);
                cursor += character.len_utf8();
            }
        }
    }
    CssString {
        value,
        end: cursor,
        terminated: false,
    }
}

/// The value of the unquoted URL starting at `start`, and the offset after it.
fn css_unquoted_url(css: &str, start: usize) -> (String, usize) {
    let mut value = String::new();
    let mut cursor = start;
    while let Some(character) = css[cursor..].chars().next() {
        match character {
            ')' | ' ' | '\t' | '\n' | '\r' | '\x0c' | '"' | '\'' | '(' => break,
            '\\' => {
                let (escaped, next) = css_escape(css, cursor + 1);
                value.extend(escaped);
                cursor = next;
            }
            character => {
                value.push(character);
                cursor += character.len_utf8();
            }
        }
    }
    (value, cursor)
}

/// The character a CSS escape after the backslash at `from - 1` denotes, and
/// the offset after it. An escaped newline is a line continuation.
fn css_escape(css: &str, from: usize) -> (Option<char>, usize) {
    let rest = &css[from..];
    let digits = rest
        .bytes()
        .take(6)
        .take_while(u8::is_ascii_hexdigit)
        .count();
    if digits > 0 {
        let character = u32::from_str_radix(&rest[..digits], 16)
            .ok()
            .and_then(char::from_u32)
            .filter(|&character| character != '\0')
            .unwrap_or(char::REPLACEMENT_CHARACTER);
        let after = &rest[digits..];
        let whitespace = if after.starts_with("\r\n") {
            2
        } else {
            usize::from(after.starts_with([' ', '\t', '\n', '\r', '\x0c']))
        };
        return (Some(character), from + digits + whitespace);
    }
    match rest.chars().next() {
        None => (None, from),
        Some('\r') if rest.starts_with("\r\n") => (None, from + 2),
        Some(character @ ('\n' | '\r' | '\x0c')) => (None, from + character.len_utf8()),
        Some(character) => (Some(character), from + character.len_utf8()),
    }
}

/// Visit start tags, end tags, and stylesheet text in document order.
///
/// Comments, CDATA sections, declarations, and processing instructions are
/// skipped, as is the raw text of `<script>` elements. Raw text ends only at a
/// matching end tag. The scanner tolerates HTML and XML serializations.
fn scan_markup<'a>(markup: &'a str, mut visit: impl FnMut(Token<'a>)) {
    let bytes = markup.as_bytes();
    let length = bytes.len();
    let skip_past = |from: usize, terminator: &str| {
        markup[from..]
            .find(terminator)
            .map_or(length, |end| from + end + terminator.len())
    };
    let mut cursor = 0;
    while let Some(offset) = markup[cursor..].find('<') {
        let start = cursor + offset;
        let rest = &markup[start..];
        if rest.starts_with("<!--") {
            cursor = skip_past(start, "-->");
            continue;
        }
        if rest.starts_with("<![CDATA[") {
            cursor = skip_past(start, "]]>");
            continue;
        }
        if let Some(end_tag) = rest.strip_prefix("</") {
            let end = skip_past(start, ">");
            let name = &end_tag[..tag_name_length(end_tag)];
            if !name.is_empty() {
                visit(Token::End {
                    name,
                    span: start..end,
                });
            }
            cursor = end;
            continue;
        }
        if rest.starts_with("<!") || rest.starts_with("<?") {
            cursor = skip_past(start, ">");
            continue;
        }
        let name_end = start + 1 + tag_name_length(&rest[1..]);
        if name_end == start + 1 {
            cursor = start + 1;
            continue;
        }
        let name = &markup[start + 1..name_end];
        let mut attributes = Vec::new();
        let mut position = name_end;
        let mut self_closing = false;
        while position < length {
            match bytes[position] {
                b'>' => {
                    position += 1;
                    break;
                }
                b'/' => {
                    self_closing = true;
                    position += 1;
                    continue;
                }
                byte if byte.is_ascii_whitespace() => {
                    position += 1;
                    continue;
                }
                _ => {}
            }
            self_closing = false;
            let name_start = position;
            while position < length
                && !bytes[position].is_ascii_whitespace()
                && !matches!(bytes[position], b'=' | b'>' | b'/')
            {
                position += 1;
            }
            let attribute = &markup[name_start..position];
            while position < length && bytes[position].is_ascii_whitespace() {
                position += 1;
            }
            if position >= length || bytes[position] != b'=' {
                continue;
            }
            position += 1;
            while position < length && bytes[position].is_ascii_whitespace() {
                position += 1;
            }
            let (value, quote) = match bytes.get(position) {
                Some(&quote @ (b'"' | b'\'')) => {
                    let value_start = position + 1;
                    let value_end = markup[value_start..]
                        .find(char::from(quote))
                        .map_or(length, |end| value_start + end);
                    position = (value_end + 1).min(length);
                    (value_start..value_end, Some(quote))
                }
                _ => {
                    let value_start = position;
                    while position < length
                        && !bytes[position].is_ascii_whitespace()
                        && bytes[position] != b'>'
                    {
                        position += 1;
                    }
                    (value_start..position, None)
                }
            };
            attributes.push(Attribute {
                name: attribute,
                value,
                quote,
            });
        }
        cursor = position;
        visit(Token::Start(StartTag {
            name,
            attributes,
            self_closing,
            span: start..position,
        }));
        let raw_text = ["script", "style"]
            .into_iter()
            .find(|raw| name.eq_ignore_ascii_case(raw));
        if let Some(raw) = raw_text.filter(|_| !self_closing) {
            let end = raw_text_end(markup, cursor, raw);
            if raw == "style" {
                visit(Token::Stylesheet(cursor..end));
            }
            cursor = end;
        }
    }
}

/// The length of the tag name at the start of `text`.
fn tag_name_length(text: &str) -> usize {
    text.find(|character: char| {
        !(character.is_ascii_alphanumeric() || matches!(character, ':' | '-' | '_' | '.'))
    })
    .unwrap_or(text.len())
}

/// The offset of the end tag closing the raw text element `tag` from `from`.
///
/// Like an HTML parser, only `</tag` followed by whitespace, `/`, `>`, or the
/// end of input closes the element, so `</scripture>` inside a script does not.
fn raw_text_end(markup: &str, from: usize, tag: &str) -> usize {
    let bytes = markup.as_bytes();
    let mut cursor = from;
    while let Some(offset) = markup[cursor..].find("</") {
        let start = cursor + offset;
        let name_end = start + 2 + tag.len();
        if bytes
            .get(start + 2..name_end)
            .is_some_and(|name| name.eq_ignore_ascii_case(tag.as_bytes()))
            && bytes.get(name_end).is_none_or(|&byte| {
                matches!(byte, b'\t' | b'\n' | b'\x0c' | b'\r' | b' ' | b'/' | b'>')
            })
        {
            return start;
        }
        cursor = start + 2;
    }
    markup.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    const FRAME: &str = concat!(
        r##"<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" aria-labelledby="t1 caption">"##,
        r##"<title id="t1">Graph</title><defs>"##,
        r##"<symbol id="gABC" overflow="visible"><path d="M 0 0"/></symbol>"##,
        r##"<clipPath id='c01'><rect width="2" height="2"/></clipPath></defs>"##,
        r##"<g clip-path="url(#c01)" style="mask: url(&quot;#c01&quot;); fill: #000000">"##,
        r##"<use xlink:href="#gABC" x="0" fill="#000000"/><use href='#gABC' x="4"/>"##,
        r##"<a href="#section"><path d="M 1 1" filter="url('#c01')"/></a>"##,
        r##"<g data-linnet-kind="edge" data-linnet-detail="{&quot;a&quot;:&quot;url(#gABC)&quot;}"/>"##,
        r##"</g><style>.x { clip-path: url(#c01); }</style>"##,
        r##"<script><![CDATA[document.querySelector('#gABC'); el.id = "gABC"; x = "url(#c01)";]]></script>"##,
        r##"<script>var s = '<use href="#gABC"/>';</script>"##,
        r##"</svg>"##,
    );

    /// Every declared ID, decoded, including repeats.
    fn ids(markup: &str) -> Vec<String> {
        let mut ids = Vec::new();
        scan_markup(markup, |token| {
            if let Token::Start(tag) = token {
                ids.extend(
                    tag.attributes
                        .iter()
                        .filter(|attribute| attribute.name == "id")
                        .map(|attribute| {
                            decode_character_references(&markup[attribute.value.clone()])
                                .into_owned()
                        }),
                );
            }
        });
        ids
    }

    fn declared_ids(markup: &str) -> Vec<String> {
        id_usage(markup)
            .declared
            .into_iter()
            .map(|declaration| declaration.id)
            .collect()
    }

    fn assert_unique(markup: &str) {
        let mut all = ids(markup);
        let count = all.len();
        all.sort();
        all.dedup();
        assert_eq!(all.len(), count, "duplicate IDs in {markup}");
    }

    /// Scope `frames` placed after all of `surroundings`.
    fn scope_after(surroundings: &str, frames: Vec<String>) -> Vec<String> {
        let mut page = surroundings.to_owned();
        let frames = frames
            .into_iter()
            .map(|frame| {
                let start = page.len();
                page.push_str(&frame);
                (start..page.len(), frame)
            })
            .collect();
        scope_inline_svg_ids(&page, frames)
    }

    /// Scope the inline frames of `page` in place, as the site builder does.
    fn scope_page(page: &str) -> String {
        let ranges = inline_svg_frames(page);
        let frames = ranges
            .iter()
            .map(|range| (range.clone(), page[range.clone()].to_owned()))
            .collect();
        let mut scoped = page.to_owned();
        for (range, frame) in ranges
            .into_iter()
            .zip(scope_inline_svg_ids(page, frames))
            .rev()
        {
            scoped.replace_range(range, &frame);
        }
        scoped
    }

    #[test]
    fn identical_frames_receive_unique_ids_and_consistent_references() {
        let surroundings = "<h2 id=\"section\">Section</h2><p>text</p>";
        let scoped = scope_after(surroundings, vec![FRAME.to_owned(), FRAME.to_owned()]);
        let all = scoped
            .iter()
            .flat_map(|frame| ids(frame))
            .collect::<Vec<_>>();
        let unique = all.iter().collect::<BTreeSet<_>>();
        assert_eq!(all.len(), 6);
        assert_eq!(unique.len(), all.len(), "{all:?}");
        for (frame, prefix) in scoped.iter().zip(["svg1-", "svg2-"]) {
            for expected in [
                format!(r#"aria-labelledby="{prefix}t1 caption""#),
                format!(r#"<title id="{prefix}t1">"#),
                format!(r#"<symbol id="{prefix}gABC""#),
                format!("<clipPath id='{prefix}c01'>"),
                format!(r#"clip-path="url(#{prefix}c01)""#),
                format!("mask: url(&quot;#{prefix}c01&quot;); fill: #000000"),
                format!(r##"<use xlink:href="#{prefix}gABC" x="0" fill="#000000"/>"##),
                format!("<use href='#{prefix}gABC' x=\"4\"/>"),
                format!(r#"filter="url('#{prefix}c01')""#),
                format!(".x {{ clip-path: url(#{prefix}c01); }}"),
            ] {
                assert!(frame.contains(&expected), "missing {expected} in {frame}");
            }
            // Undeclared targets, data payloads, and script bodies are untouched.
            assert!(frame.contains(r##"<a href="#section">"##));
            assert!(
                frame.contains(r#"data-linnet-detail="{&quot;a&quot;:&quot;url(#gABC)&quot;}""#)
            );
            assert!(frame.contains(
                r#"<script><![CDATA[document.querySelector('#gABC'); el.id = "gABC"; x = "url(#c01)";]]></script>"#
            ));
            assert!(frame.contains(r##"<script>var s = '<use href="#gABC"/>';</script>"##));
        }
    }

    #[test]
    fn undeclared_links_and_frames_without_ids_are_unchanged() {
        let drawing = r##"<svg data-linnet-interactive="true"><a role="button" data-linnet-id="2"><path d="M 0 0"/></a><a href="#linnet-node-2?{}"/><a href="#topic"/><use href="other.svg#g1"/><script>const id = "g1";</script></svg>"##;
        let glyphs = r##"<svg><symbol id="g1"/><use href="#g1"/><a href="#linnet-edge-3?{}"/><a xlink:href="#topic"/></svg>"##;
        let surroundings = "<h2 id=\"topic\">Topic</h2>";
        let scoped = scope_after(surroundings, vec![drawing.to_owned(), glyphs.to_owned()]);
        assert_eq!(scoped[0], drawing);
        assert_eq!(
            scoped[1],
            r##"<svg><symbol id="svg1-g1"/><use href="#svg1-g1"/><a href="#linnet-edge-3?{}"/><a xlink:href="#topic"/></svg>"##
        );
    }

    #[test]
    fn scoped_ids_avoid_existing_prefixed_ids() {
        // The page and a later frame already use the IDs the first prefixes would produce.
        let first = r##"<svg><symbol id="g1"/><use href="#g1"/></svg>"##;
        let second = r##"<svg><symbol id="svg2-g1"/><symbol id="g1"/><use href="#svg2-g1"/><use href="#g1"/></svg>"##;
        let surroundings = "<p id=\"svg1-g1\">anchor</p>";
        let scoped = scope_after(surroundings, vec![first.to_owned(), second.to_owned()]);
        assert_eq!(
            scoped[0],
            r##"<svg><symbol id="svg3-g1"/><use href="#svg3-g1"/></svg>"##
        );
        assert_eq!(
            scoped[1],
            r##"<svg><symbol id="svg4-svg2-g1"/><symbol id="svg4-g1"/><use href="#svg4-svg2-g1"/><use href="#svg4-g1"/></svg>"##
        );
        assert_unique(&format!("{surroundings}{}{}", scoped[0], scoped[1]));
    }

    #[test]
    fn document_links_into_frames_keep_their_targets() {
        // `#link(<diagram>)[Go] #html.frame[Hi] <diagram>`, plus a labelled
        // inner element, beside frames sharing a Typst glyph symbol.
        let surroundings = r##"<p><a href="#diagram">Go</a> <a href="#inner">In</a></p>"##;
        let diagram = r##"<svg id="diagram"><defs><symbol id="g1"/></defs><use href="#g1"/><g id="inner"><use href="#inner-glyph"/></g><symbol id="inner-glyph"/></svg>"##;
        let glyphs = r##"<svg><defs><symbol id="g1"/></defs><use href="#g1"/></svg>"##;
        let copy = r##"<svg id="diagram"><g id="inner"/><a href="#inner"/></svg>"##;
        let scoped = scope_after(
            surroundings,
            vec![diagram.to_owned(), glyphs.to_owned(), copy.to_owned()],
        );
        assert_eq!(
            scoped[0],
            r##"<svg id="diagram"><defs><symbol id="svg1-g1"/></defs><use href="#svg1-g1"/><g id="inner"><use href="#svg1-inner-glyph"/></g><symbol id="svg1-inner-glyph"/></svg>"##
        );
        assert_eq!(
            scoped[1],
            r##"<svg><defs><symbol id="svg2-g1"/></defs><use href="#svg2-g1"/></svg>"##
        );
        // A later copy of an anchor is scoped: the first declaration receives the link.
        assert_eq!(
            scoped[2],
            r##"<svg id="svg3-diagram"><g id="svg3-inner"/><a href="#svg3-inner"/></svg>"##
        );
        assert_unique(&format!("{surroundings}{}", scoped.concat()));
        // A lone frame keeps its root ID and unreferenced document anchors.
        let lone = r##"<svg id="figure"><g id="part"/><clipPath id="c1"/><path clip-path="url(#c1)"/></svg>"##;
        assert_eq!(
            scope_after("", vec![lone.to_owned()]),
            [
                r##"<svg id="figure"><g id="part"/><clipPath id="svg1-c1"/><path clip-path="url(#svg1-c1)"/></svg>"##
            ]
        );
    }

    #[test]
    fn character_references_are_decoded_before_comparison() {
        let surroundings = r#"<div id="svg1-&#103;"></div>"#;
        let frame = concat!(
            r##"<svg><symbol id="g"/><use href="#&#103;"/><use xlink:href="#&#x67;"/>"##,
            r##"<title id="t&#49;">T</title><text id="caption">C</text>"##,
            "<g aria-labelledby=\"t1&#32;caption&#x09;t1\"/><g aria-describedby='&amp;'/></svg>",
        );
        let scoped = scope_after(surroundings, vec![frame.to_owned()]);
        assert_eq!(
            scoped[0],
            concat!(
                r##"<svg><symbol id="svg2-g"/><use href="#svg2-g"/><use xlink:href="#svg2-g"/>"##,
                r##"<title id="svg2-t1">T</title><text id="svg2-caption">C</text>"##,
                "<g aria-labelledby=\"svg2-t1 svg2-caption\tsvg2-t1\"/><g aria-describedby='&amp;'/></svg>",
            )
        );
        assert_unique(&format!("{surroundings}{}", scoped[0]));
        assert_eq!(
            decode_character_references("&#x67;&#103&lt;&unknown;&#0;&#x110000;&"),
            "gg<&unknown;\u{fffd}\u{fffd}&"
        );
        assert_eq!(escape_attribute("a b\"'&", None), "a&#32;b&quot;&#39;&amp;");
    }

    #[test]
    fn css_urls_follow_css_syntax() {
        let frame = concat!(
            r#"<svg><clipPath id="c"/><style>/* url(#c) */ .a{clip-path:URL(#c)} "#,
            r#".b{clip-path:url(#\63 )} .c::after{content:"url(#c)"} .d{mask:url( '#c' )} "#,
            r#".e{x:myurl(#c)}</style><g style="clip-path:URL(#c);content:'url(#c)'"/></svg>"#,
        );
        let scoped = scope_after("", vec![frame.to_owned()]);
        assert_eq!(
            scoped[0],
            concat!(
                r#"<svg><clipPath id="svg1-c"/><style>/* url(#c) */ .a{clip-path:URL(#svg1-c)} "#,
                r#".b{clip-path:url(#svg1-c)} .c::after{content:"url(#c)"} .d{mask:url( '#svg1-c' )} "#,
                r#".e{x:myurl(#c)}</style><g style="clip-path:URL(#svg1-c);content:'url(#c)'"/></svg>"#,
            )
        );
        let mut token = String::new();
        escape_css("a:b c", &mut token);
        assert_eq!(token, r"a\3a b\20 c");
    }

    #[test]
    fn raw_text_ends_only_at_a_matching_end_tag() {
        let script = r#"<script><![CDATA[const x="</scripture><g id='c'/>";]]></script>"#;
        let frame = format!(r#"<svg>{script}<clipPath id="c"/><path clip-path="url(#c)"/></svg>"#);
        assert_eq!(declared_ids(&frame), ["c"]);
        let scoped = scope_after("", vec![frame]);
        assert_eq!(
            scoped[0],
            format!(
                r#"<svg>{script}<clipPath id="svg1-c"/><path clip-path="url(#svg1-c)"/></svg>"#
            )
        );
        assert_eq!(
            declared_ids("<style>p{}</styles><i id='a'></style\t><i id='b'>"),
            ["b"]
        );
    }

    #[test]
    fn frames_are_located_outside_scripts_comments_and_attributes() {
        let page = concat!(
            r#"<script>const icon='<svg id="a"></svg>';</script><!-- <svg></svg> -->"#,
            r#"<p title="<svg>"><svg><svg></svg><script>"</svg>"</script></svg></p><svg/>"#,
            r#"<SVG viewBox="0 0 1 1"></SVG>"#,
        );
        let frames = inline_svg_frames(page)
            .into_iter()
            .map(|range| &page[range])
            .collect::<Vec<_>>();
        assert_eq!(
            frames,
            [
                r#"<svg><svg></svg><script>"</svg>"</script></svg>"#,
                r#"<SVG viewBox="0 0 1 1"></SVG>"#,
            ]
        );
    }

    #[test]
    fn scanner_skips_comments_cdata_and_quoted_markup() {
        let markup = r#"<!-- <b id="x"> --><![CDATA[<b id="y">]]><p title='a id="z" > b' id=w data-id="v"><br/><STYLE>p{}</STYLE><Script type="module"> <i id="u"> </SCRIPT><i id='t'>"#;
        assert_eq!(declared_ids(markup), ["w", "t"]);
    }

    #[test]
    fn html5_character_references_decode_as_in_browsers() {
        // `&UnderBar;` is `_`, so the page already declares `svg1-g_1`.
        let symbol = r##"<svg><symbol id="g_1"/><use href="#g_1"/></svg>"##;
        let underbar = r#"<div id="svg1-g&UnderBar;1"></div>"#;
        assert_eq!(
            scope_page(&format!("{underbar}{symbol}")),
            format!(r##"{underbar}<svg><symbol id="svg2-g_1"/><use href="#svg2-g_1"/></svg>"##)
        );
        let reference = r##"<svg><symbol id="g_1"/><use href="#g&UnderBar;1"/></svg>"##;
        assert_eq!(
            scope_page(reference),
            r##"<svg><symbol id="svg1-g_1"/><use href="#svg1-g_1"/></svg>"##
        );
        // A numeric reference to a C1 code point denotes its Windows-1252 character.
        let euro = r##"<div id="svg1-&#128;"></div><svg><symbol id="€"/><use href="#€"/></svg>"##;
        assert_eq!(
            scope_page(euro),
            r##"<div id="svg1-&#128;"></div><svg><symbol id="svg2-€"/><use href="#svg2-€"/></svg>"##
        );
        // Names outside the table are kept verbatim but still reserve the prefix.
        let alpha = r##"<i id="svg1-&alpha;"></i><svg><symbol id="α"/><use href="#α"/></svg>"##;
        assert_eq!(
            scope_page(alpha),
            r##"<i id="svg1-&alpha;"></i><svg><symbol id="svg2-α"/><use href="#svg2-α"/></svg>"##
        );
        assert_eq!(
            decode_character_references(
                "&#128;&#x9F;&#x81;&#xD800;&#x110000;&#99999999999;&#0;&#x41"
            ),
            "€Ÿ\u{81}\u{fffd}\u{fffd}\u{fffd}\u{fffd}A"
        );
        assert_eq!(
            decode_character_references(concat!(
                "&Tab;&NewLine;&excl;&quot;&QUOT;&num;&dollar;&percnt;&amp;&AMP;&apos;&lpar;",
                "&rpar;&ast;&plus;&comma;&period;&sol;&colon;&semi;&lt;&LT;&equals;&gt;&GT;",
                "&quest;&commat;&lsqb;&bsol;&rsqb;&Hat;&lowbar;&UnderBar;&grave;&lcub;",
                "&verbar;&vert;&VerticalLine;&rcub;",
            )),
            "\t\n!\"\"#$%&&'()*+,./:;<<=>>?@[\\]^__`{|||}"
        );
        assert_eq!(
            decode_character_references(concat!(
                "&euro;&nbsp;&NonBreakingSpace;&ndash;&mdash;&minus;&copy;&COPY;&reg;&REG;",
                "&trade;&times;&divide;&plusmn;&deg;&tilde;&fjlig;",
            )),
            "€\u{a0}\u{a0}–—−©©®®™×÷±°\u{2dc}fj"
        );
        // Legacy names decode without a semicolon unless an alphanumeric or `=` follows.
        assert_eq!(
            decode_character_references("&amp-&copy=&ampx&notit;&not"),
            "&-&copy=&ampx&notit;¬"
        );
        assert!(
            NAMED_REFERENCES
                .windows(2)
                .all(|pair| pair[0].0 < pair[1].0)
        );
        assert!(LEGACY_REFERENCES.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(LEGACY_REFERENCES.iter().all(|legacy| {
            NAMED_REFERENCES
                .binary_search_by(|&(name, _)| name.cmp(legacy))
                .is_ok()
        }));
    }

    #[test]
    fn css_url_functions_match_escaped_names_and_trailing_comments() {
        let frame = concat!(
            r##"<svg><clipPath id="c"/><style>.a{clip-path:url("#c" /*note*/)} "##,
            r##".b{clip-path:u\72l(#c)} .c{mask:\75 RL( '#c' /**/ )} "##,
            r##".d{clip-path:url(/*pre*/ "#c" /*post*/)} .e{x:my\75rl(#c)} .f{x:\61 url(#c)} "##,
            r##".g{x:#url(#c)} .h{mask:url(x"y) url(#c)}</style></svg>"##,
        );
        assert_eq!(
            scope_after("", vec![frame.to_owned()])[0],
            concat!(
                r##"<svg><clipPath id="svg1-c"/><style>.a{clip-path:url("#svg1-c" /*note*/)} "##,
                r##".b{clip-path:u\72l(#svg1-c)} .c{mask:\75 RL( '#svg1-c' /**/ )} "##,
                // A comment directly after `url(` starts a bad URL token, as do
                // quotes in an unquoted URL; the token ends at the next `)`.
                r##".d{clip-path:url(/*pre*/ "#c" /*post*/)} .e{x:my\75rl(#c)} .f{x:\61 url(#c)} "##,
                r##".g{x:#url(#c)} .h{mask:url(x"y) url(#svg1-c)}</style></svg>"##,
            )
        );
    }

    #[test]
    fn frame_anchors_are_claimed_in_document_order() {
        // The frame precedes the later duplicate, so it receives the link.
        let first = r##"<a href="#x">Go</a><svg id="x"></svg><span id="x">wrong</span>"##;
        assert_eq!(scope_page(first), first);
        let after = r##"<a href="#x">Go</a><span id="x">first</span><svg id="x"></svg>"##;
        assert_eq!(
            scope_page(after),
            r##"<a href="#x">Go</a><span id="x">first</span><svg id="svg1-x"></svg>"##
        );
        let between = r##"<a href="#x">Go</a><svg id="x"></svg><b id="x"></b><svg id="x"></svg>"##;
        assert_eq!(
            scope_page(between),
            r##"<a href="#x">Go</a><svg id="x"></svg><b id="x"></b><svg id="svg1-x"></svg>"##
        );
    }
}
