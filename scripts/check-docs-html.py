"""Check deterministic accessibility invariants in every generated docs shell page."""

from __future__ import annotations

import ast
import re
import sys
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path

VOID_ELEMENTS = {
    "area",
    "base",
    "br",
    "col",
    "embed",
    "hr",
    "img",
    "input",
    "link",
    "meta",
    "param",
    "source",
    "track",
    "wbr",
}


class DocumentAudit(HTMLParser):
    """Collect semantic facts while retaining enough ancestry for labels and navigation."""

    def __init__(self, path: Path) -> None:
        super().__init__(convert_charrefs=True)
        self.path = path
        self.errors: list[str] = []
        self.stack: list[dict[str, object]] = []
        self.ids: Counter[str] = Counter()
        self.label_targets: set[str] = set()
        self.labelled_controls: list[tuple[str, dict[str, str], bool]] = []
        self.references: list[tuple[str, str]] = []
        self.doctype = False
        self.html_language = ""
        self.html_classes: set[str] = set()
        self.main_count = 0
        self.h1_count = 0
        self.heading_levels: list[int] = []
        self.viewport = False
        self.skip_link = False
        self.sidebar_count = 0
        self.sidebar_links = 0
        self.menu_toggles: list[dict[str, str]] = []
        self.sidebar_backdrops: list[dict[str, str]] = []
        self.primary_navigation_links = 0
        self.title = ""

    def handle_decl(self, declaration: str) -> None:
        self.doctype |= declaration.lower().strip() == "doctype html"

    def handle_starttag(
        self, tag: str, raw_attributes: list[tuple[str, str | None]]
    ) -> None:
        attributes = {name.lower(): value or "" for name, value in raw_attributes}
        tag = tag.lower()
        ancestors = tuple(self.stack)

        element_id = attributes.get("id")
        if element_id:
            self.ids[element_id] += 1
        if tag == "html":
            self.html_language = attributes.get("lang", "")
            self.html_classes = set(attributes.get("class", "").split())
        elif tag == "meta" and attributes.get("name", "").lower() == "viewport":
            self.viewport = bool(attributes.get("content", "").strip())
        elif tag == "main":
            self.main_count += 1
            if attributes.get("id") != "main-content":
                self.errors.append('the main landmark must use id="main-content"')
        elif tag in {"h1", "h2", "h3", "h4", "h5", "h6"}:
            level = int(tag[1])
            self.heading_levels.append(level)
            self.h1_count += level == 1
        elif tag == "label" and attributes.get("for"):
            self.label_targets.add(attributes["for"])
        elif tag in {"input", "select", "textarea"}:
            if tag != "input" or attributes.get("type", "").lower() != "hidden":
                inside_label = any(ancestor["tag"] == "label" for ancestor in ancestors)
                self.labelled_controls.append((tag, attributes, inside_label))
        elif tag == "img" and "alt" not in attributes:
            self.errors.append("an img element is missing its alt attribute")
        elif attributes.get("role") == "img" and not self._has_accessible_name(
            attributes
        ):
            self.errors.append('an element with role="img" has no accessible name')
        elif tag == "iframe" and not attributes.get("title", "").strip():
            self.errors.append("an iframe has no title")
        elif tag == "th":
            table = next(
                (
                    ancestor
                    for ancestor in reversed(ancestors)
                    if ancestor["tag"] == "table"
                ),
                None,
            )
            if table is not None:
                table["has_header"] = True

        if tag in {"nav", "aside"} and not self._has_accessible_name(attributes):
            article = "an" if tag == "aside" else "a"
            self.errors.append(
                f"{article} {tag} landmark has no aria-label or aria-labelledby"
            )

        href = attributes.get("href", "") if tag == "a" else ""
        if href.startswith("#") and len(href) > 1:
            self.references.append(("href", href[1:]))
        for attribute in ("aria-controls", "aria-labelledby"):
            for target in attributes.get(attribute, "").split():
                self.references.append((attribute, target))

        classes = set(attributes.get("class", "").split())
        in_sidebar = any(
            ancestor["attributes"].get("id") == "docs-sidebar" for ancestor in ancestors
        )
        in_primary_navigation = any(
            "portal-nav" in ancestor["attributes"].get("class", "").split()
            for ancestor in ancestors
        )
        if tag == "aside" and element_id == "docs-sidebar":
            self.sidebar_count += 1
            for forbidden in ("hidden", "inert"):
                if forbidden in attributes:
                    self.errors.append(
                        f"the documentation sidebar is {forbidden} without JavaScript"
                    )
            if attributes.get("aria-hidden", "").lower() == "true":
                self.errors.append(
                    "the documentation sidebar is aria-hidden without JavaScript"
                )
        elif tag == "a" and in_sidebar and href:
            self.sidebar_links += 1
        elif tag == "a" and in_primary_navigation and href:
            self.primary_navigation_links += 1
        if tag == "button" and "data-menu-toggle" in attributes:
            self.menu_toggles.append(attributes)
        elif tag == "button" and "data-sidebar-backdrop" in attributes:
            self.sidebar_backdrops.append(attributes)
        if tag == "a" and "skip-link" in classes and href == "#main-content":
            self.skip_link = True

        node: dict[str, object] = {
            "tag": tag,
            "attributes": attributes,
            "text": [],
            "has_header": False,
            "python_example": (
                tag == "code"
                and attributes.get("data-lang") == "python"
                and any(
                    "api-doc-examples"
                    in ancestor["attributes"].get("class", "").split()
                    for ancestor in ancestors
                )
            ),
        }
        if tag not in VOID_ELEMENTS:
            self.stack.append(node)

    def handle_startendtag(
        self, tag: str, raw_attributes: list[tuple[str, str | None]]
    ) -> None:
        self.handle_starttag(tag, raw_attributes)
        if tag.lower() not in VOID_ELEMENTS:
            self.handle_endtag(tag)

    def handle_data(self, data: str) -> None:
        for ancestor in self.stack:
            if ancestor["tag"] in {"button", "title"} or ancestor["python_example"]:
                ancestor["text"].append(data)

    def handle_endtag(self, tag: str) -> None:
        tag = tag.lower()
        matching = next(
            (
                index
                for index in range(len(self.stack) - 1, -1, -1)
                if self.stack[index]["tag"] == tag
            ),
            None,
        )
        if matching is None:
            return
        node = self.stack[matching]
        del self.stack[matching:]
        text = " ".join("".join(node["text"]).split())
        attributes = node["attributes"]
        if tag == "title":
            self.title = text
        elif tag == "code" and node["python_example"]:
            try:
                ast.parse("".join(node["text"]))
            except SyntaxError as error:
                self.errors.append(
                    "a rendered Python example is invalid at "
                    f"line {error.lineno}: {error.msg}"
                )
        elif tag == "button" and not text and not self._has_accessible_name(attributes):
            self.errors.append("a button has no text or accessible name")
        elif tag == "table" and not node["has_header"]:
            self.errors.append("a data table has no header cells")

    def finish(self, require_sidebar: bool) -> list[str]:
        if not self.doctype:
            self.errors.append("the HTML5 doctype is missing")
        if self.html_language != "en":
            self.errors.append('the root html element must declare lang="en"')
        if "js" in self.html_classes:
            self.errors.append(
                "the static html element must not enable JavaScript-only navigation"
            )
        if not self.title:
            self.errors.append("the document title is empty")
        if not self.viewport:
            self.errors.append("the viewport meta element is missing or empty")
        if self.main_count != 1:
            self.errors.append(f"expected one main landmark, found {self.main_count}")
        if self.h1_count != 1:
            self.errors.append(f"expected one h1, found {self.h1_count}")
        for previous, current in zip(self.heading_levels, self.heading_levels[1:]):
            if current > previous + 1:
                self.errors.append(
                    f"heading level jumps from h{previous} to h{current}"
                )
        if not self.skip_link:
            self.errors.append("the skip link to #main-content is missing")

        for element_id, count in self.ids.items():
            if count > 1:
                self.errors.append(f'id="{element_id}" occurs {count} times')
        for attribute, target in self.references:
            if target not in self.ids:
                self.errors.append(f'{attribute} references missing id="{target}"')
        for tag, attributes, inside_label in self.labelled_controls:
            labelled_by = attributes.get("aria-labelledby", "").split()
            labelled = (
                inside_label
                or bool(attributes.get("aria-label", "").strip())
                or bool(labelled_by)
                or attributes.get("id") in self.label_targets
            )
            if not labelled:
                self.errors.append(
                    f"a {tag} control has no associated accessible label"
                )

        if require_sidebar:
            if self.sidebar_count != 1:
                self.errors.append(
                    f"expected one documentation sidebar, found {self.sidebar_count}"
                )
            if not self.sidebar_links:
                self.errors.append(
                    "the documentation sidebar has no ordinary links for no-JS navigation"
                )
            if len(self.menu_toggles) != 1:
                self.errors.append(
                    f"expected one mobile navigation toggle, found {len(self.menu_toggles)}"
                )
            else:
                menu = self.menu_toggles[0]
                if menu.get("aria-controls") != "docs-sidebar":
                    self.errors.append(
                        "the mobile navigation toggle must control #docs-sidebar"
                    )
                if menu.get("aria-expanded", "").lower() != "false":
                    self.errors.append(
                        "the mobile navigation toggle must be collapsed in static HTML"
                    )
            if len(self.sidebar_backdrops) != 1:
                self.errors.append(
                    f"expected one mobile navigation backdrop, found {len(self.sidebar_backdrops)}"
                )
        elif self.primary_navigation_links < 3:
            self.errors.append(
                "the portal primary navigation has fewer than three ordinary links"
            )
        return self.errors

    @staticmethod
    def _has_accessible_name(attributes: dict[str, str]) -> bool:
        return (
            attributes.get("aria-hidden", "").lower() == "true"
            or bool(attributes.get("aria-label", "").strip())
            or bool(attributes.get("aria-labelledby", "").strip())
        )


def generated_shell_pages(root: Path) -> list[tuple[str, Path, bool]]:
    """Discover non-redirect pages owned by the shared portal/manual shell."""

    pages: list[tuple[str, Path, bool]] = []
    stylesheet = re.compile(r'<link\b[^>]*\bhref="[^"]*assets/site\.css"')
    for path in sorted(root.rglob("*.html")):
        document = path.read_text(encoding="utf-8")
        if not stylesheet.search(document):
            continue
        relative = path.relative_to(root)
        require_sidebar = bool(relative.parts) and relative.parts[0] in {
            "developers",
            "products",
        }
        pages.append((relative.as_posix(), path, require_sidebar))
    return pages


def css_media_body(stylesheet: str, max_width: str) -> str | None:
    """Return every matching media body so later cascade rules are checked too."""

    pattern = rf"@media\s*\(\s*max-width\s*:\s*{re.escape(max_width)}\s*\)\s*\{{"
    bodies: list[str] = []
    for marker in re.finditer(pattern, stylesheet):
        opening_brace = marker.end() - 1
        depth = 0
        for index in range(opening_brace, len(stylesheet)):
            if stylesheet[index] == "{":
                depth += 1
            elif stylesheet[index] == "}":
                depth -= 1
                if depth == 0:
                    bodies.append(stylesheet[opening_brace + 1 : index])
                    break
        else:
            return None
    return "\n".join(bodies) if bodies else None


def progressive_navigation_errors(root: Path) -> list[str]:
    """Check shared navigation owners, non-modal contents focus, and references."""

    asset_names = (
        "site.css",
        "site.js",
        "site-header.css",
        "navigation.js",
        "STIXTwoMath-Regular.woff2",
        "STIX-Two-OFL.txt",
    )
    assets = {name: root / "assets" / name for name in asset_names}
    missing = [path for path in assets.values() if not path.is_file()]
    if missing:
        return [
            f"missing documentation asset {path.relative_to(root)}" for path in missing
        ]
    css = assets["site.css"].read_text(encoding="utf-8")
    script = assets["site.js"].read_text(encoding="utf-8")
    header_css = assets["site-header.css"].read_text(encoding="utf-8")
    navigation = assets["navigation.js"].read_text(encoding="utf-8")
    errors: list[str] = []
    mobile_css = css_media_body(css, "52rem")
    if mobile_css is None:
        errors.append("site.css has no complete max-width: 52rem navigation rules")
        mobile_css = ""
    mobile_rules = {
        "the no-JS mobile sidebar is not in normal flow": (
            r"\.docs-sidebar\s*\{[^}]*position:\s*static"
        ),
        "the off-canvas sidebar is not scoped to the JavaScript marker": (
            r"\.js\s+\.docs-sidebar\s*\{[^}]*position:\s*fixed[^}]*"
            r"transform:\s*translateX\(-105%\)"
        ),
        "the no-JS local contents controls are not hidden": (
            r"html:not\(\.js\)\s+\.docs-local-bar\s*\{[^}]*display:\s*none"
        ),
        "the enhanced local contents controls are not visible": (
            r"\.docs-local-bar\s*\{[^}]*display:\s*flex"
        ),
        "the enhanced mobile sidebar has no visible open state": (
            r"\.js\s+body\.sidebar-open\s+\.docs-sidebar\s*\{[^}]*"
            r"transform:\s*translateX\(0\)"
        ),
        "the enhanced mobile navigation has no backdrop": (
            r"\.js\s+body\.sidebar-open\s+\.sidebar-backdrop\s*\{[^}]*"
            r"display:\s*block"
        ),
    }
    errors.extend(
        message
        for message, pattern in mobile_rules.items()
        if not re.search(pattern, mobile_css)
    )
    base_rules = {
        "desktop pages do not hide the mobile contents bar": (
            r"(?:^|\n)\s*\.docs-local-bar\s*\{[^}]*display:\s*none"
        ),
        "the no-JS mobile backdrop is not hidden": (
            r"(?:^|\n)\s*\.sidebar-backdrop\s*\{[^}]*display:\s*none"
        ),
        "long documentation headings do not wrap": (
            r"(?:^|\n)\s*\.docs-article\s+h1\s*,[^{}]*\{[^}]*"
            r"overflow-wrap:\s*(?:anywhere|break-word)"
        ),
        "long inline links and code are not contained": (
            r"(?:^|\n)\s*\.docs-article\s+a\s*,\s*"
            r"\.docs-article\s+:not\(pre\)\s*>\s*code\s*\{[^}]*"
            r"overflow-wrap:\s*anywhere"
        ),
        "display MathML has no contained horizontal scroll": (
            r"(?:^|\n)\s*\.docs-article\s+math\[display=[\"']block[\"']\]"
            r"\s*\{[^}]*max-width:\s*100%[^}]*overflow-x:\s*auto"
        ),
        "MathML does not use the bundled math font": (
            r"(?:^|\n)\s*\.docs-article\s+math\s*\{[^}]*"
            r"font-family:\s*[\"']STIX Two Math[\"']"
        ),
        "wide reference tables have no contained horizontal scroll": (
            r"(?:^|\n)\s*\.reference-table-wrap\s*\{[^}]*overflow-x:\s*auto"
        ),
        "copy controls are not positioned inside their code blocks": (
            r"(?:^|\n)\s*\.reference-copy-row\s*\{[^}]*position:\s*relative"
        ),
        "copy controls have no icon-button layout": (
            r"(?:^|\n)\s*\.js\s+button\[data-copy-target\]\s*\{[^}]*"
            r"position:\s*absolute[^}]*place-items:\s*center"
        ),
        "generated Python examples have no syntax token colors": (
            r"(?:^|\n)\s*\.syntax-keyword\s*,\s*\.syntax-operator\s*\{[^}]*color:"
        ),
        "live notebook Typst paper rule does not exclude native and themed SVGs": (
            r"(?:^|\n)\s*:is\(\.live-notebook,\s*:host\)\s*:is\("
            r"svg\[width\$=[\"']pt[\"']\]"
            r":not\(\[data-linnet-renderer=[\"']native[\"']\]\)"
            r":not\(\[data-linnet-interactive\]\)"
            r":not\(\.feynkit-diagram-svg\)"
            r":not\(\.linnet-subgraph\)"
            r":not\(\.spenso-network-svg\),\s*"
            r"img\[src\^=[\"']data:image/svg\+xml;[\"']\]:not\(\.fk-thumbnail\)\)"
            r"\s*\{[^}]*background:\s*white"
        ),
    }
    errors.extend(
        message
        for message, pattern in base_rules.items()
        if not re.search(pattern, css)
    )

    owner_rules = {
        "site.css does not import the shared header stylesheet": (
            css,
            r"@import\s+url\(\s*[\"'](?:\./)?site-header\.css[\"']\s*\)",
        ),
        "site.js does not initialize the shared navigation module": (
            script,
            (
                r"import\(new URL\([\"']navigation\.js[\"'].*?"
                r"module\.initializeNavigation\(\)"
            ),
        ),
    }
    for message, (owner, pattern) in owner_rules.items():
        if not re.search(pattern, owner, re.DOTALL):
            errors.append(message)
    if not re.search(r"export\s+function\s+initializeNavigation\(\)", navigation):
        errors.append("navigation.js does not export the shared navigation owner")

    header_mobile_css = css_media_body(header_css, "52rem")
    if header_mobile_css is None:
        errors.append("site-header.css has no complete mobile navigation rules")
        header_mobile_css = ""
    header_rules = {
        "the compact shared header does not use two bounded columns": (
            r"\.portal-header\s*\{[^}]*grid-template-columns:\s*minmax\(0,\s*1fr\)\s+auto"
        ),
        "the compact shared header does not reduce its horizontal inset": (
            r"\.portal-header\s*\{[^}]*padding-inline:\s*8px"
        ),
        "the global mobile menu button is not scoped to JavaScript": (
            r"\.js\s+\.portal-header-actions\s*>\s*\.portal-menu-button"
            r"\s*\{[^}]*display:\s*flex"
        ),
        "no-JS global navigation does not remain in normal flow": (
            r"html:not\(\.js\)\s+\.portal-nav\s*\{[^}]*position:\s*static"
        ),
    }
    errors.extend(
        message
        for message, pattern in header_rules.items()
        if not re.search(pattern, header_mobile_css)
    )
    if not re.search(
        r"\.portal-header-actions\s*>\s*\.portal-menu-button\s*\{[^}]*display:\s*none",
        header_css,
    ):
        errors.append("the no-JS global menu button is not hidden")

    contextual_css = css_media_body(css, "82rem")
    if contextual_css is None:
        errors.append(
            "site.css has no complete max-width: 82rem contextual navigation rules"
        )
    elif not re.search(r"\.docs-inline-toc\s*\{[^}]*display:\s*block", contextual_css):
        errors.append(
            "the inline page outline is not shown when the right rail is hidden"
        )

    if not re.search(r"\.classList\.add\([\"']js[\"']\)", script):
        errors.append("site.js does not add the progressive-enhancement marker")

    background_name = None
    background_selectors = {
        ".docs-main",
        ".docs-toc",
        ".skip-link",
    }
    selector_declaration = re.compile(
        r"\bconst\s+(?P<name>[A-Za-z_$][\w$]*)\s*=\s*"
        r"document\.querySelectorAll\(\s*(?P<quote>[\"'])"
        r"(?P<selectors>.*?)(?P=quote)\s*\)",
        re.DOTALL,
    )
    for declaration in selector_declaration.finditer(navigation):
        selectors = {
            selector.strip() for selector in declaration.group("selectors").split(",")
        }
        # Contents is non-modal: shared header/local-bar controls stay reachable.
        if background_selectors == selectors:
            background_name = declaration.group("name")
            break
    if background_name is None:
        errors.append(
            "navigation.js does not isolate content while retaining header controls"
        )
    elif not re.search(
        rf"\b{re.escape(background_name)}\.forEach\([^;]*"
        r"toggleAttribute\(\s*[\"']inert[\"']\s*,\s*open\s*\)",
        navigation,
    ):
        errors.append(
            "navigation.js does not make the content background inert while open"
        )

    navigation_rules = {
        "the mobile navigation backdrop remains in the tab order": (
            r"\bbackdrop[^;\n]*\.tabIndex\s*=\s*-1"
        ),
        "the inactive mobile contents remain keyboard reachable": (
            r"sidebar\??\.toggleAttribute\(\s*[\"']inert[\"']\s*,\s*narrow\.matches\s*&&\s*!open"
        ),
        "the inactive global navigation remains keyboard reachable": (
            r"globalNav\??\.toggleAttribute\(\s*[\"']inert[\"']\s*,\s*narrow\.matches\s*&&\s*!open"
        ),
        "opening contents does not focus the current navigation": (
            r"if\s*\(\s*open\s*&&\s*focus\s*\)\s*\{.*?"
            r"sidebar[^;]*querySelector\([^;]*aria-current.*?target\??\.focus\("
        ),
        "Escape does not close contents and restore its toggle focus": (
            r"event\.key\s*!==\s*[\"']Escape[\"'].*?return.*?sidebar-open.*?"
            r"setLocal\(false\)\s*;\s*localToggle\??\.focus\(\)"
        ),
        "Escape does not close global navigation and restore its toggle focus": (
            r"event\.key\s*!==\s*[\"']Escape[\"'].*?return.*?"
            r"setGlobal\(false\)\s*;\s*globalToggle\.focus\(\)"
        ),
        "clicking the mobile backdrop does not restore contents-toggle focus": (
            r"backdrop\??\.addEventListener\(\s*[\"']click[\"'].*?"
            r"setLocal\(false\)\s*;\s*localToggle\??\.focus\(\)"
        ),
        "keyboard focus leaving contents does not close the non-modal drawer": (
            r"addEventListener\([\"']focusin[\"'].*?sidebar-open.*?"
            r"!event\.target\.closest\([\"']\.docs-sidebar, \.docs-local-bar, "
            r"\[data-sidebar-backdrop\][\"']\)\)\s*setLocal\(false\)"
        ),
        "keyboard focus leaving the shared header does not close global navigation": (
            r"addEventListener\([\"']focusin[\"'].*?"
            r"!event\.target\.closest\([\"']\.portal-header[\"']\)\)\s*setGlobal\(false\)"
        ),
        "desktop transitions do not restore focused global navigation": (
            r"narrow\.addEventListener\([\"']change[\"'].*?"
            r"!narrow\.matches\s*&&\s*globalFocused.*?globalNav.*?\.focus\(\)"
        ),
        "desktop transitions do not restore focused contents navigation": (
            r"narrow\.addEventListener\([\"']change[\"'].*?"
            r"!narrow\.matches\s*&&\s*localFocused.*?sidebar.*?\.focus\(\)"
        ),
    }
    errors.extend(
        message
        for message, pattern in navigation_rules.items()
        if not re.search(pattern, navigation, re.DOTALL)
    )

    script_rules = {
        "Python code is not selected generally for highlighting": (
            r"querySelectorAll\(\s*[\"']code\[data-lang=[\\\"']python[\\\"']\]"
        ),
        "Python highlighting replaces linked signature markup": (
            r"createTreeWalker\(\s*code\s*,\s*NodeFilter\.SHOW_TEXT.*?"
            r"node\.replaceWith\(highlighted\)"
        ),
        "documentation code blocks do not receive shared copy controls": (
            r"querySelectorAll\(\s*[\"']\.docs-article pre,\s*\.citation-card pre[\"']"
            r".*?button\.dataset\.copyTarget\s*=\s*pre\.id"
        ),
        "copy controls have no accessible label": (
            r"button\.setAttribute\(\s*[\"']aria-label[\"']\s*,\s*label\s*\)"
        ),
        "copy controls provide no copied feedback": (
            r"button\.dataset\.copyState\s*=\s*[\"']copied[\"'].*?"
            r"button\.dataset\.copyFeedback\s*=\s*[\"']Copied[\"']"
        ),
    }
    errors.extend(
        message
        for message, pattern in script_rules.items()
        if not re.search(pattern, script, re.DOTALL)
    )

    compact_css = css_media_body(css, "34rem")
    if compact_css is None:
        errors.append("site.css has no complete max-width: 34rem compact layout rules")
        compact_css = ""
    compact_rules = {
        "the compact documentation header does not constrain project selection": (
            r"(?:^|\n)\s*\.product-select\s*\{[^}]*max-width:\s*[^;}]+"
        ),
        "compact reference indexes do not use one readable column": (
            r"(?:^|\n)\s*\.reference-jump-groups\s*\{[^}]*"
            r"grid-template-columns:\s*1fr"
        ),
    }
    errors.extend(
        message
        for message, pattern in compact_rules.items()
        if not re.search(pattern, compact_css, re.DOTALL)
    )
    if re.search(
        r"\.site-header\s+\.header-search-label\s*\{[^}]*"
        r"(?:display:\s*none|position:\s*absolute[^}]*overflow:\s*hidden)",
        compact_css,
    ):
        errors.append(
            "the compact documentation header hides every visible search label"
        )
    if re.search(
        r"\.api-parameter-table\s+thead\s*\{[^}]*display:\s*none",
        compact_css,
    ):
        errors.append("the compact parameter table removes its semantic headers")
    return errors


def main() -> int:
    if len(sys.argv) != 2:
        print(f"usage: {Path(sys.argv[0]).name} BUILT_DOCS_ROOT", file=sys.stderr)
        return 2
    root = Path(sys.argv[1])
    failures: list[str] = []
    try:
        pages = generated_shell_pages(root)
    except (OSError, UnicodeError) as error:
        print(
            f"could not discover generated documentation pages: {error}",
            file=sys.stderr,
        )
        return 1
    if not pages:
        print("no generated documentation shell pages found", file=sys.stderr)
        return 1
    try:
        failures.extend(
            f"navigation assets: {error}"
            for error in progressive_navigation_errors(root)
        )
    except (OSError, UnicodeError) as error:
        failures.append(f"navigation assets could not be read: {error}")
    for name, path, require_sidebar in pages:
        if not path.is_file():
            failures.append(f"{name}: missing {path.relative_to(root)}")
            continue
        audit = DocumentAudit(path)
        try:
            audit.feed(path.read_text(encoding="utf-8"))
            audit.close()
        except (OSError, UnicodeError) as error:
            failures.append(
                f"{name}: could not parse {path.relative_to(root)}: {error}"
            )
            continue
        failures.extend(
            f"{name} ({path.relative_to(root)}): {error}"
            for error in audit.finish(require_sidebar)
        )

    if failures:
        print("documentation HTML accessibility checks failed:", file=sys.stderr)
        for failure in failures:
            print(f"- {failure}", file=sys.stderr)
        return 1
    print(
        f"checked all {len(pages)} generated HTML shell pages "
        "with deterministic semantic/no-JS rules"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
