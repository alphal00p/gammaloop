"""Check cuts selected in a styled SVG with Playwright; --chromium selects the browser.

Drives the documentation playground, so rebuild its wasm (docs/assets/README.md) after
changing the renderer or the SVG runtime.
"""

import argparse
import mimetypes
from pathlib import Path
from urllib.parse import urlparse

from playwright.sync_api import sync_playwright

ORIGIN = "http://playground.test"
PAGE = """<!doctype html><meta charset="utf-8">
<link rel="stylesheet" href="/linnet-playground.css">
<div class="linnet-playground" data-linnet-playground="true"></div>
<script src="/linnet-playground.js"></script>"""

# Visible vertices, dashed strokes and arrowheads of the drawing itself, the drawn cuts by
# the edges they cross, and the user's cut with its flags.
MARKS = """() => {
    const view = document.querySelector('.lp-styled svg.linnet-viewport');
    const visible = e => getComputedStyle(e).visibility === 'visible';
    const drawing = [...view.children].filter(e => e instanceof SVGGeometryElement && visible(e));
    return {
        nodes: drawing.filter(e => e.hasAttribute('data-linnet-node')).length,
        dashed: drawing.filter(e => e.hasAttribute('stroke-dasharray')).length,
        arrowheads: drawing.filter(e => e.matches('path:not([fill="none"], [data-linnet-node])')).length,
        cuts: Object.fromEntries([...view.querySelectorAll('[data-linnet-cut-overlay="true"]')]
            .map(e => [e.dataset.linnetCutEdges, visible(e)])),
        user: view.querySelectorAll('.linnet-user-cut').length,
        flags: view.querySelectorAll('.linnet-cut-flag').length,
    };
}"""

SELECT = """items => items.forEach(([kind, id], index) => {
    const selector = `[data-linnet-kind="${kind}"][data-linnet-id="${id}"]:not([data-linnet-carrier])`;
    document.querySelector(`.lp-styled ${selector}`).dispatchEvent(
        new MouseEvent('click', { bubbles: true, cancelable: true, shiftKey: index > 0 }));
})"""

# The half-edge of edge `edge` at its `flow` end.
HALF_EDGE = """([edge, flow]) => [...document.querySelectorAll('.lp-styled [data-linnet-kind="halfedge"]')]
    .map(e => [Number(e.dataset.linnetId), JSON.parse(e.dataset.linnetDetail)])
    .find(([, detail]) => detail.edge === edge && detail.flow === flow)[0]"""

# The actions of the selection bar that are cut off by the canvas or by the bar itself.
CUT_OFF = """() => {
    const bar = document.querySelector('.linnet-selection-popup').shadowRoot
        .querySelector('.linnet-selection-bar');
    const boxes = [document.querySelector('.lp-canvas'), bar].map(e => e.getBoundingClientRect());
    return [...bar.querySelectorAll('.linnet-selection-btn')].filter(button => {
        const inner = button.getBoundingClientRect();
        return !inner.width || boxes.some(box => inner.left < box.left || inner.right > box.right
            || inner.top < box.top || inner.bottom > box.bottom);
    }).map(button => button.textContent);
}"""


# The styled drawing in its canvas, and what a user did to it. `clipped` is how far its
# vertices and strokes stick out.
FITTED = """() => {
    const svg = document.querySelector('.lp-styled svg[data-linnet-interactive]');
    const room = document.querySelector('.lp-styled').getBoundingClientRect();
    const ink = [...svg.querySelectorAll('.linnet-viewport > :is(path, circle)')]
        .map(e => e.getBoundingClientRect());
    const frame = svg.getBoundingClientRect();
    return {
        kept: svg.dataset.testMark === 'kept',
        edges: svg.linnetSelection.edges,
        pinned: !!document.querySelector('.linnet-inspector-popup[data-pinned]'),
        cuts: svg.querySelectorAll('.linnet-user-cut').length,
        zoom: svg.querySelector('output').textContent,
        fills: Math.abs(frame.width - room.width) <= 1 && Math.abs(frame.height - room.height) <= 1,
        clipped: Math.max(0, ...ink.flatMap(box => [room.left - box.left, box.right - room.right,
            room.top - box.top, box.bottom - room.bottom])),
    };
}"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chromium", type=Path)
    args = parser.parse_args()
    assets = Path(__file__).resolve().parents[3] / "docs/assets"

    def serve(route):
        name = urlparse(route.request.url).path.lstrip("/")
        if not name:
            route.fulfill(content_type="text/html", body=PAGE)
        elif (assets / name).is_file():
            # The page decompresses the gzipped wasm itself, so send no encoding.
            route.fulfill(
                content_type=mimetypes.guess_type(name)[0]
                or "application/octet-stream",
                body=(assets / name).read_bytes(),
            )
        else:
            route.fulfill(status=404, body="")

    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(
            executable_path=str(args.chromium) if args.chromium else None
        )
        page = browser.new_page(viewport={"width": 1280, "height": 900})
        errors = []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.route(f"{ORIGIN}/**", serve)
        page.goto(f"{ORIGIN}/")
        page.locator(".lp-live .lp-node").first.wait_for()
        bar = page.locator(".linnet-selection-popup")

        def draw(dot):
            """Render `dot` as a styled SVG, laid out at once by the layered solver."""
            page.get_by_role("button", name="Live", exact=True).click()
            page.get_by_role("button", name="Layered", exact=True).click()
            page.get_by_label("DOT source").fill(dot)
            count = f"· {dot.count('->')}e"
            page.locator(".lp-status").filter(has_text=count).wait_for()
            # Narrow toolbars shorten this button's name.
            page.locator('.lp-segments [data-value="styled"]').click()
            page.locator(".lp-styled svg.linnet-viewport").wait_for()
            return page.evaluate(MARKS)

        def cut(*items):
            page.evaluate(SELECT, items)
            bar.get_by_role("button", name="✂ Cut", exact=True).click()
            return bar.locator(".linnet-selection-count").inner_text(), page.evaluate(
                MARKS
            )

        def clear():
            bar.get_by_role("button", name="Clear", exact=True).click()

        # An ordinary dashed edge is no cut: its strokes, arrowhead and vertices stay.
        plain = draw("digraph { a -> b [style=dashed]; }")
        assert plain["nodes"] == 2 and plain["dashed"] == 2, plain
        assert plain["arrowheads"] == 1 and plain["cuts"] == {}, plain
        for item, title, flags in (
            (("edge", 0), "Cut (1)", 0),
            (("halfedge", 0), "Oriented cut (1)", 1),
        ):
            assert cut(item) == (title, {**plain, "user": 1, "flags": flags})
            clear()

        # A drawn cut gives way to a user cut over exactly its edges, and comes back.
        drawn = draw("digraph { a -> b [cut=0]; a -> b [cut=0, style=dashed]; }")
        assert drawn["cuts"] == {"0,1": True}, drawn
        assert cut(("edge", 0))[1]["cuts"] == {"0,1": True}
        clear()
        assert cut(("edge", 0), ("edge", 1)) == (
            "Cut (2)",
            {**drawn, "cuts": {"0,1": False}, "user": 1},
        )
        clear()
        assert page.evaluate(MARKS) == drawn

        # Every cut edge must join L to R, and only half-edges on all of them orient a cut.
        draw("digraph { a -> b; b -> c; b -> c; }")
        a, b, twin = (
            ("halfedge", page.evaluate(HALF_EDGE, [edge, "source"]))
            for edge in range(3)
        )
        for items, title, flags in (
            ((a,), "Oriented cut (1)", 1),
            ((a, ("edge", 1)), "Cut (not separating)", 0),
            ((b, twin), "Oriented cut (2)", 1),
            ((b, ("edge", 2)), "Cut (2)", 0),
            ((("edge", 1), ("edge", 2)), "Cut (2)", 0),
        ):
            shown, marks = cut(*items)
            assert (shown, marks["flags"]) == (title, flags), (items, shown, marks)
            clear()

        # The bar wraps inside the canvas and keeps every action in reach.
        for width in (1024, 390, 360):
            page.set_viewport_size({"width": width, "height": 800})
            for mode in ("live", "styled"):
                page.locator(f'.lp-segments [data-value="{mode}"]').click()
            page.evaluate(SELECT, [("edge", 0), ("edge", 1), ("edge", 2)])
            assert bar.get_by_role("button").count() > 7
            assert page.evaluate(CUT_OFF) == [], width
            bar.get_by_role("button", name="✂ Cut", exact=True).click()
            assert page.evaluate(CUT_OFF) == [], width
            clear()

        # A resize refits the drawing in place: selection, details and cut stay.
        for sizes in (
            ((1360, 900), (390, 800)),
            ((390, 800), (360, 780)),
            ((1024, 800), (1024, 760)),
            ((360, 780), (1360, 900)),
        ):
            for cuts in (0, 1):
                page.set_viewport_size(dict(zip(("width", "height"), sizes[0])))
                draw("digraph { a -> b; b -> c; c -> a; }")
                page.evaluate(SELECT, [("edge", 0)])
                if cuts:
                    bar.get_by_role("button", name="✂ Cut", exact=True).click()
                page.evaluate(
                    "document.querySelector('.lp-styled svg').dataset.testMark = 'kept'"
                )
                page.set_viewport_size(dict(zip(("width", "height"), sizes[1])))
                page.wait_for_function(
                    f"(() => {{ const f = ({FITTED})(); return f.fills && f.zoom === '100%'; }})()"
                )
                fitted = page.evaluate(FITTED)
                assert fitted == {
                    "kept": True,
                    "edges": [0],
                    "pinned": True,
                    "cuts": cuts,
                    "zoom": "100%",
                    "fills": True,
                    "clipped": 0,
                }, (sizes, fitted)
                assert page.evaluate(CUT_OFF) == [], sizes
                clear()

        # A tall wrapped selection bar (6-edge oriented cut at 360x800) must reserve
        # its rendered height so it never overlaps or intercepts clicks on the bottom vertex.
        page.set_viewport_size({"width": 1360, "height": 900})
        page.locator('.lp-segments [data-value="layered"]').click()
        draw(
            "digraph { a -> b; b -> c; "
            + " ".join("c -> d;" for _ in range(6))
            + " d -> e; e -> f; f -> g; }"
        )
        six_halves = [
            ("halfedge", page.evaluate(HALF_EDGE, [edge, "source"]))
            for edge in range(2, 8)
        ]
        shown, marks = cut(*six_halves)
        assert (shown, marks["flags"]) == ("Oriented cut (6)", 1), (shown, marks)
        page.set_viewport_size({"width": 360, "height": 800})
        page.wait_for_function(
            """() => {
                const styled = document.querySelector('.lp-styled');
                const bar = document.querySelector('.linnet-selection-popup');
                const svg = styled?.querySelector('svg');
                if (!styled || !bar || !svg) return false;
                return styled.getBoundingClientRect().bottom <= bar.getBoundingClientRect().top + 1
                    && svg.querySelector('output')?.textContent === '100%';
            }"""
        )
        hit = page.evaluate(
            """() => {
                const styled = document.querySelector('.lp-styled');
                const bar = document.querySelector('.linnet-selection-popup');
                const svg = styled.querySelector('svg');
                const nodes = [...svg.querySelectorAll('[data-linnet-node]')];
                const bottomNode = nodes.reduce((best, node) =>
                    node.getBoundingClientRect().bottom > best.getBoundingClientRect().bottom ? node : best
                );
                const nr = bottomNode.getBoundingClientRect();
                const br = bar.getBoundingClientRect();
                const sr = styled.getBoundingClientRect();
                const cx = nr.left + nr.width / 2;
                const cy = nr.top + nr.height / 2;
                const topEl = document.elementFromPoint(cx, cy);
                return {
                    styledBottom: Math.round(sr.bottom),
                    barTop: Math.round(br.top),
                    barHeight: Math.round(br.height),
                    nodeBottom: Math.round(nr.bottom),
                    hitInsideSvg: Boolean(topEl && svg.contains(topEl)),
                    hitBar: Boolean(topEl && bar.contains(topEl)),
                };
            }"""
        )
        assert hit["styledBottom"] <= hit["barTop"] + 1, hit
        assert hit["nodeBottom"] <= hit["barTop"], hit
        assert hit["hitInsideSvg"] and not hit["hitBar"], hit
        assert page.evaluate(CUT_OFF) == [], hit
        clear()

        assert not errors, errors
        browser.close()
    print("Cut selection, replacement, orientation, bar bounds and refitting passed")


if __name__ == "__main__":
    main()
