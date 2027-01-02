"""Check estimated half-edge MathML labels of native SVGs in real browsers.

Usage: python half_edge_label_browser.py SVG... [--engines firefox chromium webkit]
                                         [--scales 1 2 3 4 6]

Pass native SVGs whose half-edge labels were typeset with estimated metrics, such
as FeynKit drawings in a half-edge ID or tensor index mode. The client never
builds or imports Symbolica; it sets the labels in the bundled STIX Two Math, as
the interactive views do. For every `.linnet-half-edge-label` it checks that

- the label `<math>` carries the `mathsize` of the source `<mstyle>` wrapper,
  which no longer wraps its content;
- the rendered `<math>` box matches the same content set directly at the scaled
  font size: Firefox kept a scaled `<mstyle>` inside the 9px `<math>` box (an
  11.01pt `h_3` box against a 7.2pt estimate) and painted subscripts into the
  leaders; and
- `view.js`'s exported `measure` probe reports the same height for the label's
  source fragment.

For every `.linnet-half-edge-leader` line it checks that

- it ends `LEADER_PAD` points (on either axis) from the estimated box of the
  nearest half-edge label;
- if it meets a side of that box, its round cap stays clear of the label's
  rendered `<math>` box. This catches labels rendered wider than estimated:
  Firefox sets no script below its 8pt `math-script-min-size`, so a 60% label
  keeps its scripts at 5.4px, and an `h₁₀:μ₁₀,a₁₀` box overran a 30.70pt
  estimate by 2.11pt into the leader cap. Above and below the ink, a `<math>`
  box holds the font's ascent and descent, so the ink check below covers
  leaders meeting the top, the bottom or a corner; and
- rasterized separately at each device scale factor in `--scales` and once at
  10x zoom, the leaders (lines and dots) paint no pixel that any label glyph
  also paints. It also reports how far each leader's ink near its tip stays
  from the nearest glyph ink, up to `INK_RADIUS` points.

Firefox is the default engine. MATHML_FIREFOX_EXECUTABLE (and the other
MATHML_<ENGINE>_EXECUTABLE variables) select browser executables.
"""

import argparse
import base64
import sys
from pathlib import Path

from mathml_view_browser import ROOT, launch
from playwright.sync_api import sync_playwright

CRATE = ROOT / "crates/linnet-render-py"
TOLERANCE = 0.05
# `LEADER_BOX_PAD` of linnest's label placement, in points.
LEADER_PAD = 1.08
ZOOM = 10
# Glyph ink farther than this many points from a leader tip is not reported.
INK_RADIUS = 2.5

CHECK = r"""async ({ viewModule, fontCss, tolerance }) => {
  await document.fonts.load('9px "Linnet Offline Math"');
  await document.fonts.ready;
  const labels = [...document.querySelectorAll('g.linnet-half-edge-label')];
  if (!labels.length) return { failures: ['the SVG has no half-edge labels'], rows: [] };
  const failures = [];
  const rows = labels.map(label => {
    const object = label.querySelector(':scope > foreignObject');
    const math = object?.querySelector('math');
    const text = math?.textContent.replace(/\s+/g, '') ?? '?';
    const wrapper = math?.querySelector(':scope > mstyle[mathsize]');
    if (wrapper) failures.push(`${text}: an <mstyle mathsize> still wraps the label content`);
    const hoisted = math?.getAttribute('mathsize');
    const size = hoisted ?? wrapper?.getAttribute('mathsize');
    const scale = /^\s*([0-9.]+)%\s*$/.exec(size ?? '')?.[1] / 100;
    if (!math || !Number.isFinite(scale) || scale <= 0) {
      failures.push(`${text}: the label has no percentage mathsize (${size})`);
      return null;
    }
    // Same foreignObject and flex body, the content set directly at the scaled size.
    const copy = label.cloneNode(true);
    copy.querySelector('foreignObject > div').style.fontSize = `${9 * scale}px`;
    for (const sized of copy.querySelectorAll('math, math > mstyle')) sized.removeAttribute('mathsize');
    label.after(copy);
    const unit = object.getScreenCTM().d;
    const height = math.getBoundingClientRect().height / unit;
    const reference = copy.querySelector('math').getBoundingClientRect().height / unit;
    copy.remove();
    if (Math.abs(height - reference) > tolerance) {
      failures.push(`${text}: <math> is ${height.toFixed(2)}pt high, ${reference.toFixed(2)}pt at ${size}`);
    }
    const mathml = hoisted ? `<mstyle mathsize="${hoisted}">${math.innerHTML}</mstyle>` : math.innerHTML;
    return { text, height, mathml };
  });
  const measured = rows.filter(Boolean);
  const view = await import(viewModule);
  const { metrics } = await view.measure({
    id: 'half-edge-labels',
    labels: measured.map((row, index) => ({ id: String(index), mathml: row.mathml })),
    font_key: 'half-edge-label-browser',
    font_css: fontCss,
    font_style: {
      fontFamily: 'Linnet Offline Math', fontSize: '9px', lineHeight: '1', whiteSpace: 'nowrap',
      fontWeight: '400', fontStyle: 'normal', letterSpacing: 'normal',
    },
  });
  measured.forEach((row, index) => {
    row.probe = metrics[index].height;
    if (Math.abs(row.probe - row.height) > tolerance) {
      failures.push(`${row.text}: view.js measures ${row.probe.toFixed(2)}pt, the SVG ${row.height.toFixed(2)}pt`);
    }
  });
  return { failures, rows: measured };
}"""

# Leader geometry in SVG user units (points): each leader line against the
# estimated box and the rendered `<math>` box of the label it ends at.
LEADERS = r"""({ pad, tolerance }) => {
  const svg = document.querySelector('body > svg');
  const toUser = svg.getScreenCTM().inverse();
  const point = (x, y) => new DOMPoint(x, y).matrixTransform(toUser);
  const userRect = element => {
    const box = element.getBoundingClientRect();
    const [a, b] = [point(box.left, box.top), point(box.right, box.bottom)];
    return { left: a.x, top: a.y, right: b.x, bottom: b.y };
  };
  // Signed distances of a point outside a box from its sides and from its
  // top or bottom: the leader meets the box padded by `pad` on both axes.
  const outside = (rect, { x, y }) => ({
    x: Math.max(rect.left - x, x - rect.right), y: Math.max(rect.top - y, y - rect.bottom),
  });
  const labels = [...document.querySelectorAll('g.linnet-half-edge-label')].map(label => {
    const object = label.querySelector(':scope > foreignObject');
    const math = object.querySelector('math');
    return {
      text: math.textContent.replace(/\s+/g, ''),
      estimate: userRect(object), math: userRect(math),
    };
  });
  const failures = [];
  const rows = [...document.querySelectorAll('g.linnet-half-edge-leader > line')].map(line => {
    // getCTM() includes the outer viewBox scale in Firefox; go through the screen.
    const toSvg = toUser.multiply(line.getScreenCTM());
    const tip = new DOMPoint(line.x2.baseVal.value, line.y2.baseVal.value).matrixTransform(toSvg);
    const cap = line.getAttribute('stroke-width') / 2;
    const gapTo = label => {
      const { x, y } = outside(label.estimate, tip);
      return Math.max(x, y);
    };
    const label = labels.reduce((best, label) => gapTo(label) < gapTo(best) ? label : best);
    const gap = gapTo(label);
    // A leader meets a side of its box when it ends level with the box,
    // rather than above, below, or beyond a corner, where a taller <math> box
    // holds the font's ascent or descent rather than ink. The tip is the
    // stroke's point nearest to the box; the round cap reaches `cap` beyond it.
    const side = outside(label.estimate, tip).y <= tolerance;
    const clearance = outside(label.math, tip).x - cap;
    const row = {
      text: label.text, side, gap, clearance, tip: [tip.x, tip.y],
      estimate: label.estimate.right - label.estimate.left,
      width: label.math.right - label.math.left,
    };
    if (Math.abs(gap - pad) > tolerance) {
      failures.push(`${label.text}: the leader ends ${gap.toFixed(2)}pt from the estimated box`);
    }
    if (side && clearance < 0) {
      failures.push(`${label.text}: the leader cap enters the ${row.width.toFixed(2)}pt `
        + `<math> box (estimated ${row.estimate.toFixed(2)}pt) by ${(-clearance).toFixed(2)}pt`);
    }
    return row;
  });
  if (!rows.length) failures.push('the SVG has no half-edge leader lines');
  return { failures, rows };
}"""

# Show one layer of the SVG on white: the leaders, every label's glyphs, or
# nothing, for the engine's own marks (WebKit paints a grey corner pixel).
LAYER = r"""({ layer, zoom }) => {
  const svg = document.querySelector('body > svg');
  if (!svg.dataset.width) {
    svg.dataset.width = svg.getAttribute('width');
    svg.dataset.height = svg.getAttribute('height');
  }
  for (const name of ['width', 'height']) {
    svg.setAttribute(name, `${parseFloat(svg.dataset[name]) * zoom}pt`);
  }
  let style = document.getElementById('ink-layer');
  if (!style) {
    style = document.createElement('style');
    style.id = 'ink-layer';
    document.head.append(style);
  }
  const shown = { leaders: 'g.linnet-half-edge-leader', glyphs: 'foreignObject' }[layer];
  style.textContent = `body{background:#fff}svg *{visibility:hidden!important}`
    + (shown ? `${shown},${shown} *{visibility:visible!important}` : '');
  const box = svg.getBoundingClientRect();
  return { width: Math.ceil(box.right) + 2, height: Math.ceil(box.bottom) + 2, unit: svg.getScreenCTM().a };
}"""

# Pixels that both layers paint over the blank page, in points from the SVG
# origin, and the distance from each leader tip's ink to the nearest glyph ink
# within `radius` points.
OVERLAP = r"""async ({ blank, leaders, glyphs, unit, tips, radius }) => {
  const pixels = async data => {
    const image = new Image();
    image.src = `data:image/png;base64,${data}`;
    await image.decode();
    const canvas = document.createElement('canvas');
    canvas.width = image.naturalWidth;
    canvas.height = image.naturalHeight;
    const context = canvas.getContext('2d');
    context.drawImage(image, 0, 0);
    return context.getImageData(0, 0, canvas.width, canvas.height);
  };
  const [base, a, b] = [await pixels(blank), await pixels(leaders), await pixels(glyphs)];
  if (a.width !== base.width || b.width !== base.width
      || a.height !== base.height || b.height !== base.height) {
    throw new Error('the layer screenshots differ in size');
  }
  const { width, height } = base;
  const ink = (layer, x, y) => {
    const index = 4 * (y * width + x);
    return [0, 1, 2].some(channel => layer.data[index + channel] !== base.data[index + channel]);
  };
  const hits = [];
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) {
      if (ink(a, x, y) && ink(b, x, y)) hits.push([x, y]);
    }
  }
  // Device pixels per point.
  const scale = (width / unit.cssWidth) * unit.a;
  const reach = Math.ceil(radius * scale);
  const distances = tips.map(([tipX, tipY]) => {
    const [cx, cy] = [Math.round(tipX * scale), Math.round(tipY * scale)];
    const [left, right] = [Math.max(0, cx - reach), Math.min(width - 1, cx + reach)];
    const [top, bottom] = [Math.max(0, cy - reach), Math.min(height - 1, cy + reach)];
    const lead = [];
    const glyph = [];
    for (let y = top; y <= bottom; y++) {
      for (let x = left; x <= right; x++) {
        if (ink(a, x, y)) lead.push([x, y]);
        if (ink(b, x, y)) glyph.push([x, y]);
      }
    }
    let nearest = Infinity;
    for (const [x, y] of lead) {
      for (const [u, v] of glyph) nearest = Math.min(nearest, Math.hypot(x - u, y - v));
    }
    return Number.isFinite(nearest) ? nearest / scale : null;
  });
  return {
    count: hits.length,
    at: hits.slice(0, 3).map(([x, y]) => [x / scale, y / scale]),
    distances,
  };
}"""


def ink_overlap(browser, html, scale, zoom, tips):
    context = browser.new_context(device_scale_factor=scale)
    try:
        page = context.new_page()
        page.set_content(html)
        page.evaluate("document.fonts.ready.then(() => null)")
        shots = {}
        for layer in ("blank", "leaders", "glyphs"):
            size = page.evaluate(LAYER, {"layer": layer, "zoom": zoom})
            page.set_viewport_size({"width": size["width"], "height": size["height"]})
            page.evaluate("document.fonts.ready.then(() => null)")
            shots[layer] = base64.b64encode(
                page.screenshot(
                    clip={
                        "x": 0,
                        "y": 0,
                        "width": size["width"],
                        "height": size["height"],
                    }
                )
            ).decode("ascii")
        return page.evaluate(
            OVERLAP,
            {
                "blank": shots["blank"],
                "leaders": shots["leaders"],
                "glyphs": shots["glyphs"],
                "unit": {"a": size["unit"], "cssWidth": size["width"]},
                "tips": tips,
                "radius": INK_RADIUS,
            },
        )
    finally:
        context.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("svg", nargs="+", type=Path)
    parser.add_argument(
        "--engines",
        nargs="+",
        choices=("firefox", "chromium", "webkit"),
        default=["firefox"],
    )
    parser.add_argument(
        "--scales", nargs="+", type=float, default=[1.0, 2.0, 3.0, 4.0, 6.0]
    )
    parser.add_argument(
        "--verbose", action="store_true", help="print the geometry of every leader"
    )
    args = parser.parse_args()
    font = base64.b64encode(
        (CRATE / "fonts/STIXTwoMath-Regular.woff2").read_bytes()
    ).decode()
    font_css = (
        '@font-face{font-family:"Linnet Offline Math";'
        f'src:url("data:font/woff2;base64,{font}") format("woff2");font-display:block}}'
        ".linnet-math-label,.linnet-math-label math{"
        'font-family:"Linnet Offline Math";font-weight:400;font-style:normal;letter-spacing:normal}'
    )
    view_module = "data:text/javascript;base64," + base64.b64encode(
        (CRATE / "src/view.js").read_bytes()
    ).decode("ascii")
    failed = False
    with sync_playwright() as playwright:
        for engine in args.engines:
            browser = launch(playwright, engine)
            try:
                page = browser.new_page()
                for path in args.svg:
                    html = (
                        '<!doctype html><html><head><meta charset="utf-8">'
                        f"<style>body{{margin:0}}{font_css}</style></head>"
                        f"<body>{path.read_text(encoding='utf-8')}</body></html>"
                    )
                    page.set_content(html)
                    result = page.evaluate(
                        CHECK,
                        {
                            "viewModule": view_module,
                            "fontCss": font_css,
                            "tolerance": TOLERANCE,
                        },
                    )
                    leaders = page.evaluate(
                        LEADERS, {"pad": LEADER_PAD, "tolerance": TOLERANCE}
                    )
                    failures = result["failures"] + leaders["failures"]
                    tips = [row["tip"] for row in leaders["rows"]]
                    inks = []
                    for scale, zoom in [(s, 1) for s in args.scales] + [(1.0, ZOOM)]:
                        ink = ink_overlap(browser, html, scale, zoom, tips)
                        run = f"{scale:g}x/{zoom}x"
                        nearest = [d for d in ink["distances"] if d is not None]
                        inks.append(
                            f"{run} {ink['count']} ({min(nearest, default=INK_RADIUS):.2f}pt)"
                        )
                        for row, distance in zip(leaders["rows"], ink["distances"]):
                            row.setdefault("ink", []).append((run, distance))
                        if ink["count"]:
                            spots = ", ".join(
                                f"({x:.1f}, {y:.1f})" for x, y in ink["at"]
                            )
                            failures.append(
                                f"{run}: {ink['count']} leader pixels overlap label "
                                f"glyphs, near {spots}pt"
                            )
                    heights = [row["height"] for row in result["rows"]]
                    span = (
                        f"{min(heights):.2f}-{max(heights):.2f}pt"
                        if heights
                        else "none"
                    )
                    sides = [row["clearance"] for row in leaders["rows"] if row["side"]]
                    status = "FAIL" if failures else "ok"
                    print(
                        f"{status} {engine} {browser.version} {path.name}: "
                        f"{len(result['rows'])} labels, <math> {span}; "
                        f"{len(leaders['rows'])} leaders, {len(sides)} at a side with "
                        f"<math> clearance >= {min(sides, default=float('nan')):.2f}pt; "
                        f"overlapping ink pixels (nearest ink) {', '.join(inks)}"
                    )
                    for failure in failures:
                        print(f"  {failure}")
                    if args.verbose:
                        for row in leaders["rows"]:
                            meets = (
                                f"side, {row['clearance']:.2f}pt clear of <math>"
                                if row["side"]
                                else "top, bottom or corner"
                            )
                            distances = " ".join(
                                f"{run}:{'-' if d is None else f'{d:.2f}'}"
                                for run, d in row["ink"]
                            )
                            print(
                                f"    {row['text']}: <math> {row['width']:.2f}pt wide, "
                                f"estimated {row['estimate']:.2f}pt; leader "
                                f"{row['gap']:.2f}pt off the estimate at its {meets}; "
                                f"ink {distances}pt apart"
                            )
                    failed |= bool(failures)
            finally:
                browser.close()
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
