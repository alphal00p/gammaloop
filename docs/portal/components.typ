// Presentation boundary for the collaboration portal. This is the only Typst
// source that knows the generated HTML structure and CSS selectors.

#let el(tag, class: none, attrs: (:), body) = {
  let attrs = if class == none { attrs } else { (class: class) + attrs }
  html.elem(tag, attrs: attrs, body)
}

#let void(tag, class: none, attrs: (:)) = {
  let attrs = if class == none { attrs } else { (class: class) + attrs }
  html.elem(tag, attrs: attrs)
}

#let arrow(symbol: "↗") = el("span", attrs: ("aria-hidden": "true"))[#symbol]
#let kicker(body) = el("p", class: "portal-kicker", body)
#let button(href, body, primary: false) = el(
  "a",
  class: "portal-button" + if primary { " portal-button-primary" } else { "" },
  attrs: (href: href),
  body,
)

// Page sources use these as Typst layout components. Low-level HTML stays here so
// headings, paragraphs, emphasis, links, and lists in the pages remain ordinary
// Typst content.
#let region(class: none, id: none, labelled-by: none, attrs: (:), body) = {
  if id != none { attrs.insert("id", id) }
  if labelled-by != none { attrs.insert("aria-labelledby", labelled-by) }
  el("section", class: class, attrs: attrs, body)
}

#let group(class: none, attrs: (:), body) = el("div", class: class, attrs: attrs, body)

#let panel(class: none, id: none, attrs: (:), body) = {
  if id != none { attrs.insert("id", id) }
  el("article", class: class, attrs: attrs, body)
}

#let page-hero(class: none, body) = {
  let classes = "portal-page-hero"
  if class != none { classes += " " + class }
  el("header", class: classes, body)
}

#let navigation(label, class: none, body) = el(
  "nav",
  class: class,
  attrs: ("aria-label": label),
  body,
)

#let styled-paragraph(class, body) = el("p", class: class, body)

#let anchored-heading(level, id, body) = el(
  "h" + str(level),
  attrs: (id: id),
  body,
)

// Semantic portal components. Authored pages use these names and never need to
// know the CSS selectors or incidental HTML wrappers behind them.
#let landing-hero(showcase, body) = region(
  class: "portal-hero portal-section",
  id: "overview",
)[
  #group(class: "portal-hero-copy")[#body]
  #showcase
]

#let hero-lede(body) = styled-paragraph("portal-lede", body)
#let hero-actions(body) = group(class: "portal-hero-actions", body)

// Typst prints negative numbers with U+2212, which SVG attributes reject.
#let _svg-value(value) = str(value).replace("\u{2212}", "-")
// Inline SVG for the landing figures. Named arguments become attributes and
// positional arguments become children, so drawings read like their markup.
#let svg-el(tag, ..args) = {
  let attrs = (:)
  for (key, value) in args.named() { attrs.insert(key, _svg-value(value)) }
  let children = args.pos()
  if children.len() == 0 {
    html.elem(tag, attrs: attrs)
  } else {
    html.elem(tag, attrs: attrs, children.join())
  }
}

// Accent paint follows the site tokens; inline so every sketch stays legible
// before page styles load.
#let accent-stroke = (style: "stroke:var(--plum,var(--accent))")
#let accent-fill = (style: "fill:var(--plum,var(--accent))")
#let teal-stroke = (style: "stroke:var(--teal)")
#let teal-fill = (style: "fill:var(--teal)")

// Light and dark renderings of one asset; CSS shows the one matching the theme.
#let theme-images(stem, alt: "", attrs: (:)) = for theme in ("light", "dark") {
  void("img", class: "portal-graph-theme portal-graph-theme-" + theme, attrs: (
    src: stem + "-" + theme + ".svg",
    alt: alt,
  ) + attrs)
}

// Unbounded interactive Linnet Chalk-Slice hero pile. site.js draws the 15
// Linnest layouts inlined below into the full-hero SVG at 1:1 CSS pixels around
// the live typography bounds, so the first frame needs no fetch, and relaxes
// sliced graphs with the Linnet playground kernel once it has loaded. Without
// scripts a static Linnest double-triangle stays visible.
#let hero-slice-pile() = group(
  class: "hero-slice-stage",
  attrs: (data-hero-slice: ""),
)[
  #el("script", attrs: (type: "application/json", data-hero-graphs: ""), read(
    "../assets/hero-graphs.json",
  ))
  #svg-el(
    "svg",
    class: "hero-slice-svg",
    data-hero-slice-svg: "",
    role: "group",
    aria-label: "Interactive pile of multi-loop Feynman diagrams; drag across any diagram to slice an on-shell unitarity cut, or click a diagram to cycle cuts. With the keyboard, the arrow keys move between diagrams and Enter or Space cycles the cuts of one",
  )
  #group(class: "hero-slice-fallback", attrs: (aria-hidden: "true"))[
    #theme-images("assets/about-double-triangle-cut-1")
  ]
  #group(class: "hero-slice-hud")[
    #el("span", class: "hero-slice-readout", attrs: (
      data-hero-slice-readout: "",
      aria-live: "polite",
    ))[#el("strong")[3-body cut] · #"γ*" → q q̄ (+g) (2L)]
    #el("button", class: "hero-slice-btn hero-slice-mode-btn", attrs: (
      type: "button",
      tabindex: "-1",
      aria-pressed: "false",
      aria-label: "Toggle freehand slice mode",
      data-hero-slice-mode: "",
    ))[slice]
    #el("button", class: "hero-slice-btn", attrs: (
      type: "button",
      tabindex: "-1",
      data-hero-slice-scatter: "",
    ))[↻ scatter]
    #el("button", class: "hero-slice-btn", attrs: (
      type: "button",
      tabindex: "-1",
      data-hero-slice-heal: "",
    ))[heal]
  ]
]

#let equation-formula(formula-light, formula-dark) = group(class: "about-equation-formula", attrs: (
  role: "img",
  "aria-label": "The differential cross section is a sum over graphs of loop-momentum integrals and a sum over cuts of the Local Unitarity integrand, constrained by the observable.",
))[
  #void("img", class: "portal-graph-theme-light", attrs: (src: formula-light, alt: ""))
  #void("img", class: "portal-graph-theme-dark", attrs: (src: formula-dark, alt: ""))
]

// The diagram, plot, on-shell scales and ledger all use this cut order.
#let double-triangle-cuts = (
  (name: "Virtual L", tag: "L", edges: (1, 4)),
  (name: "Real 3", tag: "3", edges: (1, 5, 3)),
  (name: "Real 3′", tag: "3′", edges: (2, 5, 4)),
  (name: "Virtual R", tag: "R", edges: (2, 3)),
)

#let lu-workbench() = {
  let stage(name, label) = svg-el("svg", class: "lu-" + name, role: "img", aria-label: label)
  let momentum(i) = "𝑞" + ("₀", "₁", "₂", "₃", "₄", "₅").at(i)
  let symbol(body) = el("span", class: "lu-math", body)
  let slider(name, label, min, max, step, value, body) = group(class: "lu-slider", {
    let id = "lu-" + name
    el("label", attrs: ("for": id), body)
    void("input", attrs: (
      type: "range", id: id, aria-label: label, min: min, max: max, step: step, value: value,
    ))
    el("output", attrs: ("for": id, aria-live: "off"))[]
  })
  el("figure", class: "lu-workbench", attrs: (data-lu-workbench: "", aria-labelledby: "lu-title"))[
    #group(class: "lu-heading")[
      #anchored-heading(3, "lu-title")[Double-triangle supergraph]
      #el("span", class: "lu-regime", attrs: (role: "status"))[]
    ]
    #group(class: "lu-fallback")[
      #theme-images(
        "../assets/about-double-triangle-cut-1",
        alt: "Real cut of the double triangle through the quark, gluon and antiquark.",
      )
    ]
    #group(class: "lu-instruments", attrs: (hidden: ""))[
      // Linnest's drawing of the double triangle, inlined so the first frame
      // needs no fetch: every propagator whole and split by the bare cut gap,
      // and every cut with its curve and oriented flag. lu-showcase.js draws it.
      #group(class: "lu-diagram")[
        #el("script", attrs: (type: "application/json", data-lu-graph: ""), read(
          "../assets/lu-workbench-graph.json",
        ))
        #stage("graph", "Four Cutkosky cuts of the double triangle. Select a cut in the ledger.")
      ]
      #group(class: "lu-ledger")[
        #group(class: "lu-row lu-columns", {
          el("span")[Cut]
          symbol("𝑡*")
          el("span")[LU integrand]
        })
        #for (i, cut) in double-triangle-cuts.enumerate() {
          el("button", class: "lu-row", attrs: (
            type: "button", data-lu-cut: str(i), data-edges: cut.edges.map(str).join(), data-tag: cut.tag,
            aria-pressed: "false",
          ), {
            el("span")[#el("strong", cut.name)#symbol(cut.edges.map(momentum).join(" "))]
            el("span", class: "lu-scale")[]
            el("span", class: "lu-value")[]
          })
        }
        #group(class: "lu-row lu-total", {
          el("strong")[Local Unitarity sum]
          el("span", class: "lu-value")[]
        })
        #group(class: "lu-meter", attrs: (
          title: "Base-10 logarithm of the sum of absolute values divided by the absolute value of the sum",
        ), {
          el("span")[Digits cancelled]
          el("span", class: "lu-track")[#el("span")[]]
          el("span", class: "lu-count")[]
        })
      ]
      #group(class: "lu-momenta")[
        #el("h4")[Momentum plane #el("small", class: "lu-drag-hint")[Drag #symbol("𝑞₅")]]
        #stage("plane", "Cut momenta with collinear lines and the threshold circle.")
      ]
      #group(class: "lu-scales")[
        #el("h4")[On-shell scales #symbol("𝑡* = 𝑄 / Σ𝐸")]
        #stage("strip", "On-shell scale of each cut. Aligned markers indicate coincident thresholds.")
      ]
      #group(class: "lu-chart")[
        #el("h4")[#el("span")[Integrand vs. #symbol("φ")] #el("small")[Symmetric log]]
        #stage("plot", "Four cut integrands and their sum as functions of the gluon angle φ.")
        #group(class: "lu-legend", {
          for (i, cut) in double-triangle-cuts.enumerate() {
            el("span", class: "lu-c" + str(i), cut.name)
          }
          el("span", class: "lu-sum")[Sum]
        })
      ]
      #group(class: "lu-controls")[
        #slider("phi", "Gluon angle in degrees", "-90", "270", "0.1", "-25")[Gluon angle #symbol("φ")]
        #slider("ratio", "Gluon to quark energy ratio", "0.02", "0.9", "0.002", "0.45")[#symbol("|𝑞₅| / |𝑞₁|")]
        #group(class: "lu-presets", attrs: (role: "group", aria-label: "Sweep and singular limits"))[
          #el("button", class: "lu-play", attrs: (type: "button", aria-pressed: "false"))[Sweep]
          #for (name, body) in (
            ("quark", symbol("𝑞₅ ∥ 𝑞₁")),
            ("threshold", symbol("𝐸₃ = 𝐸₁")),
            ("antiquark", symbol("𝑞₅ ∥ 𝑞₃")),
            ("soft", "Soft"),
          ) {
            el("button", attrs: (type: "button", data-limit: name), body)
          }
        ]
      ]
    ]
    #el("figcaption", class: "lu-caption")[
      #equation-formula(
        "../assets/about-local-unitarity-equation-light.svg",
        "../assets/about-local-unitarity-equation-dark.svg",
      )
      #el("small")[
        Massless scalar double triangle with #symbol("|𝑞₁| = 𝑄/2").
        In arbitrary units, #symbol[𝐼#el("sub")[𝑐] = ℎ(𝑡#el("sup")[∗]#el("sub")[𝑐]) 𝑓#el("sub")[𝑐] / 𝑄]
        with #symbol("ℎ(𝑡) = 4𝑡² / [π(1 + 𝑡²)²]"). Real 3 and Real 3′ coincide by symmetry.
      ]
    ]
  ]
}

// Six package marks, each one reading of the same parent bubble on a 24×24
// grid: circle r=5.5 at (12,12), vertices r=1.5 at x=6.5 and x=17.5, legs
// 2.5–6.5 and 17.5–21.5.
#let mark-legs = svg-el("path", d: "M2.5 12h4M17.5 12h4")
#let mark-ring = svg-el("circle", cx: 12, cy: 12, r: 5.5)
#let mark-vertex(x) = svg-el("circle", cx: x, cy: 12, r: 1.5, fill: "currentColor", stroke: "none")
#let mark-vertices = mark-vertex(6.5) + mark-vertex(17.5)

#let package-marks = (
  gammaloop: (
    summary: "Cross sections",
    shape: mark-legs + mark-ring + svg-el(
      "path",
      d: "M12 3v18",
      stroke-dasharray: "2 2.25",
      stroke-linecap: "butt",
    ) + mark-vertices,
  ),
  linnet: (
    summary: "Half-edge graphs",
    shape: mark-legs + svg-el(
      "path",
      stroke-linecap: "butt",
      d: "M6.5 12A5.5 5.5 0 0 1 10.67 6.66M13.33 6.66A5.5 5.5 0 0 1 17.5 12A5.5 5.5 0 0 1 13.33 17.34M10.67 17.34A5.5 5.5 0 0 1 6.5 12",
    ) + mark-vertices,
  ),
  spenso: (
    summary: "Tensor networks",
    shape: mark-legs + svg-el("path", d: "M12 2.5v4M12 17.5v4") + svg-el(
      "rect",
      x: 6.5,
      y: 6.5,
      width: 11,
      height: 11,
      stroke-linejoin: "miter",
    ) + svg-el("circle", cx: 12, cy: 12, r: 1.5, fill: "currentColor", stroke: "none"),
  ),
  idenso: (
    summary: "Tensor identities",
    shape: svg-el(
      "path",
      stroke-linejoin: "miter",
      stroke-linecap: "butt",
      d: "M5 3.5H2.5v17H5M19 3.5h2.5v17H19",
    ) + mark-ring + mark-vertices,
  ),
  vakint: (
    summary: "Vacuum integrals",
    shape: mark-ring + svg-el("path", d: "M6.5 12h11") + mark-vertices,
  ),
  feynkit: (
    summary: "Models & diagrams",
    shape: svg-el(
      "path",
      d: "M2.5 12h4M6.5 12A5.5 5.5 0 0 1 15.15 7.49M6.5 12A5.5 5.5 0 0 0 15.15 16.51",
    ) + mark-vertex(6.5),
  ),
)

#let package-glyph(id) = svg-el(
  "svg",
  class: "glyph pkg-glyph",
  aria-hidden: "true",
  width: 24,
  height: 24,
  viewBox: "0 0 24 24",
  fill: "none",
  stroke: "currentColor",
  stroke-width: 1.7,
  stroke-linejoin: "round",
  stroke-linecap: "round",
  package-marks.at(id).shape,
)

// `packages` lists (id, title, href) in registry order; every library must
// have a mark above.
#let package-strip(packages) = el("nav", class: "portal-packages", attrs: (
  aria-label: "Libraries",
))[
  #for package in packages {
    let mark = package-marks.at(package.id)
    el("a", class: "pkg-item", attrs: (
      href: package.href,
      data-pkg: package.title,
    ), {
      el("span", class: "pkg-name", {
        package-glyph(package.id)
        el("strong", package.title)
      })
      el("small", mark.summary)
    })
  }
]

// Perturbative-order glyphs: tree vertex, bubble, sunset and triple bubble.
#let _pip(x, y, r: 1.15) = svg-el("circle", cx: x, cy: y, r: r, fill: "currentColor", stroke: "none")
#let loop-orders = (
  (name: "Tree level", shape: svg-el("path", d: "M2 8h9M11 8l8-5.5M11 8l8 5.5") + _pip(11, 8, r: 1.3)),
  (
    name: "One loop",
    shape: svg-el("path", d: "M1 8h5M16 8h5") + svg-el("circle", cx: 11, cy: 8, r: 5) + _pip(6, 8) + _pip(16, 8),
  ),
  (
    name: "Two loops",
    shape: svg-el("path", d: "M1 8h20") + svg-el("circle", cx: 11, cy: 8, r: 5) + _pip(6, 8) + _pip(16, 8),
  ),
  (
    name: "Three loops",
    shape: svg-el("path", d: "M1 8h4M17 8h4M9 2.34v11.32M13 2.34v11.32")
      + svg-el("circle", cx: 11, cy: 8, r: 6)
      + _pip(5, 8)
      + _pip(17, 8),
  ),
)

#let loop-glyph(order) = {
  let glyph = loop-orders.at(order)
  svg-el(
    "svg",
    class: "loop-glyph",
    data-order: order,
    role: "img",
    aria-label: glyph.name,
    width: 18,
    height: 14,
    viewBox: "0 0 22 16",
    fill: "none",
    stroke: "currentColor",
    stroke-width: 1.3,
    stroke-linecap: "butt",
    stroke-linejoin: "miter",
    glyph.shape,
  )
}

// Crisp monochrome and accent schematics on a shared 160×66 baseline.
#let _fixed(value) = _svg-value(calc.round(value, digits: 1))
#let _node(x, y, hot: false) = svg-el("circle", cx: x, cy: y, r: 2.7, class: if hot { "hot" } else { "node" })

#let photon-path(x, y, cycles, width, amplitude) = {
  let d = "M" + str(x) + " " + str(y)
  let half = width / 2
  let k = width * 0.19
  for i in range(cycles) {
    let x0 = x + i * width
    let xm = x0 + half
    let x1 = x0 + width
    d += "C" + _fixed(x0 + k) + " " + _fixed(y - amplitude) + " " + _fixed(xm - k) + " " + _fixed(y - amplitude) + " " + _fixed(xm) + " " + str(y)
    d += "C" + _fixed(xm + k) + " " + _fixed(y + amplitude) + " " + _fixed(x1 - k) + " " + _fixed(y + amplitude) + " " + _fixed(x1) + " " + str(y)
  }
  d
}

#let arrow-path(cx, cy, degrees, size: 4.6) = {
  let (c, s) = (calc.cos(degrees * 1deg), calc.sin(degrees * 1deg))
  let point(lx, ly) = _fixed(cx + lx * c - ly * s) + " " + _fixed(cy + lx * s + ly * c)
  "M" + point(-size * 0.7, -size * 0.65) + "L" + point(size * 0.65, 0) + "L" + point(-size * 0.7, size * 0.65)
}

#let sketch(..body, attrs: (aria-hidden: "true")) = svg-el(
  "svg",
  class: "plate-sketch",
  viewBox: "0 0 160 66",
  ..attrs,
  ..body,
)

#let _math-text(x, y, ..body, attrs: (:)) = svg-el(
  "text",
  x: x,
  y: y,
  text-anchor: "middle",
  ..attrs,
  ..body,
)
#let _raised(body, size: 10.5, italic: false) = svg-el(
  "tspan",
  dy: -4.5,
  font-size: size,
  font-style: if italic { "italic" } else { "normal" },
  body,
)

#let topic-sketches = (
  // QED vertex: e⁻ e⁺ → γ.
  models: sketch(
    svg-el("path", d: "M30 12 76 33 30 54"),
    svg-el("path", d: arrow-path(53, 22.5, 24.5) + " " + arrow-path(53, 43.5, 155.5)),
    svg-el("path", d: photon-path(76, 33, 5, 11.2, 4.1), ..accent-stroke),
    _node(76, 33),
    _math-text(16, 16, attrs: (font-style: "italic"), "e", _raised("−")),
    _math-text(16, 59, attrs: (font-style: "italic"), "e", _raised("+")),
    _math-text(142, 37, attrs: (font-style: "italic") + accent-fill, "γ"),
  ),
  // One-loop self-energy with a vertical unitarity cut.
  diagrams: sketch(
    svg-el("path", d: photon-path(12, 33, 3, 12, 3.9)),
    svg-el("path", d: photon-path(112, 33, 3, 12, 3.9)),
    svg-el("ellipse", cx: 80, cy: 33, rx: 32, ry: 21),
    svg-el("path", d: arrow-path(67, 13.8, -12, size: 4.3) + " " + arrow-path(93, 52.2, 168, size: 4.3)),
    svg-el("path", d: "M80 5v56", stroke-dasharray: "3.2 3.2", stroke-linecap: "butt", ..accent-stroke),
    _node(48, 33),
    _node(112, 33),
  ),
  // ∫ dᴰk / (k² − m²)ᵛ.
  integrals: sketch(
    svg-el("path", d: "M35 12c-3.5 0-4.8 3-5.4 9.5l-2.2 23c-.6 6.5-2 9.5-5.4 9.5", stroke-width: 1.9),
    svg-el("circle", cx: 35.6, cy: 12.5, r: 1.4, stroke: "none", style: "fill:var(--ink)"),
    svg-el("circle", cx: 21.4, cy: 53.5, r: 1.4, stroke: "none", style: "fill:var(--ink)"),
    svg-el("path", d: "M46 33h86", stroke-linecap: "butt"),
    _math-text(
      89,
      24,
      "d",
      _raised("D", italic: true),
      svg-el("tspan", dy: 4.5, font-style: "italic", ..accent-fill, "k"),
    ),
    _math-text(
      89,
      51,
      "( ",
      svg-el("tspan", font-style: "italic", ..accent-fill, "k"),
      _raised("2"),
      svg-el("tspan", dy: 4.5, " − "),
      svg-el("tspan", font-style: "italic", "m"),
      _raised("2"),
      svg-el("tspan", dy: 4.5, " )"),
      _raised("ν", italic: true),
    ),
  ),
  // Canonical two-loop half-edge graph with its highlighted subgraph H.
  graphs: sketch(
    svg-el("path", d: "M22 33h24M114 33h24"),
    svg-el("path", d: "M46 33L80 12L114 33L80 54Z"),
    svg-el("path", d: "M46 33L80 12V54Z", stroke-width: 2, ..accent-stroke),
    svg-el("path", d: "M80 12V54", stroke-dasharray: "2.5 2.5", ..accent-stroke),
    _node(46, 33, hot: true),
    _node(80, 12, hot: true),
    _node(80, 54, hot: true),
    _node(114, 33),
    _math-text(65, 36, attrs: (font-size: "11", font-style: "italic") + accent-fill, "H"),
  ),
  // Differential cross-section histogram against the analytic curve.
  calculations: sketch(
    svg-el(
      "path",
      class: "hist-fill",
      stroke: "none",
      d: "M24 55V48h11V40h11V29h11V19h11V14h11V21h11V32h11V42h11V49h11V53h11v2Z",
    ),
    svg-el(
      "path",
      stroke-linejoin: "miter",
      d: "M24 55V48h11V40h11V29h11V19h11V14h11V21h11V32h11V42h11V49h11V53h11",
      ..accent-stroke,
    ),
    svg-el(
      "path",
      class: "cut",
      stroke-dasharray: "3.2 3.2",
      stroke-linecap: "butt",
      d: "M22 52C42 47 54 14 72 14S102 47 136 53",
    ),
    svg-el("path", stroke-linejoin: "miter", stroke-linecap: "butt", d: "M18 10v45h124"),
  ),
)

// Interactive tensor plate: contract index μ of A·B, or trace the metric
// g^μ_μ → D. All four states are rendered here; site.js only switches which
// frame is shown, so the plate needs no markup in scripts.
#let _index(x, y, body) = svg-el("text", x: x, y: y, text-anchor: "middle", font-style: "italic", font-size: 12.5, body)
#let _centred(x, body, paint: (:)) = svg-el(
  "text",
  x: x,
  y: 34,
  text-anchor: "middle",
  dominant-baseline: "central",
  font-style: "italic",
  ..paint,
  body,
)
#let _press(label, ..body) = svg-el(
  "g",
  class: "mu-hit",
  data-tensor-mu: "",
  // site.js adds role="button" and tabindex="0" once it can contract.
  aria-label: label,
  ..body,
)
// The visible μ glyph shares the press group with its node, and one transparent
// hit rectangle (`hit`: x, y, width, height) covers both.
#let _mu-hit(x, y, label, glyph: (0, 0), hit: (0, 0, 0, 0)) = _press(
  label,
  svg-el("rect", x: hit.at(0), y: hit.at(1), width: hit.at(2), height: hit.at(3), style: "fill:transparent;stroke:none"),
  svg-el("text", x: glyph.at(0), y: glyph.at(1), text-anchor: "middle", font-style: "italic", font-size: 14, ..accent-fill, "μ"),
  _node(x, y, hot: true),
)

#let tensor-states = (
  open: (
    eq: { el("i", "A"); el("sup", "αμ"); " "; el("i", "B"); el("sub", "μβ") },
    art: (
      svg-el("path", d: "M16 33h18M126 33h18"),
      svg-el("path", d: "M62 33h36", ..accent-stroke),
      svg-el("rect", x: 34, y: 19, width: 28, height: 28),
      svg-el("rect", x: 98, y: 19, width: 28, height: 28),
      _centred(48, "A"),
      _centred(112, "B"),
      _index(23, 27, "α"),
      _index(137, 27, "β"),
      _mu-hit(80, 33, "Contract index μ", glyph: (80, 22), hit: (68, 8, 24, 37)),
    ),
  ),
  ab: (
    eq: { el("i", "C"); el("sup", "α"); el("sub", "β"); " = "; el("i", "A"); el("sup", "αμ"); " "; el("i", "B"); el("sub", "μβ") },
    art: (
      svg-el("path", d: "M16 33h36M108 33h36"),
      _press(
        "Undo the contraction",
        svg-el("rect", x: 52, y: 19, width: 56, height: 28, ..accent-stroke),
        _centred(80, "AB", paint: accent-fill),
      ),
      _index(32, 27, "α"),
      _index(128, 27, "β"),
    ),
  ),
  metric: (
    eq: { el("i", "g"); el("sup", "μ"); el("sub", "μ") },
    art: (
      svg-el("path", stroke-linejoin: "miter", d: "M80 19V9h34v48H80V47", ..accent-stroke),
      svg-el("rect", x: 66, y: 19, width: 28, height: 28),
      _centred(80, "g"),
      _mu-hit(114, 33, "Take the trace over μ", glyph: (127, 38), hit: (102, 22, 36, 23)),
    ),
  ),
  dim: (
    eq: { el("i", "g"); el("sup", "μ"); el("sub", "μ"); " = "; el("i", "D"); " = 4 − 2"; el("i", "ε") },
    art: (
      _press(
        "Show the metric trace again",
        svg-el("rect", x: 66, y: 19, width: 28, height: 28, ..teal-stroke),
        _centred(80, "D", paint: teal-fill),
      ),
    ),
  ),
)

#let tensor-plate = {
  group(class: "tensor-stage", attrs: (
    data-tensor-stage: "",
    data-state: "open",
    aria-live: "polite",
  ))[
    #for (state, frame) in tensor-states {
      let attrs = (data-tensor-frame: state)
      if state != "open" { attrs.insert("hidden", "") }
      group(class: "tensor-frame", attrs: attrs, {
        sketch(attrs: (role: "group", aria-label: "Tensor network"), ..frame.art)
        el("p", class: "tensor-eq", attrs: (data-tensor-eq: ""), frame.eq)
      })
    }
  ]
  group(class: "contract-controls", attrs: (role: "group", aria-label: "Contraction"), {
    el("button", class: "contract-btn", attrs: (
      type: "button",
      data-contract-mode: "ab",
      aria-pressed: "false",
    ))[Contract μ]
    el("button", class: "contract-btn", attrs: (
      type: "button",
      data-contract-mode: "metric",
      aria-pressed: "false",
    ), { "g"; el("sup", "μ"); el("sub", "μ"); " → D" })
  })
}

// Perturbative order and schematic per workflow topic id.
#let topic-plates = (
  models: (order: 0, art: topic-sketches.models),
  diagrams: (order: 1, art: topic-sketches.diagrams),
  tensors: (order: 1, art: tensor-plate),
  integrals: (order: 3, art: topic-sketches.integrals),
  graphs: (order: 2, art: topic-sketches.graphs),
  calculations: (order: 2, art: topic-sketches.calculations),
)

// One borderless atlas plate. `libraries` are (title, href) dictionaries
// matched against the package strip's data-pkg names.
#let topic-card(topic, index, libraries, art-href: none, body) = {
  let plate = topic-plates.at(topic.id)
  let names = libraries.map(lib => if type(lib) == dictionary { lib.title } else { lib })
  let art = if art-href != none {
    el("a", class: "plate-art-link", attrs: (
      href: art-href,
      aria-label: topic.title + " — " + topic.guide.label,
    ), plate.art)
  } else {
    plate.art
  }
  panel(class: "portal-topic-card plate-card", id: topic.id, attrs: (
    data-pkgs: names.join(" "),
    data-topic-idx: str(index),
  ))[
    #group(class: "plate-top")[#loop-glyph(plate.order)]
    #group(class: "plate-art")[#art]
    #body
    #group(class: "plate-tags", {
      for library in libraries {
        if type(library) == dictionary {
          el("a", class: "plate-tag", attrs: (href: library.href, data-pkg-tag: library.title), library.title)
        } else {
          el("span", class: "plate-tag", attrs: (data-pkg-tag: library), library)
        }
      }
    })
  ]
}
#let topic-links(title, body) = navigation(title, class: "portal-topic-links plate-links", body)
#let topic-section(body) = region(
  class: "portal-section portal-topics",
  id: "topics",
  labelled-by: "topics-title",
  body,
)
#let topic-heading(body) = el("header", class: "portal-topic-heading", body)
#let topic-grid(body) = group(class: "portal-topic-grid portal-atlas", body)

#let examples-section(body) = region(
  class: "portal-section portal-examples",
  id: "examples",
  labelled-by: "examples-title",
  body,
)
#let example-row(href, runtime, body) = el("a", class: "portal-example", attrs: (
  href: href,
  "data-runtime": runtime,
), body)
#let example-runtime(body) = el("span", class: "portal-example-runtime", body)
#let project-grid(body) = group(class: "portal-project-grid", body)
#let project-card(product, body) = panel(
  class: "portal-project-card",
  attrs: ("data-product": product),
  body,
)
#let project-summary(body) = styled-paragraph("portal-project-summary", body)
#let package-list(title, packages) = el("div", class: "portal-packages", attrs: (
  "aria-label": title + " crates and modules",
))[
  #el("span", class: "portal-packages-label")[Crates & modules]
  #for package in packages {
    if type(package) == dictionary {
      el("a", class: "portal-package", attrs: (href: package.href))[#package.name]
    } else {
      el("span", class: "portal-package")[#package]
    }
  }
]
#let project-links(title, body) = navigation(
  title + " documentation",
  class: "portal-card-links",
  body,
)
// The animated tour mounts itself into the data-showcase host once site.js has loaded the
// showcase assets; without JavaScript the whole section stays hidden.
#let tour-section(body) = region(
  class: "portal-section portal-showcase",
  id: "tour",
  labelled-by: "tour-title",
  body,
)
#let tour-frame(label, soundtrack) = group(class: "portal-showcase-frame")[
  #group(attrs: (
    "data-showcase": "",
    "data-poster": "5.6",
    "data-soundtrack": soundtrack,
    role: "region",
    "aria-label": label,
  ))[]
]
#let tour-credit(body) = styled-paragraph("portal-showcase-credit", body)
#let funding-note(href, title-id: "funding-title", about: false, body) = el(
  "aside",
  class: "portal-funding" + if about { " about-funding" } else { "" },
  attrs: ("aria-labelledby": title-id) + if about { (:) } else { (id: "funding") },
)[
  #group(class: "portal-funding-copy")[#body]
  #el("a", class: "portal-text-link", attrs: (href: href))[
    Funding record #arrow()
  ]
]

#let about-hero(body) = page-hero(class: "about-page-hero", body)
#let about-origin(body) = region(class: "about-origin", body)
#let about-intro(body) = group(class: "about-intro", body)
#let about-origin-copy(body) = group(class: "about-origin-copy", body)
#let equation-aside(class, illustration, formula-light, formula-dark, note: none) = el(
  "aside",
  class: class,
  attrs: ("aria-label": "Schematic Local Unitarity cross-section"),
)[
  #illustration
  #equation-formula(formula-light, formula-dark)
  #if note != none { el("small", note) }
]
#let about-equation(graph-light, graph-dark, formula-light, formula-dark, note: none) = equation-aside(
  "about-equation",
  group(class: "about-equation-illustration")[
    #void("img", class: "about-equation-graph portal-graph-theme-light", attrs: (
      src: graph-light,
      alt: "",
    ))
    #void("img", class: "about-equation-graph portal-graph-theme-dark", attrs: (
      src: graph-dark,
      alt: "",
    ))
  ],
  formula-light,
  formula-dark,
  note: note,
)
// The compact research section on the landing page carries the equation alone.
#let research-equation(formula-light, formula-dark, note: none, href: none) = el(
  "aside",
  class: "about-equation research-equation",
  attrs: ("aria-label": "Schematic Local Unitarity cross-section"),
)[
  #if href != none {
    el("a", class: "research-equation-link", attrs: (
      href: href,
      aria-label: "Explore how Local Unitarity works",
    ), equation-formula(formula-light, formula-dark))
  } else {
    equation-formula(formula-light, formula-dark)
  }
  #if note != none { el("small", note) }
]
#let about-pillars(body) = region(
  class: "about-pillars",
  labelled-by: "about-pillars-title",
  body,
)
#let about-affiliations(body) = region(
  class: "about-affiliations",
  labelled-by: "about-affiliations-title",
  body,
)
#let section-header(body) = el("header", body)
#let pillar-grid(body) = group(body)
#let affiliation-grid(body) = group(body)
#let about-pillar(pillar) = panel(class: "about-pillar")[
  == #pillar.title

  #pillar.summary
]
#let about-affiliation(affiliation) = el("a", class: "about-affiliation", attrs: (
  href: affiliation.url,
))[
  #el("span")[#affiliation.location]
  #el("strong")[#affiliation.name]
  #el("p")[#affiliation.summary]
  #el("b", attrs: ("aria-hidden": "true"))[↗]
]
#let about-next(body) = region(class: "about-next", body)

#let person-portrait(person) = if "portrait" in person {
  void("img", class: "people-card-portrait", attrs: (
    src: "../assets/people/" + person.portrait,
    alt: "",
    width: "720",
    height: "720",
    loading: "lazy",
  ))
} else {
  el("span", class: "people-card-initials", attrs: ("aria-hidden": "true"))[
    #person.initials
  ]
}
#let person-role(role) = {
  let parts = role.split(" · ")
  if parts.len() >= 2 {
    styled-paragraph("people-role", parts.at(0))
    styled-paragraph("people-affiliation", parts.slice(1).join(" · "))
  } else {
    styled-paragraph("people-role", role)
  }
}
#let person-card(person, body) = {
  let portrait = person-portrait(person)
  let linked-portrait = if person.id != "nic-fink" and "url" in person {
    el("a", class: "people-card-portrait-link", attrs: (
      href: person.url,
      tabindex: "-1",
      aria-hidden: "true",
    ), portrait)
  } else {
    portrait
  }
  panel(class: "people-card", id: person.id)[
    #linked-portrait
    #group(class: "people-card-copy")[#body]
  ]
}
#let people-grid(body) = region(class: "people-page-grid", body)
#let past-collaborators(body) = region(
  class: "past-collaborators",
  labelled-by: "past-collaborators",
)[
  #anchored-heading(2, "past-collaborators")[Past collaborators]
  #el("ul", class: "past-collaborators-list", body)
]
#let past-collaborator-row(person, body) = el("li", class: "past-collaborator", attrs: (id: person.id), body)

#let talks-hero(body) = page-hero(class: "talks-page-hero portal-page-hero-compact", body)
#let talk-byline(body) = styled-paragraph("talk-byline", body)
#let talk-card(id, datetime, date, year, body) = panel(class: "talk-card", id: id, attrs: ("data-talk": "", "data-year": year))[
  #group(class: "talk-card-date")[
    #el("time", attrs: (datetime: datetime))[#date]
  ]
  #group(class: "talk-card-copy")[#body]
]
#let talk-timeline(body) = group(class: "talk-timeline", body)
#let talk-year(year, body) = region(
  class: "talk-year",
  labelled-by: "talk-year-" + year,
)[
  #anchored-heading(2, "talk-year-" + year)[#year]
  #group[#body]
]

#let publication-record(publication, body) = panel(class: "publication-card", attrs: (
  "data-publication": "",
  "data-title": publication.title,
  "data-arxiv": publication.at("arxiv", default: ""),
  "data-people": publication.people.join(" "),
  "data-year": str(publication.year),
  "data-date": publication.date,
  "data-types": publication.types.join("|"),
  "data-citations": str(publication.citations),
), body)
#let publication-metadata(publication, venue) = group(class: "publication-card-meta")[
  #el("time", attrs: (datetime: publication.date))[#str(publication.year)]
  #if venue != none { el("span")[#venue] }
  #el("span")[#str(publication.citations) #if publication.citations == 1 { [citation] } else { [citations] }]
]
#let publication-authors(body) = styled-paragraph("publication-authors", body)
#let publication-provenance(body) = styled-paragraph("publication-provenance", body)
// Native fields retain associated labels inside a shared inset frame.
#let record-field(label, body, quiet: false) = el("label", class: "record-field" + if quiet { " record-field-quiet" } else { "" })[
  #el("span", class: "record-field-label")[#label]
  #group(class: "record-field-control")[#body]
]
#let talk-filters(years, count) = el("form", class: "record-filters talk-filters", attrs: ("data-talk-filters": "", "aria-label": "Filter talks"), {
  record-field("Search talks", quiet: true)[
    #void("input", attrs: (type: "search", "aria-label": "Search talks", "data-talk-search": "", placeholder: "Title, speaker or event"))
  ]
  record-field("Year", quiet: true)[
    #el("select", attrs: ("data-talk-year": "", "aria-label": "Year"))[
      #el("option", attrs: (value: ""))[All years]
      #for year in years { el("option", attrs: (value: year))[#year] }
    ]
  ]
  el("output", attrs: ("data-talk-count": "", "aria-live": "polite"))[#str(count) talks]
  // Scripts reveal reset once a filter differs from its default.
  el("button", class: "record-reset", attrs: (type: "reset", hidden: ""))[Reset filters]
})
#let publication-filters(authors, years, kinds, kind-label, count) = el(
  "form",
  class: "record-filters publication-filters",
  attrs: ("data-publication-filters": "", "aria-label": "Filter publications"),
  {
    // Join controls in code so markup whitespace cannot become extra grid items.
    record-field("Search publications", quiet: true, void("input", attrs: (
      type: "search",
      "aria-label": "Search publications",
      "data-publication-search": "",
      placeholder: "Title, author or arXiv ID",
    )))
    record-field("Author", quiet: true, el("select", attrs: ("data-publication-author": "", "aria-label": "Author"))[
      #el("option", attrs: (value: ""))[All authors]
      #for author in authors { el("option", attrs: (value: author.id))[#author.name] }
    ])
    record-field("Year", quiet: true, el("select", attrs: ("data-publication-year": "", "aria-label": "Year"))[
      #el("option", attrs: (value: ""))[All years]
      #for year in years { el("option", attrs: (value: str(year)))[#str(year)] }
    ])
    record-field("Type", quiet: true, el("select", attrs: ("data-publication-type": "", "aria-label": "Type"))[
      #el("option", attrs: (value: ""))[All types]
      #for kind in kinds { el("option", attrs: (value: kind))[#kind-label(kind)] }
    ])
    record-field("Sort", quiet: true, el("select", attrs: ("data-publication-sort": "", "aria-label": "Sort"))[
      #el("option", attrs: (value: "newest"))[Newest first]
      #el("option", attrs: (value: "cited"))[Most cited first]
    ])
    el("output", attrs: (
      "data-publication-count": "",
      "aria-live": "polite",
    ))[#str(count) publications]
    // Scripts reveal reset once a filter or sort differs from its default.
    el("button", class: "record-reset", attrs: (type: "reset", hidden: ""))[Reset filters]
  },
)
#let publication-list(body) = region(
  class: "publication-list",
  attrs: ("data-publication-list": ""),
  body,
)
#let publication-no-script(body) = el("noscript")[
  #styled-paragraph("portal-page-note", body)
]

#let nav-attrs(href, item, active) = if item == active {
  (href: href, "aria-current": "page")
} else {
  (href: href)
}

// Theme variants are decorative inside the single named brand link.
#let brand-art(root: "") = [
  #for theme in ("light", "dark") {
    void("img", class: "site-brand-logo site-brand-logo-" + theme + " portal-graph-theme-" + theme, attrs: (
      src: root + "assets/alphalooplogo-" + theme + ".svg",
      alt: "",
      "aria-hidden": "true",
    ))
  }
]

#let portal-header(root: "", home: "", active: none) = el(
  "header",
  class: "portal-header",
)[
  #el("a", class: "portal-brand", attrs: (href: home, "aria-label": "αLoop home"))[
    #brand-art(root: root)
  ]
  #el("nav", class: "portal-nav", attrs: (id: "portal-navigation", "aria-label": "Primary"))[
    #el("a", attrs: nav-attrs(root + "libraries/", "libraries", active))[Documentation]
    #el("a", attrs: (href: "https://alphal00p.github.io/gammabench/ci-history/"))[Benchmarks]
    #el("a", attrs: nav-attrs(root + "about/", "about", active))[About]
    #el("a", attrs: nav-attrs(root + "people/", "people", active))[People]
    #el("a", attrs: nav-attrs(root + "talks/", "talks", active))[Talks]
    #el("a", attrs: nav-attrs(root + "publications/", "publications", active))[Publications]
  ]
  #el("div", class: "portal-header-actions", {
    el("button", class: "portal-search-button", attrs: (
      type: "button", "data-search-open": "",
      "aria-label": "Search all documentation", title: "Search (⌘/Ctrl+K)",
    ))[#el("span", class: "header-search-icon", attrs: ("aria-hidden": "true"))[]]
    el("button", class: "portal-theme-button", attrs: (
      type: "button",
      "data-theme-toggle": "",
      "aria-label": "Toggle color theme", title: "Change theme",
    ))[#el("span", attrs: ("aria-hidden": "true"))[◐]]
    el("button", class: "portal-menu-button", attrs: (
      type: "button", "data-portal-menu-toggle": "",
      "aria-controls": "portal-navigation", "aria-expanded": "false",
      "aria-label": "Open navigation", title: "Navigation",
    ))[#el("span", attrs: ("aria-hidden": "true"))[☰]]

  })
]

#let portal-footer(root: "") = el("footer", class: "portal-footer")[
  #el("nav", attrs: ("aria-label": "Footer"))[
    #el("a", attrs: (href: root + "developers/"))[Developers]
    #el("a", attrs: (href: "https://github.com/alphal00p/gammaloop"))[Source]
  ]
]

#let search-dialog = el("dialog", class: "search-dialog", attrs: (
  "data-search-dialog": "",
  "aria-label": "Search documentation",
))[
  #el("form", class: "search-form", attrs: (method: "dialog"))[
    #void("input", class: "search-input", attrs: (
      type: "search",
      "data-search-input": "",
      placeholder: "Search manuals and notes",
      "aria-label": "Search all documentation",
    ))
    #el("button", class: "header-button", attrs: (type: "button", "data-search-close": ""))[Close]
  ]
  #el("ul", class: "search-results", attrs: (
    "data-search-results": "",
  ))[]
]

#let portal-document(
  title,
  description,
  body,
  root: "../",
  home: "../",
  active: none,
  landing: false,
) = el("html", attrs: (lang: "en"))[
  #el("head")[
    #void("meta", attrs: (charset: "utf-8"))
    #void("meta", attrs: (
      name: "viewport",
      content: "width=device-width,initial-scale=1",
    ))
    #void("meta", attrs: (name: "description", content: description))
    #void("meta", attrs: (name: "theme-color", content: "#ffffff"))
    #void("link", attrs: (
      rel: "icon",
      type: "image/svg+xml",
      href: root + "assets/alphalooplogo-light.svg",
    ))
    #void("link", attrs: (
      rel: "icon",
      type: "image/svg+xml",
      href: root + "assets/alphalooplogo-dark.svg",
      media: "(prefers-color-scheme: dark)",
    ))
    #el("title")[#if landing { [αLoop · #title] } else { [#title · αLoop] }]
    #el("script")[#("document.documentElement.classList.add(\"js\")")]
    #if active == "about" {
      void("link", attrs: (
        rel: "preload", "as": "font", type: "font/woff2", crossorigin: "anonymous",
        href: root + "assets/fonts/Inter-Variable.woff2",
      ))
    }
    #void("link", attrs: (rel: "stylesheet", href: root + "assets/site.css"))
    #el("script", attrs: (defer: "", src: root + "assets/site.js"))[]
  ]
  #el(
    "body",
    class: if landing { "portal-body" } else { "portal-body portal-subpage-body" },
    attrs: ("data-search-index": root + "search-index.json", "data-search-root": root),
  )[
    #el("a", class: "skip-link", attrs: (href: "#main-content"))[Skip to content]
    #portal-header(root: root, home: if landing { "./" } else { home }, active: active)
    #el(
      "main",
      class: if landing { "portal-main portal-landing" } else { "portal-main portal-subpage-main" },
      attrs: (id: "main-content"),
    )[
      // Typst reserves one HTML heading level for document metadata. The portal
      // supplies its own <title>, so preserve the levels authors write (`=` is
      // h1, `==` is h2, and so on).
      #show heading: it => html.elem("h" + str(it.level), it.body)
      #body
    ]
    #portal-footer(root: root)
    #search-dialog
  ]
]
