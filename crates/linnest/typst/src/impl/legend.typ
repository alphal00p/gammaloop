// Internal data-driven visual-vocabulary / legend implementation. Public users
// should import `legend.typ`.

#import "@preview/cetz:0.5.1" as cetz
#import "../curve.typ" as curve-api
#import "../draw.typ" as draw-api
#import "../graph.typ" as graph-api
#import "../layout.typ" as layout-api
#import "overlays.typ" as overlays-impl

#let swatch(
  body,
  width: 2.0,
  height: 0.58,
  length: 4.2mm,
  baseline: 22%,
) = box(
  baseline: baseline,
  cetz.canvas(length: length, {
    cetz.draw.rect((-width, -height), (width, height), stroke: none, fill: none)
    body
  }),
)

#let edge-swatch(
  edge-style: auto,
  source-style: auto,
  sink-style: auto,
  edge-data: (:),
  orientation: "default",
  unit: 1.0,
  length: 1.44,
  padding: 0.08,
  baseline: 22%,
  identity-targets: false,
  draw-after: none,
) = {
  let half = length / 2
  let clean-data = edge-data
  let resolved-orientation = orientation
  if "orientation" in clean-data {
    resolved-orientation = clean-data.remove("orientation")
  }
  let g = graph-api.build({
    graph-api.node(<a>, pos: graph-api.pos(x: graph-api.pin(-half), y: graph-api.pin(0)))
    graph-api.node(<b>, pos: graph-api.pos(x: graph-api.pin(half), y: graph-api.pin(0)))
    graph-api.edge(
      <e>,
      graph-api.source(<a>),
      graph-api.sink(<b>),
      orientation: resolved-orientation,
      ..clean-data,
    )
  })
  let styled = graph-api.style(
    g,
    unit: unit,
    node-label: none,
    node-style: _ => (radius: 0, fill: none, stroke: none),
    edge-label: none,
  )
  let solved = layout-api.layout(styled, steps: 0, epochs: 0)
  let draw-args = (
    padding: padding,
    identity-targets: identity-targets,
    draw-after: draw-after,
  )
  if edge-style != auto {
    draw-args.insert("edge-style", edge-style)
  }
  if source-style != auto {
    draw-args.insert("source-style", source-style)
  }
  if sink-style != auto {
    draw-args.insert("sink-style", sink-style)
  }
  box(baseline: baseline, draw-api.draw(solved, ..draw-args))
}

#let under-crossing-swatch(
  color: rgb("#18181b"),
  thickness: 0.95pt,
  gap: 0.52,
  width: 1.25,
  height: 0.58,
  length: 4.2mm,
) = swatch(width: width, height: height, length: length, {
  let u = curve-api.line((-0.9, -0.42), (0.9, 0.42))
  let o = curve-api.line((-0.9, 0.42), (0.9, -0.42))
  let stroke = (paint: color, thickness: thickness, cap: "round")
  overlays-impl.under-path(u, o, gap: gap, stroke: stroke)
  curve-api.to-cetz(o, stroke: stroke)
})

#let _render-section(section, accent, header-size) = {
  let col-count = section.at("columns", default: 1)
  let row-gutter = section.at("row-gutter", default: 4.2pt)
  let col-gutter = section.at("column-gutter", default: 5.5pt)
  let label-track = if section.at("width", default: 1fr) == auto { auto } else { 1fr }
  let body-blocks = ()

  if section.at("title", default: none) != none {
    body-blocks.push(text(weight: "bold", size: header-size, fill: accent)[#section.title])
    body-blocks.push(v(3.5pt))
  }

  let render-items(items, cols, cg, rg) = {
    let cells = ()
    for item in items {
      cells.push(item.at(0))
      cells.push(item.at(1))
    }
    grid(
      columns: (auto, label-track) * cols,
      column-gutter: cg,
      row-gutter: rg,
      align: left + horizon,
      ..cells,
    )
  }

  if "blocks" in section {
    for (idx, blk) in section.blocks.enumerate() {
      if idx > 0 {
        body-blocks.push(v(blk.at("gap-above", default: 3.5pt)))
      }
      body-blocks.push(render-items(
        blk.items,
        blk.at("columns", default: col-count),
        blk.at("column-gutter", default: col-gutter),
        blk.at("row-gutter", default: row-gutter),
      ))
    }
  } else {
    body-blocks.push(render-items(
      section.at("items", default: ()),
      col-count,
      col-gutter,
      row-gutter,
    ))
  }

  stack(dir: ttb, spacing: 0pt, ..body-blocks)
}

#let key(
  sections,
  title: [Visual Vocabulary],
  accent: rgb("#1b4965"),
  text-color: rgb("#18181b"),
  font-size: 7.5pt,
  title-size: 8.6pt,
  header-size: 7.6pt,
  column-gutter: 7pt,
  divider-height: auto,
  above: 6pt,
  below: 10pt,
) = {
  let col-specs = ()
  let col-cells = ()
  let align-specs = ()
  let use-native-vline = divider-height == auto

  for (i, sec) in sections.enumerate() {
    if i > 0 {
      if use-native-vline {
        col-cells.push(grid.vline(stroke: 0.4pt + luma(228)))
      } else {
        col-specs.push(auto)
        align-specs.push(center + horizon)
        col-cells.push(line(
          start: (0pt, 0pt),
          end: (0pt, divider-height),
          stroke: 0.4pt + luma(228),
        ))
      }
    }
    col-specs.push(sec.at("width", default: 1fr))
    align-specs.push(left + top)
    col-cells.push(_render-section(sec, accent, header-size))
  }

  let header-items = if title == none {
    ()
  } else {
    (
      align(left, text(weight: "bold", fill: accent, size: title-size)[#title]),
      line(length: 100%, stroke: 0.4pt + luma(222)),
    )
  }

  block(
    width: 100%,
    above: above,
    below: below,
    inset: (x: 2pt, y: 7pt),
    stroke: (
      top: 0.65pt + accent.transparentize(40%),
      bottom: 0.55pt + luma(205),
    ),
    stack(
      dir: ttb,
      spacing: 6pt,
      ..header-items,
      {
        set text(size: font-size, fill: text-color)
        set par(justify: false, leading: 0.45em)
        grid(
          columns: col-specs,
          column-gutter: if use-native-vline { column-gutter * 2 } else { column-gutter },
          row-gutter: 4pt,
          align: align-specs,
          ..col-cells,
        )
      },
    ),
  )
}
