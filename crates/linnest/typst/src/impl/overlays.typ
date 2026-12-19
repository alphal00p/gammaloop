// Internal topological/cut overlay implementation. Public users should import
// `overlays.typ`.

#import "@preview/cetz:0.5.1" as cetz
#import "../curve.typ" as curve-api
#import "../graph.typ" as graph-api

#let _point-xy(p) = if type(p) == array { (p.at(0), p.at(1)) } else { (p.x, p.y) }

#let _node-pos(solved-graph, name) = {
  let matched = graph-api.nodes(solved-graph).find(n => (
    n.name == name or n.node == name or str(n.node) == str(name)
  ))
  if matched == none {
    panic("overlays: unknown node `" + repr(name) + "`")
  }
  (matched.pos.x, matched.pos.y)
}

#let puncture(
  x,
  y,
  radius: 3.6pt,
  color: rgb("#dc2626"),
  fill: white,
  thickness: 1.0pt,
) = cetz.draw.get-ctx(ctx => {
  let r = radius / ctx.length
  let d = r / calc.sqrt(2)
  let stroke = (paint: color, thickness: thickness, cap: "round")
  cetz.draw.circle((x, y), radius: r, fill: fill, stroke: stroke)
  cetz.draw.line((x - d, y - d), (x + d, y + d), stroke: stroke)
  cetz.draw.line((x - d, y + d), (x + d, y - d), stroke: stroke)
})

#let cut-flag(
  tip,
  dir,
  color: rgb("#dc2626"),
  side: 1,
  scale: 1.0,
  hoist: 4.2pt,
  fly: 5.4pt,
  thickness: 1.0pt,
) = cetz.draw.get-ctx(ctx => {
  let (tx, ty) = _point-xy(tip)
  let (vx, vy) = _point-xy(dir)
  let norm = calc.sqrt(vx * vx + vy * vy)
  let dx = if norm == 0 { 0.0 } else { vx / norm }
  let dy = if norm == 0 { 1.0 } else { vy / norm }
  let nx = side * dy
  let ny = -side * dx
  let px(u, v) = (
    tx + (u * dx + v * nx) * scale / ctx.length,
    ty + (u * dy + v * ny) * scale / ctx.length,
  )
  let u0 = -0.9pt
  let u1 = u0 - hoist
  let um = (u0 + u1) / 2
  cetz.draw.line(
    px(u1 - 1.3pt, 0pt),
    px(0pt, 0pt),
    stroke: (paint: color, thickness: thickness, cap: "round"),
  )
  cetz.draw.line(
    px(u0, 0pt),
    px(um, fly),
    px(u1, 0pt),
    close: true,
    fill: color.transparentize(12%),
    stroke: (paint: color, thickness: 0.55pt, join: "round"),
  )
})

#let rooted-cut-ray(
  x,
  y,
  angle: 90deg,
  length: 1.5,
  color: rgb("#dc2626"),
  puncture-color: auto,
  dash: none,
  thickness: 1.05pt,
  side: 1,
  flag-scale: 1.0,
  puncture-radius: 3.6pt,
  show-puncture: true,
) = cetz.draw.get-ctx(ctx => {
  let pcol = if puncture-color == auto { color } else { puncture-color }
  let r = if show-puncture { puncture-radius / ctx.length } else { 0.0 }
  let dx = calc.cos(angle)
  let dy = calc.sin(angle)
  let tip = (x + (r + length) * dx, y + (r + length) * dy)
  let stroke = (paint: color, thickness: thickness, cap: "round")
  if dash != none {
    stroke.dash = dash
  }
  cetz.draw.line((x + r * dx, y + r * dy), tip, stroke: stroke)
  cut-flag(tip, (dx, dy), color: color, side: side, scale: flag-scale, thickness: thickness)
  if show-puncture {
    puncture(x, y, radius: puncture-radius, color: pcol, thickness: thickness)
  }
})

#let under-path(
  under,
  over,
  gap: 0.24,
  accuracy: 0.001,
  ..style,
) = {
  let total = curve-api.length(under, accuracy: accuracy)
  let hits = curve-api
    .intersections(under, over, accuracy: accuracy)
    .map(hit => hit.at("distance-a"))
    .sorted()
  let cursor = 0.0
  let spans = ()
  for center in hits {
    let cut-start = calc.max(cursor, calc.min(total, center - gap / 2))
    if cut-start > cursor + 1e-4 {
      spans.push((cursor, cut-start))
    }
    cursor = calc.max(cursor, calc.min(total, center + gap / 2))
  }
  if cursor + 1e-4 < total {
    spans.push((cursor, total))
  }
  for (s, e) in spans {
    let seg = curve-api.trim(
      under,
      start-outset: s,
      end-outset: calc.max(0.0, total - e),
      accuracy: accuracy,
    )
    curve-api.to-cetz(seg, ..style)
  }
}

#let rounded-hull(pts, radius, steps: 10) = {
  let norm-pts = pts.map(_point-xy)
  if norm-pts.len() == 0 {
    return ()
  }
  if norm-pts.len() == 1 {
    let (x, y) = norm-pts.at(0)
    let count = calc.max(12, steps * 4)
    return range(count).map(i => (
      x + radius * calc.cos(i * 360deg / count),
      y + radius * calc.sin(i * 360deg / count),
    ))
  }
  let cx = norm-pts.map(p => p.at(0)).sum() / norm-pts.len()
  let cy = norm-pts.map(p => p.at(1)).sum() / norm-pts.len()
  let ps = norm-pts.sorted(key: p => calc.atan2(p.at(0) - cx, p.at(1) - cy).deg())
  let n = ps.len()
  let out = ()
  for i in range(n) {
    let a = ps.at(calc.rem(i - 1 + n, n))
    let p = ps.at(i)
    let b = ps.at(calc.rem(i + 1, n))
    let ang-in = calc.atan2(p.at(1) - a.at(1), -(p.at(0) - a.at(0)))
    let ang-out = calc.atan2(b.at(1) - p.at(1), -(b.at(0) - p.at(0)))
    let d = ang-out - ang-in
    if d < 0deg {
      d += 360deg
    }
    if d > 359deg {
      d = 180deg
    }
    for s in range(steps + 1) {
      let th = ang-in + d * s / steps
      out.push((p.at(0) + radius * calc.cos(th), p.at(1) + radius * calc.sin(th)))
    }
  }
  out
}

#let vertex-hull(
  solved-graph,
  names,
  radius: 0.6,
  color: rgb("#475569"),
  fill-alpha: 90%,
  dash: "dotted",
  thickness: 0.85pt,
  layer: -1,
) = {
  let pts = names.map(nm => _node-pos(solved-graph, nm))
  let contour = rounded-hull(pts, radius)
  if contour.len() == 0 {
    return
  }
  let stroke = (paint: color, thickness: thickness, cap: "round", join: "round")
  if dash != none {
    stroke.dash = dash
  }
  cetz.draw.on-layer(layer, cetz.draw.line(
    ..contour,
    close: true,
    fill: if fill-alpha == none { none } else { color.transparentize(fill-alpha) },
    stroke: stroke,
  ))
}

#let seam-cuts(
  solved-graph,
  bounds,
  color: rgb("#2563eb"),
  thickness: 0.9pt,
  pad-y: 0.9,
  height: auto,
  flags: true,
  flag-side: 1,
  flag-scale: 0.78,
  sides: ("left", "right"),
) = {
  let endpoints = graph-api.boundaries(solved-graph)
  let ys = endpoints.map(b => b.pos.y)
  let cy = if ys.len() == 0 {
    (bounds.top + bounds.bottom) / 2
  } else {
    (calc.min(..ys) + calc.max(..ys)) / 2
  }
  let y-top = if height == auto { bounds.top + pad-y } else { cy + height / 2 }
  let y-bot = if height == auto { bounds.bottom - pad-y } else { cy - height / 2 }
  for side in sides {
    let sxs = endpoints.filter(b => b.side == side).map(b => b.pos.x)
    if sxs.len() > 0 {
      let x = sxs.first()
      cetz.draw.line(
        (x, y-bot),
        (x, y-top),
        stroke: (paint: color.transparentize(30%), thickness: thickness, cap: "round"),
      )
      if flags {
        cut-flag((x, y-top), (0, 1), color: color, side: flag-side, scale: flag-scale, thickness: thickness)
      }
    }
  }
}

#let endpoint-clusters(
  solved-graph,
  fills: (:),
  pad-x: 0.5,
  pad-y: 0.42,
  radius: 0.25,
  layer: -1,
) = {
  if fills.len() == 0 {
    return
  }
  let edges = graph-api.edges(solved-graph)
  let endpoints = graph-api
    .boundaries(solved-graph)
    .filter(b => type(b.data) == dictionary and "crossings" in b.data)
    .map(b => b + (group: b.data.crossings.at(b.crossing).group))
  endpoints += edges
    .filter(e => (
      e.boundary == none
        and (e.source == none or e.sink == none)
        and type(e.data) == dictionary
        and "group" in e.data
        and "side" in e.data
    ))
    .map(e => (group: e.data.group, side: e.data.side, pos: e.pos))
  cetz.draw.on-layer(layer, {
    for (group-key, fill) in fills {
      for side in ("left", "right") {
        let pts = endpoints
          .filter(b => b.side == side and (
            if type(b.group) == array { group-key in b.group } else { b.group == group-key }
          ))
          .map(b => b.pos)
        if pts.len() > 0 {
          let xs = pts.map(p => p.x)
          let ys = pts.map(p => p.y)
          cetz.draw.rect(
            (calc.min(..xs) - pad-x, calc.min(..ys) - pad-y),
            (calc.max(..xs) + pad-x, calc.max(..ys) + pad-y),
            radius: radius,
            fill: fill,
            stroke: none,
          )
        }
      }
    }
  })
}
