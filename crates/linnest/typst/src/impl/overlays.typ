// Internal topological/cut overlay implementation. Public users should import
// `overlays.typ`.

#import "@preview/cetz:0.5.1" as cetz
#import "../curve.typ" as curve-api
#import "../draw.typ" as draw-api
#import "../graph.typ" as graph-api
#import "draw.typ": _is-glued-seam

#let _plugin = plugin("../../linnest.wasm")

#let _point-xy(p) = if type(p) == array { (p.at(0), p.at(1)) } else { (p.x, p.y) }

#let _name-matches(record-name, target) = {
  if record-name == none {
    false
  } else if type(target) == label or type(target) == str {
    str(record-name) == str(target)
  } else {
    record-name == target
  }
}

#let _find-node(nodes, ref) = {
  let matched = if type(ref) == int {
    nodes.find(n => n.node == ref)
  } else {
    nodes.find(n => _name-matches(n.at("name", default: none), ref))
  }
  if matched == none {
    panic("overlays: unknown node `" + repr(ref) + "`")
  }
  matched
}

#let _strip-quotes(v) = if type(v) == str { v.trim("\"") } else { str(v) }

#let _edge-matches-ref(e, ref) = {
  if type(ref) == int {
    e.edge == ref
  } else {
    if _name-matches(e.at("name", default: none), ref) {
      return true
    }
    let stmts = e.at("statements", default: (:))
    let sname = stmts.at("name", default: none)
    if sname != none and _name-matches(_strip-quotes(sname), ref) {
      return true
    }
    let data = e.at("data", default: none)
    if type(data) == dictionary and "name" in data and _name-matches(data.name, ref) {
      return true
    }
    false
  }
}

#let _find-edge(edges, ref) = {
  let matched = edges.find(e => _edge-matches-ref(e, ref))
  if matched == none {
    // Fallback: match DOT `id=...` statement (useful after `open-initial-states` shifts `e.edge`).
    let target-id = _strip-quotes(ref)
    matched = edges.find(e => {
      let sid = e.at("statements", default: (:)).at("id", default: none)
      sid != none and _strip-quotes(sid) == target-id
    })
  }
  if matched == none {
    panic("overlays: unknown edge `" + repr(ref) + "`")
  }
  matched
}

#let puncture(
  pos,
  radius: 3.6pt,
  color: rgb("#dc2626"),
  fill: white,
  thickness: 1.0pt,
  orientation: "in",
) = cetz.draw.get-ctx(ctx => {
  assert(
    orientation in ("in", "out"),
    message: "overlays.puncture: orientation must be \"in\" or \"out\"",
  )
  let (x, y) = _point-xy(pos)
  let r = cetz.util.resolve-number(ctx, radius)
  let stroke = (paint: color, thickness: thickness, cap: "round")
  cetz.draw.circle((x, y), radius: r, fill: fill, stroke: stroke)
  if orientation == "in" {
    let d = r / calc.sqrt(2)
    cetz.draw.line((x - d, y - d), (x + d, y + d), stroke: stroke)
    cetz.draw.line((x - d, y + d), (x + d, y - d), stroke: stroke)
  } else {
    cetz.draw.circle((x, y), radius: r * 0.34, fill: color, stroke: none)
  }
})

#let counterterm(
  pos,
  scheme: "ms-bar",
  radius: 4.5pt,
  color: rgb("#e4504f"),
  fill: auto,
  thickness: 0.9pt,
) = cetz.draw.get-ctx(ctx => {
  assert(
    scheme in ("ms-bar", "on-shell", "unspecified"),
    message: "overlays.counterterm: scheme must be \"ms-bar\", \"on-shell\", or \"unspecified\"",
  )
  let (x, y) = _point-xy(pos)
  let r = cetz.util.resolve-number(ctx, radius)
  let a = r * 1.12
  let w = r * 0.34
  let raw = (
    (-w, a), (w, a), (w, w), (a, w), (a, -w), (w, -w),
    (w, -a), (-w, -a), (-w, -w), (-a, -w), (-a, w), (-w, w),
  )
  let c45 = calc.cos(45deg)
  let pts = raw.map(((px, py)) => (
    x + (px * c45 - py * c45),
    y + (px * c45 + py * c45),
  ))
  let resolved-fill = if fill != auto {
    fill
  } else if scheme == "on-shell" {
    color
  } else {
    white
  }
  let stroke = (paint: color, thickness: thickness, join: "round")
  if scheme == "unspecified" {
    stroke.dash = (1.6pt, 1.3pt)
  }
  cetz.draw.line(..pts, close: true, fill: resolved-fill, stroke: stroke)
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
  let u0 = -cetz.util.resolve-number(ctx, 0.9pt)
  let h = cetz.util.resolve-number(ctx, hoist)
  let f = cetz.util.resolve-number(ctx, fly)
  let collar = cetz.util.resolve-number(ctx, 1.3pt)
  let u1 = u0 - h
  let um = (u0 + u1) / 2
  let px(u, v) = (
    tx + (u * dx + v * nx) * scale,
    ty + (u * dy + v * ny) * scale,
  )
  cetz.draw.line(
    px(u1 - collar, 0.0),
    px(0.0, 0.0),
    stroke: (paint: color, thickness: thickness, cap: "round"),
  )
  cetz.draw.line(
    px(u0, 0.0),
    px(um, f),
    px(u1, 0.0),
    close: true,
    // Opaque, like the native SVG pennant, so a theme repaints it in its ink.
    fill: color,
    stroke: (paint: color, thickness: 0.55pt, join: "round"),
  )
})

#let rooted-cut-ray(
  origin,
  angle: 90deg,
  length: 1.5,
  color: rgb("#dc2626"),
  puncture-color: auto,
  dash: none,
  thickness: 1.05pt,
  side: 1,
  flag-scale: 1.0,
  puncture-radius: 3.6pt,
  orientation: auto,
  show-puncture: true,
) = cetz.draw.get-ctx(ctx => {
  let (x, y) = _point-xy(origin)
  let pcol = if puncture-color == auto { color } else { puncture-color }
  let orient = if orientation == auto {
    if side >= 0 { "in" } else { "out" }
  } else {
    orientation
  }
  // Always honor `puncture-radius` so multiple rays sharing one puncture start
  // cleanly at its rim and reach identical lengths regardless of draw order.
  let r = cetz.util.resolve-number(ctx, puncture-radius)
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
    puncture((x, y), radius: puncture-radius, color: pcol, thickness: thickness, orientation: orient)
  }
})

#let _order-cut-edges(resolved, root) = {
  if resolved.len() <= 1 {
    return resolved
  }
  let remaining = resolved
  // Start at the edge closest to the common root side (`bottom` => min y, `top` => max y).
  let best-idx = 0
  for (i, e) in remaining.enumerate() {
    let cur = remaining.at(best-idx).pos.y
    if (root == "top" and e.pos.y > cur) or (root != "top" and e.pos.y < cur) {
      best-idx = i
    }
  }
  let ordered = (remaining.at(best-idx),)
  let _ = remaining.remove(best-idx)
  while remaining.len() > 0 {
    let prev = ordered.last().pos
    let nearest = 0
    let best-d2 = 1e30
    for (i, e) in remaining.enumerate() {
      let dx = e.pos.x - prev.x
      let dy = e.pos.y - prev.y
      let d2 = dx * dx + dy * dy
      if d2 < best-d2 {
        best-d2 = d2
        nearest = i
      }
    }
    ordered.push(remaining.at(nearest))
    let _ = remaining.remove(nearest)
  }
  ordered
}

#let cut-through(
  solved-graph,
  edges,
  color: rgb("#dc2626"),
  dash: "dashed",
  thickness: 1.05pt,
  overhang: 0.72,
  root: "bottom",
  order: "auto",
  side: auto,
  flag: true,
  flag-scale: 0.88,
  show-puncture: true,
  puncture-color: auto,
  puncture-radius: 3.6pt,
  orientation: auto,
  reverse: false,
) = {
  if edges.len() == 0 {
    return
  }
  let all-edges = graph-api.edges(solved-graph)
  let all-nodes = graph-api.nodes(solved-graph)
  let resolved = edges.map(ref => _find-edge(all-edges, ref))
  let single-tangent = if resolved.len() == 1 {
    let e = resolved.first()
    if e.source != none and e.sink != none {
      let a = all-nodes.at(e.source.node).pos
      let b = all-nodes.at(e.sink.node).pos
      (b.x - a.x, b.y - a.y)
    } else {
      none
    }
  } else {
    none
  }
  let geom = json(_plugin.overlays_cut_geometry(bytes(json.encode((
    kind: "strip",
    edge-points: resolved.enumerate().map(((i, e)) => (i, (e.pos.x, e.pos.y))),
    single-edge-tangent: single-tangent,
    root: root,
    order-auto: order == "auto",
    reverse: reverse,
    overhang: float(overhang),
    side: if side == auto { none } else { side },
    show-puncture: show-puncture,
    flag: flag,
    flag-scale: float(flag-scale),
  )))))
  if geom == none {
    return
  }
  let full-pts = geom.curve-points
  let cut-curve = if full-pts.len() == 2 {
    curve-api.line(full-pts.at(0), full-pts.at(1))
  } else {
    curve-api.hobby-spline(full-pts)
  }
  let p-origin = full-pts.first()
  let p-tip = geom.flag-tip
  let exit-dir = geom.flag-dir
  let resolved-side = geom.flag-side
  let pcol = if puncture-color == auto { color } else { puncture-color }
  let orient = if orientation == auto { geom.orientation } else { orientation }
  cetz.draw.get-ctx(ctx => {
    let stroke = (paint: color, thickness: thickness, cap: "round")
    if dash != none {
      stroke.dash = dash
    }
    let drawn-curve = if show-puncture {
      let r = cetz.util.resolve-number(ctx, puncture-radius)
      let total = curve-api.length(cut-curve)
      if r > 0 and r < total - 1e-3 {
        curve-api.trim(cut-curve, start-outset: r)
      } else {
        cut-curve
      }
    } else {
      cut-curve
    }
    curve-api.to-cetz(drawn-curve, stroke: stroke)
    if flag {
      cut-flag(p-tip, exit-dir, color: color, side: resolved-side, scale: flag-scale, thickness: thickness)
    }
    if show-puncture {
      puncture(p-origin, radius: puncture-radius, color: pcol, thickness: thickness, orientation: orient)
    }
  })
}

#let _span-style(named, idx, total) = {
  if "mark" not in named or type(named.mark) != dictionary or total <= 1 {
    return named
  }
  let m = named.mark
  let piece-mark = (:)
  for (k, v) in m {
    if k == "start" and idx != 0 { continue }
    if k == "end" and idx != total - 1 { continue }
    piece-mark.insert(k, v)
  }
  let out = named
  if "start" in piece-mark or "end" in piece-mark {
    out.insert("mark", piece-mark)
  } else {
    let _ = out.remove("mark")
  }
  out
}

#let under-path(
  under,
  over,
  gap: 0.24,
  accuracy: 0.001,
  ..style,
) = {
  let effective-gap = calc.max(0.0, gap)
  let overs = if type(over) == array { over } else { (over,) }
  let hits = ()
  for o in overs {
    for hit in curve-api.intersections(under, o, accuracy: accuracy) {
      hits.push(hit.at("distance-a"))
    }
  }
  if hits.len() == 0 or effective-gap == 0.0 {
    return curve-api.to-cetz(under, ..style)
  }
  let total = curve-api.length(under, accuracy: accuracy)
  hits = hits.sorted()
  let cursor = 0.0
  let spans = ()
  for center in hits {
    let cut-start = calc.max(cursor, calc.min(total, center - effective-gap / 2))
    if cut-start > cursor + 1e-4 {
      spans.push((cursor, cut-start))
    }
    cursor = calc.max(cursor, calc.min(total, center + effective-gap / 2))
  }
  if cursor + 1e-4 < total {
    spans.push((cursor, total))
  }
  let named = style.named()
  let pos = style.pos()
  for (idx, (s, e)) in spans.enumerate() {
    let seg = curve-api.trim(
      under,
      start-outset: s,
      end-outset: calc.max(0.0, total - e),
      accuracy: accuracy,
    )
    let seg-named = _span-style(named, idx, spans.len())
    curve-api.to-cetz(seg, ..pos, ..seg-named)
  }
}

// The shared native kernel (`linnest::overlays::rounded_hull`) also outlines
// `linnest::svg` regions, so Typst and SVG hulls agree point for point.
#let rounded-hull(pts, radius, steps: 10) = json(_plugin.overlays_rounded_hull(bytes(json.encode((
  points: pts.map(_point-xy),
  radius: radius,
  steps: steps,
)))))

#let vertex-hull(
  solved-graph,
  names,
  radius: 0.6,
  color: rgb("#475569"),
  fill-alpha: 90%,
  dash: "dotted",
  thickness: 0.85pt,
  steps: 10,
  layer: -1,
) = {
  let nodes = graph-api.nodes(solved-graph)
  let pts = names.map(nm => {
    let n = _find-node(nodes, nm)
    (n.pos.x, n.pos.y)
  })
  let contour = rounded-hull(pts, radius, steps: steps)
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

#let _boundary-group(b) = {
  if type(b.data) != dictionary {
    return none
  }
  if "crossings" in b.data and type(b.data.crossings) == array {
    let entry = b.data.crossings.at(b.crossing, default: none)
    if type(entry) == dictionary and "group" in entry {
      return entry.group
    }
  }
  b.data.at("group", default: none)
}

#let _edge-seam-group(e) = {
  let data = e.at("data", default: none)
  if type(data) == dictionary {
    if "group" in data and data.group != none {
      return data.group
    }
    if "is_cut" in data and data.is_cut != none {
      return _strip-quotes(data.is_cut)
    }
  }
  let stmts = e.at("statements", default: (:))
  let is-cut = stmts.at("is_cut", default: none)
  if is-cut != none {
    return _strip-quotes(is-cut)
  }
  none
}

#let _seam-endpoints(solved-graph) = {
  let edges = graph-api.edges(solved-graph)
  let out = ()
  for b in graph-api.boundaries(solved-graph) {
    let grp = _boundary-group(b)
    if grp == none and b.edge != none and b.edge < edges.len() {
      grp = _edge-seam-group(edges.at(b.edge))
    }
    out.push(b + (group: grp))
  }
  for e in edges {
    if e.boundary == none and (e.source == none or e.sink == none) {
      let data = e.at("data", default: none)
      let has-side = type(data) == dictionary and "side" in data and data.side != none
      let grp = _edge-seam-group(e)
      if has-side or grp != none {
        let side = if has-side { data.side } else if e.source == none { "left" } else { "right" }
        out.push((side: side, pos: e.pos, group: grp, edge: e.edge, node: none, data: data))
      }
    }
  }
  out
}

#let seam-cuts(
  solved-graph,
  bounds,
  color: rgb("#2563eb"),
  thickness: 0.9pt,
  pad-y: 0.9,
  height: auto,
  root: "bottom",
  flags: true,
  flag-side: auto,
  flag-scale: 0.78,
  sides: ("left", "right"),
) = {
  let endpoints = _seam-endpoints(solved-graph)
  let ys = endpoints.map(b => b.pos.y)
  let cy = if ys.len() == 0 {
    (bounds.top + bounds.bottom) / 2
  } else {
    (calc.min(..ys) + calc.max(..ys)) / 2
  }
  let y-top = if height == auto { bounds.top + pad-y } else { cy + height / 2 }
  let y-bot = if height == auto { bounds.bottom - pad-y } else { cy - height / 2 }
  let resolved-flag-side = if flag-side == auto {
    if root == "top" { -1 } else { 1 }
  } else {
    flag-side
  }
  for side in sides {
    let sxs = endpoints.filter(b => b.side == side).map(b => b.pos.x)
    let unique-xs = ()
    for x in sxs {
      if not unique-xs.any(ux => calc.abs(ux - x) < 1e-3) {
        unique-xs.push(x)
      }
    }
    for x in unique-xs {
      cetz.draw.line(
        (x, y-bot),
        (x, y-top),
        stroke: (paint: color.transparentize(30%), thickness: thickness, cap: "round"),
      )
      if flags {
        if root == "top" {
          cut-flag((x, y-bot), (0, -1), color: color, side: resolved-flag-side, scale: flag-scale, thickness: thickness)
        } else {
          cut-flag((x, y-top), (0, 1), color: color, side: resolved-flag-side, scale: flag-scale, thickness: thickness)
        }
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
  let endpoints = _seam-endpoints(solved-graph).filter(b => b.group != none)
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

// --- Strip-to-annulus embedding for periodic cut / forward-scattering diagrams ---

#let _annulus-radius(v-raw, r-in, r-out, scale-mode, radial-warp) = {
  let v = if v-raw <= 0.0 {
    v-raw
  } else if v-raw >= 1.0 {
    1.0 + radial-warp * (v-raw - 1.0)
  } else {
    calc.pow(v-raw, radial-warp)
  }
  if scale-mode == "conformal" and r-in > 0 and r-out > 0 {
    r-in * calc.pow(r-out / r-in, v)
  } else if scale-mode == "area" {
    let r2 = r-in * r-in + v * (r-out * r-out - r-in * r-in)
    if r2 <= 0.0 { 0.0 } else { calc.sqrt(r2) }
  } else {
    r-in + v * (r-out - r-in)
  }
}

#let annulus-map(
  bounds,
  r-in: 1.0,
  r-out: 2.6,
  seam-angle: 90deg,
  root: "bottom",
  direction: auto,
  conformal: false,
  radial-scale: auto,
  radial-warp: 1.0,
) = {
  let x-min = bounds.left
  let x-span = calc.max(1e-6, bounds.right - bounds.left)
  let y-min = bounds.bottom
  let y-max = bounds.top
  let y-span = calc.max(1e-6, y-max - y-min)
  let dir = if direction == auto {
    if root == "top" { 1 } else { -1 }
  } else if direction >= 0 {
    1
  } else {
    -1
  }
  let scale-mode = if radial-scale != auto {
    radial-scale
  } else if conformal {
    "conformal"
  } else {
    "linear"
  }
  p => {
    let (x, y) = _point-xy(p)
    let u = (x - x-min) / x-span
    let v-raw = if root == "top" {
      (y-max - y) / y-span
    } else {
      (y - y-min) / y-span
    }
    let th = seam-angle + dir * u * 360deg
    let r = _annulus-radius(v-raw, r-in, r-out, scale-mode, radial-warp)
    (r * calc.cos(th), r * calc.sin(th))
  }
}

#let _sample-interior(path, n) = {
  let total = curve-api.length(path)
  if total <= 1e-6 or n <= 0 {
    return ()
  }
  let dists = range(1, n + 1).map(k => total * k / (n + 1))
  curve-api.frames(path, dists).filter(f => f != none).map(f => _point-xy(f.point))
}

#let annulus-cut(
  info,
  edges,
  color: rgb("#dc2626"),
  dash: "dashed",
  thickness: 1.05pt,
  overhang: 0.72,
  order: "auto",
  side: auto,
  flag: true,
  flag-scale: 0.88,
  puncture-radius: auto,
) = {
  if edges.len() == 0 {
    return
  }
  let all-edges = graph-api.edges(info.graph)
  let resolved = edges.map(ref => _find-edge(all-edges, ref))
  if order == "auto" {
    resolved = _order-cut-edges(resolved, info.root)
  }
  let m = info.map
  let ring-pts = resolved.map(e => m(e.pos))
  let geom = json(_plugin.overlays_cut_geometry(bytes(json.encode((
    kind: "annulus",
    ring-points: ring-pts,
    r-out: float(info.r-out),
    overhang: float(overhang),
    direction: info.direction,
    side: if side == auto { none } else { side },
    flag: flag,
    flag-scale: float(flag-scale),
  )))))
  if geom == none {
    return
  }
  let cut-curve = curve-api.hobby-spline(geom.curve-points)
  let p-tip = geom.flag-tip
  let exit-dir = geom.flag-dir
  let resolved-side = geom.flag-side
  let pr = if puncture-radius == auto { info.at("puncture-radius", default: 3.6pt) } else { puncture-radius }
  cetz.draw.get-ctx(ctx => {
    let r0 = cetz.util.resolve-number(ctx, pr)
    let total = curve-api.length(cut-curve)
    let drawn = if r0 > 0 and r0 < total - 1e-3 {
      curve-api.trim(cut-curve, start-outset: r0)
    } else {
      cut-curve
    }
    let stroke = (paint: color, thickness: thickness, cap: "round")
    if dash != none {
      stroke.dash = dash
    }
    curve-api.to-cetz(drawn, stroke: stroke)
    if flag {
      cut-flag(p-tip, exit-dir, color: color, side: resolved-side, scale: flag-scale, thickness: thickness)
    }
  })
}

#let _dangling-strip-path(start, end, dangling-at-start, dangling-tangent) = {
  if dangling-tangent != "horizontal" {
    return curve-api.line(start, end)
  }
  let dx = end.at(0) - start.at(0)
  let dy = end.at(1) - start.at(1)
  let dist = calc.sqrt(dx * dx + dy * dy)
  if dist < 1e-6 {
    return curve-api.line(start, end)
  }
  let h = dist / 3.0
  let sign = if dx < 0 { -1.0 } else { 1.0 }
  let c1 = if dangling-at-start {
    (start.at(0) + sign * h, start.at(1))
  } else {
    (start.at(0) + dx / 3.0, start.at(1) + dy / 3.0)
  }
  let c2 = if dangling-at-start {
    (end.at(0) - dx / 3.0, end.at(1) - dy / 3.0)
  } else {
    (end.at(0) - sign * h, end.at(1))
  }
  curve-api.from-cubic((start: start, control-start: c1, control-end: c2, end: end))
}

#let to-annulus(
  solved-graph,
  r-in: 1.0,
  r-out: 2.6,
  seam-angle: auto,
  root: auto,
  canonical: false,
  direction: auto,
  conformal: false,
  radial-scale: auto,
  radial-warp: 1.0,
  external-stretch: 2.0,
  dangling-tangent: "horizontal",
  samples: 18,
  puncture-radius: 3.6pt,
) = {
  let nodes = graph-api.nodes(solved-graph)
  let edges = graph-api.edges(solved-graph)
  let boundaries = _seam-endpoints(solved-graph)

  let is-boundary(node) = nodes.at(node).at("boundary", default: none) != none
  let internal-nodes = nodes.filter(n => n.at("boundary", default: none) == none)
  let left-xs = boundaries.filter(b => b.side == "left").map(b => b.pos.x)
  let right-xs = boundaries.filter(b => b.side == "right").map(b => b.pos.x)
  let seam-ys = boundaries.map(b => b.pos.y)
  let all-pts = nodes.map(n => (n.pos.x, n.pos.y)) + edges.map(e => (e.pos.x, e.pos.y)) + boundaries.map(b => (b.pos.x, b.pos.y))

  // Sample per-half-edge interior route points so `linnest.draw` traces the
  // exact mapped annulus curves and runs its native WASM label optimizer. The
  // samples between internal nodes also widen the unstretched core and keep
  // the seam clear of them.
  let per-half = calc.max(4, int(calc.ceil(samples / 3)))
  let source-samples = (:)
  let sink-samples = (:)
  let internal-edge-pts = ()
  for e in edges {
    if e.source != none and e.sink != none {
      let halves = draw-api.edge-halves(e, nodes)
      // Give full-wrap seam-to-seam transit edges (e.g. winding >= 2) denser knots.
      let both-boundary = is-boundary(e.source.node) and is-boundary(e.sink.node)
      let k = if both-boundary { calc.max(6, int(calc.ceil(samples / 2))) } else { per-half }
      let source-pts = _sample-interior(halves.source, k)
      let sink-pts = _sample-interior(halves.sink, k)
      source-samples.insert(str(e.source.hedge), source-pts)
      sink-samples.insert(str(e.sink.hedge), sink-pts)
      if not is-boundary(e.source.node) and not is-boundary(e.sink.node) {
        internal-edge-pts += source-pts + sink-pts + ((e.pos.x, e.pos.y),)
      }
    }
  }

  let tr-resp = json(_plugin.overlays_annulus_transform(bytes(json.encode((
    all-points: all-pts,
    internal-nodes: internal-nodes.map(n => (n.pos.x, n.pos.y)),
    internal-edge-points: internal-edge-pts,
    left-seam-xs: left-xs,
    right-seam-xs: right-xs,
    seam-ys: seam-ys,
    options: (
      r-in: float(r-in),
      r-out: float(r-out),
      seam-angle-deg: if seam-angle == auto { none } else { seam-angle.deg() },
      root: if root == auto { none } else { root },
      canonical: canonical,
      direction: if direction == auto { none } else { direction },
      conformal: conformal,
      radial-scale: if radial-scale == auto { none } else { radial-scale },
      radial-warp: float(radial-warp),
      external-stretch: float(external-stretch),
      dangling-tangent: dangling-tangent,
      samples: samples,
      puncture-radius-pt: if type(puncture-radius) == length { puncture-radius.pt() } else { float(puncture-radius) },
    ),
  )))))
  let tr = tr-resp.transform
  let x-left = tr.x-left
  let x-core-left = tr.x-core-left
  let x-core-right = tr.x-core-right
  let resolved-root = tr.root
  let resolved-seam-angle = tr.seam-angle-deg * 1deg
  let resolved-dir = tr.direction
  let scale-mode = tr.radial-scale
  let strip-bounds = tr.bounds
  let stretch-x(x) = if external-stretch == 1.0 {
    x
  } else if x < x-core-left {
    x-core-left - external-stretch * (x-core-left - x)
  } else if x > x-core-right {
    x-core-right + external-stretch * (x - x-core-right)
  } else {
    x
  }
  let base-mapper = annulus-map(
    strip-bounds,
    r-in: r-in,
    r-out: r-out,
    seam-angle: resolved-seam-angle,
    root: resolved-root,
    direction: resolved-dir,
    conformal: conformal,
    radial-scale: scale-mode,
    radial-warp: radial-warp,
  )
  let mapper = p => {
    let (x, y) = _point-xy(p)
    base-mapper((stretch-x(x), y))
  }

  // The seam may lie beyond the seam endpoints on a side: an internal edge
  // bulging toward it moves it out, and so do vertices that it would otherwise
  // cross. Each seam endpoint then moves onto the seam of its side, with the
  // routes that end on it, so both copies of each leg meet on the seam ray.
  // Endpoints already on the seam do not move.
  let (seam-left, seam-right) = tr-resp.seam-xs
  let seam-x = (left: seam-left, right: seam-right)
  let node-shifts = (:)
  let tip-shifts = (:)
  for b in boundaries {
    let shift = seam-x.at(b.side, default: b.pos.x) - b.pos.x
    if b.node != none {
      node-shifts.insert(str(b.node), shift)
    } else if b.edge != none {
      tip-shifts.insert(str(b.edge), shift)
    }
  }
  let node-shift(node) = node-shifts.at(str(node), default: 0.0)
  let shifted(p, dx) = {
    let (x, y) = _point-xy(p)
    (x + dx, y)
  }
  // The `count` evenly spaced samples of a half edge, ordered from the end
  // that moves by `start-shift` toward the edge's middle, which moves halfway
  // to `end-shift`, the shift of the edge's other end.
  let shift-toward(points, start-shift, end-shift, count) = points
    .enumerate()
    .map(((k, p)) => {
      let t = (k + 1) / (2 * (count + 1))
      shifted(p, start-shift + t * (end-shift - start-shift))
    })

  let source-routes = (:)
  let sink-routes = (:)
  for e in edges {
    if e.source != none and e.sink != none {
      let (a, b) = (node-shift(e.source.node), node-shift(e.sink.node))
      let source-pts = source-samples.at(str(e.source.hedge))
      let sink-pts = sink-samples.at(str(e.sink.hedge))
      source-routes.insert(str(e.source.hedge), shift-toward(source-pts, a, b, source-pts.len()).map(mapper))
      // Sink samples run from the middle to the sink: shift them sink first.
      sink-routes.insert(str(e.sink.hedge), shift-toward(sink-pts.rev(), b, a, sink-pts.len()).map(mapper))
    } else if e.source != none {
      let start = _point-xy(nodes.at(e.source.node).pos)
      let tip = shifted(e.pos, tip-shifts.at(str(e.edge), default: 0.0))
      let sp = _dangling-strip-path(start, tip, false, dangling-tangent)
      source-routes.insert(str(e.source.hedge), _sample-interior(sp, per-half).map(mapper))
    } else if e.sink != none {
      let tip = shifted(e.pos, tip-shifts.at(str(e.edge), default: 0.0))
      let end = _point-xy(nodes.at(e.sink.node).pos)
      let sp = _dangling-strip-path(tip, end, true, dangling-tangent)
      sink-routes.insert(str(e.sink.hedge), _sample-interior(sp, per-half).map(mapper).rev())
    }
  }
  let edge-shift(e) = if e.source != none and e.sink != none {
    (node-shift(e.source.node) + node-shift(e.sink.node)) / 2
  } else {
    tip-shifts.at(str(e.edge), default: 0.0)
  }

  let mapped = graph-api.map(
    solved-graph,
    node: n => {
      let (nx, ny) = mapper(shifted(n.pos, node-shift(n.node)))
      (pos: graph-api.pos(x: nx, y: ny))
    },
    edge: e => {
      let (ex, ey) = mapper(shifted(e.pos, edge-shift(e)))
      // Flat-strip label positions and anchors do not survive the map: clear
      // them from the structural record, its statements and its data.
      let base = (
        pos: graph-api.pos(x: ex, y: ey), label-pos: none,
        statements: ("label-anchor": none), label-anchor: none,
      )
      if (e.source == none) != (e.sink == none) {
        base + (annulus-seam: true)
      } else {
        base
      }
    },
    source: h => {
      let rp = source-routes.at(str(h.hedge), default: ())
      if rp.len() > 0 { (route-points: rp) }
    },
    sink: h => {
      let rp = sink-routes.at(str(h.hedge), default: ())
      if rp.len() > 0 { (route-points: rp) }
    },
  )

  let mapped-nodes = nodes.map(n => n + (ring-pos: mapper(shifted(n.pos, node-shift(n.node)))))
  (
    graph: mapped,
    info: (
      graph: solved-graph,
      annulus-graph: mapped,
      map: mapper,
      nodes: mapped-nodes,
      boundaries: boundaries,
      x-left: x-left,
      bounds: strip-bounds,
      seam-angle: resolved-seam-angle,
      root: resolved-root,
      direction: resolved-dir,
      radial-scale: scale-mode,
      radial-warp: radial-warp,
      r-in: r-in,
      r-out: r-out,
      puncture-radius: puncture-radius,
    ),
  )
}

#let _render-annulus-cuts(info, cuts) = {
  for cut-spec in cuts {
    if type(cut-spec) == array {
      annulus-cut(info, cut-spec)
    } else if type(cut-spec) == dictionary {
      let c-edges = cut-spec.at("edges", default: ())
      let args = (:)
      for k in ("color", "dash", "thickness", "overhang", "order", "side", "flag", "flag-scale", "puncture-radius") {
        if k in cut-spec {
          args.insert(k, cut-spec.at(k))
        }
      }
      annulus-cut(info, c-edges, ..args)
    }
  }
}

#let _render-annulus-seam(
  info,
  seam-color,
  seam-thickness,
  seam-pad,
  show-seam,
  show-puncture,
  show-flag,
  flag-scale,
  puncture-radius,
) = {
  let flag-side = if info.direction < 0 { 1 } else { -1 }
  let orient = if info.direction < 0 { "in" } else { "out" }
  if show-seam {
    let dx = calc.cos(info.seam-angle)
    let dy = calc.sin(info.seam-angle)
    let tip = ((info.r-out + seam-pad) * dx, (info.r-out + seam-pad) * dy)
    cetz.draw.get-ctx(ctx => {
      let r0 = if show-puncture { cetz.util.resolve-number(ctx, puncture-radius) } else { 0.0 }
      cetz.draw.line(
        (r0 * dx, r0 * dy),
        tip,
        stroke: (paint: seam-color, thickness: seam-thickness, cap: "round"),
      )
      if show-flag {
        cut-flag(tip, (dx, dy), color: seam-color, side: flag-side, scale: flag-scale, thickness: seam-thickness)
      }
      if show-puncture {
        puncture((0, 0), radius: puncture-radius, color: seam-color, thickness: seam-thickness, orientation: orient)
      }
    })
  } else if show-puncture {
    puncture((0, 0), radius: puncture-radius, color: seam-color, thickness: seam-thickness, orientation: orient)
  }
}

// Label obstacles as `(boxes:, elements:)`: `linnest.draw(label-avoid:)`
// accepts `none`, an element array, or that dictionary.
#let _label-avoid-parts(value) = if value == none {
  (boxes: (), elements: ())
} else if type(value) == dictionary {
  (boxes: value.at("boxes", default: ()), elements: value.at("elements", default: ()))
} else {
  (boxes: (), elements: value)
}

#let draw-annulus(
  solved-graph,
  r-in: 1.0,
  r-out: 2.6,
  seam-angle: auto,
  root: auto,
  canonical: false,
  direction: auto,
  conformal: false,
  radial-scale: auto,
  radial-warp: 1.0,
  external-stretch: 2.0,
  dangling-tangent: "horizontal",
  unit: 8mm,
  padding: 0.5,
  samples: 18,
  edge-style: auto,
  source-style: auto,
  sink-style: auto,
  edge-stroke: rgb("#18181b") + 0.95pt,
  edge-label: none,
  edge-label-style: (:),
  node-radius: 0.16,
  node-fill: white,
  node-stroke: rgb("#18181b") + 0.95pt,
  node-style: none,
  node-label: none,
  node-label-style: (:),
  seam-color: rgb("#2563eb"),
  seam-thickness: 1.0pt,
  seam-pad: 0.45,
  show-seam: true,
  show-puncture: true,
  show-flag: true,
  flag-scale: 0.85,
  puncture-radius: 3.6pt,
  cluster-fills: (:),
  cluster-radius: 0.28,
  show-grid: false,
  grid-rings: 3,
  grid-spokes: 4,
  grid-stroke: 0.35pt + rgb("#e4e4e7"),
  cuts: (),
  label-collision-padding: auto,
  debug-label-collisions: false,
  draw-after: none,
  ..draw-options,
) = {
  assert.eq(draw-options.pos(), (), message: "draw-annulus takes one positional graph")
  let draw-options = draw-options.named()
  let label-avoid = draw-options.remove("label-avoid", default: none)
  let ann = to-annulus(
    solved-graph,
    r-in: r-in,
    r-out: r-out,
    seam-angle: seam-angle,
    root: root,
    canonical: canonical,
    direction: direction,
    conformal: conformal,
    radial-scale: radial-scale,
    radial-warp: radial-warp,
    external-stretch: external-stretch,
    dangling-tangent: dangling-tangent,
    samples: samples,
    puncture-radius: puncture-radius,
  )
  let info = ann.info
  let draw-args = (
    unit: unit,
    padding: padding,
    edge-stroke: edge-stroke,
    node-radius: node-radius,
    node-fill: node-fill,
    node-stroke: node-stroke,
    node-label: node-label,
    node-label-style: node-label-style,
    edge-label: edge-label,
    edge-label-style: edge-label-style,
    debug-label-collisions: debug-label-collisions,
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
  if node-style != none {
    draw-args.insert("node-style", node-style)
  }
  if label-collision-padding != auto {
    draw-args.insert("label-collision-padding", label-collision-padding)
  }

  let overlay-obstacles = (sg, b) => {
    let boxes = ()
    if show-puncture {
      // Protect the central puncture glyph without outlawing the whole inner cavity.
      let pr-base = if type(puncture-radius) == length {
        puncture-radius.pt() / 10.0
      } else {
        float(puncture-radius)
      }
      let pr = calc.max(pr-base + 0.40, 0.85)
      boxes.push((left: -pr, right: pr, bottom: -pr, top: pr))
    }
    if show-flag {
      let fx = (r-out + seam-pad) * calc.cos(info.seam-angle)
      let fy = (r-out + seam-pad) * calc.sin(info.seam-angle)
      let fr = 0.45 * flag-scale
      boxes.push((left: fx - fr, right: fx + fr, bottom: fy - fr, top: fy + fr))
    }
    let els = (
      _render-annulus-seam(info, seam-color, seam-thickness, seam-pad, show-seam, show-puncture, show-flag, flag-scale, puncture-radius),
      _render-annulus-cuts(info, cuts),
    )
    // A caller's own `label-avoid`, in any accepted form, joins the overlay.
    let own = _label-avoid-parts(if type(label-avoid) == function { label-avoid(sg, b) } else { label-avoid })
    (boxes: boxes + own.boxes, elements: (els, own.elements))
  }

  draw-api.draw(
    ann.graph,
    ..draw-args,
    ..draw-options,
    label-avoid: overlay-obstacles,
    draw-after: (sg, b) => {
      // Optional polar image of the flat strip grid (behind edges).
      if show-grid {
        cetz.draw.on-layer(-2, {
          let ring-count = calc.max(1, grid-rings)
          for i in range(ring-count) {
            let v = if ring-count == 1 { 0.5 } else { i / (ring-count - 1) }
            let r = _annulus-radius(v, r-in, r-out, info.radial-scale, radial-warp)
            cetz.draw.circle((0, 0), radius: r, fill: none, stroke: grid-stroke)
          }
          for i in range(calc.max(1, grid-spokes)) {
            let th = info.seam-angle + i * 360deg / calc.max(1, grid-spokes)
            cetz.draw.line(
              ((r-in - 0.12) * calc.cos(th), (r-in - 0.12) * calc.sin(th)),
              ((r-out + 0.12) * calc.cos(th), (r-out + 0.12) * calc.sin(th)),
              stroke: grid-stroke,
            )
          }
        })
      }

      // Glued endpoint clusters straddling the seam ray (behind edges).
      if cluster-fills.len() > 0 {
        cetz.draw.on-layer(-1, {
          let mapper = info.map
          for (group-key, fill) in cluster-fills {
            let matching = info.boundaries.filter(bd => {
              let g = bd.at("group", default: none)
              g != none and (if type(g) == array { group-key in g } else { g == group-key })
            })
            if matching.len() > 0 {
              let ys = matching.map(bd => bd.pos.y)
              let y-lo = calc.min(..ys)
              let y-hi = calc.max(..ys)
              if y-hi - y-lo < 1e-4 {
                let center = mapper((info.x-left, y-lo))
                cetz.draw.circle(center, radius: cluster-radius, fill: fill, stroke: none)
              } else {
                let p-a = mapper((info.x-left, y-lo))
                let p-b = mapper((info.x-left, y-hi))
                let ra = p-a.at(0) * p-a.at(0) + p-a.at(1) * p-a.at(1)
                let rb = p-b.at(0) * p-b.at(0) + p-b.at(1) * p-b.at(1)
                let (p-inner, p-outer) = if ra <= rb { (p-a, p-b) } else { (p-b, p-a) }
                let n-arc = 12
                let pts = ()
                for k in range(n-arc + 1) {
                  let a = info.seam-angle - 90deg + k * 180deg / n-arc
                  pts.push((p-outer.at(0) + cluster-radius * calc.cos(a), p-outer.at(1) + cluster-radius * calc.sin(a)))
                }
                for k in range(n-arc + 1) {
                  let a = info.seam-angle + 90deg + k * 180deg / n-arc
                  pts.push((p-inner.at(0) + cluster-radius * calc.cos(a), p-inner.at(1) + cluster-radius * calc.sin(a)))
                }
                cetz.draw.line(..pts, close: true, fill: fill, stroke: none)
              }
            }
          }
        })
      }

      // Glued periodic seam ray + central puncture + declarative final-state cuts.
      _render-annulus-seam(info, seam-color, seam-thickness, seam-pad, show-seam, show-puncture, show-flag, flag-scale, puncture-radius)
      _render-annulus-cuts(info, cuts)

      if type(draw-after) == function {
        draw-after(info + (drawn-bounds: b))
      } else if draw-after != none {
        draw-after
      }
    },
  )
}

#let _edge-matches-cut(edge, cut-edges) = {
  let raw-edge = edge.at("edge", default: none)
  let edge-rec = if type(raw-edge) == dictionary { raw-edge } else { (:) }
  let eid = edge.at("eid", default: if type(raw-edge) == int { raw-edge } else { edge-rec.at("edge", default: none) })
  let raw-name = edge.at("name", default: edge-rec.at("name", default: none))
  let sname = if raw-name == none { "" } else { _strip-quotes(raw-name) }
  let raw-rec-name = edge-rec.at("name", default: none)
  let srec-name = if raw-rec-name == none { "" } else { _strip-quotes(raw-rec-name) }
  let raw-id = edge.at("id", default: edge-rec.at("statements", default: (:)).at("id", default: none))
  let sid = if raw-id == none { "" } else { _strip-quotes(raw-id) }
  for target in cut-edges {
    if type(target) == int {
      if eid == target or sid == str(target) { return true }
    } else {
      let t = if type(target) == label { str(target) } else { _strip-quotes(target) }
      if t != "" and (sname == t or srec-name == t or sid == t or (eid != none and str(eid) == t)) {
        return true
      }
    }
  }
  false
}

#let _is-dangling-edge(edge) = {
  let has-source = edge.at("source-half-edge", default: edge.at("source", default: none)) != none
  let has-sink = edge.at("sink-half-edge", default: edge.at("sink", default: none)) != none
  has-source != has-sink
}

#let _has-dash(layer) = {
  let st = layer.at("stroke", default: none)
  let d = if type(st) == dictionary {
    st.at("dash", default: none)
  } else if type(st) == stroke {
    st.dash
  } else {
    none
  }
  d != none and d != auto and d != "solid"
}

#let _with-butt-cap(layer) = {
  // Preserve round/square caps on dashed/dotted strokes (e.g. `physics.dashed = (0.1em, 0.45em)`
  // relies on `cap: "round"` for its dash length).
  if _has-dash(layer) {
    return layer
  }
  let st = layer.at("stroke", default: none)
  if type(st) == dictionary {
    layer + (stroke: st + (cap: "butt"))
  } else if type(st) == stroke {
    let d = (cap: "butt")
    if st.paint != auto { d.insert("paint", st.paint) }
    if st.thickness != auto { d.insert("thickness", st.thickness) }
    if st.dash != auto { d.insert("dash", st.dash) }
    layer + (stroke: d)
  } else {
    layer
  }
}

#let _resolve-endpoint-mark(endpoint, color, bead-fill, bead-stroke, bead-scale) = {
  if endpoint == none or endpoint == "none" {
    return none
  }
  if type(endpoint) == dictionary {
    return endpoint
  }
  if endpoint == "hairline" {
    let stroke = if bead-stroke == auto {
      (paint: color.lighten(12%), thickness: 0.55pt, cap: "butt", dash: "solid")
    } else {
      bead-stroke
    }
    (symbol: "|", stroke: stroke, anchor: "center", width: 3.2pt)
  } else if endpoint == "bar" {
    let stroke = if bead-stroke == auto {
      (paint: color, thickness: 1.35pt, cap: "round", dash: "solid")
    } else {
      bead-stroke
    }
    (symbol: "|", stroke: stroke, anchor: "center", width: 5.2pt)
  } else if endpoint == "slash" {
    let stroke = if bead-stroke == auto {
      (paint: color, thickness: 1.35pt, cap: "round", dash: "solid")
    } else {
      bead-stroke
    }
    (symbol: "|", stroke: stroke, anchor: "center", slant: 0.52, width: 5.8pt)
  } else if endpoint == "diamond" {
    let stroke = if bead-stroke == auto { (paint: color, thickness: 1.05pt, dash: "solid") } else { bead-stroke }
    (symbol: "<>", fill: bead-fill, stroke: stroke, anchor: "center", length: 4.4pt, width: 4.4pt)
  } else if endpoint == "diamond-solid" {
    let stroke = if bead-stroke == auto { (paint: color, thickness: 0.45pt, dash: "solid") } else { bead-stroke }
    (symbol: "<>", fill: color, stroke: stroke, anchor: "center", length: 3.8pt, width: 3.8pt)
  } else if endpoint == "bead" {
    let stroke = if bead-stroke == auto { (paint: color, thickness: 1.05pt, dash: "solid") } else { bead-stroke }
    (symbol: "o", fill: bead-fill, stroke: stroke, anchor: "center", scale: bead-scale)
  } else {
    panic("overlays: unknown endpoint style `" + str(endpoint) + "` (expected none, \"none\", \"hairline\", \"bar\", \"slash\", \"diamond\", \"diamond-solid\", \"bead\", or a mark dictionary)")
  }
}

#let _apply-half-edge-cut(layers, half, dangling, color, gap, dashed-gap, endpoint, show-bridge, bridge-color, bead-fill, bead-stroke, bead-scale) = {
  let effective-gap = if gap > 0 and _has-dash(layers.at(0)) {
    if dashed-gap == auto {
      calc.max(gap, 0.78)
    } else if dashed-gap == none {
      gap
    } else {
      dashed-gap
    }
  } else {
    gap
  }
  let prop = if effective-gap > 0 { _with-butt-cap(layers.at(0)) + (split-gap: effective-gap) } else { layers.at(0) }
  let rest = layers.slice(1)
  let mk = _resolve-endpoint-mark(endpoint, color, bead-fill, bead-stroke, bead-scale)
  let end-layer = if mk != none {
    ((
      stroke: none,
      split-gap: effective-gap,
      mark: if half == "source" { (end: mk) } else { (start: mk) },
      mark-position: if half == "source" { 1 } else { 0 },
    ),)
  } else { () }
  let bridge-layer = if show-bridge and effective-gap > 0 {
    if dangling {
      ((
        length: effective-gap / 2,
        ratio: none,
        resolve-length: "length",
        shift: if half == "source" { 1e6 } else { -1e6 },
        stroke: (paint: bridge-color, thickness: 0.55pt, dash: (0.9pt, 1.5pt), cap: "round"),
        pattern: none,
        mark: none,
      ),)
    } else {
      ((
        length: effective-gap,
        ratio: none,
        resolve-length: "length",
        stroke: (paint: bridge-color, thickness: 0.55pt, dash: (0.9pt, 1.5pt), cap: "round"),
        pattern: none,
        mark: none,
      ),)
    }
  } else { () }
  bridge-layer + (prop,) + end-layer + rest
}

#let _wrap-cut-half(
  base-fn,
  half,
  cut-edges,
  color,
  initial-state,
  seam-color,
  gap,
  dashed-gap,
  open-gap,
  endpoint,
  open-endpoint,
  show-bridge,
  show-open-bridge,
  bridge-color,
  bead-fill,
  bead-stroke,
  bead-scale,
) = e => {
  let base = if type(base-fn) == function { base-fn(e) } else { base-fn }
  let layers = if type(base) == array { base } else { (base,) }
  if layers.len() == 0 {
    return base
  }
  let dangling = _is-dangling-edge(e)
  if _edge-matches-cut(e, cut-edges) {
    return _apply-half-edge-cut(layers, half, dangling, color, gap, dashed-gap, endpoint, show-bridge, bridge-color, bead-fill, bead-stroke, bead-scale)
  }
  if dangling and (initial-state or seam-color != auto) {
    let scol = if seam-color == auto { rgb("#2563eb") } else { seam-color }
    if _is-glued-seam(e) {
      return _apply-half-edge-cut(layers, half, true, scol, gap, dashed-gap, endpoint, show-bridge, bridge-color, bead-fill, bead-stroke, bead-scale)
    } else {
      let ep = if open-endpoint == auto { "none" } else { open-endpoint }
      return _apply-half-edge-cut(layers, half, true, scol, open-gap, none, ep, show-open-bridge, bridge-color, bead-fill, bead-stroke, bead-scale)
    }
  }
  base
}

#let cut-edge-style(
  style,
  cut-edges,
  color: rgb("#dc2626"),
  initial-state: false,
  seam-color: auto,
  gap: 0.40,
  dashed-gap: auto,
  open-gap: 0.0,
  endpoint: "none",
  open-endpoint: auto,
  show-bridge: false,
  show-open-bridge: false,
  bridge-color: luma(165),
  bead-fill: white,
  bead-stroke: auto,
  bead-scale: 0.56,
) = {
  let is-bundle = type(style) == dictionary and ("source-style" in style or "sink-style" in style)
  let base-source = if is-bundle { style.at("source-style", default: (:)) } else { style }
  let base-sink = if is-bundle { style.at("sink-style", default: base-source) } else { style }
  let wrapped = (
    source-style: _wrap-cut-half(base-source, "source", cut-edges, color, initial-state, seam-color, gap, dashed-gap, open-gap, endpoint, open-endpoint, show-bridge, show-open-bridge, bridge-color, bead-fill, bead-stroke, bead-scale),
    sink-style: _wrap-cut-half(base-sink, "sink", cut-edges, color, initial-state, seam-color, gap, dashed-gap, open-gap, endpoint, open-endpoint, show-bridge, show-open-bridge, bridge-color, bead-fill, bead-stroke, bead-scale),
  )
  if is-bundle { style + wrapped } else { wrapped }
}

#let half-edge-style(
  style,
  color: rgb("#18181b"),
  gap: 0.0,
  endpoint: "hairline",
  show-bridge: false,
  bridge-color: luma(165),
  bead-fill: white,
  bead-stroke: auto,
  bead-scale: 0.54,
) = cut-edge-style(
  style,
  (),
  color: color,
  initial-state: true,
  seam-color: color,
  gap: gap,
  open-gap: gap,
  endpoint: endpoint,
  open-endpoint: endpoint,
  show-bridge: show-bridge,
  show-open-bridge: show-bridge,
  bridge-color: bridge-color,
  bead-fill: bead-fill,
  bead-stroke: bead-stroke,
  bead-scale: bead-scale,
)
