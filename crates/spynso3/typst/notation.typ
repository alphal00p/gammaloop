// Tydenso's pure-Typst notation layer for portable Atom render trees.
//
// The canonical generic renderer lives beside this file as `render.typ`.
// Rust supplies algebraic shape and opaque portable attachments; every Spenso
// layout decision below is ordinary, document-customizable Typst code.

#import "render.typ" as core

#let _merge(base, overlay) = {
  if type(overlay) != dictionary { panic("notation overrides must be dictionaries") }
  let result = base
  for (key, value) in overlay { result.insert(key, value) }
  result
}

#let _settings(value) = _merge((
  tensor-layout: "ports",
  component-style: "superscript",
  invariant-style: "compact",
  print-heads: (:),
  tensor-labels: (:),
  index-labels: (:),
  callback-symbols: (),
  print-calls: (),
  with-dim: false,
  parens: true,
  commas: none,
  symbol-scripts: true,
  index-gap: 0.08em,
  factor-gap: 0.12em,
), value)

#let _short-name(name) = name.split("::").last()
#let _symbol(node) = node.at("symbol", default: (:))
#let _name(node) = _symbol(node).at("name", default: "?")
#let _node-short-name(node) = _symbol(node).at(
  "short-name",
  default: _short-name(_name(node)),
)
#let _tags(node) = _symbol(node).at("tags", default: ())
#let _has-tag(node, wanted) = {
  let short = _short-name(wanted)
  _tags(node).any(tag => tag == wanted or _short-name(tag) == short)
}
#let _kind(node) = if node.at("kind", default: none) in ("variable", "symbol", "var") {
  "variable"
} else {
  node.at("kind", default: none)
}
#let _is-function(node, name: none) = (
  type(node) == dictionary
    and _kind(node) == "function"
    and (name == none or _node-short-name(node) == name)
)
#let _is-variable(node, name: none) = (
  type(node) == dictionary
    and _kind(node) == "variable"
    and (name == none or _node-short-name(node) == name)
)

#let _record(ctx, schema, identity) = {
  if type(identity) != str { return none }
  let records = ctx.attachments.filter(attachment => (
    attachment.at("schema", default: none) == schema
      and attachment.at("identity", default: none) == bytes(identity)
  ))
  if records.len() == 0 { none } else { records.first() }
}
#let _attachment(ctx, schema, identity, versions) = {
  let record = _record(ctx, schema, identity)
  if record == none or record.at("version", default: none) not in versions {
    none
  } else {
    cbor(record.data)
  }
}

#let _builtin-symbols = (
  alpha: $alpha$, beta: $beta$, gamma: $gamma$, delta: $delta$,
  epsilon: $epsilon$, zeta: $zeta$, eta: $eta$, theta: $theta$,
  iota: $iota$, kappa: $kappa$, lambda: $lambda$, mu: $mu$,
  nu: $nu$, xi: $xi$, omicron: $omicron$, pi: $pi$, rho: $rho$,
  sigma: $sigma$, tau: $tau$, upsilon: $upsilon$, phi: $phi$,
  chi: $chi$, psi: $psi$, omega: $omega$,
  Alpha: $Alpha$, Beta: $Beta$, Gamma: $Gamma$, Delta: $Delta$,
  Epsilon: $Epsilon$, Zeta: $Zeta$, Eta: $Eta$, Theta: $Theta$,
  Iota: $Iota$, Kappa: $Kappa$, Lambda: $Lambda$, Mu: $Mu$,
  Nu: $Nu$, Xi: $Xi$, Omicron: $Omicron$, Pi: $Pi$, Rho: $Rho$,
  Sigma: $Sigma$, Tau: $Tau$, Upsilon: $Upsilon$, Phi: $Phi$,
  Chi: $Chi$, Psi: $Psi$, Omega: $Omega$,
)
#let _display-symbol(name) = {
  let builtin = _builtin-symbols.at(name, default: none)
  if builtin != none { builtin } else { math.italic(name) }
}
#let _display-literal(node) = {
  if type(node) == array and node.len() == 2 and node.first() in ("symbol", "text") {
    node.at(1)
  } else {
    none
  }
}
// Typst's HTML backend omits math.cancel's stroke, and browsers do not support
// MathML menclose consistently. Keep native math layout and paint the stroke
// with the notebook stylesheet; paged/SVG output uses Typst's own cancellation.
#let _cancel(value) = context if target() == "html" {
  html.elem("mrow", attrs: ("data-spenso-cancel": "updiagonal"), value)
} else {
  math.cancel(value)
}

#let _display-node(display) = {
  if type(display) != array or display.len() == 0 { return math.upright("?") }
  let kind = display.first()
  if kind == "symbol" and display.len() == 2 {
    return _display-symbol(display.at(1))
  }
  if kind == "text" and display.len() == 2 {
    return math.upright(display.at(1))
  }
  if kind == "number" and display.len() == 2 {
    return $ #display.at(1) $
  }
  if kind == "sequence" and display.len() == 2 {
    return display.at(1).map(_display-node).join()
  }
  if kind == "list" and display.len() == 2 {
    return display.at(1).map(_display-node).join[$,$]
  }
  if kind == "attach" and display.len() == 4 {
    let base = _display-node(display.at(1))
    let top = display.at(2)
    let bottom = display.at(3)
    if top != none and bottom != none {
      return math.attach(base, t: _display-node(top), b: _display-node(bottom))
    }
    if top != none { return math.attach(base, t: _display-node(top)) }
    if bottom != none { return math.attach(base, b: _display-node(bottom)) }
    return base
  }
  if kind != "math" or display.len() != 3 { return math.upright("?") }

  let head = display.at(1)
  let raw = display.at(2)
  let args = raw.map(_display-node)
  let first = () => if args.len() == 0 { math.upright("?") } else { args.first() }

  if head == "arg" { return args.join[$,$] }
  if head == "add" { return args.join[$ + $] }
  if head == "sub" { return args.join[$ - $] }
  if head == "plus" { return $ + #first() $ }
  if head == "neg" { return $ - #first() $ }
  if head == "times" { return args.join[$ times $] }
  if head == "dot" { return args.join[$ dot $] }
  if head == "factorial" { return $ #first() ! $ }
  if head == "mul" { return args.join(h(0.12em)) }
  if head in ("()", "group", "lr") { return math.lr($ (#first()) $) }
  if head == "pow" and args.len() == 2 {
    return math.attach(args.at(0), t: args.at(1))
  }
  if head == "frac" and args.len() == 2 {
    return math.frac(args.at(0), args.at(1))
  }
  if head == "root" and args.len() == 1 { return math.root(args.first()) }
  if head == "root" and args.len() == 2 {
    return math.root(args.at(0), args.at(1))
  }
  if head in ("call", "op-call") and args.len() > 0 {
    return (args.first(), math.lr($ (#args.slice(1).join[$,$]) $)).join()
  }
  if head == "op" and raw.len() == 1 {
    let literal = _display-literal(raw.first())
    return math.op(if literal == none { "?" } else { literal })
  }
  if head == "accent" and args.len() == 2 {
    let accent = _display-literal(raw.at(1))
    return math.accent(args.first(), if accent == none { "?" } else { accent })
  }
  if head == "underline" and args.len() == 1 { return math.underline(first()) }
  if head == "overline" and args.len() == 1 { return math.overline(first()) }
  if head == "cancel" and args.len() == 1 { return _cancel(first()) }
  if head == "scripts" and args.len() == 1 { return math.scripts(first()) }
  if head == "limits" and args.len() == 1 { return math.limits(first()) }
  if head == "class" and args.len() == 2 {
    let class = _display-literal(raw.at(0))
    return math.class(if class == none { "normal" } else { class }, args.at(1))
  }
  if head == "underbrace" { return math.underbrace(..args) }
  if head == "overbrace" { return math.overbrace(..args) }
  if head == "underbracket" { return math.underbracket(..args) }
  if head == "overbracket" { return math.overbracket(..args) }
  if head == "underparen" { return math.underparen(..args) }
  if head == "overparen" { return math.overparen(..args) }
  if head == "undershell" { return math.undershell(..args) }
  if head == "overshell" { return math.overshell(..args) }
  if head == "vec" { return math.vec(..args) }
  if head == "mat" { return math.mat(..args) }
  if head == "cases" { return math.cases(..args) }
  if head == "mid" and args.len() == 1 { return math.mid(first()) }
  if head == "stretch" and args.len() == 1 { return math.stretch(first()) }
  math.upright("?")
}

#let _display-label(node) = {
  let kind = node.first()
  if kind in ("symbol", "text") { return node.at(1) }
  if kind == "number" { return str(node.at(1)) }
  if kind in ("sequence", "list") {
    return node.at(1).map(_display-label).join(if kind == "sequence" { " " } else { "," })
  }
  if kind == "attach" and node.at(2) == none and node.at(3) == none {
    return _display-label(node.at(1))
  }
  // Only the endpoint strings s/t affect slot suppression. Decorated labels
  // and mathematical operations cannot equal either native endpoint string.
  ""
}

#let _portable-settings(ctx, settings) = {
  // Plugin import validates these records before exposing the render tree.
  // Treat overrides as text; payloads must never supply executable Typst.
  let result = settings
  for record in ctx.attachments {
    if record.at("schema", default: none) == "spenso.notation" and record.version == 1 {
      let name = str(record.identity)
      let declaration = cbor(record.data)
      if "head" in declaration and name not in result.tensor-labels {
        result.tensor-labels.insert(name, _display-node(declaration.head))
      }
      if "index-label" in declaration and name not in result.index-labels {
        let label = declaration.at("index-label")
        result.index-labels.insert(name, (
          label: _display-label(label),
          visual: _display-node(label),
        ))
      }
      if "typst" in declaration and name not in result.print-heads {
        result.print-heads.insert(name, math.upright(declaration.typst))
      }
    }
  }
  result
}

#let _payload-head(ctx, settings) = {
  let settings = _portable-settings(ctx, settings)
  let head = settings.print-heads.at(ctx.identity, default: none)
  if head != none { return head }
  let display = if "spenso::index" in ctx.tags {
    _attachment(ctx, "spenso.math-display", ctx.identity, (1,))
  } else { none }
  if display != none { return _display-node(display) }
  let label = settings.tensor-labels.at(ctx.symbol.at("name", default: "?"), default: none)
  if label != none { label } else { (ctx.default)() }
}

#let _visual(ctx, node) = (ctx.render-visual)(node)
#let _head(ctx, node) = (ctx.head-for)(node)

#let _is-marker(node, name) = _is-variable(node, name: name)
#let _chain-markers(arguments) = {
  let inputs = ()
  let outputs = ()
  for (position, argument) in arguments.enumerate() {
    if _is-marker(argument, "in") { inputs.push(position) }
    if _is-marker(argument, "out") { outputs.push(position) }
  }
  if inputs.len() != 1 or outputs.len() != 1 { return none }
  (
    input: inputs.first(),
    output: outputs.first(),
    transposed: inputs.first() > outputs.first(),
  )
}

#let _representation(node, ctx) = {
  let value = node
  let dual = false
  if _is-function(value, name: "dind") and value.arguments.len() == 1 {
    dual = true
    value = value.arguments.first()
  }
  if not _is-function(value) or not _has-tag(value, "representation") {
    return none
  }

  let data = _attachment(ctx, "spenso.representation", _name(value), (1,))
  if type(data) != array or data.len() != 3 { return none }
  let (class, palette, row) = data
  if (
    class not in ("self-dual", "dualizable", "inline-metric")
      or row not in ("top", "bottom")
  ) {
    return none
  }
  if dual and class == "dualizable" {
    row = if row == "top" { "bottom" } else { "top" }
  }
  (
    node: value,
    identity: _name(value),
    class: class,
    palette: palette,
    row: row,
    polarity: if class == "dualizable" and not dual { "ket" } else { "bra" },
    dual: dual,
  )
}
#let _representation-value(node, ctx) = {
  let rep = _representation(node, ctx)
  if rep == none or rep.node.arguments.len() != 1 {
    none
  } else {
    (..rep, dimension: rep.node.arguments.first())
  }
}
#let _slot(node, ctx) = {
  let rep = _representation(node, ctx)
  if rep == none or rep.node.arguments.len() != 2 {
    none
  } else {
    (
      ..rep,
      dimension: rep.node.arguments.at(0),
      index: rep.node.arguments.at(1),
    )
  }
}

#let _natural-index(node) = {
  if _kind(node) != "number" { return none }
  let text = node.at("text", default: none)
  if type(text) != str or text.len() == 0 { return none }
  if not text.clusters().all(cluster => cluster in (
    "0", "1", "2", "3", "4", "5", "6", "7", "8", "9",
  )) { return none }
  int(text)
}
#let _palette-index(palette, index) = {
  if type(palette) != array or palette.len() == 0 or palette.first() == "numeric" {
    return none
  }
  if palette.len() != 3 or palette.first() != "cyclic" { return none }
  let start = palette.at(1)
  let labels = palette.at(2)
  if type(start) != int or type(labels) != array or labels.len() == 0 or index < start {
    return none
  }
  let offset = index - start
  let cycle = calc.floor(offset / labels.len())
  let position = offset - cycle * labels.len()
  let label = _display-node(labels.at(position))
  if cycle == 0 { label } else { math.attach(label, b: $ #cycle $) }
}
#let _index-key(node) = {
  if _is-variable(node) { return ("var", _name(node)) }
  if _is-function(node) { return ("fun", _name(node), node.arguments.map(_index-key)) }
  let natural = _natural-index(node)
  if natural != none { natural } else { node.at("text", default: "?") }
}
#let _slot-index(slot, ctx, settings) = {
  let index = _natural-index(slot.index)
  if index != none {
    for alias in settings.at("index-aliases", default: ()) {
      if (
        alias.at(0) == slot.identity
          and alias.at(1) == index
          and alias.at(2) == none
      ) {
        let label = alias.at(3)
        if type(label) == content { return label }
        let display = _palette-index(slot.palette, label)
        if display != none { return display }
      }
    }
    let display = _palette-index(slot.palette, index)
    if display != none { return display }
  }
  // Aliases affect only the visible slot. The complete tensor call keeps its
  // original Atom annotation, including its named graph-index identities.
  if _is-function(slot.index) or _is-variable(slot.index) {
    // `none` distinguishes symbolic indices from zero-argument index calls.
    let arguments = if _is-variable(slot.index) { none } else {
      slot.index.arguments.map(_index-key)
    }
    if arguments == none or none not in arguments {
      for alias in settings.at("index-aliases", default: ()) {
        if (
          alias.at(0) == slot.identity
            and alias.at(1) == _name(slot.index)
            and alias.at(2) == arguments
        ) {
          let label = alias.at(3)
          if type(label) == content { return label }
          let display = _palette-index(slot.palette, label)
          if display != none { return display }
        }
      }
    }
  }
  // Exact document heads are resolved by the common renderer before its
  // payload-head fallback, so they beat spenso.math-display overlays.
  _visual(ctx, slot.index)
}

#let _phantom(value) = context if target() == "html" {
  html.elem("mphantom", value)
} else {
  hide(value)
}

#let _row-attachment(base, columns, settings) = {
  if columns.len() == 0 { return base }
  let top = ()
  let bottom = ()
  for column in columns {
    if column.row == "bottom" {
      top.push(_phantom(column.source))
      bottom.push(column.source)
    } else {
      top.push(column.source)
      bottom.push(_phantom(column.source))
    }
  }
  math.attach(
    (base, _phantom($zws$)).join(),
    t: top.join(h(settings.index-gap)),
    b: bottom.join(h(settings.index-gap)),
  )
}
#let _qualified-index(slot, source, ctx, settings) = {
  if not settings.with-dim { return source }
  math.attach(
    source,
    t: math.attach(_head(ctx, slot.node), b: _visual(ctx, slot.dimension)),
  )
}
// A representation without an index and an occurrence-local open_index both
// denote unresolved axes. The numbers below are local axis positions, not
// contraction labels. Keep the original portable Atom tree untouched.
#let _open-port(node, ctx) = {
  let rep = _representation-value(node, ctx)
  if rep != none { return rep }
  let slot = _slot(node, ctx)
  if (slot != none and _is-function(slot.index)
    and _name(slot.index) == "spenso::open_index"
    and slot.index.arguments.len() == 2) { slot } else { none }
}
#let _open-port-columns(arguments, ctx, settings) = {
  let numbered = arguments.filter(arg => _open-port(arg, ctx) != none).len() > 1
  let axis = 0
  let columns = ()
  for argument in arguments {
    let rep = _open-port(argument, ctx)
    let position = axis
    if rep != none or _slot(argument, ctx) != none { axis += 1 }
    if rep == none { columns.push(none); continue }
    let source = sym.square.stroked
    if numbered { source = math.attach(source, b: $ #position $) }
    source = _qualified-index(rep, source, ctx, settings)
    let dimension = rep.dimension.at("source", default: rep.dimension.at("text", default: "?"))
    let title = ("Unresolved axis " + str(position) + " · " + rep.identity
      + "(" + dimension + ")" + if rep.dual { " · dual" } else { "" })
    let visual = source
    source = context if target() == "html" {
      html.elem("mrow", attrs: (title: title, "data-spenso-open-axis": str(position)), visual)
    } else { visual }
    columns.push((source: source, row: rep.row))
  }
  columns
}

#let _qualified-port(rep, ctx, settings) = {
  // Filled positions retain representation shape and polarity. Unresolved
  // AUTO positions use a hollow square instead.
  let port = if rep.class == "inline-metric" {
    sym.square.filled
  } else if rep.class == "self-dual" {
    sym.circle.filled
  } else if rep.dual {
    sym.triangle.filled.r
  } else {
    sym.triangle.filled.l
  }
  if not settings.with-dim { return port }
  math.attach(
    port,
    t: math.attach(_head(ctx, rep.node), b: _visual(ctx, rep.dimension)),
  )
}
#let _qualified-compact-vector(compact, ctx, settings) = {
  let source = math.bold(compact.label)
  let rep = compact.representation
  if not settings.with-dim { return source }
  math.attach(
    source,
    t: math.attach(_head(ctx, rep.node), b: _visual(ctx, rep.dimension)),
  )
}

#let _parentheses(body) = math.lr($ (#body) $)
#let _brackets(body) = math.lr($ [#body] $)
#let _tight(parts) = parts.join()
#let _bra(label) = _tight((math.upright("⟨"), label, math.upright("|")))
#let _ket(label) = _tight((math.upright("|"), label, math.upright("⟩")))
#let _ports(body, bras, kets) = _tight(
  (if bras.len() > 0 { (_bra(bras.join[$,$]),) } else { () })
    + (body,)
    + (if kets.len() > 0 { (_ket(kets.join[$,$]),) } else { () }),
)
#let _call-separator(settings) = if settings.commas {
  _tight(($,$, h(settings.index-gap)))
} else {
  h(settings.index-gap)
}
#let _call-layout(base, columns, settings) = {
  if columns.len() == 0 { return base }
  let top = columns.filter(column => column.row == "top").map(column => column.source)
  let bottom = columns.filter(column => column.row == "bottom").map(column => column.source)
  let separator = _call-separator(settings)
  let body = if bottom.len() == 0 {
    top.join(separator)
  } else if top.len() == 0 {
    _tight(($;$, h(settings.index-gap), bottom.join(separator)))
  } else {
    _tight((
      top.join(separator),
      h(settings.index-gap),
      $;$,
      h(settings.index-gap),
      bottom.join(separator),
    ))
  }
  _tight((base, _parentheses(body)))
}

#let _compact-vector(node, ctx, settings) = {
  if (
    not _is-function(node)
      or not _has-tag(node, "tensor")
      or not _has-tag(node, "rank1")
  ) {
    return none
  }
  let rep = none
  let labels = ()
  for argument in node.arguments {
    if _slot(argument, ctx) != none { return none }
    let candidate = _representation-value(argument, ctx)
    if candidate == none {
      labels.push(argument)
    } else if rep != none {
      return none
    } else {
      rep = candidate
    }
  }
  if rep == none { return none }

  let label = _head(ctx, node)
  let rendered = labels.map(argument => _visual(ctx, argument))
  if settings.symbol-scripts and rendered.len() > 0 {
    label = _row-attachment(
      label,
      rendered.map(source => (source: source, row: "bottom")),
      settings,
    )
  } else if rendered.len() > 0 {
    let separator = if settings.commas { $,$ } else { h(0.15em) }
    label = _tight((label, _parentheses(rendered.join(separator))))
  }
  (label: label, representation: rep)
}

// Generic tensors and specialized heads share contraction and endpoint layout.
#let _render-tensor-arguments(base, arguments, ctx, settings) = {
  let columns = ()
  let ordinary = ()
  let bras = ()
  let kets = ()
  let markers = _chain-markers(arguments)
  let open-columns = _open-port-columns(arguments, ctx, settings)
  for (position, argument) in arguments.enumerate() {
    if markers != none and position in (markers.input, markers.output) { continue }
    if open-columns.at(position) != none {
      columns.push(open-columns.at(position))
      continue
    }
    let slot = _slot(argument, ctx)
    if slot != none {
      columns.push((
        source: _qualified-index(slot, _slot-index(slot, ctx, settings), ctx, settings),
        row: slot.row,
      ))
      continue
    }
    let compact = _compact-vector(argument, ctx, settings)
    if compact != none {
      let rep = compact.representation
      let source = if settings.tensor-layout == "ports" {
        _qualified-port(rep, ctx, settings)
      } else {
        _qualified-compact-vector(compact, ctx, settings)
      }
      columns.push((source: source, row: rep.row))
      if settings.tensor-layout == "ports" {
        if rep.polarity == "ket" { kets.push(compact.label) } else { bras.push(compact.label) }
      }
      continue
    }
    let source = _visual(ctx, argument)
    if settings.symbol-scripts {
      columns.push((source: source, row: "bottom"))
    } else {
      ordinary.push(source)
    }
  }

  if ordinary.len() > 0 {
    let separator = if settings.commas { $,$ } else { h(0.15em) }
    base = _tight((base, _parentheses(ordinary.join(separator))))
  }
  base = if settings.tensor-layout == "call" {
    _call-layout(base, columns, settings)
  } else {
    _row-attachment(base, columns, settings)
  }
  if markers != none and markers.transposed {
    base = math.attach(base, t: math.upright("T"))
  }
  if settings.tensor-layout == "ports" { _ports(base, bras, kets) } else { base }
}

#let _printed-call(ctx, settings) = {
  for (atom, normal, power) in settings.print-calls {
    if ctx.node.at("atom", default: none) == atom {
      let visual = if ctx.power-base { power } else { normal }
      if visual != none { return visual }
    }
  }
  none
}

#let _render-tensor(ctx, settings) = {
  let node = ctx.node
  if node.arguments.len() > 0 {
    let component = node.arguments.last()
    if _is-function(component) and _name(component) == "spenso::cind" and (
      component.arguments.all(index => _natural-index(index) != none)
    ) {
      let base = _head(ctx, node)
      let labels = node.arguments.slice(0, -1).map(argument => _visual(ctx, argument))
      if labels.len() > 0 {
        // Object labels (e.g. the edge of q_e) survive component selection;
        // ordinary tensor parameters remain function arguments in every layout.
        base = if _has-tag(node, "spenso::component-labels:subscript") {
          math.attach(base, b: labels.join($,$))
        } else { _tight((base, _parentheses(labels.join($,$)))) }
      }
      if component.arguments.len() == 0 { return base }
      let coordinates = component.arguments.map(index => _visual(ctx, index)).join($,$)
      if settings.component-style == "array" {
        return _tight((base, math.lr($ [#coordinates] $)))
      }
      let body = math.attach(base, t: coordinates)
      return if ctx.power-base { _parentheses(body) } else { body }
    }
  }
  _render-tensor-arguments(_head(ctx, node), node.arguments, ctx, settings)
}

// A document tag or class attached to a tensor should see the same visual
// arguments that Tydenso itself uses, rather than generic Atom calls such as
// `mink(4, 1)`. The structured `arguments` remain untouched for callers that
// need the exact tree.
#let _tensor-document-context(ctx, settings) = {
  let open-columns = _open-port-columns(ctx.arguments, ctx, settings)
  let visual-arguments = ctx.arguments.enumerate().map(((position, argument)) => {
    if open-columns.at(position) != none { return open-columns.at(position).source }
    let slot = _slot(argument, ctx)
    if slot != none {
      return _qualified-index(slot, _slot-index(slot, ctx, settings), ctx, settings)
    }
    let compact = _compact-vector(argument, ctx, settings)
    if compact != none {
      if settings.tensor-layout == "ports" { return compact.label }
      return _qualified-compact-vector(compact, ctx, settings)
    }
    _visual(ctx, argument)
  })
  let result = ctx
  result.insert("visual-arguments", visual-arguments)
  result.insert("default", () => _render-tensor(ctx, settings))
  result
}

#let _render-gamma(ctx, settings) = {
  let node = ctx.node
  if node.arguments.len() != 3 { return _render-tensor(ctx, settings) }
  let first = node.arguments.at(0)
  let second = node.arguments.at(1)
  let lorentz = node.arguments.at(2)
  let compact = _compact-vector(lorentz, ctx, settings)
  let base = if compact != none { _cancel(compact.label) } else { _head(ctx, node) }
  // The compact momentum fills the Lorentz port; only actual spinor ports
  // receive indices or AUTO squares. Chain markers remain implicit.
  let selected = if compact != none { (first, second) } else { node.arguments }
  _render-tensor-arguments(base, selected, ctx, settings)
}

#let _same-representation(left, right) = (
  left.identity == right.identity
    and left.dimension == right.dimension
    and left.class in ("self-dual", "inline-metric")
)
#let _render-dot(ctx, settings) = {
  if ctx.arguments.len() != 2 { return (ctx.default)() }
  let left = _compact-vector(ctx.arguments.at(0), ctx, settings)
  let right = _compact-vector(ctx.arguments.at(1), ctx, settings)
  if (
    left == none
      or right == none
      or not _same-representation(left.representation, right.representation)
  ) {
    return (ctx.default)()
  }
  // Fence the contraction as one scalar factor, including the last factor
  // where no following-factor hint is available, and as a whole power base.
  let body = _tight((left.label, math.class("normal", $dot$), right.label))
  body = _parentheses(body)
  // A renderer may supply the next-factor hint to separate an implicit
  // multiplier; standalone calls need no trailing gap.
  if ctx.at("followed-by-factor", default: false) and not ctx.power-base {
    body + h(settings.factor-gap)
  } else { body }
}

#let _render-chain(ctx, settings) = {
  if ctx.arguments.len() < 2 { return (ctx.default)() }
  let start = ctx.arguments.at(0)
  let end = ctx.arguments.at(1)
  let body = ctx.arguments.slice(2).map(argument => _visual(ctx, argument))
    .join(h(settings.factor-gap))
  if settings.parens { body = _brackets(body) }

  let columns = ()
  let prefix = none
  let suffix = none
  let open-columns = _open-port-columns((start, end), ctx, settings)
  let compact = _compact-vector(start, ctx, settings)
  let slot = _slot(start, ctx)
  if compact != none {
    prefix = compact.label
    columns.push((
      source: _qualified-port(compact.representation, ctx, settings),
      row: compact.representation.row,
    ))
  } else if open-columns.at(0) != none {
    columns.push(open-columns.at(0))
  } else if slot != none {
    columns.push((
      source: _qualified-index(slot, _slot-index(slot, ctx, settings), ctx, settings),
      row: slot.row,
    ))
  } else {
    prefix = _visual(ctx, start)
  }

  compact = _compact-vector(end, ctx, settings)
  slot = _slot(end, ctx)
  if compact != none {
    suffix = compact.label
    columns.push((
      source: _qualified-port(compact.representation, ctx, settings),
      row: compact.representation.row,
    ))
  } else if open-columns.at(1) != none {
    columns.push(open-columns.at(1))
  } else if slot != none {
    columns.push((
      source: _qualified-index(slot, _slot-index(slot, ctx, settings), ctx, settings),
      row: slot.row,
    ))
  } else {
    suffix = _visual(ctx, end)
  }

  body = _row-attachment(body, columns, settings)
  _tight(
    (if prefix == none { () } else { (_bra(prefix),) })
      + (body,)
      + (if suffix == none { () } else { (_ket(suffix),) }),
  )
}

#let _render-trace(ctx, settings) = {
  if ctx.arguments.len() == 0 { return (ctx.default)() }
  let representation = ctx.arguments.first()
  let payload = ctx.arguments.slice(1)
  let factors = none
  let ordered = false
  if payload.len() == 0 {
    factors = ()
  } else if payload.len() == 1 and _is-function(payload.first(), name: "cyclic") {
    factors = payload.first().arguments
  } else if payload.len() == 1 and _is-function(payload.first(), name: "ordered") {
    factors = payload.first().arguments
    ordered = true
  } else if payload.len() == 1 and _is-function(payload.first(), name: "sym") {
    factors = payload
  } else {
    return (ctx.default)()
  }

  let head = math.op("Tr")
  if settings.with-dim { head = math.attach(head, b: _visual(ctx, representation)) }
  if factors.len() == 0 { return head }
  let body = factors.map(argument => _visual(ctx, argument)).join(h(settings.factor-gap))
  if ordered { body = math.bar.v + h(settings.factor-gap) + body }
  _tight((head, _parentheses(body)))
}

#let _lookup-document-renderer(renderers, keys) = {
  if type(renderers) != dictionary { return none }
  for key in keys {
    if type(key) == str and key in renderers { return renderers.at(key) }
  }
  none
}
#let _invoke-document-renderer(renderer, ctx) = {
  let visual = if type(renderer) == function { renderer(ctx) } else { renderer }
  if type(visual) != content {
    panic("a Tydenso notation renderer must return Typst content")
  }
  if repr(visual.func()) == "equation" and "body" in visual.fields() {
    visual.fields().body
  } else {
    visual
  }
}

// Invariant arguments describe representations, not tensor index positions.
// Keep their degree and separators independent of tensor layout preferences.
#let _color-representation(node, ctx, settings) = {
  let rep = _representation-value(node, ctx)
  if rep == none { return _visual(ctx, node) }
  let label = if rep.identity == "spenso::cof" { $F$ }
    else if rep.identity == "spenso::coad" { $A$ }
    else { _head(ctx, rep.node) }
  if rep.dual { label = math.accent(label, sym.macron) }
  if settings.with-dim {
    let dim = _visual(ctx, rep.dimension)
    label = if settings.symbol-scripts { math.attach(label, b: dim) }
      else { label + math.lr([\[] + dim + [\]]) }
  }
  label
}

#let _color-label(name, settings) = {
  if settings.symbol-scripts {
    (CA: $C_A$, CF: $C_F$, TR: $T_R$, Nc: $N_c$).at(name)
  } else { math.op(name) }
}

#let _color-invariant(ctx, settings, kind) = {
  let args = ctx.arguments
  if args.len() != (if kind == "gram" { 3 } else { 2 }) { return (ctx.default)() }
  let degree = args.first()
  let rep = _representation-value(args.at(1), ctx)
  if (
    settings.invariant-style == "compact" and not settings.with-dim
      and _kind(degree) == "number" and degree.at("source", default: none) == "2"
      and rep != none and not rep.dual
  ) {
    let name = if kind == "cas" and rep.identity == "spenso::cof" { "CF" }
      else if kind == "cas" and rep.identity == "spenso::coad" { "CA" }
      else if kind == "idx" and rep.identity == "spenso::cof" { "TR" }
      else { none }
    if name != none { return _color-label(name, settings) }
  }
  let head = if kind == "cas" { $C$ } else if kind == "idx" { $I$ } else { $G$ }
  let arguments = args.slice(1).map(arg => _color-representation(arg, ctx, settings))
  if settings.symbol-scripts {
    head = math.attach(head, b: _visual(ctx, degree))
  } else {
    head = math.op(kind)
    arguments.insert(0, _visual(ctx, degree))
  }
  head + _parentheses(arguments.join($,$))
}

#let _default-heads = (
  "spenso::gamma": $gamma$,
  "spenso::gamma0": $gamma_0$,
  "spenso::gamma5": $gamma_5$,
  "spenso::projp": $ℙ^+$,
  "spenso::projm": $ℙ^-$,
)

/// Build Tydenso's document-side notation.
///
/// Exact `heads` and `calls` win over package defaults. Call, tag, and class
/// closures receive the common renderer's full context dictionary, including
/// `arguments`, `visual-arguments`, `attachments`, and `render-visual`.
/// Tensor tag and class renderers receive slot-aware visual arguments such as
/// $mu$ rather than the underlying representation call `mink(4, 1)`.
#let notation(
  settings: (:),
  tensor-layout: none,
  component-style: none,
  invariant-style: none,
  with-dim: none,
  parens: none,
  commas: none,
  symbol-scripts: none,
  index-gap: none,
  factor-gap: none,
  heads: (:),
  calls: (:),
  tags: (:),
  classes: (:),
) = {
  let settings = _settings(settings)
  for (key, value) in (
    tensor-layout: tensor-layout,
    component-style: component-style,
    invariant-style: invariant-style,
    with-dim: with-dim,
    parens: parens,
    commas: commas,
    symbol-scripts: symbol-scripts,
    index-gap: index-gap,
    factor-gap: factor-gap,
  ) {
    if value != none { settings.insert(key, value) }
  }
  if settings.tensor-layout not in ("ports", "schoonschip", "call") {
    panic("tensor-layout must be \"ports\", \"schoonschip\", or \"call\"")
  }
  if settings.component-style not in ("superscript", "array") {
    panic("component-style must be \"superscript\" or \"array\"")
  }
  if settings.invariant-style not in ("compact", "explicit") {
    panic("invariant-style must be compact or explicit")
  }
  if settings.commas == none {
    settings.insert("commas", settings.tensor-layout == "call")
  }
  let printed-call = ctx => if ctx.kind == "function" {
    // The common dispatcher may encounter the broad package tensor tag before
    // a later document tag or class on the same symbol. Re-check the complete
    // document layer here so either kind of document override still wins over
    // this package default, independent of Symbolica's tag ordering.
    let renderer = _lookup-document-renderer(tags, ctx.tags)
    if renderer == none {
      renderer = _lookup-document-renderer(classes, ctx.classes)
    }
    let is-tensor = ctx.tags.any(tag => tag in ("tensor", "spenso::tensor"))
    if renderer == none {
      let visual = _printed-call(ctx, settings)
      if visual != none { visual }
      else if is-tensor { _render-tensor(ctx, settings) }
      else { (ctx.default)() }
    } else {
      _invoke-document-renderer(renderer, if is-tensor { _tensor-document-context(ctx, settings) } else { ctx })
    }
  } else {
    (ctx.default)()
  }
  let callback-calls = (:)
  for name in settings.callback-symbols { callback-calls.insert(name, printed-call) }
  let defaults = core.notation(
    heads: _merge(_merge(_default-heads, (
      "spenso::Nc": ctx => _color-label("Nc", settings),
    )), settings.print-heads),
    calls: _merge(callback-calls, (
      "spenso::bracket": ctx => {
        if ctx.arguments.len() == 0 { return (ctx.default)() }
        let body = ctx.arguments.map(argument => {
          let visual = _visual(ctx, argument)
          if _kind(argument) == "sum" { _parentheses(visual) } else { visual }
        }).join(h(settings.factor-gap))
        if ctx.power-base { _parentheses(body) } else { body }
      },
      "spenso::cas": ctx => _color-invariant(ctx, settings, "cas"),
      "spenso::idx": ctx => _color-invariant(ctx, settings, "idx"),
      "spenso::gram": ctx => _color-invariant(ctx, settings, "gram"),
      "spenso::gamma": ctx => _render-gamma(ctx, settings),
      "spenso::dot": ctx => _render-dot(ctx, settings),
      "spenso::chain": ctx => _render-chain(ctx, settings),
      "spenso::trace": ctx => _render-trace(ctx, settings),
    )),
    tags: (
      "spenso::index": ctx => {
        // This tag renderer takes precedence over `fallback-head`, so a symbol
        // index must resolve its portable math display here. Otherwise its
        // internal `spenso_index_<hash>` identifier would be printed.
        if ctx.kind != "function" { return _payload-head(ctx, settings) }
        let settings = _portable-settings(ctx, settings)
        let registered = settings.index-labels.at(ctx.symbol.at("name", default: "?"), default: none)
        if registered == none {
          (ctx.default)()
        } else {
          let label = registered.label
          let arguments = ctx.visual-arguments
          // The first endpoint slot is implicit; higher-spin slots and dummy
          // identifiers remain visible, matching the native index printer.
          if (
            label in ("s", "t") and ctx.arguments.len() == 2
              and _kind(ctx.arguments.at(1)) == "number"
              and ctx.arguments.at(1).at("source", default: none) == "1"
          ) {
            arguments = arguments.slice(0, 1)
          }
          // Use a math symbol, not italic text: text boxes scale incorrectly
          // when this label is itself nested inside a tensor's script.
          let head = registered.visual
          // Math's smallest script style stops shrinking at deeper levels.
          // Keep the numeric identifier subordinate even inside a fraction.
          math.attach(head, b: text(size: 0.75em, arguments.join([.])))
        }
      },
      tensor: printed-call,
      "spenso::tensor": printed-call,
    ),
    fallback-head: ctx => _payload-head(ctx, settings),
  )
  let document = core.notation(
    heads: heads,
    calls: calls,
    tags: tags,
    classes: classes,
  )
  core.merge-notation(defaults, document)
}

/// Construct the built-in Tydenso notation with optional layout settings.
#let default-notation(settings: (:)) = notation(settings: settings)

/// Merge notation layers from least to most specific.
#let merge-notation(..layers) = core.merge-notation(..layers)

/// Render a portable Atom render tree with Tydenso's notation.
///
/// The integration callback is invoked as `annotate(atom, visual, node)`.
/// Custom renderers return only visual content; the common renderer applies the
/// exact full-call metadata afterward.
#let render(
  tree,
  notation: default-notation(),
  annotate: none,
  block: false,
  power-base: false,
) = {
  let body = core.render-tree(tree, notation: notation, annotate: annotate, power-base: power-base)
  if block { math.equation(body, block: true) } else { body }
}
