#import "@preview/parsely:0.1.0"
#import "notation.typ" as tensor-notation

#let _default-grammar = (
  arg: (infix: $,$, assoc: true, prec: 4),
  add: (infix: $+$, prec: 1, assoc: true),
  sub: (infix: $-$, prec: 1),
  plus: (prefix: $+$, prec: 2),
  neg: (prefix: $-$, prec: 2),
  times: (infix: $times$, prec: 2),
  dot: (infix: $dot$, prec: 2),
  factorial: (postfix: $#parsely.tight !$, prec: 3),
  semantic-metadata: (postfix: metadata, prec: 5),
  mul: (infix: $$, prec: 2.5, assoc: true),
  "()": (match: $(#parsely.slot("expr*"))$),
  pow: (match: $#parsely.slot("base")^#parsely.slot("exp")$),
  attach: math.attach,
  accent: math.accent,
  cancel: math.cancel,
  cases: math.cases,
  class: math.class,
  frac: math.frac,
  limits: math.limits,
  lr: math.lr,
  mat: math.mat,
  mid: math.mid,
  overbrace: math.overbrace,
  overbracket: math.overbracket,
  overline: math.overline,
  overparen: math.overparen,
  overshell: math.overshell,
  root: math.root,
  scripts: math.scripts,
  stretch: math.stretch,
  underbrace: math.underbrace,
  underbracket: math.underbracket,
  underline: math.underline,
  underparen: math.underparen,
  undershell: math.undershell,
  vec: math.vec,
  op-call: (match: $op(#parsely.slot("op"))(#parsely.slot("args*"))$),
  call: (match: $#parsely.slot("fn") #parsely.tight (#parsely.slot("body*"))$),
  op: math.op,
)
#let _typst-math = math

#let _leaf(value) = {
  if type(value) == dictionary {
    value
  } else if type(value) == array {
    value.map(_leaf)
  } else if type(value) == str {
    value
  } else if type(value) == content {
    let fields = value.fields()
    if "text" in fields {
      fields.text
    } else if "children" in fields {
      fields.children.map(_leaf).join("")
    } else {
      repr(value)
    }
  } else {
    repr(value)
  }
}

#let _node-to-ast(node) = (
  head: node.head,
  args: node.args,
  slots: node.slots,
)

#let _with-semantic-metadata(grammar) = {
  let enhanced = (
    semantic-metadata: (postfix: metadata, prec: 5),
  )
  for (name, rule) in grammar {
    if name != "semantic-metadata" { enhanced.insert(name, rule) }
  }
  enhanced
}

#let _is-space(value) = {
  if type(value) == str { return value.trim() == "" }
  if type(value) == content {
    if repr(value.func()) == "space" { return true }
    if repr(value.func()) == "symbol" and "text" in value.fields() {
      return value.fields().text.trim() == ""
    }
  }
  false
}

#let _content-positional-fields = (
  attach: ("base",),
  equation: ("body",),
  frac: ("num", "denom"),
  lr: ("body",),
  root: ("index", "radicand"),
)

#let _call-content(fn, fields) = {
  let kind = repr(fn)
  if kind == "sequence" and "children" in fields {
    return fields.children.join()
  }

  let positional = ()
  for field in _content-positional-fields.at(kind, default: ()) {
    if field in fields { positional.push(fields.remove(field)) }
  }
  fn(..positional, ..fields)
}

// Parsely unwraps the outer equation, but none within a larger expression. Such
// an equation, like a result of `to-typst`, becomes an attachment without
// scripts, which keeps its terms together as one factor.
#let _trim-math(value, outer: false) = {
  let trim-array(values) = {
    let values = values.map(value => _trim-math(value))
    while values.len() > 0 and _is-space(values.first()) {
      values = values.slice(1)
    }
    while values.len() > 0 and _is-space(values.last()) {
      values = values.slice(0, values.len() - 1)
    }
    values
  }

  if type(value) == array { return trim-array(value) }
  if type(value) != content { return value }

  let kind = repr(value.func())
  if kind == "equation" and not outer {
    return _typst-math.attach(_trim-math(value.body))
  }
  if kind != "sequence" and kind not in _content-positional-fields {
    return value
  }

  let fields = (:)
  for (key, field) in value.fields() {
    fields.insert(key, _trim-math(field))
  }
  _call-content(value.func(), fields)
}

#let _ast-bytes(equation, grammar) = {
  let parsed = parsely.parse(_trim-math(equation, outer: true), _with-semantic-metadata(grammar))
  let tree = parsely.walk(parsed.tree, post: _node-to-ast, leaf: _leaf)
  cbor.encode(tree)
}

#let _display-leaf(value) = {
  if type(value) == content and repr(value.func()) == "text" {
    return (
      head: "text",
      args: (value.fields().at("text", default: ""),),
      slots: (:),
    )
  }
  _leaf(value)
}

#let _display-ast-bytes(equation, grammar) = {
  let parsed = parsely.parse(_trim-math(equation, outer: true), _with-semantic-metadata(grammar))
  let tree = parsely.walk(parsed.tree, post: _node-to-ast, leaf: _display-leaf)
  cbor.encode(tree)
}

#let _from-math(engine, equation, grammar: none, namespace: none) = {
  let grammar = if grammar == none { engine.grammar } else { grammar }
  let namespace = if namespace == none { engine.namespace } else { namespace }
  engine.plugin.from_ast(_ast-bytes(equation, grammar), cbor.encode(namespace))
}
#let _namespace(engine, namespace) = if namespace == none { engine.namespace } else { namespace }

#let _decompress-bundled(path) = plugin("tydenso-inflate.wasm").decompress(
  read(path, encoding: none),
)
#let _bundled-plugin() = plugin(_decompress-bundled("tydenso.wasm.zlib"))

#let _default-representation-index-row(name, namespace) = if (
  name == "spenso::bis" or (name == "bis" and namespace == "spenso")
) { "bottom" } else { "top" }

#let _builtin-representation-index-palettes = (
  "spenso::mink": ("mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega"),
  "spenso::euc": ("i", "j", "k", "l", "m", "n", "r", "s"),
  "spenso::lor": ("mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega"),
  "spenso::bis": ("a", "b", "c", "d", "e", "f"),
  "spenso::spf": ("alpha", "beta", "gamma", "delta"),
  "spenso::cof": ("i", "j", "k", "l", "m", "n", "r", "s"),
  "spenso::coad": ("a", "b", "c", "d", "e", "f"),
  "spenso::cos": ("I", "J", "K", "L", "M", "N", "R", "S"),
)

#let _default-representation-indices(name, namespace) = {
  let canonical = if name.contains("::") { name } else { namespace + "::" + name }
  _builtin-representation-index-palettes.at(canonical, default: none)
}

#let _plain-representation(value) = (
  kind: "representation",
  name: value.name,
  namespace: value.namespace,
  dimension: value.dimension,
  self-dual: value.self-dual,
  is-dual: value.is-dual,
  indices: value.at("indices", default: none),
  index-start: value.at("index-start", default: 1),
  index-row: value.at(
    "index-row",
    default: _default-representation-index-row(value.name, value.namespace),
  ),
)

#let _contains-raw-math(value) = {
  if type(value) == array {
    return value.any(_contains-raw-math)
  }
  if type(value) != content { return false }

  let kind = repr(value.func())
  if kind == "raw" { return true }
  if kind == "equation" {
    return _contains-raw-math(value.fields().at("body", default: none))
  }
  if kind == "sequence" {
    return _contains-raw-math(value.fields().at("children", default: ()))
  }
  false
}

#let _portable-index(engine, value) = {
  if type(value) == content {
    if _contains-raw-math(value) {
      panic(
        "manual index math resolved to a non-math Typst value; " +
        "a local binding may shadow the symbol (use a string such as \"mu\", " +
        "or qualify literal math as $std.sym.mu$)",
      )
    }
    return (
      kind: "display-index",
      version: 1,
      ast: _display-ast-bytes(value, engine.grammar),
    )
  }
  value
}

#let _portable-indices(engine, values) = {
  if values == none { none } else { values.map(value => _portable-index(engine, value)) }
}

#let _portable(engine, value) = {
  if type(value) == dictionary and value.at("kind", default: none) == "representation" {
    return (
      kind: "representation",
      name: value.name,
      namespace: value.namespace,
      dimension: _portable(engine, value.dimension),
      self-dual: value.self-dual,
      is-dual: value.is-dual,
      indices: _portable-indices(engine, value.at("indices", default: none)),
      index-start: value.at("index-start", default: 1),
      index-row: value.at(
        "index-row",
        default: _default-representation-index-row(value.name, value.namespace),
      ),
    )
  }
  if type(value) == dictionary and value.at("kind", default: none) == "slot" {
    return (
      kind: "slot",
      representation: _portable(engine, value.representation),
      index: _portable-index(engine, value.index),
      dual: value.dual,
    )
  }
  if type(value) == array {
    return value.map(item => _portable(engine, item))
  }
  if type(value) == dictionary {
    let result = (:)
    for (key, item) in value {
      if type(item) != function {
        result.insert(key, _portable(engine, item))
      }
    }
    return result
  }
  if type(value) == content {
    return _from-math(engine, value)
  }
  value
}

#let _construct(engine, value) = engine.plugin.construct(cbor.encode(_portable(engine, value)))

#let _portable-tensor-argument(engine, value) = {
  if type(value) == content {
    return (
      kind: "display-math",
      version: 1,
      ast: _display-ast-bytes(value, engine.grammar),
    )
  }
  _portable(engine, value)
}

#let _payload(engine, value, label: "expression") = {
  if type(value) == bytes { return value }
  if type(value) == content { return _from-math(engine, value) }
  if type(value) in (int, float, str, dictionary) { return _construct(engine, value) }
  panic(label + " must be an Atom payload, annotated math, or a Tydenso constructor value")
}

#let _slot(representation, index, dual: none) = (
  kind: "slot",
  representation: _plain-representation(representation),
  index: index,
  dual: if dual == none { representation.is-dual } else { dual },
)

#let _as-slot(representation, value, dual: none) = {
  if type(value) == dictionary and value.at("kind", default: none) == "slot" {
    value
  } else {
    _slot(representation, value, dual: dual)
  }
}

#let _atom-envelope(atom, semantic) = (
  protocol: "symbolica",
  version: 1,
  kind: "atom",
  atom: atom,
  semantic: semantic,
)

#let _annotated-visual(atom, visual, semantic) = {
  _typst-math.attach(visual) + metadata(_atom-envelope(atom, semantic))
}

#let _annotated(engine, atom, semantic) = {
  let tree = cbor(engine.plugin.render_tree(atom))
  let visual = tensor-notation.render(
    tree,
    notation: engine.notation,
  )
  _annotated-visual(atom, visual, _portable(engine, semantic))
}

#let _validate-tags(tags) = {
  if type(tags) != array or not tags.all(tag => type(tag) == str) {
    panic("tags must be an array of strings")
  }
  for (index, tag) in tags.enumerate() {
    let parts = tag.split("::")
    if parts.len() < 2 or parts.any(part => part == "") {
      panic("tags must use canonical namespaced names such as model::positive")
    }
    if tag in tags.slice(0, index) {
      panic("tags must not contain duplicates")
    }
  }
}

#let _call(
  engine,
  name,
  arguments,
  namespace: "spenso",
  symmetric: false,
  antisymmetric: false,
  cycle-symmetric: false,
  linear: false,
  semantic-kind: "tensor",
  tags: (),
) = {
  _validate-tags(tags)
  let constructor = (
    kind: "call",
    name: name,
    namespace: namespace,
    arguments: arguments,
    symmetric: symmetric,
    antisymmetric: antisymmetric,
    cycle-symmetric: cycle-symmetric,
    linear: linear,
    tags: tags,
  )
  let atom = _construct(engine, constructor)
  _annotated(engine, atom, (
    kind: semantic-kind,
    name: name,
    namespace: namespace,
    arguments: arguments,
    symmetric: symmetric,
    antisymmetric: antisymmetric,
    cycle-symmetric: cycle-symmetric,
    linear: linear,
    tags: tags,
  ))
}

#let _symbol(engine, name, namespace: "spenso", tags: ()) = {
  if type(name) != str { panic("symbol name must be a string") }
  _validate-tags(tags)
  let constructor = (
    kind: "symbol",
    name: name,
    namespace: namespace,
    tags: tags,
  )
  let atom = _construct(engine, constructor)
  _annotated(engine, atom, (
    kind: "symbol",
    name: name,
    namespace: namespace,
    tags: tags,
  ))
}

#let _function(engine, name, namespace: "spenso", tags: ()) = {
  if type(name) != str { panic("function name must be a string") }
  _validate-tags(tags)
  (..arguments) => {
    if arguments.named().len() > 0 {
      panic("symbolic function calls accept only positional arguments")
    }
    _call(
      engine,
      name,
      arguments.pos(),
      namespace: namespace,
      semantic-kind: "function-call",
      tags: tags,
    )
  }
}

#let _tensor(
  engine,
  name,
  rank-one: false,
  namespace: "spenso",
  symmetric: false,
  antisymmetric: false,
  cycle-symmetric: false,
  linear: false,
  tags: (),
) = {
  if type(name) != str { panic("tensor name must be a string") }
  _validate-tags(tags)
  (..arguments) => {
    if arguments.named().len() > 0 {
      panic("tensor calls accept only positional arguments")
    }
    let kind = if rank-one { "vector" } else { "tensor" }
    let arguments = arguments.pos().map(
      argument => _portable-tensor-argument(engine, argument),
    )
    let constructor = (
      kind: kind,
      name: name,
      namespace: namespace,
      arguments: arguments,
      symmetric: symmetric,
      antisymmetric: antisymmetric,
      cycle-symmetric: cycle-symmetric,
      linear: linear,
      tags: tags,
    )
    let atom = _construct(engine, constructor)
    _annotated(engine, atom, constructor)
  }
}

#let _dot(engine, left, right) = _call(
  engine,
  "dot",
  (left, right),
  semantic-kind: "dot-product",
)

#let _gamma-slot(value, representation, position) = {
  let expected = if representation == "bis" { "bispinor slot" } else { "Minkowski slot" }
  if type(value) != dictionary or value.at("kind", default: none) != "slot" {
    panic("gamma " + position + " argument must be a " + expected)
  }

  let actual = value.at("representation", default: none)
  if (
    type(actual) != dictionary
    or actual.at("namespace", default: none) != "spenso"
    or actual.at("name", default: none) != representation
    or (representation == "bis" and actual.at("dimension", default: none) != 4)
  ) {
    panic("gamma " + position + " argument must be a " + expected)
  }
  value
}

#let _gamma(engine, arguments) = {
  let atom-arguments = if arguments.len() == 1 {
    // A chain factor abbreviates its two storage-order bispinor ports with
    // Spenso's literal `in` and `out` marker symbols.
    ("in", "out", arguments.at(0))
  } else if arguments.len() == 3 {
    // Explicit calls use the Atom and representation storage order directly:
    // `(spinor-in, spinor-out, lorentz)`.
    (
      _gamma-slot(arguments.at(0), "bis", "first"),
      _gamma-slot(arguments.at(1), "bis", "second"),
      _gamma-slot(arguments.at(2), "mink", "third"),
    )
  } else {
    panic("gamma needs one Lorentz chain argument or two spinor endpoints followed by one Lorentz argument")
  }
  // Idenso has already registered this head with its tensor tag, linearity,
  // and custom printer. Parsing the existing symbol preserves that definition.
  // `gamma` is also a Symbolica builtin. Qualifying the Idenso head avoids
  // Symbolica's parser resolving this constructor to `symbolica::gamma`.
  _call(engine, "spenso::gamma", atom-arguments, semantic-kind: "gamma")
}

#let _spinor-factor(engine, name, endpoints) = {
  if endpoints.len() not in (0, 2) {
    panic(name + " needs either no arguments or two spinor endpoints")
  }
  let arguments = if endpoints.len() == 0 { ("in", "out") } else { endpoints }
  _call(engine, name, arguments, semantic-kind: name)
}

#let _chain(engine, start, end, factors) = _call(
  engine,
  "chain",
  (start, end) + factors,
  semantic-kind: "chain",
)

#let _cyclic(engine, factors) = _call(
  engine,
  "cyclic",
  factors,
  semantic-kind: "cyclic-projector",
)

#let _trace(engine, representation, factors) = {
  if factors.len() > 1 {
    panic("trace accepts one cyclic(...) payload, not a raw factor list")
  }
  if factors.len() == 1 {
    let projector = cbor(engine.plugin.inspect(_payload(engine, factors.first())))
    if projector.at("name", default: none) not in ("spenso::cyclic", "spenso::ordered") {
      panic("a non-empty trace must wrap its factors with cyclic(...) or ordered(...)")
    }
  }
  _call(
    engine,
    "trace",
    (representation,) + factors,
    semantic-kind: "trace",
  )
}

#let _representation(
  engine,
  name,
  dimension,
  namespace: "spenso",
  self-dual: false,
  is-dual: false,
  indices: none,
  index-start: 1,
  index-row: none,
) = {
  let resolved-indices = if indices == none {
    _default-representation-indices(name, namespace)
  } else {
    indices
  }
  if resolved-indices != none {
    if type(resolved-indices) != array or resolved-indices.len() == 0 {
      panic("indices must be a non-empty array, or none for the representation default")
    }
    if not resolved-indices.all(index => type(index) in (content, str, int)) {
      panic("indices must contain only Typst math content, strings, or integers")
    }
  }
  if type(index-start) != int or index-start < 0 {
    panic("index-start must be a non-negative integer")
  }
  if resolved-indices == none and index-start != 1 {
    panic("index-start requires an indices palette")
  }
  let index-row = if index-row == none {
    _default-representation-index-row(name, namespace)
  } else {
    index-row
  }
  if index-row not in ("top", "bottom") {
    panic("index-row must be \"top\" or \"bottom\"")
  }
  let descriptor = (
    kind: "representation",
    name: name,
    namespace: namespace,
    dimension: dimension,
    self-dual: self-dual,
    is-dual: is-dual,
    // Both orientations share one canonical representation head. The slot's
    // `dual` flag is the only algebraic variance marker.
    indices: resolved-indices,
    index-start: index-start,
    index-row: index-row,
  )
  (
    ..descriptor,
    slot: (index, dual: none) => _slot(descriptor, index, dual: dual),
    dual: () => _representation(
      engine,
      descriptor.name,
      dimension,
      namespace: namespace,
      self-dual: self-dual,
      is-dual: if self-dual { false } else { not is-dual },
      indices: resolved-indices,
      index-start: index-start,
      index-row: index-row,
    ),
    metric: (first, second) => _call(engine, "g", (
      _as-slot(descriptor, first),
      _as-slot(descriptor, second),
    )),
    identity: (first, second) => _call(engine, "id", (
      _as-slot(descriptor, first),
      _as-slot(descriptor, second),
    )),
    flat: (first, second) => _call(engine, "flat", (
      _as-slot(descriptor, first),
      _as-slot(descriptor, second),
    )),
  )
}

#let _print-settings(
  preset: "typst",
  with-dim: none,
  parens: none,
  commas: none,
  index-subscripts: none,
  symbol-scripts: none,
) = {
  assert(preset in ("typst", "compact"), message: "preset must be 'typst' or 'compact'")
  let defaults = if preset == "typst" {
    (with-dim: false, parens: true, commas: false, index-subscripts: true, symbol-scripts: true)
  } else {
    (with-dim: false, parens: true, commas: false, index-subscripts: false, symbol-scripts: false)
  }
  (
    preset: preset,
    with-dim: if with-dim == none { defaults.with-dim } else { with-dim },
    parens: if parens == none { defaults.parens } else { parens },
    commas: if commas == none { defaults.commas } else { commas },
    index-subscripts: if index-subscripts == none { defaults.index-subscripts } else { index-subscripts },
    symbol-scripts: if symbol-scripts == none { defaults.symbol-scripts } else { symbol-scripts },
  )
}

#let _render-semantic(node) = (
  kind: "render-node",
  node-kind: node.at("kind", default: none),
  symbol: node.at("symbol", default: none),
)

#let _resolve-notation(engine, settings: none, notation: none) = {
  if settings != none and notation != none {
    panic("pass either settings or notation to to-typst, not both")
  }
  if notation != none { return notation }
  if settings != none { return tensor-notation.default-notation(settings: settings) }
  engine.notation
}

#let _to-typst(
  engine,
  expression,
  settings: none,
  notation: none,
  block: false,
) = {
  let atom = _payload(engine, expression)
  let tree = cbor(engine.plugin.render_tree(atom))
  let body = tensor-notation.render(
    tree,
    notation: _resolve-notation(
      engine,
      settings: settings,
      notation: notation,
    ),
    annotate: (exact, visual, node) => _annotated-visual(
      exact,
      visual,
      _render-semantic(node),
    ),
  )
  // In running text, a bare math body would become one equation per factor,
  // with the operators between them set as text.
  _typst-math.equation(body, block: block)
}

#let _to-string(engine, expression, settings: _print-settings(preset: "compact")) = str(
  engine.plugin.to_string(cbor.encode((
    expr: _payload(engine, expression),
    settings: settings,
  ))),
)

// Encode the options which hold Tydenso values. The plugin owns the defaults
// and validates every name, value, and combination.
#let _simplify-algebra(engine, expression, options) = {
  let symbol(name, value) = _payload(
    engine,
    // The empty call of a vector function carries its tagged head.
    if type(value) == std.function { value() } else { value },
    label: name,
  )
  for (name, value) in options {
    if value == none { continue }
    if name == "representations" {
      options.insert(name, _portable(engine, value))
    } else if name in ("bmhv-dimension", "bmhv-hat-dimension") {
      options.insert(name, symbol(name, value))
    } else if name == "bmhv-four-dimensional" and type(value) == array {
      options.insert(name, value.map(vector => symbol(name, vector)))
    }
  }
  engine.plugin.simplify_algebra(_payload(engine, expression), cbor.encode(options))
}

#let _inspect(engine, expression) = cbor(engine.plugin.inspect(_payload(engine, expression)))

/// Returns a dictionary of Tydenso functions bound to a single engine.
/// It includes tensor constructors, math renderers, CBOR inspection, and
/// Idenso transformations.
///
/// Use `init` to load a compatible plugin or set local defaults. A local
/// notation can include dimensions without changing the imported functions.
///
/// ```example
/// #let local = init(
///   source: none, namespace: "local",
///   notation: notation(with-dim: true),
/// )
/// #let v = (local.vector)("v")
/// #let e = v(slot(M, 1))
/// <<<#(local.to-typst)(e)
/// >>>#pair("ordinary", to-typst(e), "local", (local.to-typst)(e))
/// ```
///
/// A custom grammar can define $⊕$ as addition for all expressions
/// parsed by the local engine.
///
/// ```example
/// #let rules = (
///   add: (infix: $⊕$, prec: 1, assoc: true),
/// )
/// #let local = init(grammar: rules)
/// #let sum = (local.math)($x ⊕ x$)
/// <<<#to-typst(sum)
/// >>>#change($x ⊕ x$, to-typst(sum))
/// ```
///
/// -> dictionary
#let init(
  /// Default namespace for symbols parsed from Typst math.
  /// -> str
  namespace: "spenso",
  /// Source of the WebAssembly engine.
  ///
  /// - `none` loads the bundled, compressed WebAssembly engine.
  /// - A string gives the path to a compatible plugin.
  /// - Bytes supply the uncompressed module directly.
  /// -> str | bytes | none
  source: none,
  /// Parser grammar used by `math` unless it receives an explicit override.
  /// -> dictionary
  grammar: _default-grammar,
  /// Default notation for constructors and `to-typst`.
  /// -> dictionary
  notation: tensor-notation.default-notation(),
) = {
  let plugin-module = if source == none { _bundled-plugin() } else { plugin(source) }
  let engine = (
    plugin: plugin-module,
    grammar: grammar,
    namespace: namespace,
    notation: notation,
  )
  (
    plugin: plugin-module,
    math: (equation, grammar: none, namespace: none) => _from-math(
      engine,
      equation,
      grammar: grammar,
      namespace: namespace,
    ),
    atom: value => _payload(engine, value),
    construct: value => _construct(engine, value),
    symbol: (name, namespace: none, tags: ()) => _symbol(
      engine, name, namespace: _namespace(engine, namespace), tags: tags,
    ),
    function: (name, namespace: none, tags: ()) => _function(
      engine, name, namespace: _namespace(engine, namespace), tags: tags,
    ),
    tensor: (name, namespace: none, symmetric: false, antisymmetric: false, cycle-symmetric: false, linear: false, tags: ()) => _tensor(
      engine, name,
      namespace: _namespace(engine, namespace),
      symmetric: symmetric,
      antisymmetric: antisymmetric,
      cycle-symmetric: cycle-symmetric,
      linear: linear,
      tags: tags,
    ),
    vector: (name, namespace: none, linear: false, tags: ()) => _tensor(
      engine, name,
      rank-one: true,
      namespace: _namespace(engine, namespace),
      linear: linear,
      tags: tags,
    ),
    dot: (left, right) => _dot(engine, left, right),
    gamma: (..arguments) => _gamma(engine, arguments.pos()),
    gamma0: (..endpoints) => _spinor-factor(engine, "gamma0", endpoints.pos()),
    gamma5: (..endpoints) => _spinor-factor(engine, "gamma5", endpoints.pos()),
    projp: (..endpoints) => _spinor-factor(engine, "projp", endpoints.pos()),
    projm: (..endpoints) => _spinor-factor(engine, "projm", endpoints.pos()),
    chain: (start, end, ..factors) => _chain(
      engine, start, end, factors.pos(),
    ),
    cyclic: (..factors) => _cyclic(engine, factors.pos()),
    trace: (representation, ..factors) => _trace(
      engine, representation, factors.pos(),
    ),
    representation: (name, dimension, namespace: none, self-dual: false, is-dual: false, indices: none, index-start: 1, index-row: none) => _representation(
      engine, name, dimension,
      namespace: _namespace(engine, namespace),
      self-dual: self-dual,
      is-dual: is-dual,
      indices: indices,
      index-start: index-start,
      index-row: index-row,
    ),
    mink: dimension => _representation(engine, "mink", dimension, self-dual: true),
    euc: dimension => _representation(engine, "euc", dimension, self-dual: true),
    lor: dimension => _representation(engine, "lor", dimension),
    bis: dimension => _representation(engine, "bis", dimension, self-dual: true),
    spf: dimension => _representation(engine, "spf", dimension),
    cof: dimension => _representation(engine, "cof", dimension),
    coad: dimension => _representation(engine, "coad", dimension, self-dual: true),
    cos: dimension => _representation(engine, "cos", dimension),
    slot: (representation, index, dual: none) => _slot(representation, index, dual: dual),
    metric: (representation, first, second) => _call(engine, "g", (
      _as-slot(representation, first), _as-slot(representation, second),
    )),
    identity-tensor: (representation, first, second) => _call(engine, "id", (
      _as-slot(representation, first), _as-slot(representation, second),
    )),
    flat-tensor: (representation, first, second) => _call(engine, "flat", (
      _as-slot(representation, first), _as-slot(representation, second),
    )),
    dual-representation: representation => (representation.dual)(),
    add: (..terms) => _construct(engine, (kind: "sum", terms: terms.pos())),
    mul: (..factors) => _construct(engine, (kind: "product", factors: factors.pos())),
    neg: expression => _construct(engine, (kind: "negative", expression: expression)),
    sub: (left, right) => _construct(engine, (
      kind: "sum",
      terms: (left, (kind: "negative", expression: right)),
    )),
    div: (numerator, denominator) => _construct(engine, (
      kind: "product",
      factors: (
        numerator,
        (kind: "power", base: denominator, exponent: -1),
      ),
    )),
    pow: (base, exponent) => _construct(engine, (
      kind: "power", base: base, exponent: exponent,
    )),
    print-settings: (preset: "typst", with-dim: none, parens: none, commas: none, index-subscripts: none, symbol-scripts: none) => _print-settings(
      preset: preset,
      with-dim: with-dim,
      parens: parens,
      commas: commas,
      index-subscripts: index-subscripts,
      symbol-scripts: symbol-scripts,
    ),
    to-typst: (expression, settings: none, notation: none, block: false) => _to-typst(
      engine,
      expression,
      settings: settings,
      notation: notation,
      block: block,
    ),
    to-string: (expression, settings: _print-settings(preset: "compact")) => _to-string(engine, expression, settings: settings),
    inspect: expression => _inspect(engine, expression),
    cook-function: expression => plugin-module.cook_function(_payload(engine, expression)),
    cook-indices: expression => plugin-module.cook_indices(_payload(engine, expression)),
    dirac-adjoint: expression => plugin-module.dirac_adjoint(_payload(engine, expression)),
    list-dangling: expression => cbor(plugin-module.list_dangling(_payload(engine, expression))),
    simplify-algebra: (expression, ..options) => {
      assert.eq(options.pos().len(), 0, message: "simplify-algebra options must be named")
      _simplify-algebra(engine, expression, options.named())
    },
    contract: expression => plugin-module.contract(_payload(engine, expression)),
    to-dots: expression => plugin-module.to_dots(_payload(engine, expression)),
    undo-dots: expression => plugin-module.undo_dots(_payload(engine, expression)),
    wrap-dummies: (expression, header) => plugin-module.wrap_dummies(
      _payload(engine, expression), _payload(engine, header, label: "header"),
    ),
    wrap-indices: (expression, header) => plugin-module.wrap_indices(
      _payload(engine, expression), _payload(engine, header, label: "header"),
    ),
  )
}

#let _default-engine() = init()

/// Parses Typst math and returns the exact Symbolica Atom as bytes.
///
/// Interpolate scalars with `#mass` and tensor calls with `#F(mu, nu)`.
/// For `symbol`, `function`, `tensor`, `vector`, and named tensor
/// constructors, the parser reads the Atom from the attached metadata.
///
/// ```example
/// #let mass = symbol("m", namespace: "model")
/// #let shell = math($#p(slot(M, 1))^2 - #mass^2$)
/// #to-typst(shell)
/// ```
///
/// The grammar and namespace can be overridden for a single expression.
/// The namespace qualifies unannotated symbols for subsequent notation rules.
///
/// ```example
/// #let rules = (add: (infix: $⊕$, prec: 1, assoc: true),)
/// #let e = math($x ⊕ x$, grammar: rules, namespace: "lab")
/// #let style = notation(heads: ("lab::x": $xi$))
/// <<<#to-typst(e, notation: style)
/// >>>#change($x ⊕ x$, to-typst(e, notation: style))
/// ```
///
/// A call written directly in math, such as `math($gamma(...)$)`, uses
/// literal Atom syntax. The parser preserves argument order without
/// inferring a tensor signature. Use the storage order
/// `gamma(bispinor, bispinor, lorentz)` or interpolate `#gamma(a, b, mu)`.
///
/// -> bytes
#let math(
  /// Math content, normally written as `$...$`.
  /// -> content
  equation,
  /// Grammar for this expression. With `none`, the engine's grammar applies.
  /// -> dictionary | none
  grammar: none,
  /// Namespace for unannotated symbols. With `none`, the engine's default applies.
  /// -> str | none
  namespace: none,
) = (_default-engine().math)(equation, grammar: grammar, namespace: namespace)

/// Converts annotated math, a number, a string, a slot, a representation,
/// or an existing Atom payload to Atom bytes. The result can be reused
/// directly in algebraic operations.
///
/// ```example
/// #let v = p(i)
/// #let saved = atom(v)
/// #let twice = add(saved, saved)
/// <<<#to-typst(twice)
/// >>>#change(to-typst(v), to-typst(twice))
/// ```
///
/// -> bytes
#let atom(value) = (_default-engine().atom)(value)

/// Creates a callable tensor name. Arguments can be slots, representations,
/// scalars, math labels, or compatible Atom payloads. A non-slot argument
/// such as `$x + y$` denotes one label. Use `math($x + y$)` for a symbolic sum.
///
/// Symbolica applies permutation symmetry when combining terms. Exchanging
/// two arguments of an antisymmetric tensor reverses its sign.
///
/// ```example
/// #let S = tensor("S", symmetric: true)
/// #let F = tensor("F", antisymmetric: true)
/// #let both(T) = add(T(i, j), T(j, i))
/// <<<#to-typst(both(S))
/// >>>#pair("symmetric", to-typst(both(S)), "antisymmetric", to-typst(both(F)))
/// ```
///
/// Cyclic symmetry identifies rotations of the argument list. An arbitrary
/// exchange of two entries can still change the value.
///
/// ```example
/// #let C = tensor("C", cycle-symmetric: true)
/// #let turn = sub(C(i, j, k), C(j, k, i))
/// #let swap = sub(C(i, j, k), C(i, k, j))
/// <<<#to-typst(turn)
/// >>>#pair("rotate", to-typst(turn), "exchange", to-typst(swap))
/// ```
///
/// A linear tensor distributes over a sum in an argument.
///
/// ```example
/// #let L = tensor("L", linear: true)
/// #let e = L(math($x + y$), i)
/// <<<#to-typst(e)
/// >>>#change($L_(x+y)^i$, to-typst(e))
/// ```
///
/// A namespace distinguishes tensors with the same short name. A shared
/// tag applies a single notation rule to a family of tensors.
///
/// ```example
/// #let Z = tensor("Z", namespace: "lab", tags: ("lab::field",))
/// #let style = notation(tags: (
///   "lab::field": ctx => text(blue, (ctx.default)()),
/// ))
/// <<<#to-typst(Z(i, j), notation: style)
/// >>>#pair(inspect(Z(i, j)).name, to-typst(Z(i, j)), "lab::field", to-typst(Z(i, j), notation: style))
/// ```
///
/// As in Spenso's `TensorName`, the symmetry belongs to the Symbolica
/// symbol. Set at most one of `symmetric`, `antisymmetric`, and
/// `cycle-symmetric`. The `linear` attribute is independent.
///
/// -> function
#let tensor(
  /// Tensor name.
  /// -> str
  name,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Whether the tensor is invariant under all permutations of its arguments.
  /// -> bool
  symmetric: false,
  /// Whether swapping two arguments reverses the sign.
  /// -> bool
  antisymmetric: false,
  /// Whether the tensor is invariant under cyclic permutations.
  /// -> bool
  cycle-symmetric: false,
  /// Whether the tensor is linear.
  /// -> bool
  linear: false,
  /// Distinct namespaced tags such as `"model::kinematic"`, stored
  /// in the expression's metadata.
  /// -> array
  tags: (),
) = (_default-engine().tensor)(
  name,
  namespace: namespace,
  symmetric: symmetric,
  antisymmetric: antisymmetric,
  cycle-symmetric: cycle-symmetric,
  linear: linear,
  tags: tags,
)

/// Creates a callable rank-one tensor name. Spenso's default notation
/// displays the slot as an abstract index and the other arguments as
/// subscripts.
///
/// A math label can include accents, fractions, attachments, and arithmetic.
/// The entire label is opaque to Symbolica. For a linear vector, wrapping
/// a sum in `math` allows Symbolica to distribute the vector over its terms.
///
/// ```example
/// #let v = vector("v", namespace: "lab", linear: true)
/// #let label = v($arrow(x + y)$, i)
/// #let sum = v(math($x + y$), i)
/// <<<#to-typst(sum)
/// >>>#pair("one label", to-typst(label), "linear sum", to-typst(sum))
/// ```
///
/// A tag such as `"lab::momentum"` selects a family of vectors for
/// a common notation rule.
///
/// ```example
/// #let r = vector("r", tags: ("lab::momentum",))
/// #let style = notation(tags: (
///   "lab::momentum": ctx => text(blue, (ctx.default)()),
/// ))
/// #to-typst(add(p(i), r(i)), notation: style)
/// ```
///
/// -> function
#let vector(
  /// Vector name.
  /// -> str
  name,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Whether the vector is linear.
  /// -> bool
  linear: false,
  /// Distinct namespaced tags such as `"model::kinematic"`, stored
  /// in the expression's metadata.
  /// -> array
  tags: (),
) = (_default-engine().vector)(
  name,
  namespace: namespace,
  linear: linear,
  tags: tags,
)

/// Builds the compact Spenso scalar product `dot(left, right)`.
/// For Schoonschip notation, pass a representation in place of the
/// explicit slot on each rank-one tensor. With `M = mink(4)`,
/// `dot(p(M), q(M))` produces the Atom `dot(p(mink(4)),q(mink(4)))`.
/// Optional leg numbers remain arguments of the vectors.
///
/// ```example
/// #let plain = dot(p(M), q(M))
/// #let labelled = dot(p(1, M), q(2, M))
/// <<<#to-typst(labelled)
/// >>>#pair("plain", to-typst(plain), "labelled", to-typst(labelled))
/// ```
///
/// -> content
#let dot(left, right) = (_default-engine().dot)(left, right)

/// Builds an Idenso gamma matrix, either on its own or as a chain factor.
///
/// - `gamma(mu)` inserts the chain placeholders `in` and `out` to
///   form the Atom `gamma(in,out,lorentz)`.
/// - `gamma(a, b, mu)` uses explicit slots in the same order as the Atom.
///   The first two must belong to `bis(4)` and the third to `mink(d)`.
///   Putting the Lorentz slot first is an error.
///
/// ```example
/// #let mu = slot(M, 1)
/// #let factor = gamma(mu)
/// #let explicit = gamma(a, b, mu)
/// <<<#to-typst(explicit)
/// >>>#pair("one argument", to-typst(factor), "three arguments", to-typst(explicit))
/// ```
///
/// -> content
#let gamma(..arguments) = (
  _default-engine().gamma
)(..arguments)

/// Builds the spinor factor $gamma_0$.
///
/// In a chain, `gamma0()` uses Spenso's implicit `in` and `out` markers.
/// Pass two explicit spinor slots to display the endpoint indices.
///
/// ```example
/// #let factor = gamma0()
/// #let explicit = gamma0(a, b)
/// <<<#to-typst(explicit)
/// >>>#pair("chain factor", to-typst(factor), "explicit slots", to-typst(explicit))
/// ```
///
/// -> content
#let gamma0(..endpoints) = (_default-engine().gamma0)(..endpoints)

/// Builds the spinor factor $gamma_5$. Use `gamma5()` in a chain or
/// `gamma5(a, b)` for two explicit spinor endpoints.
///
/// ```example
/// #let factor = gamma5()
/// #let explicit = gamma5(a, b)
/// <<<#to-typst(explicit)
/// >>>#pair("chain factor", to-typst(factor), "explicit slots", to-typst(explicit))
/// ```
///
/// -> content
#let gamma5(..endpoints) = (_default-engine().gamma5)(..endpoints)

/// Builds the positive-chirality spinor projector. Use `projp()` in a
/// chain or pass two spinor endpoints.
///
/// ```example
/// #let factor = projp()
/// #let explicit = projp(a, b)
/// <<<#to-typst(explicit)
/// >>>#pair("chain factor", to-typst(factor), "explicit slots", to-typst(explicit))
/// ```
///
/// -> content
#let projp(..endpoints) = (_default-engine().projp)(..endpoints)

/// Builds the negative-chirality spinor projector. Use `projm()` in a
/// chain or pass two spinor endpoints.
///
/// ```example
/// #let factor = projm()
/// #let explicit = projm(a, b)
/// <<<#to-typst(explicit)
/// >>>#pair("chain factor", to-typst(factor), "explicit slots", to-typst(explicit))
/// ```
///
/// -> content
#let projm(..endpoints) = (_default-engine().projm)(..endpoints)

/// Builds an open Spenso chain in the specified factor order.
///
/// For `start` and `end`, use explicit slots to show endpoint indices
/// or compact rank-one tensors to show a bra and ket. Factors such as
/// `gamma(mu)` already carry Spenso's `in` and `out` placeholders.
///
/// ```example
/// #let u = vector("u")
/// #let v = vector("v")
/// #let factors = (gamma(slot(M, 1)), gamma5())
/// #let states = chain(u(1, B), v(2, B), ..factors)
/// #let slots = chain(a, b, ..factors)
/// <<<#to-typst(states)
/// >>>#pair("bra and ket", to-typst(states), "two slots", to-typst(slots))
/// ```
///
/// The bra and ket brackets belong to the notation. For example, `u(B)`
/// produces the Atom `u(bis(4))` without an additional `bra` or `ket` head.
///
/// -> content
#let chain(start, end, ..factors) = (
  _default-engine().chain
)(start, end, ..factors)

/// Groups factors under Spenso's inert, cycle-symmetric projector.
/// Pass the resulting `cyclic(factors...)` Atom to `trace` to close a chain.
///
/// Cyclic permutations of the factors are equivalent even before
/// the trace is evaluated.
///
/// ```example
/// #let g = gamma(slot(M, 1))
/// #let h = gamma(slot(M, 2))
/// #let a = cyclic(g, h, gamma5())
/// #let b = cyclic(h, gamma5(), g)
/// #let difference = sub(a, b)
/// <<<#to-typst(difference)
/// >>>#pair("group", to-typst(a), "difference", to-typst(difference))
/// ```
///
/// -> content
#let cyclic(..factors) = (_default-engine().cyclic)(..factors)

/// Builds a closed Spenso chain in canonical form.
///
/// Use `trace(B)` for the empty trace. Grouping the factors with `cyclic`
/// produces `trace(rep,cyclic(factors...))`. An existing `spenso::ordered`
/// group is also valid. Passing an ungrouped list of factors is an error.
///
/// ```example
/// #let empty = trace(B)
/// #let loop = trace(B, cyclic(
///   gamma(slot(M, 1)), gamma(slot(M, 2)),
/// ))
/// <<<#to-typst(loop)
/// >>>#pair("empty", to-typst(empty), "two factors", to-typst(loop))
/// ```
///
/// -> content
#let trace(representation, ..factors) = (
  _default-engine().trace
)(representation, ..factors)

/// Creates a symbolic scalar as math content with exact Atom metadata.
/// A notation rule keyed by a tag can distinguish symbols with the same
/// short name in different namespaces.
///
/// ```example
/// #let m = symbol("m", namespace: "lab", tags: ("lab::mass",))
/// #let n = symbol("m", namespace: "model")
/// #let style = notation(tags: ("lab::mass": $mu$))
/// <<<#to-typst(m, notation: style)
/// >>>#pair(inspect(m).name, to-typst(m, notation: style), inspect(n).name, to-typst(n, notation: style))
/// ```
///
/// -> content
#let symbol(
  /// Symbol name.
  /// -> str
  name,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Distinct namespaced tags such as `"model::kinematic"`, stored
  /// in the expression's metadata.
  /// -> array
  tags: (),
) = (_default-engine().symbol)(name, namespace: namespace, tags: tags)

/// Creates a callable symbolic function. Each invocation returns math
/// content annotated with the exact Atom for the entire call. Use `symbol`
/// for a scalar name.
///
/// A renderer keyed by a shared tag can format a family of functions
/// with the same delimiters.
///
/// ```example
/// #let f = function("f", namespace: "lab", tags: ("lab::weight",))
/// #let style = notation(tags: (
///   "lab::weight": ctx => $cal(W)[#ctx.visual-arguments.first()]$,
/// ))
/// <<<#to-typst(f(x), notation: style)
/// >>>#change(to-typst(f(x)), to-typst(f(x), notation: style))
/// ```
///
/// -> function
#let function(
  /// Function-head name.
  /// -> str
  name,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Distinct namespaced tags such as `"model::kinematic"`, stored
  /// in the expression's metadata.
  /// -> array
  tags: (),
) = (_default-engine().function)(name, namespace: namespace, tags: tags)

/// Defines a representation and returns a dictionary containing its
/// properties and the functions `slot`, `metric`, `identity`, `flat`, and
/// `dual`.
///
/// `index-start` selects the integer that maps to the first name in the
/// palette. Each subsequent cycle adds a numeric subscript.
///
/// ```example
/// #let R = representation(
///   "R", 3, namespace: "lab",
///   indices: ($r$, $s$), index-start: 0,
/// )
/// #let T = tensor("T")
/// #let e = T(slot(R, 0), slot(R, 1), slot(R, 2))
/// <<<#to-typst(e, settings: (with-dim: true))
/// >>>#pair("palette", to-typst(e), R.namespace + "::" + R.name, to-typst(e, settings: (with-dim: true)))
/// ```
///
/// `index-row` sets the base script row. A dual slot uses the opposite
/// row in a dualizable representation.
///
/// ```example
/// #let show-row(row) = {
///   let R = representation(
///     "R", "D", namespace: row, indices: ($r$, $s$), index-row: row,
///   )
///   let T = tensor("T")
///   T(slot(R, 1), slot(R, 2, dual: true))
/// }
/// <<<#to-typst(show-row("bottom"))
/// >>>#pair("top", to-typst(show-row("top")), "bottom", to-typst(show-row("bottom")))
/// ```
///
/// Taking the dual reverses the orientation of a dualizable
/// representation and leaves a self-dual representation unchanged.
///
/// ```example
/// #let R = representation("R", 3, namespace: "dual", is-dual: true)
/// #let S = representation("S", 3, namespace: "lab", self-dual: true)
/// #let v(space) = p(slot(space, 1))
/// <<<#to-typst(v(dual-representation(R)))
/// >>>#let compare(R) = (to-typst(v(R)), to-typst(v(dual-representation(R))))
/// >>>#changes("is-dual", compare(R), "self-dual", compare(S))
/// ```
///
/// -> dictionary
#let representation(
  /// Symbolic representation name.
  /// -> str
  name,
  /// The dimension. Use a number such as `4` or a symbolic value such as `"D"`.
  /// -> int | str | bytes
  dimension,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Whether the representation is its own dual.
  /// -> bool
  self-dual: false,
  /// Whether to use the dual orientation of a non-self-dual representation.
  /// -> bool
  is-dual: false,
  /// Display palette for integer indices.
  ///
  /// - With `none`, built-in representations use their own palettes.
  ///   Indices remain numeric when no palette is available.
  /// - A nonempty array sets a repeating palette. Entries can be
  ///   Typst math, strings, or integers.
  /// -> array | none
  indices: none,
  /// The nonnegative integer that selects the first palette entry.
  /// With `1` and `($mu$, $nu$)`, the first three names are $mu$, $nu$,
  /// and $mu_1$. Each new cycle adds a subscript. Changing the start
  /// requires a palette.
  /// -> int
  index-start: 1,
  /// The base script row, `"top"` or `"bottom"`. With `none`, only
  /// `spenso::bis` starts on the bottom. A dualizable representation
  /// uses the opposite row for its dual.
  /// -> str | none
  index-row: none,
) = (_default-engine().representation)(
  name, dimension,
  namespace: namespace,
  self-dual: self-dual,
  is-dual: is-dual,
  indices: indices,
  index-start: index-start,
  index-row: index-row,
)

/// Builds a self-dual Minkowski representation with an inline metric.
/// The upper indices cycle through
/// $mu, nu, rho, sigma, lambda, tau, kappa, omega$. For example,
/// `slot(mink(4), 9)` displays as $mu_1$.
///
/// ```example
/// #let R = mink(4)
/// #let T = tensor("T")
/// #let slots = range(1, 10).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–9", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let mink(dimension) = (_default-engine().mink)(dimension)

/// Builds a self-dual Euclidean representation. Integer slots cycle
/// through $i, j, k, l, m, n, r, s$ on the top row.
///
/// ```example
/// #let R = euc(3)
/// #let T = tensor("T")
/// #let slots = range(1, 10).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–9", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let euc(dimension) = (_default-engine().euc)(dimension)

/// Builds a Lorentz representation. Integer slots cycle through
/// $mu, nu, rho, sigma, lambda, tau, kappa, omega$ on the top row, or the
/// bottom row for the dual.
///
/// ```example
/// #let R = lor(4)
/// #let T = tensor("T")
/// #let slots = range(1, 10).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–9", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let lor(dimension) = (_default-engine().lor)(dimension)

/// Builds a self-dual bispinor representation. Its integer slots cycle
/// through $a, b, c, d, e, f$ on the bottom row.
///
/// ```example
/// #let R = bis(4)
/// #let T = tensor("T")
/// #let slots = range(1, 8).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–7", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let bis(dimension) = (_default-engine().bis)(dimension)

/// Builds a spin-fundamental representation. Integer slots cycle through
/// $alpha, beta, gamma, delta$ on the top row and move to the bottom row
/// for the dual.
///
/// ```example
/// #let R = spf(2)
/// #let T = tensor("T")
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let spf(dimension) = (_default-engine().spf)(dimension)

/// Builds a color-fundamental representation. Integer slots cycle through
/// $i, j, k, l, m, n, r, s$ on the top row, or the bottom row for the dual.
///
/// ```example
/// #let R = cof(3)
/// #let T = tensor("T")
/// #let slots = range(1, 10).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–9", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let cof(dimension) = (_default-engine().cof)(dimension)

/// Builds a self-dual color-adjoint representation. Integer slots cycle
/// through $a, b, c, d, e, f$ on the top row.
///
/// ```example
/// #let R = coad(8)
/// #let T = tensor("T")
/// #let slots = range(1, 8).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–7", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let coad(dimension) = (_default-engine().coad)(dimension)

/// Builds a color-sextet representation. Integer slots cycle through
/// $I, J, K, L, M, N, R, S$ on the top row, or the bottom row for the dual.
///
/// ```example
/// #let R = cos(6)
/// #let T = tensor("T")
/// #let slots = range(1, 10).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// <<<#to-typst(row)
/// >>>#pair("slots 1–9", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let cos(dimension) = (_default-engine().cos)(dimension)

/// Pairs an index label with a representation. The returned dictionary
/// exposes `representation`, `index`, and `dual`.
///
/// The label type determines the index identity. Changing the dual
/// orientation preserves the label and its notation.
///
/// ```example
/// #let L = lor(4)
/// #let T = tensor("T")
/// #let row(d) = T(
///   slot(L, 1, dual: d),
///   slot(L, "mu", dual: d),
///   slot(L, $mu_1$, dual: d),
/// )
/// <<<#to-typst(row(true))
/// >>>#pair("dual: false", to-typst(row(false)), "dual: true", to-typst(row(true)))
/// ```
///
/// A symbol and its Atom bytes identify the same index, so a contraction
/// can use either form.
///
/// ```example
/// #let n = symbol("n")
/// #let v = p(slot(M, atom(n)))
/// #let w = q(slot(M, n))
/// <<<#to-typst(to-dots(contract(mul(v, w))))
/// >>>#change(to-typst(mul(v, w)), to-typst(to-dots(contract(mul(v, w)))))
/// ```
///
/// -> dictionary
#let slot(
  /// Representation dictionary.
  /// -> dictionary
  representation,
  /// The label for this index.
  ///
  /// - An integer picks a name from the palette, if available.
  /// - A string names a Symbolica identifier and renders as upright
  ///   identifier text (such as `mu` rather than the Greek glyph $mu$).
  /// - Math such as `$mu_1$` attaches the written notation as safe
  ///   display metadata on a symbolic index.
  /// - Bytes supply an Atom for the index.
  ///
  /// Use `$std.sym.mu$` for the literal Greek letter when `mu` is
  /// bound locally.
  /// -> int | str | bytes | content
  index,
  /// Whether to wrap the slot with Spenso's dual-index marker.
  /// With `none`, the slot inherits `is-dual` from the representation.
  /// -> bool | none
  dual: none,
) = (_default-engine().slot)(representation, index, dual: dual)

/// Builds the metric tensor for a representation. Index labels are
/// converted to slots in that representation. Existing slots retain
/// their original properties.
///
/// ```example
/// #let g = metric(mink(4), 1, 2)
/// #let h = metric(euc(3), i, j)
/// <<<#to-typst(g)
/// >>>#pair("Minkowski", to-typst(g), "Euclidean", to-typst(h))
/// ```
///
/// -> content
#let metric(representation, first, second) = (
  _default-engine().metric
)(representation, first, second)

/// Builds the identity tensor for a representation from two index
/// labels or slots.
///
/// ```example
/// #let R = cof(3)
/// #let upper = slot(R, 1)
/// #let lower = slot(R, 2, dual: true)
/// #let id = identity-tensor(R, upper, lower)
/// <<<#to-typst(id)
/// >>>#pair("two labels", to-typst(identity-tensor(R, 1, 2)), "one dual", to-typst(id))
/// ```
///
/// -> content
#let identity-tensor(representation, first, second) = (
  _default-engine().identity-tensor
)(representation, first, second)

/// Builds Spenso's musical isomorphism tensor for a representation
/// from two index labels or slots.
///
/// ```example
/// #let R = lor(4)
/// #let flat = flat-tensor(R, 1, 2)
/// #let dual = dual-representation(R)
/// <<<#to-typst(flat)
/// >>>#pair("base", to-typst(flat), "dual", to-typst(flat-tensor(dual, 1, 2)))
/// ```
///
/// -> content
#let flat-tensor(representation, first, second) = (
  _default-engine().flat-tensor
)(representation, first, second)

/// Returns the dual representation. A self-dual representation retains
/// its original orientation.
///
/// ```example
/// #let v(R) = p(slot(R, 1))
/// #let dual(R) = v(dual-representation(R))
/// <<<#to-typst(dual(lor(4)))
/// >>>#let compare(R) = (to-typst(v(R)), to-typst(dual(R)))
/// >>>#changes("Lorentz", compare(lor(4)), "Euclidean", compare(euc(3)))
/// ```
///
/// -> dictionary
#let dual-representation(representation) = (
  _default-engine().dual-representation
)(representation)

/// Adds expressions or constructor values. To sum an array of terms,
/// spread it into the call with `add(..terms)`.
///
/// ```example
/// #let terms = (p(i), q(i), p(i))
/// #let sum = add(..terms)
/// <<<#to-typst(sum)
/// >>>#change($#p(i) + #q(i) + #p(i)$, to-typst(sum))
/// ```
///
/// -> bytes
#let add(..terms) = (_default-engine().add)(..terms)

/// Multiplies expressions or constructor values.
/// For example, `mul(p(mu), q(mu))` builds an indexed product.
///
/// ```example
/// #let product = mul(2, x, x, y)
/// <<<#to-typst(product)
/// >>>#change($2 std.sym.dot.c x std.sym.dot.c x std.sym.dot.c y$, to-typst(product))
/// ```
///
/// -> bytes
#let mul(..factors) = (_default-engine().mul)(..factors)

/// Negates an expression or constructor value.
///
/// ```example
/// #let difference = sub(x, y)
/// #let opposite = neg(difference)
/// <<<#to-typst(opposite)
/// >>>#change(to-typst(difference), to-typst(opposite))
/// ```
///
/// -> bytes
#let neg(expression) = (_default-engine().neg)(expression)

/// Subtracts `right` from `left`. Either can be an expression or a
/// constructor value.
///
/// ```example
/// #let total = add(p(i), q(i))
/// #let left = sub(total, q(i))
/// <<<#to-typst(left)
/// >>>#change($(#to-typst(total)) - #q(i)$, to-typst(left))
/// ```
///
/// -> bytes
#let sub(left, right) = (_default-engine().sub)(left, right)

/// Divides `numerator` by `denominator`. Both can be expressions or
/// constructor values.
///
/// ```example
/// #let fraction = div(mul(6, x), mul(9, y))
/// <<<#to-typst(fraction)
/// >>>#change($(6 x)/(9 y)$, to-typst(fraction))
/// ```
///
/// -> bytes
#let div(numerator, denominator) = (_default-engine().div)(numerator, denominator)

/// Raises `base` to `exponent`. Both arguments accept expressions or
/// constructor values.
///
/// ```example
/// #let square = pow(add(x, y), 2)
/// #let inverse = pow(add(x, y), -2)
/// <<<#to-typst(square)
/// >>>#pair("2", to-typst(square), "−2", to-typst(inverse))
/// ```
///
/// -> bytes
#let pow(base, exponent) = (_default-engine().pow)(base, exponent)

/// Configures Spenso's string printer for `to-string`. Each option set
/// to `none` inherits its value from the preset. Use `notation` to
/// configure typeset math independently.
///
/// The `"compact"` preset places ordinary arguments in parentheses,
/// while `"typst"` uses subscripts where supported.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let e = A(7, 2, i)
/// #let show-as(preset) = to-string(e,
///   settings: print-settings(preset: preset),
/// )
/// <<<#raw(show-as("compact"))
/// >>>#pair("compact", raw(show-as("compact")), "typst", raw(show-as("typst")))
/// ```
///
/// With `symbol-scripts: false`, `commas` selects the separator between
/// ordinary arguments in parentheses.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let show-as(s, c) = to-string(A(7, 2, i),
///   settings: print-settings(
///     symbol-scripts: s, commas: c,
///   ),
/// )
/// <<<#raw(show-as(false, true))
/// >>>#variants(((true, false), (false, false), (false, true)),
/// >>>  (s, c) => raw(show-as(s, c)),
/// >>>)
/// ```
///
/// `with-dim` includes the representation and dimension of each slot.
///
/// ```example
/// #let show-as(d) = to-string(p(i),
///   settings: print-settings(with-dim: d),
/// )
/// <<<#raw(show-as(true))
/// >>>#pair("false", raw(show-as(false)), "true", raw(show-as(true)))
/// ```
///
/// In a chain, `parens` selects square brackets or parentheses around
/// the factors.
///
/// ```example
/// #let e = chain(a, b, gamma0(), gamma5())
/// #let show-as(b) = to-string(e,
///   settings: print-settings(parens: b),
/// )
/// <<<#raw(show-as(true))
/// >>>#pair("true", raw(show-as(true)), "false", raw(show-as(false)))
/// ```
///
/// Spenso's lower-index marker `dind` contributes the leading underscore
/// in both forms. The `index-subscripts` setting controls the formatting
/// of the nested index in `p(i)`.
///
/// ```example
/// #let lower = function("dind")
/// #let label = lower(p(i))
/// #let show-as(flag) = {
///   let s = print-settings(index-subscripts: flag)
///   to-string(label, settings: s)
/// }
/// <<<#raw(show-as(true))
/// >>>#assert(show-as(true) != show-as(false))
/// >>>#pair("true", raw(show-as(true)), "false", raw(show-as(false)))
/// ```
///
/// -> dictionary
#let print-settings(
  /// The starting set of options.
  ///
  /// - `"typst"` enables index subscripts and symbol scripts.
  /// - `"compact"` disables both and is the default for `to-string`.
  ///
  /// Both presets use parentheses and omit dimensions and commas.
  /// -> str
  preset: "typst",
  /// Include representation dimensions in printed slots.
  /// -> bool | none
  with-dim: none,
  /// Use parentheses around tensor arguments.
  /// -> bool | none
  parens: none,
  /// Separate tensor arguments with commas.
  /// -> bool | none
  commas: none,
  /// Render indices as subscripts where supported.
  /// -> bool | none
  index-subscripts: none,
  /// Render non-slot tensor arguments as symbol scripts where supported.
  /// -> bool | none
  symbol-scripts: none,
) = (_default-engine().print-settings)(
  preset: preset,
  with-dim: with-dim,
  parens: parens,
  commas: commas,
  index-subscripts: index-subscripts,
  symbol-scripts: symbol-scripts,
)

/// Configures the typeset notation for a tensor expression.
/// `tensor-layout` controls the placement of compact vector arguments
/// relative to the tensor's index columns.
///
/// ```example
/// #let L = lor(4)
/// #let A = tensor("A", namespace: "layout")
/// #let e = A(slot(L, 1), p(1, L), slot(L, 2, dual: true))
/// #let draw(layout) = to-typst(e, notation: notation(
///   tensor-layout: layout,
/// ))
/// <<<#draw("ports")
/// >>>#variants((("ports",), ("schoonschip",), ("call",)), draw)
/// ```
///
/// `component-style` affects only the concrete coordinates of a tensor
/// component. The ordinary arguments retain their positions.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let cind = function("cind")
/// #let e = A(x, 7, cind(0, 1))
/// #let style(s) = notation(component-style: s)
/// <<<#to-typst(e, notation: style("array"))
/// >>>#pair("superscript", to-typst(e, notation: style("superscript")), "array", to-typst(e, notation: style("array")))
/// ```
///
/// `index-gap` sets the space between index columns. Enable `with-dim`
/// to include representation names and dimensions.
///
/// ```example
/// #let e = metric(M, 1, 2)
/// #let style(gap, dim) = notation(
///   index-gap: gap, with-dim: dim,
/// )
/// <<<#to-typst(e, notation: style(0.7em, true))
/// >>>#variants(((0.05em, false), (0.7em, false), (0.7em, true)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// In a chain, `factor-gap` controls the spacing between factors and
/// `parens` controls the enclosing brackets.
///
/// ```example
/// #let e = chain(a, b, gamma(slot(M, 1)), gamma5())
/// #let style(gap, brackets) = notation(
///   factor-gap: gap, parens: brackets,
/// )
/// <<<#to-typst(e, notation: style(0.8em, false))
/// >>>#variants(((0.05em, true), (0.8em, true), (0.8em, false)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// With `symbol-scripts: false`, ordinary arguments appear in
/// parentheses. Use `commas: true` to separate adjacent numbers.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let e = A(7, 2, i)
/// #let style(s, c) = notation(
///   symbol-scripts: s, commas: c,
/// )
/// <<<#to-typst(e, notation: style(false, true))
/// >>>#variants(((true, false), (false, false), (false, true)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// Explicit named options override the corresponding entries in `settings`.
///
/// ```example
/// #let base = (tensor-layout: "call", commas: false)
/// #let first = notation(settings: base)
/// #let second = notation(settings: base, commas: true)
/// <<<#to-typst(metric(M, 1, 2), notation: second)
/// >>>#pair("inherited", to-typst(metric(M, 1, 2), notation: first), "overridden", to-typst(metric(M, 1, 2), notation: second))
/// ```
///
/// `heads` replaces individual symbols, and `calls` supplies renderers
/// for entire function calls.
///
/// ```example
/// #let f = function("f", namespace: "lab")
/// #let style = notation(
///   heads: ("spenso::x": $xi$),
///   calls: ("lab::f": ctx => {
///     let arg = ctx.visual-arguments.first()
///     $cal(F)[#arg]$
///   }),
/// )
/// <<<#to-typst(f(x), notation: style)
/// >>>#change(to-typst(f(x)), to-typst(f(x), notation: style))
/// ```
///
/// A tag or class rule can reuse the default layout via `(ctx.default)()`
/// and apply a style to the complete result.
///
/// ```example
/// #let w = function("w", tags: ("lab::weight",))
/// #let F = tensor("F", antisymmetric: true)
/// #let style = notation(
///   tags: ("lab::weight": ctx => $bold(W)(#ctx.visual-arguments.first())$),
///   classes: ("antisymmetric": ctx => text(blue, (ctx.default)())),
/// )
/// #let expr = mul(w(x), F(i, j))
/// <<<#to-typst(expr, notation: style)
/// >>>#change(to-typst(expr), to-typst(expr, notation: style))
/// ```
///
/// Rules for individual names take precedence over family rules.
/// A call renderer has access to both the structured arguments and
/// their rendered forms. Tydenso attaches the original Atom after the
/// renderer returns.
///
/// -> dictionary
#let notation(
  /// Base settings. Explicit named options take precedence.
  /// -> dictionary
  settings: (:),
  /// Layout of compact vector arguments within a tensor.
  ///
  /// - `"ports"` (the default) places the bra or ket outside the tensor
  ///   and marks the contracted column with a filled symbol.
  /// - `"schoonschip"` puts the bold vector in its aligned script column.
  /// - `"call"` lists the upper entries first, then a semicolon and the
  ///   lower entries. A lower-only call starts with the semicolon.
  /// -> str | none
  tensor-layout: none,
  /// Display style for concrete coordinates.
  ///
  /// - `"superscript"` (the default) gives $A(x,7)^(0,1)$.
  /// - `"array"` gives $A(x,7)[0,1]$.
  /// -> str | none
  component-style: none,
  /// Show each representation and dimension on its indices.
  /// -> bool | none
  with-dim: none,
  /// Enclose chain bodies in brackets.
  /// -> bool | none
  parens: none,
  /// Whether to separate ordinary tensor arguments with commas.
  /// By default, only the `"call"` layout uses them.
  /// -> bool | none
  commas: none,
  /// Place non-index arguments in tensor scripts when possible.
  /// -> bool | none
  symbol-scripts: none,
  /// Space between adjacent index columns. The default is `0.08em`.
  /// -> length | none
  index-gap: none,
  /// Space between factors in a chain or trace. The default is `0.12em`.
  /// -> length | none
  factor-gap: none,
  /// Content or renderers keyed by exact namespaced head, such as
  /// `"model::x"`.
  /// -> dictionary
  heads: (:),
  /// Renderers for entire calls, keyed by exact namespaced name.
  /// Use `ctx.visual-arguments` for the arguments already set in math.
  /// -> dictionary
  calls: (:),
  /// Fallback renderers for Symbolica tags such as `"model::kinematic"`.
  /// -> dictionary
  tags: (:),
  /// Fallback renderers for classes such as `"antisymmetric"`.
  /// -> dictionary
  classes: (:),
) = tensor-notation.notation(
  settings: settings,
  tensor-layout: tensor-layout,
  component-style: component-style,
  with-dim: with-dim,
  parens: parens,
  commas: commas,
  symbol-scripts: symbol-scripts,
  index-gap: index-gap,
  factor-gap: factor-gap,
  heads: heads,
  calls: calls,
  tags: tags,
  classes: classes,
)

/// Merges notation layers in order. A later layer overrides conflicting
/// rules and preserves unrelated entries from earlier layers.
///
/// ```example
/// #let first = notation(heads: (
///   "spenso::x": $alpha$, "spenso::y": $beta$,
/// ))
/// #let last = notation(heads: ("spenso::x": $xi$))
/// #let both = merge-notation(first, last)
/// <<<#to-typst(add(x, y), notation: both)
/// >>>#pair("first", to-typst(add(x, y), notation: first), "merged", to-typst(add(x, y), notation: both))
/// ```
///
/// -> dictionary
#let merge-notation(..layers) = tensor-notation.merge-notation(..layers)

/// Typesets an expression as Typst math. Typst functions render the
/// tensors, indices, gamma matrices, dots, chains, and traces in the
/// plugin's Atom tree. Tydenso preserves the original Atom even when
/// a custom renderer replaces an entire call.
///
/// The result is inline by default. Set `block: true` for a display equation.
///
/// ```example
/// #let e = div(x, add(x, 1))
/// Inline #to-typst(e, block: false) here.
/// #to-typst(e, block: true)
/// ```
///
/// Pass local overrides in `settings` or use `notation` to share a
/// configuration across expressions.
///
/// ```example
/// #let e = p(slot(M, 1))
/// #let details = (with-dim: true,)
/// #let style = notation(tensor-layout: "call")
/// #let first = to-typst(e, settings: details)
/// #let second = to-typst(e, notation: style)
/// <<<#second
/// >>>#pair("settings", first, "notation", second)
/// ```
///
/// -> content
#let to-typst(
  /// Atom payload or constructor value.
  expression,
  /// Overrides for the default notation. Passing both `settings` and
  /// `notation` is an error.
  /// -> dictionary | none
  settings: none,
  /// The notation for this call. With `none`, the engine uses its default.
  /// -> dictionary | none
  notation: none,
  /// Display the result as a block equation.
  /// -> bool
  block: false,
) = (_default-engine().to-typst)(
  expression,
  settings: settings,
  notation: notation,
  block: block,
)

/// Returns a string in Spenso's compact Symbolica notation.
///
/// ```example
/// #let e = p(1, slot(M, 1))
/// #let style = print-settings(with-dim: true)
/// #let short = to-string(e)
/// #let full = to-string(e, settings: style)
/// <<<#raw(full)
/// >>>#pair("default", raw(short), "with-dim", raw(full))
/// ```
///
/// -> str
#let to-string(
  /// Atom payload or constructor value.
  expression,
  /// Options from `print-settings`. The default here uses the `"compact"` preset.
  /// -> dictionary
  settings: _print-settings(preset: "compact"),
) = (_default-engine().to-string)(expression, settings: settings)

/// Decodes an Atom into a recursive tree of Typst dictionaries via CBOR.
///
/// The `kind` field distinguishes `symbol`, `number`, `function`, `sum`,
/// `product`, and `power` nodes. Function nodes also expose full and
/// short names, arguments, and symmetry flags.
///
/// ```example
/// #let F = tensor("F", antisymmetric: true)
/// #let e = F(i, j)
/// #let tree = inspect(e)
/// <<<#raw(tree.name)
/// >>>#grid(columns: 2, gutter: 6pt, align: horizon,
/// >>>  [expression], to-typst(e), [node], tree.kind, [name], raw(tree.name),
/// >>>  [arguments], str(tree.arguments.len()), [antisymmetric], repr(tree.antisymmetric),
/// >>>)
/// ```
///
/// The decoded tree is intended for inspection. Lossless transformations
/// require the original Atom.
///
/// -> dictionary
#let inspect(expression) = (_default-engine().inspect)(expression)

/// Converts a tensor function to Idenso's canonical form. For a call
/// such as `f(3)`, the resulting symbol name includes the argument.
///
/// ```example
/// #let f = function("f")
/// #let e = f(3)
/// #let cooked = cook-function(e)
/// <<<#to-typst(cooked)
/// >>>#pair(inspect(e).kind, to-typst(e), inspect(cooked).kind, to-typst(cooked))
/// ```
///
/// -> bytes
#let cook-function(expression) = (_default-engine().cook-function)(expression)

/// Converts indices to Idenso's canonical form. A function used as an
/// index is converted independently of the enclosing tensor.
///
/// ```example
/// #let h = function("h")
/// #let e = p(slot(M, atom(h(1))))
/// #let cooked = cook-indices(e)
/// <<<#to-typst(cooked)
/// >>>#change(to-typst(e), to-typst(cooked))
/// ```
///
/// -> bytes
#let cook-indices(expression) = (_default-engine().cook-indices)(expression)

/// Computes the Dirac adjoint of a tensor expression. For a product of
/// gamma matrices, the adjoint reverses the factor order.
///
/// ```example
/// #let e = chain(a, b,
///   gamma(slot(M, 1)), gamma(slot(M, 2)),
/// )
/// #let adjoint = dirac-adjoint(e)
/// <<<#to-typst(adjoint)
/// >>>#change(to-typst(e), to-typst(adjoint))
/// ```
///
/// -> bytes
#let dirac-adjoint(expression) = (_default-engine().dirac-adjoint)(expression)

/// Returns the free indices as an array of Atom payloads suitable for
/// `to-string`, `to-typst`, or `inspect`.
///
/// ```example
/// #let e = mul(metric(V, i, j), p(j))
/// #let free = list-dangling(e)
/// <<<#free.map(to-typst).join([, ])
/// >>>#pair("expression", to-typst(e), "free slot", free.map(to-typst).join([, ]))
/// ```
///
/// -> array
#let list-dangling(expression) = (_default-engine().list-dangling)(expression)

/// Applies Dirac, color, and Levi-Civita identities together with the index
/// contractions that they require.
///
/// The Dirac and color identities are enabled by default. Closed chains are
/// evaluated as traces, and open chains are reduced between their free
/// endpoints. Color factors are written in terms of $C_F$, $C_A$, and $T_R$.
///
/// ```example
/// #let (g, h) = (gamma(slot(M, 1)), gamma(slot(M, 2)))
/// #let t = function("t")
/// #let T(n) = t(slot(coad(8), n), "in", "out")
/// #let line = chain(a, b, g, h, g)
/// #let loops = mul(
///   trace(B, cyclic(g, h)),
///   trace(cof(3), cyclic(T(1), T(2))),
/// )
/// #let reduce(e) = to-typst(simplify-algebra(e))
/// <<<#reduce(loops)
/// >>>#changes("traces", (to-typst(loops), reduce(loops)),
/// >>>  "chain", (to-typst(line), reduce(line)))
/// ```
///
/// `contract` controls the contractions performed in addition to those
/// required by the identities. With `"dots"`, contracted vectors become
/// scalar products.
///
/// ```example
/// #let loop = trace(B, cyclic(
///   gamma(slot(M, 1)), gamma(p(M)),
///   gamma(slot(M, 2)), gamma(q(M)),
/// ))
/// #let result = simplify-algebra(loop, contract: "dots")
/// <<<#to-typst(result)
/// >>>#pair("trace", to-typst(loop), "reduced", to-typst(result))
/// ```
///
/// `"selected"` limits these contractions to the given `representations`.
/// Here only the Euclidean index $j$ is summed.
///
/// ```example
/// #let e = mul(
///   metric(M, 1, 2), p(slot(M, 2)), metric(V, i, j), q(j),
/// )
/// #let result = simplify-algebra(
///   e, contract: "selected", representations: (V,),
/// )
/// <<<#to-typst(result)
/// >>>#change(to-typst(e), to-typst(result))
/// ```
///
/// `color-substitute-cof-dimension-invariants: true` rewrites group
/// invariants in terms of the fundamental dimension.
///
/// ```example
/// #let t = function("t")
/// #let T(n) = t(slot(coad("Nadj"), n), "in", "out")
/// #let loop = trace(cof("N"), cyclic(T(1), T(2)))
/// #let explicit = simplify-algebra(
///   loop, color-substitute-cof-dimension-invariants: true,
/// )
/// <<<#to-typst(explicit)
/// >>>#change(to-typst(loop), to-typst(explicit))
/// ```
///
/// `gamma-ordering: "canonical"` sorts the gamma matrices of an open chain
/// into canonical index order.
///
/// ```example
/// #let line = chain(a, b, gamma(slot(M, 2)), gamma(slot(M, 1)))
/// #let sorted = simplify-algebra(line, gamma-ordering: "canonical")
/// <<<#to-typst(sorted)
/// >>>#change(to-typst(line), to-typst(sorted))
/// ```
///
/// `gamma-scheme` selects the treatment of $gamma_5$ outside four
/// dimensions. The `"bmhv"` scheme divides `mink("D")` into a
/// four-dimensional slice and a slice of dimension `"Dh"`. In this scheme
/// $gamma_5$ commutes with the gamma matrices of the second slice.
///
/// ```example
/// #let slice = function("slice")
/// #let hat = mink(slice("D", 4, "Dh"))
/// #let (g, h) = (gamma(slot(hat, 1)), gamma(slot(hat, 2)))
/// #let word = trace(B, cyclic(gamma5(), g, gamma5(), h))
/// #let bmhv = simplify-algebra(
///   word, gamma-scheme: "bmhv",
///   bmhv-dimension: "D", bmhv-hat-dimension: "Dh",
/// )
/// #let naive = simplify-algebra(
///   word, gamma-scheme: "anticommuting-gamma5-pairs",
/// )
/// <<<#to-typst(bmhv)
/// >>>#changes("bmhv", (to-typst(word), to-typst(bmhv)),
/// >>>  "anticommuting", (to-typst(word), to-typst(naive)))
/// ```
///
/// A vector listed in `bmhv-four-dimensional` has no components in the
/// second slice. Its contraction with a gamma matrix of that slice vanishes.
///
/// ```example
/// #let hat = mink(function("slice")("D", 4, "Dh"))
/// #let e = trace(B, cyclic(gamma(slot(hat, 1)), gamma(p(mink("D")))))
/// #let reduce = simplify-algebra.with(
///   e, gamma-scheme: "bmhv",
///   bmhv-dimension: "D", bmhv-hat-dimension: "Dh",
/// )
/// #let restricted = reduce(bmhv-four-dimensional: (p,))
/// <<<#to-typst(restricted)
/// >>>#changes("general", (to-typst(e), to-typst(reduce())),
/// >>>  "restricted", (to-typst(e), to-typst(restricted)))
/// ```
///
/// `epsilon: true` contracts pairs of Levi-Civita tensors.
/// `epsilon-convention` fixes the tensor's normalization in Minkowski space.
///
/// ```example
/// #let eps = function("epsilon")
/// #let e = mul(eps(i, j, k), eps(i, j, slot(V, 4)))
/// #let contracted = simplify-algebra(e, epsilon: true)
/// #let axial = trace(B, cyclic(
///   gamma5(), ..range(1, 5).map(n => gamma(slot(M, n))),
/// ))
/// #let real = simplify-algebra(
///   axial, epsilon-convention: "real-plus",
/// )
/// #let style = notation(heads: ("spenso::epsilon": $epsilon$))
/// <<<#to-typst(contracted, notation: style)
/// >>>#let show-it = to-typst.with(notation: style)
/// >>>#changes("pair", (show-it(e), show-it(contracted)),
/// >>>  "trace", (show-it(axial), show-it(real)))
/// ```
///
/// `collect-factors` groups the terms of the result.
///
/// ```example
/// #let e = mul(add(mul(x, p(i)), mul(y, p(i))), q(i))
/// #let reduce = simplify-algebra.with(e, contract: "dots")
/// #let grouped = reduce(collect-factors: true)
/// <<<#to-typst(grouped)
/// >>>#pair("default", to-typst(reduce()), "grouped", to-typst(grouped))
/// ```
///
/// An option specific to Dirac matrices requires `gamma: true`, even when
/// it is set to its default value. Color options likewise require
/// `color: true`.
///
/// -> bytes
#let simplify-algebra(
  /// Atom payload or constructor value.
  expression,
  /// Apply Dirac and Clifford identities.
  /// -> bool
  gamma: true,
  /// Apply color identities.
  /// -> bool
  color: true,
  /// Contract pairs of Levi-Civita tensors. The result can contain
  /// determinants of metrics.
  /// -> bool
  epsilon: false,
  /// Contractions performed in addition to those required by the enabled
  /// identities.
  ///
  /// - `"fully"` contracts compatible metrics and vectors and collects
  ///   matrix products into chains and traces.
  /// - `"dots"` also writes contracted vectors as scalar products.
  /// - `"minimal"` retains products of sums that a contraction would expand.
  /// - `"selected"` contracts only the indices of `representations`.
  /// - `"none"` performs no additional contractions.
  /// -> str
  contract: "fully",
  /// Representations for `contract: "selected"`. An entry applies to every
  /// dimension of the representation and to its dual. An empty array
  /// permits no additional contractions.
  /// -> array | none
  representations: none,
  /// Combine like terms in the coefficients generated by trace reduction.
  /// With `false`, these coefficients retain their nested form.
  /// -> bool
  collect-coefficients: true,
  /// Collect common factors from the terms of the result.
  /// -> bool
  collect-factors: false,
  /// Form of the Dirac matrices in the result.
  ///
  /// - `"reduced"` (the default) applies Clifford and trace identities.
  /// - `"chains"` collects the matrices into chains and traces without
  ///   reducing them.
  /// -> str | none
  gamma-output: none,
  /// Order of the gamma matrices in a reduced open chain.
  ///
  /// - `"repeated-pairs"` (the default) moves matrices with a repeated
  ///   index together.
  /// - `"canonical"` sorts all matrices, which can add metric terms.
  /// -> str | none
  gamma-ordering: none,
  /// Evaluate closed Dirac chains. The default is `true`.
  /// -> bool | none
  gamma-evaluate-traces: none,
  /// Factor out $gamma^0$ before collecting chains. The default is `false`.
  /// -> bool | none
  gamma0: none,
  /// Rewrite complex-conjugated Dirac matrices in terms of $gamma^0$ before
  /// collecting chains. The default is `false`.
  /// -> bool | none
  gamma-conjugate: none,
  /// Expand three four-dimensional gamma matrices into terms with a single
  /// matrix, including a Levi-Civita tensor with $gamma_5$. The default is
  /// `false`.
  /// -> bool | none
  gamma-expand-three-gamma-epsilon: none,
  /// Scheme for $gamma_5$ and for chains with several Lorentz dimensions.
  ///
  /// - `"four-dimensional"` (the default) anticommutes $gamma_5$ only with
  ///   $gamma^0$ and four-dimensional gamma matrices.
  /// - `"anticommuting-gamma5-pairs"` anticommutes $gamma_5$ with every
  ///   gamma matrix to cancel a pair in a trace.
  /// - `"bmhv"` is the scheme of Breitenlohner, Maison, ’t Hooft, and
  ///   Veltman. It requires `bmhv-dimension` and `bmhv-hat-dimension`.
  /// - `"ndr"` uses an anticommuting $gamma_5$ in open chains and for pairs
  ///   in traces. Odd axial traces remain unevaluated.
  /// - `"larin"` replaces $gamma_5$ by Larin's product of a Levi-Civita
  ///   tensor and four gamma matrices.
  /// - `"kks"` uses an anticommuting $gamma_5$ and evaluates odd traces from
  ///   an explicit reading point. Group the factors of such a trace with
  ///   `function("ordered")` instead of `cyclic`.
  /// -> str | none
  gamma-scheme: none,
  /// Symbol of the full Lorentz dimension in the `"bmhv"` scheme.
  /// -> str | content | bytes | none
  bmhv-dimension: none,
  /// Symbol of the dimension that extends the four-dimensional slice in the
  /// `"bmhv"` scheme. It must differ from `bmhv-dimension`.
  /// -> str | content | bytes | none
  bmhv-hat-dimension: none,
  /// Vectors restricted to the four-dimensional slice in the `"bmhv"`
  /// scheme. Pass the functions returned by `vector`. Other functions and
  /// tensors are errors.
  /// -> array | none
  bmhv-four-dimensional: none,
  /// Evaluate closed color chains. The default is `true`.
  /// -> bool | none
  color-evaluate-traces: none,
  /// Apply Fierz identities between different color chains and traces. The
  /// default is `true`.
  /// -> bool | none
  color-expand-fierz: none,
  /// Write the color invariants in terms of the fundamental dimension with
  /// $T_R = 1 slash 2$. This replaces $C_A$ only if the adjoint dimension is
  /// written in terms of the fundamental dimension, as in
  /// `coad(sub(pow("N", 2), 1))`. The default is `false`.
  /// -> bool | none
  color-substitute-cof-dimension-invariants: none,
  /// Component $epsilon^(0 1 2 3)$ of the Levi-Civita tensor in Minkowski
  /// space with signature $(+, -, -, -)$. The convention
  /// $gamma_5 = i gamma^0 gamma^1 gamma^2 gamma^3$ is fixed.
  ///
  /// - `"imaginary-minus"` (the default) sets it to $-i$.
  /// - `"imaginary-plus"` sets it to $i$.
  /// - `"real-plus"` sets it to $1$.
  /// - `"real-minus"` sets it to $-1$.
  ///
  /// The option requires `gamma: true` or `epsilon: true`.
  /// -> str | none
  epsilon-convention: none,
  /// The maximum number of transformations in each independent part of the
  /// expression, a non-negative integer of at most 4294967295. With `none`,
  /// there is no limit. A partially reduced result remains exact and can be
  /// passed to `simplify-algebra` again.
  /// -> int | none
  max-steps-per-domain: none,
) = (_default-engine().simplify-algebra)(
  expression,
  gamma: gamma,
  color: color,
  epsilon: epsilon,
  contract: contract,
  representations: representations,
  collect-coefficients: collect-coefficients,
  collect-factors: collect-factors,
  gamma-output: gamma-output,
  gamma-ordering: gamma-ordering,
  gamma-evaluate-traces: gamma-evaluate-traces,
  gamma0: gamma0,
  gamma-conjugate: gamma-conjugate,
  gamma-expand-three-gamma-epsilon: gamma-expand-three-gamma-epsilon,
  gamma-scheme: gamma-scheme,
  bmhv-dimension: bmhv-dimension,
  bmhv-hat-dimension: bmhv-hat-dimension,
  bmhv-four-dimensional: bmhv-four-dimensional,
  color-evaluate-traces: color-evaluate-traces,
  color-expand-fierz: color-expand-fierz,
  color-substitute-cof-dimension-invariants: color-substitute-cof-dimension-invariants,
  epsilon-convention: epsilon-convention,
  max-steps-per-domain: max-steps-per-domain,
)

/// Contracts repeated indices and simplifies metric tensors, preserving
/// the free indices of the expression.
///
/// ```example
/// #let e = mul(metric(M, 1, 2), p(slot(M, 2)))
/// #let result = contract(e)
/// <<<#to-typst(result)
/// >>>#change(to-typst(e), to-typst(result))
/// ```
///
/// -> bytes
#let contract(expression) = (_default-engine().contract)(expression)

/// Converts compact metric products to scalar products. For vectors
/// with explicit indices, apply `contract` first.
///
/// ```example
/// #let indexed = mul(p(i), q(i))
/// #let result = to-dots(contract(indexed))
/// <<<#to-typst(result)
/// >>>#change(to-typst(indexed), to-typst(result))
/// ```
///
/// -> bytes
#let to-dots(expression) = (_default-engine().to-dots)(expression)

/// Expands each scalar product into a contraction over a fresh dummy
/// index without expanding the rest of the numerator.
///
/// ```example
/// #let e = dot(p(M), q(M))
/// #let opened = undo-dots(e)
/// <<<#to-typst(opened)
/// >>>#change(to-typst(e), to-typst(opened))
/// ```
///
/// -> bytes
#let undo-dots(expression) = (_default-engine().undo-dots)(expression)

/// Wraps each dummy index in the specified header symbol. Free indices
/// remain unchanged.
///
/// ```example
/// #let e = mul(metric(V, i, j), p(j))
/// #let wrapped = wrap-dummies(e, "w")
/// <<<#to-typst(wrapped)
/// >>>#pair("before", to-typst(e), "dummies", to-typst(wrapped))
/// ```
///
/// -> bytes
#let wrap-dummies(expression, header) = (_default-engine().wrap-dummies)(expression, header)

/// Wraps every free and dummy index in `index_scope(header, index)`.
/// Different headers distinguish otherwise identical index labels.
///
/// ```example
/// #let left = wrap-indices(p(i), "L")
/// #let right = wrap-indices(p(i), "R")
/// <<<#to-typst(left)
/// >>>#pair("L", to-typst(left), "R", to-typst(right))
/// ```
///
/// -> bytes
#let wrap-indices(expression, header) = (_default-engine().wrap-indices)(expression, header)
