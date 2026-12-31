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

#let _trim-math(value) = {
  let trim-array(values) = {
    let values = values.map(_trim-math)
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
  let parsed = parsely.parse(_trim-math(equation), _with-semantic-metadata(grammar))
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
  let parsed = parsely.parse(_trim-math(equation), _with-semantic-metadata(grammar))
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
  tensor-notation.render(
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
    block: block,
  )
}

#let _to-string(engine, expression, settings: _print-settings(preset: "compact")) = str(
  engine.plugin.to_string(cbor.encode((
    expr: _payload(engine, expression),
    settings: settings,
  ))),
)

#let _inspect(engine, expression) = cbor(engine.plugin.inspect(_payload(engine, expression)))

/// Creates an independent set of Tydenso functions.
///
/// Most documents can use the imported functions directly. Call `init`
/// when you want your own defaults or you're developing a compatible plugin.
/// The dictionary includes tensor constructors, Typst math rendering,
/// CBOR inspection, and Idenso transformations.
///
/// Here's a little engine of our own. It uses the bundled plugin and
/// shows the dimension by default. Compare its vector with the ordinary one.
///
/// ```example
/// #let local = init(
///   source: none, namespace: "local",
///   notation: notation(with-dim: true),
/// )
/// #let v = (local.vector)("v")
/// #let e = v(slot(M, 1))
/// >>>#pair("ordinary", to-typst(e), "local", (local.to-typst)(e))
/// ```
///
/// Try teaching the parser that $⊕$ means addition in your document.
///
/// ```example
/// #let rules = (
///   add: (infix: $⊕$, prec: 1, assoc: true),
/// )
/// #let local = init(grammar: rules)
/// #let sum = (local.math)($x ⊕ x$)
/// >>>#change($x ⊕ x$, to-typst(sum))
/// ```
///
/// -> dictionary
#let init(
  /// Default namespace for symbols parsed from Typst math.
  /// -> str
  namespace: "spenso",
  /// Which engine to load.
  ///
  /// - `none` loads the bundled, compressed WebAssembly engine.
  /// - A string gives the path to a compatible plugin.
  /// - Bytes supply the uncompressed module directly.
  /// -> str | bytes | none
  source: none,
  /// Parser grammar used by `math` unless it receives an explicit override.
  /// -> dictionary
  grammar: _default-grammar,
  /// How constructors and `to-typst` display tensors by default.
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
    simplify-color: expression => plugin-module.simplify_color(_payload(engine, expression)),
    simplify-gamma: expression => plugin-module.simplify_gamma(_payload(engine, expression)),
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
/// Interpolate a scalar with `#m` and a function call with `#F(mu, nu)`.
/// For `symbol`, `function`, `tensor`, `vector`, and the named tensor
/// constructors, the parser reads the exact Atom from the attached metadata.
///
/// ```example
/// #let mass = symbol("m", namespace: "model")
/// #let shell = math($#p(slot(M, 1))^2 - #mass^2$)
/// #to-typst(shell)
/// ```
///
/// Use a different addition sign for just one formula. The namespace
/// lets us pick out this particular `x` when we typeset the result.
///
/// ```example
/// #let rules = (add: (infix: $⊕$, prec: 1, assoc: true),)
/// #let e = math($x ⊕ x$, grammar: rules, namespace: "lab")
/// #let style = notation(heads: ("lab::x": $xi$))
/// >>>#change($x ⊕ x$, to-typst(e, notation: style))
/// ```
///
/// A call written directly in math, such as `math($gamma(...)$)`, is
/// literal Atom syntax. The parser keeps the argument order and doesn't
/// infer a tensor signature. Write `gamma(bispinor, bispinor, lorentz)`
/// in storage order or interpolate the typed constructor `#gamma(a, b, mu)`.
///
/// -> bytes
#let math(
  /// Math content, normally written as `$...$`.
  /// -> content
  equation,
  /// The grammar for this expression. With `none`, `math` uses the engine's grammar.
  /// -> dictionary | none
  grammar: none,
  /// The namespace for unannotated symbols. With `none`, the engine chooses its default.
  /// -> str | none
  namespace: none,
) = (_default-engine().math)(equation, grammar: grammar, namespace: namespace)

/// Converts a value to Atom bytes. You can pass annotated math, a number,
/// a string, a slot, a representation, or an existing Atom payload.
///
/// The vector and its byte representation give the same formula.
/// Use the bytes again to form a sum.
///
/// ```example
/// #let v = p(i)
/// #let saved = atom(v)
/// #let twice = add(saved, saved)
/// >>>#change(to-typst(v), to-typst(twice))
/// ```
///
/// -> bytes
#let atom(value) = (_default-engine().atom)(value)

/// Creates a tensor name you can call with any mixture of slots,
/// representations, scalars, display math, and compatible Atom payloads.
///
/// For a non-slot argument, `$x + y$` is a single label and `math($x + y$)`
/// is a sum that Symbolica can manipulate.
///
/// Add both orders of the same pair of indices. Which sum vanishes?
///
/// ```example
/// #let S = tensor("S", symmetric: true)
/// #let F = tensor("F", antisymmetric: true)
/// #let both(T) = add(T(i, j), T(j, i))
/// >>>#pair("symmetric", to-typst(both(S)), "antisymmetric", to-typst(both(F)))
/// ```
///
/// Rotate three indices one place. Now try exchanging only the last two.
///
/// ```example
/// #let C = tensor("C", cycle-symmetric: true)
/// #let turn = sub(C(i, j, k), C(j, k, i))
/// #let swap = sub(C(i, j, k), C(i, k, j))
/// >>>#pair("rotate", to-typst(turn), "exchange", to-typst(swap))
/// ```
///
/// Linearity lets the sum come out of the first argument.
///
/// ```example
/// #let L = tensor("L", linear: true)
/// #let e = L(math($x + y$), i)
/// >>>#change($L_(x+y)^i$, to-typst(e))
/// ```
///
/// A namespace identifies this tensor. A tag lets a single rule
/// style every field in the family.
///
/// ```example
/// #let Z = tensor("Z", namespace: "lab", tags: ("lab::field",))
/// #let style = notation(tags: (
///   "lab::field": ctx => text(blue, (ctx.default)()),
/// ))
/// >>>#pair(inspect(Z(i, j)).name, to-typst(Z(i, j)), "lab::field", to-typst(Z(i, j), notation: style))
/// ```
///
/// Like Spenso's `TensorName`, this registers the symmetry on the Symbolica
/// symbol. Set at most one of `symmetric`, `antisymmetric`, and
/// `cycle-symmetric`. You can use `linear` with any of them.
///
/// -> function
#let tensor(
  /// Tensor name.
  /// -> str
  name,
  /// Symbol namespace.
  /// -> str
  namespace: "spenso",
  /// Whether the value stays the same under any permutation of the arguments.
  /// -> bool
  symmetric: false,
  /// Whether swapping two arguments reverses the sign.
  /// -> bool
  antisymmetric: false,
  /// Whether the value stays the same under cyclic permutations.
  /// -> bool
  cycle-symmetric: false,
  /// Whether the tensor is linear.
  /// -> bool
  linear: false,
  /// Distinct namespaced strings such as `"model::kinematic"`.
  /// These tags travel with the expression in its metadata.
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

/// Creates a callable rank-one tensor name.
///
/// Spenso's Typst notation uses an abstract index for the slot and
/// subscripts for the other arguments.
///
/// ```example
/// #let v = vector("v", namespace: "lab", linear: true)
/// #let label = v($arrow(x + y)$, i)
/// #let sum = v(math($x + y$), i)
/// >>>#pair("one label", to-typst(label), "linear sum", to-typst(sum))
/// ```
///
/// Give momenta a shared tag to pick them out in a longer expression.
///
/// ```example
/// #let r = vector("r", tags: ("lab::momentum",))
/// #let style = notation(tags: (
///   "lab::momentum": ctx => text(blue, (ctx.default)()),
/// ))
/// #to-typst(add(p(i), r(i)), notation: style)
/// ```
///
/// In the first row the arrow and the sum form a single label. You can use accents,
/// fractions, attachments, and arithmetic in a label. To give the vector
/// an algebraic argument, pass `math($x + y$)`.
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
  /// Distinct namespaced strings such as `"model::kinematic"`.
  /// These tags travel with the expression in its metadata.
  /// -> array
  tags: (),
) = (_default-engine().vector)(
  name,
  namespace: namespace,
  linear: linear,
  tags: tags,
)

/// Builds the compact Spenso scalar product `dot(left, right)`.
///
/// For compact Schoonschip notation, give each rank-one tensor its
/// representation and omit the explicit slot. With `M = mink(4)`,
/// `dot(p(M), q(M))` gives the Atom `dot(p(mink(4)),q(mink(4)))`.
///
/// Keep the leg numbers on the vectors or leave them off.
///
/// ```example
/// #let plain = dot(p(M), q(M))
/// #let labelled = dot(p(1, M), q(2, M))
/// >>>#pair("plain", to-typst(plain), "labelled", to-typst(labelled))
/// ```
///
/// -> content
#let dot(left, right) = (_default-engine().dot)(left, right)

/// Builds an Idenso gamma matrix, either on its own or as a chain factor.
///
/// - `gamma(mu)` fills in the chain endpoints for you, giving the Atom
///   `gamma(in,out,lorentz)`.
/// - `gamma(a, b, mu)` uses explicit slots in the same order as the Atom.
///   The first two must belong to `bis(4)` and the third to `mink(d)`.
///   Putting the Lorentz slot first is an error.
///
/// ```example
/// #let mu = slot(M, 1)
/// #let factor = gamma(mu)
/// #let explicit = gamma(a, b, mu)
/// >>>#pair("one argument", to-typst(factor), "three arguments", to-typst(explicit))
/// ```
///
/// -> content
#let gamma(..arguments) = (
  _default-engine().gamma
)(..arguments)

/// Builds the spinor factor $gamma_0$.
///
/// Call `gamma0()` in a chain to use Spenso's hidden `in` and `out`
/// markers. To show both indices, pass two explicit spinor slots.
///
/// ```example
/// #let factor = gamma0()
/// #let explicit = gamma0(a, b)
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
/// >>>#pair("chain factor", to-typst(factor), "explicit slots", to-typst(explicit))
/// ```
///
/// -> content
#let projm(..endpoints) = (_default-engine().projm)(..endpoints)

/// Builds an open Spenso chain with the factors in the order you give them.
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
/// >>>#pair("bra and ket", to-typst(states), "two slots", to-typst(slots))
/// ```
///
/// The brackets are part of the notation. For example, `u(B)` gives
/// the Atom `u(bis(4))` without adding a `bra` or `ket` head.
///
/// -> content
#let chain(start, end, ..factors) = (
  _default-engine().chain
)(start, end, ..factors)

/// Groups factors under Spenso's inert, cycle-symmetric projector.
/// Pass the resulting `cyclic(factors...)` Atom to `trace` to close a chain.
///
/// Start reading at either gamma matrix. The difference of the two
/// rotations vanishes before we even take a trace.
///
/// ```example
/// #let g = gamma(slot(M, 1))
/// #let h = gamma(slot(M, 2))
/// #let a = cyclic(g, h, gamma5())
/// #let b = cyclic(h, gamma5(), g)
/// #let difference = sub(a, b)
/// >>>#pair("group", to-typst(a), "difference", to-typst(difference))
/// ```
///
/// -> content
#let cyclic(..factors) = (_default-engine().cyclic)(..factors)

/// Builds a closed Spenso chain in canonical form.
///
/// Use `trace(B)` for the empty trace. For a cyclic trace, group the
/// factors in one `cyclic(...)` call. This gives exactly
/// `trace(rep,cyclic(factors...))`. The function also accepts an existing
/// `spenso::ordered` group. Passing a raw list of factors is an error.
///
/// ```example
/// #let empty = trace(B)
/// #let loop = trace(B, cyclic(
///   gamma(slot(M, 1)), gamma(slot(M, 2)),
/// ))
/// >>>#pair("empty", to-typst(empty), "two factors", to-typst(loop))
/// ```
///
/// -> content
#let trace(representation, ..factors) = (
  _default-engine().trace
)(representation, ..factors)

/// Creates a symbolic scalar with exact Atom metadata.
/// You can insert the result directly into a formula.
///
/// Give two masses the same short name. Only the tagged one
/// takes on the new notation.
///
/// ```example
/// #let m = symbol("m", namespace: "lab", tags: ("lab::mass",))
/// #let n = symbol("m", namespace: "model")
/// #let style = notation(tags: ("lab::mass": $mu$))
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
  /// Distinct namespaced strings such as `"model::kinematic"`.
  /// These tags travel with the expression in its metadata.
  /// -> array
  tags: (),
) = (_default-engine().symbol)(name, namespace: namespace, tags: tags)

/// Creates a symbolic function you can call from Typst.
///
/// Each call carries the exact Atom for the whole call. For a name
/// you'll use on its own, `symbol` returns non-callable math content.
///
/// Use a tag to put brackets around the argument of a whole family
/// of functions.
///
/// ```example
/// #let f = function("f", namespace: "lab", tags: ("lab::weight",))
/// #let style = notation(tags: (
///   "lab::weight": ctx => $cal(W)[#ctx.visual-arguments.first()]$,
/// ))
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
  /// Distinct namespaced strings such as `"model::kinematic"`.
  /// These tags travel with the expression in its metadata.
  /// -> array
  tags: (),
) = (_default-engine().function)(name, namespace: namespace, tags: tags)

/// Defines a representation and returns a dictionary you can inspect.
///
/// The dictionary also gives you five functions for working with the
/// representation, `slot`, `metric`, `identity`, `flat`, and `dual`.
///
/// Start counting at zero. The third slot returns to the first name,
/// this time with a subscript.
///
/// ```example
/// #let R = representation(
///   "R", 3, namespace: "lab",
///   indices: ($r$, $s$), index-start: 0,
/// )
/// #let T = tensor("T")
/// #let e = T(slot(R, 0), slot(R, 1), slot(R, 2))
/// >>>#pair("palette", to-typst(e), R.namespace + "::" + R.name, to-typst(e, settings: (with-dim: true)))
/// ```
///
/// Put the first slot on the base row and its dual on the opposite row.
///
/// ```example
/// #let show-row(row) = {
///   let R = representation(
///     "R", "D", namespace: row, indices: ($r$, $s$), index-row: row,
///   )
///   let T = tensor("T")
///   T(slot(R, 1), slot(R, 2, dual: true))
/// }
/// >>>#pair("top", to-typst(show-row("top")), "bottom", to-typst(show-row("bottom")))
/// ```
///
/// Compare a representation in its dual orientation with one which
/// is its own dual. Take the dual again in the second column.
///
/// ```example
/// #let R = representation("R", 3, namespace: "dual", is-dual: true)
/// #let S = representation("S", 3, namespace: "lab", self-dual: true)
/// #let v(space) = p(slot(space, 1))
/// >>>#let compare(R) = change(to-typst(v(R)), to-typst(v(dual-representation(R))))
/// >>>#pair("is-dual", compare(R), "self-dual", compare(S))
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
  /// How to display integer indices.
  ///
  /// - With `none`, a built-in representation uses its own palette.
  ///   If there's no built-in palette, the indices stay numeric.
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
/// The upper indices cycle through $mu, nu, rho, sigma, lambda, tau, kappa, omega$. For example,
/// `slot(mink(4), 9)` displays as $mu_1$.
///
/// ```example
/// #let R = mink(4)
/// #let T = tensor("T")
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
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
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let euc(dimension) = (_default-engine().euc)(dimension)

/// Builds a Lorentz representation. Integer slots cycle through
/// $mu, nu, rho, sigma, lambda, tau, kappa, omega$ on the top row, or the bottom row for the dual.
///
/// ```example
/// #let R = lor(4)
/// #let T = tensor("T")
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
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
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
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
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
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
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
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
/// #let slots = range(1, 6).map(n => slot(R, n))
/// #let row = T(..slots)
/// #let dual = p(slot(dual-representation(R), 1))
/// >>>#pair("slots 1–5", to-typst(row), "first dual", to-typst(dual))
/// ```
///
/// -> dictionary
#let cos(dimension) = (_default-engine().cos)(dimension)

/// Pairs an index label with its representation.
///
/// You can read the `representation`, `index`, and `dual` fields of the
/// returned dictionary before you build a tensor.
///
/// Try the same two rows with a palette entry, a string identifier and
/// a handwritten index.
///
/// ```example
/// #let L = lor(4)
/// #let T = tensor("T")
/// #let row(d) = T(
///   slot(L, 1, dual: d),
///   slot(L, "mu", dual: d),
///   slot(L, $mu_1$, dual: d),
/// )
/// >>>#pair("dual: false", to-typst(row(false)), "dual: true", to-typst(row(true)))
/// ```
///
/// A slot also accepts the bytes of a symbol. Here both vectors
/// carry exactly the same index.
///
/// ```example
/// #let n = symbol("n")
/// #let v = p(slot(M, atom(n)))
/// #let w = q(slot(M, n))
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
  /// - A string names a Symbolica identifier and uses Symbolica's
  ///   native quoted Typst output.
  /// - Math such as `$mu_1$` attaches the written notation as safe
  ///   display metadata on a symbolic index.
  /// - Bytes supply an Atom for the index.
  ///
  /// If you've bound `mu` locally, write `$std.sym.mu$` for the literal
  /// Greek letter.
  /// -> int | str | bytes | content
  index,
  /// Whether to wrap the slot with Spenso's dual-index marker.
  /// With `none`, the slot inherits `is-dual` from the representation.
  /// -> bool | none
  dual: none,
) = (_default-engine().slot)(representation, index, dual: dual)

/// Builds the metric tensor for a representation.
///
/// Pass two labels to have Tydenso make the slots for you.
/// If you pass existing slots, Tydenso uses them unchanged.
///
/// The first call takes integer labels. The second one uses two slots
/// we already have.
///
/// ```example
/// #let g = metric(mink(4), 1, 2)
/// #let h = metric(euc(3), i, j)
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
/// >>>#pair("base", to-typst(flat), "dual", to-typst(flat-tensor(dual, 1, 2)))
/// ```
///
/// -> content
#let flat-tensor(representation, first, second) = (
  _default-engine().flat-tensor
)(representation, first, second)

/// Returns the paired representation. For a self-dual representation,
/// the base orientation stays the same.
///
/// ```example
/// #let v(R) = p(slot(R, 1))
/// #let dual(R) = v(dual-representation(R))
/// >>>#let compare(R) = change(to-typst(v(R)), to-typst(dual(R)))
/// >>>#pair("Lorentz", compare(lor(4)), "Euclidean", compare(euc(3)))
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
/// >>>#change($(6 x)/(9 y)$, to-typst(fraction))
/// ```
///
/// -> bytes
#let div(numerator, denominator) = (_default-engine().div)(numerator, denominator)

/// Raises `base` to `exponent`. You can use expressions or constructor
/// values for either argument.
///
/// ```example
/// #let square = pow(add(x, y), 2)
/// #let inverse = pow(add(x, y), -2)
/// >>>#pair("2", to-typst(square), "−2", to-typst(inverse))
/// ```
///
/// -> bytes
#let pow(base, exponent) = (_default-engine().pow)(base, exponent)

/// Configures Spenso's string printer for `to-string`.
///
/// Each option left at `none` inherits its value from the preset.
/// To change how tensors look on the page, use `notation`.
///
/// Watch the two ordinary parameters. The presets choose different
/// places to put them.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let e = A(7, 2, i)
/// #let show-as(preset) = to-string(e,
///   settings: print-settings(preset: preset),
/// )
/// >>>#pair("compact", raw(show-as("compact")), "typst", raw(show-as("typst")))
/// ```
///
/// Turn scripts off to compare the two separators in parentheses.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let show-as(s, c) = to-string(A(7, 2, i),
///   settings: print-settings(
///     symbol-scripts: s, commas: c,
///   ),
/// )
/// >>>#variants(((true, false), (false, false), (false, true)),
/// >>>  (s, c) => raw(show-as(s, c)),
/// >>>)
/// ```
///
/// Print one index with and without its dimension.
///
/// ```example
/// #let show-as(d) = to-string(p(i),
///   settings: print-settings(with-dim: d),
/// )
/// >>>#pair("false", raw(show-as(false)), "true", raw(show-as(true)))
/// ```
///
/// Try a chain to see which delimiters surround the two factors.
///
/// ```example
/// #let e = chain(a, b, gamma0(), gamma5())
/// #let show-as(b) = to-string(e,
///   settings: print-settings(parens: b),
/// )
/// >>>#pair("true", raw(show-as(true)), "false", raw(show-as(false)))
/// ```
///
/// Let's use `p(i)` as a label inside Spenso's lower-index marker,
/// `dind`. Watch the `i` inside the parentheses as we switch
/// `index-subscripts` off. The first underscore belongs to `dind`.
///
/// ```example
/// #let lower = function("dind")
/// #let label = lower(p(i))
/// #let show-as(flag) = {
///   let s = print-settings(index-subscripts: flag)
///   to-string(label, settings: s)
/// }
/// >>>#assert(show-as(true) != show-as(false))
/// >>>#pair("true", raw(show-as(true)), "false", raw(show-as(false)))
/// ```
///
/// -> dictionary
#let print-settings(
  /// The starting set of options.
  ///
  /// - `"typst"` enables index subscripts and symbol scripts.
  /// - `"compact"` disables both. This is the preset `to-string` uses
  ///   when you omit its `settings` argument.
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

/// Chooses how Tydenso typesets tensors in your document.
///
/// Let's typeset the same tensor three ways. Watch where the vector goes
/// when we change the layout.
///
/// ```example
/// #let L = lor(4)
/// #let A = tensor("A", namespace: "layout")
/// #let e = A(slot(L, 1), p(1, L), slot(L, 2, dual: true))
/// #let draw(layout) = to-typst(e, notation: notation(
///   tensor-layout: layout,
/// ))
/// >>>#variants((("ports",), ("schoonschip",), ("call",)), draw)
/// ```
///
/// For a component, keep the ordinary arguments in parentheses.
/// Only the coordinates change their position.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let cind = function("cind")
/// #let e = A(x, 7, cind(0, 1))
/// #let style(s) = notation(component-style: s)
/// >>>#pair("superscript", to-typst(e, notation: style("superscript")), "array", to-typst(e, notation: style("array")))
/// ```
///
/// Make room between the indices, then ask which space each one belongs to.
///
/// ```example
/// #let e = metric(M, 1, 2)
/// #let style(gap, dim) = notation(
///   index-gap: gap, with-dim: dim,
/// )
/// >>>#variants(((0.05em, false), (0.7em, false), (0.7em, true)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// A chain has its own spacing. Look between the factors first, then
/// at the brackets around the whole chain.
///
/// ```example
/// #let e = chain(a, b, gamma(slot(M, 1)), gamma5())
/// #let style(gap, brackets) = notation(
///   factor-gap: gap, parens: brackets,
/// )
/// >>>#variants(((0.05em, true), (0.8em, true), (0.8em, false)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// Move ordinary parameters into parentheses. A comma makes it
/// easier to tell two numbers apart.
///
/// ```example
/// #let A = tensor("A", namespace: "demo")
/// #let e = A(7, 2, i)
/// #let style(s, c) = notation(
///   symbol-scripts: s, commas: c,
/// )
/// >>>#variants(((true, false), (false, false), (false, true)),
/// >>>  (a, b) => to-typst(e, notation: style(a, b)),
/// >>>)
/// ```
///
/// Pass a dictionary as a starting point. A named option wins if
/// you give it again.
///
/// ```example
/// #let base = (tensor-layout: "call", commas: false)
/// #let first = notation(settings: base)
/// #let second = notation(settings: base, commas: true)
/// >>>#pair("inherited", to-typst(metric(M, 1, 2), notation: first), "overridden", to-typst(metric(M, 1, 2), notation: second))
/// ```
///
/// Give a symbol a new face and a function its own brackets.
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
/// >>>#change(to-typst(f(x)), to-typst(f(x), notation: style))
/// ```
///
/// Pick out a tagged function and an antisymmetric tensor. Here
/// we keep the tensor's indices and color the whole expression.
///
/// ```example
/// #let w = function("w", tags: ("lab::weight",))
/// #let F = tensor("F", antisymmetric: true)
/// #let style = notation(
///   tags: ("lab::weight": ctx => $bold(W)(#ctx.visual-arguments.first())$),
///   classes: ("antisymmetric": ctx => text(blue, (ctx.default)())),
/// )
/// #let expr = mul(w(x), F(i, j))
/// >>>#change(to-typst(expr), to-typst(expr, notation: style))
/// ```
///
/// Use `heads` and `calls` for an exact namespaced symbol or a whole call.
/// Use `tags` and `classes` to style a family. A full-call renderer can
/// read all the arguments from its context. Tydenso attaches the exact
/// Atom after the renderer returns.
///
/// -> dictionary
#let notation(
  /// Settings to start from. Named options you supply take precedence.
  /// -> dictionary
  settings: (:),
  /// Where to put a compact vector inside a tensor.
  ///
  /// - `"ports"` (the default) puts the bra or ket outside and leaves a
  ///   hollow port in the corresponding column.
  /// - `"schoonschip"` puts the bold vector in its aligned script column.
  /// - `"call"` lists the upper entries first, then a semicolon and the
  ///   lower entries. A lower-only call starts with the semicolon.
  /// -> str | none
  tensor-layout: none,
  /// How to display concrete coordinates.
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

/// Combines notation layers. Pass the most general one first and the
/// most specific one last.
///
/// The last layer changes `x` and leaves the rule for `y` in place.
///
/// ```example
/// #let first = notation(heads: (
///   "spenso::x": $alpha$, "spenso::y": $beta$,
/// ))
/// #let last = notation(heads: ("spenso::x": $xi$))
/// #let both = merge-notation(first, last)
/// >>>#pair("first", to-typst(add(x, y), notation: first), "merged", to-typst(add(x, y), notation: both))
/// ```
///
/// -> dictionary
#let merge-notation(..layers) = tensor-notation.merge-notation(..layers)

/// Typesets an expression as Typst math.
///
/// The plugin supplies an Atom tree. Ordinary Typst functions lay out
/// tensors, indices, gamma matrices, dots, chains, and traces, preserving
/// the structure of the surrounding algebra. If you customize a whole
/// call, Tydenso attaches its exact Atom once the renderer returns.
///
/// Keep one formula in the line and give the other a line of its own.
///
/// ```example
/// #let e = div(x, add(x, 1))
/// Inline #to-typst(e, block: false) here.
/// #to-typst(e, block: true)
/// ```
///
/// Use `settings` for a quick change or save a notation to reuse.
///
/// ```example
/// #let e = p(slot(M, 1))
/// #let details = (with-dim: true,)
/// #let style = notation(tensor-layout: "call")
/// #let first = to-typst(e, settings: details)
/// #let second = to-typst(e, notation: style)
/// >>>#pair("settings", first, "notation", second)
/// ```
///
/// -> content
#let to-typst(
  /// Atom payload or constructor value.
  expression,
  /// Shorthand for building the default notation with these settings.
  /// Choose either `settings` or `notation`. Passing both is an error.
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
/// Look at `kind` to distinguish a `symbol`, `number`, `function`, `sum`,
/// `product`, or `power`. On a function you can also read its full and
/// short names, arguments, and symmetry flags.
///
/// ```example
/// #let F = tensor("F", antisymmetric: true)
/// #let e = F(i, j)
/// #let tree = inspect(e)
/// >>>#grid(columns: 2, gutter: 6pt, align: horizon,
/// >>>  [expression], to-typst(e), [node], tree.kind, [name], raw(tree.name),
/// >>>  [arguments], str(tree.arguments.len()), [antisymmetric], repr(tree.antisymmetric),
/// >>>)
/// ```
///
/// Use the tree to inspect the expression. Keep the original Atom for
/// lossless transformations.
///
/// -> dictionary
#let inspect(expression) = (_default-engine().inspect)(expression)

/// Puts a tensor function in Idenso's canonical form.
///
/// Turn one call into a single symbol. Look for the argument in
/// the new name.
///
/// ```example
/// #let f = function("f")
/// #let e = f(3)
/// #let cooked = cook-function(e)
/// >>>#pair(inspect(e).kind, to-typst(e), inspect(cooked).kind, to-typst(cooked))
/// ```
///
/// -> bytes
#let cook-function(expression) = (_default-engine().cook-function)(expression)

/// Puts the indices of an expression in Idenso's canonical form.
///
/// Here the index itself is a call. Only that inner name changes.
///
/// ```example
/// #let h = function("h")
/// #let e = p(slot(M, atom(h(1))))
/// #let cooked = cook-indices(e)
/// >>>#change(to-typst(e), to-typst(cooked))
/// ```
///
/// -> bytes
#let cook-indices(expression) = (_default-engine().cook-indices)(expression)

/// Takes the Dirac adjoint of a tensor expression.
///
/// Read the Lorentz indices from left to right before and after
/// taking the adjoint.
///
/// ```example
/// #let e = chain(a, b,
///   gamma(slot(M, 1)), gamma(slot(M, 2)),
/// )
/// #let adjoint = dirac-adjoint(e)
/// >>>#change(to-typst(e), to-typst(adjoint))
/// ```
///
/// -> bytes
#let dirac-adjoint(expression) = (_default-engine().dirac-adjoint)(expression)

/// Returns the free indices as an array of Atom payloads.
/// You can pass each one to `to-string`, `to-typst`, or `inspect`.
///
/// ```example
/// #let e = mul(metric(V, i, j), p(j))
/// #let free = list-dangling(e)
/// >>>#pair("expression", to-typst(e), "free slot", free.map(to-typst).join([, ]))
/// ```
///
/// -> array
#let list-dangling(expression) = (_default-engine().list-dangling)(expression)

/// Reduces color generators, structure constants, and color traces to
/// metrics and the invariants $C_F$, $C_A$, and $T_R$.
///
/// ```example
/// #let t = function("t")
/// #let A = coad(8)
/// #let loop = trace(cof(3), cyclic(
///   t(slot(A, 1), "in", "out"),
///   t(slot(A, 2), "in", "out"),
/// ))
/// #let result = simplify-color(loop)
/// >>>#pair("trace", to-typst(loop), "reduced", to-typst(result))
/// ```
///
/// -> bytes
#let simplify-color(expression) = (_default-engine().simplify-color)(expression)

/// Simplifies gamma matrices using the Clifford algebra.
///
/// - In a closed chain, it evaluates the trace.
/// - In an open chain, it contracts repeated Lorentz indices and leaves
///   the bispinor endpoints free.
///
/// ```example
/// #let g = gamma(slot(M, 1))
/// #let h = gamma(slot(M, 2))
/// #let loop = trace(B, cyclic(g, h))
/// #let open = chain(a, b, g, h, g)
/// #let reduce(e) = to-typst(simplify-gamma(e))
/// >>>#pair("trace", change(to-typst(loop), reduce(loop)),
/// >>>  "chain", change(to-typst(open), reduce(open)))
/// ```
///
/// -> bytes
#let simplify-gamma(expression) = (_default-engine().simplify-gamma)(expression)

/// Contracts repeated indices and simplifies metric tensors.
/// Here the second index disappears, leaving the first one on the vector.
///
/// ```example
/// #let e = mul(metric(M, 1, 2), p(slot(M, 2)))
/// #let result = contract(e)
/// >>>#change(to-typst(e), to-typst(result))
/// ```
///
/// -> bytes
#let contract(expression) = (_default-engine().contract)(expression)

/// Turns compact metric products into scalar products.
/// If your vectors still carry explicit indices, call `contract` first.
///
/// ```example
/// #let indexed = mul(p(i), q(i))
/// #let result = to-dots(contract(indexed))
/// >>>#change(to-typst(indexed), to-typst(result))
/// ```
///
/// -> bytes
#let to-dots(expression) = (_default-engine().to-dots)(expression)

/// Opens each scalar product into a contraction over a fresh dummy
/// index. The rest of the numerator stays unexpanded.
///
/// ```example
/// #let e = dot(p(M), q(M))
/// #let opened = undo-dots(e)
/// >>>#change(to-typst(e), to-typst(opened))
/// ```
///
/// -> bytes
#let undo-dots(expression) = (_default-engine().undo-dots)(expression)

/// Wraps each dummy index in the given header symbol, leaving free
/// indices alone.
///
/// The free index stays put. Look for `w` on the repeated one.
///
/// ```example
/// #let e = mul(metric(V, i, j), p(j))
/// #let wrapped = wrap-dummies(e, "w")
/// >>>#pair("before", to-typst(e), "dummies", to-typst(wrapped))
/// ```
///
/// -> bytes
#let wrap-dummies(expression, header) = (_default-engine().wrap-dummies)(expression, header)

/// Wraps each index, free or dummy, in `index_scope(header, index)`.
///
/// Give two copies of the same vector different index scopes.
///
/// ```example
/// #let left = wrap-indices(p(i), "L")
/// #let right = wrap-indices(p(i), "R")
/// >>>#pair("L", to-typst(left), "R", to-typst(right))
/// ```
///
/// -> bytes
#let wrap-indices(expression, header) = (_default-engine().wrap-indices)(expression, header)
