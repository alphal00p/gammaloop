#import "@preview/tidy:0.4.3"
#import "lib.typ" as tydenso

#let manifest = toml("typst.toml")
#let package-version = manifest.package.version
#let repository = "https://github.com/alphal00p/gammaloop"
#let spenso-guide = "https://symbolica.io/docs/python_api/community/spenso/index.html"
#let idenso-guide = "https://symbolica.io/docs/python_api/community/idenso/index.html"
#let accent = rgb("#704b7c")
#let pale-accent = rgb("#f5eef8")
#let muted = rgb("#61616b")

// `typst_packages.py validate` compares the title's version with `typst.toml`.
#set document(title: "Tydenso Manual " + package-version, author: "Tydenso contributors")
#set page(
  paper: "a4",
  margin: (x: 20mm, top: 19mm, bottom: 18mm),
  header: context {
    if counter(page).get().first() > 1 {
      set text(size: 8pt, fill: muted)
      grid(columns: (1fr, auto), [Tydenso], [Version #package-version])
      line(length: 100%, stroke: 0.35pt + rgb("#d7cfda"))
    }
  },
  footer: context {
    if counter(page).get().first() > 1 {
      align(center, text(size: 8pt, fill: muted, counter(page).display("1")))
    }
  },
)
#let body-font = "Libertinus Serif"
#let title-font = ("Hanken Grotesk", body-font)
#let body-size = 10.5pt
#set text(font: body-font, size: body-size)
#set par(justify: true, leading: 0.65em)
#show table: set par(justify: false)
#set heading(numbering: "1.1.1")
#show heading: set text(font: title-font, fill: accent)
#show heading: set block(above: 1.5em, below: 0.8em)
// Tidy sets "Parameters" at level 4 and each parameter name at level 5.
#show heading.where(level: 4): set heading(numbering: none, outlined: false, bookmarked: false)
#show heading.where(level: 5): set heading(numbering: none, outlined: false, bookmarked: false)
#show link: set text(fill: accent)
#show raw: set text(font: "DejaVu Sans Mono")
#show raw.where(block: true): set text(size: 8.5pt)
#show raw.where(block: true): set par(justify: false, leading: 0.42em)
#show selector.or(
  raw.where(block: true, lang: "typ"),
  raw.where(block: true, lang: "typst"),
  raw.where(block: true, lang: "text"),
): set block(
  width: 100%,
  breakable: false,
  above: 1.2em,
  below: 1.4em,
  outset: 0.5em,
  inset: 0pt,
  radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f7f2fa"), 0%), (rgb("#f7f2fa"), 55%),
    (white, 84%), (white, 100%),
  ),
)
#show table: it => {
  show raw.where(block: true): set block(
    width: auto, inset: 0pt, outset: 0pt, fill: none, above: 0pt, below: 0pt,
  )
  it
}

#let callout(title, body) = block(
  width: 100%,
  breakable: false,
  inset: 9pt,
  radius: 3pt,
  fill: pale-accent,
  stroke: (left: 2.2pt + accent),
)[
  #text(weight: "bold", fill: accent)[#title]
  #body
]

#let example-preamble = "#import tydenso: *\n"
// The same inputs appear above the reference and in its evaluation scope.
#let reference-inputs = ```typ
#let (M, B, V) = (mink(4), bis(4), euc(3))
#let (i, j, k) = range(1, 4).map(n => slot(V, n))
#let (a, b) = (slot(B, 1), slot(B, 2))
#let (p, q) = (vector("p"), vector("q"))
#let (x, y) = (symbol("x"), symbol("y"))
```

#let result-ink = rgb("#11685f")
#let rule = 0.45pt + rgb("#d7cfda")
#let change(before, after) = grid(
  columns: 3, align: center + horizon, column-gutter: 0.7em,
  before, text(fill: muted, $arrow.r.long$), text(fill: result-ink, after),
)
#let labelled(label, one, other, two) = grid(
  columns: 2, align: (left + horizon, center + horizon),
  column-gutter: 1em, row-gutter: 0.7em,
  text(size: 8.5pt, fill: muted, label), one,
  text(size: 8.5pt, fill: muted, other), two,
)
#let pair(label, one, other, two) = labelled(label, one, other, text(fill: result-ink, two))
// Each row is a `(before, after)` array, and only its result is tinted.
#let changes(label, one, other, two) = labelled(label, change(..one), other, change(..two))
// Keep column headings, baseline alignment and result colors consistent
// across comparisons, including those evaluated by Tidy.
#let comparison(headings, ..rows) = {
  let n = headings.len()
  table(
    columns: (auto,) + (1fr,) * (n - 1),
    align: (x, _) => horizon + if x == 0 { left } else { center },
    stroke: rule,
    inset: (x: 7pt, y: 6pt),
    fill: (_, y) => if y == 0 { pale-accent } else { white },
    table.header(..headings.map(h => text(size: 9pt, weight: "bold", fill: accent, h))),
    ..rows.pos().map(row => row.enumerate().map(((x, cell)) => {
      if x == 0 { text(size: 9pt, fill: muted, cell) }
      else if x == n - 1 { text(fill: result-ink, cell) }
      else { cell }
    })).flatten(),
  )
}
#let variants(cases, render) = grid(
  columns: 2, align: (right + horizon, center + horizon),
  // Representation names extend beyond the line box of the index row.
  column-gutter: 7pt, row-gutter: 12pt,
  ..cases.map(args => (
    text(size: 8.5pt, fill: muted, args.map(repr).join(" · ")), render(..args),
  )).flatten(),
)
#let _example-code(code) = {
  set par(justify: false, leading: 0.42em)
  show raw.where(block: true): set block(
    width: auto, inset: 0pt, outset: 0pt, fill: none, above: 0pt, below: 0pt,
  )
  show raw: set text(size: 8.5pt)
  code
}

#let _example-listing(code) = block(
  width: 100%,
  outset: 0.5em,
  radius: 4pt,
  fill: gradient.linear(
    dir: ltr,
    (rgb("#f7f2fa"), 0%), (rgb("#f7f2fa"), 55%),
    (white, 84%), (white, 100%),
  ),
  code,
)

#let example-layout(code, preview, stacked: false) = block(
  width: 100%, breakable: false, above: 1.3em, below: 1.5em,
  {
    set text(font: body-font, size: body-size)
    set par(justify: false, leading: 0.42em)
    set table(stroke: rule, inset: (x: 8pt, y: 6pt), align: horizon)
    let source = _example-code(code)
    let result = text(size: 11pt, preview)
    layout(size => context {
      let gap = 1.2em.to-absolute()
      let code-width = measure(source).width
      let output-width = calc.max(
        measure(result).width,
        measure(width: size.width, result).width,
      )
      let beside = not stacked and output-width <= 0.52 * size.width and (
        code-width + output-width + gap <= size.width
      )
      grid(
        columns: if beside { (1fr, auto) } else { (1fr,) },
        align: horizon,
        gutter: gap,
        _example-listing(source),
        align(center, if output-width > size.width {
          scale(size.width / output-width * 100%, reflow: true, result)
        } else { result }),
      )
    })
  },
)
#let docs = tidy.parse-module(
  read("lib.typ"),
  name: "tydenso",
  scope: (tydenso: tydenso, change: change, pair: pair, changes: changes, variants: variants),
  preamble: example-preamble + reference-inputs.text + "\n",
)
#let reference-style = {
  let style = tidy.utilities.get-style-functions(tidy.styles.default)
  style.show-example = (..args) => tidy.show-example.show-example(..args, layout: example-layout)
  // Tidy reads default expressions straight from the function signatures.
  let public-defaults = (
    "_print-settings(preset: \"compact\")": "print-settings(preset: \"compact\")",
    "_default-grammar": "engine grammar",
    "tensor-notation.default-notation()": "notation()",
  )
  let parameter-block = style.show-parameter-block
  style.show-parameter-block = (default: none, ..args) => {
    let shown = if default != none { public-defaults.at(default, default: default) }
    let entry = parameter-block(..args, default: shown)
    block(width: 100%, inset: entry.inset, breakable: false, entry.body)
  }
  style.show-function = (fn, style-args) => {
    if style-args.colors == auto { style-args.colors = tidy.styles.default.colors }
    let desc = fn.description
    let fence = desc.position("```")
    let (lead, rest) = if fence != none and fence <= 450 {
      (desc.slice(0, fence), desc.slice(fence))
    } else {
      let split = desc.position("\n\n")
      if split == none or desc.len() <= 450 {
        (desc, "")
      } else {
        (desc.slice(0, split), desc.slice(split))
      }
    }
    block(sticky: true, width: 100%, above: 1.4em, below: 0.4em)[
      #heading(fn.name, level: style-args.first-heading-level + 1)
      #if style-args.enable-cross-references {
        label(style-args.label-prefix + fn.name + "()")
      }
      #if lead.trim() != "" {
        tidy.utilities.eval-docstring(lead, style-args)
      }
    ]
    if rest.trim() != "" {
      tidy.utilities.eval-docstring(rest, style-args)
    }
    block(breakable: style-args.break-param-descriptions, {
      heading(
        tidy.utilities.get-local-name("parameters", style-args: style-args),
        level: style-args.first-heading-level + 2,
      )
      (style-args.style.show-parameter-list)(fn, style-args: style-args)
    })
    for (name, info) in fn.args {
      if style-args.omit-private-parameters and name.starts-with("_") {
        continue
      }
      let types = info.at("types", default: ())
      let description = info.at("description", default: "")
      if description == "" and style-args.omit-empty-param-descriptions { continue }
      (style-args.style.show-parameter-block)(
        name, types, tidy.utilities.eval-docstring(description, style-args),
        style-args,
        show-default: "default" in info,
        default: info.at("default", default: none),
        function-name: style-args.label-prefix + fn.name,
      )
    }
    v(4.8em, weak: true)
  }
  style
}
#let worked-example(code) = tidy.show-example.show-example(
  raw(code.text, lang: "typ", block: true),
  scope: (tydenso: tydenso, comparison: comparison, change: change),
  preamble: example-preamble,
  mode: "markup",
  layout: example-layout,
)
#show raw.where(lang: "worked"): worked-example

#import "examples/reductions.typ" as example

#let quark-loop = box(width: 220pt, height: 102pt, {
  // Each turn runs back across the baseline before continuing to the next.
  let gluon = curve(
    curve.move((0pt, 0pt)),
    ..range(8).map(i => {
      let x = i * 10pt
      (
        curve.cubic((x + 10pt, -8pt), (x + 9pt, 5pt), (x + 5pt, 5pt)),
        curve.cubic((x + 1pt, 5pt), (x, -8pt), (x + 10pt, 0pt)),
      )
    }).flatten(),
    stroke: accent + 1.4pt,
  )
  place(center + horizon, circle(radius: 27pt, fill: pale-accent))
  for dx in (0pt, 140pt) { place(left + top, dx: dx, dy: 51pt, gluon) }
  place(center + horizon, example.fermion-loop(30pt, accent, result-ink, 1.6pt))
  set text(size: 13pt)
  place(center + top, tydenso.to-typst(example.p(1)))
  place(center + bottom, tydenso.to-typst(example.p(2)))
  place(center + horizon, dx: -45pt, dy: -16pt, $mu, a$)
  place(center + horizon, dx: 45pt, dy: -16pt, $nu, b$)
})

#let cover-result = {
  import tydenso: *
  let color-loop = example.color-loop
  let label(body) = grid(columns: (1fr, auto, 1fr), align: horizon, column-gutter: 9pt,
    line(length: 100%, stroke: rule), text(font: title-font, size: 11pt, weight: "bold", fill: accent, body),
    line(length: 100%, stroke: rule),
  )
  block(width: 86%, radius: 7pt, stroke: rule, inset: (x: 22pt, y: 20pt), {
    set text(size: 17pt)
    label[Dirac trace in four dimensions]
    v(17pt)
    to-typst(example.loop)
    v(16pt)
    text(fill: result-ink)[$= #to-typst(example.expansion)$]
    v(22pt)
    label[Color trace in $op("SU")(N)$]
    v(17pt)
    $ #to-typst(color-loop) = #text(fill: result-ink, to-typst(simplify-algebra(color-loop))) $
  })
}

#align(center)[
  #set par(spacing: 0pt)
  #v(25mm)
  #text(font: title-font, size: 40pt, weight: "bold", fill: accent)[Tydenso]
  #v(7mm)
  #text(font: title-font, size: 17pt, fill: muted)[Symbolic tensor algebra inside Typst]
  #v(9mm)
  #text(size: 11pt)[User manual · version #package-version]
  #v(19mm)
  #quark-loop
  #v(10mm)
  #cover-result
  #v(8mm)
  #block(width: 75%)[
    The two gluon vertices carry Lorentz indices $mu, nu$ and color indices
    $a, b$. Tydenso evaluates both traces as Typst compiles this page.
  ]
  #v(20mm)
  #link(repository)[Repository] ·
  #link(repository + "/blob/main/tydenso/LICENSE")[MIT license] ·
  #link(spenso-guide)[Spenso Python API] ·
  #link(idenso-guide)[Idenso Python API]
]

#pagebreak()
#text(font: title-font, size: 22pt, weight: "bold", fill: accent)[Contents]
#v(5mm)
#outline(title: none, depth: 2, indent: auto)
#pagebreak()

= Metric contraction

Tydenso evaluates symbolic tensor algebra directly inside Typst 0.15.0 or
newer. The package on Typst Universe bundles the WebAssembly engine, so
every contraction, Dirac trace, and color reduction runs at compile time
without a separate Symbolica installation.

#raw(
  "#import \"@preview/tydenso:" + package-version + "\": *",
  lang: "typ",
  block: true,
)

Every tensor index is represented by a _slot_, pairing an index label with
the space it belongs to. In four-dimensional Minkowski space, `slot(V, 1)`
and `slot(V, 2)` print as $mu$ and $nu$; repeating `nu` on both the metric
and the vector instructs `contract` to sum over it.

```worked
#let V = mink(4)
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")

#let before = math($#metric(V, mu, nu) #p(nu)$)
#let after = contract(before)

$
  #to-typst(before)
  quad arrow.r.long quad
  #to-typst(after)
$
```

Internally, every tensor constructor attaches the exact Symbolica
expression—an _Atom_—as versioned metadata on the rendered math. Passing a
Typst equation to `math` combines those annotated factors into raw Atom
bytes for `contract`, whose result can be typeset with `to-typst` or fed
directly into further reductions.

== Using a local copy

For local development, copy or symlink the repository's `tydenso/typst`
directory into Typst's local package tree (on Linux, the path below for
this release):

#raw(
  "~/.local/share/typst/packages/local/tydenso/" + package-version,
  lang: "text",
  block: true,
)

You can then import #raw("@local/tydenso:" + package-version), or import
`tydenso/typst/lib.typ` directly inside a checkout, keeping the compressed
engine and its loader alongside the source files.

== Spenso's Python API and Typst

Spenso and Tydenso share the same underlying tensor model, differing
mainly in how slots are constructed:

#table(
  columns: (1fr, 1fr),
  inset: 7pt,
  stroke: 0.4pt + rgb("#d7cfda"),
  table.header([*Python*], [*Typst*]),
  [```python
from symbolica.community.tensor import (
    Representation,
    TensorExpression,
    TensorName,
)
V = Representation.mink(4)
mu = V("mu")
nu = V("nu")
p = TensorName.vector("p")
expr = TensorExpression.g(mu, nu) * p(nu)
```],
  [```typst
#let V = mink(4)
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")
#let expr = math($#metric(V, mu, nu) #p(nu)$)
```],
)

Whereas Python calls a representation object directly to construct a
slot, Typst represents spaces and slots as plain dictionaries and uses
`slot(V, 1)` instead; rank-one tensor names like `p` are callable in both.

= Tensor expressions

== Choosing index names

Instead of requiring manual Greek or Latin names for every index, each
representation carries a _palette_ mapping positive integers to display
symbols. Built-in palettes cycle after their last name and append a numeric
subscript on subsequent cycles—so `slot(mink(4), 5)` displays as $lambda$
and `slot(mink(4), 9)` as $mu_1$.

#{
  import tydenso: *
  let T = tensor("T", namespace: "palette")
  let rows = (
    ("mink(4)", mink(4)), ("euc(3)", euc(3)), ("lor(4)", lor(4)),
    ("bis(4)", bis(4)), ("spf(2)", spf(2)), ("cof(3)", cof(3)),
    ("coad(8)", coad(8)), ("cos(6)", cos(6)),
  )
  block(breakable: false, comparison(
    ("Constructor", "Class", "Slots 1 to 9", "Dual of slots 1 and 2"),
    ..rows.map(((name, R)) => {
      let dual = dual-representation(R)
      (
        raw(name),
        if R.name == "mink" { "inline metric" } else if R.self-dual { "self-dual" } else { "dualizable" },
        to-typst(T(..range(1, 10).map(n => slot(R, n)))),
        to-typst(T(slot(dual, 1), slot(dual, 2))),
      )
    }),
  ))
}

`mink` and `lor` share the same Greek palette yet behave differently
under duality: Minkowski space carries an inline metric and is self-dual,
whereas the dual of `lor` flips its indices onto the opposite script row.

Custom representations can define their own palette through `indices`
(without `indices`, integer slots render as plain numbers). Explicit
labels bypass the palette altogether: a math label like $rho_2$ creates a
symbolic index with that exact display form, while a string names a
Symbolica identifier. Passing `with-dim: true` to `notation` annotates
each index with its representation and dimension.

```worked
#let M = representation(
  "M",
  4,
  namespace: "example",
  self-dual: true,
  indices: ($std.sym.mu$, $std.sym.nu$),
)
#let T = tensor("T", namespace: "example")
#let expression = T(
  slot(M, 1),       // mu
  slot(M, 2),       // nu
  slot(M, 3),       // mu_1
  slot(M, $rho_2$), // exactly the index written here
)

#let detailed = notation(with-dim: true)
$ #to-typst(expression, notation: detailed) $
```

Because spaces and slots are ordinary Typst dictionaries, you can inspect
their `name`, `dimension`, `index`, and `dual` fields before building any
tensor—useful when writing generic helpers or checking dimensions in loops.

```worked
#let color = cof(3)
#let i = slot(color, 1)
#let j-lower = slot(color, 2, dual: true)

#table(
  columns: (auto, 1fr),
  inset: 5pt,
  [representation], [#color.name],
  [dimension], [#color.dimension],
  [first index], [#i.index],
  [second index is dual], [#j-lower.dual],
)
```

`i.index` preserves the raw value `1` even though the slot typesets as
$i$. Use `dual-representation` to obtain the paired dual space;
`metric`, `identity-tensor`, and `flat-tensor` accept both raw index labels
and pre-built slots.

== Permutation symmetry

Declaring a tensor with `symmetric: true`, `antisymmetric: true`, or
`cycle-symmetric: true` registers that symmetry directly on the Symbolica
symbol, matching Spenso's `TensorName`. For an antisymmetric tensor $F$,
swapping its two indices flips the sign, so the sum of both orderings
cancels immediately during construction.

```worked
#let V = euc(3)
#let mu-slot = slot(V, $std.sym.mu$)
#let nu-slot = slot(V, $std.sym.nu$)
#let F = tensor("F", antisymmetric: true)

#let cancellation = math($#F(mu-slot, nu-slot) + #F(nu-slot, mu-slot)$)
$ F^(std.sym.mu std.sym.nu) + F^(std.sym.nu std.sym.mu) = #to-typst(cancellation) $
```

A symmetric tensor remains invariant under the same exchange, and in both
cases Symbolica canonicalizes the arguments before collecting like terms.
At most one permutation symmetry may be chosen, independently of
`linear: true`.

```worked
#let V = euc(3)
#let (i, j) = (slot(V, 1), slot(V, 2))
#let S = tensor("S", symmetric: true)
#let F = tensor("F", antisymmetric: true)
#let swap(T) = (T(i, j), T(j, i))
#let sum(T) = add(..swap(T))
#let difference(T) = sub(..swap(T))
<<<// Renders the "Sum" column for both rows below.
<<<$ #to-typst(sum(S)), quad #to-typst(sum(F)) $
>>>#comparison(("Symmetry", "Original", "Exchanged", "Sum", "Difference"),
>>>  ..(("Symmetric", S), ("Antisymmetric", F)).map(((name, T)) => {
>>>    let (a, b) = swap(T)
>>>    (name, to-typst(a), to-typst(b), to-typst(sum(T)), to-typst(difference(T)))
>>>  }),
>>>)
```

== Typst math and symbolic expressions

Inside `math($...$)`, interpolate tensor or vector calls with `#F(...)`
and `#p(...)` and scalar symbols with `#mass`. Dimensions can themselves
be symbolic—as in the $D$-dimensional mass-shell relation below.

```worked
#let V = mink("D")
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")
#let mass = symbol("m", namespace: "model")

#let shell = math($#metric(V, mu, nu) #p(mu) #p(nu) - #mass^2$)
$ #to-typst(shell) $
```

Parsely parses standard arithmetic such as subtraction and powers while
reading each annotated symbol's exact Atom from metadata, so typography
never distorts the algebra. When constructing expressions programmatically,
`add`, `mul`, `neg`, `sub`, `div`, and `pow` accept Atom bytes, annotated
content, numbers, slots, and representation dictionaries interchangeably.

== Vector labels and algebraic arguments

Passing raw Typst math such as `$arrow(x + y)$` to a vector treats it as
one opaque display label, whereas wrapping it in `math($x + y$)` builds an
algebraic sum—over which a `linear: true` vector distributes
automatically.

```worked
#let V = mink(4)
#let mu = slot(V, 1)
#let p = vector("p", namespace: "route", linear: true)

#let routed = p($arrow(x + y)$, mu)
#let algebraic = p(math($x + y$), mu)

#table(
  columns: (auto, 1fr),
  inset: 5pt,
  [one display-defined label], [$ #to-typst(routed) $],
  [an algebraic Symbolica sum], [$ #to-typst(algebraic) $],
)
```

Display labels preserve structured mathematical notation—such as single
subscripts or superscripts, accents, fractions, arrows, and operator
applications—inside a single opaque symbol whose algebraic identity
survives symbolic transformations losslessly. Combined sub- and
superscripts on a single base and font-styling wrappers such as `bold`,
`bb`, or `cal` are not preserved distinctly in the label tree; use
`notation` rules instead.

== Scalar products and Spenso chains

Passing a representation in place of an explicit slot builds a compact
rank-one tensor (displaying a hollow square when an axis remains
unresolved) that fits directly into `dot` for scalar products or into the
endpoints of an open `chain`, where contracted arguments carry filled port
markers in their index columns; `cyclic` and `trace` close the same gamma
factors into a trace.

```worked
#let M = mink(4)
#let B = bis(4)
#let (mu, nu) = (slot(M, 1), slot(M, 2))
#let (p, q, u, v) = ("p", "q", "u", "v").map(vector)

#let scalar = dot(p(1, M), q(2, M))
#let open = chain(
  u(1, B), v(2, B),
  gamma(mu), gamma(p(1, M)), gamma(nu),
)
#let closed = trace(
  B,
  cyclic(gamma(mu), gamma(p(1, M)), gamma(nu)),
)

$ #to-typst(scalar) $
$ #to-typst(open) $
$ #to-typst(closed) $
```

`chain` preserves non-commutative factor order, rendering compact rank-one
endpoints such as `u(1, B)` and `v(2, B)` as a bra and ket (whereas
explicit slots appear as matrix indices on the chain). For closed loops,
`cyclic` groups factors up to cyclic permutation and `trace` names the
representation being traced; see the
#link(repository + "/blob/main/tydenso/typst/examples/spenso-notation.typ")[standalone
notation example] for the underlying Spenso Atom structure.

#callout[Gamma matrix argument order.][
  `gamma(mu)` automatically inserts Spenso's `in` and `out` placeholders.
  With explicit slots, `#gamma(a, b, mu)` expects the two bispinor indices
  followed by the Lorentz index; raw `math($gamma(...)$)` preserves
  whatever order you write without inferring a tensor signature.
]

== Index identity

Strings and math labels define distinct kinds of indices even when they
spell the same word: `"mu"` names a Symbolica identifier (rendered as
upright identifier text `mu`), whereas `$mu$` creates an opaque index
whose notation is the Greek glyph $mu$. Because the two are unrelated
symbols, they never contract with one another—use integer slots to draw
names from the representation's palette.

```worked
#let B = bis(4)
#let q = vector("q")
#let identifier = slot(B, "mu")
#let math-index = slot(B, $std.sym.mu$)

#table(
  columns: (auto, 1fr),
  [semantic identifier `"mu"`], [$ #to-typst(q(identifier)) $],
  [Typst notation `$std.sym.mu$`], [$ #to-typst(q(math-index)) $],
)
```

#callout[Local bindings in math.][
  Typst resolves `$mu$` in the surrounding scope, so after
  `#let mu = slot(V, 1)` the identifier `mu` refers to that slot. Write
  `$std.sym.mu$` to obtain the bare Greek glyph regardless of local
  bindings.
]

= Tensor transformations

`contract` sums repeated metric and bispinor indices, while
`simplify-algebra` combines those contractions with Clifford, color, and
Levi-Civita identities. Additional index utilities wrap dummy or free
indices explicitly for canonicalization.

== Metric chains

`contract` collapses an entire chain of metrics in one step, summing over
every repeated index ($nu$ and $rho$ below) and leaving free indices ($mu$)
intact.

```worked
#let V = mink(4)
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let rho = slot(V, 3)
#let p = vector("p")

#let metrics = mul(
  metric(V, mu, nu),
  metric(V, nu, rho),
  p(rho),
)
#let reduced = contract(metrics)

$
  #to-typst(metrics)
  quad arrow.r.long quad
  #to-typst(reduced)
$
```

Call `list-dangling` to inspect the remaining free indices as an array of
Atoms that you can format with `to-typst`, `to-string`, or `inspect`.

== Dirac traces and open chains

`simplify-algebra` applies Clifford algebra rules to both closed traces
and open spinor lines, evaluating traces in full while preserving the free
bispinor endpoints of open chains.

```worked
#let M = mink(4)
#let B = bis(4)
#let (mu, nu, rho, sigma) = range(1, 5).map(n => slot(M, n))

#let closed = trace(
  B,
  cyclic(gamma(mu), gamma(nu), gamma(rho), gamma(sigma)),
)
#let open = chain(
  slot(B, 1),
  slot(B, 2),
  gamma(mu), gamma(nu), gamma(mu),
)

$ #to-typst(closed) = #to-typst(simplify-algebra(closed)) $
$ #to-typst(open) = #to-typst(simplify-algebra(open)) $
```

Here the coefficient $-2$ comes from $gamma^mu gamma^nu gamma_mu = (2 - D)
gamma^nu$ evaluated at $D = 4$. Because the Lorentz space `mink(d)` is
independent of the four-dimensional bispinor trace `bis(4)`, passing a
symbolic dimension yields exact $D$-dimensional expressions such as
$op("Tr")(gamma^mu gamma_mu) = 4D$.

```worked
#let B = bis(4)
#let compare(d) = {
  let M = mink(d)
  let g = gamma(slot(M, 1))
  let h = gamma(slot(M, 2))
  let loop = trace(B, cyclic(g, g))
  let line = chain(slot(B, 1), slot(B, 2), g, h, g)
  (loop, line).map(simplify-algebra)
}
<<<// Renders the mink("D") row below.
<<<#compare("D").map(to-typst).join($, quad$)
>>>#comparison((
>>>  "Space", $op("Tr")(std.sym.gamma^mu std.sym.gamma_mu)$,
>>>  $[std.sym.gamma^mu std.sym.gamma^nu std.sym.gamma_mu]_(a b)$,
>>>),
>>>  ..(4, "D").map(d => (raw("mink(" + repr(d) + ")"), ..compare(d).map(to-typst))),
>>>)
```

#block(sticky: true)[
== Color reduction

`simplify-algebra` also reduces $op("SU")(N)$ color algebra automatically,
recognizing generators `t(a, i, j)` (adjoint, fundamental, dual
fundamental) and structure constants `f(a, b, c)` (three adjoint slots) by
function name.
]

```worked
#let A = coad(sub(pow("N", 2), 1))
#let F = cof("N")
#let (a, b, c, d) = range(1, 5).map(n => slot(A, n))
#let upper(n) = slot(F, n)
#let lower(n) = slot(F, n, dual: true)
#let t = function("t")
#let f = function("f")

#let line = mul(t(a, upper(1), lower(2)), t(a, upper(2), lower(3)))
#let loop = mul(t(a, upper(1), lower(2)), t(b, upper(2), lower(1)))
#let gluon = mul(f(a, c, d), f(b, c, d))

#let reduce(e, explicit) = to-typst(simplify-algebra(
  e, color-substitute-cof-dimension-invariants: explicit,
))
<<<// Renders the "Open line" / "In terms of N" cell below.
<<<#reduce(line, true)
>>>#comparison(("Color structure", "Before", "Invariants", [In terms of $N$]),
>>>  ..(("Open line", line), ("Closed line", loop), ("Structure constants", gluon))
>>>    .map(((label, e)) => (label, to-typst(e), reduce(e, false), $ #reduce(e, true) $)),
>>>)
```

By default, results are expressed in terms of the symbolic group
invariants $C_F$, $T_R$, and $C_A$; enabling
`color-substitute-cof-dimension-invariants: true` rewrites them in terms
of $N$ (with $T_R = 1 slash 2$). Note that $C_A = N$ is substituted only
when the adjoint dimension is expressed in terms of $N$ (as
`coad(sub(pow("N", 2), 1))` above); an independent symbol such as
`coad("Nadj")` keeps $C_A$ symbolic.

== Combined Dirac and color reduction

Expressions mixing Lorentz, bispinor, and color indices reduce in a single
`simplify-algebra` call, and individual algebras can be toggled on or off
for step-by-step derivations—as on the two-vertex quark loop below.

```worked
#let M = mink(4)
#let (F, A) = (cof("N"), coad("Nadj"))
#let (p, t) = (vector("p"), function("t"))
#let vertex(n) = (gamma(slot(M, n)), t(slot(A, n), "in", "out"))
#let ((g, T), (h, S)) = (vertex(1), vertex(2))

#let loop = mul(
  trace(bis(4), cyclic(g, gamma(p(1, M)), h, gamma(p(2, M)))),
  trace(F, cyclic(T, S)),
)
#let reduce(..options) = to-typst(simplify-algebra(
  loop, contract: "dots", ..options,
))
<<<// Renders the "Both" row below.
<<<#reduce()
>>>#comparison(("Identities", "Result"),
>>>  ("Input", to-typst(loop)),
>>>  (raw("color: false"), reduce(color: false)),
>>>  (raw("gamma: false"), reduce(gamma: false)),
>>>  ("Both", reduce()),
>>>)
```

The `contract` option controls what contractions run beyond those required
by the identities themselves: `"fully"` (the default) performs every
compatible contraction, `"dots"` additionally formats $p_1 dot p_2$ as a
scalar product, `"minimal"` preserves factored sums, and `"selected"`
restricts contractions to the representations listed in `representations`.

== Levi-Civita tensors

Tracing $gamma_5$ with four gamma matrices produces a Levi-Civita tensor,
and enabling `epsilon: true` contracts products of Levi-Civita tensors
according to your chosen `epsilon-convention`.

```worked
#let M = mink(4)
#let eps(..n) = function("epsilon")(..n.pos().map(n => slot(M, n)))
#let matrices = range(1, 5).map(n => gamma(slot(M, n)))
#let loop = trace(bis(4), cyclic(gamma5(), ..matrices))
#let product = mul(eps(1, 2, 3, 4), eps(1, 2, 3, 5))

#let style = notation(heads: ("spenso::epsilon": $epsilon$))
#let draw = to-typst.with(notation: style)
#let reduce(e, convention) = draw(simplify-algebra(
  e, epsilon: true, epsilon-convention: convention,
))
<<<// Renders the "imaginary-minus" trace cell below.
<<<#reduce(loop, "imaginary-minus")
>>>#comparison(([`epsilon-convention`], draw(loop), draw(product)),
>>>  ..("imaginary-minus", "real-plus").map(name =>
>>>    (raw(repr(name)), reduce(loop, name), reduce(product, name))
>>>  ),
>>>)
```

Under the default `"imaginary-minus"` convention, $epsilon^(0 1 2 3) = -i$
for signature $(+, -, -, -)$; switching to `"real-plus"` sets
$epsilon^(0 1 2 3) = 1$ and flips the sign of contracted Minkowski pairs,
while leaving Euclidean and color Levi-Civita tensors unchanged.

== The matrix $gamma_5$ in $D$ dimensions

In the default four-dimensional scheme, $gamma_5$ anticommutes only with
$gamma^0$ and strictly four-dimensional gamma matrices. For dimensional
regularization, `gamma-scheme` selects how $gamma_5$ behaves in $D$
dimensions: in particular, the `"bmhv"` scheme of Breitenlohner, Maison,
’t Hooft, and Veltman splits `mink("D")` into a four-dimensional slice
(anticommuting with $gamma_5$) and a hatted slice of dimension
$hat(D) = D - 4$ (commuting with $gamma_5$).

```worked
#let hat = mink(function("slice")("D", 4, "Dh"))
#let (g, h) = (gamma(slot(hat, 1)), gamma(slot(hat, 2)))
#let word = trace(bis(4), cyclic(gamma5(), g, gamma5(), h))

#let bmhv = (
  gamma-scheme: "bmhv", bmhv-dimension: "D", bmhv-hat-dimension: "Dh",
)
#let reduce(..options) = to-typst(simplify-algebra(word, ..options))
<<<// Renders the "bmhv" row below.
<<<#reduce(..bmhv)
>>>#comparison((raw("gamma-scheme"), to-typst(word)),
>>>  (raw("\"four-dimensional\""), reduce()),
>>>  (raw("\"anticommuting-gamma5-pairs\""),
>>>    reduce(gamma-scheme: "anticommuting-gamma5-pairs")),
>>>  (raw("\"bmhv\""), reduce(..bmhv)),
>>>)
```

Because both indices lie in the hatted slice, the default scheme leaves
the trace unevaluated, while naive anticommutation and BMHV produce
opposite signs. When external momenta live strictly in four dimensions,
pass their vector functions in `bmhv-four-dimensional` so Tydenso drops
their hatted components before reducing.

== Indexed contractions and scalar products

`to-dots` turns compact metric products into scalar products (call
`contract` first when starting from explicit repeated indices), while
`undo-dots` expands each scalar product back into a contraction with a
fresh dummy index without expanding the rest of the numerator.

```worked
#let M = mink(4)
#let mu = slot(M, 1)
#let p = vector("p")
#let q = vector("q")

#let indexed = mul(p(mu), q(mu))
#let compact = to-dots(contract(indexed))
#let opened = undo-dots(compact)

$ #to-typst(indexed)
  quad arrow.r.long quad #to-typst(compact)
  quad arrow.r.long quad #to-typst(opened) $

// Contracting the opened form recovers the same scalar product.
#assert.eq(inspect(to-dots(contract(opened))), inspect(compact))
```

Inside a full reduction, `simplify-algebra(..., contract: "dots")` runs
both steps automatically; even when `undo-dots` picks a fresh dummy index,
re-contracting recovers the same scalar product.

== Choosing a transformation

#block(breakable: false, table(
  columns: (1.1fr, 2.2fr),
  inset: 6pt,
  stroke: 0.4pt + rgb("#d7cfda"),
  table.header([*Family*], [*Purpose*]),
  [`contract`],
  [Metric, Minkowski, and bispinor structure.],
  [`simplify-algebra`],
  [Dirac, color, and Levi-Civita identities with their contractions.],
  [`dirac-adjoint`],
  [Conjugation of Dirac chains.],
  [`cook-function`, `cook-indices`, `wrap-dummies`, `wrap-indices`],
  [Canonical index organization and explicit wrappers.],
  [`to-dots`, `undo-dots`],
  [Scalar products from compact metrics, and back to indexed contractions.],
))

All mathematical conventions and supported identities track
#link(idenso-guide)[Idenso's API].

= Display and inspection

== Choosing a notation

Every Atom can be formatted in two independent ways: `to-typst` produces
typeset math governed by a `notation(...)` dictionary, while
`to-string` produces compact Spenso text for logs and debugging (configured
through `print-settings`).

```worked
#let V = mink(4)
#let p = vector("p")
#let expression = p(1, 2, slot(V, 1))

#let detailed = notation(
  with-dim: true, symbol-scripts: false, commas: true,
)

Rendered: $ #to-typst(expression, notation: detailed) $

Compact Spenso form:
#raw(to-string(expression), block: true)
```

Setting `symbol-scripts: false` moves ordinary non-index arguments into
parentheses, `commas: true` separates adjacent numbers, and
`with-dim: true` annotates each index with its space and dimension.
Upper and lower indices align automatically in columns: `bis` defaults to
the lower row and all other built-in spaces default to the upper row, with
duality switching rows on dualizable spaces and preserving them on
self-dual ones.

#block(sticky: true)[
When a tensor mixes explicit slots with compact vector arguments or
concrete components (`cind(0, 1)`), `tensor-layout` and `component-style`
control how they appear without altering the underlying argument order in
the Atom. The default `"ports"` layout places the contracted vector as an
external bra or ket with a filled marker in its column (and a hollow square
for an unresolved axis), `"schoonschip"` drops the vector directly into its
script column, and `"call"` groups upper entries before lower entries.
]

```worked
#let L = lor(4)
#let p = vector("p", namespace: "notation_layout")
#let A = tensor("A", namespace: "notation_layout")
#let expression = A(
  slot(L, 1),
  p(1, L),
  slot(L, 2),
  slot(L, 3, dual: true),
)

#let cind = function("cind")
#let component = A(symbol("x"), 7, cind(0, 1))
#let draw(e, layout, style) = to-typst(e, notation: notation(
  tensor-layout: layout, component-style: style,
))
<<<// Renders the "ports" / "Vector and slots" cell below.
<<<#draw(expression, "ports", "superscript")
>>>#comparison(("Layout", "Vector and slots", "Superscript", "Array"),
>>>  ..("ports", "schoonschip", "call").map(name => (
>>>    raw(name), draw(expression, name, "superscript"),
>>>    draw(component, name, "superscript"), draw(component, name, "array"),
>>>  )),
>>>)
```

#callout[Empty upper row.][
  In `"call"` mode a semicolon separates upper and lower rows, so a tensor
  with only lower entries renders as $A(; rho)$. Commas are on by default
  in this layout; pass `commas: false` to omit them.
]

Chain delimiters are controlled by `parens`, while `index-gap` and
`factor-gap` fine-tune spacing between index columns and chain factors.

== Custom notation for symbols and calls

To match a paper's house style without touching the algebra, `notation`
accepts custom rules keyed by fully qualified names: `heads` replaces
individual symbol names and `calls` supplies a callback for an entire
function call.

```worked
#let x = symbol("x", namespace: "notation_example")
#let f = function("f", namespace: "notation_example")
#let expression = f(add(x, 1))

#let display = notation(
  heads: ("notation_example::x": $xi$),
  calls: (
    "notation_example::f": ctx => {
      let (argument,) = ctx.visual-arguments
      $cal(F)[#argument]$
    },
  ),
)

#let styled = to-typst(expression, notation: display)
<<<#styled
>>>#change(to-typst(expression), styled)
```

Inside a `calls` renderer, `ctx.visual-arguments` already reflects any
nested notation rules (and structured argument nodes are also available).
Tydenso re-attaches the exact Atom to the custom output, so interpolating
it back into `math` never loses algebraic identity.

For broader rules, `tags` targets families sharing a namespaced tag such
as `"model::kinematic"` and `classes` targets Symbolica attributes such as
`"antisymmetric"`. More specific rules always win—an explicit `calls`
entry overrides a shared `tags` rule, and custom rules override attached
labels and defaults—while argument substitutions such as `x -> xi`
propagate into every renderer.

```worked
#let field = (namespace: "model", tags: ("model::field",))
#let x = symbol("x", namespace: "model")
#let f = function("f", ..field)
#let h = function("h", ..field)
#let F = tensor("F", antisymmetric: true)
#let style = notation(
  heads: ("model::x": $xi$),
  calls: ("model::f": ctx => $cal(F)[#ctx.visual-arguments.first()]$),
  tags: ("model::field": ctx => $bold(W)(#ctx.visual-arguments.first())$),
  classes: ("antisymmetric": ctx => text(blue, (ctx.default)())),
)
<<<// Renders the "Call" row below.
<<<#to-typst(f(x), notation: style)
>>>#comparison(("Rule", "Original", "Custom notation"),
>>>  ..(("Head", x), ("Call", f(x)), ("Tag", h(x)),
>>>    ("Class", F(slot(euc(3), 1), slot(euc(3), 2)))).map(((label, e)) =>
>>>    (label, to-typst(e), to-typst(e, notation: style))
>>>  ),
>>>)
```

== Atom inspection with CBOR

When you need to branch on algebraic structure in Typst—for example,
checking whether a tensor is symmetric or counting its arguments—`inspect`
decodes either annotated math or raw Atom bytes into a tree of Typst
dictionaries.

```worked
#let V = euc(3)
#let A = tensor("A", symmetric: true)
#let expression = A(slot(V, 1), slot(V, 2))
#let tree = inspect(expression)

#table(
  columns: (auto, 1fr),
  inset: 5pt,
  [node kind], [#tree.kind],
  [function], [#tree.short-name],
  [arguments], [#tree.arguments.len()],
  [symmetric], [#tree.symmetric],
)
```

Every decoded node carries a `kind`, and function nodes additionally
expose their full and short names, argument array, and symmetry flags.

#callout[Exact Atom data.][
  Use the decoded CBOR tree for layout, diagnostics, and package APIs, but
  always keep the original Atom bytes for algebra and exchange—the tree
  omits internal Symbolica state and exact coefficient details needed for
  lossless reconstruction.
]

#block(sticky: true)[
= Symbolica interoperability

Whenever Tydenso and the Symbolica Typst package target the same Symbolica
release, they exchange Atom bytes directly with zero translation. Below,
a factored expression carrying a custom index palette passes to Symbolica
for expansion and returns to Tydenso for typesetting as $a p^mu + b p^mu$.
]

#let symbolica-example = ```typst
#import "@preview/tydenso:{version}" as tensors
// Built locally against Symbolica 3.1 to match this Tydenso release:
#import "@local/symbolica:0.2.0" as algebra

#let V = tensors.representation(
  "M",
  4,
  namespace: "model",
  self-dual: true,
  indices: ($std.sym.mu$, $std.sym.nu$),
)
#let p = tensors.vector("p")
#let (a, b) = (tensors.symbol("a"), tensors.symbol("b"))
#let expression = tensors.mul(tensors.add(a, b), p(tensors.slot(V, 1)))

#let expanded = algebra.expand(expression)
#tensors.to-typst(expanded) // a p^mu + b p^mu
```
#raw(
  symbolica-example.text.replace("{version}", package-version),
  lang: symbolica-example.lang,
  block: true,
)

The expanded terms retain the representation and its index palette across
the round trip. Symbolica matrices use a separate format that Tydenso
does not accept.

#callout[Symbolica version compatibility.][
  Atom-byte interoperability requires a `symbolica` Typst plugin built
  against the same Symbolica major/minor serialization version as Tydenso
  (Symbolica 3.1 alongside Tydenso #package-version). Stock
  `@preview/symbolica:0.1.0` and the stock `0.2.0` package bundle
  Symbolica 3.0 WASM and reject this Tydenso build with
  `unsupported Symbolica format version`.

  To run the example above locally, clone
  #link("https://github.com/symbolica-dev/symbolica-typst-plugin")[`symbolica-typst-plugin`],
  build its WASM plugin against Symbolica 3.1, and install the resulting
  package under `~/.local/share/typst/packages/local/symbolica/0.2.0`.
]

= API reference

The exported functions use the bundled plugin by default. To select a
different plugin or change the defaults, call `init`. It returns a
dictionary of functions bound to the configured engine.

The reference examples share the following definitions. The slots `i`,
`j`, and `k` belong to Euclidean space, and `a` and `b` to bispinor space.
Each reference listing ends with a representative rendering call; where a
figure shows a before/after pair or multi-row comparison, it compares
variations of that displayed call.

#reference-inputs

#let reference-groups = (
  (
    title: [Tensor construction],
    names: (
      "tensor", "vector", "symbol", "function", "representation", "mink", "euc", "lor", "bis",
      "spf", "cof", "coad", "cos", "slot", "metric", "identity-tensor",
      "flat-tensor", "dual-representation",
    ),
  ),
  (
    title: [Expression construction],
    names: ("math", "atom", "add", "mul", "neg", "sub", "div", "pow"),
  ),
  (
    title: [Spenso products and chains],
    names: ("dot", "gamma", "gamma0", "gamma5", "projp", "projm", "chain", "cyclic", "trace"),
  ),
  (
    title: [Printing and inspection],
    names: ("notation", "merge-notation", "to-typst", "print-settings", "to-string", "inspect"),
  ),
  (
    title: [Metric and index transformations],
    names: (
      "cook-function", "cook-indices", "list-dangling", "contract",
      "to-dots", "undo-dots", "wrap-dummies", "wrap-indices",
    ),
  ),
  (
    title: [Dirac and color transformations],
    names: (
      "simplify-algebra", "dirac-adjoint",
    ),
  ),
  (
    title: [Advanced configuration],
    names: ("init",),
  ),
)

#let public-names = docs.functions.filter(
  doc => doc.name.slice(0, 1) != "_",
).map(doc => doc.name)
#let grouped-names = reference-groups.map(group => group.names).flatten()
#assert.eq(
  grouped-names.sorted(),
  public-names.sorted(),
  message: "Every public API function must appear in exactly one reference group.",
)

#for group in reference-groups [
  #show v.where(amount: 4.8em): it => v(2.4em, weak: true)
  == #group.title

  #{
    let subset = docs
    subset.functions = group.names.map(name =>
      docs.functions.find(doc => doc.name == name)
    )
    subset.variables = ()
    tidy.show-module(
      subset,
      style: reference-style,
      show-module-name: false,
      show-outline: false,
      sort-functions: none,
      omit-private-definitions: true,
      first-heading-level: 2,
      break-param-descriptions: false,
    )
  }
]

= Compatibility and licensing

Tydenso #package-version requires Typst 0.15.0 or newer. Tydenso's
source is available under the
#link(repository + "/blob/main/tydenso/LICENSE")[MIT license].

#callout[Licensing of the WebAssembly bundle.][
  The bundled engine includes Spenso, Idenso, and Symbolica under their
  respective terms. Tydenso's MIT license does not relicense Symbolica.
  Review #link("https://symbolica.io/license/")[Symbolica's license]
  before redistributing or deploying the engine.
]

= Acknowledgements

#link("https://symbolica.io/")[Symbolica] provides exact symbolic algebra.
The GammaLoop contributors developed the tensor model and notation in
#link(spenso-guide)[Spenso] and the tensor identities in
#link(idenso-guide)[Idenso].

#link("https://typst.app/universe/package/tidy/")[Tidy] generates the API
reference and evaluates the worked examples.
#link("https://typst.app/universe/package/parsely/")[Parsely] parses Typst
math while preserving Atom metadata.
