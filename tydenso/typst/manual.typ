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
#let example-layout(code, preview, stacked: false) = layout(size => context {
  set text(font: body-font, size: body-size)
  set par(justify: false)
  set table(stroke: rule, inset: (x: 8pt, y: 6pt), align: horizon)
  let source = text(size: 9.6pt, code)
  let result = text(size: 11.5pt, preview)
  // Stack wide equations as well as long snippets, using the actual type sizes.
  let wide = stacked or measure(source).width > 58% * size.width - 16pt or (
    measure(result).width > 42% * size.width - 16pt
  )
  block(
    width: 100%, breakable: false, radius: 3pt, stroke: rule,
    above: 0.9em, below: 1.1em,
    grid(
      columns: if wide { (1fr,) } else { (58%, 42%) },
      inset: (x: 8pt, y: 8pt), align: (left + horizon, center + horizon),
      grid.cell(source),
      grid.cell(fill: pale-accent, align: center + horizon, result),
    ),
  )
})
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
    parameter-block(..args, default: shown)
  }
  style
}
#let worked-example(code) = tidy.show-example.show-example(
  raw(code.text, lang: "typ", block: true),
  scope: (tydenso: tydenso, comparison: comparison, change: change),
  preamble: example-preamble,
  mode: "markup",
  layout: example-layout.with(stacked: true),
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

Tydenso evaluates symbolic tensor expressions in Typst 0.15.0 or newer.
The package on Typst Universe includes the WebAssembly engine and runs
without a separate Symbolica installation.

#raw(
  "#import \"@preview/tydenso:" + package-version + "\": *",
  lang: "typ",
  block: true,
)

A _slot_ pairs an index with its representation. In four-dimensional
Minkowski space, `slot(V, 1)` and `slot(V, 2)` display as $mu$ and $nu$.
Reusing the second slot on the vector specifies a contraction over $nu$.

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

Each tensor constructor stores the exact Symbolica expression, or _Atom_,
in versioned metadata attached to the rendered math. `math` combines the
annotated factors and returns Atom bytes for `contract`. The result can
be typeset with `to-typst` or used in further calculations.

== Using a local copy

For local development, copy or symlink the repository's `tydenso/typst`
directory into Typst's local package directory. On Linux, use the
following path for this version.

#raw(
  "~/.local/share/typst/packages/local/tydenso/" + package-version,
  lang: "text",
  block: true,
)

Import the local package as #raw("@local/tydenso:" + package-version).
Within a checkout, the entry point is `tydenso/typst/lib.typ`. Keep the
compressed engine and its loader in the package directory.

== Spenso's Python API and Typst

Spenso and Tydenso use the same tensor model. The main difference in
constructing a contraction is the syntax for assigning indices.

#table(
  columns: (1fr, 1fr),
  inset: 7pt,
  stroke: 0.4pt + rgb("#d7cfda"),
  table.header([*Python*], [*Typst*]),
  [```python
V = Representation.mink(4)
mu = V("mu")
nu = V("nu")
p = TensorName("p")
expr = TensorName.g(mu, nu) * p(nu)
```],
  [```typst
#let V = mink(4)
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")
#let expr = math($#metric(V, mu, nu) #p(nu)$)
```],
)

In Python, calling a representation creates a slot. In Typst,
representations and slots are dictionaries, so the equivalent operation
is `slot(V, 1)`. The rank-one tensor name `p` is callable in both languages.

= Tensor expressions

== Choosing index names

A representation's _palette_ maps integer slots to index names.
The built-in palettes start at `1` and repeat after their last name, adding
a numeric subscript on each subsequent cycle. For example,
`slot(mink(4), 5)` displays as $lambda$ and `slot(mink(4), 9)` as $mu_1$.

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

The `mink` and `lor` representations share a palette but differ under
duality. Minkowski space uses an inline metric and is self-dual. For
`lor`, the dual has the same index names on the opposite script row.

A custom representation can specify its own palette with `indices`.
For a two-name palette, the second cycle starts at slot `3`.

```worked
#let M = representation(
  "M",
  4,
  namespace: "example",
  self-dual: true,
  indices: ($mu$, $nu$),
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

Without `indices`, a custom representation displays integer slots as
numbers. The notation option `with-dim: true` includes the representation
and its dimension on each index.

Explicit labels bypass the palette. A math label such as $rho_2$ defines
a symbolic index with that exact notation, while a string names a
Symbolica identifier.

Slot and representation dictionaries expose their fields before tensor
construction. This allows dimension and duality checks in Typst code.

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

The `index` field retains its original value, so `i.index` is `1` even
when the tensor displays $i$. Code that generates slots in a loop can
use these values independently of the notation.

`dual-representation` returns the paired representation. The constructors
`metric`, `identity-tensor`, and `flat-tensor` accept both index labels
and existing slots.

== Permutation symmetry

`tensor` registers symmetry on the Symbolica symbol, as in Spenso's
`TensorName`. For an antisymmetric tensor, exchanging two arguments
reverses the sign. The sum of the two orderings therefore vanishes
during expression construction.

```worked
#let V = euc(3)
#let mu-slot = slot(V, $mu$)
#let nu-slot = slot(V, $nu$)
#let F = tensor("F", antisymmetric: true)

#let cancellation = math($#F(mu-slot, nu-slot) + #F(nu-slot, mu-slot)$)
$ F^(mu nu) + F^(nu mu) = #to-typst(cancellation) $
```

The same exchange leaves a symmetric tensor invariant. In both cases
Symbolica applies the symmetry before combining terms.

```worked
#let V = euc(3)
#let (i, j) = (slot(V, 1), slot(V, 2))
#let S = tensor("S", symmetric: true)
#let F = tensor("F", antisymmetric: true)
#let swap(T) = (T(i, j), T(j, i))
#let sum(T) = add(..swap(T))
#let difference(T) = sub(..swap(T))
>>>#comparison(("Symmetry", "Original", "Exchanged", "Sum", "Difference"),
>>>  ..(("Symmetric", S), ("Antisymmetric", F)).map(((name, T)) => {
>>>    let (a, b) = swap(T)
>>>    (name, to-typst(a), to-typst(b), to-typst(sum(T)), to-typst(difference(T)))
>>>  }),
>>>)
```

At most one of `symmetric`, `antisymmetric`, and `cycle-symmetric` may
be set. Linearity is independent of the permutation symmetry.

== Typst math and symbolic expressions

Inside `math`, interpolate a tensor or vector call with `#F(...)` or
`#p(...)` and a scalar symbol with `#mass`. The dimension can itself be
symbolic, as in this mass-shell expression.

```worked
#let V = mink("D")
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")
#let mass = symbol("m", namespace: "model")

#let shell = math($#metric(V, mu, nu) #p(mu) #p(nu) - #mass^2$)
$ #to-typst(shell) $
```

Parsely parses arithmetic such as subtraction and exponentiation.
For annotated symbols and tensor calls, it reads the exact Atom from
metadata. The visual arrangement of indices has no effect on the algebra.

For programmatic construction, `add`, `mul`, `neg`, `sub`, `div`, and
`pow` accept Atom bytes, annotated content, numbers, slots, and
representation dictionaries.

== Vector labels and algebraic arguments

A raw math argument such as `$x + y$` denotes a single vector label.
Wrapping the same argument in `math` constructs a symbolic sum. A vector
declared with `linear: true` distributes over the sum and treats the
label as a single symbol.

```worked
#let V = mink(4)
#let p = vector("p")

#let routed = p($arrow(x + y)$, V)
#let algebraic = p(math($x + y$), V)

#table(
  columns: (auto, 1fr),
  inset: 5pt,
  [one display-defined label], [$ #to-typst(routed) $],
  [a genuine Symbolica sum], [$ #to-typst(algebraic) $],
)
```

A label may contain arithmetic, attachments, fractions, function calls,
or accents. Tydenso stores the entire label as one opaque symbol with a
portable Typst display tree. Symbolica and Rubi can preserve this
attachment without interpreting it, so Tydenso can restore the original
notation after a transformation.

== Scalar products and Spenso chains

A rank-one tensor with a representation in place of an explicit slot
can serve as an operand of `dot` or as an endpoint of an open chain.
The same ordered gamma factors can also form a closed trace.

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

`chain` preserves factor order. Compact rank-one endpoints such as
`u(1, B)` and `v(2, B)` display as a bra and ket. Explicit slots display
as indices on the chain body.

For a closed chain, `cyclic` groups factors up to cyclic permutation and
`trace` specifies the representation over which to trace. The
#link(repository + "/blob/main/tydenso/typst/examples/spenso-notation.typ")[standalone
notation example] checks the exact Spenso Atom structure of these products.

#callout[Gamma matrix argument order.][
  `gamma(mu)` inserts Spenso's `in` and `out` placeholders. With explicit
  slots, `#gamma(a, b, mu)` takes two bispinor indices followed by the
  Lorentz index. Raw `math($gamma(...)$)` preserves the written order
  without inferring a tensor signature.
]

== Index identity

A string and a math label can refer to different indices even when their
source text uses the same name.

```worked
#let B = bis(4)
#let q = vector("q")
#let identifier = slot(B, "mu")
#let notation = slot(B, $mu$)

#table(
  columns: (auto, 1fr),
  [semantic identifier `"mu"`], [$ #to-typst(q(identifier)) $],
  [Typst notation `$mu$`], [$ #to-typst(q(notation)) $],
)
```

The string `"mu"` names a Symbolica identifier and prints as quoted
Typst text. The math label `$mu$` defines an opaque index with the Greek
letter $mu$ as its notation. These two indices do not contract with
each other. Use integer slots for names from the representation's palette.

#callout[Local bindings in math.][
  Typst resolves `$mu$` in the current scope. After `#let mu = slot(V, 1)`,
  the name refers to that slot. Use `$std.sym.mu$` to specify the Greek
  letter independently of local bindings.
]

= Tensor transformations

`contract` sums repeated indices, and `simplify-algebra` combines these
contractions with the Dirac, color, and Levi-Civita identities. The index
transformations also support explicit wrappers for dummy and free indices.

== Metric chains

`contract` can reduce an entire chain of metrics in one call. In the
product below, $nu$ and $rho$ are contracted and $mu$ remains free.

```worked
#let V = mink(4)
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let rho = slot(V, 3)
#let p = vector("p")

#let chain = mul(
  metric(V, mu, nu),
  metric(V, nu, rho),
  p(rho),
)
#let reduced = contract(chain)

$
  #to-typst(chain)
  quad arrow.r.long quad
  #to-typst(reduced)
$
```

`list-dangling` returns the free indices as an array of Atoms. Each entry
can be passed to `to-typst`, `to-string`, or `inspect`.

== Dirac traces and open chains

`simplify-algebra` applies the Clifford algebra to both closed and open
chains. It evaluates traces and preserves the free bispinor endpoints
of open chains.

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

The coefficient $-2$ in the open chain follows from
$gamma^mu gamma^nu gamma_mu = (2 - D) gamma^nu$ at $D = 4$.
The Lorentz dimension comes from `mink(d)` and can remain symbolic
while the bispinor representation stays fixed at `bis(4)`.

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
>>>#comparison((
>>>  "Space", $op("Tr")(std.sym.gamma^mu std.sym.gamma_mu)$,
>>>  $[std.sym.gamma^mu std.sym.gamma^nu std.sym.gamma_mu]_(a b)$,
>>>),
>>>  ..(4, "D").map(d => (raw("mink(" + repr(d) + ")"), ..compare(d).map(to-typst))),
>>>)
```

In $op("Tr")(gamma^mu gamma_mu)$, the trace of the bispinor identity contributes
a factor of four. The Lorentz contraction contributes a factor of $D$,
giving $4D$ in symbolic dimension.

== Color reduction

`simplify-algebra` recognizes the $op("SU")(N)$ generators `t` and structure
constants `f` by their function names. A generator takes an adjoint
slot, a fundamental slot, and a dual fundamental slot in that order.
The structure constants have three adjoint slots.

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
>>>#comparison(("Color structure", "Before", "Invariants", [In terms of $N$]),
>>>  ..(("Open line", line), ("Closed line", loop), ("Structure constants", gluon))
>>>    .map(((label, e)) => (label, to-typst(e), reduce(e, false), $ #reduce(e, true) $)),
>>>)
```

On the open line, the quadratic Casimir $C_F$ multiplies the fundamental
identity. The other two contractions leave an adjoint metric with
coefficient $T_R$ or $C_A$. By default, these invariants remain symbolic.
The option `color-substitute-cof-dimension-invariants: true` writes them in
terms of $N$, with $T_R = 1 slash 2$.

The substitution $C_A = N$ applies only if the adjoint dimension is written
in terms of $N$, here as `coad(sub(pow("N", 2), 1))`. With an independent
symbol, as in `coad("Nadj")`, $C_A$ remains symbolic.

== Combined Dirac and color reduction

One call reduces an expression that contains both algebras. The following
quark loop has two gluon vertices and two propagator numerators.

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
>>>#comparison(("Identities", "Result"),
>>>  ("Input", to-typst(loop)),
>>>  (raw("color: false"), reduce(color: false)),
>>>  (raw("gamma: false"), reduce(gamma: false)),
>>>  ("Both", reduce()),
>>>)
```

The option `contract` determines the contractions performed in addition to
those that the identities require. Its default, `"fully"`, completes all
compatible contractions, and `"dots"` also writes $p_1 dot p_2$ as a scalar
product. To retain a factored product of sums, use `"minimal"`. The value
`"selected"` restricts the contractions to the spaces in `representations`.

== Levi-Civita tensors

The trace of $gamma_5$ with four gamma matrices produces a Levi-Civita
tensor. Set `epsilon: true` to contract pairs of these tensors.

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
>>>#comparison(([`epsilon-convention`], draw(loop), draw(product)),
>>>  ..("imaginary-minus", "real-plus").map(name =>
>>>    (raw(repr(name)), reduce(loop, name), reduce(product, name))
>>>  ),
>>>)
```

The default convention sets $epsilon^(0 1 2 3) = -i$ for the metric
signature $(+, -, -, -)$. With `"real-plus"` the component is $1$, and a
product of two Minkowski tensors changes sign. The conventions leave
Euclidean and color Levi-Civita tensors unchanged.

== The matrix $gamma_5$ in $D$ dimensions

In the default scheme, $gamma_5$ anticommutes only with $gamma^0$ and
four-dimensional gamma matrices. The option `gamma-scheme` selects a
prescription for other dimensions. The `"bmhv"` scheme of Breitenlohner,
Maison, ’t Hooft, and Veltman splits `mink("D")` into a four-dimensional
slice and a hatted slice of dimension $hat(D) = D - 4$. The matrix $gamma_5$
anticommutes with the gamma matrices of the first slice and commutes with
those of the second.

```worked
#let hat = mink(function("slice")("D", 4, "Dh"))
#let (g, h) = (gamma(slot(hat, 1)), gamma(slot(hat, 2)))
#let word = trace(bis(4), cyclic(gamma5(), g, gamma5(), h))

#let bmhv = (
  gamma-scheme: "bmhv", bmhv-dimension: "D", bmhv-hat-dimension: "Dh",
)
#let reduce(..options) = to-typst(simplify-algebra(word, ..options))
>>>#comparison((raw("gamma-scheme"), to-typst(word)),
>>>  (raw("\"four-dimensional\""), reduce()),
>>>  (raw("\"anticommuting-gamma5-pairs\""),
>>>    reduce(gamma-scheme: "anticommuting-gamma5-pairs")),
>>>  (raw("\"bmhv\""), reduce(..bmhv)),
>>>)
```

Both indices in this trace belong to the hatted slice. Without a rule for
moving $gamma_5$ through these matrices, the default scheme leaves the
trace unevaluated. The other two schemes give opposite signs.

External momenta often have only four-dimensional components. Pass their
vector functions as `bmhv-four-dimensional` to remove the hatted
components before the reduction.

== Indexed contractions and scalar products

`to-dots` converts compact metric products to scalar products. For
vectors with explicit indices, apply `contract` first to form the
compact metric.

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

Within a reduction, `simplify-algebra(..., contract: "dots")` performs both
steps. `undo-dots` introduces a fresh dummy index for each scalar product
without expanding the rest of the numerator. The round trip preserves
the scalar product even when the dummy index changes.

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

The mathematical conventions and supported identities track
#link(idenso-guide)[Idenso's API].

= Display and inspection

== Choosing a notation

`to-typst` renders an Atom as mathematical content. `to-string` produces
a compact Spenso string for logs and diagnostics. The two formats have
independent settings.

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

With `symbol-scripts: false`, ordinary arguments appear in parentheses.
Set `commas: true` to separate adjacent numbers and `with-dim: true` to
identify the space and dimension of each index. For the string form,
pass a `print-settings` dictionary to `to-string`.

Tydenso aligns upper and lower indices in columns. The default row is
lower for `bis` and upper for the other built-in representations. Taking
the dual switches rows for dualizable representations and preserves the
row for self-dual ones.

`tensor-layout` determines how a tensor displays a vector argument.
The default `"ports"` layout places the bra or ket outside the tensor
and marks the contracted column with a filled symbol. A hollow square
denotes an unresolved axis.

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
>>>#comparison(("Layout", "Vector and slots", "Superscript", "Array"),
>>>  ..("ports", "schoonschip", "call").map(name => (
>>>    raw(name), draw(expression, name, "superscript"),
>>>    draw(component, name, "superscript"), draw(component, name, "array"),
>>>  )),
>>>)
```

The `"schoonschip"` layout places the vector in its original script
column. The `"call"` layout groups upper entries before lower entries,
preserving order within each row. All three layouts retain the original
argument order in the Atom.

`component-style` independently controls the display of concrete
coordinates such as `cind(0, 1)`. The coordinates can appear as a
superscript or in square brackets.

#callout[Empty upper row.][
  In `"call"` mode a semicolon separates the upper and lower rows.
  A tensor with only lower entries therefore prints as $A(; rho)$.
  Commas are enabled by default in this layout. Set `commas: false`
  to omit them.
]

The `parens` option controls chain delimiters. Use `index-gap` for the
spacing between index columns and `factor-gap` for the spacing between
factors in a chain or trace.

== Custom notation for symbols and calls

The `heads` dictionary replaces individual symbol names. The `calls`
dictionary assigns a renderer to a complete function call. Both use
fully qualified names, so a rule can be restricted to one namespace.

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
>>>#change(to-typst(expression), styled)
```

`ctx.visual-arguments` contains the arguments with their own notation
rules already applied. The renderer can also inspect the structured
argument nodes. Tydenso attaches the exact Atom to the rendered call,
so interpolating it into `math` preserves the original expression.

Use `tags` for families identified by namespaced tags such as
`"model::kinematic"`, and `classes` for Symbolica attributes such as
`"antisymmetric"`. Explicit overrides take precedence over attached labels
and Tydenso's defaults. A renderer for a specific call takes precedence
over a shared tag rule.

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
>>>#comparison(("Rule", "Original", "Custom notation"),
>>>  ..(("Head", x), ("Call", f(x)), ("Tag", h(x)),
>>>    ("Class", F(slot(euc(3), 1), slot(euc(3), 2)))).map(((label, e)) =>
>>>    (label, to-typst(e), to-typst(e, notation: style))
>>>  ),
>>>)
```

Although `f` and `h` share the `"model::field"` tag, the explicit rule
for `model::f` limits the tag renderer to `h` in this example. Both
renderers inherit the substitution of $xi$ for `x` in their arguments.

== Atom inspection with CBOR

`inspect` decodes a constructor's annotated math or the Atom bytes from
a transformation into a tree of Typst dictionaries. The tree exposes
properties such as permutation symmetry that may be absent from the
rendered expression.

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

Each node has a `kind`. Function nodes also expose the full and short
names, argument list, and symmetry flags.

#callout[Exact Atom data.][
  Use the decoded CBOR tree for layout, diagnostics, and package APIs.
  Retain the original Atom bytes for algebra and exchange. The tree
  omits Symbolica state and details of exact coefficients needed to
  reconstruct the expression losslessly.
]

= Symbolica interoperability

Tydenso and the Symbolica Typst package can exchange Atom bytes directly
when their engines use the same Symbolica release. The following example
passes a vector with a custom index palette to Symbolica for expansion
and renders the result in Tydenso.

#let symbolica-example = ```typst
#import "@preview/tydenso:{version}" as tensors
#import "@local/symbolica:0.2.0" as algebra

#let V = tensors.representation(
  "M",
  4,
  namespace: "model",
  self-dual: true,
  indices: ($mu$, $nu$),
)
#let p = tensors.vector("p")
#let expression = p(tensors.slot(V, 1))

#let expanded = algebra.expand(expression)
#tensors.to-typst(expanded)
```
#raw(
  symbolica-example.text.replace("{version}", package-version),
  lang: symbolica-example.lang,
  block: true,
)

The expression retains the representation and its index palette across
the round trip. Symbolica matrices use a separate format that Tydenso
does not accept.

#callout[Symbolica version compatibility.][
  Tydenso #package-version and the locally imported
  #link("https://github.com/symbolica-dev/symbolica-typst-plugin")[Symbolica package]
  version 0.2.0 both use Symbolica 3.1.

  `@preview/symbolica:0.1.0` uses Symbolica 3.0. Pairing it with this
  Tydenso release produces `unsupported Symbolica format version` in
  either direction.
]

#pagebreak(weak: true)
= API reference

The exported functions use the bundled plugin by default. To select a
different plugin or change the defaults, call `init`. It returns a
dictionary of functions bound to the configured engine.

The reference examples share the following definitions. The slots `i`,
`j`, and `k` belong to Euclidean space, and `a` and `b` to bispinor space.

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
