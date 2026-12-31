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
#let body-size = 10.5pt
#set text(font: body-font, size: body-size)
#set par(justify: true, leading: 0.65em)
#set heading(numbering: "1.1.1")
#show heading: set text(font: body-font, fill: accent)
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
#let pair(label, one, other, two) = grid(
  columns: 2, align: (left + horizon, center + horizon),
  column-gutter: 1em, row-gutter: 0.7em,
  text(size: 8.5pt, fill: muted, label), one,
  text(size: 8.5pt, fill: muted, other), text(fill: result-ink, two),
)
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
  columns: 2, gutter: 7pt, align: (right + horizon, center + horizon),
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
  scope: (tydenso: tydenso, change: change, pair: pair, variants: variants),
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

#align(center)[
  #v(25mm)
  #text(size: 35pt, weight: "bold", fill: accent)[Tydenso]
  #v(5mm)
  #text(size: 16pt, fill: muted)[Symbolic tensor algebra inside Typst]
  #v(13mm)
  #text(size: 11pt)[User manual · version #package-version]
  #v(23mm)
  #block(width: 76%, inset: 14pt, radius: 5pt, fill: pale-accent)[
    Write a tensor equation in Typst and let Idenso simplify it as you
    compile. We'll use Spenso's notation to show each step.
  ]
  #v(15mm)
  #{
    import tydenso: *
    let M = mink("D")
    let B = bis(4)
    let g = gamma(slot(M, 1))
    let h = gamma(slot(M, 2))
    let e = chain(slot(B, 1), slot(B, 2), g, h, g)
    set text(size: 19pt)
    change(to-typst(e), to-typst(simplify-gamma(e)))
  }
  #v(17mm)
  #link(repository)[Repository] ·
  #link(repository + "/blob/main/tydenso/LICENSE")[MIT license] ·
  #link(spenso-guide)[Spenso Python API] ·
  #link(idenso-guide)[Idenso Python API]
]

#pagebreak()
#text(size: 22pt, weight: "bold", fill: accent)[Contents]
#v(5mm)
#outline(title: none, depth: 2, indent: auto)
#pagebreak()

= Start with a contraction

Let's contract a Minkowski metric with a vector and put the result right
next to the original expression. To follow along, import Tydenso from
Typst Universe. Typst 0.15.0 or newer downloads the package and its
WebAssembly engine on first use.

#raw(
  "#import \"@preview/tydenso:" + package-version + "\": *",
  lang: "typ",
  block: true,
)

Tydenso is a companion to Symbolica with its own notation and engine.
You can build, simplify, inspect, and typeset tensors without installing a
separate Symbolica package.

We'll use `mink(4)` for four-dimensional Minkowski space. Let's give the
metric two indices and use the second one again on the vector.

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

Notice how `1` and `2` appear as $mu$ and $nu$. The index $nu$ occurs
twice on the left. After `contract` we're left with just $p^mu$.

How does Tydenso know which indices to contract? Each constructor gives you
readable math with the exact Symbolica expression, or _Atom_, tucked away
in versioned metadata. `math` reads that information and returns Atom bytes
for the calculation. `to-typst` turns the result back into math.

== Using a local copy

If you're developing Tydenso or trying an unpublished version, copy or
symlink the repository's `tydenso/typst` directory into Typst's local package
directory. On Linux, put it here.

#raw(
  "~/.local/share/typst/packages/local/tydenso/" + package-version,
  lang: "text",
  block: true,
)

Then import #raw("@local/tydenso:" + package-version). Inside a checkout,
you can also import `tydenso/typst/lib.typ` by path. The directory includes
the compressed engine and its loader.

== Coming from Spenso's Python API

If you've used Spenso in Python, you'll recognize the steps in our first
example. Compare the two ways of giving the vector an index.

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

In Typst, `V` and its slots are dictionaries. You can inspect their fields,
but you can't call a dictionary as you can a Python object. That's why we
write `slot(V, 1)`. The rank-one tensor name `p` is a function, so `p(mu)`
works just as in Python.

= Build tensor expressions

== Choosing index names

Why did our first example give us $mu$ and $nu$? Each built-in
representation comes with a _palette_ of names for integer slots.
Here's what you get with the representations built into Spenso and Idenso.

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

Read across any row. We gave the same tensor nine integer slots,
then took the dual of the first two. Compare `mink` with `lor`.
They start with the same letters, but only the Lorentz pair moves
downstairs.

The built-in palettes start at `1`. After the last name they
start again with a subscript, so `slot(mink(4), 5)` gives you $lambda$ and
`slot(mink(4), 9)` gives you $mu_1$. For a dualizable
representation the dual keeps the same names and uses the opposite script row.

Let's give a new representation just two names. What do you expect the
third index to look like?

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

There it is, $mu_1$. Each trip through the palette adds a subscript.
`with-dim: true` shows that all four indices belong to $M_4$. Without
`indices`, a custom representation displays integer slots as numbers.

We wrote the fourth index, $rho_2$, by hand. Typst math gives it its own
symbolic identity and keeps exactly that notation. You can also use a
string to name a Symbolica identifier. Both forms bypass the palette.

You can inspect a slot before you use it in a tensor. Let's try this with
two color indices, one of them dual.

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

Notice that `i.index` is still the number `1`, even though it prints as $i$
in a tensor. Slots and representations are ordinary dictionaries. Before
building an Atom, you can check dimensions, generate a family of indices in
a loop, or add metadata of your own.

Use `dual-representation` to get the paired representation. For `metric`,
`identity-tensor`, and `flat-tensor` you can pass either index labels or
slots you've already made.

== Swapping two indices

Suppose $F$ changes sign when we exchange its indices. Let's tell `tensor`
about that symmetry and add the two orders together.

```worked
#let V = euc(3)
#let mu-slot = slot(V, $mu$)
#let nu-slot = slot(V, $nu$)
#let F = tensor("F", antisymmetric: true)

#let cancellation = math($#F(mu-slot, nu-slot) + #F(nu-slot, mu-slot)$)
$ F^(mu nu) + F^(nu mu) = #to-typst(cancellation) $
```

The terms cancel as soon as we build the sum. What if we tell Tydenso
the tensor is symmetric instead? Let's do both the sum and the difference.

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

Follow the two zeros. The symmetric terms cancel in the difference
and the antisymmetric ones cancel in the sum. Like Spenso's `TensorName`,
`tensor` registers these properties on the Symbolica symbol. Choose at most
one of `symmetric`, `antisymmetric`, and `cycle-symmetric`. You can set
`linear` independently.

== Write tensor algebra as math

Let's add a scalar mass to the calculation. Inside Typst math, call a tensor
or vector with `#F(...)` or `#p(...)` and insert a scalar directly with
`#mass`. We'll leave the dimension symbolic this time.

```worked
#let V = mink("D")
#let mu = slot(V, 1)
#let nu = slot(V, 2)
#let p = vector("p")
#let mass = symbol("m", namespace: "model")

#let shell = math($#metric(V, mu, nu) #p(mu) #p(nu) - #mass^2$)
$ #to-typst(shell) $
```

Notice the square on $m$. Parsely reads ordinary arithmetic such as the
power and the subtraction. Each annotated symbol or tensor call supplies
its exact Atom, so the parser never has to guess from a printed subscript.

When you're generating an expression in a loop, you may find `add`, `mul`,
`neg`, `sub`, `div`, and `pow` more convenient. They build the same Atom
from Atom bytes, annotated content, numbers, slots, or representation
dictionaries.

== Give vectors mathematical labels

Suppose you want to label a momentum with $x + y$. Is that a name for one
momentum, or a sum you'd like to simplify later? You can express both in
Typst. Let's put an arrow over the first label so we can tell them apart.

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

In the first row, the arrow and everything under it belong to one label.
Raw math in a tensor or vector argument can include arithmetic, attachments,
fractions, calls, accents, and other structural math. In the second row,
`math($x + y$)` gives Symbolica a sum it can inspect and transform.

Tydenso stores the first label as one opaque symbol with a portable Typst
display tree. Symbolica and Rubi can preserve the attachment without
interpreting it. Tydenso restores the notation when the expression returns.

== Build open and closed Spenso chains

Let's start with a scalar product. Then we'll put three gamma factors
between two spinors and take a trace of the same factors. Watch what
happens to the ends of the chain.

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

In the second line, `chain` keeps the factors in order between a named bra
and ket. The endpoints `u(1, B)` and `v(2, B)` are compact rank-one tensors
carrying a representation. If you give `chain` explicit slots instead, they
appear as scripts on the chain body.

In the last line, `cyclic` groups the factors and `trace` closes the cycle
in the representation `B`. These helpers build Spenso's actual Atom heads.
The #link(repository + "/blob/main/tydenso/typst/examples/spenso-notation.typ")[standalone
notation example] inspects the trees and checks their exact structure.

#callout[Which argument comes first?][
  `gamma(mu)` supplies Spenso's `in` and `out` placeholders. With explicit
  slots, write `#gamma(a, b, mu)` in the order Spenso stores them
  (bispinor, bispinor, Lorentz). Raw `math($gamma(...)$)` preserves the order
  you write and doesn't infer a tensor signature.
]

== When do two index labels match?

It's easy to read `"mu"` and `$mu$` as the same index. Let's use each one
as a bispinor index and look at the result.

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

The first row uses a Symbolica identifier. Symbolica prints the
multi-character name as quoted Typst text, `"mu"`. The second uses an
opaque index whose attached notation is the Greek $mu$. These are distinct
labels and won't contract with one another.

Use integers for the standard palette and math when you want the written
notation to define the index.

#callout[Already using the name `mu`?][
  In `$mu$`, Typst looks up the name `mu`. If you've defined it locally,
  for example with `#let mu = slot(V, 1)`, you'll get that value. Use
  `$std.sym.mu$` whenever you want the Greek letter itself.
]

= Transform tensors

Now that we can write down a tensor expression, let's do some algebra with
it. We'll use Idenso to contract indices and simplify gamma matrices and
color tensors. You can also wrap indices explicitly for lower-level work.

== Contract a metric chain

Our first contraction had one repeated index. What happens if we add a
second metric between the first one and the vector?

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

One call to `contract` removed both $nu$ and $rho$. Only $mu$ is free.
To find the free indices in your own expression, use `list-dangling`.
Each entry is an Atom you can pass to `to-typst`, `to-string`, or `inspect`.

== Evaluate Dirac traces and chains

Let's apply the Clifford algebra to a trace and an open chain. We can use
`simplify-gamma` for both.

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

$ #to-typst(closed) = #to-typst(simplify-gamma(closed)) $
$ #to-typst(open) = #to-typst(simplify-gamma(open)) $
```

The trace gives us three products of metrics. In the open chain, the two
occurrences of $mu$ contract and the bispinor endpoints stay free.

Where did the $-2$ come from? The second line uses
$gamma^mu gamma^nu gamma_mu = (2 - D) gamma^nu$ with $D = 4$. The
dimension comes from the representation. Let's change it to `"D"`
and leave the spinors in `bis(4)`. This time we'll also repeat an
index inside the trace.

```worked
#let B = bis(4)
#let compare(d) = {
  let M = mink(d)
  let g = gamma(slot(M, 1))
  let h = gamma(slot(M, 2))
  let loop = trace(B, cyclic(g, g))
  let line = chain(slot(B, 1), slot(B, 2), g, h, g)
  (loop, line).map(simplify-gamma)
}
>>>#comparison((
>>>  "Space", $tr(std.sym.gamma^mu std.sym.gamma_mu)$,
>>>  $[std.sym.gamma^mu std.sym.gamma^nu std.sym.gamma_mu]_(a b)$,
>>>),
>>>  ..(4, "D").map(d => (raw("mink(" + repr(d) + ")"), ..compare(d).map(to-typst))),
>>>)
```

Read down the middle column. The spinor trace contributes the same
factor of four in both rows. The repeated Lorentz index contributes
the dimension of the space we chose.

== Reduce color structures

Let's compare two ways to join a pair of $op("SU")(N)$ generators, then contract two
structure constants. Idenso already knows the color tensors `t` and `f`,
so we can call them with `function`. Give each generator an adjoint slot,
a fundamental slot, and a dual fundamental slot, in that order.

```worked
#let A = coad("Nadj")
#let F = cof("N")
#let (a, b, c, d) = range(1, 5).map(n => slot(A, n))
#let upper(n) = slot(F, n)
#let lower(n) = slot(F, n, dual: true)
#let t = function("t")
#let f = function("f")

#let line = mul(t(a, upper(1), lower(2)), t(a, upper(2), lower(3)))
#let loop = mul(t(a, upper(1), lower(2)), t(b, upper(2), lower(1)))
#let gluon = mul(f(a, c, d), f(b, c, d))

#let reduce(e) = to-typst(simplify-color(e))
>>>#comparison(("Color structure", "Before", "After"),
>>>  ("Open line", to-typst(line), reduce(line)),
>>>  ("Closed line", to-typst(loop), reduce(loop)),
>>>  ("Two structure constants", to-typst(gluon), reduce(gluon)),
>>>)
```

Here `"Nadj"` stands for the adjoint dimension $N^2 - 1$.
Look at the free indices on the right. The first line leaves a fundamental
pair and gives $C_F$. Closing the fundamental line leaves two adjoint
indices and gives $T_R$. Contracting the structure constants gives $C_A$.
The invariants stay symbolic, independent of any numerical choice of gauge group.

== Move between indices and dots

A scalar product is often easier to read with a dot. Let's pair the
repeated indices with `contract`, turn the compact metric into a dot with
`to-dots`, and then open it again.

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

Notice the new index in the last expression. `undo-dots` introduces a
fresh dummy for each dot and leaves the rest of the numerator unexpanded.
The assertion checks that contracting again gives us the same scalar product.

== Choosing a transformation

#block(breakable: false, table(
  columns: (1.1fr, 2.2fr),
  inset: 6pt,
  stroke: 0.4pt + rgb("#d7cfda"),
  table.header([*Family*], [*Purpose*]),
  [`contract`],
  [Metric, Minkowski, and bispinor structure.],
  [`simplify-gamma`, `dirac-adjoint`],
  [Dirac chains and conjugation.],
  [`simplify-color`],
  [Color generators and structure constants.],
  [`cook-function`, `cook-indices`, `wrap-dummies`, `wrap-indices`],
  [Canonical index organization and explicit wrappers.],
  [`to-dots`, `undo-dots`],
  [Scalar products from compact metrics, and back to indexed contractions.],
))

The mathematical conventions and supported identities track
#link(idenso-guide)[Idenso's API].

= Display and inspect

== Choosing a notation

Sometimes you want to see which space an index belongs to. Other times
you just want a short expression for a log. Let's print the same vector
both ways, using `to-typst` for math and `to-string` for compact Spenso text.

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

Notice the comma between $1$ and $2$ in the first line. We turned off
`symbol-scripts` to put those arguments in parentheses. Look up at $mu$
and you'll see its representation and dimension, too. The compact string
below uses its own defaults. To customize it, pass `print-settings` to
`to-string`.

Tydenso uses ordinary Typst functions to lay out slots, tensor arguments,
chains, dots, and traces. Upper and lower indices line up in columns.
`bis` starts on the bottom row and the other built-ins start on top.
Taking the dual switches rows for a dualizable representation and leaves
a self-dual one alone.

Where should a vector go when it's an argument of another tensor? The
default `"ports"` layout places the bra or ket outside and leaves a hollow
port in the contracted column. Let's try the other two layouts.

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

Follow the bold $p_1$ down the second column. In `"ports"` it sits outside
the tensor. With `"schoonschip"` it sits in the second script column,
preserving the position of every argument. With `"call"` the upper entries
come first, followed by a semicolon and the lower entries.
Each row keeps its order, and the Atom keeps the full original order.

Now look across the last two columns. `cind(0, 1)` picks a concrete
component. Switching to an array changes just those coordinates,
regardless of the layout for the slots.

#callout[Why does my call start with a semicolon?][
  A call like $A(; rho)$ has only lower entries. The semicolon marks the
  empty upper row. Commas are on by default in `"call"` mode. You can
  turn them off with `commas: false`.
]

Along with `tensor-layout`, `component-style`, and `with-dim`, `notation`
lets you adjust `parens`, `commas`, `symbol-scripts`, `index-gap`, and
`factor-gap`.

== Giving a function your own notation

Suppose you use $xi$ for a variable named `x` and want to write a function
`f` with a calligraphic letter and square brackets. Let's change just those
two names in the `notation_example` namespace.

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

Notice the $xi$ inside the brackets. Our renderer picked up the new
notation for `x` through `ctx.visual-arguments`. It also has access to the
structured argument nodes. After the renderer returns, Tydenso attaches
the exact call, so you can interpolate the result into `math` without
losing the original expression.

To style a family, use `tags` for namespaced tags like `"model::kinematic"`
or `classes` for Symbolica attributes such as `"antisymmetric"`. The
namespace keeps tags unambiguous across plugins. Your overrides take
precedence over both Tydenso's defaults and labels attached to an expression.

Let's give two functions the same tag, then add a special rule for just
one of them. Which rule do you think wins?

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
>>>#comparison(("Rule", "Original", "With our notation"),
>>>  ..(("Head", x), ("Call", f(x)), ("Tag", h(x)),
>>>    ("Class", F(slot(euc(3), 1), slot(euc(3), 2)))).map(((label, e)) =>
>>>    (label, to-typst(e), to-typst(e, notation: style))
>>>  ),
>>>)
```

Only `h` gets the bold $W$. The rule for the whole call takes priority
on `f`. Both arguments still pick up the new $xi$.

== Inspect the Atom as CBOR data

Suppose a calculation gives you `A(i, j)`. How can you tell whether you
can swap the indices? Let's ask `inspect` for the underlying expression
tree. It accepts a constructor's annotated math or the Atom bytes you get
back from a transformation.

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

The table tells us that `A` is a function with two arguments and that
`symmetric` is true. Every node in the tree has a `kind`. Function nodes
also expose their full and short names, arguments, and symmetry flags.

#callout[Which form should I keep?][
  Use the decoded CBOR tree as ordinary Typst data for layouts, diagnostics,
  and package APIs. Keep the original Atom bytes for algebra and exchange.
  Rebuilding the expression from the tree would lose Symbolica state and
  details of the exact coefficients.
]

= Work alongside Symbolica

Suppose you've simplified a tensor with Tydenso and now want to expand it
with Symbolica. Both packages understand the same Atom bytes, so you can
pass the expression straight from one to the other. Let's try this with
a representation that has its own index names.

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

There's no need to give `to-typst` the palette again. The representation
travels with the expression, so Tydenso still knows how to print the first
index when the result comes back. Symbolica matrices use a separate format
that Tydenso doesn't accept.

#callout[Match the Symbolica release.][
  Both engines must use the same Symbolica release. Tydenso #package-version
  uses Symbolica 3.1, so we imported the
  #link("https://github.com/symbolica-dev/symbolica-typst-plugin")[Symbolica package]
  locally at version 0.2.0, also built on 3.1.

  `@preview/symbolica:0.1.0` uses Symbolica 3.0. If you pair it with this
  Tydenso release, each engine rejects expressions from the other with
  `unsupported Symbolica format version`.
]

#pagebreak(weak: true)
= API reference

You can use the following functions directly after importing Tydenso.
To choose a different plugin module, call `init`. It gives you a dictionary
of functions bound to that module.

We'll reuse a few short names so you can see what changes from one
example to the next. The letters `i`, `j` and `k` refer to Euclidean slots,
and `a` and `b` belong to the bispinor space.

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
      "dirac-adjoint", "simplify-color", "simplify-gamma",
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

To follow this manual, use Tydenso #package-version with Typst 0.15.0 or
newer. Tydenso's own source is available under the
#link(repository + "/blob/main/tydenso/LICENSE")[MIT license].

#callout[Redistributing or deploying the WebAssembly bundle?][
  Please read #link("https://symbolica.io/license/")[Symbolica's license].
  The bundled engine includes Spenso, Idenso, and Symbolica. Their upstream
  terms continue to apply. Tydenso's MIT license does not relicense Symbolica.
]

= Acknowledgements

Thank you to the contributors to #link("https://symbolica.io/")[Symbolica]
for the exact algebra behind every Atom, and to the GammaLoop contributors
for the tensor model, printers, and identities in #link(spenso-guide)[Spenso]
and #link(idenso-guide)[Idenso].

We also thank the authors of #link("https://typst.app/universe/package/tidy/")[Tidy]
for the worked examples and generated reference, and of
#link("https://typst.app/universe/package/parsely/")[Parsely] for parsing
Typst math while preserving the Atom metadata.
