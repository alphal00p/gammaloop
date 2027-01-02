// Raw Typst math used as an index or vector label is stored as an opaque
// `spenso_index_<sha256>` symbol with a portable display tree. Inspect what is
// drawn rather than the Atom: the hash must never reach the page.
#import "../lib.typ": *

#set page(width: auto, height: auto, margin: 8pt)

#let internal-prefix = "spenso_index_"

// Collect the drawn text and element names. Metadata is skipped because its
// semantic record intentionally keeps the exact internal symbol name.
#let drawn(value) = {
  if type(value) == str { return (value,) }
  if type(value) == array { return value.map(drawn).flatten() }
  if type(value) != content { return () }
  let kind = repr(value.func())
  if kind == "metadata" { return () }
  (kind,) + value.fields().values().map(drawn).flatten()
}

// Check constructor output, `to-typst`, and every tensor layout.
#let check(expression, glyphs, elements: ()) = {
  // The Atom must hold an opaque symbol, or the case would prove nothing.
  assert(repr(inspect(expression)).contains(internal-prefix))
  let shown = (
    to-typst(expression),
    to-typst(expression, notation: notation(with-dim: true)),
    to-typst(expression, notation: notation(tensor-layout: "schoonschip")),
    to-typst(expression, notation: notation(tensor-layout: "call")),
  )
  if type(expression) == content { shown.push(expression) }
  for visual in shown {
    let parts = drawn(visual)
    let where = " in " + parts.join(" ")
    assert(internal-prefix not in parts.join(""), message: "internal name drawn" + where)
    for part in glyphs + elements {
      assert(part in parts, message: part + " is missing" + where)
    }
  }
  // Drawing the notation must not disturb the exact expression.
  assert.eq(inspect(math($#to-typst(expression)$)), inspect(expression))
}

#let M = representation(
  "M",
  4,
  namespace: "math_display_test",
  self-dual: true,
  indices: ($std.sym.mu$, $std.sym.nu$),
)
#let B = bis(4)
#let V = mink(4)
#let L = lor(4)
#let T = tensor("T", namespace: "math_display_test")
#let p = vector("p")
#let q = vector("q")

#let decorated-index = T(slot(M, 1), slot(M, $rho_2$))
#let greek-index = q(slot(B, $std.sym.mu$))
#let dual-index = q(slot(L, $std.sym.mu$, dual: true))
#let arrow-label = p($arrow(x + y)$, V)
#let both = p($arrow(x + y)$, slot(V, $rho_2$))

#check(decorated-index, ("μ", "ρ", "2"), elements: ("attach",))
#check(greek-index, ("μ",))
#check(dual-index, ("μ",))
#check(arrow-label, ("x", "+", "y"), elements: ("accent",))
#check(both, ("x", "+", "y", "ρ", "2"), elements: ("accent", "attach"))

// The display survives transformations, chains, and dot products.
#let contracted = contract(mul(metric(V, slot(V, $rho_2$), slot(V, 1)), p(slot(V, 1))))
#check(contracted, ("ρ", "2"))
#check(chain(slot(B, 1), slot(B, 2), gamma(slot(V, $std.sym.alpha$))), ("α",))
#check(dot(arrow-label, q(V)), ("x", "+", "y"), elements: ("accent",))

// An exact document head still wins over the portable display.
#let index-name = inspect(greek-index).arguments.first().arguments.at(1).name
#assert(index-name.starts-with("spenso::" + internal-prefix))
#let overridden = to-typst(greek-index, notation: notation(heads: ((index-name): $std.sym.xi$)))
#assert("ξ" in drawn(overridden) and "μ" not in drawn(overridden))

#for expression in (decorated-index, greek-index, dual-index, arrow-label, both, contracted) {
  [$ #to-typst(expression) $]
}
