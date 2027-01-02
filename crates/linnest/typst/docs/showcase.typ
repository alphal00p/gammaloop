// From the repository root:
// typst compile --ignore-system-fonts --font-path docs/assets/fonts --creation-timestamp 0 \
//   --root . -f png --ppi 220 \
//   crates/linnest/typst/docs/showcase.typ crates/linnest/typst/docs/showcase.png
#import "hero.typ" as art

#set document(title: "Linnest showcase")
#set page(
  width: 523.6pt, height: 314.15pt, margin: 0pt,
  fill: gradient.radial(rgb("#183c54"), rgb("#0d1c37"), center: (48%, 57%), radius: 65%),
)
#set text(font: art.title-font, fill: art.dark.ink)

#stack(
  dir: ttb,
  block(width: 100%, height: 54pt, inset: (x: 17pt), align(horizon, grid(
    columns: (auto, 1fr), column-gutter: 19pt, align: left + horizon,
    art.wordmark(art.dark, 36pt),
    text(size: 16pt, weight: "medium", fill: art.dark.slate, art.subtitle),
  ))),
  art.cloud(),
)
