# Documentation image provenance

The portraits below are size-optimized WebP derivatives of public professional profile images. Every SVG used by the website is generated from editable Typst under `docs/assets/typst/`, with graph layout shared from GammaLoop's `assets/embedded/drawing/templates/layout-core.typ`; the site builder renders the diagrams for each release. Run `just docs-svg-assets` in the development shell to render locally under `target/docs-svg-assets/`. `just docs-svg-assets-check` compares rendered graphs with `graph-svgs.sha256` and the ten small checked-in marks.

`crates/linnet-render-py/fonts/STIXTwoMath-Regular.woff2` is the unmodified STIX Two Math 2.13 webfont from the [official STIX Fonts release](https://github.com/stipub/stixfonts/releases/tag/v2.13). It is distributed under the SIL Open Font License 1.1 in `STIX-Two-OFL.txt` and served as a shared asset by the documentation website. Spenso notebook output uses STIX Two Math when supplied by the page or system, otherwise the browser's math font; formula fragments do not embed font files.

| Local asset | Subject | Public source |
| --- | --- | --- |
| `people/valentin.webp` | Valentin Hirschi | [University of Bern profile](https://www.itp.unibe.ch/about_us/people/people/index_eng.html?id=248) · [original portrait](https://itpcenter.itp.unibe.ch/ajax/proxy.php/people/Hirschi_Valentin.jpg) |
| `people/mathijs.webp` | Mathijs Fraaije | [University of Bern profile](https://www.itp.unibe.ch/about_us/people/people/index_eng.html?id=250) · [original portrait](https://itpcenter.itp.unibe.ch/ajax/proxy.php/people/Fraaije_Mathijs.jpg) |
| `people/lucien.webp` | Lucien Huber | [University of Bern profile](https://www.itp.unibe.ch/about_us/people/people/index_eng.html?id=260) · [original portrait](https://itpcenter.itp.unibe.ch/ajax/proxy.php/people/Huber_Lucien.jpg) |
| `people/kaapo.webp` | Kaapo Seppänen | [University of Bern profile](https://www.itp.unibe.ch/about_us/people/people/index_eng.html?id=290) · [original portrait](https://itpcenter.itp.unibe.ch/ajax/proxy.php/people/Sepp%C3%A4nen_Kaapo.jpg) |
| `people/zeno.webp` | Zeno Capatti | [University of Bern profile](https://www.itp.unibe.ch/about_us/people/people/index_eng.html?id=262) · [original portrait](https://itpcenter.itp.unibe.ch/ajax/proxy.php/people/Capatti_Zeno.jpg) |
| `people/ben.webp` | Ben Ruijl | [Symbolica profile](https://symbolica.io/about.html) · [original portrait](https://symbolica.io/ben.jpg) |
| `spensologo.svg` | Spenso | Native Typst reconstruction of the [canonical logo at the pinned upstream revision](https://github.com/alphal00p/spenso/blob/c052f22dc98a18535e114eede758674befc2758f/spensologo.svg) |

`showcase.js` and `showcase.css` are the source of the animated tour on the portal landing page. The stage is a pure function of time, so the same program drives the browser embed and the video export; no rendered video is checked in. `just showcase-video` renders the tour to `target/showcase/gammaloop-showcase.mp4` with Node, Playwright's Chromium, and ffmpeg (see `scripts/render-showcase-video.mjs`). The mark drawn in its opening is `assets/gammalooplogo-dark.svg`.

| Local asset | Subject | Public source |
| --- | --- | --- |
| `showcase-hard-boiled.mp3` | "Hard Boiled" by Kevin MacLeod, the first 1:57.8 of the 3:01 track with a 2.5 s end fade, re-encoded at 160 kb/s | [Incompetech track page (ISRC USUAN1700076)](https://incompetech.com/music/royalty-free/index.html?isrc=USUAN1700076) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the landing page and the video outro carry the required credit |

`linnet-playground.js` and `linnet-playground.css` are the Linnet playground, which `site.js` loads on the first page with a `data-linnet-playground` host. Each page visit, including a soft navigation, mounts a fresh playground with `window.LinnetPlayground.mount(host, { signal })` on the cached kernel, and the page signal closes it again when the reader leaves. `linnet-playground.wasm.gz` is its layout kernel: `crates/linnest/src/wasm_playground.rs` over `crates/linnest/src/svg/playground/`, which holds the examples, the live view, and the exports and is covered by native tests. Rebuild the kernel after changing Linnest or Linnet code that it uses, with a Rust toolchain that has the `wasm32-unknown-unknown` target and without host-specific `RUSTFLAGS`:

```sh
CARGO_PROFILE_RELEASE_OPT_LEVEL=z CARGO_PROFILE_RELEASE_LTO=fat CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 \
CARGO_PROFILE_RELEASE_PANIC=abort CARGO_PROFILE_RELEASE_STRIP=symbols \
  cargo build -p linnest --lib --release --target wasm32-unknown-unknown \
  --no-default-features --features browser-playground
gzip -9 -n -c "${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/linnest.wasm" \
  > docs/assets/linnet-playground.wasm.gz
```

`hero-graphs.json` holds the fifteen diagrams of the homepage hero as Linnest's playground kernel draws them: their DOT sources, layouts (ImPrEd, or force for the non-planar crossed box), and propagators with particles, flow and leg labels, each with its centre line, its Kurvst stroke (photon waves, gluon coils) where that differs, the flow arrow, and its two halves around Linnest's bare cut gap with the arrow of the first. Each canonical cut carries its dashed curve and, between the incoming and outgoing legs, the flag toward the final state; the double triangle's opening cut also carries its relaxed layout and drawing. Path data is relative after each move, in hundredths of a layout unit. `docs/portal/components.typ` inlines it into the landing page so that `site.js` draws the first frame without a fetch, mapping the curves onto the page exactly; the hero then loads `linnet-playground.js` while the page is idle and relaxes sliced diagrams on the shared kernel through `window.LinnetPlayground.kernel()`, painting its frames, and cleaves them rigidly until it is ready. The generator and its tests live in `crates/linnest/src/svg/playground/hero.rs`; regenerate the file after changing the diagrams or the kernel. The Cargo backend passes the update variable through to the test:

```sh
UPDATE_HERO_GRAPHS=1 just backend=cargo test linnest --features svg -E 'test(hero_graphs)'
```

`lu-workbench-graph.json` holds the double triangle of the About page's Local Unitarity workbench, drawn by Linnest's playground kernel from `tests/resources/graphs/double_triangle.dot` in page pixels: the Kurvst photon waves, gluon coil and quark arrows, every propagator whole and split open by Linnest's bare cut gap, and each of the four Cutkosky cuts with its dashed curve, the oriented flag it flies toward the final state and the anchor of its tag. `docs/portal/components.typ` inlines it into the workbench so that `lu-showcase.js` draws the first frame without a fetch, and a selected cut opens the propagators it puts on shell. The generator and its tests live in `crates/linnest/src/svg/playground/lu_workbench.rs`; regenerate the file after changing the graph, its styles or the kernel. The Cargo backend passes the update variable through to the test:

```sh
UPDATE_LU_WORKBENCH_GRAPH=1 just backend=cargo test linnest --features svg -E 'test(lu_workbench)'
```

The static double-triangle illustration and the workbench's eight Cut Explorer frames, which also serve as its no-script fallback, share the workbench's vertex positions through `typst/about/double-triangle-geometry.typ` and draw their cuts with Linnest's `overlays.cut-through` over propagators opened by the same bare cut gap.

The graph sources read the real generated-process and test-resource DOT files directly and pass them to Linnest from Typst; no Graphviz, `just draw`, or generated template bundle is part of the website build. Four sources enable Linnest momentum arrows explicitly, and the shared edge style owns the website-specific line weights and light/dark palette.

The portraits and referenced project design are public professional/project material. No explicit public redistribution license was found for the portrait sources; preserve this provenance and obtain permission where required before reusing them elsewhere.
