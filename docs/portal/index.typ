#import "shared.typ": *
#import "components.typ": *

#let library-ref(id) = (
  title: registry.product.find(product => product.id == id).title,
  href: product-root(id),
)

#let topic-entry(topic, index) = topic-card(
  topic,
  index,
  topic.products.map(library-ref),
  art-href: if topic.id == "tensors" { none } else { page-link(topic.guide) },
)[
  === #link(page-link(topic.guide))[#topic.title]

  #topic.summary

  #topic-links(topic.title)[
    #link(page-link(topic.guide))[#topic.guide.label]
    #link(page-link(topic.examples))[#topic.examples.label]
  ]
]

#let landing = [
  #landing-hero(hero-slice-pile())[
    = #portal.title

    #hero-lede[#portal.summary]

    #hero-actions[
      #button("#examples", [Explore the examples #arrow(symbol: "→")], primary: true)
      #button("libraries/", [Browse the libraries #arrow(symbol: "→")])
      #button("https://alphal00p.github.io/gammabench/ci-history/", [Benchmarks #arrow()])
    ]
  ]
  #package-strip(registry.product.map(product => (
    id: product.id,
    title: product.title,
    href: product-root(product.id),
  )))
  #topic-section[
    #topic-heading[
      #anchored-heading(2, "topics-title")[Work through a calculation]
    ]
    #topic-grid[
      #for (index, topic) in portal.topic.enumerate() { topic-entry(topic, index) }
    ]
  ]
  #region(class: "portal-section portal-research portal-research-compact", id: "research", labelled-by: "research-title")[
    #about-origin[
      #about-origin-copy[
        #anchored-heading(2, "research-title")[Local Unitarity]

        Our research develops a shared numerical representation for perturbative
        cross-section calculations, with local cancellation of infrared singularities.

        #navigation("Local Unitarity research")[
          #button("about/", [How Local Unitarity works #arrow(symbol: "→")])
          #button("publications/", [Publications #arrow(symbol: "→")])
        ]
      ]
      #research-equation(
        "assets/about-local-unitarity-equation-light.svg",
        "assets/about-local-unitarity-equation-dark.svg",
        href: "about/",
      )
    ]
  ]
  #examples-section[
    #topic-heading[
      #anchored-heading(2, "examples-title")[Worked examples]
    ]
    #for example in portal.example {
      example-row(page-link(example.target), example.runtime)[
        #group[
          === #example.title

          #example.summary
        ]
        #example-runtime[
          #if example.runtime == "browser" { [Browser example] } else { [Run locally] }
          #arrow(symbol: "→")
        ]
      ]
    }
  ]
  #tour-section[
    #topic-heading[
      #anchored-heading(2, "tour-title")[GammaLoop workflow walkthrough]

      Illustrative terminal output.
    ]
    #tour-frame("Animated tour of GammaLoop", "assets/showcase-hard-boiled.mp3")
    #tour-credit[
      Music: #link("https://incompetech.com/music/royalty-free/index.html?isrc=USUAN1700076")[Hard Boiled]
      by Kevin MacLeod, licensed under
      #link("https://creativecommons.org/licenses/by/4.0/")[CC BY 4.0].
    ]
  ]
  #funding-note(portal.funding_url)[
    #anchored-heading(2, "funding-title")[Research funding]

    #portal.funding
  ]
]

#let index-page = portal-document(
  "Software for perturbative quantum field theory",
  portal.summary,
  landing,
  root: "",
  home: "#overview",
  landing: true,
)
