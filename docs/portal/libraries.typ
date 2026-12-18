#import "shared.typ": *
#import "components.typ": *

#let libraries-page = portal-document(
  "Libraries and APIs",
  "Guides, Rust crates, and Python APIs for the αLoop software libraries.",
  active: "libraries",
)[
  #page-hero(class: "portal-page-hero-compact")[
    = Libraries

    Working on αLoop itself? See the #link("../developers/")[Developer architecture notes].
  ]
  #project-grid[
    #for product in registry.product {
      let root = product-root(product.id, root: "../")
      let components = product.rust_components + product.python_components
      let packages = components.map(component => component.package).sorted().dedup()
      let guide = product.pages.find(page => page.group == "Guides")
      project-card(product.id)[
        == #link(root)[#product.title]

        #project-summary[#product.tagline]

        #package-list(product.title, packages)

        #project-links(product.title)[
          #link(page-link((product: product.id, page: "quickstart"), root: "../"))[Get started]
          #link(root + guide.route)[#guide.title]
          #link(root + "reference/rust/")[Rust API]
          #link(root + "reference/python/")[Python API]
        ]
      ]
    }
  ]
]
