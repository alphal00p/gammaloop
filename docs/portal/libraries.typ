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
      let rust-packages = product.rust_components.map(component => (
        name: component.package,
        href: root + "reference/rust/" + component.package.replace("-", "_") + "/",
      ))
      let rust-names = rust-packages.map(item => item.name)
      let python-packages = product.python_components
        .filter(component => component.package not in rust-names)
        .map(component => (
          name: component.package,
          href: root + "reference/python/" + component.id + "/",
        ))
      let packages = (rust-packages + python-packages).sorted(key: item => item.name)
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
