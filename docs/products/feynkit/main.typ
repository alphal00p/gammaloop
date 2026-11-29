#import "../shared.typ": *
#import "content/overview.typ": overview
#import "content/quickstart.typ": quickstart
#import "content/quickstart-rust.typ": quickstart-rust
#import "content/quickstart-python.typ": quickstart-python
#import "content/tutorial.typ": tutorial
#import "content/tensor-reduction.typ": tensor-reduction
#import "content/counterterm-extraction.typ": counterterm-extraction
#import "content/feyncalc-coverage.typ": feyncalc-coverage
#import "content/integral-families.typ": integral-families
#import "content/notebooks.typ": notebooks
#import "content/showcases.typ": showcases
#import "content/showcase-first-diagram.typ": showcase-first-diagram
#import "content/showcase-models-and-diagrams.typ": showcase-models-and-diagrams
#import "content/showcase-cff.typ": showcase-cff
#import "content/showcase-numerical-integration.typ": showcase-numerical-integration
#import "content/showcase-kinematics.typ": showcase-kinematics
#import "content/showcase-ufo.typ": showcase-ufo
#import "content/showcase-four-loop-numerator.typ": showcase-four-loop-numerator
#import "content/showcase-tensor-reduction.typ": showcase-tensor-reduction
#import "content/community-host.typ": community-host
#import "content/model-format.typ": model-format
#import "content/api.typ": api
#import "content/changelog.typ": changelog

#let manual = product-document(
  title: "FeynKit",
  tagline: "Standalone model, diagram, and symbolic-physics tools",
  version: "crates/feynkit/Cargo.toml",
  owner: "FeynKit maintainers",
  body: [
    #overview
    #quickstart
    #quickstart-rust
    #quickstart-python
    #tutorial
    #tensor-reduction
    #counterterm-extraction
    #feyncalc-coverage
    #integral-families
    #notebooks
    #showcases
    #showcase-first-diagram
    #showcase-models-and-diagrams
    #showcase-cff
    #showcase-numerical-integration
    #showcase-kinematics
    #showcase-ufo
    #showcase-four-loop-numerator
    #showcase-tensor-reduction
    #community-host
    #model-format
    #api
    #changelog
  ],
)

#manual
