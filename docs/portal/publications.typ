#import "shared.typ": *
#import "components.typ": *

#let collaboration-author-id(author-name, publication-people) = {
  for member in publication-cache.authors {
    if member.id not in publication-people { continue }
    let last = member.name.split(" ").last()
    if author-name.starts-with(last + ",") or (member.id == "ben-ruijl" and author-name.starts-with("Ruij,")) {
      return member.id
    }
  }
  none
}

#let compact-authors(publication) = {
  let shown = if publication.authors.len() <= 8 {
    publication.authors
  } else {
    publication.authors.slice(0, 6)
  }
  for (idx, author) in shown.enumerate() {
    if idx > 0 { "; " }
    let member-id = collaboration-author-id(author, publication.people)
    if member-id != none {
      link("../people/#" + member-id)[#author]
    } else {
      author
    }
  }
  if publication.authors.len() > 8 { "; et al." }
}

#let publication-type-label(kind) = (
  article: "Article",
  "book chapter": "Book Chapter",
  "conference paper": "Conference Paper",
  proceedings: "Proceedings",
  report: "Report",
  thesis: "Thesis",
).at(kind, default: kind)

#let publication-entry(publication) = {
  let venue = publication.at("venue", default: none)
  let doi = publication.at("doi", default: none)
  let arxiv = publication.at("arxiv", default: none)
  publication-record(publication)[
    #publication-metadata(publication, venue)

    == #link(publication.url)[#publication.title]

    #publication-authors[#compact-authors(publication)]

    #navigation("Citation links")[
      #if doi != none {
        link("https://doi.org/" + doi)[DOI]
      }
      #if arxiv != none {
        link("https://arxiv.org/abs/" + arxiv)[arXiv]
      }
      #link(publication.bibtex_url)[BibTeX]
    ]
  ]
}

#let years = publication-cache.publications.map(publication => publication.year).dedup()
#let publication-types = (
  publication-cache.publications
    .map(publication => publication.types)
    .flatten()
    .sorted()
    .dedup()
)

#let publications = [
  #page-hero(class: "portal-page-hero-compact")[
    = Publications

    #publication-provenance[
      Updated #publication-cache.updated · #link(publication-cache.api_url)[
        Open the live INSPIRE query
      ]
    ]
  ]
  #publication-filters(
    publication-cache.authors,
    years,
    publication-types,
    publication-type-label,
    publication-cache.publications.len(),
  )
  #publication-list[
    #for publication in publication-cache.publications { publication-entry(publication) }
  ]
  #publication-no-script[All records are shown above. Enable JavaScript only if you want to filter or sort them in the browser.]
]

#let publications-page = portal-document(
  "Publications",
  "Filterable publications by verified αLoop contributors, sourced from INSPIRE HEP.",
  publications,
  active: "publications",
)
