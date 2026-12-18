#import "shared.typ": *
#import "components.typ": *

#let publication-count(person-id) = (
  publication-cache.publications.filter(pub => person-id in pub.people).len()
)

#let profile-links(person) = [
  #link(person.github)[GitHub]
  #if "inspire_recid" in person {
    link("https://inspirehep.net/authors/" + str(person.inspire_recid))[INSPIRE HEP]
  }
  #if "orcid" in person {
    link("https://orcid.org/" + person.orcid)[ORCID]
  }
  #if person.at("publications", default: false) {
    let count = publication-count(person.id)
    if count > 0 {
      link("../publications/?author=" + person.id)[Publications (#count)]
    }
  }
]

// Nic Fink's URL is the institute's people index rather than a personal profile.
#let person-entry(person) = person-card(person)[
  == #if person.id == "nic-fink" { person.name } else { link(person.url)[#person.name] }

  #person-role(person.role)

  #navigation(person.name + " profiles")[#profile-links(person)]
]

#let people = [
  #page-hero(class: "portal-page-hero-compact")[
    = People
  ]
  #people-grid[
    #for person in portal.people { person-entry(person) }
  ]
]

#let people-page = portal-document(
  "People",
  "Researchers and collaborators developing Local Unitarity and the αLoop software libraries.",
  people,
  active: "people",
)
