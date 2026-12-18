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
#let person-name-link(person) = if person.id == "nic-fink" or "url" not in person {
  person.name
} else {
  link(person.url)[#person.name]
}

#let person-entry(person) = person-card(person)[
  == #person-name-link(person)

  #person-role(person.role)

  #navigation(person.name + " profiles")[#profile-links(person)]
]

#let past-collaborator-entry(person) = past-collaborator-row(person)[
  #el("strong", class: "past-collaborator-name")[#person-name-link(person)]
  #el("span", class: "past-collaborator-role")[#person.role]
  #navigation(person.name + " profiles")[#profile-links(person)]
]

#let current-people = portal.people.filter(person => not person.at("past", default: false))
#let former-people = portal.people.filter(person => person.at("past", default: false))

#let people = [
  #page-hero(class: "portal-page-hero-compact")[
    = People
  ]
  #people-grid[
    #for person in current-people { person-entry(person) }
  ]
  #if former-people.len() > 0 {
    past-collaborators[
      #for person in former-people { past-collaborator-entry(person) }
    ]
  }
]

#let people-page = portal-document(
  "People",
  "Researchers and collaborators developing Local Unitarity and the αLoop software libraries.",
  people,
  active: "people",
)
