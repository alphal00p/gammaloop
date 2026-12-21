#import "shared.typ": *
#import "components.typ": *

#let months = (
  "Jan", "Feb", "Mar", "Apr", "May", "Jun",
  "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
)

#let date-label(date) = {
  let parts = date.split("-")
  parts.at(2) + " " + months.at(int(parts.at(1)) - 1)
}

#let talk-entry(talk, year) = {
  let person = portal.people.find(person => person.id == talk.speaker)
  let primary-url = talk.at("slides_url", default: talk.at("recording_url", default: talk.event_url))
  talk-card(talk.id, talk.date, date-label(talk.date), year)[
      === #link(primary-url)[#talk.title]

      #talk-byline[#link("../people/#" + person.id)[#person.name]]

      #el("a", class: "talk-card-event", attrs: (href: talk.event_url))[#strong(talk.event)] \
      #talk.location

      #navigation("Resources for " + talk.title)[
        #link(talk.event_url)[Event record]
        #if "slides_url" in talk {
          link(talk.slides_url)[Slides]
        }
        #if "recording_url" in talk {
          link(talk.recording_url)[Recording]
        }
      ]
  ]
}

#let sorted-talks = talk-catalog.talk.sorted(
  key: talk => talk.date,
  by: (left, right) => left >= right,
)
#let years = sorted-talks.map(talk => talk.date.slice(0, 4)).dedup()

#let talks = [
  #talks-hero[
    = Talks
  ]
  #talk-filters(years, sorted-talks.len())
  #talk-timeline[
    #for year in years {
      talk-year(year)[
        #for talk in sorted-talks.filter(talk => talk.date.starts-with(year)) {
          talk-entry(talk, year)
        }
      ]
    }
  ]
]

#let talks-page = portal-document(
  "Talks",
  "Talks by αLoop collaborators on Local Unitarity, numerical methods, GammaLoop, and related research software.",
  talks,
  active: "talks",
)
