#import "shared.typ": *
#import "components.typ": *

#let about = [
  #about-hero[
    = Research on Local Unitarity
  ]
  #about-origin[
    #about-intro[
      == How Local Unitarity combines real and virtual contributions

      #about-origin-copy[
        The αLoop collaboration develops methods and software for computing scattering cross sections at higher orders in perturbation theory.

        _Local Unitarity_ (LU) expresses real and virtual contributions in terms of the same loop momenta. Their infrared singularities cancel point by point before integration.

        #navigation("Learn about Local Unitarity")[
          #button("https://arxiv.org/abs/2110.15662", [Read the introduction #arrow()], primary: true)
          #button("../publications/", [Explore publications #arrow(symbol: "→")])
        ]
      ]
    ]
    #lu-workbench()
  ]
  #about-pillars[
    #section-header[
        #anchored-heading(2, "about-pillars-title")[From Local Unitarity to software]
    ]
    #pillar-grid[#for pillar in portal.pillar { about-pillar(pillar) }]
  ]
  #about-affiliations[
    #section-header[
        #anchored-heading(2, "about-affiliations-title")[Research across institutions]
    ]
    #affiliation-grid[
      #for affiliation in portal.affiliation { about-affiliation(affiliation) }
    ]
  ]
  #funding-note(
    portal.funding_url,
    title-id: "about-funding-title",
    about: true,
  )[
        #anchored-heading(2, "about-funding-title")[Publicly funded research]

      #portal.funding
  ]
  #about-next[
    == Meet the people doing the work

    #navigation("Explore the collaboration")[
      #button("../people/", [People #arrow(symbol: "→")], primary: true)
      #button("../talks/", [Talks #arrow(symbol: "→")])
    ]
  ]
]

#let about-page = portal-document(
  "About",
  "The αLoop collaboration develops Local Unitarity methods and open research software for precision collider physics.",
  about,
  active: "about",
)
