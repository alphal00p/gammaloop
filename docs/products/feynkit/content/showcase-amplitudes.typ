#import "../../shared.typ": source-link

#let showcase-amplitudes = [
= Amplitudes and squared matrix elements

Carry tree-level QED $e^- e^+ -> mu^- mu^+$ from generated diagrams to the unpolarized squared matrix element, its angular distribution and the total cross section. Then filter the one-loop QCD gluon self-energy into gauge-sector and quark-loop contributions while the diagrams are generated.

#context if target() == "html" {
  html.elem("div", attrs: (
    class: "live-notebook",
    "data-notebook": "06_amplitudes_and_squared_matrix_elements_marimo",
    "aria-label": "FeynKit: Amplitudes and squared matrix elements",
  ))[
    #html.elem("p", attrs: (class: "live-notebook-fallback"))[
      Enable JavaScript to edit this example here, or open the
      #source-link("examples/notebooks/feynkit/06_amplitudes_and_squared_matrix_elements_marimo.py", label: "notebook source")
      to run it locally.
    ]
  ]
} else {
  [The online guide includes an interactive notebook. Open the
  #source-link("examples/notebooks/feynkit/06_amplitudes_and_squared_matrix_elements_marimo.py", label: "notebook source")
  to run it locally.]
}

== What to explore

The notebook uses `hep.Model.qed()`, `request.build()` and `into_amplitude()` to form the coherent amplitude. `amplitude.squared().sum_spins(average_initial=True)` closes the spin ports, and Idenso evaluates the Dirac traces. `hep.Kinematics.mandelstam` turns the scalar products into $s$, $t$ and $u$ with symbolic lepton masses. The result is checked exactly against the textbook unpolarized $overline(|cal(M)|^2)$ before the massless limit, the flux and the two-body phase space give $d sigma \/ d Omega = alpha^2 (1 + cos^2 theta) \/ (4 s)$ and $sigma = 4 pi alpha^2 \/ (3 s)$.

The second half requests the one-loop gluon self-energy with `hep.diagram.TopologyRules.one_pi(snails=hep.diagram.Veto.massless())`. A hereditary `@request.prune_dressings` predicate removes quark assignments during generation, while `@request.select` keeps only complete diagrams containing a quark. Each filtered `BuiltDiagramSet` displays its diagrams; the projected numerators are reduced to dot products with color factors. Edit either predicate to select other contributions, or change the process to another $2 -> 2$ reaction.

== Run locally

Use the shared Symbolica host and dependencies described in the #link("guides/showcases/")[showcase gallery].

// docs-example: syntax
```sh
just notebook feynkit/06_amplitudes_and_squared_matrix_elements_marimo /path/to/python
```

Continue with the #link("quickstart/python/")[Python quickstart], the
#link("tutorial/")[amplitude conventions in the tutorial] or the
#link("reference/python/hepkit-amplitude/")[`hep.amplitude` reference].
]
