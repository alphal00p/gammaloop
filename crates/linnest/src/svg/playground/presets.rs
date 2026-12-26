//! The graphs the playground opens with, kept beside the kernel that draws them.
use serde::Serialize;

use super::SolverKind;

/// A ready-to-draw DOT graph with the solver that suits it.
#[derive(Debug, Serialize)]
pub(crate) struct Preset {
    pub id: &'static str,
    pub title: &'static str,
    pub summary: &'static str,
    pub solver: SolverKind,
    pub dot: &'static str,
}

pub(crate) const PRESETS: [Preset; 7] = [
    Preset {
        id: "double-box",
        title: "Double box (2-loop planar)",
        summary: "Quark lines joined by gluon and photon rungs",
        solver: SolverKind::Impred,
        dot: r#"// Two-loop planar double box
digraph double_box {
  ext [style=invis];

  ext -> a [label="p_1"];
  a -> b   [label="k_1"];
  b -> c   [label="k_2"];
  c -> ext [label="p_3"];

  ext -> d [label="p_2"];
  d -> e; e -> f;
  f -> ext [label="p_4"];

  a -> d [particle=gluon, color=blue];
  b -> e [particle=gluon, color=blue];
  c -> f [particle=photon, color=orange];
}
"#,
    },
    Preset {
        id: "x-box",
        title: "X-box core (K4, non-planar)",
        summary: "Non-planar with four legs: one crossing has to stay",
        solver: SolverKind::Impred,
        dot: r#"// K4 with a leg on every vertex
digraph x_box {
  ext [style=invis];

  a -> b; b -> c; c -> d; d -> a;
  a -> c [color=purple];
  b -> d [color=teal];

  ext -> a [label="p_1", arrowhead=none];
  ext -> b [label="p_2", arrowhead=none];
  c -> ext [label="p_3", arrowhead=none];
  d -> ext [label="p_4", arrowhead=none];
}
"#,
    },
    Preset {
        id: "loops-and-legs",
        title: "Loops & open legs",
        summary: "Parallel edges, a tadpole and dangling half-edges",
        solver: SolverKind::Impred,
        dot: r#"// Invisible nodes mark open half-edges
digraph loops {
  node [shape=point];
  ext  [style=invis];

  ext -> a [style=wave, label="q"];
  a -> b   [label="k"];
  a -> b   [label="k + q"];
  b -> b   [label="l", arrowhead=none,
            style=dashed, color=pink];
  b -> c;
  c -> a   [style=coil];
  c -> ext [style=wave, label="q"];
}
"#,
    },
    Preset {
        id: "cross-section",
        title: "Cross-section & annulus",
        summary: "A forward graph that rolls up into an annulus",
        solver: SolverKind::Impred,
        dot: r#"// is_cut: legs glued at the initial state
// cut: propagators in the final state
digraph cross_section {
  ext [style=invis];

  ext -> a [is_cut=1, label="p_1"];
  ext -> b [is_cut=2, label="p_2"];
  c -> ext [is_cut=1, label="p_1"];
  d -> ext [is_cut=2, label="p_2"];

  a -> c [cut=R, label="k_1"];
  b -> d [cut=R, label="k_2"];
  u -> v [cut=R, label="k_3", style=coil];

  a -> u [style=coil];
  u -> b [style=coil];
  c -> v [style=coil];
  v -> d [style=coil];
}
"#,
    },
    Preset {
        id: "ladder",
        title: "3-loop ladder",
        summary: "Three loops between two scalar rails",
        solver: SolverKind::Impred,
        dot: r#"// Defaults cover the whole graph
digraph ladder {
  node [shape=point];
  edge [arrowhead=none];
  ext [style=invis];

  ext -> a1 [label="p_1"];
  ext -> b1 [label="p_2"];
  a1 -> a2 -> a3 -> a4;
  b1 -> b2 -> b3 -> b4;
  a4 -> ext [label="p_3"];
  b4 -> ext [label="p_4"];

  a1 -> b1 [style=dashed, color=green];
  a2 -> b2 [style=dashed, color=green];
  a3 -> b3 [style=dashed, color=green];
  a4 -> b4 [style=dashed, color=green];
}
"#,
    },
    Preset {
        id: "workflow",
        title: "Workflow DAG (layered)",
        summary: "A layered dependency graph with boxes and text labels",
        solver: SolverKind::Layered,
        dot: r#"// Every node ranks below its dependencies
digraph workflow {
  node [shape=box];

  source [label="DOT source", fillcolor=blue];
  hedges [label="half-edge graph"];
  embed  [label="planar embedding"];
  style  [label="edge styles"];
  layout [label="layout", fillcolor=purple];
  svg    [label="SVG", fillcolor=green];
  typst  [label="Typst", fillcolor=green];

  source -> hedges;
  hedges -> embed; hedges -> style;
  embed -> layout;
  layout -> svg; layout -> typst;
  style -> svg [style=dashed];
  style -> typst [style=dashed];
}
"#,
    },
    Preset {
        id: "petersen",
        title: "Petersen graph (force)",
        summary: "A non-planar graph relaxed by springs and repulsion",
        solver: SolverKind::Force,
        dot: r#"// Ten vertices, starting in 3D
graph petersen {
  edge [color=teal];

  o1 -- o2 -- o3 -- o4 -- o5 -- o1;
  i1 -- i3 -- i5 -- i2 -- i4 -- i1;

  o1 -- i1 [color=ink];
  o2 -- i2 [color=ink];
  o3 -- i3 [color=ink];
  o4 -- i4 [color=ink];
  o5 -- i5 [color=ink];
}
"#,
    },
];
