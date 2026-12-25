#import "../../shared.typ": source-link

#let quickstart-rust = [
= Using FeynKit from Rust

Use the source checkout corresponding to this manual. From its root, the maintained facade
example accepts a normalized model file:

// docs-example: syntax
```sh
nix develop
cargo run -p feynkit --example generate -- crates/feynkit-model/tests/fixtures/sm.json
```

That example generates electron–positron to muon–antimuon tree diagrams. For a smaller first
program, use the scalar fixture and the same owning APIs:

// docs-example: compile feynkit-rust-quickstart
```rust
use feynkit::{
    Model, ModelProcessExt,
    generator::{Loops, Naming, NumeratorOptions, Run, TopologyRules},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let model = Model::from_path(
        "crates/feynkit-model/tests/fixtures/scalars_2p_3p.json",
    )?;
    let process = model.process(["scalar_0"], ["scalar_0", "scalar_0"])?;
    let run = Run::default();
    let request = process.amplitude(Loops::total(0..=0))
        .with_topology(TopologyRules::new().with_max_vertices(3));
    let compact = request.generate(model.into(), &run)?;
    let result = compact.build(
        &NumeratorOptions::default().with_naming(Naming::prefix("D")),
        &run,
    )?;

    assert!(!result.is_empty());
    for diagram in result.iter() {
        diagram.validate()?;
        assert_eq!(diagram.loop_count(), 0);
        println!("{}", diagram.to_dot()?);
    }
    Ok(())
}
```

The program's model path is relative to the repository root. Success means a nonempty set of
validated tree diagrams with explicitly requested deterministic names and DOT output.
Generation and exact counting operate on compact assignments; `build` constructs
numerators. `NumeratorOptions` leaves names absent by default. Use
`result.into_amplitude(AmplitudeOptions::default())` to retain any squared-order
interference policy when converting the complete collection. Symbolica operations require
the license configuration appropriate to your environment.

For an application outside the workspace, depend on `feynkit` from the same checkout or pin the
repository revision you tested. The default facade features include model, graph, generator,
CFF, kinematics, and tensor reduction; enable `ufo` only when the application also supplies an
attached Python interpreter. Focused crates are available when fewer dependencies are needed.
See #source-link("crates/feynkit/Cargo.toml", label: "the feature manifest") and the
#link("reference/interfaces/")[Rust component map].

The typed `DiagramSet::route(options, run)` boundary returns a `RoutedSet` of
`SignedRoutedDiagram` values: validated rule slots, finalized signed momentum
routing and exact Grassmann/symmetry weights, without local numerators or
external projectors. Use `select(selection, run)` on that set to avoid numerator
work for rejected diagrams, then consume it with `numerators(run)`.
`build(options, run)` composes those same two owners. Routing applies LMB keys
before selection; numerator construction retains the configured prefactor,
projector and color-filter settings. Structural IDs remain lazy and distinct
from canonical naming keys. `Stage::Routing` reports this boundary separately.

Zero-color filtering runs during `numerators`, after routed selection. For example,
selecting a valid `GL07` whose color factor vanishes succeeds at the routed stage,
then filtering removes it; the built result can be empty. Unknown keys and stale
pins still fail during selection. Vetoes and forced cuts also resolve against the
routed sources, even if filtering would later remove those sources. Only selected
sources have numerators constructed; `zero_numerator_count` counts zeros removed
from that constructed subset. Calling `build` and then selecting instead resolves
keys against the already-filtered built set.
]
