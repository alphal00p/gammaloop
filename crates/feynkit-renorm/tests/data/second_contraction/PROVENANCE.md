# The inputs of `tests/second_contraction.rs`

Written by hand or cut from model files for these tests. No file here is the output of a counterterm calculation.

| file | content |
|---|---|
| `mj_subset.json` | some rules of the index model of the Standard Model, copied from the model file, for the rules below to pair with |
| `multiplet_fixture.json` | a few rules with one vertex per multiplet, written by hand |
| `dots/hand/`, `dots/W_W/`, `dots/Q_Ubar_H/` | graphs written by hand |
| `dots/leg_join/` | one graph as `feynkit-group-graphs generate` writes it, the counter-example of the leg join |
| `production/` | class bases, networks and coordinates in the format in which a run stores them, written by hand: the coordinates are derived by hand from the graphs in `dots/W_W/` and `dots/Q_Ubar_H/` |
