# The graphs of `direct_replay`

Seven DOT files, one directory per set of legs (a process holds the graphs of one set of legs), as
`feynkit-group-graphs generate` writes them: one and two loops, divergent subgraphs, Levi-Civita tensors and open vector
legs. The model is `crates/feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`. The settings are
written by the tests (setting `bmhv_direct`, option `A`), with `--loop-momentum-rule on --alias-loop-coefficients on`.
