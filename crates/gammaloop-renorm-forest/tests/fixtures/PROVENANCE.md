# Records used by the unit tests of this crate

| file | content |
|---|---|
| `raw_direct_gh_G_src_G.jsonl` | the record of one one-loop graph of the class `gh_G src_G` (the counterterm to the BRST source of the gluon), written by `gammaloop renormalize` with the direct method of subtraction (no evanescent tag) |
| `contracted_direct_gh_G_src_G.jsonl` | the line that `contract` writes for that record |
| `raw_direct_W_W.jsonl` | the record of one one-loop graph of the class `W W`, with the same method |
| `contracted_direct_W_W.jsonl` | the contracted lines of two graphs of that class |
| `class_record_direct_W_W.json` | the class record of the seven graphs of that class |
| `erased_twin/contracted.jsonl` | the line of the made-up record `crates/zside/tests/vectors/record_zero.json`, whose six retained groups both deciders found to be zero |
| `erased_twin/chunk_sum.json` | the sum of that one line, `class-sum --chunk` |
| `erased_twin/dot_only/` | the networks, the coordinates and the class line of its graph, from `feynkit-group-graphs networks` |

The files of `W W` are from an earlier, unpublished build (`20b81be5e8d63b9e88f111cf0db509b6e3cdc13e`),
those of `erased_twin` from a later one (`05d5ec66daeebc010b611cad722f52fb9494cd76`); all with the model
`feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`.