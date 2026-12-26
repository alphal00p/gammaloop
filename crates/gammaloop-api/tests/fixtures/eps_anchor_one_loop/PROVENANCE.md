# The graph of `tests/eps_anchor_contraction.rs` and `tests/records_scheme.rs`

One graph of `W W gh_B` at one loop, whose constant holds a Levi-Civita tensor, for the model
`feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`.

- `dots/`: its DOT text, as `feynkit-group-graphs generate` writes it.
- `record.jsonl`: its record from an earlier, unpublished build of the engine (`20b81be5e8d63b9e88f111cf0db509b6e3cdc13e`), with the direct
  method of subtraction (option A).
- `contracted.jsonl`: the line that the contraction of the same build wrote for this record after it was given the stamp of the
  tagged method, as the tests do it: the fields that only a direct record has are left out, and the scheme and the form of the
  keys are renamed. The values are not changed.
