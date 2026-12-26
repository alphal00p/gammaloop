# The model and the lines of `tests/class_sum_parts.rs`

- `model.json.gz`: the Standard Model with a symbolic number of generations and its one-loop counterterms, as
  `feynkit-renorm` writes it.
- `contracted.jsonl.gz`: the contracted lines of the seven graphs of `B Q Qbar` at one loop, from the records of `../campaign`.
  The contraction of an earlier, unpublished build (`20b81be5e8d63b9e88f111cf0db509b6e3cdc13e`) wrote them.

The lines are made up: five of the seven graphs have a vertex to which a term with an epsilon was added by hand (see
`../campaign/PROVENANCE.md`). The digests in the test are of the values that the class sum of the same build wrote.

Packed with gzip (level 9, no time stamp); the test checks the sha256 of the unpacked bytes before it reads them.
