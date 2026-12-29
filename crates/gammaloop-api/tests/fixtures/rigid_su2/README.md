# The group records of `tests/rigid_su2.rs`

- `records/<class>__<tuple>.json.gz`: the group record of every ordered tuple of components that has a graph, for eight classes at
  one loop: `W W`, `H Hdag`, `Lbar E H`, `gh_W src_W`, `gh_W L src_L`, `W gh_W`, `W W gh_B` and `W W W`. The model is
  `feynkit-renorm/tests/fixtures/rigid_su2/model_order2_minimal.json.gz`. An earlier, unpublished build of the engine
  (`20b81be5e8d63b9e88f111cf0db509b6e3cdc13e`) wrote them with the direct method of subtraction (option A), each tuple in a run
  of its own.
- `plan_subset.json.gz`: these classes in the form that the check reads, with one entry for every ordered tuple. The plan of
  `feynkit-group-graphs plan` has one entry for the tuples that differ only by the order of equal legs; the others were added.

The classes `W W gh_B` and part of `W W W` add up to zero in one family. Packed with gzip (level 9, no time stamp).
