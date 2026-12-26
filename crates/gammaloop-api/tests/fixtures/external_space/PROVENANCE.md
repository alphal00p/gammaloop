# The inputs of `tests/external_space_element_checks.rs`

| file | content |
|---|---|
| `dots/B_gh_B/*.dot` | one graph, as `feynkit-group-graphs generate` writes it |
| `sm_one_loop_direct.json.gz` | the Standard Model of one family with its one-loop counterterms and the one-loop breaking as the direct method of subtraction uses it, packed with gzip (level 9, no time stamp) |

The settings are written by the test (`bmhv_direct`, option `A`). It runs with `--loop-momentum-rule on
--alias-loop-coefficients on`, and once more with `--external-space four-dimensional`.
