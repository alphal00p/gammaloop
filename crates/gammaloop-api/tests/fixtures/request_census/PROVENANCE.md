# The rows of an earlier option of `renormalize`

`old_bmhv.jsonl`, `old_A.jsonl`, `old_C.jsonl`: the rows of the two one-loop graphs in the census of requests of the four graphs in
`../direct_replay/dots/B_gh_B`, written by the option `--census-file` that `renormalize` had before `gammaloop-request-census`, one
fresh process per setting:

    set global file S; import model M; import graphs tests/fixtures/direct_replay/dots/B_gh_B -p B_gh_B -i g;
    renormalize -p B_gh_B -i g --records R --loop-momentum-rule on --alias-loop-coefficients on
      --open-slot-threshold 5 --wall-limit 1800 --census-file C

with S the settings of `direct_c_replay.rs` (`census_settings_text`: `bmhv`, and `bmhv_direct` with the options A and C, max
split gammas 1000, RustRed, pole-part prescriptions) and M the model
`feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`. `gammaloop-request-census` writes the same rows
(`request_census_rows_equal_the_rows_of_the_deleted_option`); for the two graphs with two loops the
test asks only for the fields of the row and a greater depth.
