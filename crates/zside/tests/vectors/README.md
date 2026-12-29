# The records of the tests of `zside`

Made-up records at one loop. Each is the record that an earlier, unpublished build of the engine
(`05d5ec66daeebc010b611cad722f52fb9494cd76`, the `gammaloop_id` of the records) wrote with `gammaloop renormalize` with
the direct method of subtraction (option A), the reduction by rustred and a pole part for every element, for one graph
of the model `../../../feynkit-renorm/tests/fixtures/multiplet/sm1f_multiplet_exact_rank.json.gz`, after the numerator
of one or two of its vertices was replaced by hand. No physical result is in them. The JSON files are the engine's
lines, byte for byte.

| file | graph | what the changed numerators do |
|---|---|---|
| `record_zero.json` | `B_gh_B_E_Ebar-916b30fbf2e31d6b` | one vertex becomes a sum of three terms with an epsilon that is zero in four dimensions; six groups with a logarithm stay in the constant, and each is zero |
| `record_generations.json` | the same graph | the same, times the number of generations `N_g` |
| `record_rows.json` | the same graph | the same, times the sum of the row labels `lab(18,3)` and `lab(19,3)` |
| `record_momentum.json` | `gh_B_E_Ebar-c4d7cae4b1acb83a` | the same sum at a vertex whose value depends on a momentum |
| `record_zeta3.json` | `gh_B_E_Ebar-c4d7cae4b1acb83a` | the number `zeta(3)` as a factor; its three groups are not zero |
