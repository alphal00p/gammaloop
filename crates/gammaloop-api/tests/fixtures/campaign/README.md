# The inputs of `tests/campaign.rs`

| file | content |
|---|---|
| `graphs.dot.gz` | the DOT texts of the seven graphs of `B Q Qbar` at one loop, one after the other, sorted by graph |
| `records.jsonl.gz` | the engine's records of these graphs, in the same order |
| `journals.jsonl.gz` | the journals of the seven runs, two or more lines for each graph |
| `sm_ng_n1.values.json` to `sm_ng_n4.values.json` | the parameters of the Standard Model with one to four generations, numbers drawn for the check |

The records are made up. In five of the seven graphs one vertex `gamma^mu` was replaced by hand by `gamma^mu` plus an
epsilon contracted with three gamma matrices, so that their poles hold a Levi-Civita tensor beside an open spinor line.
The DOT texts are those with the changed numerators. An earlier, unpublished build of the engine
(`20b81be5e8d63b9e88f111cf0db509b6e3cdc13e`) wrote the records with the direct method of subtraction (option A), one
graph in each run.

The model is that of `../class_sum_parts`. The `.gz` files are packed with gzip (level 9, no time stamp). The test
checks the sha256 of the unpacked bytes before it reads them.