# The graphs of `tests/campaign.rs` with retained groups

Three graphs of `gh_W L Lbar` at one loop: `graphs.dot.gz` (the DOT texts, one after the other), `records.jsonl.gz` and
`journals.jsonl.gz` (the engine's records and the journals of the three runs, in the same order).

The first record is made up: two vertices of its graph were replaced by hand, one of them by a sum of three terms with
an epsilon that is zero in four dimensions, so that six groups with a logarithm stay in its constant and each is zero.
The other two are the engine's records of the graphs as they are. The test gives the third one an element with marked
terms, written in the test itself. An earlier, unpublished build of the engine
(`05d5ec66daeebc010b611cad722f52fb9494cd76`) wrote the records with the direct method of subtraction (option A) and
four-dimensional external momenta.

Packed with gzip (level 9, no time stamp); the test checks the sha256 of the unpacked bytes before it reads them. The
model is that of `../class_sum_parts`, the parameters are those of `../campaign`.