# Texts with two equal closed loops

Where a graph has two closed fermion loops of the same field, its text holds the same trace twice, and the names of the
summed indices of one loop could meet those of the other. The ten texts here have the form in which the program writes
such a graph. They belong to an invented model with a fermion, two vectors and a scalar.

| file | what |
|---|---|
| `triangles_1.txt` to `triangles_5.txt` | integrand from the Feynman rules, two triangles |
| `self_energies.txt` | the same, two self-energies |
| `boxes_1.txt`, `boxes_2.txt` | the same, two boxes |
| `node_1.txt`, `node_2.txt` | the numerator of a node of the forest, before the tensor reduction |

The tests `two_equal_*` in `src/uv/index_squares_tests.rs` read them and hold each value against the product of the two
loops, each reduced alone.

These texts guard a path on which no wrong value was ever seen. They are tests of the value, and not of the rule that
gives every sum a name of its own: with that rule switched off, and with the refusals behind it switched off too, every
value stays right. What the rule does is seen in the squares of the same module, and there in the printed lines and not
in a red test: without it the squares lose their value by a refusal, and none becomes wrong.
