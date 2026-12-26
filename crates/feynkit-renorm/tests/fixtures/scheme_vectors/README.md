# Test vectors for the method of subtraction of a records file

A records file is written with one of two methods of subtraction, tagged or direct; its journal says which, in the
field `lorentz_scheme`. ONE set of journal variants with the outcome of each, read by the engine's reader of that field
(`feynkit_renorm::direct_completion::records_scheme`, test `tests/scheme_vectors.rs`) and by independent
checkers, so that two readings of one rule cannot diverge unseen. Plain ASCII text; no binary file.

`EXPECTED.tsv`: a header line `journal<TAB>expected`, then one line per vector: the journal's file name in this
directory, a TAB, and the outcome: `tagged`, `direct` or `SchemeUndeclared`. The records file of a vector is the
journal's name without `.journal` (it does not exist here: the method is read from the journal only).

The rule: the method of a records file is read from the FIRST line of its journal (`<records>.journal`) ONLY, the
bytes up to and including the first newline (LF). That line must end with its newline, be a JSON object, and be the
`begin` line (`"event": "begin"`). Without the field `lorentz_scheme` it is a tagged run; with `"lorentz_scheme":
"bmhv_direct"` a direct run. Everything else is `SchemeUndeclared`: no journal (also an old file of a build before the
journals, and a `.stopped.jsonl` archive), a 0-byte journal, a first line without its newline (torn, even when it is a
complete `begin` object), a first line that is not JSON or not an object or empty, a first line that is not `begin`
(a `begin` line further down does not count), and a `begin` line whose `lorentz_scheme` is any other value (`"bmhv"`,
`null`). Later lines are never read for the method.

Where two readers could part, the line is read as strict JSON (RFC 8259):

- **Length.** The reader reads at most 1 MiB (1048576 bytes) of the journal for the first line. A first line whose
  newline is within those bytes (the line with its LF at most 1048576 bytes) is read; a longer one has no newline
  within the limit and is `SchemeUndeclared` (torn).
- **CR LF.** A CR before the LF is JSON whitespace after the object: the line is read as without it.
- **Escapes.** Member names and string values are compared after JSON decoding: `"\u0062egin"` is `begin`,
  `"lorentz\u005fscheme"` is `lorentz_scheme`, `"bmhv\u005fdirect"` is `bmhv_direct`.
- **Repeated members.** An object that holds one member name twice (compared after decoding, at any depth, whatever
  the values) is refused: `SchemeUndeclared` (json-strict's rule; a reader that keeps the first or the last of two equal
  names would read `{"event":"started","event":"begin"}` two ways).
- **The old direct `begin`.** An early direct writer wrote the tagged `begin` line (no
  `lorentz_scheme`): it reads as TAGGED, whatever its later lines say (a `stopped` line with `void: true` included).
  This is a named limit: such a run with records is refused `SchemeContradiction` by its first
  record; such a run WITHOUT a record cannot be told from an empty tagged run.

| vector | form |
|---|---|
| `absent.jsonl.journal` | listed, NOT present: no journal |
| `direct_begin.jsonl.journal` | the direct writer's `begin` line |
| `direct_finished_run.jsonl.journal` | a direct run's whole journal (`begin`, `started`, `done`, `finished`) |
| `tagged_begin.jsonl.journal` | the tagged writer's `begin` line |
| `tagged_resumed_run.jsonl.journal` | a tagged run with `index_model`, resumed (a second `begin` line further down) |
| `zero_bytes.jsonl.journal` | 0 bytes |
| `torn_first_line.jsonl.journal` | a `begin` line cut mid-way, no newline |
| `begin_without_newline.jsonl.journal` | a complete tagged `begin` object without its newline |
| `unparseable_first_line.jsonl.journal` | a first line that is not JSON, a `begin` line after it |
| `empty_first_line.jsonl.journal` | an empty first line, a `begin` line after it |
| `first_line_not_begin.jsonl.journal` | a `started` line first, a `begin` line after it |
| `first_line_not_an_object.jsonl.journal` | `["begin"]` |
| `unknown_scheme_bmhv.jsonl.journal` | a `begin` line with `"lorentz_scheme": "bmhv"` |
| `unknown_scheme_null.jsonl.journal` | a `begin` line with `"lorentz_scheme": null` |
| `repeated_event_member.jsonl.journal` | `{"event":"started","event":"begin",...}` |
| `repeated_scheme_member.jsonl.journal` | a direct `begin` line with `lorentz_scheme` twice, both `bmhv_direct` |
| `repeated_member_escaped.jsonl.journal` | `lorentz_scheme` and `lorentz\u005fscheme` in one `begin` line |
| `repeated_nested_member.jsonl.journal` | a tagged `begin` line with a nested object `{"name":"a","name":"b"}` |
| `crlf_tagged_begin.jsonl.journal` | the tagged `begin` line ending CR LF |
| `crlf_direct_begin.jsonl.journal` | the direct `begin` line ending CR LF |
| `escaped_event.jsonl.journal` | a tagged `begin` line with `"event":"\u0062egin"` |
| `escaped_scheme.jsonl.journal` | a direct `begin` line with `"lorentz_scheme":"bmhv\u005fdirect"` |
| `escaped_scheme_name.jsonl.journal` | a direct `begin` line with the name `"lorentz\u005fscheme"` |
| `begin_line_at_limit.jsonl.journal` | a tagged `begin` line padded with spaces to 1048576 bytes with its LF |
| `begin_line_over_limit.jsonl.journal` | the same padded to 1048577 bytes with its LF |
| `old_direct_begin.jsonl.journal` | the `begin` line of the early direct writer (no `lorentz_scheme`) |
| `old_direct_void_run.jsonl.journal` | that `begin`, `started`, and the old direct writer's `stopped` with `void: true` |
