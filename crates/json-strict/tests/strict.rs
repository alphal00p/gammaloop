//! The crate's tests.

use std::error::Error as _;
use std::ops::Range;

use json_strict::{Location, StrictKind, parse, parse_bytes, parse_located};
use serde_json::Value;

fn lax(text: &str) -> Result<Value, serde_json::Error> {
    serde_json::from_str(text)
}

/// Every number in document order: (as_u64, as_i64, the f64 bits if it is held as a float).
fn numbers(value: &Value, out: &mut Vec<(Option<u64>, Option<i64>, Option<u64>)>) {
    match value {
        Value::Number(n) => out.push((n.as_u64(), n.as_i64(), n.is_f64().then(|| n.as_f64().unwrap().to_bits()))),
        Value::Array(items) => items.iter().for_each(|v| numbers(v, out)),
        Value::Object(members) => members.values().for_each(|v| numbers(v, out)),
        _ => {}
    }
}

fn number_list(value: &Value) -> Vec<(Option<u64>, Option<i64>, Option<u64>)> {
    let mut out = Vec::new();
    numbers(value, &mut out);
    out
}

/// Every pointer of every value in `value`, the root `""` included.
fn all_pointers(value: &Value) -> Vec<String> {
    fn escape(token: &str) -> String {
        token.replace('~', "~0").replace('/', "~1")
    }
    fn walk(value: &Value, here: String, out: &mut Vec<String>) {
        match value {
            Value::Array(items) => {
                for (i, item) in items.iter().enumerate() {
                    walk(item, format!("{here}/{i}"), out);
                }
            }
            Value::Object(members) => {
                for (key, item) in members {
                    walk(item, format!("{here}/{}", escape(key)), out);
                }
            }
            _ => {}
        }
        out.push(here);
    }
    let mut out = Vec::new();
    walk(value, String::new(), &mut out);
    out
}

/// A valid text: all three entry points admit it and return serde_json's own value, number for number, and every
/// pointer of it is located so that `text[range]`, parsed alone, equals the value at that pointer.
fn admitted_as_serde_json_admits(text: &str) {
    let theirs = lax(text).unwrap_or_else(|e| panic!("serde_json refuses {text:?}: {e}"));
    let ours = parse(text).unwrap_or_else(|e| panic!("json-strict refuses {text:?}: {e}"));
    assert_eq!(ours, theirs, "{text:?}");
    assert_eq!(ours.to_string(), theirs.to_string(), "{text:?}");
    assert_eq!(number_list(&ours), number_list(&theirs), "{text:?}");

    let bytes_theirs: Value = serde_json::from_slice(text.as_bytes()).unwrap();
    let bytes_ours = parse_bytes(text.as_bytes()).unwrap();
    assert_eq!(bytes_ours, bytes_theirs, "{text:?}");
    assert_eq!(number_list(&bytes_ours), number_list(&bytes_theirs), "{text:?}");

    let pointers = all_pointers(&theirs);
    let refs: Vec<&str> = pointers.iter().map(String::as_str).collect();
    let ranges = spans_agree(text, &refs);
    offsets_are_positional(text, &refs, &ranges);
}

/// Checks the ranges of `parse_located` against `serde_json::Value::pointer` and returns them.
fn spans_agree(text: &str, pointers: &[&str]) -> Vec<Option<Range<usize>>> {
    let (value, ranges) = parse_located(text, pointers).unwrap_or_else(|e| panic!("refused {text:?}: {e}"));
    let plain = parse(text).unwrap();
    assert_eq!(value, plain, "{text:?}");
    assert_eq!(value.to_string(), plain.to_string(), "{text:?}");
    assert_eq!(number_list(&value), number_list(&plain), "{text:?}");
    assert_eq!(ranges.len(), pointers.len());
    for (pointer, range) in pointers.iter().zip(&ranges) {
        match (value.pointer(pointer), range) {
            (Some(expected), Some(range)) => {
                let token = &text[range.clone()];
                let alone = parse(token).unwrap_or_else(|e| panic!("{text:?} {pointer:?} -> {token:?}: {e}"));
                assert_eq!(&alone, expected, "{text:?} {pointer:?} -> {token:?}");
                assert_eq!(alone.to_string(), expected.to_string(), "{text:?} {pointer:?}");
                assert_eq!(number_list(&alone), number_list(expected), "{text:?} {pointer:?}");
                assert_eq!(token.trim_matches([' ', '\t', '\n', '\r']), token, "no whitespace in {token:?}");
            }
            (None, None) => {}
            (expected, range) => panic!("{text:?} {pointer:?}: value {expected:?}, range {range:?}"),
        }
    }
    ranges
}

/// An invalid text: refused as serde_json refuses it, by all three entry points, with serde_json's message.
fn refused_as_serde_json_refuses(text: &str) {
    let theirs = lax(text).expect_err(text);
    let ours = parse(text).expect_err(text);
    assert_eq!(ours.kind(), StrictKind::Syntax, "{text:?}: {ours}");
    assert_eq!(ours.name(), "not_json");
    assert_eq!(ours.path(), None);
    assert_eq!(ours.to_string(), format!("not_json: {theirs}"), "{text:?}");
    if theirs.line() > 0 {
        assert_eq!(ours.location(), Some(Location { line: theirs.line(), column: theirs.column() }));
    }
    assert!(ours.source().is_some(), "a syntax refusal keeps serde_json's error as its source");

    let bytes_theirs = serde_json::from_slice::<Value>(text.as_bytes()).expect_err(text);
    let bytes_ours = parse_bytes(text.as_bytes()).expect_err(text);
    assert_eq!(bytes_ours.to_string(), format!("not_json: {bytes_theirs}"), "{text:?}");

    let located = parse_located(text, &["", "/a"]).expect_err(text);
    assert_eq!(located.to_string(), ours.to_string(), "{text:?}");
    assert_eq!(located.location(), ours.location(), "{text:?}");
}

// ---------------------------------------------------------------------------------------------------------------
// A repeated member, at depth 0 and at depth 3 and elsewhere: refused with its path.

#[track_caller]
fn repeated(text: &str, path: &str, member: &str) {
    for refusal in [
        parse(text).expect_err(text),
        parse_bytes(text.as_bytes()).expect_err(text),
        parse_located(text, &["", path]).expect_err(text),
    ] {
        assert_eq!(refusal.kind(), StrictKind::RepeatedMember, "{text:?}: {refusal}");
        assert_eq!(refusal.name(), "duplicate_member");
        assert_eq!(refusal.path(), Some(path), "{text:?}");
        assert_eq!(refusal.member(), Some(member), "{text:?}");
        let location = refusal.location().expect("serde_json's position");
        assert_eq!(
            refusal.to_string(),
            format!(
                "duplicate_member at {path:?}: the member {member:?} occurs twice in one object at line {} column {}",
                location.line, location.column
            )
        );
        assert!(refusal.source().is_none());
    }
    // ... while serde_json admits it, keeping the LAST value: the plant bites.
    if let Ok(lax_value) = lax(text) {
        assert!(lax_value.pointer(path).is_some(), "{text:?}");
    }
}

#[test]
fn a_repeated_member_at_depth_0_is_refused_with_its_path() {
    repeated(r#"{"a":1,"a":2}"#, "/a", "a");
    repeated(r#"{"a":1,"b":2,"a":1}"#, "/a", "a"); // equal values: refused all the same
    repeated("{\n  \"x\": 1,\n  \"x\": {\"y\": 2}\n}", "/x", "x");
}

#[test]
fn a_repeated_member_at_depth_3_is_refused_with_its_path() {
    repeated(r#"{"p":{"q":{"r":{"k":1,"k":2}}}}"#, "/p/q/r/k", "k");
    repeated(r#"{"p":{"q":{"r":{"ok":[1,2],"k":"x","k":"y"}},"s":0}}"#, "/p/q/r/k", "k");
    // through arrays: objects inside arrays inside objects
    repeated(r#"{"l":[0,{"m":[{},{"k":1,"k":1}]}]}"#, "/l/1/m/1/k", "k");
    repeated(r#"[[[{"z":null,"z":null}]]]"#, "/0/0/0/z", "z");
}

#[test]
fn the_located_line_of_a_repeated_member_is_the_line_of_its_second_name() {
    let text = "{\n\"a\": 1,\n\"b\": [\n1,\n2],\n\"a\": 2\n}";
    let refusal = parse(text).unwrap_err();
    assert_eq!((refusal.kind(), refusal.path(), refusal.member()), (StrictKind::RepeatedMember, Some("/a"), Some("a")));
    assert_eq!(refusal.location().unwrap().line, 6);
    let located = parse_located(text, &["/b"]).unwrap_err();
    assert_eq!((located.kind(), located.path(), located.member()), (StrictKind::RepeatedMember, Some("/a"), Some("a")));
    assert_eq!(located.location(), refusal.location());
}

#[test]
fn unit_cases_of_the_order() {
    // empty object, alone and nested
    admitted_as_serde_json_admits("{}");
    admitted_as_serde_json_admits(r#"{"a":{},"b":[{}]}"#);
    // the empty name twice: refused; its pointer is "/"
    repeated(r#"{"":1,"":2}"#, "/", "");
    repeated(r#"{"o":{"":1,"":2}}"#, "/o/", "");
    // the same name at different depths: admitted
    admitted_as_serde_json_admits(r#"{"a":{"a":{"a":1}},"b":[{"a":1},{"a":2}]}"#);
    // an escaped name equal to a plain one: refused (serde_json unescapes both to the same name)
    repeated(r#"{"a":1,"\u0061":2}"#, "/a", "a");
    repeated(r#"{"\u00e9":1,"é":2}"#, "/é", "é");
    repeated(r#"{"~/":1,"~\/":2}"#, "/~0~1", "~/");
    // two different names that only look alike are two names
    admitted_as_serde_json_admits(r#"{"a":1,"A":2,"a ":3," a":4}"#);
}

#[test]
fn a_repeated_member_is_refused_when_its_name_is_read_before_its_value() {
    // The value after the repeated name is broken or missing; the repeated name is still what is refused.
    for text in [r#"{"a":1,"a":"#, r#"{"a":1,"a":[1,}"#, r#"{"a":1,"a""#, r#"{"a":1,"a":tru"#] {
        let refusal = parse(text).unwrap_err();
        assert_eq!((refusal.kind(), refusal.path()), (StrictKind::RepeatedMember, Some("/a")), "{text:?}");
    }
}

#[test]
fn a_jsonl_reader_parses_each_line_and_names_the_line() {
    let lines = "{\"k\":[1,2],\"v\":\"x\"}\n{\"k\":[1,3],\"v\":\"y\",\"v\":\"z\"}\n{\"k\":[2,1]}\n";
    let refused: Vec<(usize, &'static str, Option<String>)> = lines
        .lines()
        .enumerate()
        .filter_map(|(i, line)| parse(line).err().map(|e| (i + 1, e.name(), e.path().map(str::to_owned))))
        .collect();
    assert_eq!(refused, vec![(2, "duplicate_member", Some("/v".to_owned()))]);
}

// ---------------------------------------------------------------------------------------------------------------
// A non-finite number.

#[test]
fn a_non_finite_number_is_refused_and_the_test_names_what_refused_it() {
    // With this build's serde_json features (float_roundtrip, no arbitrary_precision) serde_json itself refuses
    // these numbers; with arbitrary_precision it would admit them and the crate's own check refuses them.
    let serde_json_admits = lax("1e400").is_ok();
    let huge_integer = format!("1{}", "0".repeat(400));
    let cases = [
        ("1e400".to_owned(), ""),
        ("-1e400".to_owned(), ""),
        ("[0, 1E+400]".to_owned(), "/1"),
        (r#"{"x": {"y": -2e999}}"#.to_owned(), "/x/y"),
        (format!(r#"{{"big": {huge_integer}}}"#), "/big"),
    ];
    for (text, path) in &cases {
        for refusal in [
            parse(text).unwrap_err(),
            parse_bytes(text.as_bytes()).unwrap_err(),
            parse_located(text, &[*path]).unwrap_err(),
        ] {
            if serde_json_admits {
                assert_eq!(refusal.kind(), StrictKind::NonFinite, "{text}: {refusal}");
                assert_eq!(refusal.path(), Some(*path));
                println!("REFUSED BY json-strict's own check: {text:.40} -> {refusal}");
            } else {
                assert_eq!(refusal.kind(), StrictKind::Syntax, "{text}: {refusal}");
                assert!(refusal.to_string().contains("number out of range"), "{refusal}");
                assert_eq!(refusal.to_string(), format!("not_json: {}", lax(text).unwrap_err()));
                println!("REFUSED BY serde_json: {text:.40} -> {refusal}");
            }
        }
    }
    println!(
        "this build: serde_json {} 1e400",
        if serde_json_admits { "ADMITS (arbitrary_precision)" } else { "refuses" }
    );
    // The largest finite numbers and the underflows are admitted, as serde_json admits them.
    for text in ["1.7976931348623157e308", "-1.7976931348623157e308", "1e308", "1e-400", "-1e-400", "4.9e-324"] {
        admitted_as_serde_json_admits(text);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Everything serde_json refuses, still refused, with serde_json's own message.

#[test]
fn everything_serde_json_refuses_is_still_refused() {
    let deep_open = "[".repeat(200);
    let deep = format!("{}{}", "[".repeat(200), "]".repeat(200));
    let texts: Vec<String> = [
        "", " ", "\n", "{", "}", "[", "]", "[1,]", "[,1]", r#"{"a":1,}"#, r#"{"a" 1}"#, r#"{"a":}"#, "{a:1}",
        "{'a':1}", "[1 2]", "01", "-01", "1.", ".5", "-", "+1", "1e", "1e+", "0x10", "NaN", "Infinity", "-Infinity",
        "nul", "tru", "fals", "True", "\"abc", r#""\x""#, r#""\u12""#, r#""\ud800""#, r#""\udc00""#,
        r#""\ud800\u0041""#, "\"a\u{1}b\"", "\"tab\tin\"", r#"{"a":1}x"#, "1 2", r#"{"a":1}{"b":2}"#, "[1]]",
        "\u{feff}{}", r#"{1:2}"#, r#"{"a":[1,{"b":}]}"#,
        "/* c */ 1", "1 // c",
    ]
    .iter()
    .map(|s| s.to_string())
    .chain([deep_open, deep])
    .collect();
    for text in &texts {
        refused_as_serde_json_refuses(text);
    }
    // Out of range: serde_json refuses these with this build's features; with arbitrary_precision it admits them and
    // the crate refuses them as non-finite numbers. lax() is the oracle.
    for (text, path) in [(r#"{"a":1e400}"#, "/a"), ("[1e400]", "/0"), ("1.7976931348623159e308", "")] {
        out_of_range(text, path);
    }
    // invalid UTF-8 (only parse_bytes can be given it)
    for bytes in [&b"\"\xff\""[..], &b"{\"a\xc3\":1}"[..], &b"[\"\xed\xa0\x80\"]"[..]] {
        let theirs = serde_json::from_slice::<Value>(bytes).unwrap_err();
        let ours = parse_bytes(bytes).unwrap_err();
        assert_eq!((ours.kind(), ours.to_string()), (StrictKind::Syntax, format!("not_json: {theirs}")));
    }
}

#[test]
fn nesting_is_limited_where_serde_json_limits_it() {
    for depth in [1usize, 64, 127, 128, 129, 1000] {
        let text = format!("{}{}", "[".repeat(depth), "]".repeat(depth));
        match lax(&text) {
            Ok(_) => admitted_as_serde_json_admits(&text),
            Err(_) => refused_as_serde_json_refuses(&text),
        }
        let objects = format!("{}1{}", r#"{"a":"#.repeat(depth), "}".repeat(depth));
        match lax(&objects) {
            Ok(_) => admitted_as_serde_json_admits(&objects),
            Err(_) => refused_as_serde_json_refuses(&objects),
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// A valid document parses to the same serde_json::Value as serde_json::from_str.

#[test]
fn numbers_at_their_round_trip_edges_equal_serde_json() {
    for text in [
        "0", "-0", "0.0", "-0.0", "1", "-1", "0.1", "0.30000000000000004", "3.141592653589793", "1E2", "1e+2", "1e-2",
        "-1.5e-10", "9007199254740992", "9007199254740993", "-9007199254740993", "18446744073709551615",
        "18446744073709551616", "-9223372036854775808", "-9223372036854775809", "9223372036854775807",
        "9223372036854775808", "123456789012345678901234567890", "1.7976931348623157e308", "1.7976931348623158e308",
        "2.2250738585072014e-308", "2.2250738585072011e-308", "4.9406564584124654e-324", "5e-324",
        "2.4703282292062327e-324", "2.4703282292062328e-324", "1e-400", "0.000000000000000000000000000001",
        "100000000000000000000000000000000000000000.0", "1.00000000000000011102230246251565404236316680908203125",
        "1.000000000000000111022302462515654042363166809082031251", "8.98846567431158e307", "1e23", "8.589973e9",
        "[0.1,0.2,0.3,1e-7,1.5e300,-4.2e-200]",
    ] {
        admitted_as_serde_json_admits(text);
    }
}

#[test]
fn valid_documents_equal_serde_json() {
    for text in [
        "null", "true", "false", r#""""#, r#""s""#, "[]", "{}", " \t\r\n[ ] \n", r#"[null,true,false,"",[],{}]"#,
        r#"{"esc":"\"\\\/\b\f\n\r\t\u0000\u001f\u20ac","uni":"ключ é 😀","pair":"\ud83d\ude00"}"#,
        r#"{"\"quoted\"":1,"back\\slash":2,"new\nline":3,"":4,"~":5,"/":6}"#,
        r#"{"schema":2,"entries":{"(-2, 1)":{"re":"1/3","im":"0"},"(-1, 0)":{"re":"-7/2","im":"1"}}}"#,
        "{\r\n\t\"a\" \t:\r\n  -1.5e-3 ,\r\n\t\"b\":[ 1 , 2 ]\r\n}\r\n",
    ] {
        admitted_as_serde_json_admits(text);
    }
}

#[test]
fn a_generated_document_equals_serde_json_compact_and_pretty() {
    let mut members = serde_json::Map::new();
    for i in 0..400u64 {
        let f = (i as f64) * 0.1 - 7.25;
        let entry = serde_json::json!({
            "i": i, "neg": -(i as i64), "f": f, "tiny": f * 1e-300, "big": f * 1e300,
            "s": format!("v{i}\"\\/\u{7}é"), "list": [i, f, null, true, [i % 3, {"k": i}]],
        });
        members.insert(format!("key {i} ~/ \u{263a}"), entry);
    }
    let document = Value::Object(members);
    admitted_as_serde_json_admits(&document.to_string());
    admitted_as_serde_json_admits(&serde_json::to_string_pretty(&document).unwrap());
}

// ---------------------------------------------------------------------------------------------------------------
// parse_located (the list). Every case also checks, for EVERY pointer of its document, that text[range] parsed
// alone equals the value at that pointer.

#[track_caller]
fn located(text: &str, pointer: &str, token: Option<&str>) {
    let ranges = spans_agree(text, &[pointer]);
    assert_eq!(ranges[0].as_ref().map(|r| &text[r.clone()]), token, "{text:?} {pointer:?}");
    admitted_as_serde_json_admits(text);
}

#[test]
fn span_an_escaped_member_name() {
    // the case of the last escape
    located(r#"{"note\"seconds": 12.5, "b": 1}"#, r#"/note"seconds"#, Some("12.5"));
    located(r#"{"a\\b":"x","a\u002fb":[1]}"#, "/a\\b", Some(r#""x""#));
    located(r#"{"a\\b":"x","a\u002fb":[1]}"#, "/a~1b", Some("[1]"));
}

#[test]
fn span_a_nested_member_and_an_array_index() {
    let text = r#"{"build": {"fields": [1, {"k": "v\"w"}, [true, null]], "exact_reduction": {"seconds": 3.25, "steps": 7}}}"#;
    located(text, "/build/fields/0", Some("1"));
    located(text, "/build/fields/1/k", Some(r#""v\"w""#));
    located(text, "/build/fields/1", Some(r#"{"k": "v\"w"}"#));
    located(text, "/build/fields/2/0", Some("true"));
    located(text, "/build/fields/2/1", Some("null"));
    located(text, "/build/fields/2", Some("[true, null]"));
    located(text, "/build/exact_reduction/seconds", Some("3.25"));
    located(text, "/build/exact_reduction/steps", Some("7"));
    located(text, "", Some(text));
    let three = spans_agree(text, &["/build/exact_reduction/seconds", "/build/fields/1/k", "/nope"]);
    assert_eq!(three.iter().filter(|r| r.is_some()).count(), 2);
}

#[test]
fn span_an_absent_member_gives_none() {
    let text = r#"{"build": {"fields": [1, {"k": "v"}]}, "0": "zero"}"#;
    for pointer in [
        "/missing", "/build/missing", "/build/fields/9", "/build/fields/01", "/build/fields/-", "/build/fields/+1",
        "/build/fields/0/x", "/build/fields/1/k/z", "build", "#/build", "/0/0",
    ] {
        located(text, pointer, None);
    }
    // an object member whose name is digits is a member, not an index
    located(text, "/0", Some(r#""zero""#));
}

#[test]
fn span_pointers_with_tilde_0_and_tilde_1() {
    let text = r#"{"a/b": 1, "m~n": 2, "~1": 3, "": {"": 4}, "~0/~1": [5]}"#;
    located(text, "/a~1b", Some("1"));
    located(text, "/m~0n", Some("2"));
    located(text, "/~01", Some("3"));
    located(text, "/", Some(r#"{"": 4}"#));
    located(text, "//", Some("4"));
    located(text, "/~00~1~01/0", Some("5"));
}

#[test]
fn span_values_of_every_kind_and_whitespace() {
    located("{\r\n\t\"a\" \t:\r\n  -1.5e-3 ,\r\n\t\"b\":[ 1 , 2 ]\r\n}\r\n", "/a", Some("-1.5e-3"));
    located("{\r\n\t\"a\" \t:\r\n  -1.5e-3 ,\r\n\t\"b\":[ 1 , 2 ]\r\n}\r\n", "/b/1", Some("2"));
    located("{\r\n\t\"a\" \t:\r\n  -1.5e-3 ,\r\n\t\"b\":[ 1 , 2 ]\r\n}\r\n", "/b", Some("[ 1 , 2 ]"));
    located(r#"{"o": {}, "a": [], "s": "", "t": true, "f": false, "n": null}"#, "/o", Some("{}"));
    located(r#"{"o": {}, "a": [], "s": "", "t": true, "f": false, "n": null}"#, "/a", Some("[]"));
    located(r#"{"o": {}, "a": [], "s": "", "t": true, "f": false, "n": null}"#, "/s", Some(r#""""#));
    located(r#"{"o": {}, "a": [], "s": "", "t": true, "f": false, "n": null}"#, "/f", Some("false"));
    located(r#"{"ключ": "значение", "emoji": "😀", "esc": "\ud83d\ude00"}"#, "/ключ", Some(r#""значение""#));
    located(r#"{"ключ": "значение", "emoji": "😀", "esc": "\ud83d\ude00"}"#, "/esc", Some(r#""\ud83d\ude00""#));
}

#[test]
fn span_numbers_at_the_end_of_the_text_and_before_a_closing_bracket() {
    located("42", "", Some("42"));
    located("  42  ", "", Some("42"));
    located("-0", "", Some("-0"));
    located("1e5\n", "", Some("1e5"));
    located("[1]", "/0", Some("1"));
    located("[1,2]", "/1", Some("2"));
    located("[1 , 2 ]", "/1", Some("2"));
    located(r#"{"n":7}"#, "/n", Some("7"));
    located(r#"{"n":7 }"#, "/n", Some("7"));
    located(r#"{"n":-7.25e-3}"#, "/n", Some("-7.25e-3"));
    located("[[1],[2,[3]]]", "/1/1/0", Some("3"));
    located(r#""s""#, "", Some(r#""s""#));
    located(r#"{"x":18446744073709551616}"#, "/x", Some("18446744073709551616"));
}

#[test]
fn span_a_duplicate_member_refuses_before_any_range() {
    let refusal = parse_located(r#"{"a":1,"b":{"c":2,"c":3}}"#, &["/a", "/b"]).unwrap_err();
    assert_eq!((refusal.kind(), refusal.path()), (StrictKind::RepeatedMember, Some("/b/c")));
}

#[test]
fn span_a_build_report_shape_masked_by_its_span() {
    // Check build fields at known spans and mask /exact_reduction/seconds by its span.
    let text = "{\n  \"build\": {\"commit\": \"a1666645a5\", \"profile\": \"dev-optim\"},\n  \"exact_reduction\": {\"seconds\": 1234.5678, \"terms\": 17},\n  \"result\": [1, 2]\n}\n";
    let pointers = ["/build/commit", "/build/profile", "/exact_reduction/seconds"];
    let ranges = spans_agree(text, &pointers);
    let seconds = ranges[2].clone().unwrap();
    assert_eq!(&text[seconds.clone()], "1234.5678");
    let masked = format!("{}0{}", &text[..seconds.start], &text[seconds.end..]);
    let masked_value = parse(&masked).unwrap();
    assert_eq!(masked_value.pointer("/exact_reduction/seconds"), Some(&serde_json::json!(0)));
    assert_eq!(masked_value.pointer("/exact_reduction/terms"), Some(&serde_json::json!(17)));
}

// ---------------------------------------------------------------------------------------------------------------
// The call shape: a typed refusal with a public kind; a caller keeps its own refusal name by mapping.

#[test]
fn each_kind_has_its_display_text_and_kind_value() {
    assert_eq!(
        [StrictKind::Syntax.name(), StrictKind::RepeatedMember.name(), StrictKind::NonFinite.name()],
        ["not_json", "duplicate_member", "non_finite_number"]
    );
    assert_eq!(StrictKind::RepeatedMember.to_string(), "duplicate_member");

    let syntax = parse("{\"a\": }").unwrap_err();
    assert_eq!(syntax.kind(), StrictKind::Syntax);
    assert_eq!(syntax.to_string(), "not_json: expected value at line 1 column 7");
    assert_eq!(syntax.location(), Some(Location { line: 1, column: 7 }));

    let repeated = parse(r#"{"a":1,"a":2}"#).unwrap_err();
    assert_eq!(repeated.kind(), StrictKind::RepeatedMember);
    let Location { line, column } = repeated.location().unwrap();
    assert_eq!(line, 1);
    assert!((10..=11).contains(&column), "column {column}: at the second name");
    assert_eq!(
        repeated.to_string(),
        format!("duplicate_member at \"/a\": the member \"a\" occurs twice in one object at line 1 column {column}")
    );
    // The non-finite kind's Display is checked in the unit tests of src/lib.rs (with this build's serde_json no
    // text reaches it; see a_non_finite_number_is_refused_and_the_test_names_what_refused_it).

    // The refusal is a std::error::Error.
    let boxed: Box<dyn std::error::Error> = Box::new(repeated);
    assert!(boxed.to_string().starts_with("duplicate_member at \"/a\""));
}

#[test]
fn a_caller_keeps_its_own_refusal_name_by_mapping() {
    // The readers of class records and of the coupling-running rules map serde_json's error this way.
    let class_record = parse(r#"{"class":"c1","graphs":[{"id":3,"id":4}]}"#)
        .map_err(|e| format!("MalformedClassRecord: not JSON: {e}"))
        .unwrap_err();
    assert!(class_record.starts_with("MalformedClassRecord: not JSON: duplicate_member at \"/graphs/0/id\""));

    let producer = parse_bytes(b"{\"store\": ")
        .map_err(|e| format!("LowerProducerUnreadable: the lower store's producer report is not JSON: {e}"))
        .unwrap_err();
    assert!(producer.starts_with("LowerProducerUnreadable: the lower store's producer report is not JSON: not_json: "));
    assert!(producer.contains("EOF while parsing a value"), "{producer}");

    // Admitted texts pass through unchanged.
    assert_eq!(parse("{\"ok\": 1}").map_err(|e| format!("MalformedClassRecord: not JSON: {e}")), Ok(serde_json::json!({"ok": 1})));
}

// ---------------------------------------------------------------------------------------------------------------
//
// Inputs that must hold JSON escapes. The tests below assert the raw bytes of their own input.

const ESCAPED_REPEAT: &str = r#"{"a":"\u00e9","b":"\u00e9"}"#;
const SURROGATE_FIRST: &str = r#"{"\ud83d\ude00":1,"😀":2}"#;
const SURROGATE_SECOND: &str = r#"{"😀":1,"\ud83d\ude00":2}"#;
const SURROGATE_BOTH: &str = r#"{"\ud83d\ude00":1,"\ud83d\ude00":2}"#;

/// The escape `\u` + `hex` as six bytes, built from parts.
fn escape(hex: &str) -> String {
    format!("{}u{hex}", '\\')
}

/// Out of range: when serde_json refuses it (this build's features) it is refused as serde_json refuses it; when
/// serde_json admits it (arbitrary_precision) the crate refuses it as a non-finite number at `path`. lax() is the oracle.
#[track_caller]
fn out_of_range(text: &str, path: &str) {
    if lax(text).is_err() {
        refused_as_serde_json_refuses(text);
        println!("OUT OF RANGE, REFUSED BY serde_json: {text}");
        return;
    }
    for refusal in [
        parse(text).unwrap_err(),
        parse_bytes(text.as_bytes()).unwrap_err(),
        parse_located(text, &["", path]).unwrap_err(),
    ] {
        assert_eq!((refusal.kind(), refusal.path()), (StrictKind::NonFinite, Some(path)), "{text}: {refusal}");
        assert_eq!(refusal.name(), "non_finite_number");
        println!("OUT OF RANGE, REFUSED BY json-strict's own check: {text} -> {refusal}");
    }
}

/// Every located value lies strictly inside its parent's range, and siblings neither overlap nor touch.
fn offsets_are_positional(text: &str, pointers: &[&str], ranges: &[Option<Range<usize>>]) {
    use std::collections::BTreeMap;
    let located: BTreeMap<&str, Range<usize>> =
        pointers.iter().zip(ranges).filter_map(|(p, r)| r.clone().map(|r| (*p, r))).collect();
    let mut children: BTreeMap<&str, Vec<Range<usize>>> = BTreeMap::new();
    for (pointer, range) in &located {
        let Some(cut) = pointer.rfind('/') else { continue };
        let parent = &pointer[..cut];
        let outer = located.get(parent).unwrap_or_else(|| panic!("{text:?}: no range for the parent of {pointer:?}"));
        assert!(
            outer.start < range.start && range.end < outer.end,
            "{text:?}: {pointer:?} {range:?} is not inside {parent:?} {outer:?}"
        );
        children.entry(parent).or_default().push(range.clone());
    }
    for (parent, mut siblings) in children {
        siblings.sort_by_key(|r| r.start);
        for pair in siblings.windows(2) {
            assert!(pair[0].end < pair[1].start, "{text:?}: siblings under {parent:?} overlap or touch: {pair:?}");
        }
    }
}

#[test]
fn span_offsets_are_pinned_where_values_repeat() {
    // ESCAPED_REPEAT holds two six-byte escapes, not the decoded character (which would move the pins).
    assert_eq!(ESCAPED_REPEAT.matches(escape("00e9").as_str()).count(), 2);
    assert!(ESCAPED_REPEAT.is_ascii());
    let cases: [(&str, &[(&str, Range<usize>)]); 6] = [
        (r#"{"a":1,"b":1}"#, &[("", 0..13), ("/a", 5..6), ("/b", 11..12)][..]),
        (r#"[1,1,1]"#, &[("", 0..7), ("/0", 1..2), ("/1", 3..4), ("/2", 5..6)][..]),
        (r#"{"x":{"k":"v"},"y":{"k":"v"}}"#, &[("/x", 5..14), ("/x/k", 10..13), ("/y", 19..28), ("/y/k", 24..27)][..]),
        (r#"[[1,1],[1,1]]"#, &[("/0", 1..6), ("/1", 7..12), ("/0/0", 2..3), ("/0/1", 4..5), ("/1/0", 8..9), ("/1/1", 10..11)][..]),
        (r#"{ "a" : true , "b" : true }"#, &[("/a", 8..12), ("/b", 21..25), ("", 0..27)][..]),
        (ESCAPED_REPEAT, &[("", 0..27), ("/a", 5..13), ("/b", 18..26)][..]),
    ];
    for (text, pins) in cases {
        let pointers: Vec<&str> = pins.iter().map(|(p, _)| *p).collect();
        let ranges = spans_agree(text, &pointers);
        for ((pointer, pinned), range) in pins.iter().zip(&ranges) {
            assert_eq!(range.as_ref(), Some(pinned), "{text:?} {pointer:?}");
        }
        admitted_as_serde_json_admits(text);
    }
}

#[test]
fn a_surrogate_pair_and_its_utf8_form_are_one_repeated_name() {
    let emoji = char::from_u32(0x1F600).unwrap();
    let (high, low) = (escape("d83d"), escape("de00"));
    for (text, escaped, plain) in [(SURROGATE_FIRST, 1, 1), (SURROGATE_SECOND, 1, 1), (SURROGATE_BOTH, 2, 0)] {
        // the raw bytes of the input hold the escapes themselves.
        assert_eq!(text.matches(high.as_str()).count(), escaped, "{text}");
        assert_eq!(text.matches(low.as_str()).count(), escaped, "{text}");
        assert_eq!(text.matches(emoji).count(), plain, "{text}");
        repeated(text, &format!("/{emoji}"), &emoji.to_string());
    }
}

/// serde_json reads an object whose first member is its number token as a number when `arbitrary_precision` is on, and
/// as an object otherwise (the raw-value token likewise under `raw_value`). lax() is the oracle. The range of such an
/// object is the whole object either way.
#[test]
fn token_objects_follow_serde_json_and_span_the_whole_object() {
    let docs = [
        r#"{"$serde_json::private::Number":"1"}"#,
        r#"{"$serde_json::private::RawValue":"1"}"#,
        r#"{"a":{"$serde_json::private::Number":"12"},"b":[{"$serde_json::private::RawValue":{"x":1}}]}"#,
        r#"{"t": {"$serde_json::private::Number":"12"} , "u": 3}"#,
        r#"[{"$serde_json::private::Number":"-7.5e-3"},{"$serde_json::private::Number":"7"}]"#,
    ];
    for text in docs {
        match lax(text) {
            Ok(value) => {
                admitted_as_serde_json_admits(text);
                println!("TOKEN OBJECT admitted by both: {text} -> {value}");
            }
            Err(e) => {
                assert!(parse(text).is_err(), "{text}: serde_json refuses it ({e}) but json-strict admits it");
                println!("TOKEN OBJECT refused by both: {text} ({e})");
            }
        }
    }
    let text = r#"{"t": {"$serde_json::private::Number":"12"} , "u": 3}"#;
    assert_eq!(spans_agree(text, &["/t", "/u", ""]), vec![Some(6..43), Some(51..52), Some(0..53)]);
    assert_eq!(&text[6..43], r#"{"$serde_json::private::Number":"12"}"#);
    let top = r#"{"$serde_json::private::Number":"1"}"#;
    assert_eq!(spans_agree(top, &[""]), vec![Some(0..top.len())]);
    let in_array = r#"[{"$serde_json::private::Number":"-7.5e-3"},{"$serde_json::private::Number":"7"}]"#;
    let ranges = spans_agree(in_array, &["/0", "/1"]);
    assert_eq!(&in_array[ranges[0].clone().unwrap()], r#"{"$serde_json::private::Number":"-7.5e-3"}"#);
    assert_eq!(&in_array[ranges[1].clone().unwrap()], r#"{"$serde_json::private::Number":"7"}"#);
}
