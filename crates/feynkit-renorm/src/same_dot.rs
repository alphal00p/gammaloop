//! Two DOT texts of one graph: the same bytes, or the same but for the order inside `num_interface` lists.
//!
//! The exporter writes the axes of a numerator (`feynkit_graph`'s `NumeratorInterface`) in the order in which the
//! process first met their indices: each index is a symbol, and symbols are sorted by their number. So a process that
//! did other work before writes the same graph with another order there. The id does not see it
//! ([`crate::group_graphs::canonical_dot`]). This comparison is sharper than the id: each list is held against the list
//! at the same place, entry by entry with their multiplicity, and every byte outside the lists must be equal.
//!
//! An axis without an index of its own is known by its place alone, and so are two equal entries: there the order has a
//! meaning. Such lists are counted if their order changed ([`Same::unnamed`]), and it is for the caller to refuse them.

use crate::group_graphs::dot::{escape, read_quoted_body};

/// The attribute as the exporter writes it, up to the opening quote; it is never the first of its statement.
const KEY: &str = ", num_interface=\"";

/// What two texts have in common that are the same but for the order inside lists.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Same {
    /// The lists of the text.
    pub lists: usize,
    /// Those with another order; 0: the texts are the same bytes.
    pub reordered: usize,
    /// Those with another order that have an entry without an index of its own, or one entry twice.
    pub unnamed: usize,
}

/// The list whose body begins at the start of `text`, after the opening quote, and the rest of the text after the
/// closing one. Only the exporter's own writing is read: a compact JSON list of strings, quoted for DOT.
fn list(text: &str) -> Result<(Vec<String>, &str), String> {
    let mut escaped = false;
    let end = text.bytes().position(|b| {
        let closing = b == b'"' && !escaped;
        escaped = b == b'\\' && !escaped;
        closing
    });
    let (body, rest) = end.map(|n| (&text[..n], &text[n + 1..])).ok_or("a num_interface without an end")?;
    let (json, _) = read_quoted_body(text);
    let entries: Vec<String> =
        serde_json::from_str(&json).map_err(|e| format!("a num_interface that is no list of texts ({e}): {body}"))?;
    if escape(&serde_json::to_string(&entries).map_err(|e| e.to_string())?) != body {
        return Err(format!("a num_interface in another writing: {body}"));
    }
    Ok((entries, rest))
}

/// Whether an entry names its axis itself: `representation(dimension,index)`, or for the lower index of a dualizable
/// representation the same inside one `dind(...)`. An open axis is written without the index.
fn has_index(entry: &str) -> bool {
    let lower = entry.split_once("::dind(").filter(|(head, _)| !head.contains('(')).and_then(|(_, e)| e.strip_suffix(')'));
    let Some((_, inside)) = lower.unwrap_or(entry).strip_suffix(')').and_then(|e| e.split_once('(')) else { return false };
    let (mut depth, mut commas, mut last) = (0_usize, 0, 0);
    for (at, c) in inside.char_indices() {
        match c {
            '(' | '{' | '[' => depth += 1,
            ')' | '}' | ']' => match depth.checked_sub(1) {
                Some(d) => depth = d,
                None => return false,
            },
            ',' if depth == 0 => (commas, last) = (commas + 1, at + 1),
            _ => {}
        }
    }
    depth == 0 && commas == 1 && !inside[last..].trim().is_empty()
}

/// Compares two texts.
///
/// # Errors
///
/// The first thing that differs beside the order inside a list, or a list that cannot be read, in either text.
pub fn compare(a: &str, b: &str) -> Result<Same, String> {
    let (mut a, mut b, mut same) = (a, b, Same::default());
    loop {
        let (at, bt) = (a.find(KEY), b.find(KEY));
        if a[..at.unwrap_or(a.len())] != b[..bt.unwrap_or(b.len())] {
            return Err("the texts differ outside the num_interface lists".into());
        }
        let (Some(at), Some(bt)) = (at, bt) else {
            // equal up to here; a list on one side only stands after the same text
            return if at == bt { Ok(same) } else { Err("a num_interface on one side only".into()) };
        };
        let ((mut x, rest_a), (mut y, rest_b)) = (list(&a[at + KEY.len()..])?, list(&b[bt + KEY.len()..])?);
        (a, b) = (rest_a, rest_b);
        same.lists += 1;
        if x != y {
            let named = x.iter().all(|e| has_index(e));
            x.sort_unstable();
            y.sort_unstable();
            if x != y {
                return Err(format!("the num_interface number {} has other entries: {x:?} and {y:?}", same.lists));
            }
            same.reordered += 1;
            same.unnamed += usize::from(!named || x.windows(2).any(|w| w[0] == w[1]));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const V: &str = "spenso::{spenso::representation,spenso::self_dual}::mink(UFO::{}::d,gammalooprs::{spenso::index}::hedge(3,1))";
    const W: &str = "spenso::{spenso::representation,spenso::self_dual}::bis(4,gammalooprs::{spenso::index}::hedge(18,1))";
    const OPEN: &str = "spenso::{spenso::representation,spenso::self_dual}::mink(UFO::{}::d)";

    const LOWER: &str = "spenso::{spenso::lower}::dind(spenso::{spenso::representation,spenso::dualizable}::cof(3,gammalooprs::{spenso::index}::hedge(10,1)))";
    const OPEN_LOWER: &str = "spenso::{spenso::lower}::dind(spenso::{spenso::representation,spenso::dualizable}::cof(3))";

    /// A graph with two vertices and a line, each with its list.
    fn text(lists: [&[&str]; 3]) -> String {
        let l = lists.map(|l| escape(&serde_json::to_string(l).unwrap()));
        format!(
            "digraph feynkit {{\n  v0 [id=0, num_interface=\"{}\", numerator=\"g(a,b)\"];\n  v1 [id=1, num_interface=\"{}\"];\n  \
             v0 -> v1 [id=0, num_interface=\"{}\", particle=\"E\"];\n}}\n",
            l[0], l[1], l[2]
        )
    }

    #[test]
    fn an_index_is_the_second_argument() {
        assert!(has_index(V) && has_index(W) && has_index(LOWER));
        for e in [OPEN, "mink(4,)", "mink(4", "mink", "", "f(a)b)", "f(a,b,c)", "f({a,b)", "f(a),g(b,c)"] {
            assert!(!has_index(e), "{e}");
        }
        // one wrapper around one slot, and no other
        for e in [OPEN_LOWER, "s::dind(f(a,b),c)", "s::dind(f(a,b),g(c,d))", "s::dind(s::dind(f(a,b)))", "s::dind(f(a,b)", "s::dind()", "s::uind(f(a,b))"] {
            assert!(!has_index(e), "{e}");
        }
        // an upper and a lower index at one place are two entries, and an open one of the two is unnamed
        let upper = LOWER.strip_prefix("spenso::{spenso::lower}::dind(").and_then(|e| e.strip_suffix(')')).unwrap();
        assert!(has_index(upper));
        assert!(compare(&text([&[LOWER, V], &[V], &[W]]), &text([&[V, upper], &[V], &[W]])).is_err());
        let same = |l: &str, unnamed| assert_eq!(compare(&text([&[l, V], &[V], &[W]]), &text([&[V, l], &[V], &[W]])), Ok(Same { lists: 3, reordered: 1, unnamed }));
        same(LOWER, 0);
        same(OPEN_LOWER, 1);
    }

    #[test]
    fn the_same_bytes_and_another_order() {
        let a = text([&[V, W], &[V], &[W, V]]);
        assert_eq!(compare(&a, &a), Ok(Same { lists: 3, reordered: 0, unnamed: 0 }));
        assert_eq!(compare(&a, &text([&[W, V], &[V], &[W, V]])), Ok(Same { lists: 3, reordered: 1, unnamed: 0 }));
        assert_eq!(compare(&a, &text([&[W, V], &[V], &[V, W]])), Ok(Same { lists: 3, reordered: 2, unnamed: 0 }));
        assert_eq!(compare("no list", "no list"), Ok(Same::default()));
        // an axis without an index, and an entry that stands twice: counted if the order changed, and only then
        let open = text([&[OPEN, V], &[V], &[W, V, V]]);
        assert_eq!(compare(&open, &open), Ok(Same { lists: 3, reordered: 0, unnamed: 0 }));
        assert_eq!(compare(&open, &text([&[V, OPEN], &[V], &[W, V, V]])), Ok(Same { lists: 3, reordered: 1, unnamed: 1 }));
        assert_eq!(compare(&open, &text([&[OPEN, V], &[V], &[V, W, V]])), Ok(Same { lists: 3, reordered: 1, unnamed: 1 }));
    }

    #[test]
    fn everything_else_is_a_difference() {
        let lists: [&[&str]; 3] = [&[V, W], &[V], &[W, V]];
        let a = text(lists);
        let other = V.replace("hedge(3,1)", "hedge(4,1)");
        for (what, b) in [
            ("an entry changed", text([&[other.as_str(), W], &[V], &[W, V]])),
            ("an entry removed", text([&[V], &[V], &[W, V]])),
            ("an entry added", text([&[V, W], &[V, W], &[W, V]])),
            ("an entry twice in the place of another", text([&[V, V], &[V], &[W, V]])),
            ("an entry moved to another vertex", text([&[W], &[V, V], &[W, V]])),
            ("an entry moved to the line", text([&[W], &[V], &[W, V, V]])),
            ("the lists of two vertices exchanged", text([&[V], &[V, W], &[W, V]])),
            ("a byte elsewhere", a.replace("g(a,b)", "g(b,a)")),
            ("a byte after the last list", a.replace("\"E\"", "\"F\"")),
            ("a byte at the end", format!("{a}\n")),
            ("a list left out", a.replacen(&format!(", num_interface=\"{}\"", escape(&serde_json::to_string(&[V]).unwrap())), "", 1)),
            ("a list in another writing", a.replacen("\\\",\\\"", "\\\", \\\"", 1)),
            ("no list", a.replacen("[\\\"", "{\\\"", 1)),
            ("an empty text for the list", a.replacen(&escape(&serde_json::to_string(&[V, W]).unwrap()), "", 1)),
            ("a list without an end", a[..a.rfind("\\\"]").unwrap()].to_owned()),
            ("an entry that is no text", a.replacen(&escape(&serde_json::to_string(&[V]).unwrap()), "[3]", 1)),
        ] {
            assert_ne!(a, b, "{what}: the plant is there");
            assert!(compare(&a, &b).is_err() && compare(&b, &a).is_err(), "{what}");
        }
        // a list that cannot be read is refused also if both sides have it
        let bad = a.replacen("[\\\"", "{\\\"", 1);
        assert!(compare(&bad, &bad).unwrap_err().contains("no list of texts"));
    }
}
