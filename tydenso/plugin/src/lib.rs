//! Tydenso tensor construction, printing, inspection, and Idenso transforms.

use std::collections::HashSet;
use std::io::Cursor;
use std::sync::Once;

use symbolica_notation::IndexDisplay;

use ciborium::value::Value;
use idenso::color::ColorSimplifySettings;
use idenso::dirac::{
    BmhvSpaces, GammaChainOrdering, GammaOutput, GammaScheme, GammaSimplifySettings,
};
use idenso::epsilon::EpsilonConvention;
use idenso::tensor::{AlgebraContraction, AlgebraSettings, ContractSettings, SymbolicTensor};
use idenso::{Cookable, IndexTooling};
use spenso::network::tags::{self, SPENSO_TAG};
use spenso::portable_payload::{
    MATH_DISPLAY_ATTACHMENT_SCHEMA, MathDisplayDeclaration, MathDisplayDeclarations,
    NOTATION_ATTACHMENT_SCHEMA, NotationDeclarations, PortableRepresentationClass,
    REPRESENTATION_ATTACHMENT_SCHEMA, RepresentationDeclaration, RepresentationDeclarations,
    canonical_math_display_symbol_name, canonical_representation_name,
    register_math_display_symbol,
};
use spenso::shadowing::symbolica_utils::SpensoPrintSettings;
use spenso::structure::abstract_index::AbstractIndex;
use spenso::structure::partial::PartialStructure;
use spenso::structure::representation::{IndexPalette, IndexRow, LibraryRep, RepName};
use symbolica::atom::{
    Atom, AtomCore, AtomView, DefaultNamespace, NamespacedSymbol, Symbol, SymbolAttribute,
    SymbolBuilder,
};
use symbolica::printer::{ColorMode, Render};
use symbolica_typst_plugin::payload::{
    AttachmentSet, ParsedPayload, encode_atom_from_set, encode_atom_render_tree, parse_payload,
};
use wasm_minimal_protocol::*;

#[cfg(test)]
use spenso::portable_payload::REPRESENTATION_ATTACHMENT_VERSION;
#[cfg(test)]
use spenso::portable_payload::math_display_symbol_name;
#[cfg(test)]
use symbolica_typst_plugin::payload::{Attachment, AttachmentKey};

initiate_protocol!();

const DISPLAY_INDEX_VERSION: i64 = 1;
const DISPLAY_MATH_VERSION: i64 = 1;
const MAX_DISPLAY_INDEX_AST_BYTES: usize = 64 * 1024;
const MAX_DISPLAY_INDEX_DEPTH: usize = 16;
const MAX_DISPLAY_INDEX_NODES: usize = 64;

static INITIALIZE_TYDENSO: Once = Once::new();

fn initialize_tydenso() {
    #[cfg(target_arch = "wasm32")]
    symbolica::GLOBAL_SETTINGS
        .initialize_tracing
        .store(false, std::sync::atomic::Ordering::Relaxed);

    INITIALIZE_TYDENSO.call_once(idenso::representations::initialize);
}

getrandom_02::register_custom_getrandom!(tydenso_getrandom_v02);

fn tydenso_getrandom_v02(destination: &mut [u8]) -> Result<(), getrandom_02::Error> {
    let mut state = 0x517c_c1b7_2722_0a95u64 ^ destination.len() as u64;
    for byte in destination {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        *byte = (state >> 56) as u8;
    }
    Ok(())
}

#[cfg(all(target_arch = "wasm32", target_os = "unknown"))]
#[unsafe(no_mangle)]
unsafe extern "Rust" fn __getrandom_v03_custom(
    dest: *mut u8,
    len: usize,
) -> Result<(), getrandom::Error> {
    if dest.is_null() && len != 0 {
        return Err(getrandom::Error::new_custom(1));
    }
    let mut state = 0x9e37_79b9_7f4a_7c15u64 ^ len as u64;
    for index in 0..len {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        unsafe { dest.add(index).write((state >> 56) as u8) };
    }
    Ok(())
}

#[derive(Clone, Debug, Default)]
struct InputContext {
    /// Raw input attachments enforce the common fail-closed key invariant even
    /// when a known schema has two semantically equivalent CBOR encodings.
    all_input: AttachmentSet,
    /// Attachments not interpreted by this plugin. Known representation
    /// attachments are regenerated canonically and only for output references.
    passthrough: AttachmentSet,
    representations: RepresentationDeclarations,
    math_displays: MathDisplayDeclarations,
    notation: NotationDeclarations,
}

impl InputContext {
    fn merge_representation(
        &mut self,
        name: String,
        declaration: RepresentationDeclaration,
    ) -> Result<(), String> {
        self.representations
            .insert(name, declaration)
            .map(|_| ())
            .map_err(|error| error.to_string())
    }

    fn merge_math_display(&mut self, display: IndexDisplay, namespace: &str) -> Result<(), String> {
        let name = canonical_math_display_symbol_name(&display, namespace)
            .map_err(|error| error.to_string())?;
        let declaration =
            MathDisplayDeclaration::new(display).map_err(|error| error.to_string())?;
        self.math_displays
            .insert(name, declaration)
            .map(|_| ())
            .map_err(|error| error.to_string())
    }

    fn inspect_payload<'a>(
        &mut self,
        input: &'a [u8],
        label: &str,
    ) -> Result<ParsedPayload<'a>, String> {
        let parsed = parse_payload(input)
            .map_err(|error| format!("{label} must be Atom payload bytes: {error}"))?;

        let incoming = parsed.attachment_set();
        self.absorb_attachment_set(&incoming)?;
        Ok(parsed)
    }

    fn absorb_attachment_set(&mut self, incoming: &AttachmentSet) -> Result<(), String> {
        // Mutate a candidate so a malformed known declaration cannot leave a
        // partially absorbed multi-input context behind.
        let mut candidate = self.clone();
        candidate
            .all_input
            .merge(incoming)
            .map_err(|error| format!("could not merge Atom attachments: {error}"))?;
        candidate
            .representations
            .absorb_attachments(incoming)
            .map_err(|error| error.to_string())?;
        candidate
            .math_displays
            .absorb_attachments(incoming)
            .map_err(|error| error.to_string())?;

        candidate
            .notation
            .absorb_attachments(incoming)
            .map_err(|error| error.to_string())?;
        for attachment in incoming.iter() {
            if attachment.schema() != REPRESENTATION_ATTACHMENT_SCHEMA
                && attachment.schema() != MATH_DISPLAY_ATTACHMENT_SCHEMA
                && attachment.schema() != NOTATION_ATTACHMENT_SCHEMA
            {
                candidate
                    .passthrough
                    .insert(attachment.to_owned_attachment())
                    .map_err(|error| format!("could not merge Atom attachments: {error}"))?;
            }
        }
        *self = candidate;
        Ok(())
    }

    /// Check every declaration against the registries without installing any.
    ///
    /// A bad math-display declaration must not leave representation state
    /// behind when the complete input is rejected.
    fn preflight_registration(&self) -> Result<(), String> {
        initialize_tydenso();
        self.representations
            .preflight_registration()
            .map_err(|error| error.to_string())?;
        self.math_displays
            .preflight_registration()
            .map_err(|error| error.to_string())?;
        self.notation
            .preflight_registration()
            .map_err(|error| error.to_string())
    }

    /// Register every declaration only after every input has been inspected and
    /// merged. This must precede `Atom::import`, otherwise Symbolica can intern a
    /// representation head without its local callback.
    fn register_representations(&self) -> Result<(), String> {
        self.preflight_registration()?;
        self.representations
            .register_before_atom_import()
            .map_err(|error| error.to_string())?;
        self.math_displays
            .register_before_atom_import()
            .map_err(|error| error.to_string())?;
        self.notation
            .register_before_atom_import()
            .map_err(|error| error.to_string())
    }
}

fn import_payload(parsed: &ParsedPayload<'_>, label: &str) -> Result<Atom, String> {
    parsed
        .import_atom()
        .map_err(|error| format!("{label} must be Atom payload bytes: {error}"))
}

fn decode_atom_with_context(input: &[u8], label: &str) -> Result<(Atom, InputContext), String> {
    let mut context = InputContext::default();
    let parsed = context.inspect_payload(input, label)?;
    context.register_representations()?;
    let atom = import_payload(&parsed, label)?;
    Ok((atom, context))
}

fn decode_atom(input: &[u8], label: &str) -> Result<Atom, String> {
    decode_atom_with_context(input, label).map(|(atom, _)| atom)
}

/// Decode the single CBOR item which makes up the whole of `input`.
fn decode_cbor_exact(input: &[u8], label: &str) -> Result<Value, String> {
    let mut cursor = Cursor::new(input);
    let value = ciborium::from_reader::<Value, _>(&mut cursor)
        .map_err(|error| format!("{label} must be CBOR-encoded: {error}"))?;
    if cursor.position() != input.len() as u64 {
        return Err(format!("{label} has trailing bytes"));
    }
    Ok(value)
}

fn encode_cbor(value: Value) -> Result<Vec<u8>, String> {
    let mut output = Vec::new();
    ciborium::into_writer(&value, &mut output)
        .map_err(|error| format!("could not encode Tydenso data: {error}"))?;
    Ok(output)
}

fn output_attachments(atom: &Atom, context: &InputContext) -> Result<AttachmentSet, String> {
    let mut attachments = context.passthrough.clone();
    RepresentationDeclarations::referenced_by_atom(atom)
        .and_then(|declarations| declarations.append_attachments_to(&mut attachments))
        .map_err(|error| error.to_string())?;
    MathDisplayDeclarations::referenced_by_atom(atom)
        .and_then(|declarations| declarations.append_attachments_to(&mut attachments))
        .map_err(|error| error.to_string())?;
    NotationDeclarations::referenced_by_atom(atom)
        .and_then(|declarations| declarations.append_attachments_to(&mut attachments))
        .map_err(|error| error.to_string())?;
    Ok(attachments)
}

fn encode_atom_with_context(atom: &Atom, context: &InputContext) -> Result<Vec<u8>, String> {
    let attachments = output_attachments(atom, context)?;
    encode_atom_from_set(atom, &attachments)
        .map_err(|error| format!("could not encode Tydenso result: {error}"))
}

#[cfg(test)]
fn encode_atom(atom: &Atom) -> Result<Vec<u8>, String> {
    encode_atom_with_context(atom, &InputContext::default())
}

fn map_get<'a>(map: &'a [(Value, Value)], key: &str) -> Option<&'a Value> {
    map.iter().find_map(|(candidate, value)| match candidate {
        Value::Text(candidate) if candidate == key => Some(value),
        _ => None,
    })
}

fn map_text<'a>(map: &'a [(Value, Value)], key: &str) -> Result<&'a str, String> {
    match map_get(map, key) {
        Some(Value::Text(value)) => Ok(value),
        Some(other) => Err(format!("{key} must be text, got {other:?}")),
        None => Err(format!("missing {key}")),
    }
}

fn map_text_or<'a>(
    map: &'a [(Value, Value)],
    key: &str,
    default: &'a str,
) -> Result<&'a str, String> {
    match map_get(map, key) {
        Some(Value::Text(value)) => Ok(value),
        Some(other) => Err(format!("{key} must be text, got {other:?}")),
        None => Ok(default),
    }
}

fn map_array<'a>(map: &'a [(Value, Value)], key: &str) -> Result<&'a [Value], String> {
    match map_get(map, key) {
        Some(Value::Array(value)) => Ok(value),
        Some(other) => Err(format!("{key} must be an array, got {other:?}")),
        None => Err(format!("missing {key}")),
    }
}

fn map_bool(map: &[(Value, Value)], key: &str, default: bool) -> Result<bool, String> {
    match map_get(map, key) {
        Some(Value::Bool(value)) => Ok(*value),
        Some(other) => Err(format!("{key} must be bool, got {other:?}")),
        None => Ok(default),
    }
}

fn validate_symbol_tags(tags: &[String]) -> Result<(), String> {
    for (index, tag) in tags.iter().enumerate() {
        let Some((namespace, name)) = tag.rsplit_once("::") else {
            return Err(format!(
                "tags[{index}] must be a canonical namespaced tag such as \"model::positive\""
            ));
        };
        if namespace.split("::").any(str::is_empty) || name.is_empty() {
            return Err(format!(
                "tags[{index}] must be a canonical namespaced tag such as \"model::positive\""
            ));
        }
        if tags[..index].contains(tag) {
            return Err(format!("tags[{index}] duplicates {tag:?}"));
        }
    }
    Ok(())
}

fn map_symbol_tags(map: &[(Value, Value)]) -> Result<Vec<String>, String> {
    let Some(value) = map_get(map, "tags") else {
        return Ok(Vec::new());
    };
    let Value::Array(values) = value else {
        return Err(format!("tags must be an array, got {value:?}"));
    };
    let tags = values
        .iter()
        .enumerate()
        .map(|(index, value)| match value {
            Value::Text(value) => Ok(value.clone()),
            other => Err(format!("tags[{index}] must be text, got {other:?}")),
        })
        .collect::<Result<Vec<_>, _>>()?;
    validate_symbol_tags(&tags)?;
    Ok(tags)
}

fn value_map<'a>(value: &'a Value, label: &str) -> Result<&'a [(Value, Value)], String> {
    match value {
        Value::Map(map) => Ok(map),
        other => Err(format!("{label} must be a dictionary, got {other:?}")),
    }
}

fn text_key(key: &str) -> Value {
    Value::Text(key.to_owned())
}

fn cbor_map(entries: impl IntoIterator<Item = (&'static str, Value)>) -> Value {
    Value::Map(
        entries
            .into_iter()
            .map(|(key, value)| (text_key(key), value))
            .collect(),
    )
}

fn value_i64(value: &Value, label: &str) -> Result<i64, String> {
    match value {
        Value::Integer(value) => (*value)
            .try_into()
            .map_err(|_| format!("{label} is out of range")),
        other => Err(format!("{label} must be an integer, got {other:?}")),
    }
}

fn display_ast_child<'a>(
    slots: &'a [(Value, Value)],
    key: &str,
    args: &'a [Value],
    index: usize,
    head: &str,
) -> Result<&'a Value, String> {
    map_get(slots, key)
        .or_else(|| args.get(index))
        .ok_or_else(|| format!("manual index {head} missing {key}"))
}

fn index_display_sequence<'a>(
    values: impl IntoIterator<Item = &'a Value>,
    depth: usize,
    nodes: &mut usize,
) -> Result<IndexDisplay, String> {
    let displays = values
        .into_iter()
        .filter(|value| !matches!(value, Value::Text(text) if text.trim().is_empty()))
        .map(|value| index_display_from_ast(value, depth + 1, nodes))
        .collect::<Result<Vec<_>, _>>()?;

    match displays.len() {
        0 => Err("manual index display cannot be empty".to_owned()),
        1 => Ok(displays.into_iter().next().unwrap()),
        _ => Ok(IndexDisplay::Sequence(displays)),
    }
}

fn index_display_arguments(
    values: &[Value],
    depth: usize,
    nodes: &mut usize,
) -> Result<Vec<IndexDisplay>, String> {
    values
        .iter()
        .filter(|value| !matches!(value, Value::Null))
        .map(|value| index_display_from_ast(value, depth + 1, nodes))
        .collect()
}

fn index_display_math(
    head: &str,
    values: &[Value],
    depth: usize,
    nodes: &mut usize,
) -> Result<IndexDisplay, String> {
    IndexDisplay::math(head, index_display_arguments(values, depth, nodes)?)
        .map_err(|error| error.to_string())
}

fn index_display_from_ast(
    value: &Value,
    depth: usize,
    nodes: &mut usize,
) -> Result<IndexDisplay, String> {
    if depth > MAX_DISPLAY_INDEX_DEPTH {
        return Err(format!(
            "manual index display exceeds the maximum depth of {MAX_DISPLAY_INDEX_DEPTH}"
        ));
    }
    *nodes += 1;
    if *nodes > MAX_DISPLAY_INDEX_NODES {
        return Err(format!(
            "manual index display exceeds the maximum size of {MAX_DISPLAY_INDEX_NODES} nodes"
        ));
    }

    match value {
        Value::Integer(value) => {
            let value: i64 = (*value)
                .try_into()
                .map_err(|_| "manual index integer is out of range".to_owned())?;
            Ok(IndexDisplay::Number(value))
        }
        Value::Text(text) => {
            let text = text.trim();
            if let Ok(number) = text.parse::<i64>() {
                return Ok(IndexDisplay::Number(number));
            }
            IndexDisplay::symbol(text).map_err(|error| error.to_string())
        }
        Value::Array(values) => index_display_sequence(values, depth, nodes),
        Value::Map(map) => {
            let head = map_text(map, "head")?;
            let args = map_array(map, "args")?;
            let slots = value_map(
                map_get(map, "slots")
                    .ok_or_else(|| format!("manual index {head} missing slots"))?,
                "manual index slots",
            )?;

            match head {
                "attach" => {
                    for unsupported in ["tl", "tr", "bl", "br"] {
                        if map_get(slots, unsupported).is_some() {
                            return Err(format!(
                                "manual index attachment {unsupported} is not supported"
                            ));
                        }
                    }

                    let base = index_display_from_ast(
                        display_ast_child(slots, "base", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?;
                    let top = map_get(slots, "t")
                        .filter(|value| !matches!(value, Value::Null))
                        .map(|value| index_display_from_ast(value, depth + 1, nodes))
                        .transpose()?;
                    let bottom = map_get(slots, "b")
                        .filter(|value| !matches!(value, Value::Null))
                        .map(|value| index_display_from_ast(value, depth + 1, nodes))
                        .transpose()?;
                    if top.is_none() && bottom.is_none() {
                        Ok(base)
                    } else {
                        Ok(IndexDisplay::Attach {
                            base: Box::new(base),
                            top: top.map(Box::new),
                            bottom: bottom.map(Box::new),
                        })
                    }
                }
                "()" | "group" => IndexDisplay::math(
                    head,
                    vec![index_display_from_ast(
                        display_ast_child(slots, "expr", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?],
                )
                .map_err(|error| error.to_string()),
                "lr" => IndexDisplay::math(
                    "lr",
                    vec![index_display_from_ast(
                        display_ast_child(slots, "body", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?],
                )
                .map_err(|error| error.to_string()),
                "sequence" | "mul" => index_display_sequence(args, depth, nodes),
                "text" => {
                    let text = args
                        .first()
                        .and_then(|value| match value {
                            Value::Text(text) => Some(text.as_str()),
                            _ => None,
                        })
                        .ok_or_else(|| "display text must contain one string".to_owned())?;
                    IndexDisplay::text(text).map_err(|error| error.to_string())
                }
                "pow" => {
                    let base = index_display_from_ast(
                        display_ast_child(slots, "base", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?;
                    let exponent = index_display_from_ast(
                        display_ast_child(slots, "exp", args, 1, head)?,
                        depth + 1,
                        nodes,
                    )?;
                    IndexDisplay::math("pow", vec![base, exponent])
                        .map_err(|error| error.to_string())
                }
                "call" => {
                    let function = index_display_from_ast(
                        display_ast_child(slots, "fn", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?;
                    let body = display_ast_child(slots, "body", args, 1, head)?;
                    let mut arguments = vec![function];
                    let body = index_display_from_ast(body, depth + 1, nodes)?;
                    match body {
                        IndexDisplay::Math {
                            head,
                            arguments: body,
                        } if head == "arg" => arguments.extend(body),
                        value => arguments.push(value),
                    }
                    IndexDisplay::math("call", arguments).map_err(|error| error.to_string())
                }
                "op-call" => {
                    let operator = index_display_from_ast(
                        display_ast_child(slots, "op", args, 0, head)?,
                        depth + 1,
                        nodes,
                    )?;
                    let body = display_ast_child(slots, "args", args, 1, head)?;
                    let mut arguments = vec![operator];
                    let body = index_display_from_ast(body, depth + 1, nodes)?;
                    match body {
                        IndexDisplay::Math {
                            head,
                            arguments: body,
                        } if head == "arg" => arguments.extend(body),
                        value => arguments.push(value),
                    }
                    IndexDisplay::math("op-call", arguments).map_err(|error| error.to_string())
                }
                "mat" => {
                    let rows = args
                        .iter()
                        .map(|row| match row {
                            Value::Array(entries) => Ok(IndexDisplay::List(
                                index_display_arguments(entries, depth + 1, nodes)?,
                            )),
                            value => Ok(IndexDisplay::List(vec![index_display_from_ast(
                                value,
                                depth + 1,
                                nodes,
                            )?])),
                        })
                        .collect::<Result<Vec<_>, String>>()?;
                    IndexDisplay::math("mat", rows).map_err(|error| error.to_string())
                }
                "arg" | "add" | "sub" | "plus" | "neg" | "times" | "dot" | "factorial" | "frac"
                | "root" | "op" | "accent" | "underline" | "overline" | "underbrace"
                | "overbrace" | "underbracket" | "overbracket" | "underparen" | "overparen"
                | "undershell" | "overshell" | "cancel" | "vec" | "cases" | "class" | "mid"
                | "scripts" | "limits" | "stretch" => index_display_math(head, args, depth, nodes),
                "semantic-metadata" => index_display_from_ast(
                    args.first().ok_or_else(|| {
                        "manual index metadata missing visible content".to_owned()
                    })?,
                    depth + 1,
                    nodes,
                ),
                other => Err(format!(
                    "unsupported manual index display node {other:?}; use symbols, groups, sequences, or attachments"
                )),
            }
        }
        other => Err(format!(
            "unsupported manual index display value {other:?}; use Typst math content"
        )),
    }
}

fn index_ast_from_bytes(input: &[u8]) -> Result<Value, String> {
    if input.len() > MAX_DISPLAY_INDEX_AST_BYTES {
        return Err(format!(
            "manual index AST exceeds the {MAX_DISPLAY_INDEX_AST_BYTES}-byte limit"
        ));
    }
    decode_cbor_exact(input, "manual index AST")
}

fn index_display_from_bytes(input: &[u8]) -> Result<IndexDisplay, String> {
    let ast = index_ast_from_bytes(input)?;
    let mut nodes = 0;
    index_display_from_ast(&ast, 0, &mut nodes)
}

/// Recover an exact Atom carried by Symbolica semantic metadata at the root of
/// an index expression. This preserves symbol namespaces and identity without
/// evaluating any Typst source. Ordinary handwritten math has no such envelope
/// and continues through the restricted `IndexDisplay` parser.
fn semantic_atom_payload_bytes(value: &Value) -> Result<Option<&[u8]>, String> {
    let Value::Map(node) = value else {
        return Ok(None);
    };
    if map_text(node, "head").ok() != Some("semantic-metadata") {
        return Ok(None);
    }
    let Some(Value::Map(slots)) = map_get(node, "slots") else {
        return Ok(None);
    };
    let Some(Value::Map(payload)) = map_get(slots, "value") else {
        return Ok(None);
    };
    if map_get(payload, "protocol") != Some(&Value::Text("symbolica".to_owned())) {
        return Ok(None);
    }
    if map_text(payload, "kind")? != "atom" {
        return Ok(None);
    }
    let version = value_i64(
        map_get(payload, "version")
            .ok_or_else(|| "symbolica index metadata missing version".to_owned())?,
        "symbolica index metadata version",
    )?;
    if version != 1 {
        return Err(format!(
            "unsupported symbolica index metadata version {version}"
        ));
    }
    match map_get(payload, "atom") {
        Some(Value::Bytes(bytes)) => Ok(Some(bytes)),
        Some(other) => Err(format!(
            "symbolica index metadata atom must be bytes, got {other:?}"
        )),
        None => Err("symbolica index metadata missing atom".to_owned()),
    }
}

fn exact_atom_from_index_ast(value: &Value) -> Result<Option<Atom>, String> {
    semantic_atom_payload_bytes(value)?
        .map(|bytes| decode_atom(bytes, "symbolica index metadata"))
        .transpose()
}

#[cfg(test)]
fn display_index_symbol_name(display: &IndexDisplay) -> String {
    math_display_symbol_name(display).expect("a validated display has a deterministic name")
}

fn register_display_index(display: &IndexDisplay, namespace: &str) -> Result<Symbol, String> {
    register_math_display_symbol(display, namespace).map_err(|error| error.to_string())
}

fn display_ast_value(
    map: &[(Value, Value)],
    kind: &str,
    expected_version: i64,
) -> Result<Value, String> {
    let version = value_i64(
        map_get(map, "version").ok_or_else(|| format!("{kind} missing version"))?,
        &format!("{kind} version"),
    )?;
    if version != expected_version {
        return Err(format!("unsupported {kind} version {version}"));
    }
    let ast = match map_get(map, "ast") {
        Some(Value::Bytes(ast)) => ast,
        Some(other) => return Err(format!("{kind} AST must be bytes, got {other:?}")),
        None => return Err(format!("{kind} missing AST")),
    };
    index_ast_from_bytes(ast)
}

fn display_index_atom(map: &[(Value, Value)], namespace: &str) -> Result<Atom, String> {
    let ast_value = display_ast_value(map, "display index", DISPLAY_INDEX_VERSION)?;
    if let Some(atom) = exact_atom_from_index_ast(&ast_value)? {
        return Ok(atom);
    }
    let mut nodes = 0;
    let display = index_display_from_ast(&ast_value, 0, &mut nodes)?;
    Ok(Atom::var(register_display_index(&display, namespace)?))
}

fn display_math_atom(map: &[(Value, Value)], namespace: &str) -> Result<Atom, String> {
    let ast = display_ast_value(map, "display math", DISPLAY_MATH_VERSION)?;
    if let Some(atom) = exact_atom_from_index_ast(&ast)? {
        return Ok(atom);
    }
    let mut nodes = 0;
    let display = index_display_from_ast(&ast, 0, &mut nodes)?;
    Ok(Atom::var(register_display_index(&display, namespace)?))
}

fn palette_index_display(value: &Value) -> Result<IndexDisplay, String> {
    match value {
        Value::Integer(value) => {
            let number: i64 = (*value)
                .try_into()
                .map_err(|_| "index palette integer is out of range".to_owned())?;
            Ok(IndexDisplay::Number(number))
        }
        Value::Text(text) => IndexDisplay::symbol(text.trim()).map_err(|error| error.to_string()),
        Value::Map(map) if map_text(map, "kind")? == "display-index" => {
            let version = value_i64(
                map_get(map, "version")
                    .ok_or_else(|| "display index missing version".to_owned())?,
                "display index version",
            )?;
            if version != DISPLAY_INDEX_VERSION {
                return Err(format!("unsupported display index version {version}"));
            }
            let ast = match map_get(map, "ast") {
                Some(Value::Bytes(ast)) => ast,
                Some(other) => {
                    return Err(format!("display index AST must be bytes, got {other:?}"));
                }
                None => return Err("display index missing AST".to_owned()),
            };
            index_display_from_bytes(ast)
        }
        other => Err(format!(
            "index palette entries must be Typst math, text, or integers, got {other:?}"
        )),
    }
}

fn representation_index_palette(map: &[(Value, Value)]) -> Result<IndexPalette, String> {
    let Some(indices) = map_get(map, "indices") else {
        return Ok(IndexPalette::Numeric);
    };
    let indices = match indices {
        Value::Null => return Ok(IndexPalette::Numeric),
        Value::Array(indices) => indices,
        other => {
            return Err(format!(
                "representation indices must be an array, got {other:?}"
            ));
        }
    };
    let start = match map_get(map, "index-start") {
        None => 1,
        Some(value) => {
            let start = value_i64(value, "representation index-start")?;
            usize::try_from(start)
                .map_err(|_| "representation index-start must be non-negative".to_owned())?
        }
    };
    IndexPalette::cyclic(
        start,
        indices
            .iter()
            .map(palette_index_display)
            .collect::<Result<Vec<_>, _>>()?,
    )
    .map_err(|error| error.to_string())
}

fn default_index_row(name: &str) -> IndexRow {
    if name == "spenso::bis" {
        IndexRow::Bottom
    } else {
        IndexRow::Top
    }
}

fn representation_index_row(map: &[(Value, Value)], name: &str) -> Result<IndexRow, String> {
    match map_get(map, "index-row") {
        None => Ok(default_index_row(name)),
        Some(Value::Text(value)) if value == "top" => Ok(IndexRow::Top),
        Some(Value::Text(value)) if value == "bottom" => Ok(IndexRow::Bottom),
        Some(Value::Text(value)) => Err(format!(
            "representation index-row must be \"top\" or \"bottom\", got {value:?}"
        )),
        Some(other) => Err(format!(
            "representation index-row must be text, got {other:?}"
        )),
    }
}

fn representation_declaration_from_map(
    map: &[(Value, Value)],
) -> Result<(String, RepresentationDeclaration), String> {
    let name = map_text(map, "name")?;
    let namespace = map_text_or(map, "namespace", "spenso")?;
    let qualified_name =
        canonical_representation_name(name, namespace).map_err(|error| error.to_string())?;
    let self_dual = map_bool(map, "self-dual", false)?;
    let declaration = RepresentationDeclaration {
        class: if self_dual && qualified_name == "spenso::mink" {
            // Typst's public constructor models variance, so the locally known
            // Minkowski inline metric is presented as self-dual there.
            PortableRepresentationClass::InlineMetric
        } else if self_dual {
            PortableRepresentationClass::SelfDual
        } else {
            PortableRepresentationClass::Dualizable
        },
        index_palette: representation_index_palette(map)?,
        index_row: representation_index_row(map, &qualified_name)?,
    };
    Ok((qualified_name, declaration))
}

fn parse_symbol(
    name: &str,
    namespace: &str,
    map: Option<&[(Value, Value)]>,
) -> Result<Symbol, String> {
    let Some(map) = map else {
        return Symbol::parse(name, namespace.to_owned());
    };

    let tags = map_symbol_tags(map)?;
    let symmetric = map_bool(map, "symmetric", false)?;
    let antisymmetric = map_bool(map, "antisymmetric", false)?;
    let cyclesymmetric = map_bool(map, "cycle-symmetric", false)?;
    let linear = map_bool(map, "linear", false)?;
    if [symmetric, antisymmetric, cyclesymmetric]
        .into_iter()
        .filter(|value| *value)
        .count()
        > 1
    {
        return Err(
            "a tensor cannot be symmetric, antisymmetric, and cycle-symmetric at the same time"
                .to_owned(),
        );
    }

    let mut attributes = Vec::new();
    if symmetric {
        attributes.push(SymbolAttribute::Symmetric);
    }
    if antisymmetric {
        attributes.push(SymbolAttribute::Antisymmetric);
    }
    if cyclesymmetric {
        attributes.push(SymbolAttribute::Cyclesymmetric);
    }
    if linear {
        attributes.push(SymbolAttribute::Linear);
    }
    if attributes.is_empty() && tags.is_empty() {
        return Symbol::parse(name, namespace.to_owned());
    }

    let namespace = DefaultNamespace {
        namespace: namespace.to_owned().into(),
        data: "",
        file: "".into(),
        line: 0,
    };
    SymbolBuilder::new(namespace.attach_namespace(name))
        .with_attributes(attributes)
        .with_tags(tags)
        .build()
        .map_err(|error| error.to_string())
}

fn parse_tensor_symbol(
    name: &str,
    namespace: &str,
    map: &[(Value, Value)],
    rank_one: bool,
) -> Result<Symbol, String> {
    let requested_tags = map_symbol_tags(map)?;
    let symmetric = map_bool(map, "symmetric", false)?;
    let antisymmetric = map_bool(map, "antisymmetric", false)?;
    let cyclesymmetric = map_bool(map, "cycle-symmetric", false)?;
    let linear = map_bool(map, "linear", false)?;
    if [symmetric, antisymmetric, cyclesymmetric]
        .into_iter()
        .filter(|value| *value)
        .count()
        > 1
    {
        return Err(
            "a tensor cannot be symmetric, antisymmetric, and cycle-symmetric at the same time"
                .to_owned(),
        );
    }

    let mut attributes = Vec::new();
    if symmetric {
        attributes.push(SymbolAttribute::Symmetric);
    }
    if antisymmetric {
        attributes.push(SymbolAttribute::Antisymmetric);
    }
    if cyclesymmetric {
        attributes.push(SymbolAttribute::Cyclesymmetric);
    }
    if linear {
        attributes.push(SymbolAttribute::Linear);
    }

    let namespace = DefaultNamespace {
        namespace: namespace.to_owned().into(),
        data: "",
        file: "".into(),
        line: 0,
    };
    let name = namespace.attach_namespace(name);
    let mut tags = vec![SPENSO_TAG.tensor.clone()];
    if rank_one {
        tags.push(SPENSO_TAG.rank1.clone());
    } else if requested_tags.iter().any(|tag| tag == &SPENSO_TAG.rank1) {
        return Err(format!(
            "tag {:?} is reserved for vectors",
            SPENSO_TAG.rank1
        ));
    }
    for tag in requested_tags {
        if !tags.contains(&tag) {
            tags.push(tag);
        }
    }

    if let Some(existing) = Symbol::get_symbol(name.clone()) {
        if existing.get_attributes() != attributes || existing.get_tags() != tags {
            return Err(format!(
                "symbol {} already exists with a different tensor declaration",
                existing.get_name()
            ));
        }
        return Ok(existing);
    }

    SymbolBuilder::new(name)
        .with_attributes(attributes)
        .with_tags(tags)
        .build()
        .map_err(|error| error.to_string())
}

fn parse_representation(
    name: &str,
    namespace: &str,
    map: &[(Value, Value)],
) -> Result<LibraryRep, String> {
    let (qualified_name, declaration) = representation_declaration_from_map(map)?;
    let expected_name =
        canonical_representation_name(name, namespace).map_err(|error| error.to_string())?;
    debug_assert_eq!(qualified_name, expected_name);
    let symbol = Symbol::get_symbol(NamespacedSymbol::parse(&qualified_name)).ok_or_else(|| {
        format!("representation {qualified_name} was not registered during input preparation")
    })?;
    let representation = LibraryRep::try_from_symbol_coerced(symbol)
        .map_err(|error| format!("representation {qualified_name} is not registered: {error}"))?;
    if representation.metadata().is_none_or(|metadata| {
        PortableRepresentationClass::from(metadata.class) != declaration.class
            || metadata.index_palette != declaration.index_palette
            || metadata.index_row != declaration.index_row
    }) {
        return Err(format!(
            "symbol {qualified_name} already exists with a different representation declaration"
        ));
    }
    Ok(representation)
}

fn representation_atom(map: &[(Value, Value)], index: Option<&Value>) -> Result<Atom, String> {
    let name = map_text(map, "name")?;
    let namespace = map_text_or(map, "namespace", "spenso")?;
    let dimension = map_get(map, "dimension").ok_or_else(|| "missing dimension".to_owned())?;
    let representation = parse_representation(name, namespace, map)?;
    let symbol = representation.symbol();
    let mut arguments = vec![atom_from_value_prepared(dimension, namespace)?];
    if let Some(index) = index {
        arguments.push(atom_from_value_prepared(index, namespace)?);
    }
    let representation = symbol.call_args(arguments);
    if index.is_none() && map_bool(map, "is-dual", false)? {
        Ok(parse_symbol("dind", "spenso", None)?.call(representation))
    } else {
        Ok(representation)
    }
}

fn slot_atom(map: &[(Value, Value)]) -> Result<Atom, String> {
    let representation = value_map(
        map_get(map, "representation").ok_or_else(|| "missing representation".to_owned())?,
        "representation",
    )?;
    let index = map_get(map, "index").ok_or_else(|| "missing index".to_owned())?;
    let slot = representation_atom(representation, Some(index))?;
    if map_bool(map, "dual", false)? {
        Ok(parse_symbol("dind", "spenso", None)?.call(slot))
    } else {
        Ok(slot)
    }
}

fn collect_construct_value(
    value: &Value,
    namespace: &str,
    context: &mut InputContext,
) -> Result<(), String> {
    match value {
        Value::Bytes(bytes) => {
            context.inspect_payload(bytes, "embedded expression")?;
            Ok(())
        }
        Value::Integer(_) | Value::Float(_) | Value::Text(_) => Ok(()),
        Value::Map(map) => match map_text(map, "kind")? {
            "display-index" => {
                let ast = display_ast_value(map, "display index", DISPLAY_INDEX_VERSION)?;
                if let Some(bytes) = semantic_atom_payload_bytes(&ast)? {
                    context.inspect_payload(bytes, "symbolica index metadata")?;
                } else {
                    let mut nodes = 0;
                    let display = index_display_from_ast(&ast, 0, &mut nodes)?;
                    context.merge_math_display(display, namespace)?;
                }
                Ok(())
            }
            "display-math" => {
                let ast = display_ast_value(map, "display math", DISPLAY_MATH_VERSION)?;
                if let Some(bytes) = semantic_atom_payload_bytes(&ast)? {
                    context.inspect_payload(bytes, "symbolica display metadata")?;
                    Ok(())
                } else {
                    let mut nodes = 0;
                    let display = index_display_from_ast(&ast, 0, &mut nodes)?;
                    context.merge_math_display(display, namespace)
                }
            }
            "symbol" => {
                map_symbol_tags(map)?;
                Ok(())
            }
            "call" | "tensor" | "vector" => {
                map_symbol_tags(map)?;
                let child_namespace = map_text_or(map, "namespace", namespace)?;
                for argument in map_array(map, "arguments")? {
                    collect_construct_value(argument, child_namespace, context)?;
                }
                Ok(())
            }
            "representation" => {
                let (name, declaration) = representation_declaration_from_map(map)?;
                context.merge_representation(name, declaration)?;
                let child_namespace = map_text_or(map, "namespace", namespace)?;
                collect_construct_value(
                    map_get(map, "dimension").ok_or_else(|| "missing dimension".to_owned())?,
                    child_namespace,
                    context,
                )
            }
            "slot" => {
                let representation = map_get(map, "representation")
                    .ok_or_else(|| "missing representation".to_owned())?;
                collect_construct_value(representation, namespace, context)?;
                collect_construct_value(
                    map_get(map, "index").ok_or_else(|| "missing index".to_owned())?,
                    namespace,
                    context,
                )
            }
            "sum" => {
                for term in map_array(map, "terms")? {
                    collect_construct_value(term, namespace, context)?;
                }
                Ok(())
            }
            "product" => {
                for factor in map_array(map, "factors")? {
                    collect_construct_value(factor, namespace, context)?;
                }
                Ok(())
            }
            "negative" => collect_construct_value(
                map_get(map, "expression").ok_or_else(|| "missing expression".to_owned())?,
                namespace,
                context,
            ),
            "power" => {
                collect_construct_value(
                    map_get(map, "base").ok_or_else(|| "missing base".to_owned())?,
                    namespace,
                    context,
                )?;
                collect_construct_value(
                    map_get(map, "exponent").ok_or_else(|| "missing exponent".to_owned())?,
                    namespace,
                    context,
                )
            }
            kind => Err(format!("unsupported Tydenso value kind {kind:?}")),
        },
        other => Err(format!("unsupported Tydenso value: {other:?}")),
    }
}

fn atom_from_value_with_context(
    value: &Value,
    namespace: &str,
) -> Result<(Atom, InputContext), String> {
    let mut context = InputContext::default();
    collect_construct_value(value, namespace, &mut context)?;
    context.register_representations()?;
    let atom = atom_from_value_prepared(value, namespace)?;
    Ok((atom, context))
}

fn atom_from_value(value: &Value, namespace: &str) -> Result<Atom, String> {
    atom_from_value_with_context(value, namespace).map(|(atom, _)| atom)
}

fn atom_from_value_prepared(value: &Value, namespace: &str) -> Result<Atom, String> {
    match value {
        Value::Bytes(bytes) => {
            let parsed = parse_payload(bytes)
                .map_err(|error| format!("expression must be Atom payload bytes: {error}"))?;
            import_payload(&parsed, "expression")
        }
        Value::Integer(value) => {
            let value: i64 = (*value)
                .try_into()
                .map_err(|_| "integer is out of range".to_owned())?;
            Ok(Atom::num(value))
        }
        Value::Float(value) => Ok(Atom::num(*value)),
        Value::Text(value) => Ok(Atom::var(parse_symbol(value, namespace, None)?)),
        Value::Map(map) => match map_text(map, "kind")? {
            "display-index" => display_index_atom(map, namespace),
            "display-math" => display_math_atom(map, namespace),
            "symbol" => {
                let symbol_namespace = map_text_or(map, "namespace", namespace)?;
                Ok(Atom::var(parse_symbol(
                    map_text(map, "name")?,
                    symbol_namespace,
                    Some(map),
                )?))
            }
            "call" => {
                let symbol_namespace = map_text_or(map, "namespace", namespace)?;
                let symbol = parse_symbol(map_text(map, "name")?, symbol_namespace, Some(map))?;
                let arguments = map_array(map, "arguments")?
                    .iter()
                    .map(|argument| atom_from_value_prepared(argument, symbol_namespace))
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(symbol.call_args(arguments))
            }
            "tensor" | "vector" => {
                let symbol_namespace = map_text_or(map, "namespace", namespace)?;
                let symbol = parse_tensor_symbol(
                    map_text(map, "name")?,
                    symbol_namespace,
                    map,
                    map_text(map, "kind")? == "vector",
                )?;
                let arguments = map_array(map, "arguments")?
                    .iter()
                    .map(|argument| atom_from_value_prepared(argument, symbol_namespace))
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(symbol.call_args(arguments))
            }
            "representation" => representation_atom(map, None),
            "slot" => slot_atom(map),
            "sum" => Ok(Atom::sum(
                map_array(map, "terms")?
                    .iter()
                    .map(|term| atom_from_value_prepared(term, namespace))
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            "product" => Ok(Atom::product(
                map_array(map, "factors")?
                    .iter()
                    .map(|factor| atom_from_value_prepared(factor, namespace))
                    .collect::<Result<Vec<_>, _>>()?,
            )),
            "negative" => Ok(-atom_from_value_prepared(
                map_get(map, "expression").ok_or_else(|| "missing expression".to_owned())?,
                namespace,
            )?),
            "power" => Ok(atom_from_value_prepared(
                map_get(map, "base").ok_or_else(|| "missing base".to_owned())?,
                namespace,
            )?
            .pow(atom_from_value_prepared(
                map_get(map, "exponent").ok_or_else(|| "missing exponent".to_owned())?,
                namespace,
            )?)),
            kind => Err(format!("unsupported Tydenso value kind {kind:?}")),
        },
        other => Err(format!("unsupported Tydenso value: {other:?}")),
    }
}

fn atom_tree(view: AtomView<'_>) -> Value {
    match view {
        AtomView::Num(_) => cbor_map([
            ("kind", Value::Text("number".to_owned())),
            ("value", Value::Text(view.to_plain_string())),
        ]),
        AtomView::Var(variable) => {
            let symbol = variable.get_symbol();
            cbor_map([
                ("kind", Value::Text("symbol".to_owned())),
                ("name", Value::Text(symbol.get_name().to_owned())),
                (
                    "short-name",
                    Value::Text(symbol.get_stripped_name().to_owned()),
                ),
            ])
        }
        AtomView::Fun(function) => {
            let symbol = function.get_symbol();
            cbor_map([
                ("kind", Value::Text("function".to_owned())),
                ("name", Value::Text(symbol.get_name().to_owned())),
                (
                    "short-name",
                    Value::Text(symbol.get_stripped_name().to_owned()),
                ),
                (
                    "arguments",
                    Value::Array(function.iter().map(atom_tree).collect()),
                ),
                ("symmetric", Value::Bool(function.is_symmetric())),
                ("antisymmetric", Value::Bool(function.is_antisymmetric())),
                ("cycle-symmetric", Value::Bool(function.is_cyclesymmetric())),
                ("linear", Value::Bool(function.is_linear())),
            ])
        }
        AtomView::Pow(power) => {
            let (base, exponent) = power.get_base_exp();
            cbor_map([
                ("kind", Value::Text("power".to_owned())),
                ("base", atom_tree(base)),
                ("exponent", atom_tree(exponent)),
            ])
        }
        AtomView::Mul(product) => cbor_map([
            ("kind", Value::Text("product".to_owned())),
            (
                "factors",
                Value::Array(product.iter().map(atom_tree).collect()),
            ),
        ]),
        AtomView::Add(sum) => cbor_map([
            ("kind", Value::Text("sum".to_owned())),
            ("terms", Value::Array(sum.iter().map(atom_tree).collect())),
        ]),
    }
}

fn print_settings(
    value: Option<&Value>,
    default_preset: &str,
) -> Result<SpensoPrintSettings, String> {
    let Some(value) = value else {
        return Ok(match default_preset {
            "typst" => SpensoPrintSettings::typst(),
            "compact" => SpensoPrintSettings::compact(),
            _ => unreachable!(),
        });
    };
    let map = value_map(value, "settings")?;
    let preset = map_text_or(map, "preset", default_preset)?;
    let mut settings = match preset {
        "typst" => SpensoPrintSettings::typst(),
        "compact" => SpensoPrintSettings::compact(),
        other => return Err(format!("unknown print preset {other:?}")),
    };
    settings.with_dim = map_bool(map, "with-dim", settings.with_dim)?;
    settings.parens = map_bool(map, "parens", settings.parens)?;
    settings.commas = map_bool(map, "commas", settings.commas)?;
    settings.index_subscripts = map_bool(map, "index-subscripts", settings.index_subscripts)?;
    settings.symbol_scripts = map_bool(map, "symbol-scripts", settings.symbol_scripts)?;
    Ok(settings)
}

fn render_string_request(input: &[u8]) -> Result<Vec<u8>, String> {
    let value = decode_cbor_exact(input, "request")?;
    let map = value_map(&value, "request")?;
    let expr = match map_get(map, "expr") {
        Some(Value::Bytes(bytes)) => decode_atom(bytes, "expr")?,
        Some(other) => atom_from_value(other, "spenso")?,
        None => return Err("missing expr".to_owned()),
    };
    let settings = print_settings(map_get(map, "settings"), "compact")?;
    // Typst receives plain text: bracket colors follow the color mode alone.
    let options = settings
        .nice_symbolica()
        .color_mode(ColorMode::Never)
        .color_builtin_symbols(false)
        .color_top_level_sum(false)
        .terms_on_new_line(false);
    // Imported tensors carry their tags but no callbacks, so the structured printer
    // supplies their notation.
    Render::new(options)
        .with_print(tags::tensor_print)
        .format(&expr)
        .map(String::into_bytes)
        .map_err(|error| error.to_string())
}

fn symbol_from_atom(atom: &Atom, label: &str) -> Result<Symbol, String> {
    match atom.as_view() {
        AtomView::Var(variable) => Ok(variable.get_symbol()),
        _ => Err(format!("{label} must be a symbol")),
    }
}

/// The head of a vector: a symbol, or a rank-one tensor applied to no
/// arguments as `p()`.
///
/// A vector's tags belong to its symbol's identity, so a bare name spelled
/// without them does not denote the same head in a fresh engine. A function
/// without the rank-one tag, or a tensor of another rank, names no vector.
fn vector_head_from_atom(atom: &Atom, label: &str) -> Result<Symbol, String> {
    let (head, is_symbol) = match atom.as_view() {
        AtomView::Var(variable) => (variable.get_symbol(), true),
        AtomView::Fun(function) if function.get_nargs() == 0 => (function.get_symbol(), false),
        _ => return Err(format!("{label} must be a symbol or a vector")),
    };
    let is_plain_symbol = is_symbol && !head.has_tag(&SPENSO_TAG.tensor);
    if is_plain_symbol || head.has_tag(&SPENSO_TAG.rank1) {
        Ok(head)
    } else {
        Err(format!(
            "{label} must be a symbol or a vector, but {} is not a vector",
            head.get_name()
        ))
    }
}

/// Largest value of `max-steps-per-domain`, which fits the pointers of the Wasm
/// engine. Native builds share it, so that they accept the same options.
const MAX_STEPS_PER_DOMAIN: u32 = u32::MAX;

fn step_limit(value: &Value) -> Result<usize, String> {
    let steps = value
        .as_integer()
        .map(i128::from)
        .filter(|steps| *steps >= 0)
        .ok_or_else(|| {
            format!("max-steps-per-domain must be a non-negative integer, got {value:?}")
        })?;
    u32::try_from(steps)
        .map(|steps| steps as usize)
        .map_err(|_| {
            format!("max-steps-per-domain must be at most {MAX_STEPS_PER_DOMAIN}, got {steps}")
        })
}

/// Options shared by every identity family of [`simplify_algebra`].
const SHARED_ALGEBRA_OPTIONS: [&str; 9] = [
    "gamma",
    "color",
    "epsilon",
    "contract",
    "representations",
    "collect-coefficients",
    "collect-factors",
    "epsilon-convention",
    "max-steps-per-domain",
];

/// Options which require `gamma: true`.
const GAMMA_ALGEBRA_OPTIONS: [&str; 10] = [
    "gamma-output",
    "gamma-ordering",
    "gamma-evaluate-traces",
    "gamma0",
    "gamma-conjugate",
    "gamma-expand-three-gamma-epsilon",
    "gamma-scheme",
    "bmhv-dimension",
    "bmhv-hat-dimension",
    "bmhv-four-dimensional",
];

/// Options which require `color: true`.
const COLOR_ALGEBRA_OPTIONS: [&str; 3] = [
    "color-evaluate-traces",
    "color-expand-fierz",
    "color-substitute-cof-dimension-invariants",
];

/// The value of an optional option; Typst's `none` counts as omitted.
fn map_optional<'a>(map: &'a [(Value, Value)], key: &str) -> Option<&'a Value> {
    map_get(map, key).filter(|value| !matches!(value, Value::Null))
}

fn map_optional_bool(map: &[(Value, Value)], key: &str) -> Result<Option<bool>, String> {
    map_optional(map, key)
        .map(|_| map_bool(map, key, false))
        .transpose()
}

fn map_optional_array<'a>(
    map: &'a [(Value, Value)],
    key: &str,
) -> Result<Option<&'a [Value]>, String> {
    map_optional(map, key)
        .map(|_| map_array(map, key))
        .transpose()
}

fn value_choice<T: Copy>(value: &Value, key: &str, choices: &[(&str, T)]) -> Result<T, String> {
    choices
        .iter()
        .find(|(name, _)| matches!(value, Value::Text(text) if text == name))
        .map(|(_, choice)| *choice)
        .ok_or_else(|| {
            let names = choices
                .iter()
                .map(|(name, _)| format!("{name:?}"))
                .collect::<Vec<_>>();
            format!("{key} must be one of {}, got {value:?}", names.join(", "))
        })
}

fn map_optional_choice<T: Copy>(
    map: &[(Value, Value)],
    key: &str,
    choices: &[(&str, T)],
) -> Result<Option<T>, String> {
    map_optional(map, key)
        .map(|value| value_choice(value, key, choices))
        .transpose()
}

/// Atom payload bytes of an option which names a symbol.
#[derive(Clone, Copy, Debug)]
struct SymbolOption<'a> {
    label: &'static str,
    payload: &'a [u8],
}

impl<'a> SymbolOption<'a> {
    fn from_value(value: &'a Value, label: &'static str) -> Result<Self, String> {
        match value {
            Value::Bytes(payload) => Ok(Self { label, payload }),
            other => Err(format!("{label} must be Atom payload bytes, got {other:?}")),
        }
    }

    fn import(&self) -> Result<Atom, String> {
        let parsed = parse_payload(self.payload)
            .map_err(|error| format!("{} must be Atom payload bytes: {error}", self.label))?;
        import_payload(&parsed, self.label)
    }
}

/// The symbols of the `"bmhv"` scheme, still unimported.
#[derive(Clone, Debug)]
struct BmhvOptions<'a> {
    dimension: SymbolOption<'a>,
    hat_dimension: SymbolOption<'a>,
    four_dimensional: Vec<SymbolOption<'a>>,
}

impl<'a> BmhvOptions<'a> {
    fn from_map(map: &'a [(Value, Value)]) -> Result<Self, String> {
        let (Some(dimension), Some(hat_dimension)) = (
            map_optional(map, "bmhv-dimension"),
            map_optional(map, "bmhv-hat-dimension"),
        ) else {
            return Err(
                "gamma-scheme: \"bmhv\" requires bmhv-dimension and bmhv-hat-dimension".to_owned(),
            );
        };
        Ok(Self {
            dimension: SymbolOption::from_value(dimension, "bmhv-dimension")?,
            hat_dimension: SymbolOption::from_value(hat_dimension, "bmhv-hat-dimension")?,
            four_dimensional: map_optional_array(map, "bmhv-four-dimensional")?
                .unwrap_or_default()
                .iter()
                .map(|vector| SymbolOption::from_value(vector, "bmhv-four-dimensional"))
                .collect::<Result<_, _>>()?,
        })
    }

    /// Merge the attachments of the symbols.
    fn collect_declarations(&self, context: &mut InputContext) -> Result<(), String> {
        for option in [&self.dimension, &self.hat_dimension]
            .into_iter()
            .chain(&self.four_dimensional)
        {
            context.inspect_payload(option.payload, option.label)?;
        }
        Ok(())
    }

    /// Register the declarations of these options alone, and import the symbols.
    ///
    /// Symbolica cannot read an exported symbol without interning it. Resolving
    /// the options before the declarations of the expression are registered
    /// keeps the latter out of the state if a symbol is invalid.
    fn import(&self) -> Result<BmhvSymbols, String> {
        let mut context = InputContext::default();
        self.collect_declarations(&mut context)?;
        context.register_representations()?;
        let [full, hat] = [self.dimension, self.hat_dimension]
            .map(|option| symbol_from_atom(&option.import()?, option.label));
        Ok(BmhvSymbols {
            spaces: BmhvSpaces::new(full?, hat?).map_err(|error| error.to_string())?,
            four_dimensional: self
                .four_dimensional
                .iter()
                .map(|option| vector_head_from_atom(&option.import()?, option.label))
                .collect::<Result<_, _>>()?,
        })
    }
}

/// The validated symbols of [`BmhvOptions`].
#[derive(Clone, Debug)]
struct BmhvSymbols {
    spaces: BmhvSpaces,
    four_dimensional: Vec<Symbol>,
}

/// Decoded options of [`simplify_algebra`].
///
/// Decoding needs no registered symbol, so an invalid option is rejected before
/// any payload changes the Symbolica state. [`BmhvOptions::import`] then checks
/// the BMHV symbols, and [`Self::simplify`] fills them in together with the
/// representations once the declarations of every input are registered.
#[derive(Clone, Debug)]
struct AlgebraOptions<'a> {
    settings: AlgebraSettings,
    /// Descriptors of `contract: "selected"`; empty for the other modes.
    representations: &'a [Value],
    /// Present exactly for `gamma-scheme: "bmhv"`.
    bmhv: Option<BmhvOptions<'a>>,
}

impl<'a> AlgebraOptions<'a> {
    fn from_map(map: &'a [(Value, Value)]) -> Result<Self, String> {
        let mut names = HashSet::new();
        for (key, _) in map {
            let Value::Text(key) = key else {
                return Err(format!(
                    "simplify-algebra option names must be text, got {key:?}"
                ));
            };
            if !SHARED_ALGEBRA_OPTIONS
                .iter()
                .chain(&GAMMA_ALGEBRA_OPTIONS)
                .chain(&COLOR_ALGEBRA_OPTIONS)
                .any(|name| name == key)
            {
                return Err(format!("unknown simplify-algebra option {key:?}"));
            }
            if !names.insert(key.as_str()) {
                return Err(format!("duplicate simplify-algebra option {key:?}"));
            }
        }

        let contract = Self::contraction(map)?;
        let gamma = map_bool(map, "gamma", true)?;
        let color = map_bool(map, "color", true)?;
        let epsilon = map_bool(map, "epsilon", false)?;
        for (family, enabled, options) in [
            ("gamma", gamma, &GAMMA_ALGEBRA_OPTIONS[..]),
            ("color", color, &COLOR_ALGEBRA_OPTIONS),
        ] {
            if !enabled
                && let Some(name) = options
                    .iter()
                    .find(|name| map_optional(map, name).is_some())
            {
                return Err(format!("{name} requires {family}: true"));
            }
        }

        let epsilon_convention = map_optional_choice(
            map,
            "epsilon-convention",
            &[
                ("imaginary-minus", EpsilonConvention::ImaginaryMinus),
                ("imaginary-plus", EpsilonConvention::ImaginaryPlus),
                ("real-plus", EpsilonConvention::RealPlus),
                ("real-minus", EpsilonConvention::RealMinus),
            ],
        )?;
        if epsilon_convention.is_some() && !gamma && !epsilon {
            return Err("epsilon-convention requires gamma: true or epsilon: true".to_owned());
        }
        let (gamma_settings, bmhv) = Self::gamma(map)?;
        let color_settings = Self::color(map)?;
        let max_passes = map_optional(map, "max-steps-per-domain")
            .map(step_limit)
            .transpose()?;

        Ok(Self {
            settings: AlgebraSettings {
                gamma: gamma.then_some(gamma_settings),
                color: color.then_some(color_settings),
                epsilon,
                epsilon_convention: epsilon_convention.unwrap_or_default(),
                contract,
                collect_coefficients: map_bool(map, "collect-coefficients", true)?,
                collect_factors: map_bool(map, "collect-factors", false)?,
                expand_scalar_spectators: false,
                max_passes,
            },
            representations: map_optional_array(map, "representations")?.unwrap_or_default(),
            bmhv,
        })
    }

    /// The contraction mode. [`Self::simplify`] resolves the representations of
    /// `"selected"`.
    fn contraction(map: &[(Value, Value)]) -> Result<AlgebraContraction, String> {
        let representations = map_optional(map, "representations");
        match (map_text_or(map, "contract", "fully")?, representations) {
            ("fully", None) => Ok(AlgebraContraction::Fully),
            ("minimal", None) => Ok(AlgebraContraction::Minimal),
            ("dots", None) => Ok(AlgebraContraction::Dots),
            ("none", None) => Ok(AlgebraContraction::None),
            ("selected", Some(_)) => Ok(AlgebraContraction::Selected(Vec::new())),
            ("selected", None) => Err(
                "contract: \"selected\" requires representations (an empty array permits no \
                 additional contractions)"
                    .to_owned(),
            ),
            ("fully" | "minimal" | "dots" | "none", Some(_)) => {
                Err("representations requires contract: \"selected\"".to_owned())
            }
            (mode, _) => Err(format!(
                "contract must be one of \"fully\", \"minimal\", \"dots\", \"selected\", \
                 \"none\", got {mode:?}"
            )),
        }
    }

    /// The Dirac settings, with the symbols of the `"bmhv"` scheme if selected.
    fn gamma(
        map: &'a [(Value, Value)],
    ) -> Result<(GammaSimplifySettings, Option<BmhvOptions<'a>>), String> {
        let defaults = GammaSimplifySettings::default();
        // `None` marks "bmhv", whose symbols are resolved after registration.
        let scheme = map_optional_choice(
            map,
            "gamma-scheme",
            &[
                ("four-dimensional", Some(GammaScheme::FourDimensional)),
                (
                    "anticommuting-gamma5-pairs",
                    Some(GammaScheme::AnticommutingGamma5Pairs),
                ),
                ("bmhv", None),
                ("ndr", Some(GammaScheme::Ndr)),
                ("larin", Some(GammaScheme::Larin)),
                ("kks", Some(GammaScheme::Kks)),
            ],
        )?;
        let bmhv = if scheme == Some(None) {
            Some(BmhvOptions::from_map(map)?)
        } else if let Some(name) = GAMMA_ALGEBRA_OPTIONS
            .iter()
            .find(|name| name.starts_with("bmhv-") && map_optional(map, name).is_some())
        {
            return Err(format!("{name} requires gamma-scheme: \"bmhv\""));
        } else {
            None
        };
        let settings = GammaSimplifySettings {
            output: map_optional_choice(
                map,
                "gamma-output",
                &[
                    ("reduced", GammaOutput::Reduced),
                    ("chains", GammaOutput::Chains),
                ],
            )?
            .unwrap_or(defaults.output),
            scheme: scheme.flatten().unwrap_or(defaults.scheme),
            conjugate: map_optional_bool(map, "gamma-conjugate")?.unwrap_or(defaults.conjugate),
            gamma0: map_optional_bool(map, "gamma0")?.unwrap_or(defaults.gamma0),
            chain_ordering: map_optional_choice(
                map,
                "gamma-ordering",
                &[
                    ("repeated-pairs", GammaChainOrdering::RepeatedPairs),
                    ("canonical", GammaChainOrdering::Canonical),
                ],
            )?
            .unwrap_or(defaults.chain_ordering),
            evaluate_traces: map_optional_bool(map, "gamma-evaluate-traces")?
                .unwrap_or(defaults.evaluate_traces),
            expand_three_gamma_epsilon: map_optional_bool(map, "gamma-expand-three-gamma-epsilon")?
                .unwrap_or(defaults.expand_three_gamma_epsilon),
        };
        Ok((settings, bmhv))
    }

    fn color(map: &[(Value, Value)]) -> Result<ColorSimplifySettings, String> {
        let defaults = ColorSimplifySettings::default();
        Ok(ColorSimplifySettings {
            evaluate_traces: map_optional_bool(map, "color-evaluate-traces")?
                .unwrap_or(defaults.evaluate_traces),
            expand_cross_chain_fierz: map_optional_bool(map, "color-expand-fierz")?
                .unwrap_or(defaults.expand_cross_chain_fierz),
            substitute_cof_dimension_invariants: map_optional_bool(
                map,
                "color-substitute-cof-dimension-invariants",
            )?
            .unwrap_or(defaults.substitute_cof_dimension_invariants),
            ..defaults
        })
    }

    /// Merge the attachments and representations which the options carry.
    fn collect_declarations(&self, context: &mut InputContext) -> Result<(), String> {
        for value in self.representations {
            let descriptor = value_map(value, "representations entry")?;
            if map_text(descriptor, "kind")? != "representation" {
                return Err("representations must contain only representations".to_owned());
            }
            collect_construct_value(value, "spenso", context)?;
        }
        self.bmhv
            .as_ref()
            .map_or(Ok(()), |bmhv| bmhv.collect_declarations(context))
    }

    /// Reduce `source`, whose context must include [`Self::collect_declarations`]
    /// and be registered. `bmhv` holds the symbols of [`Self::bmhv`].
    fn simplify(
        mut self,
        bmhv: Option<BmhvSymbols>,
        mut source: SymbolicTensor<PartialStructure>,
    ) -> Result<SymbolicTensor<PartialStructure>, String> {
        if let AlgebraContraction::Selected(selected) = &mut self.settings.contract {
            for value in self.representations {
                let descriptor = value_map(value, "representations entry")?;
                selected.push(parse_representation(
                    map_text(descriptor, "name")?,
                    map_text_or(descriptor, "namespace", "spenso")?,
                    descriptor,
                )?);
            }
        }
        if let (Some(gamma), Some(bmhv)) = (&mut self.settings.gamma, bmhv) {
            gamma.scheme = GammaScheme::Bmhv(bmhv.spaces);
            if !bmhv.four_dimensional.is_empty() {
                source = bmhv
                    .spaces
                    .declare_four_dimensional(&source, bmhv.four_dimensional)
                    .map_err(|error| error.to_string())?;
            }
        }
        source
            .simplify_algebra(&self.settings)
            .map_err(|error| error.to_string())
    }
}

fn encode_atom_array(atoms: Vec<Atom>, context: &InputContext) -> Result<Vec<u8>, String> {
    let values = atoms
        .iter()
        .map(|atom| encode_atom_with_context(atom, context).map(Value::Bytes))
        .collect::<Result<Vec<_>, _>>()?;
    let mut output = Vec::new();
    ciborium::into_writer(&Value::Array(values), &mut output)
        .map_err(|error| format!("could not encode Tydenso result array: {error}"))?;
    Ok(output)
}

#[wasm_func]
pub fn construct(value: &[u8]) -> Result<Vec<u8>, String> {
    let value = decode_cbor_exact(value, "value")?;
    let (atom, context) = atom_from_value_with_context(&value, "spenso")?;
    encode_atom_with_context(&atom, &context)
}

#[wasm_func]
pub fn from_ast(ast: &[u8], namespace: &[u8]) -> Result<Vec<u8>, String> {
    let namespace = match decode_cbor_exact(namespace, "namespace")? {
        Value::Text(namespace) => namespace,
        other => return Err(format!("namespace must be text, got {other:?}")),
    };
    let mut context = InputContext::default();
    let preflight = symbolica_typst_plugin::typst_ast::preflight_payloads_from_ast(ast, "ast")?;
    context.absorb_attachment_set(&preflight.attachments)?;
    context.register_representations()?;
    let attached =
        symbolica_typst_plugin::typst_ast::attached_atom_from_ast(ast, &namespace, "ast")?;
    debug_assert_eq!(attached.attachments, preflight.attachments);
    encode_atom_with_context(&attached.atom, &context)
}

#[wasm_func]
pub fn inspect(expr: &[u8]) -> Result<Vec<u8>, String> {
    encode_cbor(atom_tree(decode_atom(expr, "expr")?.as_view()))
}

/// Export a versioned, printer-independent Atom tree. Tydenso's Typst module
/// owns tensor notation and layout; this endpoint contains no Spenso printer
/// callbacks or Typst-specific tensor lowering.
#[wasm_func]
pub fn render_tree(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let attachments = output_attachments(&atom, &context)?;
    encode_atom_render_tree(&atom, &attachments)
        .map_err(|error| format!("could not encode Atom render tree: {error}"))
}

#[wasm_func]
pub fn to_string(request: &[u8]) -> Result<Vec<u8>, String> {
    render_string_request(request)
}

#[wasm_func]
pub fn cook_function(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let result = atom.cook_function().map_err(|error| format!("{error:?}"))?;
    encode_atom_with_context(&result, &context)
}

#[wasm_func]
pub fn cook_indices(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    encode_atom_with_context(&atom.cook_indices(), &context)
}

#[wasm_func]
pub fn dirac_adjoint(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let result = atom
        .dirac_adjoint::<AbstractIndex>(false)
        .map_err(|error| error.to_string())?;
    encode_atom_with_context(&result, &context)
}

#[wasm_func]
pub fn list_dangling(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let dangling = atom
        .list_dangling::<AbstractIndex>()
        .map_err(|error| error.to_string())?;
    encode_atom_array(dangling, &context)
}

/// Apply the enabled Dirac, color, and epsilon identities.
///
/// `options` is a CBOR map with the kebab-case keys of Tydenso's Typst function;
/// omitted keys take the defaults of Spynso's `simplify_algebra`.
#[wasm_func]
pub fn simplify_algebra(expr: &[u8], options: &[u8]) -> Result<Vec<u8>, String> {
    let options = decode_cbor_exact(options, "options")?;
    let options = AlgebraOptions::from_map(value_map(&options, "options")?)?;
    let mut context = InputContext::default();
    let expr = context.inspect_payload(expr, "expr")?;
    options.collect_declarations(&mut context)?;
    context.preflight_registration()?;
    // A rejected symbol must not leave the declarations of `expr` behind.
    let bmhv = options.bmhv.as_ref().map(BmhvOptions::import).transpose()?;
    context.register_representations()?;
    let source =
        SymbolicTensor::infer(import_payload(&expr, "expr")?).map_err(|error| error.to_string())?;
    let result = options.simplify(bmhv, source)?;
    encode_atom_with_context(result.expression(), &context)
}

#[wasm_func]
pub fn contract(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let source = SymbolicTensor::infer(atom).map_err(|error| error.to_string())?;
    let result = source
        .contract(ContractSettings::default())
        .map_err(|error| error.to_string())?;
    if !result.contraction_complete() {
        return Err("tensor contraction did not complete".into());
    }
    encode_atom_with_context(result.expression(), &context)
}

#[wasm_func]
pub fn to_dots(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let result = SymbolicTensor::infer(atom)
        .map_err(|error| error.to_string())?
        .to_dots()
        .map_err(|error| error.to_string())?;
    encode_atom_with_context(result.expression(), &context)
}

#[wasm_func]
pub fn undo_dots(expr: &[u8]) -> Result<Vec<u8>, String> {
    let (atom, context) = decode_atom_with_context(expr, "expr")?;
    let result = SymbolicTensor::infer(atom)
        .map_err(|error| error.to_string())?
        .undo_dots()
        .map_err(|error| error.to_string())?;
    encode_atom_with_context(result.expression(), &context)
}

#[wasm_func]
pub fn wrap_dummies(expr: &[u8], header: &[u8]) -> Result<Vec<u8>, String> {
    let mut context = InputContext::default();
    let expr_payload = context.inspect_payload(expr, "expr")?;
    let header_payload = context.inspect_payload(header, "header")?;
    context.register_representations()?;
    let expr = import_payload(&expr_payload, "expr")?;
    let header_atom = import_payload(&header_payload, "header")?;
    let header = symbol_from_atom(&header_atom, "header")?;
    let wrapped = expr
        .wrap_dummies::<AbstractIndex>(header)
        .map_err(|error| error.to_string())?;
    encode_atom_with_context(&wrapped, &context)
}

#[wasm_func]
pub fn wrap_indices(expr: &[u8], header: &[u8]) -> Result<Vec<u8>, String> {
    let mut context = InputContext::default();
    let expr_payload = context.inspect_payload(expr, "expr")?;
    let header_payload = context.inspect_payload(header, "header")?;
    context.register_representations()?;
    let expr = import_payload(&expr_payload, "expr")?;
    let header_atom = import_payload(&header_payload, "header")?;
    let header = symbol_from_atom(&header_atom, "header")?;
    encode_atom_with_context(&expr.wrap_indices(header), &context)
}

#[cfg(test)]
mod tests {
    use super::*;
    use idenso::epsilon::EPSILON_SYMBOL;
    use idenso::{bis, coad, cof, color_idx, color_t, epsilon, gamma, gamma5};
    use spenso::portable_payload::{
        decode_representation_declaration, encode_representation_declaration,
    };
    use spenso::shadowing::trace_ordered;
    use spenso::structure::representation::{
        Minkowski, RepresentationClass, RepresentationMetadata,
    };
    use spenso::{chain, dot, euc, g, mink, trace, vector};
    use symbolica_notation::Notation;

    #[test]
    fn portable_notation_is_registered_before_import_and_retained() {
        let name = "tydenso_notation_test::portable_head";
        let symbol = SymbolBuilder::new(NamespacedSymbol::parse(name))
            .build()
            .unwrap();
        let atom = Atom::var(symbol);
        let data = encode_cbor(Value::Map(vec![(
            Value::Text("head".to_owned()),
            Value::Array(vec![
                Value::Text("symbol".to_owned()),
                Value::Text("eta".to_owned()),
            ]),
        )]))
        .unwrap();
        let attachments = AttachmentSet::from_attachments([Attachment::new(
            AttachmentKey::new(NOTATION_ATTACHMENT_SCHEMA, 1, name.as_bytes().to_vec()).unwrap(),
            data,
        )
        .unwrap()])
        .unwrap();
        let payload = encode_atom_from_set(&atom, &attachments).unwrap();
        assert!(Notation::lookup(symbol).unwrap().is_none());
        let (imported, context) = decode_atom_with_context(&payload, "expr").unwrap();
        assert_eq!(imported, atom);
        assert_eq!(
            Notation::lookup(symbol).unwrap().unwrap().head,
            Some(IndexDisplay::symbol("eta").unwrap())
        );
        let output = encode_atom_with_context(&imported, &context).unwrap();
        assert!(
            parse_payload(&output)
                .unwrap()
                .attachment_set()
                .iter()
                .any(|record| record.schema() == NOTATION_ATTACHMENT_SCHEMA)
        );
        assert_eq!(decode_atom(&output, "expr").unwrap(), atom);
    }

    #[test]
    fn tydenso_initializes_every_builtin_representation_palette() {
        initialize_tydenso();

        let cases = [
            (
                "spenso::mink",
                RepresentationClass::InlineMetric,
                &[
                    "mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega",
                ][..],
                IndexRow::Top,
            ),
            (
                "spenso::euc",
                RepresentationClass::SelfDual,
                &["i", "j", "k", "l", "m", "n", "r", "s"][..],
                IndexRow::Top,
            ),
            (
                "spenso::lor",
                RepresentationClass::Dualizable,
                &[
                    "mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega",
                ][..],
                IndexRow::Top,
            ),
            (
                "spenso::bis",
                RepresentationClass::SelfDual,
                &["a", "b", "c", "d", "e", "f"][..],
                IndexRow::Bottom,
            ),
            (
                "spenso::spf",
                RepresentationClass::Dualizable,
                &["alpha", "beta", "gamma", "delta"][..],
                IndexRow::Top,
            ),
            (
                "spenso::cof",
                RepresentationClass::Dualizable,
                &["i", "j", "k", "l", "m", "n", "r", "s"][..],
                IndexRow::Top,
            ),
            (
                "spenso::coad",
                RepresentationClass::SelfDual,
                &["a", "b", "c", "d", "e", "f"][..],
                IndexRow::Top,
            ),
            (
                "spenso::cos",
                RepresentationClass::Dualizable,
                &["I", "J", "K", "L", "M", "N", "R", "S"][..],
                IndexRow::Top,
            ),
        ];

        for (name, class, labels, row) in cases {
            let symbol = Symbol::get_symbol(NamespacedSymbol::parse(name)).unwrap();
            let metadata = RepresentationMetadata::from_symbol(symbol).unwrap();
            let expected = IndexPalette::cyclic(
                1,
                labels
                    .iter()
                    .map(|label| IndexDisplay::symbol(*label).unwrap()),
            )
            .unwrap();

            assert_eq!(metadata.class, class, "class for {name}");
            assert_eq!(metadata.index_palette, expected, "palette for {name}");
            assert_eq!(metadata.index_row, row, "base row for {name}");
        }
    }

    fn ast_node(head: &str, args: Vec<Value>, slots: Vec<(&str, Value)>) -> Value {
        Value::Map(vec![
            (Value::Text("head".to_owned()), Value::Text(head.to_owned())),
            (Value::Text("args".to_owned()), Value::Array(args)),
            (
                Value::Text("slots".to_owned()),
                Value::Map(
                    slots
                        .into_iter()
                        .map(|(key, value)| (Value::Text(key.to_owned()), value))
                        .collect(),
                ),
            ),
        ])
    }

    fn value_bytes(value: &Value) -> Vec<u8> {
        let mut output = Vec::new();
        ciborium::into_writer(value, &mut output).unwrap();
        output
    }

    fn display_index_value(version: i64, ast: &Value) -> Value {
        Value::Map(vec![
            (
                Value::Text("kind".to_owned()),
                Value::Text("display-index".to_owned()),
            ),
            (
                Value::Text("version".to_owned()),
                Value::Integer(version.into()),
            ),
            (
                Value::Text("ast".to_owned()),
                Value::Bytes(value_bytes(ast)),
            ),
        ])
    }

    fn display_math_value(version: i64, ast: &Value) -> Value {
        Value::Map(vec![
            (
                Value::Text("kind".to_owned()),
                Value::Text("display-math".to_owned()),
            ),
            (
                Value::Text("version".to_owned()),
                Value::Integer(version.into()),
            ),
            (
                Value::Text("ast".to_owned()),
                Value::Bytes(value_bytes(ast)),
            ),
        ])
    }

    fn mu_one_ast() -> Value {
        ast_node(
            "attach",
            vec![Value::Text("mu".to_owned())],
            vec![("b", Value::Text("1".to_owned()))],
        )
    }

    fn variable_symbol(atom: &Atom) -> Symbol {
        let AtomView::Var(variable) = atom.as_view() else {
            panic!("expected a variable");
        };
        variable.get_symbol()
    }

    fn representation_value_with_row(name: &str, indices: Vec<Value>, index_row: &str) -> Value {
        cbor_map([
            ("kind", Value::Text("representation".to_owned())),
            ("name", Value::Text(name.to_owned())),
            (
                "namespace",
                Value::Text("tydenso_palette_registration_test".to_owned()),
            ),
            ("dimension", Value::Integer(4.into())),
            ("self-dual", Value::Bool(true)),
            ("indices", Value::Array(indices)),
            ("index-start", Value::Integer(1.into())),
            ("index-row", Value::Text(index_row.to_owned())),
        ])
    }

    fn representation_value(name: &str, indices: Vec<Value>) -> Value {
        representation_value_with_row(name, indices, "top")
    }

    fn dualizable_representation_value(name: &str, namespace: &str) -> Value {
        cbor_map([
            ("kind", Value::Text("representation".to_owned())),
            ("name", Value::Text(name.to_owned())),
            ("namespace", Value::Text(namespace.to_owned())),
            ("dimension", Value::Integer(4.into())),
            ("self-dual", Value::Bool(false)),
            ("is-dual", Value::Bool(false)),
            ("indices", Value::Null),
            ("index-start", Value::Integer(1.into())),
            ("index-row", Value::Text("top".to_owned())),
        ])
    }

    fn slot_value(representation: Value, index: &str, dual: bool) -> Value {
        cbor_map([
            ("kind", Value::Text("slot".to_owned())),
            ("representation", representation),
            ("index", Value::Text(index.to_owned())),
            ("dual", Value::Bool(dual)),
        ])
    }

    fn tensor_value(name: &str, namespace: &str, arguments: Vec<Value>) -> Value {
        cbor_map([
            ("kind", Value::Text("tensor".to_owned())),
            ("name", Value::Text(name.to_owned())),
            ("namespace", Value::Text(namespace.to_owned())),
            ("arguments", Value::Array(arguments)),
            ("symmetric", Value::Bool(false)),
            ("antisymmetric", Value::Bool(false)),
            ("cycle-symmetric", Value::Bool(false)),
            ("linear", Value::Bool(false)),
        ])
    }

    fn tagged_constructor_value(
        kind: &str,
        name: &str,
        namespace: &str,
        arguments: Vec<Value>,
        tags: &[&str],
    ) -> Value {
        cbor_map([
            ("kind", Value::Text(kind.to_owned())),
            ("name", Value::Text(name.to_owned())),
            ("namespace", Value::Text(namespace.to_owned())),
            ("arguments", Value::Array(arguments)),
            (
                "tags",
                Value::Array(
                    tags.iter()
                        .map(|tag| Value::Text((*tag).to_owned()))
                        .collect(),
                ),
            ),
            ("symmetric", Value::Bool(false)),
            ("antisymmetric", Value::Bool(false)),
            ("cycle-symmetric", Value::Bool(false)),
            ("linear", Value::Bool(false)),
        ])
    }

    fn representation_attachment(
        name: &str,
        declaration: &RepresentationDeclaration,
    ) -> Attachment {
        spenso::portable_payload::representation_attachment(name, declaration).unwrap()
    }

    fn unknown_attachment(identity: &[u8], data: &[u8]) -> (AttachmentKey, Attachment) {
        let key = AttachmentKey::new("tydenso.test.unknown", 7, identity.to_vec()).unwrap();
        let attachment = Attachment::new(key.clone(), data.to_vec()).unwrap();
        (key, attachment)
    }

    fn add_attachment(payload: &[u8], attachment: Attachment) -> Vec<u8> {
        let parsed = parse_payload(payload).unwrap();
        let mut attachments = parsed.attachment_set();
        attachments.insert(attachment).unwrap();
        encode_atom_from_set(&parsed.import_atom().unwrap(), &attachments).unwrap()
    }

    fn unregistered_registry_payload(namespace: &str) -> (Vec<u8>, String, String) {
        let representation_name = format!("{namespace}::R");
        let representation = RepresentationDeclaration {
            class: PortableRepresentationClass::SelfDual,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Top,
        };
        let display = IndexDisplay::symbol("boundary-mu").unwrap();
        let display_name = canonical_math_display_symbol_name(&display, namespace).unwrap();
        let display = MathDisplayDeclaration::new(display).unwrap();

        assert!(Symbol::get_symbol(NamespacedSymbol::parse(&representation_name)).is_none());
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(&display_name)).is_none());

        let atom = Atom::var(parse_symbol("x", namespace, None).unwrap());
        let payload = symbolica_typst_plugin::payload::encode_atom_with_attachments(
            &atom,
            [
                representation_attachment(&representation_name, &representation),
                spenso::portable_payload::math_display_attachment(&display_name, &display).unwrap(),
            ],
        )
        .unwrap();
        (payload, representation_name, display_name)
    }

    fn assert_registry_symbols_absent(representation_name: &str, display_name: &str) {
        assert!(
            Symbol::get_symbol(NamespacedSymbol::parse(representation_name)).is_none(),
            "a rejected payload must not register its representation"
        );
        assert!(
            Symbol::get_symbol(NamespacedSymbol::parse(display_name)).is_none(),
            "a rejected payload must not register its mathematical display"
        );
    }

    #[test]
    fn public_constructor_tags_are_portable_and_conflicts_fail_closed() {
        let invalid_descriptor = tagged_constructor_value(
            "call",
            "f",
            "tydenso_portable_tag_validation_test",
            Vec::new(),
            &["smooth"],
        );
        assert!(
            construct(&value_bytes(&invalid_descriptor))
                .unwrap_err()
                .contains("canonical namespaced tag")
        );

        let namespace = "tydenso_portable_symbol_tags_test";
        let symbol_descriptor = tagged_constructor_value(
            "symbol",
            "x",
            namespace,
            Vec::new(),
            &["model::positive", "model::parameter"],
        );
        let symbol_payload = construct(&value_bytes(&symbol_descriptor)).unwrap();
        let transformed = cook_indices(&symbol_payload).unwrap();
        let symbol = decode_atom(&transformed, "transformed tagged symbol").unwrap();
        assert_eq!(
            variable_symbol(&symbol).get_tags(),
            &["model::positive", "model::parameter"]
        );

        let call_descriptor = tagged_constructor_value(
            "call",
            "f",
            namespace,
            vec![Value::Bytes(symbol_payload)],
            &["model::smooth"],
        );
        let call = decode_atom(
            &construct(&value_bytes(&call_descriptor)).unwrap(),
            "tagged function call",
        )
        .unwrap();
        let AtomView::Fun(function) = call.as_view() else {
            panic!("function constructor should produce a function atom");
        };
        assert_eq!(function.get_symbol().get_tags(), &["model::smooth"]);

        let namespace = "tydenso_portable_tensor_tags_test";
        let descriptor = tagged_constructor_value(
            "tensor",
            "T",
            namespace,
            vec![Value::Text("i".to_owned())],
            &["model::observable"],
        );
        let tensor = decode_atom(
            &construct(&value_bytes(&descriptor)).unwrap(),
            "tagged tensor",
        )
        .unwrap();
        let AtomView::Fun(function) = tensor.as_view() else {
            panic!("tensor constructor should produce a function atom");
        };
        assert_eq!(
            function.get_symbol().get_tags(),
            &[SPENSO_TAG.tensor.as_str(), "model::observable"]
        );

        let conflict = tagged_constructor_value(
            "tensor",
            "T",
            namespace,
            vec![Value::Text("i".to_owned())],
            &["model::hidden"],
        );
        assert!(
            construct(&value_bytes(&conflict))
                .unwrap_err()
                .contains("different tensor declaration")
        );
    }

    fn semantic_atom_payload_ast(payload: Vec<u8>) -> Value {
        ast_node(
            "semantic-metadata",
            vec![Value::Text("visible".to_owned())],
            vec![(
                "value",
                cbor_map([
                    ("protocol", Value::Text("symbolica".to_owned())),
                    ("version", Value::Integer(1.into())),
                    ("kind", Value::Text("atom".to_owned())),
                    ("atom", Value::Bytes(payload)),
                ]),
            )],
        )
    }

    fn semantic_atom_ast(atom: &Atom) -> Value {
        semantic_atom_payload_ast(encode_atom(atom).unwrap())
    }

    #[test]
    fn parses_manual_bottom_attachment_without_losing_it() {
        let display = index_display_from_bytes(&value_bytes(&mu_one_ast())).unwrap();

        assert_eq!(
            display,
            IndexDisplay::Attach {
                base: Box::new(IndexDisplay::symbol("mu").unwrap()),
                top: None,
                bottom: Some(Box::new(IndexDisplay::Number(1))),
            }
        );
        assert_eq!(display.to_typst_source(), "attach(mu,b:1)");
    }

    #[test]
    fn parses_groups_and_sequences() {
        let grouped = ast_node(
            "()",
            vec![],
            vec![(
                "expr",
                Value::Array(vec![
                    Value::Text("a".to_owned()),
                    ast_node(
                        "attach",
                        vec![Value::Text("b".to_owned())],
                        vec![("t", Value::Text("2".to_owned()))],
                    ),
                ]),
            )],
        );

        assert_eq!(
            index_display_from_bytes(&value_bytes(&grouped)).unwrap(),
            IndexDisplay::math(
                "()",
                vec![IndexDisplay::Sequence(vec![
                    IndexDisplay::symbol("a").unwrap(),
                    IndexDisplay::Attach {
                        base: Box::new(IndexDisplay::symbol("b").unwrap()),
                        top: Some(Box::new(IndexDisplay::Number(2))),
                        bottom: None,
                    },
                ])]
            )
            .unwrap()
        );
    }

    #[test]
    fn rejects_unsupported_manual_index_nodes_and_versions() {
        let call = ast_node("raw-source", vec![Value::Text("f".to_owned())], vec![]);
        assert!(
            index_display_from_bytes(&value_bytes(&call))
                .unwrap_err()
                .contains("unsupported manual index display node")
        );

        assert!(
            atom_from_value(
                &display_index_value(DISPLAY_INDEX_VERSION + 1, &mu_one_ast()),
                "tydenso_manual_index_version_test",
            )
            .unwrap_err()
            .contains("unsupported display index version")
        );
    }

    #[test]
    fn parses_structured_math_labels_without_evaluating_source() {
        let ast = ast_node(
            "add",
            vec![
                ast_node(
                    "accent",
                    vec![Value::Text("p".to_owned()), Value::Text("⃗".to_owned())],
                    vec![],
                ),
                ast_node(
                    "overline",
                    vec![ast_node(
                        "frac",
                        vec![Value::Text("q".to_owned()), Value::Text("2".to_owned())],
                        vec![],
                    )],
                    vec![],
                ),
                ast_node("text", vec![Value::Text("soft".to_owned())], vec![]),
            ],
            vec![],
        );
        let display = index_display_from_bytes(&value_bytes(&ast)).unwrap();

        assert_eq!(
            display.to_typst_source(),
            r#"accent(p,"⃗") + overline(frac(q,2)) + upright("soft")"#
        );
        assert!(
            index_display_from_bytes(&value_bytes(&ast_node(
                "raw-source",
                vec![Value::Text("#panic()".to_owned())],
                vec![],
            )))
            .is_err()
        );
    }

    #[test]
    fn display_indices_are_deterministic_and_survive_atom_export() {
        let value = display_index_value(DISPLAY_INDEX_VERSION, &mu_one_ast());
        let first = atom_from_value(&value, "tydenso_manual_index_roundtrip_test").unwrap();
        let second = atom_from_value(&value, "tydenso_manual_index_roundtrip_test").unwrap();
        let first_symbol = variable_symbol(&first);

        assert_eq!(first_symbol, variable_symbol(&second));
        assert!(first_symbol.has_tag(&SPENSO_TAG.index));
        assert_eq!(
            IndexDisplay::from_symbol(first_symbol),
            Some(IndexDisplay::Attach {
                base: Box::new(IndexDisplay::symbol("mu").unwrap()),
                top: None,
                bottom: Some(Box::new(IndexDisplay::Number(1))),
            })
        );

        let imported = decode_atom(&encode_atom(&first).unwrap(), "round-tripped index").unwrap();
        assert_eq!(
            IndexDisplay::from_symbol(variable_symbol(&imported)),
            IndexDisplay::from_symbol(first_symbol)
        );
    }

    #[test]
    fn display_math_is_attached_to_constructed_atoms_and_survives_a_plugin_round_trip() {
        let namespace = "tydenso_math_display_roundtrip_test";
        let ast = ast_node(
            "add",
            vec![
                ast_node(
                    "accent",
                    vec![Value::Text("p".to_owned()), Value::Text("⃗".to_owned())],
                    vec![],
                ),
                ast_node("text", vec![Value::Text("soft".to_owned())], vec![]),
            ],
            vec![],
        );
        let display = index_display_from_bytes(&value_bytes(&ast)).unwrap();
        let name = canonical_math_display_symbol_name(&display, namespace).unwrap();
        let expression = tensor_value(
            "T",
            namespace,
            vec![display_math_value(DISPLAY_MATH_VERSION, &ast)],
        );

        let payload = construct(&value_bytes(&expression)).unwrap();
        let key = AttachmentKey::new(
            MATH_DISPLAY_ATTACHMENT_SCHEMA,
            spenso::portable_payload::MATH_DISPLAY_ATTACHMENT_VERSION,
            name.into_bytes(),
        )
        .unwrap();
        assert!(parse_payload(&payload).unwrap().attachment(&key).is_some());

        let round_tripped = cook_indices(&payload).unwrap();
        assert!(
            parse_payload(&round_tripped)
                .unwrap()
                .attachment(&key)
                .is_some()
        );
        let atom = decode_atom(&round_tripped, "round-tripped display math").unwrap();
        // Imported tensors carry their tags but no callbacks, so the structured
        // printer supplies their notation for this output only.
        let source = Render::new(SpensoPrintSettings::typst_options())
            .with_print(tags::tensor_print)
            .format(&atom)
            .unwrap();
        assert!(source.contains(r#"arrow(p)+upright("soft")"#), "{source}");
    }

    #[test]
    fn rendered_strings_use_tensor_notation_for_imported_tensors() {
        let namespace = "tydenso_render_string_tensor_test";
        let representation = dualizable_representation_value("vec", namespace);
        let expression = tensor_value(
            "T",
            namespace,
            vec![slot_value(representation, "mu", false)],
        );
        let payload = construct(&value_bytes(&expression)).unwrap();
        // The imported head carries tags but no print callback.
        let atom = decode_atom(&payload, "portable tensor").unwrap();
        let canonical = atom.to_canonical_string();
        assert!(canonical.contains("::T("), "{canonical}");
        let request = cbor_map([("expr", Value::Bytes(payload))]);

        let rendered = render_string_request(&value_bytes(&request)).unwrap();
        let rendered = String::from_utf8(rendered).unwrap();
        assert_eq!(rendered, "T^(mu)");
    }

    #[test]
    fn rendered_strings_never_contain_terminal_colors() {
        let namespace = "tydenso_plain_string_test";
        let [a, b, c] =
            ["a", "b", "c"].map(|name| Atom::var(parse_symbol(name, namespace, None).unwrap()));
        let request = Value::Map(vec![(
            Value::Text("expr".to_owned()),
            Value::Bytes(encode_atom(&((a + b) * c)).unwrap()),
        )]);

        let rendered = render_string_request(&value_bytes(&request)).unwrap();
        let rendered = String::from_utf8(rendered).unwrap();
        // The grouping brackets are the ones that terminals color.
        assert!(
            rendered.contains('(') && !rendered.contains('\u{1b}'),
            "{rendered:?}"
        );
    }

    #[test]
    fn annotated_index_content_preserves_the_exact_atom_identity() {
        let exact =
            Atom::var(parse_symbol("i", "tydenso_exact_index_metadata_test", None).unwrap());
        let value = display_index_value(DISPLAY_INDEX_VERSION, &semantic_atom_ast(&exact));

        assert_eq!(
            atom_from_value(&value, "unrelated_fallback_namespace").unwrap(),
            exact
        );
    }

    #[test]
    fn annotated_display_math_preserves_the_exact_atom_identity() {
        let exact =
            Atom::var(parse_symbol("x", "tydenso_exact_display_metadata_test", None).unwrap());
        let value = display_math_value(DISPLAY_MATH_VERSION, &semantic_atom_ast(&exact));

        assert_eq!(
            atom_from_value(&value, "unrelated_fallback_namespace").unwrap(),
            exact
        );
    }

    #[test]
    fn generated_symbol_collisions_fail_closed() {
        let expected = IndexDisplay::symbol("collision-expected").unwrap();
        let conflicting = IndexDisplay::symbol("collision-conflicting").unwrap();
        let namespace = "tydenso_manual_index_collision_test";
        let default_namespace = DefaultNamespace {
            namespace: namespace.to_owned().into(),
            data: "",
            file: "".into(),
            line: 0,
        };
        SymbolBuilder::new(
            default_namespace.attach_namespace(&display_index_symbol_name(&expected)),
        )
        .with_tags([SPENSO_TAG.index.clone()])
        .with_user_data(conflicting.symbol_user_data())
        .build()
        .unwrap();

        assert!(
            register_display_index(&expected, namespace)
                .unwrap_err()
                .contains("different manual-index metadata")
        );
    }

    #[test]
    fn representation_palette_is_canonical_symbol_metadata() {
        let value = representation_value(
            "M",
            vec![
                display_index_value(DISPLAY_INDEX_VERSION, &Value::Text("mu".to_owned())),
                display_index_value(DISPLAY_INDEX_VERSION, &Value::Text("nu".to_owned())),
            ],
        );
        let atom = atom_from_value(&value, "spenso").unwrap();
        let AtomView::Fun(function) = atom.as_view() else {
            panic!("representation should be a function atom");
        };
        let metadata = function.get_symbol().get_data();
        let palette = spenso::structure::representation::RepresentationMetadata::from_symbol(
            function.get_symbol(),
        )
        .unwrap()
        .index_palette;

        assert_eq!(
            palette.resolve(1),
            Some(IndexDisplay::symbol("mu").unwrap())
        );
        assert_eq!(
            palette.resolve(2),
            Some(IndexDisplay::symbol("nu").unwrap())
        );
        assert_eq!(
            palette.resolve(3),
            Some(
                IndexDisplay::symbol("mu")
                    .unwrap()
                    .with_bottom(IndexDisplay::Number(1))
            )
        );

        let imported =
            decode_atom(&encode_atom(&atom).unwrap(), "representation round trip").unwrap();
        let AtomView::Fun(imported) = imported.as_view() else {
            panic!("imported representation should be a function atom");
        };
        assert_eq!(imported.get_symbol().get_data(), metadata);
    }

    #[test]
    fn representation_rejects_a_second_palette_for_the_same_symbol() {
        let first = representation_value("PaletteConflict", vec![Value::Text("mu".to_owned())]);
        let _ = atom_from_value(&first, "spenso").unwrap();
        let second = representation_value("PaletteConflict", vec![Value::Text("rho".to_owned())]);

        assert!(
            atom_from_value(&second, "spenso")
                .unwrap_err()
                .contains("different fixed index palette")
        );
    }

    #[test]
    fn dot_toggles_preserve_indexed_inputs_and_roundtrip_compact_products() {
        let indexed =
            vector!(tydenso_dot_p, mink!(4, 99001)) * vector!(tydenso_dot_q, mink!(4, 99001));
        assert_eq!(
            decode_atom(
                &to_dots(&encode_atom(&indexed).unwrap()).unwrap(),
                "indexed dots"
            )
            .unwrap(),
            indexed,
        );
        let p = vector!(tydenso_dot_p, mink!(4));
        let q = vector!(tydenso_dot_q, mink!(4));
        let compact = encode_atom(&g!(&p, &q)).unwrap();
        let dotted = to_dots(&compact).unwrap();
        let expected = dot!(&p, &q);
        assert_eq!(decode_atom(&dotted, "compact dots").unwrap(), expected);
        let opened = undo_dots(&dotted).unwrap();
        assert!(
            !decode_atom(&opened, "opened dots")
                .unwrap()
                .contains_symbol(SPENSO_TAG.dot)
        );
        let closed = contract(&opened).unwrap();
        assert_eq!(
            decode_atom(&to_dots(&closed).unwrap(), "dot roundtrip").unwrap(),
            expected
        );
    }

    #[test]
    fn custom_dual_slots_share_one_head_and_contract() {
        use spenso::network::library::symbolic::ETS;

        let namespace = "tydenso_custom_dual_contraction_test";
        let representation = dualizable_representation_value("R", namespace);
        let i = atom_from_value(&slot_value(representation.clone(), "i", false), "spenso").unwrap();
        let j = atom_from_value(&slot_value(representation.clone(), "j", false), "spenso").unwrap();
        let dual_j = atom_from_value(&slot_value(representation, "j", true), "spenso").unwrap();

        let AtomView::Fun(i_representation) = i.as_view() else {
            panic!("base slot should be a representation call");
        };
        let AtomView::Fun(dual_wrapper) = dual_j.as_view() else {
            panic!("dual slot should be wrapped");
        };
        let AtomView::Fun(j_representation) = dual_wrapper.iter().next().unwrap() else {
            panic!("dual wrapper should contain a representation call");
        };
        assert_eq!(i_representation.get_symbol(), j_representation.get_symbol());

        let vector = parse_tensor_symbol("q", namespace, &[], true).unwrap();
        let expression = ETS.metric(i.clone(), dual_j) * vector.call(j);
        assert_eq!(
            SymbolicTensor::infer(expression.clone())
                .unwrap()
                .contract(ContractSettings::default())
                .unwrap()
                .into_expression(),
            vector.call(i.clone())
        );
        let payload = encode_atom(&expression).unwrap();
        let contracted = contract(&payload).unwrap();
        assert_eq!(
            decode_atom(&contracted, "contract result").unwrap(),
            vector.call(i)
        );
    }

    #[test]
    fn stripped_dual_representations_keep_the_dind_wrapper() {
        let base =
            dualizable_representation_value("R", "tydenso_stripped_dual_representation_test");
        let base_atom = atom_from_value(&base, "spenso").unwrap();
        let AtomView::Fun(base_representation) = base_atom.as_view() else {
            panic!("base representation should be an unwrapped function call");
        };
        assert_eq!(base_representation.get_symbol().get_stripped_name(), "R");
        assert_eq!(base_representation.get_nargs(), 1);

        let Value::Map(mut representation) = base else {
            unreachable!();
        };
        representation
            .iter_mut()
            .find(|(key, _)| key == &Value::Text("is-dual".to_owned()))
            .unwrap()
            .1 = Value::Bool(true);

        let atom = atom_from_value(&Value::Map(representation), "spenso").unwrap();
        let AtomView::Fun(dual) = atom.as_view() else {
            panic!("dual representation should be a dind call");
        };
        assert_eq!(dual.get_symbol().get_stripped_name(), "dind");
        assert_eq!(dual.get_nargs(), 1);
        let AtomView::Fun(representation) = dual.iter().next().unwrap() else {
            panic!("dind should wrap the stripped representation call");
        };
        assert_eq!(representation.get_symbol().get_stripped_name(), "R");
        assert_eq!(representation.get_nargs(), 1);
    }

    #[test]
    fn representation_index_rows_are_validated_and_registered() {
        let bottom =
            representation_value_with_row("Bottom", vec![Value::Text("i".to_owned())], "bottom");
        let atom = atom_from_value(&bottom, "spenso").unwrap();
        let AtomView::Fun(representation) = atom.as_view() else {
            panic!("representation should be a function atom");
        };
        assert_eq!(
            spenso::structure::representation::RepresentationMetadata::from_symbol(
                representation.get_symbol(),
            )
            .unwrap()
            .index_row,
            IndexRow::Bottom
        );

        let invalid =
            representation_value_with_row("Invalid", vec![Value::Text("i".to_owned())], "middle");
        assert!(
            atom_from_value(&invalid, "spenso")
                .unwrap_err()
                .contains("index-row must be \"top\" or \"bottom\"")
        );
    }

    #[test]
    fn missing_index_row_defaults_only_the_canonical_bispinor_to_bottom() {
        let descriptor = Vec::<(Value, Value)>::new();
        assert_eq!(
            representation_index_row(&descriptor, "spenso::bis").unwrap(),
            IndexRow::Bottom
        );
        assert_eq!(
            representation_index_row(&descriptor, "example::bis").unwrap(),
            IndexRow::Top
        );
    }

    #[test]
    fn custom_palette_sidecar_round_trips_without_visual_or_identity_data() {
        let name = "SidecarPalette";
        let qualified = format!("tydenso_palette_registration_test::{name}");
        let descriptor = representation_value_with_row(
            name,
            vec![
                display_index_value(DISPLAY_INDEX_VERSION, &Value::Text("mu".to_owned())),
                display_index_value(DISPLAY_INDEX_VERSION, &mu_one_ast()),
            ],
            "bottom",
        );
        let payload = construct(&value_bytes(&descriptor)).unwrap();
        let key = AttachmentKey::new(
            REPRESENTATION_ATTACHMENT_SCHEMA,
            REPRESENTATION_ATTACHMENT_VERSION,
            qualified.as_bytes().to_vec(),
        )
        .unwrap();
        let parsed = parse_payload(&payload).unwrap();
        let data = parsed.attachment(&key).expect("custom sidecar");
        let Value::Array(fields) = decode_cbor_exact(data, "sidecar").unwrap() else {
            panic!("sidecar DATA should be an array");
        };
        assert_eq!(
            fields.len(),
            3,
            "DATA is class, palette, and preferred index row"
        );
        let declaration = decode_representation_declaration(data).unwrap();
        assert_eq!(declaration.class, PortableRepresentationClass::SelfDual);
        assert_eq!(declaration.index_row, IndexRow::Bottom);
        assert_eq!(
            declaration
                .index_palette
                .resolve(1)
                .unwrap()
                .to_native_string(),
            "mu"
        );
        assert_eq!(
            declaration
                .index_palette
                .resolve(2)
                .unwrap()
                .to_native_string(),
            "mu_(1)"
        );

        let round_tripped = cook_indices(&payload).unwrap();
        let round_tripped = parse_payload(&round_tripped).unwrap();
        assert_eq!(round_tripped.attachment(&key), Some(data));
    }

    #[test]
    fn minkowski_descriptor_uses_its_local_inline_metric_class() {
        let descriptor = cbor_map([
            ("kind", Value::Text("representation".to_owned())),
            ("name", Value::Text("mink".to_owned())),
            ("namespace", Value::Text("spenso".to_owned())),
            ("dimension", Value::Integer(4.into())),
            ("self-dual", Value::Bool(true)),
            (
                "indices",
                Value::Array(
                    [
                        "mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega",
                    ]
                    .into_iter()
                    .map(|label| Value::Text(label.to_owned()))
                    .collect(),
                ),
            ),
        ]);
        let payload = construct(&value_bytes(&descriptor)).unwrap();
        let key = AttachmentKey::new(
            REPRESENTATION_ATTACHMENT_SCHEMA,
            REPRESENTATION_ATTACHMENT_VERSION,
            b"spenso::mink".to_vec(),
        )
        .unwrap();
        let parsed = parse_payload(&payload).unwrap();
        let declaration =
            decode_representation_declaration(parsed.attachment(&key).unwrap()).unwrap();
        assert_eq!(declaration.class, PortableRepresentationClass::InlineMetric);
        assert_eq!(declaration.index_row, IndexRow::Top);
        assert_eq!(
            declaration.index_palette.resolve(1),
            Some(IndexDisplay::symbol("mu").unwrap())
        );
        assert_eq!(
            declaration.index_palette.resolve(5),
            Some(IndexDisplay::symbol("lambda").unwrap())
        );
        assert_eq!(
            declaration.index_palette.resolve(9),
            Some(
                IndexDisplay::symbol("mu")
                    .unwrap()
                    .with_bottom(IndexDisplay::Number(1))
            )
        );
    }

    #[test]
    fn raw_representation_conflict_is_rejected_before_registration_or_import() {
        let name = "tydenso_sidecar_raw_conflict_test::R";
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(name)).is_none());
        let numeric = RepresentationDeclaration {
            class: PortableRepresentationClass::SelfDual,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Top,
        };
        let dual = RepresentationDeclaration {
            class: PortableRepresentationClass::Dualizable,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Top,
        };
        let x = Atom::var(parse_symbol("x", "tydenso_sidecar_raw_conflict_test", None).unwrap());
        let h = Atom::var(parse_symbol("h", "tydenso_sidecar_raw_conflict_test", None).unwrap());
        let first = symbolica_typst_plugin::payload::encode_atom_with_attachments(
            &x,
            [representation_attachment(name, &numeric)],
        )
        .unwrap();
        let second = symbolica_typst_plugin::payload::encode_atom_with_attachments(
            &h,
            [representation_attachment(name, &dual)],
        )
        .unwrap();

        assert!(
            wrap_indices(&first, &second)
                .unwrap_err()
                .contains("conflicting data for attachment")
        );
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(name)).is_none());
    }

    #[test]
    fn math_display_preflight_failure_does_not_register_representations() {
        let namespace = "tydenso_atomic_registry_preflight_test";
        let representation_name = format!("{namespace}::R");
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(&representation_name)).is_none());

        let representation = RepresentationDeclaration {
            class: PortableRepresentationClass::SelfDual,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Top,
        };
        let expected_display = IndexDisplay::symbol("preflight-expected").unwrap();
        let conflicting_display = IndexDisplay::symbol("preflight-conflicting").unwrap();
        let display_name =
            canonical_math_display_symbol_name(&expected_display, namespace).unwrap();
        SymbolBuilder::new(NamespacedSymbol::parse(&display_name))
            .with_tags([SPENSO_TAG.index.clone()])
            .with_user_data(conflicting_display.symbol_user_data())
            .build()
            .unwrap();

        let display = MathDisplayDeclaration::new(expected_display).unwrap();
        let atom = Atom::var(parse_symbol("x", namespace, None).unwrap());
        let payload = symbolica_typst_plugin::payload::encode_atom_with_attachments(
            &atom,
            [
                representation_attachment(&representation_name, &representation),
                spenso::portable_payload::math_display_attachment(&display_name, &display).unwrap(),
            ],
        )
        .unwrap();

        let error = decode_atom(&payload, "atomic registry preflight payload").unwrap_err();
        assert!(error.contains("already exists with conflicting metadata"));
        assert!(
            Symbol::get_symbol(NamespacedSymbol::parse(&representation_name)).is_none(),
            "representation registration must wait until math-display preflight succeeds"
        );
    }

    #[test]
    fn malformed_native_header_is_rejected_before_registry_mutation() {
        let (mut payload, representation_name, display_name) =
            unregistered_registry_payload("tydenso_malformed_native_header_registry_test");
        let atom_offset = {
            let parsed = parse_payload(&payload).unwrap();
            parsed.atom_bytes().as_ptr() as usize - payload.as_ptr() as usize
        };
        payload[atom_offset] ^= 1;

        let error = decode_atom(&payload, "malformed native header payload").unwrap_err();
        assert!(error.contains("wrong Symbolica magic"));
        assert_registry_symbols_absent(&representation_name, &display_name);
    }

    #[test]
    fn outer_trailing_byte_is_rejected_before_registry_mutation() {
        let (mut payload, representation_name, display_name) =
            unregistered_registry_payload("tydenso_outer_trailing_byte_registry_test");
        payload.push(0);

        let error = decode_atom(&payload, "outer trailing byte payload").unwrap_err();
        assert!(error.contains("trailing bytes"));
        assert_registry_symbols_absent(&representation_name, &display_name);
    }

    #[test]
    fn unsupported_representation_attachment_versions_fail_preflight() {
        let name = "tydenso_sidecar_future_version_test::R";
        let declaration = RepresentationDeclaration {
            class: PortableRepresentationClass::SelfDual,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Top,
        };
        let attachment = Attachment::new(
            AttachmentKey::new(
                REPRESENTATION_ATTACHMENT_SCHEMA,
                REPRESENTATION_ATTACHMENT_VERSION + 1,
                name.as_bytes().to_vec(),
            )
            .unwrap(),
            encode_representation_declaration(&declaration).unwrap(),
        )
        .unwrap();
        let atom =
            Atom::var(parse_symbol("x", "tydenso_sidecar_future_version_test", None).unwrap());
        let payload =
            symbolica_typst_plugin::payload::encode_atom_with_attachments(&atom, [attachment])
                .unwrap();

        let error = decode_atom(&payload, "future representation payload").unwrap_err();
        assert!(error.contains(&format!(
            "unsupported spenso.representation attachment version {}",
            REPRESENTATION_ATTACHMENT_VERSION + 1
        )));
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(name)).is_none());
    }

    #[test]
    fn unary_and_list_outputs_preserve_unknown_and_referenced_representation_sidecars() {
        let namespace = "tydenso_sidecar_fanout_test";
        let representation = dualizable_representation_value("R", namespace);
        let expression = tensor_value(
            "T",
            namespace,
            vec![
                slot_value(representation.clone(), "i", false),
                slot_value(representation, "j", true),
            ],
        );
        let payload = construct(&value_bytes(&expression)).unwrap();
        let (unknown_key, unknown) = unknown_attachment(b"fanout", b"preserve me");
        let payload = add_attachment(&payload, unknown);
        let rep_key = AttachmentKey::new(
            REPRESENTATION_ATTACHMENT_SCHEMA,
            REPRESENTATION_ATTACHMENT_VERSION,
            format!("{namespace}::R").into_bytes(),
        )
        .unwrap();

        let algebra = |expr: &[u8]| simplify_algebra(expr, &value_bytes(&cbor_map([])));
        for unary in [cook_indices, contract, algebra] {
            let result = unary(&payload).unwrap();
            let imported = decode_atom(&result, "unary result").unwrap();
            assert_eq!(imported, decode_atom(&payload, "source").unwrap());
            let result = parse_payload(&result).unwrap();
            assert_eq!(
                result.attachment(&unknown_key),
                Some(b"preserve me".as_slice())
            );
            assert!(result.attachment(&rep_key).is_some());
        }

        let fanout = list_dangling(&payload).unwrap();
        let Value::Array(outputs) = decode_cbor_exact(&fanout, "fanout").unwrap() else {
            panic!("list_dangling should return an array");
        };
        assert_eq!(outputs.len(), 2);
        for output in outputs {
            let Value::Bytes(output) = output else {
                panic!("fanout entry should be an Atom payload");
            };
            let parsed = parse_payload(&output).unwrap();
            assert_eq!(
                parsed.attachment(&unknown_key),
                Some(b"preserve me".as_slice())
            );
            assert!(parsed.attachment(&rep_key).is_some());
        }
    }

    #[test]
    fn multi_input_operation_merges_attachment_contexts_before_import() {
        let namespace = "tydenso_sidecar_multi_input_test";
        let representation = representation_value("R", vec![Value::Text("mu".to_owned())]);
        let expression = tensor_value("T", namespace, vec![slot_value(representation, "i", false)]);
        let expr = construct(&value_bytes(&expression)).unwrap();
        let (expr_key, expr_unknown) = unknown_attachment(b"multi-expr", b"expr-data");
        let expr = add_attachment(&expr, expr_unknown);

        let header_atom =
            Atom::var(parse_symbol("wrap", "tydenso_sidecar_multi_input_test", None).unwrap());
        // Duplicate the expression's representation declaration in the second
        // input: identical raw entries must merge, not count twice or conflict.
        let expr_attachments = parse_payload(&expr).unwrap().attachment_set();
        let header = encode_atom_from_set(&header_atom, &expr_attachments).unwrap();
        let (header_key, header_unknown) = unknown_attachment(b"multi-header", b"header-data");
        let header = add_attachment(&header, header_unknown);

        let output = wrap_indices(&expr, &header).unwrap();
        let parsed = parse_payload(&output).unwrap();
        assert_eq!(parsed.attachment(&expr_key), Some(b"expr-data".as_slice()));
        assert_eq!(
            parsed.attachment(&header_key),
            Some(b"header-data".as_slice())
        );
        assert!(parsed.attachments().iter().any(|attachment| {
            attachment.schema() == REPRESENTATION_ATTACHMENT_SCHEMA
                && attachment.version() == REPRESENTATION_ATTACHMENT_VERSION
        }));
    }

    #[test]
    fn from_ast_preflights_embedded_representation_attachments() {
        let namespace = "tydenso_sidecar_ast_test";
        let representation = dualizable_representation_value("R", namespace);
        let payload = construct(&value_bytes(&representation)).unwrap();
        let (unknown_key, unknown) = unknown_attachment(b"ast", b"ast-data");
        let payload = add_attachment(&payload, unknown);
        let ast = ast_node(
            "semantic-metadata",
            vec![Value::Text("visible".to_owned())],
            vec![(
                "value",
                cbor_map([
                    ("protocol", Value::Text("symbolica".to_owned())),
                    ("version", Value::Integer(1.into())),
                    ("kind", Value::Text("atom".to_owned())),
                    ("atom", Value::Bytes(payload)),
                ]),
            )],
        );
        let output = from_ast(
            &value_bytes(&ast),
            &value_bytes(&Value::Text(namespace.to_owned())),
        )
        .unwrap();
        let parsed = parse_payload(&output).unwrap();
        assert_eq!(
            parsed.attachment(&unknown_key),
            Some(b"ast-data".as_slice())
        );
        let rep_key = AttachmentKey::new(
            REPRESENTATION_ATTACHMENT_SCHEMA,
            REPRESENTATION_ATTACHMENT_VERSION,
            format!("{namespace}::R").into_bytes(),
        )
        .unwrap();
        assert!(parsed.attachment(&rep_key).is_some());
    }

    #[test]
    fn from_ast_preserves_canonical_gamma_argument_order() {
        initialize_tydenso();
        let call = |head, args| ast_node(head, args, vec![]);
        let bispinor_a = call(
            "bis",
            vec![Value::Integer(4.into()), Value::Text("a".to_owned())],
        );
        let bispinor_b = call(
            "bis",
            vec![Value::Integer(4.into()), Value::Text("b".to_owned())],
        );
        let lorentz_mu = call(
            "mink",
            vec![Value::Integer(4.into()), Value::Text("mu".to_owned())],
        );
        let ast = ast_node(
            "call",
            vec![],
            vec![
                ("fn", Value::Text("gamma".to_owned())),
                (
                    "body",
                    ast_node("arg", vec![bispinor_a, bispinor_b, lorentz_mu], vec![]),
                ),
            ],
        );

        let payload = from_ast(
            &value_bytes(&ast),
            &value_bytes(&Value::Text("spenso".to_owned())),
        )
        .unwrap();
        let parsed = decode_atom(&payload, "canonical gamma AST").unwrap();
        let gamma = parse_symbol("gamma", "spenso", None).unwrap();
        let bis = parse_symbol("bis", "spenso", None).unwrap();
        let mink = parse_symbol("mink", "spenso", None).unwrap();
        assert_eq!(
            parsed,
            gamma.call_args([
                bis.call_args([
                    Atom::num(4),
                    Atom::var(parse_symbol("a", "spenso", None).unwrap()),
                ]),
                bis.call_args([
                    Atom::num(4),
                    Atom::var(parse_symbol("b", "spenso", None).unwrap()),
                ]),
                mink.call_args([
                    Atom::num(4),
                    Atom::var(parse_symbol("mu", "spenso", None).unwrap()),
                ]),
            ])
        );
    }

    type Options = Vec<(&'static str, Value)>;

    fn text(value: &str) -> Value {
        Value::Text(value.to_owned())
    }

    fn symbol_payload(name: &str, namespace: &str) -> Value {
        let symbol = parse_symbol(name, namespace, None).unwrap();
        Value::Bytes(encode_atom(&Atom::var(symbol)).unwrap())
    }

    fn algebra(expr: &Atom, options: Options) -> Result<Atom, String> {
        let output = simplify_algebra(
            &encode_atom(expr).unwrap(),
            &value_bytes(&cbor_map(options)),
        )?;
        Ok(decode_atom(&output, "simplify-algebra result").unwrap())
    }

    /// Only structural contractions.
    fn structural(options: Options) -> Options {
        [
            vec![("gamma", Value::Bool(false)), ("color", Value::Bool(false))],
            options,
        ]
        .concat()
    }

    /// A Dirac trace, a color trace, and their values.
    fn dirac_and_color_loops() -> [Atom; 4] {
        initialize_tydenso();
        let [mu, nu] = [1, 2].map(|index| mink!(4, Atom::num(index)));
        let [a, b] = [1, 2].map(|index| coad!(8, Atom::num(index)));
        [
            trace!(bis!(4), gamma!(&mu), gamma!(&nu)),
            trace!(cof!(3), color_t!(&a), color_t!(&b)),
            g!(mu, nu) * 4,
            g!(a, b) * color_idx!(2, cof!(3)),
        ]
    }

    /// The BMHV spaces of one test, as symbols and as options.
    fn bmhv(namespace: &str, options: Options) -> (BmhvSpaces, Options) {
        initialize_tydenso();
        let [full, hat] = ["d", "dh"].map(|name| parse_symbol(name, namespace, None).unwrap());
        let scheme = vec![
            ("gamma-scheme", text("bmhv")),
            ("bmhv-dimension", symbol_payload("d", namespace)),
            ("bmhv-hat-dimension", symbol_payload("dh", namespace)),
        ];
        (
            BmhvSpaces::new(full, hat).unwrap(),
            [scheme, options].concat(),
        )
    }

    #[test]
    fn simplify_algebra_enables_dirac_and_color_identities_independently() {
        let [dirac, color, dirac_value, color_value] = dirac_and_color_loops();
        let both = &dirac * &color;
        let off = Value::Bool(false);
        for (options, expected) in [
            (vec![], &dirac_value * &color_value),
            (vec![("color", off.clone())], &dirac_value * &color),
            (vec![("gamma", off)], &dirac * &color_value),
            (structural(vec![]), both.clone()),
        ] {
            assert_eq!(
                algebra(&both, options.clone()).unwrap(),
                expected,
                "{options:?}"
            );
        }
    }

    #[test]
    fn simplify_algebra_defaults_match_the_native_settings() {
        let native = AlgebraSettings {
            epsilon: false,
            ..AlgebraSettings::hep()
        };
        let omitted = cbor_map([]);
        let explicit = cbor_map([
            ("gamma", Value::Bool(true)),
            ("color", Value::Bool(true)),
            ("epsilon", Value::Bool(false)),
            ("contract", text("fully")),
            ("collect-coefficients", Value::Bool(true)),
            ("collect-factors", Value::Bool(false)),
        ]);
        // Typst passes `none` for each option which the caller omits.
        let none = cbor_map(
            GAMMA_ALGEBRA_OPTIONS
                .into_iter()
                .chain(COLOR_ALGEBRA_OPTIONS)
                .chain([
                    "representations",
                    "epsilon-convention",
                    "max-steps-per-domain",
                ])
                .map(|name| (name, Value::Null)),
        );
        for options in [omitted, explicit, none] {
            let map = value_map(&options, "options").unwrap();
            assert_eq!(AlgebraOptions::from_map(map).unwrap().settings, native);
        }
    }

    #[test]
    fn simplify_algebra_options_select_the_native_settings() {
        let gamma = |update: fn(&mut GammaSimplifySettings)| {
            let mut settings = GammaSimplifySettings::default();
            update(&mut settings);
            AlgebraSettings {
                gamma: Some(settings),
                color: Some(ColorSimplifySettings::default()),
                ..Default::default()
            }
        };
        let color = |update: fn(&mut ColorSimplifySettings)| {
            let mut settings = ColorSimplifySettings::default();
            update(&mut settings);
            AlgebraSettings {
                gamma: Some(GammaSimplifySettings::default()),
                color: Some(settings),
                ..Default::default()
            }
        };
        let shared = |update: fn(&mut AlgebraSettings)| {
            let mut settings = gamma(|_| ());
            update(&mut settings);
            settings
        };
        let (on, off) = (Value::Bool(true), Value::Bool(false));
        for (key, value, expected) in [
            ("epsilon", on.clone(), shared(|s| s.epsilon = true)),
            (
                "contract",
                text("minimal"),
                shared(|s| s.contract = AlgebraContraction::Minimal),
            ),
            (
                "contract",
                text("dots"),
                shared(|s| s.contract = AlgebraContraction::Dots),
            ),
            (
                "contract",
                text("none"),
                shared(|s| s.contract = AlgebraContraction::None),
            ),
            (
                "collect-coefficients",
                off.clone(),
                shared(|s| s.collect_coefficients = false),
            ),
            (
                "collect-factors",
                on.clone(),
                shared(|s| s.collect_factors = true),
            ),
            (
                "max-steps-per-domain",
                Value::Integer(3.into()),
                shared(|s| s.max_passes = Some(3)),
            ),
            (
                "epsilon-convention",
                text("imaginary-minus"),
                shared(|s| s.epsilon_convention = EpsilonConvention::ImaginaryMinus),
            ),
            (
                "epsilon-convention",
                text("imaginary-plus"),
                shared(|s| s.epsilon_convention = EpsilonConvention::ImaginaryPlus),
            ),
            (
                "epsilon-convention",
                text("real-plus"),
                shared(|s| s.epsilon_convention = EpsilonConvention::RealPlus),
            ),
            (
                "epsilon-convention",
                text("real-minus"),
                shared(|s| s.epsilon_convention = EpsilonConvention::RealMinus),
            ),
            (
                "gamma-output",
                text("reduced"),
                gamma(|s| s.output = GammaOutput::Reduced),
            ),
            (
                "gamma-output",
                text("chains"),
                gamma(|s| s.output = GammaOutput::Chains),
            ),
            (
                "gamma-ordering",
                text("repeated-pairs"),
                gamma(|s| s.chain_ordering = GammaChainOrdering::RepeatedPairs),
            ),
            (
                "gamma-ordering",
                text("canonical"),
                gamma(|s| s.chain_ordering = GammaChainOrdering::Canonical),
            ),
            (
                "gamma-evaluate-traces",
                off.clone(),
                gamma(|s| s.evaluate_traces = false),
            ),
            ("gamma0", on.clone(), gamma(|s| s.gamma0 = true)),
            ("gamma-conjugate", on.clone(), gamma(|s| s.conjugate = true)),
            (
                "gamma-expand-three-gamma-epsilon",
                on.clone(),
                gamma(|s| s.expand_three_gamma_epsilon = true),
            ),
            (
                "gamma-scheme",
                text("four-dimensional"),
                gamma(|s| s.scheme = GammaScheme::FourDimensional),
            ),
            (
                "gamma-scheme",
                text("anticommuting-gamma5-pairs"),
                gamma(|s| s.scheme = GammaScheme::AnticommutingGamma5Pairs),
            ),
            (
                "gamma-scheme",
                text("ndr"),
                gamma(|s| s.scheme = GammaScheme::Ndr),
            ),
            (
                "gamma-scheme",
                text("larin"),
                gamma(|s| s.scheme = GammaScheme::Larin),
            ),
            (
                "gamma-scheme",
                text("kks"),
                gamma(|s| s.scheme = GammaScheme::Kks),
            ),
            (
                "color-evaluate-traces",
                off.clone(),
                color(|s| s.evaluate_traces = false),
            ),
            (
                "color-expand-fierz",
                off,
                color(|s| s.expand_cross_chain_fierz = false),
            ),
            (
                "color-substitute-cof-dimension-invariants",
                on,
                color(|s| s.substitute_cof_dimension_invariants = true),
            ),
        ] {
            let options = cbor_map([(key, value)]);
            let decoded = AlgebraOptions::from_map(value_map(&options, "options").unwrap());
            assert_eq!(decoded.unwrap().settings, expected, "{options:?}");
        }
    }

    #[test]
    fn simplify_algebra_contraction_modes_control_structural_work() {
        initialize_tydenso();
        let [mu, nu] = [1, 2].map(|index| mink!(4, Atom::num(index)));
        let p = |port: &Atom| vector!(tydenso_algebra_p, port);
        let q = |port: &Atom| vector!(tydenso_algebra_q, port);
        let mode = |name| structural(vec![("contract", text(name))]);

        let product = p(&mu) * q(&mu);
        let compact = mink!(4);
        assert_eq!(
            algebra(&product, mode("dots")).unwrap(),
            dot!(p(&compact), q(&compact))
        );
        assert_eq!(
            algebra(&product, mode("fully")).unwrap(),
            algebra(&product, structural(vec![])).unwrap()
        );
        assert_eq!(algebra(&product, mode("none")).unwrap(), product);

        // A product of sums needs distribution before it can contract.
        let factored = (g!(&mu, &nu) + p(&mu) * q(&nu)) * (p(&mu) + q(&mu));
        assert_eq!(algebra(&factored, mode("minimal")).unwrap(), factored);
        assert_ne!(algebra(&factored, mode("fully")).unwrap(), factored);

        // Enabled identities keep their prerequisite contractions under "none".
        let dimension = parse_symbol("D", "tydenso_algebra_modes_test", None).unwrap();
        let gamma = gamma!(Minkowski {}.new_rep(dimension).to_symbolic([Atom::num(1)]));
        assert_eq!(
            algebra(
                &trace!(bis!(4), &gamma, &gamma),
                vec![("contract", text("none"))]
            )
            .unwrap(),
            Atom::var(dimension) * 4
        );
    }

    #[test]
    fn simplify_algebra_selects_builtin_and_custom_representations() {
        let namespace = "tydenso_algebra_selected_test";
        let custom = dualizable_representation_value("R", namespace);
        let slot = |index, dual| {
            atom_from_value(&slot_value(custom.clone(), index, dual), "spenso").unwrap()
        };
        let [mu, nu] = [1, 2].map(|index| mink!(4, Atom::num(index)));
        let vector = |port: &Atom| vector!(tydenso_algebra_selected_v, port);
        let custom_chain = g!(slot("i", false), slot("j", true)) * vector(&slot("j", false));
        let custom_value = vector(&slot("i", false));
        let mink_chain = g!(&mu, &nu) * vector(&nu);
        let mink_value = vector(&mu);
        let mink = cbor_map([
            ("kind", text("representation")),
            ("name", text("mink")),
            ("dimension", Value::Integer(4.into())),
            ("self-dual", Value::Bool(true)),
            (
                "indices",
                Value::Array(
                    [
                        "mu", "nu", "rho", "sigma", "lambda", "tau", "kappa", "omega",
                    ]
                    .map(text)
                    .to_vec(),
                ),
            ),
        ]);
        let both = &custom_chain * &mink_chain;
        for (representations, expected) in [
            (vec![], both.clone()),
            (vec![custom.clone()], &custom_value * &mink_chain),
            (vec![mink.clone()], &custom_chain * &mink_value),
            (vec![custom, mink], &custom_value * &mink_value),
        ] {
            let options = structural(vec![
                ("contract", text("selected")),
                ("representations", Value::Array(representations)),
            ]);
            assert_eq!(
                algebra(&both, options.clone()).unwrap(),
                expected,
                "{options:?}"
            );
        }
    }

    #[test]
    fn simplify_algebra_registers_representations_which_only_the_options_declare() {
        let namespace = "tydenso_algebra_option_representation_test";
        let name = format!("{namespace}::R");
        assert!(Symbol::get_symbol(NamespacedSymbol::parse(&name)).is_none());
        initialize_tydenso();
        let expression = vector!(tydenso_algebra_unselected, mink!(4, 1));
        let representation = dualizable_representation_value("R", namespace);
        assert_eq!(
            algebra(
                &expression,
                vec![
                    ("contract", text("selected")),
                    ("representations", Value::Array(vec![representation])),
                ]
            )
            .unwrap(),
            expression
        );
        let symbol = Symbol::get_symbol(NamespacedSymbol::parse(&name)).unwrap();
        assert!(LibraryRep::try_from_symbol_coerced(symbol).is_ok());
    }

    #[test]
    fn simplify_algebra_epsilon_conventions_scale_minkowski_identities() {
        initialize_tydenso();
        let slots = [1, 2, 3, 4].map(|index| mink!(4, Atom::num(index)));
        let minkowski = epsilon!(; &slots);
        let euclidean = epsilon!(euc!(3, 1), euc!(3, 2), euc!(3, 3));
        let factors = [
            vec![gamma5!()],
            slots.iter().map(|slot| gamma!(slot)).collect(),
        ]
        .concat();
        let axial = trace!(bis!(4); factors);
        for (convention, linear, pair) in [
            ("imaginary-minus", Atom::num(1), 24),
            ("imaginary-plus", Atom::num(-1), 24),
            ("real-plus", -Atom::i(), -24),
            ("real-minus", Atom::i(), -24),
        ] {
            let convention = ("epsilon-convention", text(convention));
            assert_eq!(
                algebra(&axial, vec![convention.clone()]).unwrap(),
                &minkowski * &linear * 4
            );
            let epsilon = structural(vec![("epsilon", Value::Bool(true)), convention]);
            assert_eq!(
                algebra(&(&minkowski * &minkowski), epsilon.clone()).unwrap(),
                Atom::num(pair)
            );
            assert_eq!(
                algebra(&(&euclidean * &euclidean), epsilon).unwrap(),
                Atom::num(6)
            );
        }
        // Epsilon pairs stay inert unless requested.
        let pair = &euclidean * &euclidean;
        assert_eq!(algebra(&pair, vec![]).unwrap(), pair);
    }

    #[test]
    fn simplify_algebra_gamma_options_change_chains_and_traces() {
        let [dirac, _, dirac_value, _] = dirac_and_color_loops();
        for (key, value) in [
            ("gamma-output", text("chains")),
            ("gamma-evaluate-traces", Value::Bool(false)),
        ] {
            assert_eq!(algebra(&dirac, vec![(key, value)]).unwrap(), dirac);
        }
        assert_eq!(
            algebra(&dirac, vec![("gamma-output", text("reduced"))]).unwrap(),
            dirac_value
        );

        let [a, b] = [1, 2].map(|index| bis!(4, Atom::num(index)));
        let [mu, nu, rho] = [1, 2, 3].map(|index| mink!(4, Atom::num(index)));
        let descending = chain!(&a, &b, gamma!(&nu), gamma!(&mu));
        assert_eq!(algebra(&descending, vec![]).unwrap(), descending);
        assert_eq!(
            algebra(&descending, vec![("gamma-ordering", text("canonical"))])
                .unwrap()
                .expand(),
            g!(&a, &b) * g!(&mu, &nu) * 2 - chain!(&a, &b, gamma!(&mu), gamma!(&nu))
        );
        let triple = chain!(&a, &b, gamma!(mu), gamma!(nu), gamma!(rho));
        let expanded = algebra(
            &triple,
            vec![("gamma-expand-three-gamma-epsilon", Value::Bool(true))],
        )
        .unwrap();
        assert!(expanded.contains_symbol(*EPSILON_SYMBOL));
    }

    #[test]
    fn simplify_algebra_schemes_differ_on_gamma5_and_hatted_gammas() {
        let (spaces, bmhv) = bmhv("tydenso_algebra_scheme_test", vec![]);
        let [mu, nu] = [1, 2].map(|index| spaces.hat_rep().to_symbolic([Atom::num(index)]));
        let word = trace!(bis!(4), gamma5!(), gamma!(&mu), gamma5!(), gamma!(&nu));
        let metric = g!(mu, nu) * 4;
        let scheme = |name| vec![("gamma-scheme", text(name))];
        assert_eq!(algebra(&word, bmhv).unwrap(), metric);
        assert_eq!(algebra(&word, scheme("four-dimensional")).unwrap(), word);
        for name in ["anticommuting-gamma5-pairs", "ndr"] {
            assert_eq!(algebra(&word, scheme(name)).unwrap(), -&metric, "{name}");
        }

        // Only an explicit reading point defines an odd trace in the KKS scheme.
        let slots = [1, 2, 3, 4].map(|index| mink!(4, Atom::num(index)));
        let axial = trace_ordered(
            bis!(4),
            [
                vec![gamma5!()],
                slots.iter().map(|slot| gamma!(slot)).collect(),
            ]
            .concat(),
        );
        assert_eq!(
            algebra(&axial, scheme("kks")).unwrap(),
            epsilon!(; &slots) * 4
        );
    }

    #[test]
    fn simplify_algebra_declares_four_dimensional_bmhv_vectors() {
        let namespace = "tydenso_algebra_four_dimensional_test";
        let (spaces, scheme) = bmhv(namespace, vec![]);
        let head = parse_tensor_symbol("p", namespace, &[], true).unwrap();
        let on = |rep: Atom| head.call(rep);
        let hatted = on(spaces.hat_rep().to_symbolic([]));
        let full = on(spaces.full_rep().to_symbolic([]));
        let barred = on(spaces.bar_rep().to_symbolic([]));
        let product = g!(&full, &full) + g!(&hatted, &hatted);
        let with = |vectors| [scheme.clone(), vec![("bmhv-four-dimensional", vectors)]].concat();

        assert_eq!(
            algebra(&product, with(Value::Array(vec![]))).unwrap(),
            algebra(&product, scheme.clone()).unwrap()
        );
        assert!(
            algebra(&product, scheme.clone())
                .unwrap()
                .contains_symbol(spaces.hat())
        );
        // The head itself, and the empty call by which Typst names a vector.
        for vector in [Atom::var(head), head.call_args(Vec::<Atom>::new())] {
            let vector = Value::Bytes(encode_atom(&vector).unwrap());
            assert_eq!(
                algebra(&product, with(Value::Array(vec![vector]))).unwrap(),
                g!(&barred, &barred)
            );
        }

        let error = |vector: Atom| {
            let vector = Value::Bytes(encode_atom(&vector).unwrap());
            algebra(&product, with(Value::Array(vec![vector]))).unwrap_err()
        };
        for expression in [full.clone(), Atom::var(head) + 1] {
            assert_eq!(
                error(expression),
                "bmhv-four-dimensional must be a symbol or a vector"
            );
        }
        // The empty calls by which Typst names a function and a tensor.
        let empty_call = |head: Symbol| head.call_args(Vec::<Atom>::new());
        let function = parse_symbol("notavector", namespace, None).unwrap();
        let tensor = parse_tensor_symbol("T", namespace, &[], false).unwrap();
        for (vector, name) in [
            (empty_call(function), "notavector"),
            (empty_call(tensor), "T"),
            (Atom::var(tensor), "T"),
        ] {
            assert_eq!(
                error(vector),
                format!(
                    "bmhv-four-dimensional must be a symbol or a vector, but \
                     {namespace}::{name} is not a vector"
                )
            );
        }
        // A plain symbol is a valid name, here of a vector which does not occur.
        let absent = symbol_payload("absent", namespace);
        assert_eq!(
            algebra(&product, with(Value::Array(vec![absent]))).unwrap(),
            algebra(&product, scheme.clone()).unwrap()
        );
    }

    #[test]
    fn simplify_algebra_collects_factors_and_stops_at_the_step_limit() {
        initialize_tydenso();
        let mu = mink!(4, 1);
        let [x, y] = ["x", "y"].map(|name| {
            Atom::var(parse_symbol(name, "tydenso_algebra_collect_test", None).unwrap())
        });
        let p = |port: &Atom| vector!(tydenso_algebra_p, port);
        let q = |port: &Atom| vector!(tydenso_algebra_q, port);
        let sum = (&x * p(&mu) + &y * p(&mu)) * q(&mu);
        let compact = mink!(4);
        let product = dot!(p(&compact), q(&compact));
        let dots = |factors| {
            let options = [
                ("contract", text("dots")),
                ("collect-factors", Value::Bool(factors)),
            ];
            algebra(&sum, options.to_vec()).unwrap()
        };
        assert_eq!(dots(true), (&x + &y) * &product);
        assert_eq!(dots(false).expand(), ((&x + &y) * &product).expand());

        let [dirac, _, dirac_value, _] = dirac_and_color_loops();
        let steps = |limit: i64| {
            let limit = Value::Integer(limit.into());
            algebra(&dirac, vec![("max-steps-per-domain", limit)]).unwrap()
        };
        assert_eq!(steps(0), dirac);
        assert_eq!(steps(100), dirac_value);
        assert_eq!(steps(MAX_STEPS_PER_DOMAIN.into()), dirac_value);
    }

    #[test]
    fn simplify_algebra_rejects_invalid_options_before_registry_mutation() {
        let (payload, representation_name, display_name) =
            unregistered_registry_payload("tydenso_algebra_invalid_options_test");
        let empty = || Value::Array(Vec::new());
        let (on, off) = (Value::Bool(true), Value::Bool(false));
        let symbol = |name| symbol_payload(name, "tydenso_algebra_invalid_symbol_test");
        let selected = ("contract", text("selected"));
        let bmhv = ("gamma-scheme", text("bmhv"));
        for (options, expected) in [
            (
                vec![("gama", on.clone())],
                "unknown simplify-algebra option \"gama\"",
            ),
            (
                vec![("gamma_scheme", text("ndr"))],
                "unknown simplify-algebra option",
            ),
            (vec![("gamma", text("yes"))], "gamma must be bool"),
            (vec![("color", Value::Null)], "color must be bool"),
            (
                vec![("epsilon", Value::Integer(1.into()))],
                "epsilon must be bool",
            ),
            (
                vec![("collect-coefficients", text("yes"))],
                "collect-coefficients must be bool",
            ),
            (
                vec![("collect-factors", text("yes"))],
                "collect-factors must be bool",
            ),
            (
                vec![("contract", text("all"))],
                "contract must be one of \"fully\"",
            ),
            // Typst's `none` is not the mode "none".
            (vec![("contract", Value::Null)], "contract must be text"),
            (
                vec![selected.clone()],
                "contract: \"selected\" requires representations",
            ),
            (
                vec![selected.clone(), ("representations", Value::Null)],
                "contract: \"selected\" requires representations",
            ),
            (
                vec![("representations", empty())],
                "representations requires contract: \"selected\"",
            ),
            (
                vec![("contract", text("dots")), ("representations", empty())],
                "representations requires contract: \"selected\"",
            ),
            (
                vec![selected.clone(), ("representations", text("mink"))],
                "representations must be an array",
            ),
            (
                vec![
                    selected.clone(),
                    ("representations", Value::Array(vec![text("mink")])),
                ],
                "representations entry must be a dictionary",
            ),
            (
                vec![
                    selected,
                    (
                        "representations",
                        Value::Array(vec![slot_value(
                            dualizable_representation_value("R", "tydenso_algebra_slot_test"),
                            "i",
                            false,
                        )]),
                    ),
                ],
                "representations must contain only representations",
            ),
            (
                vec![("gamma-output", text("dots"))],
                "gamma-output must be one of \"reduced\"",
            ),
            (
                vec![("gamma-ordering", text("repeated_pairs"))],
                "gamma-ordering must be one of \"repeated-pairs\"",
            ),
            (
                vec![("gamma-evaluate-traces", text("no"))],
                "gamma-evaluate-traces must be bool",
            ),
            (vec![("gamma0", text("no"))], "gamma0 must be bool"),
            (
                vec![("color-expand-fierz", text("no"))],
                "color-expand-fierz must be bool",
            ),
            (
                vec![("gamma-scheme", text("hv"))],
                "gamma-scheme must be one of \"four-dimensional\"",
            ),
            (
                vec![("epsilon-convention", text("real"))],
                "epsilon-convention must be one of \"imaginary-minus\"",
            ),
            (
                structural(vec![("epsilon-convention", text("real-plus"))]),
                "epsilon-convention requires gamma: true or epsilon: true",
            ),
            (
                vec![bmhv.clone()],
                "gamma-scheme: \"bmhv\" requires bmhv-dimension and bmhv-hat-dimension",
            ),
            (
                vec![bmhv.clone(), ("bmhv-dimension", symbol("d"))],
                "gamma-scheme: \"bmhv\" requires bmhv-dimension and bmhv-hat-dimension",
            ),
            (
                vec![
                    bmhv.clone(),
                    ("bmhv-dimension", text("d")),
                    ("bmhv-hat-dimension", symbol("dh")),
                ],
                "bmhv-dimension must be Atom payload bytes",
            ),
            (
                vec![("bmhv-dimension", symbol("d"))],
                "bmhv-dimension requires gamma-scheme: \"bmhv\"",
            ),
            (
                vec![
                    ("gamma-scheme", text("ndr")),
                    ("bmhv-hat-dimension", symbol("dh")),
                ],
                "bmhv-hat-dimension requires gamma-scheme: \"bmhv\"",
            ),
            (
                vec![("bmhv-four-dimensional", empty())],
                "bmhv-four-dimensional requires gamma-scheme: \"bmhv\"",
            ),
            (
                vec![
                    bmhv,
                    ("bmhv-dimension", symbol("d")),
                    ("bmhv-hat-dimension", symbol("dh")),
                    ("bmhv-four-dimensional", symbol("p")),
                ],
                "bmhv-four-dimensional must be an array",
            ),
            (
                vec![("max-steps-per-domain", Value::Integer((-1).into()))],
                "max-steps-per-domain must be a non-negative integer",
            ),
            (
                vec![("max-steps-per-domain", Value::Float(1.0))],
                "max-steps-per-domain must be a non-negative integer",
            ),
            (
                vec![("max-steps-per-domain", Value::Integer((1u64 << 32).into()))],
                "max-steps-per-domain must be at most 4294967295, got 4294967296",
            ),
            (
                vec![("max-steps-per-domain", Value::Integer(u64::MAX.into()))],
                "max-steps-per-domain must be at most 4294967295, got 18446744073709551615",
            ),
        ] {
            let error = simplify_algebra(&payload, &value_bytes(&cbor_map(options.clone())))
                .expect_err(&format!("{options:?} should be rejected"));
            assert!(error.contains(expected), "{options:?} gave {error:?}");
        }

        // An explicit value of a family option requires its family, even if the
        // value is the default.
        for (family, names) in [
            ("gamma", &GAMMA_ALGEBRA_OPTIONS[..]),
            ("color", &COLOR_ALGEBRA_OPTIONS),
        ] {
            for name in names {
                let options = cbor_map([(family, off.clone()), (name, off.clone())]);
                assert_eq!(
                    simplify_algebra(&payload, &value_bytes(&options)).unwrap_err(),
                    format!("{name} requires {family}: true")
                );
            }
        }

        assert!(
            simplify_algebra(&payload, &value_bytes(&text("gamma")))
                .unwrap_err()
                .contains("options must be a dictionary")
        );
        // An empty map, and a map which is valid by itself.
        let trailing = |mut options: Vec<u8>| {
            options.push(0xff);
            simplify_algebra(&payload, &options).unwrap_err()
        };
        assert_eq!(trailing(vec![0xa0]), "options has trailing bytes");
        assert_eq!(
            trailing(value_bytes(&cbor_map([("gamma", off.clone())]))),
            "options has trailing bytes"
        );
        // Neither value of a repeated option is preferred, even if they agree.
        for repeated in [&on, &off] {
            let options = cbor_map([("gamma", off.clone()), ("gamma", repeated.clone())]);
            assert_eq!(
                simplify_algebra(&payload, &value_bytes(&options)).unwrap_err(),
                "duplicate simplify-algebra option \"gamma\""
            );
        }
        let numeric_key = Value::Map(vec![(Value::Integer(1.into()), on)]);
        assert!(
            simplify_algebra(&payload, &value_bytes(&numeric_key))
                .unwrap_err()
                .contains("option names must be text")
        );
        assert_registry_symbols_absent(&representation_name, &display_name);
    }

    #[test]
    fn simplify_algebra_rejects_bmhv_dimensions_which_are_not_distinct_symbols() {
        let namespace = "tydenso_algebra_bmhv_symbol_test";
        let [dirac, ..] = dirac_and_color_loops();
        let d = Atom::var(parse_symbol("d", namespace, None).unwrap());
        let options = |hat: &Atom| {
            vec![
                ("gamma-scheme", text("bmhv")),
                ("bmhv-dimension", Value::Bytes(encode_atom(&d).unwrap())),
                (
                    "bmhv-hat-dimension",
                    Value::Bytes(encode_atom(hat).unwrap()),
                ),
            ]
        };
        assert!(
            algebra(&dirac, options(&d))
                .unwrap_err()
                .contains("must be different symbols")
        );
        assert_eq!(
            algebra(&dirac, options(&(&d - 4))).unwrap_err(),
            "bmhv-hat-dimension must be a symbol"
        );
    }

    #[test]
    fn simplify_algebra_rejects_bmhv_symbols_before_registering_the_expression() {
        let namespace = "tydenso_algebra_bmhv_registry_test";
        let (payload, representation_name, display_name) = unregistered_registry_payload(namespace);
        let symbol = |name| Atom::var(parse_symbol(name, namespace, None).unwrap());
        let options = |hat: &Atom, vectors: &[Atom]| {
            let bytes = |atom: &Atom| Value::Bytes(encode_atom(atom).unwrap());
            value_bytes(&cbor_map([
                ("gamma-scheme", text("bmhv")),
                ("bmhv-dimension", bytes(&symbol("d"))),
                ("bmhv-hat-dimension", bytes(hat)),
                (
                    "bmhv-four-dimensional",
                    Value::Array(vectors.iter().map(bytes).collect()),
                ),
            ]))
        };
        let call = parse_symbol("notavector", namespace, None)
            .unwrap()
            .call_args(Vec::<Atom>::new());
        for (hat, vectors, expected) in [
            (symbol("d"), vec![], "must be different symbols"),
            (
                symbol("d") - 4,
                vec![],
                "bmhv-hat-dimension must be a symbol",
            ),
            (symbol("dh"), vec![call], "is not a vector"),
            (
                symbol("dh"),
                vec![symbol("p"), symbol("p") + 1],
                "bmhv-four-dimensional must be a symbol or a vector",
            ),
        ] {
            let error = simplify_algebra(&payload, &options(&hat, &vectors)).unwrap_err();
            assert!(error.contains(expected), "{error}");
            assert_registry_symbols_absent(&representation_name, &display_name);
        }

        // The rejected calls leave the name free for a different declaration.
        let declaration = RepresentationDeclaration {
            class: PortableRepresentationClass::Dualizable,
            index_palette: IndexPalette::Numeric,
            index_row: IndexRow::Bottom,
        };
        let payload = symbolica_typst_plugin::payload::encode_atom_with_attachments(
            &symbol("x"),
            [representation_attachment(
                &representation_name,
                &declaration,
            )],
        )
        .unwrap();
        let output = simplify_algebra(&payload, &options(&symbol("dh"), &[symbol("p")])).unwrap();
        assert_eq!(
            decode_atom(&output, "simplify-algebra result").unwrap(),
            symbol("x")
        );
        let registered = Symbol::get_symbol(NamespacedSymbol::parse(&representation_name)).unwrap();
        assert_eq!(
            RepresentationDeclaration::from_symbol(registered).unwrap(),
            Some((representation_name, declaration))
        );
    }

    #[test]
    fn simplify_algebra_merges_attachments_of_symbol_options() {
        let (_, mut options) = bmhv("tydenso_algebra_attachment_test", vec![]);
        let [dirac, ..] = dirac_and_color_loops();
        let (key, attachment) = unknown_attachment(b"algebra-option", b"option-data");
        let (_, dimension) = &mut options[1];
        let Value::Bytes(payload) = dimension else {
            panic!("bmhv-dimension should be a payload");
        };
        *payload = add_attachment(payload, attachment);
        let output = simplify_algebra(
            &encode_atom(&dirac).unwrap(),
            &value_bytes(&cbor_map(options)),
        )
        .unwrap();
        assert_eq!(
            parse_payload(&output).unwrap().attachment(&key),
            Some(b"option-data".as_slice())
        );
    }
}
