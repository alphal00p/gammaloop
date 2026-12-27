//! The keys a version-2 file may use.
//!
//! Version 2 rejects every object key it does not define, at every level of the
//! file except inside `extensions` (tool-owned data, never interpreted). The
//! keys of each object are the field names (and aliases) that the typed
//! definition reads, taken from its `Deserialize` implementation, so the check
//! cannot drift from the reader. Maps whose keys are data (`representations`,
//! `components`, Laurent `terms` and `values`, `covariant_cut_multiplets`) are
//! not checked. A key that an object holds twice is not seen here: the JSON
//! reader has already kept the last one.

use serde::de::{self, DeserializeOwned, Deserializer, Visitor};
use serde_json::Value;

use super::declarations::{
    FlavourDefinition, FlavourMatrixDefinition, GaugeGroupDefinition, OperatorDefinition,
    RegularizationDefinition,
};
use super::laurent::LaurentDefinition;
use super::{
    CountertermConvention, CouplingDefinition, LorentzStructureDefinition, ModelDefinition,
    ModelFormFactorDefinition, ModelFunctionDefinition, Multiplet, Order, ParameterDefinition,
    ParticleDefinition, PropagatorDefinition, VertexRuleDefinition,
};
use crate::ModelValidationError;

/// An object of the file: the keys of its type and the objects nested in it.
struct Shape {
    fields: fn() -> &'static [&'static str],
    children: &'static [(&'static str, Shape)],
}

const fn shape<T: DeserializeOwned>(children: &'static [(&'static str, Shape)]) -> Shape {
    Shape {
        fields: fields_of::<T>,
        children,
    }
}

/// The objects of a version-2 file. A child that is a list is a list of such
/// objects. `extensions` is not listed: it is not checked.
const MODEL: Shape = shape::<ModelDefinition>(&[
    ("orders", shape::<Order>(&[])),
    ("parameters", shape::<ParameterDefinition>(&[])),
    (
        "particles",
        shape::<ParticleDefinition>(&[("multiplet", shape::<Multiplet>(&[]))]),
    ),
    ("propagators", shape::<PropagatorDefinition>(&[])),
    (
        "lorentz_structures",
        shape::<LorentzStructureDefinition>(&[]),
    ),
    (
        "couplings",
        shape::<CouplingDefinition>(&[("laurent", shape::<LaurentDefinition>(&[]))]),
    ),
    ("vertex_rules", shape::<VertexRuleDefinition>(&[])),
    ("functions", shape::<ModelFunctionDefinition>(&[])),
    ("form_factors", shape::<ModelFormFactorDefinition>(&[])),
    (
        "regularization",
        shape::<RegularizationDefinition>(&[(
            "counterterm_convention",
            shape::<CountertermConvention>(&[]),
        )]),
    ),
    ("gauge_groups", shape::<GaugeGroupDefinition>(&[])),
    (
        "flavour",
        shape::<FlavourDefinition>(&[("matrices", shape::<FlavourMatrixDefinition>(&[]))]),
    ),
    ("operators", shape::<OperatorDefinition>(&[])),
]);

/// Refuse the first key of a version-2 file that version 2 does not define.
///
/// A value of the wrong JSON type is left to the typed reader, which reports
/// it as a JSON error.
pub(super) fn check(model: &Value) -> Result<(), ModelValidationError> {
    check_value(model, &MODEL, "")
}

fn check_value(value: &Value, shape: &Shape, path: &str) -> Result<(), ModelValidationError> {
    match value {
        Value::Array(entries) => {
            for (index, entry) in entries.iter().enumerate() {
                check_object(entry, shape, &format!("{path}[{index}]"))?;
            }
            Ok(())
        }
        other => check_object(other, shape, path),
    }
}

fn check_object(value: &Value, shape: &Shape, path: &str) -> Result<(), ModelValidationError> {
    let Value::Object(object) = value else {
        return Ok(());
    };
    let known = (shape.fields)();
    // Name the entry by its `name` where it has one, for a readable path.
    let path = match object.get("name").and_then(Value::as_str) {
        Some(name) if !path.is_empty() => format!("{path} ('{name}')"),
        _ => path.to_owned(),
    };
    for key in object.keys() {
        if !known.contains(&key.as_str()) {
            return Err(ModelValidationError::UnknownKey {
                path: if path.is_empty() {
                    "the top level".to_owned()
                } else {
                    path
                },
                key: key.clone(),
            });
        }
    }
    for (key, child) in shape.children {
        if let Some(value) = object.get(*key) {
            let nested = if path.is_empty() {
                (*key).to_owned()
            } else {
                format!("{path}.{key}")
            };
            check_value(value, child, &nested)?;
        }
    }
    Ok(())
}

/// The field names (with aliases) a derived `Deserialize` of a struct reads.
///
/// Serde passes them to `Deserializer::deserialize_struct`; a deserializer
/// that only records them and stops gives them without any input.
fn fields_of<T: DeserializeOwned>() -> &'static [&'static str] {
    match T::deserialize(FieldProbe) {
        Err(Probe::Fields(fields)) => fields,
        _ => unreachable!("the definitions of the model file are structs"),
    }
}

struct FieldProbe;

#[derive(Debug)]
enum Probe {
    Fields(&'static [&'static str]),
    NotAStruct,
}

impl std::fmt::Display for Probe {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str("field probe")
    }
}

impl std::error::Error for Probe {}

impl de::Error for Probe {
    fn custom<M: std::fmt::Display>(_: M) -> Self {
        Self::NotAStruct
    }
}

impl<'de> Deserializer<'de> for FieldProbe {
    type Error = Probe;

    fn deserialize_any<V: Visitor<'de>>(self, _: V) -> Result<V::Value, Probe> {
        Err(Probe::NotAStruct)
    }

    fn deserialize_struct<V: Visitor<'de>>(
        self,
        _: &'static str,
        fields: &'static [&'static str],
        _: V,
    ) -> Result<V::Value, Probe> {
        Err(Probe::Fields(fields))
    }

    serde::forward_to_deserialize_any! {
        bool i8 i16 i32 i64 i128 u8 u16 u32 u64 u128 f32 f64 char str string
        bytes byte_buf option unit unit_struct newtype_struct seq tuple
        tuple_struct map enum identifier ignored_any
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_probe_reads_the_fields_and_aliases_of_a_definition() {
        let particle = fields_of::<ParticleDefinition>();
        for key in [
            "pdg_code",
            "goldstoneboson",
            "goldstone",
            "GoldstoneBoson",
            "source_of",
            "multiplet",
        ] {
            assert!(particle.contains(&key), "{key}");
        }
        assert!(fields_of::<VertexRuleDefinition>().contains(&"grassmann_order"));
        assert!(!fields_of::<VertexRuleDefinition>().contains(&"grassman_order"));
        assert!(fields_of::<ModelDefinition>().contains(&"schema_version"));
    }

    #[test]
    fn every_listed_child_is_a_field_of_its_parent() {
        // Each child names a field of its parent, so a renamed field cannot
        // leave its objects unchecked.
        fn walk(shape: &Shape) {
            for (key, child) in shape.children {
                assert!((shape.fields)().contains(key), "{key}");
                walk(child);
            }
        }
        walk(&MODEL);
    }
}
