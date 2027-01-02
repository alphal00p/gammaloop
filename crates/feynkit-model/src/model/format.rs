//! Version and key checks at the model JSON boundary.

use std::collections::BTreeSet;
use std::fmt::{Formatter, Result as FmtResult};

use serde::de::value::Error as ValueError;
use serde::de::{
    DeserializeOwned, DeserializeSeed, Error, IgnoredAny, MapAccess, SeqAccess, Visitor,
};
use serde::{Deserialize, Deserializer, forward_to_deserialize_any};
use serde_json::{Deserializer as JsonDeserializer, Error as JsonError};

use super::{
    CouplingDefinition, LorentzStructureDefinition, ModelDefinition, ModelFormFactorDefinition,
    ModelFunctionDefinition, Order, ParameterDefinition, ParticleDefinition, PropagatorDefinition,
    VertexRuleDefinition,
};
use crate::ModelError;

/// The version of the model file format read here, and that of a file that names none.
pub(super) const SCHEMA_VERSION: u32 = 1;

pub(super) const fn schema_version() -> u32 {
    SCHEMA_VERSION
}

fn check_version(found: u32) -> Result<u32, ModelError> {
    if found == SCHEMA_VERSION {
        Ok(found)
    } else {
        Err(ModelError::UnsupportedSchemaVersion {
            expected: SCHEMA_VERSION,
            found,
        })
    }
}

/// Read the `schema_version` of a model definition.
///
/// The definition is read key by key, so an unknown key that stands before the version is
/// reported first. [`read_error`] looks ahead where the whole text is at hand.
pub(super) fn supported_version<'de, D>(deserializer: D) -> Result<u32, D::Error>
where
    D: Deserializer<'de>,
{
    check_version(u32::deserialize(deserializer)?).map_err(D::Error::custom)
}

/// The part of a model file that is read whatever its version.
#[derive(Deserialize)]
#[serde(expecting = "a model object")]
struct Header {
    #[serde(default = "schema_version")]
    schema_version: u32,
}

/// The error for a model text that could not be read as a definition.
///
/// A file of another version is reported as such, and not by the first key that this version
/// does not have.
pub(super) fn read_error(json: &str, error: JsonError) -> ModelError {
    serde_json::from_str(json)
        .ok()
        .and_then(|Header { schema_version }| check_version(schema_version).err())
        .unwrap_or_else(|| error.into())
}

/// See [`Model::check_json_keys`](super::Model::check_json_keys).
pub(super) fn check_keys(json: &str) -> Result<(), ModelError> {
    let Header { schema_version } = serde_json::from_str(json)?;
    check_version(schema_version)?;
    // The header was read from the whole text, so nothing can follow the model object.
    Level::Model.deserialize(&mut JsonDeserializer::from_str(json))?;
    Ok(())
}

type Keys = &'static [&'static str];

/// The place of a value in a model file, which decides about the keys below it.
#[derive(Clone, Copy)]
enum Level {
    Model,
    /// A list of the model, whose entries accept these keys.
    List(Keys),
    Entry(Keys),
    /// Anything else. It is skipped.
    Value,
}

impl Level {
    fn below(self, key: &str) -> Self {
        match (self, key) {
            (Self::Model, "orders") => Self::List(accepted_keys::<Order>()),
            (Self::Model, "parameters") => Self::List(accepted_keys::<ParameterDefinition>()),
            (Self::Model, "particles") => Self::List(accepted_keys::<ParticleDefinition>()),
            (Self::Model, "propagators") => Self::List(accepted_keys::<PropagatorDefinition>()),
            (Self::Model, "lorentz_structures") => {
                Self::List(accepted_keys::<LorentzStructureDefinition>())
            }
            (Self::Model, "couplings") => Self::List(accepted_keys::<CouplingDefinition>()),
            (Self::Model, "vertex_rules") => Self::List(accepted_keys::<VertexRuleDefinition>()),
            (Self::Model, "functions") => Self::List(accepted_keys::<ModelFunctionDefinition>()),
            (Self::Model, "form_factors") => {
                Self::List(accepted_keys::<ModelFormFactorDefinition>())
            }
            _ => Self::Value,
        }
    }
}

impl<'de> DeserializeSeed<'de> for Level {
    type Value = ();

    fn deserialize<D: Deserializer<'de>>(self, deserializer: D) -> Result<(), D::Error> {
        match self {
            Self::Value => IgnoredAny::deserialize(deserializer).map(drop),
            Self::Model | Self::List(_) | Self::Entry(_) => deserializer.deserialize_any(self),
        }
    }
}

impl<'de> Visitor<'de> for Level {
    type Value = ();

    fn expecting(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str("a JSON value")
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<(), A::Error> {
        let accepted = match self {
            Self::Model => accepted_keys::<ModelDefinition>(),
            Self::Entry(accepted) => accepted,
            Self::List(_) | Self::Value => return IgnoredAny.visit_map(map).map(drop),
        };
        let mut seen = BTreeSet::new();
        // A key with an escape sequence cannot be borrowed from the text.
        while let Some(key) = map.next_key::<String>()? {
            let Some(name) = accepted.iter().find(|name| **name == key) else {
                return Err(A::Error::unknown_field(&key, accepted));
            };
            if !seen.insert(name) {
                return Err(A::Error::duplicate_field(name));
            }
            map.next_value_seed(self.below(&key))?;
        }
        Ok(())
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut sequence: A) -> Result<(), A::Error> {
        let entry = match self {
            Self::List(accepted) => Self::Entry(accepted),
            Self::Model | Self::Entry(_) | Self::Value => Self::Value,
        };
        while sequence.next_element_seed(entry)?.is_some() {}
        Ok(())
    }

    // A scalar in place of an object or a list has no keys to check.

    fn visit_bool<E: Error>(self, _: bool) -> Result<(), E> {
        Ok(())
    }

    fn visit_i64<E: Error>(self, _: i64) -> Result<(), E> {
        Ok(())
    }

    fn visit_u64<E: Error>(self, _: u64) -> Result<(), E> {
        Ok(())
    }

    fn visit_f64<E: Error>(self, _: f64) -> Result<(), E> {
        Ok(())
    }

    fn visit_str<E: Error>(self, _: &str) -> Result<(), E> {
        Ok(())
    }

    fn visit_unit<E: Error>(self) -> Result<(), E> {
        Ok(())
    }
}

/// The keys that the derived reader of a definition accepts, with their aliases.
fn accepted_keys<T: DeserializeOwned>() -> Keys {
    let mut keys: Keys = &[];
    // A derived reader passes its keys on before it reads anything. There is nothing to read
    // here, so that the only result is an error.
    let _ = T::deserialize(KeyList(&mut keys));
    keys
}

/// A deserializer without data that keeps the keys of the struct it is asked for.
struct KeyList<'a>(&'a mut Keys);

impl<'de> Deserializer<'de> for KeyList<'_> {
    type Error = ValueError;

    fn deserialize_struct<V: Visitor<'de>>(
        self,
        _name: &'static str,
        fields: Keys,
        visitor: V,
    ) -> Result<V::Value, Self::Error> {
        *self.0 = fields;
        self.deserialize_any(visitor)
    }

    fn deserialize_any<V: Visitor<'de>>(self, _visitor: V) -> Result<V::Value, Self::Error> {
        Err(Self::Error::custom("there is no value to read"))
    }

    forward_to_deserialize_any! {
        bool i8 i16 i32 i64 i128 u8 u16 u32 u64 u128 f32 f64 char str string bytes byte_buf
        option unit unit_struct newtype_struct seq tuple tuple_struct map enum identifier
        ignored_any
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The keys of the model object that hold no list of definitions. Their values are skipped.
    const PLAIN_KEYS: [&str; 6] = [
        "name",
        "restriction",
        "covariant_cut_multiplets",
        "schema_version",
        "raw_ufo",
        "raw_ufo_error",
    ];

    #[test]
    fn every_key_of_the_model_object_is_a_checked_list_or_a_plain_value() {
        let accepted = accepted_keys::<ModelDefinition>();
        for key in PLAIN_KEYS {
            assert!(accepted.contains(&key), "`{key}` is not a key of a model");
        }
        for key in accepted {
            let entry_keys = match Level::Model.below(key) {
                Level::List(entry_keys) => entry_keys,
                _ => &[],
            };
            assert_ne!(
                PLAIN_KEYS.contains(key),
                !entry_keys.is_empty(),
                "add `{key}` to `Level::below` or to the plain keys"
            );
        }
    }
}
