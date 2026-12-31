//! Version and key checks at the model JSON boundary.

use std::collections::BTreeSet;
use std::fmt::{Formatter, Result as FmtResult};

use serde::de::value::Error as ValueError;
use serde::de::{
    DeserializeOwned, DeserializeSeed, Error, IgnoredAny, MapAccess, SeqAccess, Visitor,
};
use serde::{Deserialize, Deserializer, Serialize, forward_to_deserialize_any};
use serde_json::Deserializer as JsonDeserializer;

use super::{
    CouplingDefinition, LaurentDefinition, LorentzStructureDefinition, ModelDefinition,
    ModelFormFactorDefinition, ModelFunctionDefinition, OrderDefinition, ParameterDefinition,
    ParticleDefinition, PropagatorDefinition, Regularization, VertexRuleDefinition,
};
use crate::ModelError;

/// The first version of the model file format, which is also that of a file that names none.
pub(super) const FIRST_VERSION: u32 = 1;

/// The highest version read here. A file without a version never takes this one.
const LAST_VERSION: u32 = 2;

/// The keys that a file has from version 2 on. Their definitions declare them last, and read them
/// with [`key_of_version_2`]: a key with `null` or a default value is not a missing key.
const KEYS_OF_VERSION_2: [&str; 6] = [
    "grassmann_order",
    "role",
    "loop_order",
    "kind",
    "laurent",
    "regularization",
];

pub(super) const fn first_version() -> u32 {
    FIRST_VERSION
}

fn check_version(found: u32) -> Result<u32, ModelError> {
    if (FIRST_VERSION..=LAST_VERSION).contains(&found) {
        Ok(found)
    } else {
        Err(ModelError::UnsupportedSchemaVersion {
            expected: LAST_VERSION,
            found,
        })
    }
}

/// Read the `schema_version` of a model definition.
///
/// The definition is read key by key, so an unknown key that stands before the version is
/// reported first. [`read`] looks ahead in a model object, because it has the whole text at hand.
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
    #[serde(default = "first_version")]
    schema_version: u32,
}

/// Read a model file. The version and the keys of a model object are checked first, so that a file
/// of another version is reported as such, and not by the first key that has no meaning in it.
pub(super) fn read(json: &str) -> Result<ModelDefinition, ModelError> {
    check_keys(json)?;
    Ok(serde_json::from_str(json)?)
}

/// The key check for a definition whose text is not at hand or does not name every key: a key that
/// its version does not have is found where it would be written.
pub(super) fn check_definition(definition: &ModelDefinition) -> Result<(), ModelError> {
    let model = Place {
        level: Level::Model,
        version: definition.schema_version,
    };
    model.deserialize(&serde_json::to_value(definition)?)?;
    Ok(())
}

/// See [`Model::check_json_keys`](super::Model::check_json_keys).
///
/// serde reads an object of the format also from an array of its values. There a key is only a
/// position, and the definition that is read from the array says which keys it contains.
pub(super) fn check_keys(json: &str) -> Result<u32, ModelError> {
    if json.trim_start().starts_with('[') {
        let definition = serde_json::from_str(json)?;
        check_definition(&definition)?;
        return Ok(definition.schema_version);
    }
    let Header { schema_version } = serde_json::from_str(json)?;
    let version = check_version(schema_version)?;
    let model = Place {
        level: Level::Model,
        version,
    };
    // The header was read from the whole text, so nothing can follow the model object.
    let has_arrays = model.deserialize(&mut JsonDeserializer::from_str(json))?;
    // Values that cannot be read here are left to the reader of the values.
    if has_arrays
        && version < LAST_VERSION
        && let Ok(definition) = serde_json::from_str(json)
    {
        check_definition(&definition)?;
    }
    Ok(version)
}

/// A key of version 2 with its value. In contrast to a missing key, `null` is `Some(None)`: it
/// makes no statement, but a file of version 1 cannot have it.
pub(super) fn key_of_version_2<'de, T, D>(deserializer: D) -> Result<Option<Option<T>>, D::Error>
where
    T: Deserialize<'de>,
    D: Deserializer<'de>,
{
    Option::deserialize(deserializer).map(Some)
}

/// The value of a key of version 2 that is written if it is not the default.
pub(super) fn unless_default<T: Default + PartialEq>(value: T) -> Option<Option<T>> {
    (value != T::default()).then_some(Some(value))
}

/// A definition as it is written. A version above the first one becomes the first key; the
/// first one is not written.
#[derive(Serialize)]
pub(super) struct Written<'a> {
    #[serde(skip_serializing_if = "Option::is_none")]
    schema_version: Option<u32>,
    #[serde(flatten)]
    definition: &'a ModelDefinition,
}

impl<'a> From<&'a ModelDefinition> for Written<'a> {
    fn from(definition: &'a ModelDefinition) -> Self {
        let version = definition.schema_version;
        Self {
            schema_version: (version > FIRST_VERSION).then_some(version),
            definition,
        }
    }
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
            (Self::Model, "orders") => Self::List(accepted_keys::<OrderDefinition>()),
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
            (Self::Model, "regularization") => Self::Entry(accepted_keys::<Regularization>()),
            (Self::Entry(_), "laurent") => Self::Entry(accepted_keys::<LaurentDefinition>()),
            _ => Self::Value,
        }
    }
}

/// A place in a file of a known version. The check of its keys returns whether an entry of a list
/// is written as an array, without keys.
#[derive(Clone, Copy)]
struct Place {
    level: Level,
    version: u32,
}

impl<'de> DeserializeSeed<'de> for Place {
    type Value = bool;

    fn deserialize<D: Deserializer<'de>>(self, deserializer: D) -> Result<bool, D::Error> {
        match self.level {
            Level::Value => IgnoredAny::deserialize(deserializer).map(|_| false),
            Level::Model | Level::List(_) | Level::Entry(_) => deserializer.deserialize_any(self),
        }
    }
}

impl<'de> Visitor<'de> for Place {
    type Value = bool;

    fn expecting(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str("a JSON value")
    }

    fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<bool, A::Error> {
        let accepted = match self.level {
            Level::Model => accepted_keys::<ModelDefinition>(),
            Level::Entry(accepted) => accepted,
            Level::List(_) | Level::Value => return IgnoredAny.visit_map(map).map(|_| false),
        };
        let available = available_keys(accepted, self.version);
        let mut seen = BTreeSet::new();
        let mut has_arrays = false;
        // A key with an escape sequence cannot be borrowed from the text.
        while let Some(key) = map.next_key::<String>()? {
            let Some(name) = available.iter().find(|name| **name == key) else {
                return Err(if accepted.contains(&key.as_str()) {
                    A::Error::custom(format_args!("the key `{key}` needs \"schema_version\": 2"))
                } else {
                    A::Error::unknown_field(&key, available)
                });
            };
            if !seen.insert(name) {
                return Err(A::Error::duplicate_field(name));
            }
            has_arrays |= map.next_value_seed(Self {
                level: self.level.below(&key),
                ..self
            })?;
        }
        Ok(has_arrays)
    }

    fn visit_seq<A: SeqAccess<'de>>(self, mut sequence: A) -> Result<bool, A::Error> {
        let level = match self.level {
            Level::List(accepted) => Level::Entry(accepted),
            Level::Model | Level::Entry(_) | Level::Value => Level::Value,
        };
        let mut has_arrays = matches!(self.level, Level::Entry(_));
        while let Some(below) = sequence.next_element_seed(Self { level, ..self })? {
            has_arrays |= below;
        }
        Ok(has_arrays)
    }

    // A scalar in place of an object or a list has no keys to check.

    fn visit_bool<E: Error>(self, _: bool) -> Result<bool, E> {
        Ok(false)
    }

    fn visit_i64<E: Error>(self, _: i64) -> Result<bool, E> {
        Ok(false)
    }

    fn visit_u64<E: Error>(self, _: u64) -> Result<bool, E> {
        Ok(false)
    }

    fn visit_f64<E: Error>(self, _: f64) -> Result<bool, E> {
        Ok(false)
    }

    fn visit_str<E: Error>(self, _: &str) -> Result<bool, E> {
        Ok(false)
    }

    fn visit_unit<E: Error>(self) -> Result<bool, E> {
        Ok(false)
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

/// The part of `accepted` that a file of this version can use.
fn available_keys(accepted: Keys, version: u32) -> Keys {
    let later = (accepted.iter()).position(|key| KEYS_OF_VERSION_2.contains(key));
    match later {
        Some(end) if version == FIRST_VERSION => &accepted[..end],
        _ => accepted,
    }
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

    /// The keys of the model object that hold no definitions. Their values are skipped.
    const PLAIN_KEYS: [&str; 6] = [
        "name",
        "restriction",
        "covariant_cut_multiplets",
        "schema_version",
        "raw_ufo",
        "raw_ufo_error",
    ];

    /// The names of version 1, in the order of their definitions. A new name is a decision about
    /// the version that has it: add it to the list of a later version, and never here.
    #[test]
    fn version_1_has_these_keys() {
        let model = [
            "name",
            "restriction",
            "covariant_cut_multiplets",
            "orders",
            "parameters",
            "particles",
            "propagators",
            "lorentz_structures",
            "couplings",
            "vertex_rules",
            "functions",
            "form_factors",
            "schema_version",
            "raw_ufo",
            "raw_ufo_error",
        ];
        let entries: [(&str, &[&str]); 9] = [
            ("orders", &["name", "expansion_order", "hierarchy"]),
            (
                "parameters",
                &[
                    "name",
                    "texname",
                    "typstname",
                    "mathmlname",
                    "lhablock",
                    "lhacode",
                    "nature",
                    "parameter_type",
                    "value",
                    "expression",
                ],
            ),
            (
                "particles",
                &[
                    "pdg_code",
                    "name",
                    "antiname",
                    "spin",
                    "color",
                    "mass",
                    "width",
                    "chemical_potential",
                    "texname",
                    "antitexname",
                    "typstname",
                    "antitypstname",
                    "charge",
                    "ghost_number",
                    "lepton_number",
                    "y_charge",
                    "y_charge_right",
                    "propagating",
                    "GoldstoneBoson",
                    "goldstone",
                    "goldstoneboson",
                    "propagator",
                ],
            ),
            (
                "propagators",
                &["name", "particle", "numerator", "denominator"],
            ),
            ("lorentz_structures", &["name", "spins", "structure"]),
            ("couplings", &["name", "expression", "orders", "value"]),
            (
                "vertex_rules",
                &[
                    "name",
                    "particles",
                    "color_structures",
                    "lorentz_structures",
                    "couplings",
                ],
            ),
            ("functions", &["name", "arguments", "expression"]),
            ("form_factors", &["name", "type", "value"]),
        ];
        assert_eq!(
            available_keys(accepted_keys::<ModelDefinition>(), FIRST_VERSION),
            model
        );
        let mut later: Vec<_> = accepted_keys::<ModelDefinition>()[model.len()..].to_vec();
        for (list, keys) in entries {
            let Level::List(accepted) = Level::Model.below(list) else {
                panic!("`{list}` is not a checked list");
            };
            let available = available_keys(accepted, FIRST_VERSION);
            assert_eq!(available, keys, "{list}");
            later.extend(&accepted[available.len()..]);
        }
        // Everything behind the names of version 1 needs a later version, and nothing else does.
        later.sort_unstable();
        let mut expected = KEYS_OF_VERSION_2;
        expected.sort_unstable();
        assert_eq!(later, expected);
    }

    #[test]
    fn every_key_of_the_model_object_is_checked_or_a_plain_value() {
        let accepted = accepted_keys::<ModelDefinition>();
        for key in PLAIN_KEYS {
            assert!(accepted.contains(&key), "`{key}` is not a key of a model");
        }
        for key in accepted {
            let entry_keys = match Level::Model.below(key) {
                Level::List(entry_keys) | Level::Entry(entry_keys) => entry_keys,
                Level::Model | Level::Value => &[],
            };
            assert_ne!(
                PLAIN_KEYS.contains(key),
                !entry_keys.is_empty(),
                "add `{key}` to `Level::below` or to the plain keys"
            );
        }
    }
}
