//! Model files as JSON values, and the routes that read them.

use bincode::config;
use feynkit_model::{Model, ModelError};
use serde_json::Value;

pub fn push(definition: &mut Value, list: &str, entry: Value) {
    definition[list].as_array_mut().unwrap().push(entry);
}

pub fn entry<'a>(definition: &'a mut Value, list: &str, name: &str) -> &'a mut Value {
    (definition[list].as_array_mut().unwrap().iter_mut())
        .find(|entry| entry["name"] == name)
        .unwrap()
}

pub fn read(definition: &Value) -> Result<Model, ModelError> {
    Model::from_json(&definition.to_string())
}

fn from_binary(json: &str) -> Result<Model, String> {
    let bytes = bincode::encode_to_vec(json, config::standard()).unwrap();
    bincode::decode_from_slice(&bytes, config::standard())
        .map(|(model, _)| model)
        .map_err(|error| error.to_string())
}

/// The errors of every route that reads a model.
pub fn refusals(definition: &Value) -> [String; 3] {
    refusals_of_text(&definition.to_string())
}

/// The same for a text. A [`Value`] has lost the first of two equal keys.
pub fn refusals_of_text(json: &str) -> [String; 3] {
    [
        Model::from_json(json).unwrap_err().to_string(),
        from_binary(json).unwrap_err(),
        serde_json::from_str::<Model>(json).unwrap_err().to_string(),
    ]
}
